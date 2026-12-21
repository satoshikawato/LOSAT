// The letters of the records of this session's runs, for the extraction of sequences (`ReadResidues`, domain/extraction.ts):
// a query or a subject from the FASTA that the run keeps (`InputSnapshot.bytes`), read by the engine's reader in the Data
// worker; a subject of a `-db` run from the files of its database, read by blastdbcmd (`Coordinator.databaseLetters`).
import type { InputRole, RecordKey } from 'losat/domain';
import { DatabaseLetters, databaseLettersSize, type DatabaseRead } from '../domain/database-letters';
import type { ReadResidues, ResidueRequest } from '../domain/extraction';
import { recordReading, type RecordReading } from '../domain/record-reading';
import type { InputSnapshot, RunRecord, RunSnapshot } from '../domain/run';
import { residues, type DataGateway, type ResidueRead } from '../ports/data';

/** Records of an input are given to the Data worker together up to this many bytes, so that one record at most is copied beyond it. */
const READ_BYTES = 8 << 20;
/** Bytes of blastdbcmd's output read at a time. */
const OUTPUT_PART = 1 << 20;

export interface ResidueSources {
  /** A search run of this session. */
  readonly run: (runId: string) => { readonly snapshot: RunSnapshot; readonly record: RunRecord } | undefined;
  /** `Coordinator.databaseLetters`. */
  readonly databaseLetters: (runId: string, reads: readonly DatabaseRead[], signal?: AbortSignal) => Promise<string>;
  readonly data: Pick<DataGateway, 'openResidues' | 'nextResidues' | 'closeResidues' | 'readToolOutputRange' | 'deleteRun'>;
}

/**
 * The `ReadResidues` of this session's runs. The subjects of one database that the requests name are read by one
 * blastdbcmd, when the first of them comes; it waits for a run that has the engine. `signal` ends the reading, that wait
 * too, with the signal's reason. What was read is let go when the reading ends, however it ends.
 */
export function readRunResidues(sources: ResidueSources, signal?: AbortSignal): ReadResidues {
  return async function* (requests) {
    /** The databases' readings that this call has asked for, by run. */
    const databases = new Map<string, DatabaseReading>();
    /** The inputs that are read whole, each given as one Blob, whatever the number of its records. */
    const whole = new Map<Uint8Array, Blob>();
    try {
      for (let at = 0; at < requests.length; ) {
        signal?.throwIfAborted();
        const { runId, source } = requests[at]!;
        let end = at + 1;
        if (source === 'database') {
          while (end < requests.length && requests[end]!.source === 'database' && requests[end]!.runId === runId) end++;
          let reading = databases.get(runId);
          if (reading === undefined) {
            const all = requests.filter((request) => request.source === 'database' && request.runId === runId).map(databaseRead);
            reading = { id: await sources.databaseLetters(runId, all, signal), at: 0 };
            databases.set(runId, reading);
          }
          yield* databaseLetters(sources.data, reading, requests.slice(at, end).map(databaseRead), signal);
        } else {
          const reads: ResidueRead[] = [];
          end = at;
          for (let bytes = 0; end < requests.length && requests[end]!.source !== 'database' && bytes < READ_BYTES; end++) {
            const read = fastaRead(sources, requests[end]!, whole);
            reads.push(read);
            bytes += read.bytes.size;
          }
          for await (const letters of residues(sources.data, reads)) {
            signal?.throwIfAborted();
            yield letters;
          }
        }
        at = end;
      }
    } finally {
      for (const { id } of databases.values()) void sources.data.deleteRun(id).catch(() => undefined);
    }
  };
}

/** The standard output of a run's blastdbcmd, and the first byte of it that has not been read. */
interface DatabaseReading {
  readonly id: string;
  at: number;
}

const databaseRead = ({ position, length, intervals }: ResidueRequest): DatabaseRead => ({ oid: position, length, intervals });

/** The letters of the next `reads` of a run's blastdbcmd, from its stored standard output. */
async function* databaseLetters(data: ResidueSources['data'], output: DatabaseReading, reads: readonly DatabaseRead[], signal?: AbortSignal): AsyncGenerator<Uint8Array, void, void> {
  const lines = new DatabaseLetters(reads);
  const end = output.at + databaseLettersSize(reads);
  while (output.at < end) {
    signal?.throwIfAborted();
    const to = Math.min(end, output.at + OUTPUT_PART);
    const bytes = await data.readToolOutputRange(output.id, 'stdout', output.at, to);
    output.at = to;
    yield* lines.cut(bytes);
  }
}

/**
 * Which bytes of an input give the letters of the record that a run's HSPs call `position`. Where the engine read other
 * records than the files alone give (`RunRecord.readRecords`), `position` counts those of the engine, which the starts
 * and ends of the files' records do not tell: that record is read from the whole input, by its number.
 */
function recordPlace(input: InputSnapshot, engineRead: readonly RecordKey[] | undefined, position: number): RecordReading | undefined {
  if (engineRead !== undefined) return position < engineRead.length ? { start: 0, end: input.bytes.length, record: position } : undefined;
  const start = input.recordStarts?.[position];
  const end = input.recordEnds?.[position];
  return start === undefined || end === undefined ? undefined : recordReading(input.bytes, { index: position, start, end });
}

/** What the Data worker reads for a request on an input of a run. */
function fastaRead(sources: ResidueSources, { runId, source, position, length, intervals }: ResidueRequest, whole: Map<Uint8Array, Blob>): ResidueRead {
  const run = sources.run(runId);
  if (run === undefined) throw new Error('the run of a sequence to extract is not in this session');
  const role: InputRole = source === 'query' ? 'query' : 'subject';
  const input = run.snapshot[role];
  const place = recordPlace(input, run.record.readRecords?.[role], position);
  if (input.reader === undefined || place === undefined) {
    throw new Error(`the ${source} of run ${run.snapshot.number} has no FASTA record ${position + 1}`);
  }
  let bytes: Blob | undefined;
  if (place.start === 0 && place.end === input.bytes.length) {
    bytes = whole.get(input.bytes);
    if (bytes === undefined) whole.set(input.bytes, (bytes = new Blob([input.bytes as Uint8Array<ArrayBuffer>])));
  } else bytes = new Blob([input.bytes.subarray(place.start, place.end) as Uint8Array<ArrayBuffer>]);
  return { reader: input.reader, bytes, record: place.record, length, intervals };
}
