// The letters of the records of this session's runs, for the extraction of sequences (`ReadResidues`, domain/extraction.ts):
// a query or a subject from the FASTA that the run keeps (`InputSnapshot.bytes`), read by the engine's reader in the Data
// worker; a subject of a `-db` run from the files of its database, read by blastdbcmd (`Coordinator.lettersTurn`).
import type { InputRole, RecordKey } from 'losat/domain';
import { intervalLength } from '../domain/coordinates';
import { databaseRuns } from '../domain/database-letters';
import type { ReadResidues, ResidueRequest } from '../domain/extraction';
import { recordReading, type RecordReading } from '../domain/record-reading';
import type { InputSnapshot, RunRecord, RunSnapshot } from '../domain/run';
import { residues, type DataGateway, type ResidueRead } from '../ports/data';
import type { LettersTurn } from './coordinator';

/** Records of an input are given to the Data worker together up to this many bytes, so that one record at most is copied beyond it. */
const READ_BYTES = 8 << 20;

export interface ResidueSources {
  /** A search run of this session. */
  readonly run: (runId: string) => { readonly snapshot: RunSnapshot; readonly record: RunRecord } | undefined;
  /** `Coordinator.lettersTurn`. */
  readonly lettersTurn: (runId: string, signal?: AbortSignal) => Promise<LettersTurn>;
  readonly data: Pick<DataGateway, 'openResidues' | 'nextResidues' | 'closeResidues'>;
}

/** The letters of this session's runs for one file. */
export interface RunResidues {
  readonly read: ReadResidues;
  /** Ends the reading, and gives the engine back; whoever made it calls it when the file is written or has failed. */
  close(): void;
}

/**
 * The letters of this session's runs for one file. The first subject of a database takes the engine, after a run that has
 * it, and keeps it until `close`: the file does not wait again for the runs in the queue. The subjects that one call names
 * of one database are read together (`databaseRuns`), also where those of another run's database are between them. `signal`
 * ends the reading, and the wait for the engine too, with the signal's reason.
 */
export function openRunResidues(sources: ResidueSources, signal?: AbortSignal): RunResidues {
  let turn: Promise<LettersTurn> | undefined;
  /** The letters of a run's database for all of `requests` that name it, in their order; no part has those of two requests. */
  async function* databaseLetters(runId: string, requests: readonly ResidueRequest[]): AsyncGenerator<Uint8Array, void, void> {
    const reads = requests.filter((request) => request.source === 'database' && request.runId === runId).map(({ position, length, intervals }) => ({ oid: position, length, intervals }));
    for (const run of databaseRuns(reads)) yield* await (await (turn ??= sources.lettersTurn(runId, signal))).read(runId, run);
  }
  return {
    async *read(requests) {
      /** The databases' letters that this call reads, by run. */
      const databases = new Map<string, AsyncGenerator<Uint8Array, void, void>>();
      /** The inputs that are read whole, each given as one Blob, whatever the number of its records. */
      const whole = new Map<Uint8Array, Blob>();
      for (let at = 0; at < requests.length; ) {
        signal?.throwIfAborted();
        const { runId, source, intervals } = requests[at]!;
        let end = at + 1;
        if (source === 'database') {
          let database = databases.get(runId);
          if (database === undefined) databases.set(runId, (database = databaseLetters(runId, requests)));
          for (let left = intervals.reduce((sum, each) => sum + intervalLength(each), 0); left > 0; ) {
            const { value: letters } = await database.next();
            if (letters === undefined) throw new Error(`the database of a sequence to extract gave ${left} letters too few`);
            signal?.throwIfAborted();
            yield letters;
            left -= letters.length;
          }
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
    },
    close() {
      // A turn that is still waited for is ended by the signal, or here when it comes.
      void turn?.then((given) => given.end()).catch(() => undefined);
    },
  };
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
