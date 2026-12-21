// The letters of the records of this session's runs, for the extraction of sequences (`ReadResidues`, domain/extraction.ts):
// a query or a subject from the FASTA that the run keeps (`InputSnapshot.bytes`), read by the engine's reader in the Data
// worker; a subject of a `-db` run from the files of its database, read by blastdbcmd (`Coordinator.lettersTurn`).
import { recordMismatch, type InputRole, type RecordKey } from 'losat/domain';
import { intervalLength } from '../domain/coordinates';
import { databaseRuns } from '../domain/database-letters';
import type { ReadResidues, ResidueRequest } from '../domain/extraction';
import { recordReading } from '../domain/record-reading';
import type { RunRecord, RunSnapshot } from '../domain/run';
import { residues, untilAborted, type DataGateway, type InputIndex, type ResidueRead } from '../ports/data';
import type { LettersTurn } from './coordinator';

/** Records of an input are given to the Data worker together up to this many bytes, so that one record at most is copied beyond it. */
const READ_BYTES = 8 << 20;

export interface ResidueSources {
  /** A search run of this session. */
  readonly run: (runId: string) => { readonly snapshot: RunSnapshot; readonly record: RunRecord } | undefined;
  /** `Coordinator.lettersTurn`. */
  readonly lettersTurn: (runId: string, signal?: AbortSignal) => Promise<LettersTurn>;
  readonly data: Pick<DataGateway, 'indexInput' | 'openResidues' | 'nextResidues' | 'closeResidues'>;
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
      const whole = wholeInputs();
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
            const read = await fastaRead(sources, requests[end]!, whole, signal);
            reads.push(read);
            bytes += read.bytes.size;
          }
          yield* residues(sources.data, reads, signal);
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

/** The bytes of the inputs that are read whole, each as one Blob, whatever the number of its records. */
function wholeInputs(): (bytes: Uint8Array) => Blob {
  const blobs = new Map<Uint8Array, Blob>();
  return (bytes) => {
    let blob = blobs.get(bytes);
    if (blob === undefined) blobs.set(bytes, (blob = new Blob([bytes as Uint8Array<ArrayBuffer>])));
    return blob;
  };
}

/** Where the records of an input are in its bytes. */
type RecordPlaces = Pick<InputIndex, 'recordStarts' | 'recordEnds'>;

/** `enginePlaces` of the runs asked for, by the records that the engine read (`RunRecord.readRecords`): one index scan a run. */
const scanned = new WeakMap<readonly RecordKey[], Promise<RecordPlaces>>();

/**
 * Where the records are that the engine read of a run's input, where they are others than the files alone give: the starts
 * and ends of the files' records do not tell. The index scan of the whole input must find the records that the run read.
 */
function enginePlaces(engineRead: readonly RecordKey[], scan: () => Promise<InputIndex>): Promise<RecordPlaces> {
  let places = scanned.get(engineRead);
  if (places === undefined) {
    places = scan().then(({ records, recordStarts, recordEnds }) => {
      const mismatch = recordMismatch(engineRead, records);
      if (mismatch !== undefined) throw new Error(`the input of a sequence to extract is not read as the run read it: ${mismatch}`);
      return { recordStarts, recordEnds };
    });
    scanned.set(engineRead, places);
    places.catch(() => scanned.delete(engineRead));
  }
  return places;
}

/** What the Data worker reads for a request on an input of a run, whose HSPs count the records as the engine read them. */
async function fastaRead(
  sources: ResidueSources,
  { runId, source, position, length, intervals }: ResidueRequest,
  whole: (bytes: Uint8Array) => Blob,
  signal: AbortSignal | undefined,
): Promise<ResidueRead> {
  const run = sources.run(runId);
  if (run === undefined) throw new Error('the run of a sequence to extract is not in this session');
  const role: InputRole = source === 'query' ? 'query' : 'subject';
  const input = run.snapshot[role];
  const { reader, bytes } = input;
  const engineRead = run.record.readRecords?.[role];
  const places: Partial<RecordPlaces> =
    engineRead === undefined || reader === undefined ? input : await untilAborted(enginePlaces(engineRead, () => sources.data.indexInput(reader, whole(bytes))), signal);
  const start = places.recordStarts?.[position];
  const end = places.recordEnds?.[position];
  if (reader === undefined || start === undefined || end === undefined) {
    throw new Error(`the ${source} of run ${run.snapshot.number} has no FASTA record ${position + 1}`);
  }
  const place = recordReading(bytes, { index: position, start, end });
  return {
    reader,
    bytes: place.start === 0 && place.end === bytes.length ? whole(bytes) : new Blob([bytes.subarray(place.start, place.end) as Uint8Array<ArrayBuffer>]),
    ...{ record: place.record, length, intervals },
  };
}
