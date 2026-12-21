// The letters of the records of this session's runs, for the extraction of sequences (`ReadResidues`, domain/extraction.ts):
// a query or a subject from the FASTA that the run keeps (`InputSnapshot.bytes`), read by the engine's reader in the Data
// worker; a subject of a `-db` run from the files of its database, read by blastdbcmd (`Coordinator.lettersTurn`).
import { recordMismatch, recordReadings, type InputRole, type RecordKey } from 'losat/domain';
import { databaseRuns } from '../domain/database-letters';
import type { ReadResidues, ResidueRequest } from '../domain/extraction';
import type { RunRecord, RunSnapshot } from '../domain/run';
import { residues, untilAborted, type DataGateway, type InputIndex, type ResidueRead } from '../ports/data';
import type { LettersTurn } from './coordinator';

/** The Data worker is given readings of inputs together up to this many bytes, so that one reading at most is copied beyond it, and up to this many readings. */
const READ_BYTES = 8 << 20;
const READINGS = 1_000;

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
 * The letters of this session's runs for one file. The requests that a call names one after another on one input, by
 * rising position, are read together: in one pass where the input is read whole (`recordReadings`), and in as few runs of
 * blastdbcmd as its database needs (`databaseRuns`). The first subject of a database takes the engine, after a run that has
 * it, and keeps it until `close`: the file does not wait again for the runs in the queue. `signal` ends the reading, and
 * the wait for the engine too, with the signal's reason.
 */
export function openRunResidues(sources: ResidueSources, signal?: AbortSignal): RunResidues {
  let turn: Promise<LettersTurn> | undefined;
  const whole = wholeInputs();
  return {
    async *read(requests) {
      let readings: ResidueRead[] = [];
      let bytes = 0;
      const given = (): AsyncIterable<Uint8Array> => {
        signal?.throwIfAborted();
        const reads = readings;
        readings = [];
        bytes = 0;
        return residues(sources.data, reads, signal);
      };
      for (let at = 0, end = 0; at < requests.length; at = end) {
        signal?.throwIfAborted();
        const { runId, source } = requests[at]!;
        while (end < requests.length && requests[end]!.runId === runId && requests[end]!.source === source) end++;
        const together = requests.slice(at, end);
        if (source === 'database') {
          if (readings.length > 0) yield* given();
          for (const run of databaseRuns(together.map(({ position, length, intervals }) => ({ oid: position, length, intervals })))) {
            for (const letters of await (await (turn ??= sources.lettersTurn(runId, signal))).read(runId, run)) {
              signal?.throwIfAborted();
              yield letters;
            }
          }
        } else {
          for await (const reading of inputReadings(sources, together, whole, signal)) {
            readings.push(reading);
            bytes += reading.bytes.size;
            if (bytes >= READ_BYTES || readings.length === READINGS) yield* given();
          }
        }
      }
      if (readings.length > 0) yield* given();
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

/**
 * What the Data worker reads for requests on one input of a run, in their order; the run's HSPs count the records as the
 * engine read them. Each reading is made as it is taken, since it copies its bytes.
 */
async function* inputReadings(
  sources: ResidueSources,
  requests: readonly ResidueRequest[],
  whole: (bytes: Uint8Array) => Blob,
  signal: AbortSignal | undefined,
): AsyncGenerator<ResidueRead, void, void> {
  const { runId, source, position: first } = requests[0]!;
  const run = sources.run(runId);
  if (run === undefined) throw new Error('the run of a sequence to extract is not in this session');
  const noRecord = (position: number) => new Error(`the ${source} of run ${run.snapshot.number} has no FASTA record ${position + 1}`);
  const role: InputRole = source === 'query' ? 'query' : 'subject';
  const input = run.snapshot[role];
  const { reader, bytes } = input;
  if (reader === undefined) throw noRecord(first);
  const engineRead = run.record.readRecords?.[role];
  const { recordStarts, recordEnds }: Partial<RecordPlaces> =
    engineRead === undefined ? input : await untilAborted(enginePlaces(engineRead, () => sources.data.indexInput(reader, whole(bytes))), signal);
  const places = requests.map(({ position }) => {
    const start = recordStarts?.[position];
    const end = recordEnds?.[position];
    if (start === undefined || end === undefined) throw noRecord(position);
    return { index: position, start, end };
  });
  let at = 0;
  for (const { start, end, records } of recordReadings(bytes, places)) {
    const wanted = requests.slice(at, (at += records.length));
    yield {
      reader,
      bytes: start === 0 && end === bytes.length ? whole(bytes) : new Blob([bytes.subarray(start, end) as Uint8Array<ArrayBuffer>]),
      records: records.map((record, i) => ({ record, length: wanted[i]!.length, intervals: wanted[i]!.intervals })),
    };
  }
}
