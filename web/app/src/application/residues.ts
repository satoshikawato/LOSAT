// The letters of the records of this session's runs, for the extraction of sequences (`ReadResidues`, domain/extraction.ts):
// a query or a subject from the FASTA that the run keeps (`InputSnapshot.bytes`), read by the engine's reader in the Data
// worker; a subject of a `-db` run from the files of its database, read by blastdbcmd (`Coordinator.lettersTurn`). Their
// titles come from the same places: the definition lines in the run's input, and those blastdbcmd gives with the letters.
import { recordMismatch, recordReadings, type FastaReader, type InputRole, type RecordKeys } from 'losat/domain';
import { databaseRuns } from '../domain/database-letters';
import { firstWord, type ReadResidues, type RecordTitle, type ResidueRequest } from '../domain/extraction';
import { notInSessionFile, searchedProgram, type RunRecord, type RunSnapshot } from '../domain/run';
import type { DataGateway, DatasetStore, InputIndex, ResidueRead } from '../ports/data';
import type { LettersTurn } from './coordinator';

/**
 * The Data worker is given readings of inputs together up to this many bytes, so that one reading at most is copied beyond
 * it, and up to this many readings: their bytes as one Blob (`readingsBlob`).
 */
const READ_BYTES = 8 << 20;
const READINGS = 1_000;

export interface ResidueSources {
  /** A search run of this session. */
  readonly run: (runId: string) => { readonly snapshot: RunSnapshot; readonly record: RunRecord } | undefined;
  /** `Coordinator.lettersTurn`. */
  readonly lettersTurn: (runId: string, signal?: AbortSignal) => Promise<LettersTurn>;
  readonly data: Pick<DataGateway, 'indexInput' | 'openResidues' | 'nextResidues' | 'closeResidues'>;
}

/** The letters and the titles of this session's runs for one file. */
export interface RunResidues {
  readonly read: ReadResidues;
  /** Ends the reading, and gives the engine back; whoever made it calls it when the file is written or has failed. */
  close(): void;
}

/**
 * The letters and the titles of this session's runs for one file. The requests that a call names one after another on one
 * input, by rising position, are read together: in one pass where the input is read whole (`recordReadings`), and in as few
 * runs of blastdbcmd as its database needs (`databaseRuns`). The first subject of a database takes the engine, after a run
 * that has it, and keeps it until `close`: the file does not wait again for the runs in the queue. `signal` ends the
 * reading, and the wait for the engine too, with the signal's reason.
 */
export function openRunResidues(sources: ResidueSources, signal?: AbortSignal): RunResidues {
  let turn: Promise<LettersTurn> | undefined;
  const whole = wholeInputs();
  return {
    async *read(requests, onTitle) {
      let readings: Reading[] = [];
      let bytes = 0;
      const given = (): AsyncIterable<Uint8Array> => {
        signal?.throwIfAborted();
        const { blob, reads } = readingsBlob(readings);
        readings = [];
        bytes = 0;
        return residues(sources.data, blob, reads, signal);
      };
      let next = 0;
      for (const together of byInput(requests)) {
        signal?.throwIfAborted();
        const { runId, source } = together[0]!;
        const first = next;
        next += together.length;
        const titleOf = (k: number, title: RecordTitle): void => onTitle?.(first + k, title);
        if (source === 'database') {
          if (readings.length > 0) yield* given();
          let titled = 0;
          const runs = databaseRuns(together.map(({ position, length, id, intervals }) => ({ oid: position, length, id, intervals })));
          for await (const { letters, titles } of (await (turn ??= sources.lettersTurn(runId, signal))).read(runId, runs)) {
            signal?.throwIfAborted();
            // The runs have the requests in their order; a request of a long sequence has several runs, and its title comes with the first.
            for (; titled < together.length && titles.has(together[titled]!.position); titled++) titleOf(titled, titles.get(together[titled]!.position)!);
            yield letters;
          }
          continue;
        }
        for await (const reading of inputReadings(sources, together, whole, titleOf, signal)) {
          readings.push(reading);
          bytes += sizeOf(reading.bytes);
          if (bytes >= READ_BYTES || readings.length === READINGS) yield* given();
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

/** A reading of `inputReadings`: the bytes of one record of an input, or the input's bytes as one Blob for a reading of it whole. */
type Reading = Omit<ResidueRead, 'start' | 'end'> & { readonly bytes: Uint8Array<ArrayBuffer> | Blob };

const sizeOf = (bytes: Uint8Array | Blob): number => (bytes instanceof Blob ? bytes.size : bytes.length);

/**
 * The bytes of readings as one Blob, and each reading as the range of it that has its bytes: the bytes of a record are
 * copied into it, and a Blob is put in it once (the browser keeps one copy of an input that is read whole).
 */
function readingsBlob(readings: readonly Reading[]): { readonly blob: Blob; readonly reads: ResidueRead[] } {
  const parts: (Uint8Array<ArrayBuffer> | Blob)[] = [];
  const placed = new Map<Blob, number>();
  let size = 0;
  const reads = readings.map(({ bytes, ...read }) => {
    let start = bytes instanceof Blob ? placed.get(bytes) : undefined;
    if (start === undefined) {
      start = size;
      parts.push(bytes);
      size += sizeOf(bytes);
      if (bytes instanceof Blob) placed.set(bytes, start);
    }
    return { ...read, start, end: start + sizeOf(bytes) };
  });
  return { blob: new Blob(parts), reads };
}

/** The requests on one input or database together, in their order. */
function* byInput(requests: readonly ResidueRequest[]): Generator<readonly ResidueRequest[], void, void> {
  for (let at = 0, end = 0; at < requests.length; at = end) {
    const { runId, source } = requests[at]!;
    while (end < requests.length && requests[end]!.runId === runId && requests[end]!.source === source) end++;
    yield requests.slice(at, end);
  }
}

const [DEFLINE, SPACE] = new TextEncoder().encode('> ');

/**
 * The title of a FASTA record, from its bytes, as the engine's reader takes it: the line after `>` and spaces, up to the
 * first control byte (the line's end; or `^A`, which begins the next definition of a line that joins several), without its
 * first word, the ID. None for a record without a definition line.
 */
function definitionTitle(record: Uint8Array): Uint8Array {
  if (record[0] !== DEFLINE) return new Uint8Array();
  let end = 1;
  while (end < record.length && record[end]! >= SPACE!) end++;
  return firstWord(record.subarray(1, end)).rest.slice();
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

/** `enginePlaces` of the runs asked for, by the records that the engine read (`inputPlaces`): one index scan a run. */
const scanned = new WeakMap<RecordKeys, Promise<RecordPlaces>>();

/**
 * Where the records are that the engine read of a run's input, where the snapshot does not tell: they are others than the files
 * alone give, or a session file did not say. The index scan of the whole input must find the records that the run read.
 */
function enginePlaces(engineRead: RecordKeys, scan: () => Promise<InputIndex>): Promise<RecordPlaces> {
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

/** Where the records of requests on one input of a run are in its bytes, in their order; the run's HSPs count the records as the engine read them. */
async function inputPlaces(
  sources: ResidueSources,
  requests: readonly ResidueRequest[],
  whole: (bytes: Uint8Array) => Blob,
  signal: AbortSignal | undefined,
): Promise<{ readonly reader: FastaReader; readonly bytes: Uint8Array; readonly places: ReadonlyArray<{ readonly index: number; readonly start: number; readonly end: number }> }> {
  const { runId, source, position: first } = requests[0]!;
  const run = sources.run(runId);
  if (run === undefined) throw new Error('the run of a sequence to extract is not in this session');
  const noRecord = (position: number) => new Error(`the ${source} of run ${run.snapshot.number} has no FASTA record ${position + 1}`);
  const role: InputRole = source === 'query' ? 'query' : 'subject';
  const input = run.snapshot[role];
  const { bytes } = input;
  if (input.notHeld !== undefined) throw new Error(notInSessionFile(run.snapshot.number, `the sequences of its ${role}`));
  if (input.reader === undefined) throw noRecord(first);
  // The program that searched read the input, which a search strategy file can name.
  const reader: FastaReader = { ...input.reader, program: searchedProgram(run) ?? input.reader.program };
  const engineRead = run.record.readRecords?.[role] ?? (input.recordStarts === undefined ? input.records : undefined);
  const { recordStarts, recordEnds }: Partial<RecordPlaces> =
    engineRead === undefined ? input : await untilAborted(enginePlaces(engineRead, () => sources.data.indexInput(reader, whole(bytes))), signal);
  const places = requests.map(({ position }) => {
    const start = recordStarts?.[position];
    const end = recordEnds?.[position];
    if (start === undefined || end === undefined) throw noRecord(position);
    return { index: position, start, end };
  });
  return { reader, bytes, places };
}

/** What the Data worker reads for requests on one input of a run, in their order: the bytes of a record are a view of the input's. */
async function* inputReadings(
  sources: ResidueSources,
  requests: readonly ResidueRequest[],
  whole: (bytes: Uint8Array) => Blob,
  onTitle: (k: number, title: Uint8Array) => void,
  signal: AbortSignal | undefined,
): AsyncGenerator<Reading, void, void> {
  const { reader, bytes, places } = await inputPlaces(sources, requests, whole, signal);
  places.forEach(({ start, end }, k) => onTitle(k, definitionTitle(bytes.subarray(start, end))));
  let at = 0;
  for (const { start, end, records } of recordReadings(bytes, places)) {
    const wanted = requests.slice(at, (at += records.length));
    yield {
      reader,
      bytes: start === 0 && end === bytes.length ? whole(bytes) : (bytes.subarray(start, end) as Uint8Array<ArrayBuffer>),
      records: records.map((record, i) => ({ record, length: wanted[i]!.length, intervals: wanted[i]!.intervals })),
    };
  }
}

/**
 * What `call` of the store answers, unless `signal` is aborted first: then it rejects at once with the signal's reason,
 * since the Data worker may answer much later, and the answer of the call is ignored.
 */
export async function untilAborted<T>(call: Promise<T>, signal: AbortSignal | undefined): Promise<T> {
  if (signal === undefined) return call;
  let abort!: () => void;
  const aborted = new Promise<never>((_, reject) => {
    abort = () => reject(signal.reason as Error);
    if (signal.aborted) abort();
    else signal.addEventListener('abort', abort, { once: true });
  });
  try {
    return await Promise.race([aborted, call]);
  } finally {
    signal.removeEventListener('abort', abort);
  }
}

/**
 * The letters of `reads`, ranges of `bytes` (`DatasetStore.openResidues`), read as they are taken; leaving the loop ends
 * the reading, and so does `signal`, with its reason, also while the Data worker reads.
 */
export async function* residues(
  store: Pick<DatasetStore, 'openResidues' | 'nextResidues' | 'closeResidues'>,
  bytes: Blob,
  reads: readonly ResidueRead[],
  signal?: AbortSignal,
): AsyncGenerator<Uint8Array, void, void> {
  const opening = store.openResidues(bytes, reads);
  try {
    const reading = await untilAborted(opening, signal);
    for (;;) {
      const part = await untilAborted(store.nextResidues(reading), signal);
      if (part === undefined) return;
      yield part;
    }
  } finally {
    const closed = opening.then((reading) => store.closeResidues(reading));
    // Nobody waits for the end of a reading that was given up.
    if (signal?.aborted) closed.catch(() => undefined);
    else await closed;
  }
}
