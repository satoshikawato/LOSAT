// The runs of a session as a manifest of a session file (`savedSession`), and the runs of a file as those of a session
// (`loadedRuns`). The tables of fields below say of every field of a run whether the file has it: one that is added to a run
// and not to them does not compile.
import type { OutputFormat, RecordIds, RecordKeys } from 'losat/domain';
import type { CountsSnapshot, DatabaseSnapshot, InputSnapshot, RunRecord, RunSnapshot } from './run';
import {
  SESSION_FORMAT,
  SESSION_SCHEMA,
  type PlacedBlock,
  type SessionApp,
  type SessionBlocks,
  type SessionDatabase,
  type SessionInput,
  type SessionManifest,
  type SessionResult,
  type SessionRun,
  type SessionTable,
  type SessionText,
} from './saved-session';
import type { SessionParts } from './saved-session-parts';

/** A field that the file has as it is, has in another form, or does not have. */
type FieldRule = 'as it is' | 'another form' | 'not in the file';

export const SNAPSHOT_FIELDS = {
  kind: 'not in the file', // every run of the file is a search
  runId: 'not in the file', // a loaded run gets a new one
  number: 'as it is',
  program: 'as it is',
  task: 'as it is',
  title: 'as it is',
  argv: 'as it is',
  query: 'another form', // INPUT_FIELDS
  queryFile: 'as it is',
  optionFiles: 'as it is',
  subject: 'another form', // INPUT_FIELDS
  database: 'another form', // without `madeBy`: the file does not hold the makeblastdb run
  filteringDb: 'another form',
  requestedThreads: 'as it is',
  windowMasker: 'another form', // COUNTS_FIELDS
  conffile: 'as it is',
  strategy: 'as it is',
  dryRun: 'as it is',
  prints: 'as it is',
  queuedAt: 'as it is',
  group: 'another form', // the group's ID as a number
} as const satisfies Record<keyof RunSnapshot, FieldRule>;

export const INPUT_FIELDS = {
  name: 'as it is',
  plainName: 'as it is',
  from: 'as it is',
  bytes: 'another form', // a block, once for all the runs
  sha256: 'another form', // with the text
  notHeld: 'another form',
  revisionIds: 'not in the file', // of the session that searched
  records: 'another form', // a table, once for all the runs
  recordStarts: 'not in the file', // a scan of the text finds them (`DatasetStore.indexInput`), and it cannot be wrong
  recordEnds: 'not in the file',
  reader: 'as it is',
  assembled: 'as it is',
} as const satisfies Record<keyof InputSnapshot, FieldRule>;

export const COUNTS_FIELDS = {
  name: 'as it is',
  file: 'not in the file', // over 700 MB for human: chosen again, and told by its size, time and ends
  size: 'as it is',
  lastModified: 'as it is',
  ends: 'as it is',
  origin: 'as it is',
} as const satisfies Record<keyof CountsSnapshot, FieldRule>;

export const DATABASE_FIELDS = {
  name: 'as it is',
  folder: 'as it is',
  kind: 'as it is',
  fileCount: 'as it is',
  totalBytes: 'as it is',
  files: 'as it is',
  taxdb: 'as it is',
  sqlite: 'as it is',
  blastdbEnv: 'as it is',
  filterFiles: 'as it is',
  madeBy: 'not in the file',
} as const satisfies Record<keyof DatabaseSnapshot, FieldRule>;

export const RECORD_FIELDS = {
  runtimePath: 'as it is',
  threads: 'as it is',
  fallbackReason: 'as it is',
  engineBuild: 'as it is',
  program: 'as it is',
  runtimeGeneration: 'as it is',
  memory: 'as it is',
  subjectRetained: 'as it is',
  messages: 'as it is',
  shownIds: 'another form', // its IDs as tables
  windowMasker: 'as it is',
  runFiles: 'another form', // blocks
  printed: 'another form', // a block
  startedAt: 'as it is',
  phaseTimes: 'as it is',
  endedAt: 'as it is',
  error: 'not in the file', // of a run that did not complete
  diagnostics: 'not in the file', // of a run that did not complete; a completed run's are a stored stream
  readRecords: 'another form', // as tables
  databaseListApplied: 'as it is',
} as const satisfies Record<keyof RunRecord, FieldRule>;

type AsItIs<R extends Readonly<Record<string, FieldRule>>> = { [K in keyof R]: R[K] extends 'as it is' ? K : never }[keyof R];

/** The fields of `value` that the file has as they are; one without a value is left out. */
function asItIs<T extends object, R extends Readonly<Record<string, FieldRule>>>(value: T, rules: R): Pick<T, AsItIs<R> & keyof T> {
  return Object.fromEntries(Object.entries(value).filter(([key, one]) => one !== undefined && rules[key] === 'as it is')) as Pick<T, AsItIs<R> & keyof T>;
}

/** A completed search of a session. */
export interface SavedRun {
  readonly snapshot: RunSnapshot;
  readonly record: RunRecord;
  readonly result: SessionResult;
  /** Bytes of each of its stored outputs (`SavedRunStore.savedStreams`). */
  readonly blocks: SessionBlocks;
}

/** A session as it is saved: its manifest, and the blocks that the page has. */
export interface SavedSession {
  readonly manifest: SessionManifest;
  /** The bytes [start, end) of a block that is not a stored stream: a view, no copy. */
  readonly read: (block: PlacedBlock, start: number, end: number) => Uint8Array;
}

/** The runs as a session file. `sequences` says whether the file has the texts of the inputs, or only names them. */
export function savedSession(runs: readonly SavedRun[], options: { readonly app: SessionApp; readonly savedAt: number; readonly sequences: boolean }): SavedSession {
  const texts: { readonly text: SessionText; readonly bytes: Uint8Array }[] = [];
  const textAt = new Map<string, number>();
  const tables: { readonly table: SessionTable; readonly idBytes: Uint8Array; readonly lengths: Uint8Array | undefined }[] = [];
  const groups = new Map<string, number>();

  const textOf = ({ sha256, bytes, notHeld }: InputSnapshot): number => {
    const held = options.sequences && notHeld === undefined;
    const known = textAt.get(sha256);
    // The same input can be there with its text, and without it in a run of an earlier session file.
    if (known !== undefined && (texts[known - 1]!.text.held || !held)) return known;
    const entry = { text: { sha256, size: notHeld?.size ?? bytes.length, held }, bytes };
    if (known !== undefined) {
      texts[known - 1] = entry;
      return known;
    }
    texts.push(entry);
    textAt.set(sha256, texts.length);
    return texts.length;
  };
  const tableOf = (ids: RecordIds, lengths?: Float64Array): number => {
    const records = ids.count;
    const idBytes = ids.idBytes.subarray(0, records === 0 ? 0 : ids.idEnds[records - 1]! + 1);
    const column = lengths === undefined ? undefined : new Uint8Array(lengths.buffer, lengths.byteOffset, records * 8);
    const known = tables.findIndex((one) => sameBytes(one.idBytes, idBytes) && (column === undefined ? one.lengths === undefined : one.lengths !== undefined && sameBytes(one.lengths, column)));
    if (known >= 0) return known + 1;
    tables.push({ table: { records, ids: idBytes.length, lengths: column !== undefined }, idBytes, lengths: column });
    return tables.length;
  };
  const keysOf = (keys: RecordKeys) => tableOf(keys, keys.lengths);
  const inputOf = (input: InputSnapshot): SessionInput => {
    const { assembled, ...kept } = asItIs(input, INPUT_FIELDS);
    return { ...kept, ...(assembled === true ? { assembled } : {}), text: textOf(input), records: keysOf(input.records) };
  };

  const manifest: SessionManifest = {
    format: SESSION_FORMAT,
    schema: SESSION_SCHEMA,
    app: options.app,
    savedAt: options.savedAt,
    runs: runs.map(({ snapshot, record, result, blocks }): SessionRun => {
      const { database, filteringDb, windowMasker, group } = snapshot;
      const { shownIds, readRecords, runFiles = [], printed } = record;
      if (group !== undefined && !groups.has(group.groupId)) groups.set(group.groupId, groups.size + 1);
      return {
        ...asItIs(snapshot, SNAPSHOT_FIELDS),
        ...(group === undefined ? {} : { group: { index: groups.get(group.groupId)!, position: group.position, size: group.size } }),
        query: inputOf(snapshot.query),
        subject: inputOf(snapshot.subject),
        ...(database === undefined ? {} : { database: asItIs(database, DATABASE_FIELDS) as SessionDatabase }),
        ...(filteringDb === undefined ? {} : { filteringDb: asItIs(filteringDb, DATABASE_FIELDS) as SessionDatabase }),
        ...(windowMasker === undefined ? {} : { windowMasker: asItIs(windowMasker, COUNTS_FIELDS) }),
        record: {
          ...asItIs(record, RECORD_FIELDS),
          ...(readRecords === undefined
            ? {}
            : {
                readRecords: {
                  ...(readRecords.query === undefined ? {} : { query: keysOf(readRecords.query) }),
                  ...(readRecords.subject === undefined ? {} : { subject: keysOf(readRecords.subject) }),
                },
              }),
          ...(shownIds === undefined ? {} : { shownIds: { ...shownIds, query: tableOf(shownIds.query), subject: tableOf(shownIds.subject) } }),
        },
        result,
        blocks,
        files: runFiles.map(({ bytes, ...file }) => ({ ...file, size: bytes.length })),
        ...(printed === undefined ? {} : { printed: printed.length }),
      };
    }),
    inputs: [],
    tables: [],
  };
  const bytesOf = ({ name, block }: PlacedBlock): Uint8Array => {
    switch (block.kind) {
      case 'input':
        return texts[block.at - 1]!.bytes;
      case 'ids':
        return tables[block.at - 1]!.idBytes;
      case 'lengths':
        return tables[block.at - 1]!.lengths!;
      case 'printed':
        return runs[block.run - 1]!.record.printed!;
      case 'file':
        return runs[block.run - 1]!.record.runFiles![block.file]!.bytes;
      case 'stream':
        throw new Error(`block ${name} belongs to the Data worker`);
    }
  };
  return {
    manifest: { ...manifest, inputs: texts.map(({ text }) => text), tables: tables.map(({ table }) => table) },
    read: (block, start, end) => bytesOf(block).subarray(start, end),
  };
}

/** The runs of a session file, in its order; `newId` gives the IDs of the runs and of their groups. */
export function loadedRuns(parts: SessionParts, newId: () => string): readonly SavedRun[] {
  const { inputs, runs } = parts.manifest;
  const groups = new Map<number, string>();
  const inputOf = ({ text, records, ...kept }: SessionInput): InputSnapshot => {
    const { sha256, size } = inputs[text - 1]!;
    const bytes = parts.text(text);
    return Object.freeze({
      ...kept,
      bytes: bytes ?? new Uint8Array(),
      ...(bytes === undefined ? { notHeld: Object.freeze({ size }) } : {}),
      sha256,
      revisionIds: Object.freeze([]),
      records: parts.keys(records),
    });
  };
  return runs.map(({ query, subject, group, windowMasker, record, result, blocks, files, printed, ...kept }, k): SavedRun => {
    if (group !== undefined && !groups.has(group.index)) groups.set(group.index, newId());
    const { readRecords, shownIds, ...recorded } = record;
    return Object.freeze({
      snapshot: Object.freeze({
        ...kept,
        runId: newId(),
        query: inputOf(query),
        subject: inputOf(subject),
        ...(group === undefined ? {} : { group: Object.freeze({ groupId: groups.get(group.index)!, position: group.position, size: group.size }) }),
        ...(windowMasker === undefined ? {} : { windowMasker: Object.freeze({ ...windowMasker, file: new Blob() }) }),
      }),
      record: Object.freeze({
        ...recorded,
        ...(readRecords === undefined
          ? {}
          : {
              readRecords: Object.freeze({
                ...(readRecords.query === undefined ? {} : { query: parts.keys(readRecords.query) }),
                ...(readRecords.subject === undefined ? {} : { subject: parts.keys(readRecords.subject) }),
              }),
            }),
        ...(shownIds === undefined ? {} : { shownIds: Object.freeze({ ...shownIds, query: parts.ids(shownIds.query), subject: parts.ids(shownIds.subject) }) }),
        ...(files.length === 0 ? {} : { runFiles: Object.freeze(files.map(({ name, option }, i) => Object.freeze({ name, ...(option === undefined ? {} : { option }), bytes: parts.ofRun(k + 1, 'file', i) }))) }),
        ...(printed === undefined ? {} : { printed: parts.ofRun(k + 1, 'printed') }),
      }),
      result,
      blocks,
    });
  });
}

/** What the Data worker says of a run that it stored (`ResultSetRef`), of a loaded one. */
export function loadedResult({ snapshot: { runId }, result, blocks }: SavedRun) {
  const byteLengths: Record<OutputFormat, number> & { 4?: number } = { 0: blocks.out0, 6: blocks.out6, 7: blocks.out7, ...(blocks.outcustom === undefined ? {} : { 4: blocks.outcustom }) };
  return Object.freeze({ runId, byteLengths: Object.freeze(byteLengths), ...result, ...(blocks.arch === undefined ? {} : { archiveByteLength: blocks.arch }) });
}

function sameBytes(a: Uint8Array, b: Uint8Array): boolean {
  if (a.length !== b.length) return false;
  if (a.buffer === b.buffer && a.byteOffset === b.byteOffset) return true;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}
