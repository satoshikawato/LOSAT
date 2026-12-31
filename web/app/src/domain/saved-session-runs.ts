// The runs of a session as a manifest of a session file (`savedSession`), and the runs of a file as those of a session
// (`loadedRuns`). The tables of fields below say of every field of a run whether the file has it: one that is added to a run
// and not to them does not compile.
import {
  failureName,
  failureText,
  recordKeyAt,
  recordKeys,
  WINDOW_MASKER_FLAG,
  WINDOW_MASKER_TAXID_FLAG,
  withFoundSubjects,
  type InputRole,
  type OutputFormat,
  type RecordIds,
  type RecordKeys,
  type ShownIds,
} from 'losat/domain';
import type { CountsSnapshot, DatabaseSnapshot, InputSnapshot, RunRecord, RunSnapshot } from './run';
import {
  checkManifest,
  readerOf,
  runBlocks,
  SESSION_FORMAT,
  SESSION_READ_BYTES,
  SESSION_SCHEMA,
  SessionFileError,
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
import { BlockChecks } from './saved-session-blocks';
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
  conffile: 'another form', // with its bytes, which the formats made of the run read
  strategy: 'as it is',
  supplied: 'as it is',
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
  recordStarts: 'not in the file', // the scan of the text that `openSession` makes finds them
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
  files: 'another form', // a list, once for all the runs
  taxdb: 'as it is',
  sqlite: 'as it is',
  blastdbEnv: 'as it is',
  filterFiles: 'as it is',
  madeBy: 'not in the file',
  notHeld: 'not in the file', // so of every database of a file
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
  shownIds: 'another form', // its IDs as tables, and the positions of the found subjects as a block
  windowMasker: 'as it is',
  runFiles: 'another form', // blocks
  printed: 'another form', // a block
  startedAt: 'as it is',
  phaseTimes: 'as it is',
  endedAt: 'as it is',
  fileWait: 'as it is',
  uncheckedFiles: 'as it is',
  error: 'not in the file', // of a run that did not complete
  diagnostics: 'not in the file', // of a run that did not complete; a completed run's are a stored stream
  readRecords: 'another form', // as tables
  databaseListApplied: 'as it is',
} as const satisfies Record<keyof RunRecord, FieldRule>;

/** What the Data worker says of a run besides the lengths of its outputs (`ResultSetRef`), as `SessionResult`. */
export const RESULT_FIELDS = {
  hitCount: 'as it is',
  failed: 'as it is',
  archiveLost: 'as it is',
} as const satisfies Record<keyof SessionResult, FieldRule>;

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
  /** The bytes of its -conffile, where the session keeps them. */
  readonly conffile?: Uint8Array;
  /** How many outputs blast_formatter made of it in the session, which the file does not hold. */
  readonly madeOutputs?: number;
}

/** A session as it is saved: its manifest, and the blocks that the page has. */
export interface SavedSession {
  readonly manifest: SessionManifest;
  /** The bytes [start, end) of a block that is not a stored stream: a view, no copy. */
  readonly read: (block: PlacedBlock, start: number, end: number) => Uint8Array;
}

export interface SaveOptions {
  readonly app: SessionApp;
  readonly savedAt: number;
  /** Whether the file has the texts of the inputs, or only names them. */
  readonly sequences: boolean;
}

/** The runs to save: `session` of those that will open again (none: undefined), and each of the others with the reason. */
export interface SessionToSave {
  readonly session?: SavedSession;
  readonly leftOut: readonly { readonly number: number; readonly problem: string }[];
}

/**
 * Asks of each run, before anything is written, what `openSession` will ask of the file: a run that would not open again is
 * named and left out, and the others are saved. `stream` gives the bytes [start, end) of a stored output of a run.
 */
export async function sessionToSave(
  runs: readonly SavedRun[],
  options: SaveOptions,
  stream: (run: SavedRun, block: PlacedBlock, start: number, end: number) => Promise<Uint8Array>,
): Promise<SessionToSave> {
  const kept: SavedRun[] = [];
  const leftOut: { readonly number: number; readonly problem: string }[] = [];
  for (const run of runs) {
    try {
      const manifest = checkManifest(savedSession([run], options).manifest);
      const checks = new BlockChecks(manifest);
      // The other blocks are written from what the page holds: their checks find only damage done to the file.
      for (const placed of runBlocks(manifest.runs[0]!, 1).filter(({ block }) => block.kind === 'stream')) {
        for (let start = 0; start < placed.length; start += SESSION_READ_BYTES) {
          checks.take(placed, await stream(run, placed, start, Math.min(placed.length, start + SESSION_READ_BYTES)));
        }
        checks.end(placed);
      }
      kept.push(run);
    } catch (error) {
      if (failureName(error) === 'AbortError') throw error;
      const problem = error instanceof SessionFileError ? error.problem.replace(/^runs\[0\]\./, 'its ') : failureText(error).message;
      leftOut.push({ number: run.snapshot.number, problem });
    }
  }
  return { ...(kept.length === 0 ? {} : { session: savedSession(kept, options) }), leftOut };
}

/** The runs as a session file; `sessionToSave` checks them. */
export function savedSession(runs: readonly SavedRun[], options: SaveOptions): SavedSession {
  const texts: { readonly text: SessionText; readonly bytes: Uint8Array }[] = [];
  const textAt = new Map<string, number>();
  const tables: { readonly table: SessionTable; readonly idBytes: Uint8Array; readonly lengths: Uint8Array | undefined }[] = [];
  const files = new Map<string, number>();
  const groups = new Map<string, number>();

  const textOf = ({ sha256, bytes, notHeld }: InputSnapshot): number => {
    // A text of no bytes, the subject of a -db run, has none to leave out.
    const held = notHeld === undefined && (options.sequences || bytes.length === 0);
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
  const databaseOf = (database: DatabaseSnapshot): SessionDatabase => {
    const list = JSON.stringify(database.files);
    if (!files.has(list)) files.set(list, files.size + 1);
    return { ...(asItIs(database, DATABASE_FIELDS) as Omit<SessionDatabase, 'files'>), files: files.get(list)! };
  };
  const found = runs.map(({ record }) => foundSubjects(record.shownIds));
  const inputOf = (input: InputSnapshot): SessionInput => {
    const { assembled, ...kept } = asItIs(input, INPUT_FIELDS);
    return { ...kept, ...(assembled === true ? { assembled } : {}), text: textOf(input), records: keysOf(input.records) };
  };

  const manifest: SessionManifest = {
    format: SESSION_FORMAT,
    schema: SESSION_SCHEMA,
    app: options.app,
    savedAt: options.savedAt,
    runs: runs.map(({ snapshot, record, result, blocks, conffile, madeOutputs }, k): SessionRun => {
      const { database, filteringDb, windowMasker, group } = snapshot;
      const { shownIds, readRecords, runFiles = [], printed } = record;
      if (group !== undefined && !groups.has(group.groupId)) groups.set(group.groupId, groups.size + 1);
      return {
        ...asItIs(snapshot, SNAPSHOT_FIELDS),
        ...(group === undefined ? {} : { group: { index: groups.get(group.groupId)!, position: group.position, size: group.size } }),
        query: inputOf(snapshot.query),
        subject: inputOf(snapshot.subject),
        ...(database === undefined ? {} : { database: databaseOf(database) }),
        ...(filteringDb === undefined ? {} : { filteringDb: databaseOf(filteringDb) }),
        ...(windowMasker === undefined ? {} : { windowMasker: asItIs(windowMasker, COUNTS_FIELDS) }),
        ...(snapshot.conffile === undefined ? {} : { conffile: { ...snapshot.conffile, held: conffile !== undefined } }),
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
          ...(shownIds === undefined
            ? {}
            : {
                shownIds: {
                  query: tableOf(shownIds.query),
                  subject: tableOf(shownIds.subject),
                  ...(found[k] === undefined ? {} : { found: { records: keysOf(found[k].shown), count: found[k].shown.count } }),
                },
              }),
        },
        result: asItIs(result, RESULT_FIELDS),
        blocks,
        files: runFiles.map(({ bytes, ...file }) => ({ ...file, size: bytes.length })),
        ...(printed === undefined ? {} : { printed: printed.length }),
        ...(madeOutputs === undefined || madeOutputs === 0 ? {} : { madeOutputs }),
      };
    }),
    inputs: [],
    tables: [],
    databaseFiles: [],
  };
  const bytesOf = ({ name, block }: PlacedBlock): Uint8Array => {
    switch (block.kind) {
      case 'input':
        return texts[block.at - 1]!.bytes;
      case 'ids':
        return tables[block.at - 1]!.idBytes;
      case 'lengths':
        return tables[block.at - 1]!.lengths!;
      case 'found':
        return found[block.run - 1]!.at;
      case 'conffile':
        return runs[block.run - 1]!.conffile!;
      case 'printed':
        return runs[block.run - 1]!.record.printed!;
      case 'file':
        return runs[block.run - 1]!.record.runFiles![block.file]!.bytes;
      case 'stream':
        throw new Error(`block ${name} belongs to the Data worker`);
    }
  };
  return {
    manifest: {
      ...manifest,
      inputs: texts.map(({ text }) => text),
      tables: tables.map(({ table }) => table),
      databaseFiles: [...files.keys()].map((list) => JSON.parse(list) as DatabaseSnapshot['files']),
    },
    read: (block, start, end) => bytesOf(block).subarray(start, end),
  };
}

/** The subjects that a run found as a query, by rising position: the bytes of their positions, and the IDs and lengths in the outputs. */
function foundSubjects({ foundIds = {}, subjectLengths = {} }: Partial<ShownIds> = {}): { readonly at: Uint8Array; readonly shown: RecordKeys } | undefined {
  const positions = Object.keys({ ...foundIds, ...subjectLengths }).map(Number);
  if (positions.length === 0) return undefined;
  const shown = recordKeys(
    positions.map((at) => {
      const [id, length] = [foundIds[at], subjectLengths[at]];
      if (id === undefined || length === undefined) throw new Error(`its subject record ${at} was found as a query without its ${id === undefined ? 'ID' : 'length'}`);
      return { id, length };
    }),
  );
  return { at: new Uint8Array(Float64Array.from(positions).buffer), shown };
}

/**
 * The runs of a session file, in its order, with the IDs `runIds`; `newId` gives those of their groups. A run keeps its number,
 * unless the session has a run of that number already (`taken`): it then gets the next one after all of both, the lower of two
 * such runs of the file the lower one.
 */
export function loadedRuns(parts: SessionParts, runIds: readonly string[], newId: () => string, taken: ReadonlySet<number> = new Set()): readonly SavedRun[] {
  const { inputs, databaseFiles, runs } = parts.manifest;
  const groups = new Map<number, string>();
  const last = [...taken, ...runs.map(({ number }) => number)].reduce((most, number) => Math.max(most, number), 0);
  const renumbered = runs.map(({ number }) => number).filter((number) => taken.has(number)).sort((a, b) => a - b);
  const databaseOf = (database: SessionDatabase): DatabaseSnapshot => Object.freeze({ ...database, files: databaseFiles[database.files - 1]!, notHeld: true as const });
  const shownIdsOf = ({ query, subject, found }: NonNullable<SessionRun['record']['shownIds']>, position: number): ShownIds => {
    const shown = Object.freeze({ query: parts.ids(query), subject: parts.ids(subject) });
    if (found === undefined) return shown;
    const keys = parts.keys(found.records);
    return withFoundSubjects(shown, Array.from(parts.foundAt(position), (index, i) => {
      const { id, length } = recordKeyAt(keys, i);
      return { index, shownId: id, length };
    }));
  };
  const inputOf = (run: SessionRun, role: InputRole): InputSnapshot => {
    const { text, records, ...kept } = run[role];
    const { sha256, size } = inputs[text - 1]!;
    const why = parts.misread(run, role);
    const bytes = why === undefined ? parts.text(text) : undefined;
    const reader = readerOf(run, role);
    const places = reader === undefined ? undefined : parts.placesOf(text, reader);
    return Object.freeze({
      ...kept,
      bytes: bytes ?? new Uint8Array(),
      ...(bytes === undefined ? { notHeld: Object.freeze({ size, ...(why === undefined ? {} : { why }) }) } : {}),
      sha256,
      revisionIds: Object.freeze([]),
      records: parts.keys(records),
      // Where the engine read other records than the input's own, a scan finds their places (application/residues.ts).
      ...(places?.table === records ? { recordStarts: places.recordStarts, recordEnds: places.recordEnds } : {}),
    });
  };
  return runs.map((run, k): SavedRun => {
    const { group, database, filteringDb, windowMasker, conffile, record, result, blocks, files, printed, madeOutputs } = run;
    if (group !== undefined && !groups.has(group.index)) groups.set(group.index, newId());
    const { readRecords, shownIds, ...recorded } = record;
    return Object.freeze({
      snapshot: Object.freeze({
        ...asItIs(run, SNAPSHOT_FIELDS),
        runId: runIds[k]!,
        number: taken.has(run.number) ? last + 1 + renumbered.indexOf(run.number) : run.number,
        query: inputOf(run, 'query'),
        subject: inputOf(run, 'subject'),
        ...(database === undefined ? {} : { database: databaseOf(database) }),
        ...(filteringDb === undefined ? {} : { filteringDb: databaseOf(filteringDb) }),
        ...(conffile === undefined ? {} : { conffile: withoutHeld(conffile) }),
        ...(group === undefined ? {} : { group: Object.freeze({ groupId: groups.get(group.index)!, position: group.position, size: group.size }) }),
        ...(windowMasker === undefined ? {} : { windowMasker }),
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
        ...(shownIds === undefined ? {} : { shownIds: shownIdsOf(shownIds, k + 1) }),
        ...(files.length === 0 ? {} : { runFiles: Object.freeze(files.map(({ name, option }, i) => Object.freeze({ name, ...(option === undefined ? {} : { option }), bytes: parts.ofRun(k + 1, `file${i + 1}`)! }))) }),
        ...(printed === undefined ? {} : { printed: parts.ofRun(k + 1, 'printed')! }),
      }),
      result,
      blocks,
      ...(conffile?.held === true ? { conffile: parts.ofRun(k + 1, 'conffile')! } : {}),
      ...(madeOutputs === undefined ? {} : { madeOutputs }),
    });
  });
}

const withoutHeld = ({ name, fileName, size, sha256 }: NonNullable<SessionRun['conffile']>) => Object.freeze({ name, fileName, size, sha256 });

/** What a run of a session file is without, which its session had or could have: the page says it on saving and on opening. */
export type NotInFile =
  /**
   * The sequences of an input: no letters beyond the alignments. `why`: the file has them, but this LOSAT Web reads other
   * records in them than the run searched.
   */
  | { readonly what: 'sequences'; readonly role: InputRole; readonly name: string; readonly size: number; readonly why?: string }
  /**
   * Its database: no other output formats, no letters of its sequences, and no titles beyond those in the outputs. `repeats`:
   * that of -filtering_db. `madeBy`: the run of the page that made it, whose files are on no disk.
   */
  | { readonly what: 'database'; readonly name: string; readonly repeats?: true; readonly madeBy?: number }
  /** The files that its options name, which searching again reads. */
  | { readonly what: 'files'; readonly files: readonly { readonly flag: string; readonly name: string }[] }
  /** Outputs that blast_formatter had made of the run. */
  | { readonly what: 'made-outputs'; readonly count: number };

/** `parts`: what `openSession` gave, of a file that was opened; `snapshot`: the run on the page, of one that was saved. */
export function notInFile(
  { inputs }: Pick<SessionManifest, 'inputs'>,
  run: SessionRun,
  { parts, snapshot }: { readonly parts?: Pick<SessionParts, 'misread'>; readonly snapshot?: Pick<RunSnapshot, 'database' | 'filteringDb'> } = {},
): readonly NotInFile[] {
  const { database, filteringDb, conffile, windowMasker, queryFile, optionFiles = [], strategy, madeOutputs } = run;
  const madeBy = (made: DatabaseSnapshot | undefined) => (made?.madeBy === undefined ? {} : { madeBy: made.madeBy });
  // Each by the name that the user's file had, which can be another than the command's (`NamedFileSnapshot`).
  const files = [
    ...(queryFile === undefined ? [] : [queryFile]),
    ...optionFiles,
    ...(database?.filterFiles ?? []),
    ...(windowMasker === undefined
      ? []
      : [windowMasker.origin === undefined ? { flag: WINDOW_MASKER_FLAG, name: windowMasker.name } : { flag: WINDOW_MASKER_TAXID_FLAG, name: `${windowMasker.origin.taxid}` }]),
    ...(strategy === undefined ? [] : [{ flag: '-import_search_strategy', name: strategy.fileName }]),
    ...(conffile === undefined || conffile.held ? [] : [{ flag: '-conffile', name: conffile.fileName }]),
  ].map(({ flag, name }) => ({ flag, name }));
  return [
    ...(['query', 'subject'] as const).flatMap((role): NotInFile[] => {
      const { size, held } = inputs[run[role].text - 1]!;
      const why = parts?.misread(run, role);
      return held && why === undefined ? [] : [{ what: 'sequences', role, name: run[role].name, size, ...(why === undefined ? {} : { why }) }];
    }),
    ...(database === undefined ? [] : [{ what: 'database' as const, name: database.name, ...madeBy(snapshot?.database) }]),
    ...(filteringDb === undefined ? [] : [{ what: 'database' as const, name: filteringDb.name, repeats: true as const, ...madeBy(snapshot?.filteringDb) }]),
    ...(files.length === 0 ? [] : [{ what: 'files' as const, files }]),
    ...(madeOutputs === undefined ? [] : [{ what: 'made-outputs' as const, count: madeOutputs }]),
  ];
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
