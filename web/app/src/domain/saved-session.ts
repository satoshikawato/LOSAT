// Session files (design §12.2; the format: docs/web/session_file.md). A session file holds the completed searches of a
// working session as the session itself holds them: what each searched (its RunSnapshot, with the text of its inputs unless
// that was left out), what happened (its RunRecord), every output that the Data worker stores of it (its archive included)
// and the files that it made, byte for byte. What a run only names, it only names too: a database, a counts file, a search
// strategy, a PSSM; `notInFile` (saved-session-runs.ts) says what an opened run lacks for it. It never holds the IDs of runs, revisions
// or sources: references inside the file are positions in it, and an input or a record table that several runs share is in it
// once.
//
// The container, before gzip: a first line naming it and its version, then blocks "<name> <length>\n" + <length bytes> +
// "\n" in a fixed order (the manifest, the inputs, the record tables, the blocks of each run), then an end line. This module
// has the types, the checks of a manifest and the writer; saved-session-blocks.ts checks the blocks, saved-session-reader.ts
// reads a container, saved-session-parts.ts holds what the page keeps of it, saved-session-open.ts opens a file, and
// saved-session-runs.ts turns runs into a manifest and back. Saving and opening ask the same two modules whether a run can be
// in a file (`checkManifest`, `BlockChecks`): a rule is there only where a run that breaks it could not be shown, so that
// what a session holds can be saved, and what is saved opens.
import {
  ARCHIVE_STREAM,
  CUSTOM_OUTPUT,
  isMessagePlace,
  isOutputPlace,
  isPrintedKind,
  isRunFileOption,
  type CountsUse,
  type FastaReader,
  type InputRole,
  type OutputPlace,
  type ProgramId,
  type RunFileOption,
  type RunOutput,
  type StoredOutput,
} from 'losat/domain';
import { buildArgv } from './argv';
import { isCountsMadeMeta, parseTaxid, type CountsOrigin } from './counts';
import { MAX_FASTA_BYTES } from './dataset';
import { PROGRAMS } from './programs';
import type { DatabaseSnapshot, InputPart, NamedFileSnapshot, OptionFileSnapshot, QueryFileSnapshot, RunRecord, RunSnapshot, SuppliedInputs } from './run';
import { shown } from './settings-file';

export const SESSION_CONTAINER = 'LOSAT-WEB-SESSION';
export const SESSION_CONTAINER_VERSION = 1;
export const SESSION_END = 'LOSAT-WEB-SESSION-END';
export const SESSION_FORMAT = 'losat-web-session';
export const SESSION_SCHEMA = 1;
export const SESSION_MIME = 'application/gzip';
export const MANIFEST_BLOCK = 'manifest';

/**
 * The stored streams of a run, in the file's order, by the names of their blocks: outfmt 0, 6 and 7, the output of the
 * argv's own -outfmt, the archive, the HSP records, the subjects' values and the diagnostics. A run has the two in the middle
 * where it wrote them.
 */
export const SESSION_STREAMS = Object.freeze(['out0', 'out6', 'out7', 'outcustom', 'arch', 'hits', 'scores', 'diagnostics'] as const);
export type SessionStream = (typeof SESSION_STREAMS)[number];
/** The streams that every run has. */
const REQUIRED_STREAMS: readonly SessionStream[] = ['out0', 'out6', 'out7', 'hits', 'scores', 'diagnostics'];
const OPTIONAL_STREAMS: readonly SessionStream[] = ['outcustom', 'arch'];
export type SessionBlocks = Readonly<Record<'out0' | 'out6' | 'out7' | 'hits' | 'scores' | 'diagnostics', number> & Partial<Record<'outcustom' | 'arch', number>>>;
/** The block of each output that a run stores as a file; the Data worker names its own blocks so too. */
export const OUTPUT_BLOCKS = Object.freeze({ 0: 'out0', 6: 'out6', 7: 'out7', [CUSTOM_OUTPUT]: 'outcustom', [ARCHIVE_STREAM]: 'arch' } as const satisfies Record<StoredOutput, SessionStream>);

/**
 * What a session file may hold: what the browser or a search cannot have more of. What an opened file takes of the page's
 * memory has no limit here: the browser gives it before the first block, or the file is refused (`SessionParts`).
 */
export interface SessionLimits {
  /**
   * Bytes of the manifest block, which is held and parsed before the page is asked for the memory of the file. Lists of any
   * length are blocks or in the file once, so that a hundred runs of a million records take some 100 kB; parsed, the most of
   * a file made by hand takes some 0.6 GB of heap (a manifest of 320 MiB ended Node at a heap of 4 GB).
   */
  readonly manifestBytes: number;
  /** Bytes of one input: no search has more. */
  readonly inputBytes: number;
  /** Bytes of the first line, a block header line and the end line, without the line end. */
  readonly lineBytes: number;
}

/** The longest text that Chromium holds (2^29 - 24 characters). */
export const MOST_TEXT = 536_870_888;

export const SESSION_LIMITS: SessionLimits = Object.freeze({ manifestBytes: 16 * 1024 * 1024, inputBytes: MAX_FASTA_BYTES, lineBytes: 64 });

/** The columns of the typed table of HSP records are of 32 bits (domain/hsp-table.ts), as are the engine's counts. */
export const MOST_HSP_RECORDS = 0x7fff_ffff;
/** Every HSP record has 19 fields (docs/web/abi_v2.md §8), whose names, quotes and commas alone take more than 200 bytes. */
const HSP_RECORD_BYTES = 200;

// --- the manifest --------------------------------------------------------------------------------

export interface SessionApp {
  readonly version: string;
  /** The git commit of the build (short SHA), or "unknown". */
  readonly build: string;
}

/** The text of an input: exactly the bytes that the engine searched, once for all the runs that searched them. */
export interface SessionText {
  /** Lower-case hex SHA-256 of the text. */
  readonly sha256: string;
  readonly size: number;
  /** The file has the text (block `input<k>`); false where it was saved without the sequences: the text is then only named. */
  readonly held: boolean;
}

/**
 * The IDs of records in their order, and their lengths where they are the records of an input: the blocks `table<k>.ids` (each
 * ID as the engine wrote it, followed by LF) and `table<k>.lengths` (a 64-bit little-endian floating-point number each).
 */
export interface SessionTable {
  readonly records: number;
  /** Bytes of the block of the IDs. */
  readonly ids: number;
  readonly lengths: boolean;
}

/** An input of a run: InputSnapshot without its revisions and the places of its records, which a scan of the text finds again. */
export interface SessionInput {
  /** The name passed as -query / -subject. */
  readonly name: string;
  readonly plainName?: string;
  /** The 1-based position of its text in `inputs`. */
  readonly text: number;
  /** The 1-based position of its record table in `tables`. */
  readonly records: number;
  /** Absent only for an input that the run did not have, whose text is empty. */
  readonly reader?: FastaReader;
  readonly assembled?: true;
  readonly from?: readonly InputPart[];
}

/** A database of a run: DatabaseSnapshot without the number of the run that made it, which the file does not hold. */
export type SessionDatabase = Omit<DatabaseSnapshot, 'madeBy' | 'notHeld' | 'files'> & {
  /** The 1-based position of the list of its files in `databaseFiles`. */
  readonly files: number;
};

/** The counts file of a run: CountsSnapshot without the file. */
export interface SessionCountsFile {
  readonly name: string;
  readonly size: number;
  readonly lastModified: number;
  readonly ends: string;
  readonly origin?: CountsOrigin;
}

/**
 * The RunRecord of a completed run, without what a completed run does not have (`error`, `diagnostics`) and without what
 * the file holds as blocks (`runFiles`, `printed`).
 */
export type SessionRunRecord = Omit<RunRecord, 'error' | 'diagnostics' | 'runFiles' | 'printed' | 'readRecords' | 'shownIds'> & {
  /** As positions in `tables`. */
  readonly readRecords?: { readonly query?: number; readonly subject?: number };
  readonly shownIds?: { readonly query: number; readonly subject: number; readonly found?: SessionFound };
};

/**
 * The subjects that a run found as a query (`ShownIds.foundIds`, `ShownIds.subjectLengths`): a table of their IDs and lengths
 * in the outputs, and the block `found` of the run, which has the position of each among the subject records (a 64-bit
 * little-endian floating-point number each, rising).
 */
export interface SessionFound {
  /** The 1-based position of the table in `tables`. */
  readonly records: number;
  readonly count: number;
}

/** What the Data worker says of the run's outputs besides their sizes (`ResultSetRef`). */
export interface SessionResult {
  readonly hitCount: number;
  readonly failed: readonly { readonly output: RunOutput; readonly error: OutputPlace }[];
  readonly archiveLost?: { readonly reason: 'storage-full' } | { readonly reason: 'failed'; readonly error: OutputPlace };
}

/** A file that a run made besides its outputs (`RunFile`): its bytes are the block `file<k>` of the run. */
export interface SessionRunFile {
  readonly name: string;
  readonly option?: RunFileOption;
  readonly size: number;
}

export interface SessionGroup {
  /** 1-based number of the group in the file: runs with the same number were queued together. */
  readonly index: number;
  readonly position: number;
  readonly size: number;
}

export interface SessionRun
  extends Pick<RunSnapshot, 'number' | 'program' | 'task' | 'title' | 'argv' | 'requestedThreads' | 'dryRun' | 'prints' | 'queuedAt'> {
  readonly group?: SessionGroup;
  readonly query: SessionInput;
  readonly queryFile?: QueryFileSnapshot;
  readonly subject: SessionInput;
  readonly database?: SessionDatabase;
  readonly filteringDb?: SessionDatabase;
  readonly windowMasker?: SessionCountsFile;
  readonly optionFiles?: readonly OptionFileSnapshot[];
  /** `held`: the file has its bytes (block `conffile` of the run), as the session keeps them for the formats made of the run. */
  readonly conffile?: NamedFileSnapshot & { readonly held: boolean };
  readonly strategy?: NamedFileSnapshot;
  readonly supplied?: SuppliedInputs;
  readonly record: SessionRunRecord;
  readonly result: SessionResult;
  /** Bytes of each stored stream of the run. */
  readonly blocks: SessionBlocks;
  readonly files: readonly SessionRunFile[];
  /** Bytes of the text that the run printed in place of a search (`RunRecord.printed`). */
  readonly printed?: number;
  /** How many outputs blast_formatter had made of the run: they are not in the file. */
  readonly madeOutputs?: number;
}

export interface SessionManifest {
  readonly format: typeof SESSION_FORMAT;
  readonly schema: typeof SESSION_SCHEMA;
  readonly app: SessionApp;
  /** When the file was saved (ms since the epoch). */
  readonly savedAt: number;
  /** The texts of the inputs, each once. */
  readonly inputs: readonly SessionText[];
  /** The record tables, each once. */
  readonly tables: readonly SessionTable[];
  /** The files of the databases (`DatabaseSnapshot.files`), each list once: that of a large database has thousands. */
  readonly databaseFiles: ReadonlyArray<DatabaseSnapshot['files']>;
  readonly runs: readonly SessionRun[];
}

/** A session file that is refused: the message says what is wrong and where (English, for the screen). */
export class SessionFileError extends Error {
  override readonly name = 'SessionFileError';

  /** `problem`: what is wrong without the words on the file, for a run that is not saved because of it. */
  constructor(message: string, readonly problem: string = message) {
    super(message);
  }
}

// --- the checks ----------------------------------------------------------------------------------

const PROGRAM_IDS: readonly ProgramId[] = PROGRAMS.map((program) => program.id);
const SHA256 = /^[0-9a-f]{64}$/;
/** A task becomes part of the names of files (`exportPrefix`): the words that the engine's tasks are made of. */
const TASK = /^[a-z0-9][a-z0-9_-]{0,63}$/i;
/** The last time that a Date holds, in milliseconds since the epoch, and minus the first. */
const LAST_TIME = 8.64e15;

type Read<T> = (value: unknown, where: string) => T;

/** Checks fields of one JSON block and names the field that fails ("runs[1].query.sha256"). */
class Fields {
  constructor(
    private readonly block: string,
    readonly limits: SessionLimits,
  ) {}

  fail(where: string, problem: string): never {
    throw new SessionFileError(`The session file's ${this.block} is not valid: ${where} ${problem}.`, `${where} ${problem}`);
  }

  /** A JSON object with the `required` fields, and no field outside `required` and `optional`. */
  object(value: unknown, where: string, required: readonly string[], optional: readonly string[] = []): Record<string, unknown> {
    if (typeof value !== 'object' || value === null || Array.isArray(value)) this.fail(where, 'is not a JSON object');
    const fields = value as Record<string, unknown>;
    const known = new Set([...required, ...optional]);
    for (const key of Object.keys(fields)) {
      if (!known.has(key)) this.fail(`${where}.${key.slice(0, 40)}`, `is not a field of a session file (schema ${SESSION_SCHEMA})`);
    }
    for (const key of required) if (!Object.hasOwn(fields, key)) this.fail(`${where}.${key}`, 'is missing');
    return fields;
  }

  /** The field `key` read by `read`, or nothing where the object does not have it. */
  optional<K extends string, T>(fields: Record<string, unknown>, where: string, key: K, read: Read<T>): { readonly [P in K]?: T } {
    return Object.hasOwn(fields, key) ? ({ [key]: read(fields[key], `${where}.${key}`) } as { readonly [P in K]?: T }) : {};
  }

  /** A whole number from 0 to 2^53 - 1. */
  readonly count: Read<number> = (value, where) => {
    if (typeof value !== 'number' || !Number.isSafeInteger(value) || value < 0) this.fail(where, 'is not a whole number of 0 or more');
    return value;
  };

  atMost(value: unknown, where: string, most: number): number {
    const n = this.count(value, where);
    if (n > most) this.fail(where, `is ${n}, more than ${most}`);
    return n;
  }

  /** Milliseconds since the epoch; a file can be dated before it. */
  readonly time: Read<number> = (value, where) => {
    if (typeof value !== 'number' || !Number.isInteger(value) || Math.abs(value) > LAST_TIME) this.fail(where, 'is not a time in whole milliseconds');
    return value;
  };

  readonly positive: Read<number> = (value, where) => {
    const n = this.count(value, where);
    if (n === 0) this.fail(where, 'is 0, not 1 or more');
    return n;
  };

  readonly text: Read<string> = (value, where) => (typeof value === 'string' ? value : this.fail(where, 'is not text'));
  readonly name: Read<string> = (value, where) => this.text(value, where) || this.fail(where, 'is empty');
  /** A word of an argv, which the engine reads as one text with a NUL between two words. */
  readonly word: Read<string> = (value, where) => (this.text(value, where).includes('\0') ? this.fail(where, 'has a NUL character') : (value as string));

  readonly sha256: Read<string> = (value, where) => {
    if (typeof value !== 'string' || !SHA256.test(value)) this.fail(where, 'is not a SHA-256 (64 lower-case hex digits)');
    return value;
  };

  readonly boolean: Read<boolean> = (value, where) => {
    if (typeof value !== 'boolean') this.fail(where, 'is not true or false');
    return value;
  };

  /** The 1-based position of an item of a list of `count`. */
  position(value: unknown, where: string, count: number, list: string): number {
    const at = this.positive(value, where);
    if (at > count) this.fail(where, `is ${at}, but the file has ${count} ${list}`);
    return at;
  }

  readonly yes: Read<true> = (value, where) => (value === true ? value : this.fail(where, 'is not true'));

  list<T>(value: unknown, where: string, read: Read<T>): readonly T[] {
    if (!Array.isArray(value)) this.fail(where, 'is not a list');
    return value.map((item: unknown, i) => read(item, `${where}[${i}]`));
  }

  oneOf<T>(value: unknown, where: string, choices: readonly T[]): T {
    if (!choices.includes(value as T)) this.fail(where, `is not one of ${choices.map((choice) => JSON.stringify(choice)).join(', ')}`);
    return value as T;
  }

  readonly place: Read<OutputPlace> = (value, where) => (isOutputPlace(value) ? value : this.fail(where, 'is not a place of messages'));
}

/**
 * Checks a parsed manifest and returns it with only its known fields. Throws a SessionFileError that names the field: a
 * format or schema other than this one's, a missing or unknown field, a value of the wrong type or over the limits, or
 * fields that disagree (an argv that does not name the inputs, a table that the file does not have, an output that failed
 * and has bytes).
 */
export function checkManifest(value: unknown, limits: SessionLimits = SESSION_LIMITS): SessionManifest {
  const f: Fields = new Fields('manifest', limits);
  if (typeof value !== 'object' || value === null || Array.isArray(value)) f.fail('the manifest', 'is not a JSON object');
  const top = value as Record<string, unknown>;
  if (top.format !== SESSION_FORMAT) f.fail('format', `is not "${SESSION_FORMAT}"`);
  const schema = top.schema;
  if (typeof schema !== 'number' || !Number.isSafeInteger(schema)) f.fail('schema', 'is not a whole number');
  if (schema > SESSION_SCHEMA) {
    throw new SessionFileError(
      `The session file was saved by a newer LOSAT Web (its schema is ${schema}; this LOSAT Web reads schema ${SESSION_SCHEMA}). Open it with a newer LOSAT Web.`,
    );
  }
  if (schema !== SESSION_SCHEMA) f.fail('schema', `is ${schema}, not ${SESSION_SCHEMA}`);
  f.object(top, 'the manifest', ['format', 'schema', 'app', 'savedAt', 'inputs', 'tables', 'databaseFiles', 'runs']);
  const app = f.object(top.app, 'app', ['version', 'build']);
  const checkedApp = { version: f.text(app.version, 'app.version'), build: f.text(app.build, 'app.build') };
  const savedAt = f.time(top.savedAt, 'savedAt');
  const inputs = f.list(top.inputs, 'inputs', (v, w): SessionText => {
    const text = f.object(v, w, ['sha256', 'size', 'held']);
    return { sha256: f.sha256(text.sha256, `${w}.sha256`), size: f.atMost(text.size, `${w}.size`, limits.inputBytes), held: f.boolean(text.held, `${w}.held`) };
  });
  // An input has the table of its own records, and that of the engine's reading and of the shown IDs where they differ.
  const tables = f.list(top.tables, 'tables', (v, w): SessionTable => {
    const table = f.object(v, w, ['records', 'ids', 'lengths']);
    const ids = f.count(table.ids, `${w}.ids`);
    const records = f.count(table.records, `${w}.records`);
    if (records > ids || (records === 0 && ids > 0)) f.fail(`${w}.records`, `is ${records}, which ${ids} bytes of IDs cannot be`);
    return { records, ids, lengths: f.boolean(table.lengths, `${w}.lengths`) };
  });
  const databaseFiles = f.list(top.databaseFiles, 'databaseFiles', (list, l) =>
    f.list(list, l, (v, w) => {
      const file = f.object(v, w, ['name', 'size', 'lastModified']);
      return { name: f.name(file.name, `${w}.name`), size: f.count(file.size, `${w}.size`), lastModified: f.time(file.lastModified, `${w}.lastModified`) };
    }),
  );
  const runs = f.list(top.runs, 'runs', (run, w) => checkRun(f, run, w, { inputs, tables, databaseFiles }));
  if (runs.length === 0) f.fail('runs', 'is empty: the file holds no runs');
  checkTogether(f, runs);
  if (!Number.isSafeInteger(runs.reduce((sum, run) => sum + storedBytesOf(run), 0))) f.fail('runs', 'have outputs of 2^53 bytes or more');
  return deepFreeze({ format: SESSION_FORMAT, schema: SESSION_SCHEMA, app: checkedApp, savedAt, inputs, tables, databaseFiles, runs });
}

/** What runs of one session have among them: a number each, and in a group a place each. */
function checkTogether(f: Fields, runs: readonly SessionRun[]): void {
  const numbers = new Set<number>();
  const groups = new Map<number, { readonly size: number; readonly places: Set<number> }>();
  for (const [k, { number, group }] of runs.entries()) {
    if (numbers.has(number)) f.fail(`runs[${k}].number`, `is ${number}, as that of an earlier run`);
    numbers.add(number);
    if (group === undefined) continue;
    const of = groups.get(group.index) ?? { size: group.size, places: new Set() };
    groups.set(group.index, of);
    if (of.size !== group.size || of.places.has(group.position)) f.fail(`runs[${k}].group`, `is not one that the earlier runs of group ${group.index} leave`);
    of.places.add(group.position);
  }
}

/** The bytes that a run's stored streams take, for the check of the free storage before a load. */
export const storedBytesOf = (run: Pick<SessionRun, 'blocks'>): number => SESSION_STREAMS.reduce((sum, stream) => sum + (run.blocks[stream] ?? 0), 0);

/** The lists of a manifest that its runs share. */
type SharedLists = Pick<SessionManifest, 'inputs' | 'tables' | 'databaseFiles'>;

function checkRun(f: Fields, value: unknown, where: string, shared: SharedLists): SessionRun {
  const { tables } = shared;
  const run = f.object(
    value,
    where,
    ['number', 'program', 'argv', 'requestedThreads', 'queuedAt', 'query', 'subject', 'record', 'result', 'blocks', 'files'],
    ['task', 'title', 'dryRun', 'prints', 'group', 'queryFile', 'database', 'filteringDb', 'windowMasker', 'optionFiles', 'conffile', 'strategy', 'supplied', 'printed', 'madeOutputs'],
  );
  const at = (key: string) => `${where}.${key}`;
  const program = f.oneOf(run.program, at('program'), PROGRAM_IDS);
  const argv = f.list(run.argv, at('argv'), f.word);
  const strategy = f.optional(run, where, 'strategy', (v, w) => checkNamedFile(f, v, w));
  const supplied = f.optional(run, where, 'supplied', (v, w) => checkSupplied(f, v, w));
  const { roles, program: reads } = supplied.supplied ?? { roles: [], program };
  if (supplied.supplied !== undefined && (strategy.strategy === undefined || Object.hasOwn(run, 'prints') || (roles.includes('query') && Object.hasOwn(run, 'queryFile')))) {
    f.fail(at('supplied'), 'is given for a run that took no such input from a search strategy file');
  }
  const inputOf = (role: InputRole) => checkInput(f, run[role], at(role), role, reads, shared);
  const [query, subject] = [inputOf('query'), inputOf('subject')];
  const queryFile = f.optional(run, where, 'queryFile', (v, w): QueryFileSnapshot => {
    const file = checkOptionFile(f, v, w);
    return { ...file, flag: f.oneOf(file.flag, `${w}.flag`, ['-in_pssm', '-in_msa'] as const) };
  }).queryFile;
  const database = f.optional(run, where, 'database', (v, w) => checkDatabase(f, v, w, shared)).database;
  // The run's command, Edit Search and the names of its files read the first words of its argv (`argvParts`).
  let layout: readonly string[] = [];
  try {
    layout = buildArgv({
      program,
      ...(queryFile === undefined ? { queryName: query.name } : { queryFile }),
      ...(database === undefined ? { subjectName: subject.name } : { databaseName: database.name }),
      supplied: roles,
      parameters: [],
    });
  } catch {
    f.fail(at('database.name'), 'is not a name that -db can carry');
  }
  layout.forEach((word, k) => argv[k] === word || f.fail(at(`argv[${k}]`), `is ${shown(argv[k])}, not ${shown(word)}, as the run's program and inputs give it`));
  const recordsOf = (input: SessionInput) => tables[input.records - 1]!.records;
  if (queryFile !== undefined && recordsOf(query) > 0) f.fail(at('query.records'), `is not empty in a run of ${queryFile.flag}`);
  if (database !== undefined && recordsOf(subject) > 0) f.fail(at('subject.records'), 'is not empty in a run of -db');
  const prints = f.optional(run, where, 'prints', (v, w) => (isPrintedKind(v) ? v : f.fail(w, 'is not "help" or "version"')));
  const printed = f.optional(run, where, 'printed', f.count);
  if ('printed' in printed && !('prints' in prints)) f.fail(at('printed'), 'is given for a run that searched');
  const blocks = f.object(run.blocks, at('blocks'), REQUIRED_STREAMS, OPTIONAL_STREAMS);
  const checkedBlocks = Object.fromEntries(
    SESSION_STREAMS.filter((stream) => Object.hasOwn(blocks, stream)).map((stream) => [stream, f.count(blocks[stream], at(`blocks.${stream}`))]),
  ) as unknown as SessionBlocks;
  return {
    number: f.positive(run.number, at('number')),
    program,
    ...f.optional(run, where, 'task', (v, w) => (typeof v === 'string' && TASK.test(v) ? v : f.fail(w, 'is not the name of a task'))),
    ...f.optional(run, where, 'title', f.name),
    argv,
    requestedThreads: run.requestedThreads === 'auto' ? 'auto' : f.positive(run.requestedThreads, at('requestedThreads')),
    ...f.optional(run, where, 'dryRun', f.yes),
    ...prints,
    queuedAt: f.time(run.queuedAt, at('queuedAt')),
    ...f.optional(run, where, 'group', (v, w) => checkGroup(f, v, w)),
    query,
    ...(queryFile === undefined ? {} : { queryFile }),
    subject,
    ...(database === undefined ? {} : { database }),
    ...f.optional(run, where, 'filteringDb', (v, w) => checkDatabase(f, v, w, shared)),
    ...f.optional(run, where, 'windowMasker', (v, w): SessionCountsFile => {
      const file = f.object(v, w, ['name', 'size', 'lastModified', 'ends'], ['origin']);
      return {
        name: f.name(file.name, `${w}.name`),
        size: f.count(file.size, `${w}.size`),
        lastModified: f.time(file.lastModified, `${w}.lastModified`),
        ends: f.sha256(file.ends, `${w}.ends`),
        ...f.optional(file, w, 'origin', (o, p) => checkCountsOrigin(f, o, p)),
      };
    }),
    ...f.optional(run, where, 'optionFiles', (v, w) => f.list(v, w, (item, i) => checkOptionFile(f, item, i))),
    ...f.optional(run, where, 'conffile', (v, w) => {
      const { held, ...file } = f.object(v, w, ['name', 'fileName', 'size', 'sha256', 'held']);
      return { ...checkNamedFile(f, file, w), held: f.boolean(held, `${w}.held`) };
    }),
    ...strategy,
    ...supplied,
    record: checkRecord(f, run.record, at('record'), tables, { query: recordsOf(query), subject: recordsOf(subject) }),
    result: checkResult(f, run.result, at('result'), checkedBlocks),
    blocks: checkedBlocks,
    files: f.list(run.files, at('files'), (v, w): SessionRunFile => {
      const file = f.object(v, w, ['name', 'size'], ['option']);
      return {
        name: f.name(file.name, `${w}.name`),
        ...f.optional(file, w, 'option', (o, p) => (isRunFileOption(o) ? o : f.fail(p, 'is not an option that names a file of a run'))),
        size: f.count(file.size, `${w}.size`),
      };
    }),
    ...printed,
    ...f.optional(run, where, 'madeOutputs', f.positive),
  };
}

/** The mark of a file that the run read by the name of an option (`FileMark`). */
function checkOptionFile(f: Fields, value: unknown, where: string): OptionFileSnapshot {
  const file = f.object(value, where, ['flag', 'name', 'size', 'sha256']);
  return {
    flag: f.name(file.flag, `${where}.flag`),
    name: f.name(file.name, `${where}.name`),
    size: f.count(file.size, `${where}.size`),
    sha256: f.sha256(file.sha256, `${where}.sha256`),
  };
}

function checkNamedFile(f: Fields, value: unknown, where: string): NamedFileSnapshot {
  const file = f.object(value, where, ['name', 'fileName', 'size', 'sha256']);
  return {
    name: f.name(file.name, `${where}.name`),
    fileName: f.name(file.fileName, `${where}.fileName`),
    size: f.count(file.size, `${where}.size`),
    sha256: f.sha256(file.sha256, `${where}.sha256`),
  };
}

function checkResult(f: Fields, value: unknown, where: string, blocks: SessionBlocks): SessionResult {
  const result = f.object(value, where, ['hitCount', 'failed'], ['archiveLost']);
  const hitCount = f.count(result.hitCount, `${where}.hitCount`);
  if (hitCount > MOST_HSP_RECORDS || hitCount * HSP_RECORD_BYTES > blocks.hits) {
    f.fail(`${where}.hitCount`, `is ${hitCount}, more HSP records than the ${blocks.hits} bytes of block "hits" can hold`);
  }
  const seen = new Set<RunOutput>();
  const failed = f.list(result.failed, `${where}.failed`, (v, w) => {
    const item = f.object(v, w, ['output', 'error']);
    const output = f.oneOf<RunOutput>(item.output, `${w}.output`, [0, 4, 6, 7]);
    if (seen.has(output)) f.fail(`${w}.output`, `is ${output} a second time`);
    seen.add(output);
    if (blocks[OUTPUT_BLOCKS[output]] !== 0) f.fail(`${w}.output`, `is ${output}, but the run has no empty block "${OUTPUT_BLOCKS[output]}"`);
    return { output, error: f.place(item.error, `${w}.error`) };
  });
  const lost = f.optional(result, where, 'archiveLost', (v, w): NonNullable<SessionResult['archiveLost']> => {
    if (blocks.arch !== undefined) f.fail(w, 'is given, but the run has a block "arch"');
    const loss = f.object(v, w, ['reason'], ['error']);
    const reason = f.oneOf(loss.reason, `${w}.reason`, ['storage-full', 'failed'] as const);
    if (reason === 'failed') return { reason, error: f.place(loss.error, `${w}.error`) };
    if (Object.hasOwn(loss, 'error')) f.fail(`${w}.error`, 'is given for an archive that the storage had no room for');
    return { reason };
  });
  return { hitCount, failed, ...lost };
}

function checkGroup(f: Fields, value: unknown, where: string): SessionGroup {
  const group = f.object(value, where, ['index', 'position', 'size']);
  const position = f.positive(group.position, `${where}.position`);
  const size = f.positive(group.size, `${where}.size`);
  if (position > size) f.fail(`${where}.position`, `is ${position}, past the group's size ${size}`);
  return { index: f.positive(group.index, `${where}.index`), position, size };
}

function checkDatabase(f: Fields, value: unknown, where: string, { databaseFiles }: SharedLists): SessionDatabase {
  const db = f.object(value, where, ['name', 'kind', 'fileCount', 'totalBytes', 'files', 'taxdb', 'sqlite'], ['folder', 'blastdbEnv', 'filterFiles']);
  return {
    name: f.name(db.name, `${where}.name`),
    ...f.optional(db, where, 'folder', f.text),
    kind: f.oneOf(db.kind, `${where}.kind`, ['nucleotide', 'protein'] as const),
    fileCount: f.count(db.fileCount, `${where}.fileCount`),
    totalBytes: f.count(db.totalBytes, `${where}.totalBytes`),
    files: f.position(db.files, `${where}.files`, databaseFiles.length, 'lists of database files'),
    taxdb: f.boolean(db.taxdb, `${where}.taxdb`),
    sqlite: f.boolean(db.sqlite, `${where}.sqlite`),
    ...f.optional(db, where, 'blastdbEnv', f.text),
    ...f.optional(db, where, 'filterFiles', (v, w) =>
      f.list(v, w, (item, i) => checkOptionFile(f, item, i)),
    ),
  };
}

function checkCountsOrigin(f: Fields, value: unknown, where: string): CountsOrigin {
  const made = (value as { readonly kind?: unknown } | null)?.kind === 'made';
  const origin = f.object(value, where, ['kind', 'taxid', ...(made ? ['made'] : ['url', 'lastModified'])], ['sha256']);
  const taxid = Number.isInteger(origin.taxid) ? parseTaxid(String(origin.taxid)) : undefined;
  if (taxid === undefined) f.fail(`${where}.taxid`, 'is not a taxonomy ID');
  const known = f.optional(origin, where, 'sha256', f.sha256);
  if (made) {
    const at = `${where}.made`;
    const meta = f.object(origin.made, at, ['run', 'argv', 'inputs', 'engineBuild', 'madeAt']);
    if (!isCountsMadeMeta(meta)) f.fail(at, 'does not say how the counts were made');
    f.time(meta.madeAt, `${at}.madeAt`);
    return { kind: 'made', taxid, made: { ...meta, inputs: meta.inputs.map(({ name, size }) => ({ name, size })) }, ...known };
  }
  return {
    kind: f.oneOf(origin.kind, `${where}.kind`, ['downloaded'] as const),
    taxid,
    url: webAddress(f, origin.url, `${where}.url`),
    lastModified: f.text(origin.lastModified, `${where}.lastModified`),
    ...known,
  };
}

/** Run details names the site of the address. */
function webAddress(f: Fields, value: unknown, where: string): string {
  const url = f.text(value, where);
  try {
    if (new URL(url).protocol === 'https:') return url;
  } catch {
    // Not an address.
  }
  return f.fail(where, 'is not an https address');
}

function checkRecord(f: Fields, value: unknown, where: string, tables: readonly SessionTable[], own: Readonly<Record<InputRole, number>>): SessionRunRecord {
  const record = f.object(value, where, [], [
    'runtimePath',
    'threads',
    'fallbackReason',
    'engineBuild',
    'program',
    'runtimeGeneration',
    'memory',
    'subjectRetained',
    'messages',
    'shownIds',
    'windowMasker',
    'startedAt',
    'phaseTimes',
    'endedAt',
    'fileWait',
    'uncheckedFiles',
    'readRecords',
    'databaseListApplied',
  ]);
  const { readRecords } = f.optional(record, where, 'readRecords', (v, w) => {
    const read = f.object(v, w, [], ['query', 'subject']);
    return { ...f.optional(read, w, 'query', (t, p) => keysTable(f, t, p, tables)), ...f.optional(read, w, 'subject', (t, p) => keysTable(f, t, p, tables)) };
  });
  const searched = (role: InputRole) => (readRecords?.[role] === undefined ? own[role] : tables[readRecords[role] - 1]!.records);
  /** The engine gives the ID of each record that it read, and none for a database. */
  const shownTable = (role: InputRole): Read<number> => (v, w) => {
    const at = f.position(v, w, tables.length, 'record tables');
    const { records } = tables[at - 1]!;
    if (records !== searched(role)) f.fail(w, `is ${at}, a table of ${records} records, but the run searched ${searched(role)}`);
    return at;
  };
  const { shownIds } = f.optional(record, where, 'shownIds', (v, w) => {
    const ids = f.object(v, w, ['query', 'subject'], ['found']);
    return {
      query: shownTable('query')(ids.query, `${w}.query`),
      subject: shownTable('subject')(ids.subject, `${w}.subject`),
      ...f.optional(ids, w, 'found', (o, p): SessionFound => {
        const found = f.object(o, p, ['records', 'count']);
        const records = keysTable(f, found.records, `${p}.records`, tables);
        const count = f.positive(found.count, `${p}.count`);
        if (count !== tables[records - 1]!.records) f.fail(`${p}.count`, `is ${count}, but table ${records} has ${tables[records - 1]!.records} records`);
        return { records, count };
      }),
    };
  });
  const object = <T>(key: string, required: readonly string[], optional: readonly string[], read: (o: Record<string, unknown>, w: string) => T) =>
    f.optional(record, where, key, (v, w) => read(f.object(v, w, required, optional), w));
  return {
    ...f.optional(record, where, 'runtimePath', (v, w) => f.oneOf(v, w, ['threaded', 'serial', 'fake'] as const)),
    ...f.optional(record, where, 'threads', f.positive),
    ...f.optional(record, where, 'fallbackReason', f.text),
    ...f.optional(record, where, 'engineBuild', f.text),
    ...f.optional(record, where, 'program', (v, w) => f.oneOf(v, w, PROGRAM_IDS)),
    ...f.optional(record, where, 'runtimeGeneration', f.count),
    ...object('memory', ['linearBytesBefore', 'linearBytesAfter', 'instanceRuns'], [], (m, w) => ({
      linearBytesBefore: f.count(m.linearBytesBefore, `${w}.linearBytesBefore`),
      linearBytesAfter: f.count(m.linearBytesAfter, `${w}.linearBytesAfter`),
      instanceRuns: f.count(m.instanceRuns, `${w}.instanceRuns`),
    })),
    ...f.optional(record, where, 'subjectRetained', f.boolean),
    ...f.optional(record, where, 'messages', (v, w) => (isMessagePlace(v) ? v : f.fail(w, 'is not a place of messages'))),
    ...(shownIds === undefined ? {} : { shownIds }),
    ...object('windowMasker', ['name', 'size', 'sha256', 'ends', 'retained', 'loadMs'], ['origin'], (use, w): CountsUse & { readonly origin?: CountsOrigin } => {
      const { loadMs } = use;
      if (typeof loadMs !== 'number' || !Number.isFinite(loadMs) || loadMs < 0) f.fail(`${w}.loadMs`, 'is not a number of 0 or more');
      return {
        name: f.name(use.name, `${w}.name`),
        size: f.count(use.size, `${w}.size`),
        sha256: f.sha256(use.sha256, `${w}.sha256`),
        ends: f.sha256(use.ends, `${w}.ends`),
        retained: f.boolean(use.retained, `${w}.retained`),
        loadMs,
        ...f.optional(use, w, 'origin', (o, p) => checkCountsOrigin(f, o, p)),
      };
    }),
    ...f.optional(record, where, 'startedAt', f.time),
    ...object('phaseTimes', [], ['preparing', 'running', 'finalizing'], (times, w) => ({
      ...f.optional(times, w, 'preparing', f.time),
      ...f.optional(times, w, 'running', f.time),
      ...f.optional(times, w, 'finalizing', f.time),
    })),
    ...f.optional(record, where, 'endedAt', f.time),
    ...object('fileWait', ['from', 'to'], [], (wait, w) => ({ from: f.time(wait.from, `${w}.from`), to: f.time(wait.to, `${w}.to`) })),
    ...f.optional(record, where, 'uncheckedFiles', (v, w) => (Array.isArray(v) && v.length === 0 ? f.fail(w, 'names no file') : f.list(v, w, f.name))),
    ...(readRecords === undefined ? {} : { readRecords }),
    ...f.optional(record, where, 'databaseListApplied', f.boolean),
  } as SessionRunRecord;
}

/** The position of a table that has the lengths of its records. */
function keysTable(f: Fields, value: unknown, where: string, tables: readonly SessionTable[]): number {
  const at = f.position(value, where, tables.length, 'record tables');
  if (!tables[at - 1]!.lengths) f.fail(where, `is ${at}, a table without the lengths of its records`);
  return at;
}

/** What the run's search strategy file supplied (`RunSnapshot.supplied`). */
function checkSupplied(f: Fields, value: unknown, where: string): SuppliedInputs {
  const { roles, program, ...range } = f.object(value, where, ['roles', 'program'], ['queryRange']);
  const given = f.list(roles, `${where}.roles`, (v, w) => f.oneOf(v, w, ['query', 'subject'] as const));
  if (new Set(given).size !== given.length) f.fail(`${where}.roles`, 'names an input twice');
  if (range.queryRange !== undefined && !given.includes('query')) f.fail(`${where}.queryRange`, 'is given for a query that is not of the file');
  return {
    roles: given,
    program: f.oneOf(program, `${where}.program`, PROGRAM_IDS),
    ...f.optional(range, where, 'queryRange', (v, w) => {
      const letters = f.object(v, w, ['from'], ['to']);
      return { from: f.positive(letters.from, `${w}.from`), to: letters.to === undefined ? undefined : f.positive(letters.to, `${w}.to`) };
    }),
  };
}

function checkInput(f: Fields, value: unknown, where: string, inputRole: InputRole, program: ProgramId, { inputs, tables }: SharedLists): SessionInput {
  const input = f.object(value, where, ['name', 'text', 'records'], ['plainName', 'reader', 'assembled', 'from']);
  const records = keysTable(f, input.records, `${where}.records`, tables);
  const from = f.optional(input, where, 'from', (v, w) =>
    f.list(v, w, (item, i): InputPart => {
      const part = f.object(item, i, ['name', 'records', 'leftOut', 'leftOutCount']);
      const leftOutCount = f.count(part.leftOutCount, `${i}.leftOutCount`);
      return {
        name: f.name(part.name, `${i}.name`),
        records: f.count(part.records, `${i}.records`),
        leftOut: f.list(part.leftOut, `${i}.leftOut`, f.text),
        leftOutCount,
      };
    }),
  );
  if (from.from !== undefined) {
    const held = from.from.reduce((sum, part) => sum + part.records, 0);
    const listed = tables[records - 1]!.records;
    if (held !== listed) f.fail(`${where}.from`, `holds ${held} records, but table ${records} has ${listed}`);
  }
  const text = f.position(input.text, `${where}.text`, inputs.length, 'inputs');
  // Without its reader a text could not be compared with the records of the run.
  if (!Object.hasOwn(input, 'reader') && (inputs[text - 1]!.size > 0 || tables[records - 1]!.records > 0)) f.fail(`${where}.reader`, 'is missing for an input that is not empty');
  return {
    name: f.name(input.name, `${where}.name`),
    ...f.optional(input, where, 'plainName', f.name),
    text,
    records,
    ...f.optional(input, where, 'reader', (v, w): FastaReader => {
      const reader = f.object(v, w, ['program', 'role', 'dataLoaders', 'parseDeflines']);
      return {
        program: f.oneOf(reader.program, `${w}.program`, [program]),
        role: f.oneOf(reader.role, `${w}.role`, [inputRole]),
        dataLoaders: f.boolean(reader.dataLoaders, `${w}.dataLoaders`),
        parseDeflines: f.boolean(reader.parseDeflines, `${w}.parseDeflines`),
      };
    }),
    ...f.optional(input, where, 'assembled', f.yes),
    ...from,
  };
}

/** The 1-based position of the table of the records that a run searched for `role`, as `runInputRecords` has them. */
export const searchedTable = (run: SessionRun, role: InputRole): number => run.record.readRecords?.[role] ?? run[role].records;

/** The reader by which the engine read an input: that of the program which searched, which a search strategy file can name. */
export function readerOf(run: SessionRun, role: InputRole): FastaReader | undefined {
  const { reader } = run[role];
  return reader === undefined ? undefined : { ...reader, program: run.record.program ?? reader.program };
}

/** How many records a run searched for `role`: the one query of a PSSM or an alignment; undefined for a database, whose number the file does not say. */
export function searchedRecords({ tables }: Pick<SessionManifest, 'tables'>, run: SessionRun, role: InputRole): number | undefined {
  if (role === 'query' && run.queryFile !== undefined) return 1;
  return role === 'subject' && run.database !== undefined ? undefined : tables[searchedTable(run, role) - 1]!.records;
}

function deepFreeze<T>(value: T): T {
  if (typeof value === 'object' && value !== null && !Object.isFrozen(value)) {
    Object.freeze(value);
    for (const item of Object.values(value)) deepFreeze(item);
  }
  return value;
}


// --- the blocks, and the writer -------------------------------------------------------------------

/** A block that the page holds for all the runs (a text or a column of a record table, by its 1-based position), or one of a run. */
export type SessionBlock =
  | { readonly kind: 'input' | 'ids' | 'lengths'; readonly at: number }
  | { readonly kind: 'stream'; readonly run: number; readonly stream: SessionStream }
  | { readonly kind: 'found' | 'conffile' | 'printed'; readonly run: number }
  | { readonly kind: 'file'; readonly run: number; readonly file: number };

export interface PlacedBlock {
  /** The block's name in the file. */
  readonly name: string;
  readonly block: SessionBlock;
  readonly length: number;
}

/** The blocks of the inputs and of the record tables, in the file's order. */
export const sharedBlocks = ({ inputs, tables }: Pick<SessionManifest, 'inputs' | 'tables'>): readonly PlacedBlock[] => [
  ...inputs.flatMap(({ size, held }, k) => (held ? [{ name: `input${k + 1}`, block: { kind: 'input' as const, at: k + 1 }, length: size }] : [])),
  ...tables.flatMap(({ records, ids, lengths }, k) => [
    { name: `table${k + 1}.ids`, block: { kind: 'ids' as const, at: k + 1 }, length: ids },
    ...(lengths ? [{ name: `table${k + 1}.lengths`, block: { kind: 'lengths' as const, at: k + 1 }, length: records * 8 }] : []),
  ]),
];

/** The blocks of the run at `position` (from 1), in the file's order. */
export function runBlocks(run: SessionRun, position: number): readonly PlacedBlock[] {
  const placed = (name: string, block: SessionBlock, length: number): PlacedBlock => ({ name: `run${position}.${name}`, block, length });
  return [
    ...SESSION_STREAMS.flatMap((stream) => {
      const length = run.blocks[stream];
      return length === undefined ? [] : [placed(stream, { kind: 'stream', run: position, stream }, length)];
    }),
    ...(run.record.shownIds?.found === undefined ? [] : [placed('found', { kind: 'found', run: position }, run.record.shownIds.found.count * 8)]),
    ...(run.conffile?.held === true ? [placed('conffile', { kind: 'conffile', run: position }, run.conffile.size)] : []),
    ...(run.printed === undefined ? [] : [placed('printed', { kind: 'printed', run: position }, run.printed)]),
    ...run.files.map((file, k) => placed(`file${k + 1}`, { kind: 'file', run: position, file: k }, file.size)),
  ];
}

/** The blocks of a file after its manifest, in the file's order. */
export const sessionBlocks = (manifest: SessionManifest): readonly PlacedBlock[] => [...sharedBlocks(manifest), ...manifest.runs.flatMap((run, k) => runBlocks(run, k + 1))];

/** The bytes of these blocks: what a file holds before gzip, but for its manifest. */
export const sessionBytes = (manifest: SessionManifest): number => sessionBlocks(manifest).reduce((sum, { length }) => sum + length, 0);

/** The most bytes of a block that the writer asks for at once. */
export const SESSION_READ_BYTES = 1024 * 1024;

/**
 * The bytes of a session file before gzip, in pieces. `read` gives the bytes [start, end) of a block, at most
 * SESSION_READ_BYTES at once and in order, so that no block is held twice. The manifest is that of
 * `sessionToSave`, whose runs passed the checks of the blocks.
 */
export async function* writeSession(
  manifest: SessionManifest,
  read: (block: PlacedBlock, start: number, end: number) => Promise<Uint8Array>,
  limits: SessionLimits = SESSION_LIMITS,
): AsyncGenerator<Uint8Array, void, void> {
  const checked = checkManifest(manifest, limits);
  const text = new TextEncoder();
  const lists = text.encode(JSON.stringify(checked));
  if (lists.length > limits.manifestBytes) {
    throw new SessionFileError(`The session cannot be saved: its list of runs takes ${lists.length} bytes, more than the ${limits.manifestBytes} of a session file.`);
  }
  const lineEnd = text.encode('\n');
  yield text.encode(`${SESSION_CONTAINER} ${SESSION_CONTAINER_VERSION}\n${MANIFEST_BLOCK} ${lists.length}\n`);
  yield lists;
  yield lineEnd;
  for (const block of sessionBlocks(checked)) {
    yield text.encode(`${block.name} ${block.length}\n`);
    for (let start = 0; start < block.length; start += SESSION_READ_BYTES) {
      const end = Math.min(block.length, start + SESSION_READ_BYTES);
      const bytes = await read(block, start, end);
      if (bytes.length !== end - start) throw new Error(`block ${block.name} gave ${bytes.length} bytes for [${start}, ${end})`);
      yield bytes;
    }
    yield lineEnd;
  }
  yield text.encode(`${SESSION_END}\n`);
}

/** The name of a session file saved at `time` (local time); it never names an input. */
export function sessionFileName(time: number): string {
  const date = new Date(time);
  const two = (n: number) => String(n).padStart(2, '0');
  const day = `${date.getFullYear()}${two(date.getMonth() + 1)}${two(date.getDate())}`;
  return `losat-session-${day}-${two(date.getHours())}${two(date.getMinutes())}${two(date.getSeconds())}.losat-session.gz`;
}
