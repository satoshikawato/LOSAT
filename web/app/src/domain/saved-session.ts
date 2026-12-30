// Session files (design §12.2; the format: docs/web/session_file.md). A session file holds the completed searches of a
// working session as the session itself holds them: what each searched (its RunSnapshot, with the text of its inputs unless
// that was left out), what happened (its RunRecord), every output that the Data worker stores of it (its archive included, so
// that a loaded run can still make other formats) and the files that it made, byte for byte. What a run only names, it only
// names too: a database, a counts file, a registry file, a search strategy, a PSSM. It never holds the IDs of runs, revisions
// or sources: references inside the file are positions in it, and an input or a record table that several runs share is in it
// once.
//
// The container, before gzip: a first line naming it and its version, then blocks "<name> <length>\n" + <length bytes> +
// "\n" in a fixed order (the manifest, the inputs, the record tables, the blocks of each run), then an end line. This module
// has the types, the checks of a manifest (the same on saving and on loading, so that a saved file always loads) and the
// writer; saved-session-reader.ts reads a container, saved-session-parts.ts gathers what the page holds of it,
// saved-session-runs.ts turns runs into a manifest and back, and saved-hsp-records.ts checks the records of a loaded run.
import {
  isMessagePlace,
  isOutputPlace,
  isPrintedKind,
  type CountsUse,
  type FastaReader,
  type OutputPlace,
  type ProgramId,
  type RunFileOption,
  type RunOutput,
} from 'losat/domain';
import type { CountsOrigin } from './counts';
import { MAX_FASTA_BYTES } from './dataset';
import { PROGRAMS } from './programs';
import type { DatabaseSnapshot, InputPart, NamedFileSnapshot, OptionFileSnapshot, QueryFileSnapshot, RunRecord, RunSnapshot } from './run';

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
/** The block of each output of a run (`FailedOutput.output`). */
const OUTPUT_STREAM: Readonly<Record<RunOutput, SessionStream>> = { 0: 'out0', 6: 'out6', 7: 'out7', 4: 'outcustom' };

const MiB = 1024 * 1024;

/** What a session file may hold; a file over any limit is refused, and a session over one is not saved. */
export interface SessionLimits {
  /** Bytes of the manifest block. */
  readonly manifestBytes: number;
  /** Bytes of one input, and of the IDs of one record table: no search has more. */
  readonly inputBytes: number;
  /** Bytes of the files that the runs made and of the texts that they printed, together: the page holds them in memory. */
  readonly pageBytes: number;
  /** Bytes of the first line, a block header line and the end line, without the line end. */
  readonly lineBytes: number;
  readonly runs: number;
  readonly argvWords: number;
  readonly argvWordChars: number;
  readonly titleChars: number;
  /** Names of files, inputs and databases. */
  readonly nameChars: number;
  /** Record IDs in the manifest. */
  readonly idChars: number;
  /** The app's version and build, an engine build, a fallback reason, a URL. */
  readonly textChars: number;
  /** Parts of one input, files of a database or of options, files that a run made. */
  readonly parts: number;
}

export const SESSION_LIMITS: SessionLimits = Object.freeze({
  manifestBytes: 64 * MiB,
  inputBytes: MAX_FASTA_BYTES,
  pageBytes: 256 * MiB,
  lineBytes: 64,
  runs: 1000,
  argvWords: 1000,
  argvWordChars: 10_000,
  titleChars: 10_000,
  nameChars: 1000,
  idChars: 10_000,
  textChars: 10_000,
  parts: 10_000,
});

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
  readonly reader?: FastaReader;
  readonly assembled?: true;
  readonly from?: readonly InputPart[];
}

/** A database of a run: DatabaseSnapshot without the number of the run that made it, which the file does not hold. */
export type SessionDatabase = Omit<DatabaseSnapshot, 'madeBy'>;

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
  readonly shownIds?: Pick<NonNullable<RunRecord['shownIds']>, 'foundIds' | 'subjectLengths'> & { readonly query: number; readonly subject: number };
};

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
  readonly conffile?: NamedFileSnapshot;
  readonly strategy?: NamedFileSnapshot;
  readonly record: SessionRunRecord;
  readonly result: SessionResult;
  /** Bytes of each stored stream of the run. */
  readonly blocks: SessionBlocks;
  readonly files: readonly SessionRunFile[];
  /** Bytes of the text that the run printed in place of a search (`RunRecord.printed`). */
  readonly printed?: number;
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
  readonly runs: readonly SessionRun[];
}

/** A session file that is refused: the message says what is wrong and where (English, for the screen). */
export class SessionFileError extends Error {
  override readonly name = 'SessionFileError';
}

// --- the checks ----------------------------------------------------------------------------------

const PROGRAM_IDS: readonly ProgramId[] = PROGRAMS.map((program) => program.id);
const SHA256 = /^[0-9a-f]{64}$/;
/** A task becomes part of the names of files (`exportPrefix`): the words that the engine's tasks are made of. */
const TASK = /^[a-z0-9][a-z0-9_-]{0,63}$/i;
const RUN_FILE_OPTIONS: readonly RunFileOption[] = ['logfile', 'export_search_strategy', 'out_pssm', 'out_ascii_pssm'];

type Read<T> = (value: unknown, where: string) => T;

/** Checks fields of one JSON block and names the field that fails ("runs[1].query.sha256"). */
class Fields {
  constructor(
    private readonly block: string,
    readonly limits: SessionLimits,
  ) {}

  fail(where: string, problem: string): never {
    throw new SessionFileError(`The session file's ${this.block} is not valid: ${where} ${problem}.`);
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

  readonly positive: Read<number> = (value, where) => {
    const n = this.count(value, where);
    if (n === 0) this.fail(where, 'is 0, not 1 or more');
    return n;
  };

  text(value: unknown, where: string, maxChars: number, allowEmpty = true): string {
    if (typeof value !== 'string') this.fail(where, 'is not text');
    if (value.length > maxChars) this.fail(where, `is longer than ${maxChars} characters`);
    if (!allowEmpty && value.trim() === '') this.fail(where, 'is empty');
    return value;
  }

  readonly words: Read<string> = (value, where) => this.text(value, where, this.limits.textChars);
  readonly name: Read<string> = (value, where) => this.text(value, where, this.limits.nameChars, false);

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

  array(value: unknown, where: string, maxItems: number): readonly unknown[] {
    if (!Array.isArray(value)) this.fail(where, 'is not a list');
    if (value.length > maxItems) this.fail(where, `has more than ${maxItems} items`);
    return value;
  }

  list<T>(value: unknown, where: string, maxItems: number, read: Read<T>): readonly T[] {
    return this.array(value, where, maxItems).map((item, i) => read(item, `${where}[${i}]`));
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
  f.object(top, 'the manifest', ['format', 'schema', 'app', 'savedAt', 'inputs', 'tables', 'runs']);
  const app = f.object(top.app, 'app', ['version', 'build']);
  const checkedApp = { version: f.words(app.version, 'app.version'), build: f.words(app.build, 'app.build') };
  const savedAt = f.count(top.savedAt, 'savedAt');
  const inputs = f.list(top.inputs, 'inputs', limits.runs * 2, (v, w): SessionText => {
    const text = f.object(v, w, ['sha256', 'size', 'held']);
    return { sha256: f.sha256(text.sha256, `${w}.sha256`), size: f.atMost(text.size, `${w}.size`, limits.inputBytes), held: f.boolean(text.held, `${w}.held`) };
  });
  // An input has the table of its own records, and that of the engine's reading and of the shown IDs where they differ.
  const tables = f.list(top.tables, 'tables', limits.runs * 6, (v, w): SessionTable => {
    const table = f.object(v, w, ['records', 'ids', 'lengths']);
    const ids = f.atMost(table.ids, `${w}.ids`, limits.inputBytes);
    const records = f.count(table.records, `${w}.records`);
    if (records > ids || (records === 0 && ids > 0)) f.fail(`${w}.records`, `is ${records}, which ${ids} bytes of IDs cannot be`);
    return { records, ids, lengths: f.boolean(table.lengths, `${w}.lengths`) };
  });
  const runs = f.array(top.runs, 'runs', limits.runs);
  if (runs.length === 0) f.fail('runs', 'is empty: the file holds no runs');
  const checkedRuns: SessionRun[] = [];
  let pageBytes = 0;
  let storedBytes = 0;
  for (const [k, run] of runs.entries()) {
    const checked = checkRun(f, run, `runs[${k}]`, inputs, tables);
    pageBytes += checked.files.reduce((sum, file) => sum + file.size, checked.printed ?? 0);
    if (pageBytes > limits.pageBytes) f.fail(`runs[${k}]`, `brings the files that the runs made to more than ${limits.pageBytes} bytes`);
    storedBytes += storedBytesOf(checked);
    if (!Number.isSafeInteger(storedBytes)) f.fail(`runs[${k}].blocks`, 'brings the outputs of the runs to 2^53 bytes or more');
    checkedRuns.push(checked);
  }
  return deepFreeze({ format: SESSION_FORMAT, schema: SESSION_SCHEMA, app: checkedApp, savedAt, inputs, tables, runs: checkedRuns });
}

/** The bytes that a run's stored streams take, for the check of the free storage before a load. */
export const storedBytesOf = (run: Pick<SessionRun, 'blocks'>): number => SESSION_STREAMS.reduce((sum, stream) => sum + (run.blocks[stream] ?? 0), 0);

function checkRun(f: Fields, value: unknown, where: string, inputs: readonly SessionText[], tables: readonly SessionTable[]): SessionRun {
  const { limits } = f;
  const run = f.object(
    value,
    where,
    ['number', 'program', 'argv', 'requestedThreads', 'queuedAt', 'query', 'subject', 'record', 'result', 'blocks', 'files'],
    ['task', 'title', 'dryRun', 'prints', 'group', 'queryFile', 'database', 'filteringDb', 'windowMasker', 'optionFiles', 'conffile', 'strategy', 'printed'],
  );
  const at = (key: string) => `${where}.${key}`;
  const program = f.oneOf(run.program, at('program'), PROGRAM_IDS);
  const argv = f.list(run.argv, at('argv'), limits.argvWords, (word, i) => f.text(word, i, limits.argvWordChars));
  const query = checkInput(f, run.query, at('query'), inputs, tables);
  const subject = checkInput(f, run.subject, at('subject'), inputs, tables);
  const queryFile = f.optional(run, where, 'queryFile', (v, w): QueryFileSnapshot => {
    const file = checkOptionFile(f, v, w);
    return { ...file, flag: f.oneOf(file.flag, `${w}.flag`, ['-in_pssm', '-in_msa'] as const) };
  }).queryFile;
  const database = f.optional(run, where, 'database', (v, w) => checkDatabase(f, v, w)).database;
  // A run is shown under the names of its argv. A run of a search strategy file may take an input from the file instead.
  if (argv[0] !== program) f.fail(at('argv'), `does not begin with "${program}"`);
  const named = (flag: string, name: string, what: string) => {
    const k = argv.indexOf(flag);
    if (k < 0 ? run.strategy === undefined && run.prints === undefined : argv[k + 1] !== name) f.fail(at('argv'), `does not give the ${what}'s name ${quoted(name)} after ${flag}`);
  };
  named(queryFile?.flag ?? '-query', queryFile?.name ?? query.name, 'query');
  if (database === undefined) named('-subject', subject.name, 'subject');
  else if (!argv.includes('-db') && run.strategy === undefined) f.fail(at('argv'), 'has no -db in a run of a database');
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
    ...f.optional(run, where, 'title', (v, w) => f.text(v, w, limits.titleChars, false)),
    argv,
    requestedThreads: run.requestedThreads === 'auto' ? 'auto' : f.positive(run.requestedThreads, at('requestedThreads')),
    ...f.optional(run, where, 'dryRun', f.yes),
    ...prints,
    queuedAt: f.count(run.queuedAt, at('queuedAt')),
    ...f.optional(run, where, 'group', (v, w) => checkGroup(f, v, w)),
    query,
    ...(queryFile === undefined ? {} : { queryFile }),
    subject,
    ...(database === undefined ? {} : { database }),
    ...f.optional(run, where, 'filteringDb', (v, w) => checkDatabase(f, v, w)),
    ...f.optional(run, where, 'windowMasker', (v, w): SessionCountsFile => {
      const file = f.object(v, w, ['name', 'size', 'lastModified', 'ends'], ['origin']);
      return {
        name: f.name(file.name, `${w}.name`),
        size: f.count(file.size, `${w}.size`),
        lastModified: f.count(file.lastModified, `${w}.lastModified`),
        ends: f.sha256(file.ends, `${w}.ends`),
        ...f.optional(file, w, 'origin', (o, p) => checkCountsOrigin(f, o, p)),
      };
    }),
    ...f.optional(run, where, 'optionFiles', (v, w) => f.list(v, w, limits.parts, (item, i) => checkOptionFile(f, item, i))),
    ...f.optional(run, where, 'conffile', (v, w) => checkNamedFile(f, v, w)),
    ...f.optional(run, where, 'strategy', (v, w) => checkNamedFile(f, v, w)),
    record: checkRecord(f, run.record, at('record'), tables, recordsOf(subject)),
    result: checkResult(f, run.result, at('result'), checkedBlocks),
    blocks: checkedBlocks,
    files: f.list(run.files, at('files'), limits.parts, (v, w): SessionRunFile => {
      const file = f.object(v, w, ['name', 'size'], ['option']);
      return {
        name: f.name(file.name, `${w}.name`),
        ...f.optional(file, w, 'option', (o, p) => f.oneOf(o, p, RUN_FILE_OPTIONS)),
        size: f.count(file.size, `${w}.size`),
      };
    }),
    ...printed,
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
  const failed = f.list(result.failed, `${where}.failed`, 4, (v, w) => {
    const item = f.object(v, w, ['output', 'error']);
    const output = f.oneOf<RunOutput>(item.output, `${w}.output`, [0, 4, 6, 7]);
    if (seen.has(output)) f.fail(`${w}.output`, `is ${output} a second time`);
    seen.add(output);
    if (blocks[OUTPUT_STREAM[output]] !== 0) f.fail(`${w}.output`, `is ${output}, but the run has no empty block "${OUTPUT_STREAM[output]}"`);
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

function checkDatabase(f: Fields, value: unknown, where: string): SessionDatabase {
  const db = f.object(value, where, ['name', 'kind', 'fileCount', 'totalBytes', 'files', 'taxdb', 'sqlite'], ['folder', 'blastdbEnv', 'filterFiles']);
  return {
    name: f.name(db.name, `${where}.name`),
    ...f.optional(db, where, 'folder', f.words),
    kind: f.oneOf(db.kind, `${where}.kind`, ['nucleotide', 'protein'] as const),
    fileCount: f.count(db.fileCount, `${where}.fileCount`),
    totalBytes: f.count(db.totalBytes, `${where}.totalBytes`),
    files: f.list(db.files, `${where}.files`, f.limits.parts, (item, i) => {
      const file = f.object(item, i, ['name', 'size', 'lastModified']);
      return { name: f.name(file.name, `${i}.name`), size: f.count(file.size, `${i}.size`), lastModified: f.count(file.lastModified, `${i}.lastModified`) };
    }),
    taxdb: f.boolean(db.taxdb, `${where}.taxdb`),
    sqlite: f.boolean(db.sqlite, `${where}.sqlite`),
    ...f.optional(db, where, 'blastdbEnv', f.words),
    ...f.optional(db, where, 'filterFiles', (v, w) =>
      f.list(v, w, f.limits.parts, (item, i) => checkOptionFile(f, item, i)),
    ),
  };
}

function checkCountsOrigin(f: Fields, value: unknown, where: string): CountsOrigin {
  const known = (origin: Record<string, unknown>) => f.optional(origin, where, 'sha256', f.sha256);
  if ((value as { readonly kind?: unknown } | null)?.kind === 'made') {
    const origin = f.object(value, where, ['kind', 'taxid', 'made'], ['sha256']);
    const at = `${where}.made`;
    const made = f.object(origin.made, at, ['run', 'argv', 'inputs', 'engineBuild', 'madeAt']);
    return {
      kind: 'made',
      taxid: f.count(origin.taxid, `${where}.taxid`),
      made: {
        run: f.count(made.run, `${at}.run`),
        argv: f.list(made.argv, `${at}.argv`, f.limits.argvWords, (word, i) => f.text(word, i, f.limits.argvWordChars)),
        inputs: f.list(made.inputs, `${at}.inputs`, f.limits.parts, (v, w) => {
          const input = f.object(v, w, ['name', 'size']);
          return { name: f.name(input.name, `${w}.name`), size: f.count(input.size, `${w}.size`) };
        }),
        engineBuild: f.words(made.engineBuild, `${at}.engineBuild`),
        madeAt: f.count(made.madeAt, `${at}.madeAt`),
      },
      ...known(origin),
    };
  }
  const origin = f.object(value, where, ['kind', 'taxid', 'url', 'lastModified'], ['sha256']);
  return {
    kind: f.oneOf(origin.kind, `${where}.kind`, ['downloaded'] as const),
    taxid: f.count(origin.taxid, `${where}.taxid`),
    url: f.words(origin.url, `${where}.url`),
    lastModified: f.words(origin.lastModified, `${where}.lastModified`),
    ...known(origin),
  };
}

function checkRecord(f: Fields, value: unknown, where: string, tables: readonly SessionTable[], ownSubjects: number): SessionRunRecord {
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
    'readRecords',
    'databaseListApplied',
  ]);
  const table = (v: unknown, w: string) => f.position(v, w, tables.length, 'record tables');
  const { readRecords } = f.optional(record, where, 'readRecords', (v, w) => {
    const read = f.object(v, w, [], ['query', 'subject']);
    return { ...f.optional(read, w, 'query', (t, p) => keysTable(f, t, p, tables)), ...f.optional(read, w, 'subject', (t, p) => keysTable(f, t, p, tables)) };
  });
  const subjects = readRecords?.subject === undefined ? ownSubjects : tables[readRecords.subject - 1]!.records;
  /** Values of subject records, by their positions. */
  const bySubject = <T>(read: Read<T>): Read<Readonly<Record<number, T>>> => (v, w) => {
    const values = f.object(v, w, [], Object.keys((v ?? {}) as object));
    return Object.fromEntries(
      Object.entries(values).map(([key, one]) => {
        if (!/^(0|[1-9]\d{0,9})$/.test(key) || Number(key) >= subjects) f.fail(w, `names subject record ${quoted(key)}, but the run has ${subjects}`);
        return [key, read(one, `${w}.${key}`)];
      }),
    );
  };
  const { shownIds } = f.optional(record, where, 'shownIds', (v, w) => {
    const ids = f.object(v, w, ['query', 'subject'], ['foundIds', 'subjectLengths']);
    return {
      query: table(ids.query, `${w}.query`),
      subject: table(ids.subject, `${w}.subject`),
      ...f.optional(ids, w, 'foundIds', bySubject((id, p) => f.text(id, p, f.limits.idChars))),
      ...f.optional(ids, w, 'subjectLengths', bySubject(f.count)),
    };
  });
  const object = <T>(key: string, required: readonly string[], optional: readonly string[], read: (o: Record<string, unknown>, w: string) => T) =>
    f.optional(record, where, key, (v, w) => read(f.object(v, w, required, optional), w));
  return {
    ...f.optional(record, where, 'runtimePath', (v, w) => f.oneOf(v, w, ['threaded', 'serial', 'fake'] as const)),
    ...f.optional(record, where, 'threads', f.positive),
    ...f.optional(record, where, 'fallbackReason', f.words),
    ...f.optional(record, where, 'engineBuild', f.words),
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
    ...f.optional(record, where, 'startedAt', f.count),
    ...object('phaseTimes', [], ['preparing', 'running', 'finalizing'], (times, w) => ({
      ...f.optional(times, w, 'preparing', f.count),
      ...f.optional(times, w, 'running', f.count),
      ...f.optional(times, w, 'finalizing', f.count),
    })),
    ...f.optional(record, where, 'endedAt', f.count),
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

function checkInput(f: Fields, value: unknown, where: string, inputs: readonly SessionText[], tables: readonly SessionTable[]): SessionInput {
  const input = f.object(value, where, ['name', 'text', 'records'], ['plainName', 'reader', 'assembled', 'from']);
  const records = keysTable(f, input.records, `${where}.records`, tables);
  const from = f.optional(input, where, 'from', (v, w) =>
    f.list(v, w, f.limits.parts, (item, i): InputPart => {
      const part = f.object(item, i, ['name', 'records', 'leftOut', 'leftOutCount']);
      const leftOutCount = f.count(part.leftOutCount, `${i}.leftOutCount`);
      return {
        name: f.name(part.name, `${i}.name`),
        records: f.count(part.records, `${i}.records`),
        leftOut: f.list(part.leftOut, `${i}.leftOut`, Math.min(leftOutCount, f.limits.parts), (id, p) => f.text(id, p, f.limits.idChars)),
        leftOutCount,
      };
    }),
  );
  if (from.from !== undefined) {
    const held = from.from.reduce((sum, part) => sum + part.records, 0);
    const listed = tables[records - 1]!.records;
    if (held !== listed) f.fail(`${where}.from`, `holds ${held} records, but table ${records} has ${listed}`);
  }
  return {
    name: f.name(input.name, `${where}.name`),
    ...f.optional(input, where, 'plainName', f.name),
    text: f.position(input.text, `${where}.text`, inputs.length, 'inputs'),
    records,
    ...f.optional(input, where, 'reader', (v, w): FastaReader => {
      const reader = f.object(v, w, ['program', 'role', 'dataLoaders', 'parseDeflines']);
      return {
        program: f.oneOf(reader.program, `${w}.program`, PROGRAM_IDS),
        role: f.oneOf(reader.role, `${w}.role`, ['query', 'subject'] as const),
        dataLoaders: f.boolean(reader.dataLoaders, `${w}.dataLoaders`),
        parseDeflines: f.boolean(reader.parseDeflines, `${w}.parseDeflines`),
      };
    }),
    ...f.optional(input, where, 'assembled', f.yes),
    ...from,
  };
}

/**
 * How many records a run searched for `role`: those that the engine read, or the one query of a PSSM or an alignment; undefined
 * where the file does not say it: of a database, and of an input that a search strategy file gave.
 */
export function searchedRecords({ tables }: SessionManifest, run: SessionRun, role: 'query' | 'subject'): number | undefined {
  if (role === 'query' && run.queryFile !== undefined) return 1;
  if (role === 'subject' && run.database !== undefined) return undefined;
  const { records } = tables[(run.record.readRecords?.[role] ?? run[role].records) - 1]!;
  return records === 0 && run.strategy !== undefined ? undefined : records;
}

function deepFreeze<T>(value: T): T {
  if (typeof value === 'object' && value !== null && !Object.isFrozen(value)) {
    Object.freeze(value);
    for (const item of Object.values(value)) deepFreeze(item);
  }
  return value;
}

/** Text of the file in a message: quoted, its first 40 characters, controls escaped. */
export const quoted = (text: string): string => JSON.stringify(text.length > 40 ? `${text.slice(0, 40)}…` : text);

// --- the blocks, and the writer -------------------------------------------------------------------

/** A block that the page holds for all the runs (a text or a column of a record table, by its 1-based position), or one of a run. */
export type SessionBlock =
  | { readonly kind: 'input' | 'ids' | 'lengths'; readonly at: number }
  | { readonly kind: 'stream'; readonly run: number; readonly stream: SessionStream }
  | { readonly kind: 'printed'; readonly run: number }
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
    ...(run.printed === undefined ? [] : [placed('printed', { kind: 'printed', run: position }, run.printed)]),
    ...run.files.map((file, k) => placed(`file${k + 1}`, { kind: 'file', run: position, file: k }, file.size)),
  ];
}

/** The most bytes of a block that the writer asks for at once. */
export const SESSION_READ_BYTES = 1024 * 1024;

/**
 * The bytes of a session file before gzip, in pieces. `read` gives the bytes [start, end) of a block, at most
 * SESSION_READ_BYTES at once and in order, so that no block is held twice. The manifest passes the checks of a loaded file
 * first, so that nothing is written of a session that could not be loaded again.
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
  for (const block of [...sharedBlocks(checked), ...checked.runs.flatMap((run, k) => runBlocks(run, k + 1))]) {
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

/** Whether bytes begin as gzip data does (RFC 1952: 0x1f 0x8b). */
export const isGzip = (head: Uint8Array): boolean => head.length >= 2 && head[0] === 0x1f && head[1] === 0x8b;
