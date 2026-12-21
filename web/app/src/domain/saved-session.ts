// Session files (design §12.2; the format: docs/web/session_file.md). A session file holds the completed searches of a
// working session: what each searched (its RunSnapshot without the bytes of its inputs), what happened (its RunRecord),
// every output that the Data worker stores of it (its archive included, so that a loaded run can still make other
// formats) and the files that it made, byte for byte; and, when chosen, the candidates and their notes. It never holds
// the input FASTA, a database, a counts file, a registry file, or the IDs of runs, revisions or sources: references
// inside the file are positions in it, and each file that a run read is named by its size or its SHA-256, so that the
// same file can be told when it is chosen again.
//
// The container, before gzip: a first line naming it and its version, then blocks "<name> <length>\n" + <length bytes> +
// "\n" in a fixed order (the manifest, the blocks of each run, the candidates when included), then an end line. This
// module has the types, the checks of a manifest and of the candidates (the same on saving and on loading, so that a
// saved file always loads) and the writer; saved-session-reader.ts reads a container, and saved-hsp-records.ts checks the
// HSP records of a loaded run.
import {
  isMessagePlace,
  isOutputPlace,
  isPrintedKind,
  type CountsUse,
  type OutputPlace,
  type ProgramId,
  type RunFileOption,
  type RunOutput,
} from 'losat/domain';
import type { CountsOrigin } from './counts';
import { PROGRAMS } from './programs';
import type { ConffileSnapshot, DatabaseSnapshot, InputPart, QueryFileSnapshot, RunRecord, RunSnapshot } from './run';

export const SESSION_CONTAINER = 'LOSAT-WEB-SESSION';
export const SESSION_CONTAINER_VERSION = 1;
export const SESSION_END = 'LOSAT-WEB-SESSION-END';
export const SESSION_FORMAT = 'losat-web-session';
export const SESSION_SCHEMA = 1;
export const SESSION_MIME = 'application/gzip';
export const MANIFEST_BLOCK = 'manifest';
export const CANDIDATES_BLOCK = 'candidates';

/**
 * The stored streams of a run, in the file's order, by the names of their blocks: outfmt 0, 6 and 7, the output of the
 * argv's own -outfmt, the archive, the HSP records and the diagnostics. A run has the two in the middle where it wrote them.
 */
export const SESSION_STREAMS = Object.freeze(['out0', 'out6', 'out7', 'outcustom', 'arch', 'hits', 'diagnostics'] as const);
export type SessionStream = (typeof SESSION_STREAMS)[number];
/** The streams that every run has. */
const REQUIRED_STREAMS: readonly SessionStream[] = ['out0', 'out6', 'out7', 'hits', 'diagnostics'];
const OPTIONAL_STREAMS: readonly SessionStream[] = ['outcustom', 'arch'];
export type SessionBlocks = Readonly<Record<'out0' | 'out6' | 'out7' | 'hits' | 'diagnostics', number> & Partial<Record<'outcustom' | 'arch', number>>>;
/** The block of each output of a run (`FailedOutput.output`). */
const OUTPUT_STREAM: Readonly<Record<RunOutput, SessionStream>> = { 0: 'out0', 6: 'out6', 7: 'out7', 4: 'outcustom' };

const MiB = 1024 * 1024;

/** What a session file may hold; a file over any limit is refused, and a session over one is not saved. */
export interface SessionLimits {
  /** Bytes of the manifest block and of the candidates block. */
  readonly manifestBytes: number;
  readonly candidatesBytes: number;
  /** Bytes of the blocks that the page holds in memory: the files that the runs made and the texts that they printed, together. */
  readonly pageBytes: number;
  /** Bytes of the first line, a block header line and the end line, without the line end. */
  readonly lineBytes: number;
  readonly runs: number;
  readonly argvWords: number;
  readonly argvWordChars: number;
  readonly titleChars: number;
  /** Names of files, inputs and databases. */
  readonly nameChars: number;
  /** Record IDs. */
  readonly idChars: number;
  readonly noteChars: number;
  /** The app's version and build, an engine build, a fallback reason, a URL. */
  readonly textChars: number;
  /** Parts of one input, filter files of a database, files that a run made. */
  readonly parts: number;
  readonly candidates: number;
}

export const SESSION_LIMITS: SessionLimits = Object.freeze({
  manifestBytes: 64 * MiB,
  candidatesBytes: 64 * MiB,
  pageBytes: 256 * MiB,
  lineBytes: 64,
  runs: 1000,
  argvWords: 1000,
  argvWordChars: 10_000,
  titleChars: 10_000,
  nameChars: 1000,
  idChars: 10_000,
  noteChars: 100_000,
  textChars: 10_000,
  parts: 10_000,
  candidates: 1_000_000,
});

/** The columns of the typed table of HSP records are of 32 bits (domain/hsp-table.ts), as are the engine's counts. */
export const MOST_HSP_RECORDS = 0x7fff_ffff;
/** Every HSP record has 19 fields (docs/web/abi_v2.md §8), whose names, quotes and commas alone take more than 200 bytes. */
const HSP_RECORD_BYTES = 200;

// --- the manifest and the candidates -------------------------------------------------------------

export interface SessionApp {
  readonly version: string;
  /** The git commit of the build (short SHA), or "unknown". */
  readonly build: string;
}

/** The records of an input, as columns: element `k` is the record at position `k` (`q_idx`, `s_idx`). */
export interface SessionRecords {
  readonly id: readonly string[];
  readonly length: readonly number[];
}

/** An input of a run: InputSnapshot without its bytes, its revisions and the places of its records in the bytes. */
export interface SessionInput {
  /** The name passed as -query / -subject. */
  readonly name: string;
  /** Lower-case hex SHA-256 of the engine input. */
  readonly sha256: string;
  /** Bytes of the engine input. */
  readonly size: number;
  readonly records: SessionRecords;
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
  readonly origin?: CountsOrigin;
}

/**
 * The RunRecord of a completed run, without what a completed run does not have (`error`, `diagnostics`) and without what
 * the file holds as blocks (`runFiles`, `printed`).
 */
export type SessionRunRecord = Omit<RunRecord, 'error' | 'diagnostics' | 'runFiles' | 'printed' | 'readRecords'> & {
  readonly readRecords?: { readonly query?: SessionRecords; readonly subject?: SessionRecords };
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
  readonly conffile?: ConffileSnapshot;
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
  /** The file has a candidates block. */
  readonly candidates: boolean;
  readonly runs: readonly SessionRun[];
}

/** A candidate and its note, one item of the candidates block. */
export interface SessionCandidate {
  /** 1-based position of the run in the file's `runs`. */
  readonly run: number;
  /** The HSP: its query record (`q_idx`), its round (0 without rounds) and its rank within them. */
  readonly query: number;
  readonly round: number;
  readonly rank: number;
  /** The record of the HSP that the candidate is of. */
  readonly role: 'query' | 'subject';
  readonly region: 'hit' | 'flanked' | 'whole';
  readonly flanks: { readonly left: number; readonly right: number };
  readonly note: string;
  /** 0-based place in the list of candidates. */
  readonly order: number;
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
  /** The long arrays already frozen: WebKit answers `Object.isFrozen` of 100,000 elements in tens of milliseconds. */
  readonly frozen = new WeakSet<object>();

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

/** Records or candidates checked in one step. */
const ITEMS_PER_STEP = 20_000;

/** The work of a check in steps: the caller may let the page draw between two steps. */
export type Steps<T> = Generator<void, T, void>;

export function runSteps<T>(steps: Steps<T>): T {
  for (;;) {
    const step = steps.next();
    if (step.done === true) return step.value;
  }
}

export async function runStepsPaced<T>(steps: Steps<T>, pause: () => Promise<void>): Promise<T> {
  for (;;) {
    const step = steps.next();
    if (step.done === true) return step.value;
    await pause();
  }
}

/**
 * Checks a parsed manifest and returns it with only its known fields. Throws a SessionFileError that names the field: a
 * format or schema other than this one's, a missing or unknown field, a value of the wrong type or over the limits, or
 * fields that disagree (an argv that does not name the inputs, IDs of other records than the input's, an output that
 * failed and has bytes).
 */
export function checkManifest(value: unknown, limits: SessionLimits = SESSION_LIMITS): SessionManifest {
  return runSteps(manifestSteps(value, limits));
}

/** `checkManifest` in steps of at most ITEMS_PER_STEP records, so that the page can draw while a large manifest is checked. */
export function* manifestSteps(value: unknown, limits: SessionLimits): Steps<SessionManifest> {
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
  f.object(top, 'the manifest', ['format', 'schema', 'app', 'savedAt', 'candidates', 'runs']);
  const app = f.object(top.app, 'app', ['version', 'build']);
  const checkedApp = { version: f.words(app.version, 'app.version'), build: f.words(app.build, 'app.build') };
  const savedAt = f.count(top.savedAt, 'savedAt');
  const candidates = f.boolean(top.candidates, 'candidates');
  const runs = f.array(top.runs, 'runs', limits.runs);
  if (runs.length === 0) f.fail('runs', 'is empty: the file holds no runs');
  const checkedRuns: SessionRun[] = [];
  let pageBytes = 0;
  let storedBytes = 0;
  for (const [k, run] of runs.entries()) {
    const checked = yield* checkRun(f, run, `runs[${k}]`);
    pageBytes += checked.files.reduce((sum, file) => sum + file.size, checked.printed ?? 0);
    if (pageBytes > limits.pageBytes) f.fail(`runs[${k}]`, `brings the files that the runs made to more than ${limits.pageBytes} bytes`);
    storedBytes += storedBytesOf(checked);
    if (!Number.isSafeInteger(storedBytes)) f.fail(`runs[${k}].blocks`, 'brings the outputs of the runs to 2^53 bytes or more');
    checkedRuns.push(checked);
  }
  return deepFreeze({ format: SESSION_FORMAT, schema: SESSION_SCHEMA, app: checkedApp, savedAt, candidates, runs: checkedRuns }, f.frozen);
}

/** The bytes that a run's stored streams take, for the check of the free storage before a load. */
export const storedBytesOf = (run: Pick<SessionRun, 'blocks'>): number => SESSION_STREAMS.reduce((sum, stream) => sum + (run.blocks[stream] ?? 0), 0);

function* checkRun(f: Fields, value: unknown, where: string): Steps<SessionRun> {
  const { limits } = f;
  const run = f.object(
    value,
    where,
    ['number', 'program', 'argv', 'requestedThreads', 'queuedAt', 'query', 'subject', 'record', 'result', 'blocks', 'files'],
    ['task', 'title', 'dryRun', 'prints', 'group', 'queryFile', 'database', 'filteringDb', 'windowMasker', 'conffile', 'printed'],
  );
  const at = (key: string) => `${where}.${key}`;
  const program = f.oneOf(run.program, at('program'), PROGRAM_IDS);
  const argv = f.list(run.argv, at('argv'), limits.argvWords, (word, i) => f.text(word, i, limits.argvWordChars));
  const query = yield* checkInput(f, run.query, at('query'));
  const subject = yield* checkInput(f, run.subject, at('subject'));
  const queryFile = f.optional(run, where, 'queryFile', (v, w): QueryFileSnapshot => {
    const file = f.object(v, w, ['flag', 'name', 'size']);
    return { flag: f.oneOf(file.flag, `${w}.flag`, ['-in_pssm', '-in_msa'] as const), name: f.name(file.name, `${w}.name`), size: f.count(file.size, `${w}.size`) };
  }).queryFile;
  const database = f.optional(run, where, 'database', (v, w) => checkDatabase(f, v, w)).database;
  // The words that buildArgv (domain/argv.ts) begins every argv with; a run is shown under the names that they give.
  const flags = [queryFile?.flag ?? '-query', database === undefined ? '-subject' : '-db'];
  if (argv.length < 5 || argv[0] !== program || argv[1] !== flags[0] || argv[3] !== flags[1]) {
    f.fail(at('argv'), `does not begin with "${program} ${flags[0]} <name> ${flags[1]} <name>"`);
  }
  const queryName = queryFile?.name ?? query.name;
  if (argv[2] !== queryName) f.fail(at('argv[2]'), `is not the query's name ${quoted(queryName)}`);
  if (database === undefined && argv[4] !== subject.name) f.fail(at('argv[4]'), `is not the subject's name ${quoted(subject.name)}`);
  if (queryFile !== undefined && query.records.id.length > 0) f.fail(at('query.records'), `is not empty in a run of ${queryFile.flag}`);
  if (database !== undefined && subject.records.id.length > 0) f.fail(at('subject.records'), 'is not empty in a run of -db');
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
      const file = f.object(v, w, ['name', 'size', 'lastModified'], ['origin']);
      return {
        name: f.name(file.name, `${w}.name`),
        size: f.count(file.size, `${w}.size`),
        lastModified: f.count(file.lastModified, `${w}.lastModified`),
        ...f.optional(file, w, 'origin', (o, p) => checkCountsOrigin(f, o, p)),
      };
    }),
    ...f.optional(run, where, 'conffile', (v, w): ConffileSnapshot => {
      const file = f.object(v, w, ['name', 'fileName', 'size', 'sha256']);
      return {
        name: f.name(file.name, `${w}.name`),
        fileName: f.name(file.fileName, `${w}.fileName`),
        size: f.count(file.size, `${w}.size`),
        sha256: f.sha256(file.sha256, `${w}.sha256`),
      };
    }),
    record: yield* checkRecord(f, run.record, at('record'), query.records, subject.records),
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
  const db = f.object(value, where, ['name', 'kind', 'fileCount', 'totalBytes', 'taxdb', 'sqlite'], ['folder', 'blastdbEnv', 'filterFiles']);
  return {
    name: f.name(db.name, `${where}.name`),
    ...f.optional(db, where, 'folder', f.words),
    kind: f.oneOf(db.kind, `${where}.kind`, ['nucleotide', 'protein'] as const),
    fileCount: f.count(db.fileCount, `${where}.fileCount`),
    totalBytes: f.count(db.totalBytes, `${where}.totalBytes`),
    taxdb: f.boolean(db.taxdb, `${where}.taxdb`),
    sqlite: f.boolean(db.sqlite, `${where}.sqlite`),
    ...f.optional(db, where, 'blastdbEnv', f.words),
    ...f.optional(db, where, 'filterFiles', (v, w) =>
      f.list(v, w, f.limits.parts, (item, i) => {
        const file = f.object(item, i, ['flag', 'name', 'size']);
        return { flag: f.name(file.flag, `${i}.flag`), name: f.name(file.name, `${i}.name`), size: f.count(file.size, `${i}.size`) };
      }),
    ),
  };
}

function checkCountsOrigin(f: Fields, value: unknown, where: string): CountsOrigin {
  if ((value as { readonly kind?: unknown } | null)?.kind === 'made') {
    const origin = f.object(value, where, ['kind', 'taxid', 'made']);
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
    };
  }
  const origin = f.object(value, where, ['kind', 'taxid', 'url', 'lastModified']);
  return {
    kind: f.oneOf(origin.kind, `${where}.kind`, ['downloaded'] as const),
    taxid: f.count(origin.taxid, `${where}.taxid`),
    url: f.words(origin.url, `${where}.url`),
    lastModified: f.words(origin.lastModified, `${where}.lastModified`),
  };
}

function* checkRecord(f: Fields, value: unknown, where: string, query: SessionRecords, subject: SessionRecords): Steps<SessionRunRecord> {
  const record = f.object(value, where, [], [
    'runtimePath',
    'threads',
    'fallbackReason',
    'engineBuild',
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
  ]);
  let readRecords: { query?: SessionRecords; subject?: SessionRecords } | undefined;
  if (Object.hasOwn(record, 'readRecords')) {
    const read = f.object(record.readRecords, `${where}.readRecords`, [], ['query', 'subject']);
    readRecords = {};
    for (const role of ['query', 'subject'] as const) {
      if (Object.hasOwn(read, role)) readRecords[role] = yield* checkRecords(f, read[role], `${where}.readRecords.${role}`);
    }
  }
  let shownIds: SessionRunRecord['shownIds'];
  if (Object.hasOwn(record, 'shownIds')) {
    const at = `${where}.shownIds`;
    const shown = f.object(record.shownIds, at, ['query', 'subject'], ['subjectLengths']);
    const subjects = (readRecords?.subject ?? subject).id.length;
    shownIds = {
      query: yield* checkIds(f, shown.query, `${at}.query`, (readRecords?.query ?? query).id.length),
      subject: yield* checkIds(f, shown.subject, `${at}.subject`, subjects),
      ...f.optional(shown, at, 'subjectLengths', (v, w) => {
        const lengths = f.object(v, w, [], Object.keys((v ?? {}) as object));
        return Object.fromEntries(
          Object.entries(lengths).map(([key, length]) => {
            if (!/^(0|[1-9]\d{0,9})$/.test(key) || Number(key) >= subjects) f.fail(w, `names subject record ${quoted(key)}, but the run has ${subjects}`);
            return [key, f.count(length, `${w}.${key}`)];
          }),
        ) as Readonly<Record<number, number>>;
      }),
    };
  }
  const object = <T>(key: string, required: readonly string[], optional: readonly string[], read: (o: Record<string, unknown>, w: string) => T) =>
    f.optional(record, where, key, (v, w) => read(f.object(v, w, required, optional), w));
  return {
    ...f.optional(record, where, 'runtimePath', (v, w) => f.oneOf(v, w, ['threaded', 'serial', 'fake'] as const)),
    ...f.optional(record, where, 'threads', f.positive),
    ...f.optional(record, where, 'fallbackReason', f.words),
    ...f.optional(record, where, 'engineBuild', f.words),
    ...f.optional(record, where, 'runtimeGeneration', f.count),
    ...object('memory', ['linearBytesBefore', 'linearBytesAfter', 'instanceRuns'], [], (m, w) => ({
      linearBytesBefore: f.count(m.linearBytesBefore, `${w}.linearBytesBefore`),
      linearBytesAfter: f.count(m.linearBytesAfter, `${w}.linearBytesAfter`),
      instanceRuns: f.count(m.instanceRuns, `${w}.instanceRuns`),
    })),
    ...f.optional(record, where, 'subjectRetained', f.boolean),
    ...f.optional(record, where, 'messages', (v, w) => (isMessagePlace(v) ? v : f.fail(w, 'is not a place of messages'))),
    ...(shownIds === undefined ? {} : { shownIds }),
    ...object('windowMasker', ['name', 'size', 'sha256', 'retained', 'loadMs'], ['origin'], (use, w): CountsUse & { readonly origin?: CountsOrigin } => {
      const { loadMs } = use;
      if (typeof loadMs !== 'number' || !Number.isFinite(loadMs) || loadMs < 0) f.fail(`${w}.loadMs`, 'is not a number of 0 or more');
      return {
        name: f.name(use.name, `${w}.name`),
        size: f.count(use.size, `${w}.size`),
        sha256: f.sha256(use.sha256, `${w}.sha256`),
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
  } as SessionRunRecord;
}

function* checkInput(f: Fields, value: unknown, where: string): Steps<SessionInput> {
  const input = f.object(value, where, ['name', 'sha256', 'size', 'records'], ['assembled', 'from']);
  const records = yield* checkRecords(f, input.records, `${where}.records`);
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
    if (held !== records.id.length) f.fail(`${where}.from`, `holds ${held} records, but ${where}.records lists ${records.id.length}`);
  }
  return {
    name: f.name(input.name, `${where}.name`),
    sha256: f.sha256(input.sha256, `${where}.sha256`),
    size: f.count(input.size, `${where}.size`),
    records,
    ...f.optional(input, where, 'assembled', f.yes),
    ...from,
  };
}

function* checkRecords(f: Fields, value: unknown, where: string): Steps<SessionRecords> {
  const table = f.object(value, where, ['id', 'length']);
  const lengths = f.array(table.length, `${where}.length`, MOST_HSP_RECORDS);
  const id = yield* checkIds(f, table.id, `${where}.id`, lengths.length);
  for (let k = 0; k < lengths.length; k++) {
    if (k > 0 && k % ITEMS_PER_STEP === 0) yield;
    const length = lengths[k];
    // The path is built only on a failure: a table may have a million records.
    if (typeof length !== 'number' || !Number.isSafeInteger(length) || length < 0) f.count(length, `${where}.length[${k}]`);
  }
  yield* freezeLong(f, lengths);
  return { id, length: lengths as readonly number[] };
}

/** A list of `count` IDs. */
function* checkIds(f: Fields, value: unknown, where: string, count: number): Steps<readonly string[]> {
  const ids = f.array(value, where, MOST_HSP_RECORDS);
  if (ids.length !== count) f.fail(where, `has ${ids.length} items, but the run has ${count} such records`);
  for (let k = 0; k < ids.length; k++) {
    if (k > 0 && k % ITEMS_PER_STEP === 0) yield;
    if (typeof ids[k] !== 'string' || (ids[k] as string).length > f.limits.idChars) f.text(ids[k], `${where}[${k}]`, f.limits.idChars);
  }
  yield* freezeLong(f, ids);
  return ids as readonly string[];
}

/** Freezes a column; a long one in a step of its own, and `deepFreeze` then passes it by. */
function* freezeLong(f: Fields, column: readonly unknown[]): Steps<void> {
  if (column.length >= ITEMS_PER_STEP) {
    yield;
    f.frozen.add(column);
  }
  Object.freeze(column);
}

/**
 * Checks a parsed candidates block against the manifest and returns the candidates in their order: each names a run of the
 * file that has HSP records and a query record of it, no HSP is there twice for one role, and the places are 0 to n - 1.
 * Whether the run has an HSP of that query, round and rank is known only from its records: the caller compares them.
 */
export function checkCandidates(value: unknown, manifest: SessionManifest, limits: SessionLimits = SESSION_LIMITS): readonly SessionCandidate[] {
  return runSteps(candidatesSteps(value, manifest, limits));
}

export function* candidatesSteps(value: unknown, manifest: SessionManifest, limits: SessionLimits): Steps<readonly SessionCandidate[]> {
  const f: Fields = new Fields('candidates block', limits);
  const block = f.object(value, 'the candidates block', ['candidates']);
  const items = f.array(block.candidates, 'candidates', limits.candidates);
  const seen = new Map<string, number>();
  const candidates = new Array<SessionCandidate>(items.length);
  for (let i = 0; i < items.length; i++) {
    if (i > 0 && i % ITEMS_PER_STEP === 0) yield;
    const where = `candidates[${i}]`;
    const item = f.object(items[i], where, ['run', 'query', 'round', 'rank', 'role', 'region', 'flanks', 'note', 'order']);
    const position = f.positive(item.run, `${where}.run`);
    const run = manifest.runs[position - 1];
    if (run === undefined) f.fail(`${where}.run`, `is ${position}, but the file holds ${manifest.runs.length} runs`);
    const { hitCount } = run.result;
    const query = f.count(item.query, `${where}.query`);
    const queries = searchedQueries(run);
    if (query >= queries) f.fail(`${where}.query`, `is ${query}, beyond the ${queries} query records of run ${position} in the file`);
    const round = f.count(item.round, `${where}.round`);
    const rank = f.count(item.rank, `${where}.rank`);
    if (round > MOST_HSP_RECORDS) f.fail(`${where}.round`, 'is not a round that a run can have');
    if (rank >= hitCount) f.fail(`${where}.rank`, `is ${rank}, beyond the ${hitCount} HSP records of run ${position} in the file`);
    const role = f.oneOf(item.role, `${where}.role`, ['query', 'subject'] as const);
    const key = `${position}/${query}/${round}/${rank}/${role}`;
    const twice = seen.get(key);
    if (twice !== undefined) f.fail(where, `is the same HSP as candidates[${twice}]`);
    seen.set(key, i);
    const flanks = f.object(item.flanks, `${where}.flanks`, ['left', 'right']);
    const order = f.count(item.order, `${where}.order`);
    if (order >= items.length || candidates[order] !== undefined) {
      f.fail(`${where}.order`, `is ${order}, which is outside 0 to ${items.length - 1} or the place of another candidate`);
    }
    candidates[order] = Object.freeze({
      run: position,
      query,
      round,
      rank,
      role,
      region: f.oneOf(item.region, `${where}.region`, ['hit', 'flanked', 'whole'] as const),
      flanks: Object.freeze({ left: f.count(flanks.left, `${where}.flanks.left`), right: f.count(flanks.right, `${where}.flanks.right`) }),
      note: f.text(item.note, `${where}.note`, limits.noteChars),
      order,
    });
  }
  return Object.freeze(candidates);
}

/** The query records that a run's HSP records may name: its records as the engine read them, or the one query of a PSSM or an alignment. */
export const searchedQueries = (run: SessionRun): number =>
  run.queryFile === undefined ? (run.record.readRecords?.query ?? run.query.records).id.length : 1;

function deepFreeze<T>(value: T, frozen: WeakSet<object>): T {
  if (typeof value === 'object' && value !== null && !frozen.has(value) && !Object.isFrozen(value)) {
    Object.freeze(value);
    for (const item of Object.values(value)) deepFreeze(item, frozen);
  }
  return value;
}

/** Text of the file in a message: quoted, its first 40 characters, controls escaped. */
export const quoted = (text: string): string => JSON.stringify(text.length > 40 ? `${text.slice(0, 40)}…` : text);

// --- the blocks, and the writer -------------------------------------------------------------------

/** A block of a run: a stored stream, the text that the run printed, or a file that it made (`files[file]`). */
export type RunBlock =
  | { readonly kind: 'stream'; readonly stream: SessionStream }
  | { readonly kind: 'printed' }
  | { readonly kind: 'file'; readonly file: number };

export interface PlacedBlock {
  /** The block's name in the file. */
  readonly name: string;
  /** 1-based position of the run in the file. */
  readonly run: number;
  readonly block: RunBlock;
  readonly length: number;
}

/** The blocks of the run at `position` (from 1), in the file's order. */
export function runBlocks(run: SessionRun, position: number): readonly PlacedBlock[] {
  const placed = (name: string, block: RunBlock, length: number): PlacedBlock => ({ name: `run${position}.${name}`, run: position, block, length });
  return [
    ...SESSION_STREAMS.flatMap((stream) => {
      const length = run.blocks[stream];
      return length === undefined ? [] : [placed(stream, { kind: 'stream', stream }, length)];
    }),
    ...(run.printed === undefined ? [] : [placed('printed', { kind: 'printed' }, run.printed)]),
    ...run.files.map((file, k) => placed(`file${k + 1}`, { kind: 'file', file: k }, file.size)),
  ];
}

/** The most bytes of a block that the writer asks for at once. */
export const SESSION_READ_BYTES = 1024 * 1024;

/**
 * The bytes of a session file before gzip, in pieces. `read` gives the bytes [start, end) of a block of a run, at most
 * SESSION_READ_BYTES at once and in order. The manifest and the candidates pass the checks of a loaded file first, so that
 * nothing is written of a session that could not be loaded again.
 */
export async function* writeSession(
  manifest: SessionManifest,
  candidates: readonly SessionCandidate[] | undefined,
  read: (block: PlacedBlock, start: number, end: number) => Promise<Uint8Array>,
  options: { readonly limits?: SessionLimits; readonly pause?: () => Promise<void> } = {},
): AsyncGenerator<Uint8Array, void, void> {
  const { limits = SESSION_LIMITS, pause = () => Promise.resolve() } = options;
  const checked = await runStepsPaced(manifestSteps(manifest, limits), pause);
  if (checked.candidates !== (candidates !== undefined)) throw new Error('the manifest and the candidates of the session do not agree');
  if (candidates !== undefined) await runStepsPaced(candidatesSteps({ candidates }, checked, limits), pause);
  const text = new TextEncoder();
  const json = (name: string, what: string, value: unknown, most: number): Uint8Array => {
    const bytes = text.encode(JSON.stringify(value));
    if (bytes.length > most) throw new SessionFileError(`The session cannot be saved: its ${what} take ${bytes.length} bytes, more than the ${most} of a session file.`);
    return bytes;
  };
  const lists = [json(MANIFEST_BLOCK, 'lists of runs and records', checked, limits.manifestBytes)];
  if (candidates !== undefined) lists.push(json(CANDIDATES_BLOCK, 'candidates and notes', { candidates }, limits.candidatesBytes));
  const header = (name: string, length: number) => text.encode(`${name} ${length}\n`);
  const lineEnd = text.encode('\n');
  yield text.encode(`${SESSION_CONTAINER} ${SESSION_CONTAINER_VERSION}\n`);
  yield header(MANIFEST_BLOCK, lists[0]!.length);
  yield lists[0]!;
  yield lineEnd;
  for (const [k, run] of checked.runs.entries()) {
    for (const block of runBlocks(run, k + 1)) {
      yield header(block.name, block.length);
      for (let start = 0; start < block.length; start += SESSION_READ_BYTES) {
        const end = Math.min(block.length, start + SESSION_READ_BYTES);
        const bytes = await read(block, start, end);
        if (bytes.length !== end - start) throw new Error(`block ${block.name} gave ${bytes.length} bytes for [${start}, ${end})`);
        yield bytes;
      }
      yield lineEnd;
    }
  }
  if (lists[1] !== undefined) {
    yield header(CANDIDATES_BLOCK, lists[1].length);
    yield lists[1];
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
