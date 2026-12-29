// FakeEngine: a stand-in for the real engine until the Wasm engine exists (plan §7, W0).
// Its outputs are not search results and say so on every line. It exists so that the
// application layer and UI can be built and tested against the EngineGateway contract.
import { RunOutputWriter, sha256Hex, toProgramDescription } from 'losat';
import {
  countsEnds,
  ARCHIVE_STREAM,
  CUSTOM_OUTPUT,
  OUTPUT_FORMATS,
  parseToolDescription,
  recordKeys,
  recordMismatch,
  type DirectoryFile,
  type PrintedKind,
  type ProgramId,
  type RecordKey,
  type RecordKeys,
  type ToolDescription,
} from 'losat/domain';
import {
  DIAGNOSTICS_STREAM,
  HITS_STREAM,
  InputMismatchError,
  RunCancelledError,
  SUBJECT_SCORES_STREAM,
  withRunOutputFailed,
  type EngineGateway,
  type EnginePhase,
  type EngineRunRequest,
  type HspRecord,
  type ProgramDescription,
  type RunOutputSink,
  type RuntimeInfo,
  type StartResult,
  type SubjectScores,
  type ToolEngine,
  type ToolFile,
  type ToolRunOptions,
  type ToolRunResult,
  type ToolValidation,
  type ValidationResult,
} from 'losat/ports';
import { optionValue } from '../../domain/argv';
import { seqdbNames } from '../../domain/list-flags';
import { archiveOutput, customOutfmt, isFilesFormat, OUTFMT_FLAG, outfmtOption, ownRunOutput } from '../../domain/output-format';
import { PROGRAMS } from '../../domain/programs';
import { isStandardOutputName, runFileName, toolOptionValue } from '../../domain/tool-argv';
import { WINDOWMASKER_HELP_FLAGS, WINDOWMASKER_VERSION_FLAGS } from '../../domain/tools';
import DESCRIBE from './describe.json';
import BLAST_FORMATTER_XMLHELP_DOC from './blast_formatter-xmlhelp.json';
import CONVERT2BLASTMASK_XMLHELP_DOC from './convert2blastmask-xmlhelp.json';
import DUSTMASKER_XMLHELP_DOC from './dustmasker-xmlhelp.json';
import MAKEBLASTDB_XMLHELP_DOC from './makeblastdb-xmlhelp.json';
import SEGMASKER_XMLHELP_DOC from './segmasker-xmlhelp.json';
import WINDOWMASKER_XMLHELP_DOC from './windowmasker-xmlhelp.json';
import { fakeReaderError, fakeRecordKeys } from './fake-fasta';
import { WIDE, WIDE_QUERY } from './fake-wide';

/** The sequences of the database that the fake's `-db` runs search, whatever its files; an OID is a place in them. */
const FAKE_DATABASE: readonly RecordKey[] = [
  { id: 'db_seq_1', length: 500 },
  { id: 'db_seq_2', length: 320 },
];

/** The letters of a sequence of FAKE_DATABASE: `FAKE` again and again, or `ACGT` of a nucleotide database, from the letter of its OID. */
export function fakeDatabaseLetters(oid: number, protein: boolean): string {
  const word = protein ? 'FAKE' : 'ACGT';
  return Array.from({ length: FAKE_DATABASE[oid]!.length }, (_, at) => word[(oid + at) % word.length]).join('');
}

/** The definition line of a sequence of FAKE_DATABASE, which is its title in a database without IDs of its own (made without -parse_seqids). */
export const fakeDatabaseTitle = (oid: number): string => `${FAKE_DATABASE[oid]!.id} sequence ${oid + 1} of the FAKE database`;

/**
 * The OIDs of FAKE_DATABASE that a name of blastdbcmd's -db gives: those of its alias file, or all of a database's files;
 * undefined where there is neither. FAKE_DATABASE is one volume whatever the names, so the bits of an alias file's OID list
 * (`OIDLIST`, as makeblastdb writes one: the big-endian index of the last OID, then a bit for each, the first of a byte in its
 * most significant bit) count from its first OID.
 */
async function fakeDatabaseOids(name: string, protein: boolean, directory: readonly DirectoryFile[]): Promise<readonly number[] | undefined> {
  const alias = await directory.find((file) => file.name === `${name}.${protein ? 'pal' : 'nal'}`)?.file.text();
  const all = [...FAKE_DATABASE.keys()];
  if (alias === undefined) return directory.some((file) => file.name.startsWith(`${name}.${protein ? 'p' : 'n'}`)) ? all : undefined;
  const words = new Map(alias.split('\n').map((line) => [line.split(' ', 1)[0]!, line.slice(line.indexOf(' ') + 1)] as const));
  const folder = name.slice(0, name.lastIndexOf('/') + 1);
  const oids = new Set<number>();
  for (const each of seqdbNames(words.get('DBLIST') ?? '')) {
    for (const oid of (await fakeDatabaseOids(folder + each, protein, directory)) ?? [NaN]) oids.add(oid);
  }
  const listed = words.get('OIDLIST');
  const bits = listed === undefined ? undefined : new Uint8Array((await directory.find((file) => file.name === folder + listed)?.file.arrayBuffer()) ?? new ArrayBuffer(0));
  const inList = (oid: number): boolean =>
    bits === undefined || (bits.length >= 4 && oid <= new DataView(bits.buffer).getUint32(0) && ((bits[4 + (oid >> 3)] ?? 0) & (0x80 >> (oid & 7))) !== 0);
  // FIRST_OID and LAST_OID count from 1, both ends included.
  return oids.has(NaN)
    ? undefined
    : [...oids].filter((oid) => inList(oid) && oid + 1 >= Number(words.get('FIRST_OID') ?? 1) && oid + 1 <= Number(words.get('LAST_OID') ?? Infinity));
}

/**
 * What the fake's blastdbcmd writes, as NCBI's (BLAST+ 2.17.0) does: with `-entry all` a line of -outfmt (`%o`, `%l`, `%s`; `%a`, which
 * is `BL_ORD_ID:` and the OID in a database without IDs of its own, and `%t`, the whole definition line there), or the FASTA
 * (`%f`), for each sequence of the names of -db, by ascending OID whatever their order, the letters cut to -range, or whole where
 * the range starts after their end; with `-entry_batch` nothing for `gnl|BL_ORD_ID|n`, which a version 5 database does not
 * find; with `-info` the lines of the database and its one volume, named as the first name of -db. It reads no other entry.
 */
async function fakeBlastdbcmd(argv: readonly string[], directory: readonly DirectoryFile[] = []): Promise<{ readonly lines: string; readonly errors: string; readonly status: number }> {
  if (argv.includes('-info')) {
    const protein = toolOptionValue(argv, '-dbtype') === 'prot';
    const names = seqdbNames(toolOptionValue(argv, '-db') ?? '');
    for (const name of names) {
      if ((await fakeDatabaseOids(name, protein, directory)) === undefined) {
        return { lines: '', errors: `LOSAT database error: No alias or index file found for ${protein ? 'protein' : 'nucleotide'} database [${name}]\n`, status: 2 };
      }
    }
    const letters = FAKE_DATABASE.reduce((sum, { length }) => sum + length, 0);
    const unit = protein ? 'residues' : 'bases';
    const lines = `Database: ${FAKE_MARKER}\n\t${FAKE_DATABASE.length} sequences; ${letters} total ${unit}\n\nBLASTDB Version: 5\n\nVolumes:\n\t${names[0] ?? ''}\n`;
    return { lines, errors: '', status: 0 };
  }
  const batch = toolOptionValue(argv, '-entry_batch');
  if (batch !== undefined) {
    const entries = ((await directory.find((file) => file.name === batch)?.file.text()) ?? '').split('\n').filter((line) => line !== '');
    const errors = entries.map((line) => `Error: [blastdbcmd] Skipped ${line.split(' ')[0]!.replace(/^gnl\|(.*)\|(.*)$/, '$1:$2')}\n`).join('');
    return { lines: '', errors, status: 1 };
  }
  if (toolOptionValue(argv, '-entry') !== 'all') return { lines: '', errors: `Error: ${FAKE_MARKER}: blastdbcmd reads -entry all\n`, status: 1 };
  const protein = toolOptionValue(argv, '-dbtype') === 'prot';
  const found = new Set<number>();
  for (const name of seqdbNames(toolOptionValue(argv, '-db') ?? '')) {
    const oids = await fakeDatabaseOids(name, protein, directory);
    if (oids === undefined) {
      return { lines: '', errors: `LOSAT database error: No alias or index file found for ${protein ? 'protein' : 'nucleotide'} database [${name}]\n`, status: 2 };
    }
    for (const oid of oids) found.add(oid);
  }
  const range = toolOptionValue(argv, '-range');
  const [from, to] = (range ?? '1-').split('-').map(Number) as [number, number];
  const format = toolOptionValue(argv, '-outfmt') ?? '%f';
  const lines = [...found].sort((a, b) => a - b).map((oid) => {
    const letters = fakeDatabaseLetters(oid, protein);
    const given = from > letters.length ? letters : letters.slice(from - 1, to || undefined);
    if (format === '%f') return `>${range === undefined ? '' : `:${range} `}${fakeDatabaseTitle(oid)}\n${given}\n`;
    const fields: Readonly<Record<string, string>> = { o: String(oid), a: `BL_ORD_ID:${oid}`, t: fakeDatabaseTitle(oid), l: String(letters.length), s: given };
    return `${format.replace(/%([oatls])/g, (_, field: string) => fields[field]!)}\n`;
  });
  return { lines: lines.join(''), errors: '', status: 0 };
}

/**
 * Each tool's `-xmlhelp`, as the engine prints it (file snapshots of tests/unit/engine-runtime.test.ts:
 * compared with the reactor when one is built, and written again with `vitest -u`).
 */
const TOOL_XMLHELP: Readonly<Record<string, string>> = {
  windowmasker: WINDOWMASKER_XMLHELP_DOC.xml,
  blast_formatter: BLAST_FORMATTER_XMLHELP_DOC.xml,
  makeblastdb: MAKEBLASTDB_XMLHELP_DOC.xml,
  dustmasker: DUSTMASKER_XMLHELP_DOC.xml,
  segmasker: SEGMASKER_XMLHELP_DOC.xml,
  convert2blastmask: CONVERT2BLASTMASK_XMLHELP_DOC.xml,
};

export const FAKE_MARKER = 'FAKE ENGINE OUTPUT - not a LOSAT search result';

/** Each tool's options as its `-xmlhelp` lists them, read once (`describeTool` and the reading of a tool's argv). */
const toolDescriptions = new Map<string, ToolDescription>();

function fakeToolDescription(tool: string | undefined): ToolDescription | undefined {
  const xml = tool !== undefined && Object.hasOwn(TOOL_XMLHELP, tool) ? TOOL_XMLHELP[tool] : undefined;
  if (tool === undefined || xml === undefined) return undefined;
  let description = toolDescriptions.get(tool);
  if (description === undefined) {
    description = parseToolDescription(xml);
    toolDescriptions.set(tool, description);
  }
  return description;
}

/** What the fake's reading of a tool's argv gives (`readToolArgv`). */
type ToolReading =
  | { readonly kind: 'version' }
  | { readonly kind: 'help'; readonly flag: string }
  | { readonly kind: 'refused'; readonly message: string }
  | { readonly kind: 'read'; readonly seen: ReadonlySet<string>; readonly values: ReadonlyMap<string, string> };

/**
 * The fake's one model of how the engine reads a tool's argv (`ncbi_app::prints` and the tool's argument reader), which its
 * start (`prints`), its check and its run follow. First the words that NCBI's application reads before the reader, up to
 * `--`: a version word (`-version`, `-version-full`, `-version-full-xml`, `-version-full-json`) anywhere prints the
 * version, `-logfile` and `-conffile` take the next word whatever it is, and `-dryrun` is taken out. Then the reader, a
 * word at a time: an option that takes a value takes `=value` or the next word whatever it is (`-out -help` names the file
 * `-help`); a help word (`-h`, `-help`, `-help-full`, `-xmlhelp`, the whole word) ends the reading with the help; an
 * unknown word, a word after `--`, a word that is no option, a flag with `=` (`-help=1`, `-version=1`) and a value outside
 * the option's type, list or range end it refused, so a help word after them prints nothing. The dependencies (the
 * mandatory options, the options that exclude each other) come after the words (`validateTool`), so a help word that the
 * reader reaches wins over them. Not imitated: an option given twice, which the engine refuses; the messages are the
 * fake's own.
 */
function readToolArgv(argv: readonly string[]): ToolReading {
  const tool = argv[0];
  const description = fakeToolDescription(tool);
  if (description === undefined) return { kind: 'refused', message: `unknown tool: ${tool}` };
  const words: string[] = [];
  for (let i = 1; i < argv.length; i++) {
    const word = argv[i]!;
    if (word === '--') {
      words.push(...argv.slice(i));
      break;
    }
    if (word === '-logfile' || word === '-conffile') {
      if (i + 1 < argv.length) words.push(word, argv[++i]!);
      continue;
    }
    if (word === '-dryrun') continue;
    if (WINDOWMASKER_VERSION_FLAGS.has(word)) return { kind: 'version' };
    words.push(word);
  }
  const byFlag = new Map(description.parameters.map((param) => [param.flag, param]));
  const seen = new Set<string>();
  const values = new Map<string, string>();
  const refused = (message: string): ToolReading => ({ kind: 'refused', message: `Argument error: ${message}` });
  for (let i = 0; i < words.length; i++) {
    const word = words[i]!;
    // The words after `--` and a word that is no option are positional, and the tools have none: one too many.
    const positional = word === '--' ? words[i + 1] : word.length <= 1 || !word.startsWith('-') ? word : undefined;
    if (positional !== undefined) return refused(`Too many positional arguments (1), the offending value: ${positional}`);
    if (word === '--') break;
    const equals = word.indexOf('=');
    const flag = equals < 0 ? word : word.slice(0, equals);
    const inline = equals < 0 ? undefined : word.slice(equals + 1);
    if (WINDOWMASKER_HELP_FLAGS.has(flag) && inline === undefined) return { kind: 'help', flag };
    if (WINDOWMASKER_HELP_FLAGS.has(flag) || WINDOWMASKER_VERSION_FLAGS.has(flag)) return refused(`Invalid argument: ${word}`);
    const param = byFlag.get(flag);
    const extraValued = flag === '-logfile' || flag === '-conffile' || (tool === 'blast_formatter' && flag === '-rid');
    if (param === undefined && !extraValued) return refused(`Unknown argument: "${word}"`);
    seen.add(flag);
    if (!(param?.takesValue ?? extraValued)) {
      if (inline !== undefined) return refused(`Invalid argument: ${word}`);
      continue;
    }
    let value = inline;
    if (value === undefined) {
      if (i + 1 >= words.length) return refused(`Missing value for "${flag}"`);
      value = words[++i]!;
    }
    values.set(flag, value);
    if (param?.choices !== undefined && !param.choices.includes(value)) return refused(`Invalid value "${value}" for "${flag}"`);
    if (param?.kind === 'Integer' || param?.kind === 'Int8') {
      if (!/^-?\d+$/.test(value)) return refused(`Invalid integer "${value}" for "${flag}"`);
      const num = Number(value);
      if (param.range !== undefined && (num < param.range.min || num > param.range.max)) {
        return refused(`Value ${value} for "${flag}" is out of range`);
      }
    }
    if (param?.kind === 'Boolean' && !/^(?:true|false|t|f|1|0)$/i.test(value)) return refused(`Invalid boolean "${value}" for "${flag}"`);
  }
  return { kind: 'read', seen, values };
}

/** What a tool's argv prints in place of its run, as the fake reads it (`readToolArgv`): the engine's `prints` of its start. */
export function toolPrintsKind(argv: readonly string[]): PrintedKind | null {
  const reading = readToolArgv(argv);
  return reading.kind === 'version' || reading.kind === 'help' ? reading.kind : null;
}

/**
 * Aligned rows of an HSP over so many letters of each sequence: `FAKE` again and again, the shorter row filled with gaps at
 * its end. They are not an alignment, and say so.
 */
export function fakeAlignedRows(query: number, subject: number): Pick<HspRecord, 'query_aligned' | 'subject_aligned'> {
  const row = (letters: number) => 'FAKE'.repeat(Math.ceil(letters / 4)).slice(0, letters).padEnd(Math.max(query, subject), '-');
  return { query_aligned: row(query), subject_aligned: row(subject) };
}

export interface FakeEngineOptions {
  /** Milliseconds spent in each phase, so tests can cancel a running job. */
  readonly phaseDelayMs?: number;
  /**
   * The standard output of blast_formatter for its argv, in place of the marker text, where a test gives one (the outfmt 0
   * text of a run's archive from which the results screen reads its alignments, `Coordinator.alignments`); undefined
   * leaves the marker text.
   */
  readonly formatterText?: (argv: readonly string[]) => string | undefined;
}

export class FakeEngine implements EngineGateway, ToolEngine {
  private readonly cancelled = new Set<string>();
  private readonly phaseDelayMs: number;
  private readonly formatterText: FakeEngineOptions['formatterText'];

  constructor(options: FakeEngineOptions = {}) {
    this.phaseDelayMs = options.phaseDelayMs ?? 0;
    this.formatterText = options.formatterText;
  }

  /**
   * The engine's *describe* of the program, copied into describe.json (a file snapshot of
   * tests/unit/engine-runtime.test.ts: compared with the reactor when one is built, and
   * written again with `vitest -u`), so that the search form has the engine's options,
   * defaults and help without the engine.
   */
  async describe(program: ProgramId): Promise<ProgramDescription> {
    const json = (DESCRIBE as Readonly<Record<string, unknown>>)[program];
    if (json === undefined) throw new Error(`unknown program: ${program}`);
    return toProgramDescription(json);
  }

  async describeTool(tool: string): Promise<ToolDescription> {
    const description = fakeToolDescription(tool);
    if (description === undefined) throw new Error(`unknown tool: ${tool}`);
    return description;
  }

  /**
   * Refuses an unknown tool, a word that is not an option of the tool's `-xmlhelp`, a value outside its
   * list or range (the reading of the words, `readToolArgv`, which accepts words that print help or the
   * version), options that exclude each other, and a required option left out (NCBI's message); the
   * engine's other checks are not imitated.
   */
  async validateTool(argv: readonly string[]): Promise<ToolValidation> {
    const tool = argv[0];
    const description = fakeToolDescription(tool);
    if (tool === undefined || description === undefined) return { ok: false, message: `unknown tool: ${tool}` };
    const reading = readToolArgv(argv);
    if (reading.kind === 'version' || reading.kind === 'help') return { ok: true };
    if (reading.kind === 'refused') return { ok: false, message: reading.message };
    const { seen, values } = reading;
    for (const [first, second] of description.excludes) {
      if (seen.has(first) && seen.has(second)) {
        return { ok: false, message: `Argument error: ${first} and ${second} are mutually exclusive` };
      }
    }
    for (const param of description.parameters) {
      if (param.mandatory && !seen.has(param.flag)) {
        const name = param.flag.slice(1);
        return {
          ok: false,
          message: `Error: (CArgException::eNoArg) Argument "${name}". Mandatory value is missing:  \`${param.kind}'`,
        };
      }
    }
    if (tool === 'windowmasker' && !seen.has('-mk_counts') && !seen.has('-convert') && !seen.has('-ustat')) {
      return { ok: false, message: 'Argument error: One of -mk_counts, -convert, or -ustat must be specified' };
    }
    if (tool === 'makeblastdb' && !seen.has('-dbtype')) {
      return { ok: false, message: "Command line argument error: Argument \"dbtype\". Mandatory value is missing:  `String, `nucl', `prot'" };
    }
    if (tool === 'blast_formatter') {
      if (seen.has('-rid') && seen.has('-archive')) {
        return { ok: false, message: 'Argument error: -rid and -archive are mutually exclusive' };
      }
      if (!seen.has('-archive')) {
        if (!seen.has('-rid')) {
          return { ok: false, message: 'Command line argument error: Argument "rid". The argument has no value' };
        }
        if ((values.get('-rid') ?? '') === '') {
          return { ok: false, message: 'LOSAT engine error: Empty RID string specified' };
        }
        return { ok: false, message: "Error: -rid (the results of a search on NCBI's servers) is not supported by LOSAT's BLAST_FORMATTER" };
      }
    }
    return { ok: true };
  }

  async runTool(argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
    const runId = `fake-tool:${crypto.randomUUID()}`;
    const checkAborted = () => {
      if (options.signal?.aborted === true) throw new RunCancelledError(runId);
    };
    const pause = () => this.pauseAbortable(options.signal);
    checkAborted();
    await pause();
    checkAborted();

    const encoder = new TextEncoder();
    const stdoutParts: BlobPart[] = [];
    const stderrParts: BlobPart[] = [];
    const collectedFiles: ToolFile[] = [];
    const finish = (status: number): ToolRunResult => ({
      status,
      stdout: new Blob(stdoutParts),
      stderr: new Blob(stderrParts),
      files: collectedFiles,
    });
    const writeStdout = async (text: string) => {
      const bytes = encoder.encode(text);
      if (options.sinks?.onStdout !== undefined) await options.sinks.onStdout(bytes);
      else stdoutParts.push(bytes);
    };
    const writeStderr = async (text: string) => {
      const bytes = encoder.encode(text);
      if (options.sinks?.onStderr !== undefined) await options.sinks.onStderr(bytes);
      else stderrParts.push(bytes);
    };
    options.onStart?.();
    if (argv[0] === 'blastdbcmd') {
      const { lines, errors, status } = await fakeBlastdbcmd(argv, options.directory);
      if (lines !== '') await writeStdout(lines);
      if (errors !== '') await writeStderr(errors);
      return finish(status);
    }
    const verdict = await this.validateTool(argv);
    if (!verdict.ok) {
      await writeStderr(`${verdict.message}\n`);
      return finish(1);
    }

    const toolName = argv[0] ?? 'windowmasker';
    const reading = readToolArgv(argv);
    if (reading.kind === 'version') {
      await writeStdout(`${toolName}: 0.2.0 (${FAKE_MARKER})\n`);
      return finish(0);
    }
    if (reading.kind === 'help') {
      if (reading.flag === '-xmlhelp') await writeStdout(TOOL_XMLHELP[toolName] ?? '');
      else await writeStdout(`USAGE\n  ${toolName} ... (${FAKE_MARKER})\n`);
      return finish(0);
    }

    const outName = toolOptionValue(argv, '-out');
    const logName = toolOptionValue(argv, '-logfile');
    const bodyText = (toolName === 'blast_formatter' ? this.formatterText?.(argv) : undefined) ?? `# ${FAKE_MARKER}\n# losat ${argv.join(' ')}\n`;
    const logText = `Warning: ${FAKE_MARKER}\n`;
    // The run's files are named as the engine names them (`runFileName`), in the run's directory (`options.directory`;
    // none given is an empty directory, as the engine's): `-out sub/../m.asnb` makes `m.asnb` where the run has a folder
    // `sub`, and fails where it has none (WW4h, 2026-11-28).
    const directory = (options.directory ?? []).map((file) => file.name);
    // The file of -logfile; without one, the messages go to the standard error (`-`, a name that opens no file), or
    // nowhere for NCBI's names that keep none (`""`, `/dev/null`).
    const logFile = logName === undefined ? undefined : runFileName('-logfile', logName, directory);
    const logLost = logName === '' || logName === '/dev/null';

    const writeFile = async (name: string, chunks: readonly string[]) => {
      const sink = options.sinks?.onFile !== undefined ? await options.sinks.onFile(name) : undefined;
      if (sink !== undefined) {
        let offset = 0;
        for (const text of chunks) {
          const bytes = encoder.encode(text);
          // The chunk is the sink's own (losat/ports: ToolFileSink.write), which may move its buffer: its length is read first.
          const length = bytes.length;
          await sink.write(bytes, offset);
          offset += length;
        }
        await sink.close();
      } else {
        collectedFiles.push({ name, file: new Blob([...chunks], { type: 'text/plain' }) });
      }
    };

    // The fake engine reads no input: it says half of it, then all, a pause apart, so that the run's status shows both.
    const input = options.input !== undefined && options.input.names.length > 0 ? options.input : undefined;
    input?.onRead(50);
    await pause();
    checkAborted();
    input?.onRead(100);

    if (toolName === 'makeblastdb') {
      // makeblastdb also opens its log as an output file, the name as the system opens it (`AsOutputFile`): where that
      // opens no file, the run ends with NCBI's error, in the file of -logfile where NCBI's reading of the name made one
      // (`run.log/`), else on the standard error (the engine's run, WW4h probe).
      if (logName !== undefined && logName !== '-' && logName !== '/dev/null' && !isStandardOutputName(logName) && runFileName('-out', logName, directory) === undefined) {
        const error = `Command line argument error: Argument "logfile". File is not accessible:  \`${logName}'\n`;
        if (logFile !== undefined) await writeFile(logFile, [error]);
        else if (!logLost) await writeStderr(error);
        return finish(1);
      }
      // The volume's three files under `-out` (or the first name of `-in`'s list, `seqdbNames`), each the marker: no
      // database is made. They are named by their path in the run's directory (`runFileName`); makeblastdb makes the
      // folders that the name gives (`nosub/db`), so none is looked up, and reads the name without its `/`s at the end
      // (`db/` is `db`).
      const db = outName ?? seqdbNames(toolOptionValue(argv, '-in') ?? '')[0] ?? 'db';
      const base = db === '/' ? db : db.replace(/\/+$/, '');
      const letter = toolOptionValue(argv, '-dbtype') === 'prot' ? 'p' : 'n';
      for (const ext of ['hr', 'in', 'sq']) {
        const volume = `${base}.${letter}${ext}`;
        await writeFile(runFileName('-out', volume) ?? volume, [bodyText]);
      }
      if (logFile !== undefined) await writeFile(logFile, [logText]);
      await writeStdout(`\n\nBuilding a new DB, current time: (${FAKE_MARKER})\nNew DB name:   ${db}\n`);
      return finish(0);
    }

    const toStdout = outName === undefined || outName === '-' || isStandardOutputName(outName);
    const outFile = toStdout ? undefined : runFileName('-out', outName, directory);
    if (!toStdout && outFile === undefined) {
      const error = outputNotAccessible(argv, outName);
      if (error !== undefined) {
        await writeStderr(error);
        return finish(1);
      }
    }
    // blast_formatter's -outfmt 13 and 14 (`isFilesFormat`, which reads the number as the engine does: `013` is 13) write
    // several files under -out's name, which the engine gives as one ZIP file of them, `<out>.zip` (`.zip` again while that
    // names the file of -logfile; ABI v2 §5 row 12): here the marker.
    if (outFile !== undefined && toolName === 'blast_formatter' && isFilesFormat(toolOptionValue(argv, '-outfmt') ?? '')) {
      let zipName = `${outFile}.zip`;
      while (zipName === logFile) zipName = `${zipName}.zip`;
      await writeFile(zipName, [bodyText]);
      if (logFile !== undefined) await writeFile(logFile, [logText]);
      else if (!logLost) await writeStderr(logText);
    } else if (outFile !== undefined && outFile === logFile) {
      await writeFile(outFile, [bodyText, logText]);
    } else {
      if (outFile !== undefined) await writeFile(outFile, [bodyText]);
      else if (toStdout) await writeStdout(bodyText);
      if (logFile !== undefined) await writeFile(logFile, [logText]);
      else if (!logLost) await writeStderr(logText);
    }

    return finish(0);
  }

  /**
   * NCBI's application start is not imitated: no registry file, no file of the run, no dry run (its
   * `validate` refuses `-conffile`, `-logfile` and `-dryrun`, which `describe` does not list), no
   * inputs read together (a run of `-parse_deflines` reads its records as one without it), and no help
   * or version printed (`validate` refuses their words, which `describe` does not list either). The start
   * of a tool's argv (ABI 18) says what its run prints (`toolPrintsKind`: the fake's reading of the words,
   * `readToolArgv`, which its check and its run follow too).
   */
  async start(argv: readonly string[] = []): Promise<StartResult> {
    if (argv[0] !== undefined && Object.hasOwn(TOOL_XMLHELP, argv[0])) {
      return {
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: toolPrintsKind(argv), database: false },
      };
    }
    const database = argv.some((word) => word === '-db' || word.startsWith('-db='));
    const valueOf = (flag: string): string | null => {
      for (let i = argv.length - 1; i >= 1; i--) {
        const w = argv[i]!;
        if (w === flag) return argv[i + 1] ?? null;
        if (w.startsWith(`${flag}=`)) return w.slice(flag.length + 1);
      }
      return null;
    };
    const queryFile = valueOf('-in_pssm') ?? valueOf('-in_msa');
    const outPssm = valueOf('-out_pssm');
    const outAsciiPssm = valueOf('-out_ascii_pssm');
    const saveEachPssm = argv.includes('-save_each_pssm');
    return {
      ok: true,
      start: {
        conffile: null,
        logFile: null,
        strategyFile: null,
        dryRun: false,
        registerInputs: false,
        prints: null,
        database,
        queryFile,
        outPssm,
        outAsciiPssm,
        saveEachPssm,
      },
    };
  }

  /**
   * Refuses an unknown program, and a word that is neither an option of the program's `describe`
   * nor the value of the option before it, with the CLI's message; the engine's other checks are
   * not imitated, and a registry file is not read.
   */
  async validate(argv: readonly string[]): Promise<ValidationResult> {
    const program = argv[0];
    if (!PROGRAMS.some((p) => p.id === program)) return { ok: false, message: `unknown program: ${program}` };
    const { parameters } = await this.describe(program as ProgramId);
    const outfmt = outfmtOption(argv);
    for (let i = 1; i < argv.length; i++) {
      const word = argv[i]!;
      if (i === outfmt?.at) {
        i += outfmt.words - 1;
        continue;
      }
      const [flag, value] = word.split(/=(.*)/s, 2);
      const option = parameters.find((p) => p.flag === flag);
      if (option === undefined) return { ok: false, message: unknownArgument(program as ProgramId, word) };
      if (option.takesValue && value === undefined) i++;
    }
    // The fake reads no registry and parses no deflines: its runs have data loaders on and parseDeflines off.
    return { ok: true, dataLoaders: true, parseDeflines: false };
  }

  async run(request: EngineRunRequest, output: RunOutputSink, onPhase: (phase: EnginePhase) => void): Promise<RuntimeInfo> {
    const { runId } = request;
    let readRecords: RuntimeInfo['readRecords'];
    for (const phase of ['preparing', 'running', 'finalizing'] as const) {
      await this.pause();
      if (this.cancelled.delete(runId)) throw new RunCancelledError(runId);
      onPhase(phase);
      if (phase === 'preparing') readRecords = this.register(request);
    }
    if ((request.query !== undefined && request.query.bytes.length === 0) || request.subject?.bytes.length === 0) {
      // A failed run keeps the warnings written before its error, as the engine's does (stream 3,
      // then `fail`; line WQA's sweep, D3, 2026-11-19), and the output that the CLI leaves before its error, the
      // argv's own, with the others dropped (line WQA's sweep, D15, 2026-11-20): here marked lines.
      const writer = new RunOutputWriter(output);
      const encoder = new TextEncoder();
      const own = ownRunOutput(request.argv);
      writer.write(own, encoder.encode(`# ${FAKE_MARKER}\n`));
      for (const format of OUTPUT_FORMATS) if (format !== own) writer.discard(format, 'run');
      // The archive goes too, as the adapter discards it; an own -outfmt 11 is the archive, kept above.
      if (archiveOutput(request.argv) === ARCHIVE_STREAM) writer.discard(ARCHIVE_STREAM, 'run');
      writer.write(DIAGNOSTICS_STREAM, encoder.encode(`Warning: ${FAKE_MARKER}\n`));
      writer.fail();
      throw withRunOutputFailed(new Error('No sequence input was provided'));
    }
    // The counts file is accepted and recorded, not used: the fake searches nothing.
    const counts = request.windowMasker;
    const windowMasker =
      counts === undefined
        ? undefined
        : {
            name: counts.name,
            size: counts.file.size,
            sha256: await sha256Hex(new Uint8Array(await counts.file.arrayBuffer())),
            ends: await sha256Hex(await countsEnds(counts.file)),
            retained: false,
            loadMs: 0,
          };
    const writer = new RunOutputWriter(output);
    this.writeOutputs(request, writer);
    writer.end();
    const runFiles = fakePssmRunFiles(request.argv);
    // Its warning goes to the diagnostics (stream 3), as without -logfile.
    return {
      path: 'fake',
      threads: 1,
      engineBuild: 'fake-engine',
      messages: 'diagnostics',
      ...(windowMasker === undefined ? {} : { windowMasker }),
      ...(readRecords === undefined ? {} : { readRecords }),
      ...(runFiles.length === 0 ? {} : { runFiles }),
    };
  }

  cancel(runId: string): void {
    this.cancelled.add(runId);
  }

  /** Reads the inputs as the Engine worker's `register` does and checks the record tables. */
  private register(request: EngineRunRequest): RuntimeInfo['readRecords'] {
    let query: RecordKeys | undefined;
    let subject: RecordKeys | undefined;
    for (const role of ['query', 'subject'] as const) {
      const input = request[role];
      // A run of -db has no subject.
      if (input === undefined) continue;
      const actual = recordKeys(fakeRecordKeys(input.bytes, programOf(request), role));
      const mismatch = recordMismatch(input.records, actual);
      if (mismatch !== undefined) {
        if (input.assembled === true) {
          if (role === 'query') query = actual;
          else subject = actual;
        } else {
          throw new InputMismatchError(role, mismatch);
        }
      }
    }
    // A reader's error ends the run, as the engine's run does after the query batches before it
    // (line WQA's D10, 2026-11-19): the fake writes nothing first.
    if (request.query !== undefined) {
      const readerError = fakeReaderError(request.query.bytes, programOf(request), 'query');
      if (readerError !== undefined) throw new Error(readerError);
    }
    if (query === undefined && subject === undefined) return undefined;
    return { ...(query === undefined ? {} : { query }), ...(subject === undefined ? {} : { subject }) };
  }

  /**
   * Writes outputs with the structure of a search, so that the results screen can be built
   * and tested without the engine: up to 200 queries, each but every fourth with HSPs on
   * up to three subjects (the third subject is left out of outfmt 0, as subjects past
   * -num_alignments are), a reverse HSP on a nucleotide subject and, for BLASTN, a one-letter HSP. Every text
   * says that it is not a search result, and the values are marked FAKE, apart from those of the query
   * WIDE_QUERY, which are wide values that NCBI's outfmt 6 can write (fake-wide.ts). The first HSP of each pair has fake
   * aligned rows (`fakeAlignedRows`), but for the wide ones, whose ranges are too long for them, and the second none, so
   * that the gapped alignments of the candidates meet both.
   */
  private writeOutputs(request: EngineRunRequest, writer: RunOutputWriter): void {
    const encoder = new TextEncoder();
    const program = request.argv[0] ?? '';
    const queries =
      request.query !== undefined
        ? fakeRecordKeys(request.query.bytes, programOf(request), 'query').slice(0, 200)
        : [{ id: fakeQueryFileId(request.argv), length: 120 }];
    const subjects =
      request.subject !== undefined
        ? fakeRecordKeys(request.subject.bytes, programOf(request), 'subject').slice(0, 3)
        : FAKE_DATABASE;
    const nucleotide = { query: ['blastn', 'blastx', 'tblastx'].includes(program), subject: ['blastn', 'tblastn', 'tblastx'].includes(program) };
    const translated = { query: program === 'blastx' || program === 'tblastx', subject: program === 'tblastn' || program === 'tblastx' };
    let out0 = `${FAKE_MARKER}\nProgram: ${program}\n`;
    // outfmt 6 has no comment lines; this first line is what makes an exported fake outfmt 6
    // say that it is not a search result. The rows are read by their `out6` ranges.
    let out6 = `# ${FAKE_MARKER}\n`;
    let out7 = `# ${FAKE_MARKER}\n`;
    let hits = '';
    let scores = '';
    const iterations =
      program === 'psiblast'
        ? Math.max(1, Math.min(5, Number.parseInt(optionValue(request.argv, '-num_iterations') ?? '1', 10) || 1))
        : 1;
    let index = 0;
    const length = (text: string) => encoder.encode(text).length;
    queries.forEach((query, qIdx) => {
      out0 += `\nQuery= ${query.id}\n`;
      if (qIdx % 4 === 3) {
        out0 += '\n***** No hits found ***** (FAKE)\n';
        return;
      }
      for (let round = 1; round <= iterations; round++) {
        if (program === 'psiblast' && iterations > 1) out0 += `\nResults from round ${round}\n`;
        let rank = 0;
        subjects.forEach((subject, sIdx) => {
          const shown = sIdx < 2;
          const heading = `> ${subject.id}\nLength=${subject.length}\n\n`;
          const headingStart = length(out0);
          if (shown) out0 += heading;
          const count = 1 + ((qIdx + sIdx) % 2);
          const first = 50 - index / 2;
          const subjectScores: SubjectScores = {
            q_idx: qIdx,
            s_idx: sIdx,
            ...(program === 'psiblast' ? { round } : {}),
            max_score: first,
            total_score: count === 1 ? first : 2 * first - 0.5,
            query_cover: 50,
            e_value: index * 1e-5,
            percent_identity: 100,
            text: { max_score: 'FAKE', total_score: 'FAKE', query_cover: 'FAKE', e_value: 'FAKE', percent_identity: 'FAKE' },
          };
          scores += `${JSON.stringify(subjectScores)}\n`;
          for (let j = 0; j < count; j++) {
            const single = program === 'blastn' && qIdx === 2 && sIdx === 0 && j === 0;
            const wide = query.id === WIDE_QUERY;
            const span = (total: number) => (single ? 1 : Math.max(1, Math.floor(total / 2)));
            const qStart = wide ? WIDE.from : 1 + j;
            const qEnd = wide ? WIDE.to : Math.min(query.length, qStart + span(query.length) - 1);
            const reverse = nucleotide.subject && j === 1;
            const sFrom = wide ? WIDE.from : 1 + j;
            const sTo = wide ? WIDE.to : Math.min(subject.length, sFrom + span(subject.length) - 1);
            const [sStart, sEnd] = reverse ? [sTo, sFrom] : [sFrom, sTo];
            const [pident, mismatch, gapopen, evalue, bitscore] = wide
              ? [WIDE.pident, WIDE.mismatch, WIDE.gapopen, WIDE.evalue, WIDE.bitscore]
              : ['FAKE', '0', '0', 'FAKE', 'FAKE'];
            const row = [query.id, subject.id, pident, String(qEnd - qStart + 1), mismatch, gapopen, qStart, qEnd, sStart, sEnd, evalue, bitscore].join('\t') + '\n';
            const out6Start = length(out6);
            out6 += row;
            out7 += row;
            const sectionStart = length(out0);
            if (shown) out0 += ` Score = FAKE, Expect = FAKE (${FAKE_MARKER})\n Strand=Plus/${reverse ? 'Minus' : 'Plus'}\n\n`;
            const hit: HspRecord = {
              index,
              q_idx: qIdx,
              s_idx: sIdx,
              rank,
              raw_score: 100 - index,
              bit_score: wide ? 1.213e6 : 50 - index / 2,
              e_value: wide ? 1.02e-129 : index * 1e-5,
              q_start: qStart,
              q_end: qEnd,
              s_start: sStart,
              s_end: sEnd,
              query_frame: translated.query ? 1 : null,
              subject_frame: translated.subject ? (reverse ? -1 : 1) : null,
              query_length: Math.max(query.length, qEnd),
              subject_length: Math.max(subject.length, sFrom, sTo),
              ...(j === 0 && !wide ? fakeAlignedRows(qEnd - qStart + 1, sTo - sFrom + 1) : { query_aligned: null, subject_aligned: null }),
              out6: [out6Start, length(out6)],
              out0: shown ? [sectionStart, length(out0)] : null,
              out0_subject: shown ? [headingStart, headingStart + length(heading)] : null,
              ...(program === 'psiblast' ? { round } : {}),
            };
            hits += `${JSON.stringify(hit)}\n`;
            index++;
            rank++;
          }
        });
      }
    });
    writer.write(0, encoder.encode(out0));
    writer.write(6, encoder.encode(out6));
    writer.write(7, encoder.encode(`${out7}# ${index} hits found\n`));
    // The output of the argv's -outfmt (a format besides 0, 6 and 7, or 6 or 7 with fields): the
    // rows of outfmt 6, marked.
    const custom = customOutfmt(request.argv);
    const marked = (value: string) => encoder.encode(`# ${FAKE_MARKER}\n# ${OUTFMT_FLAG} ${value}\n${out6.slice(out6.indexOf('\n') + 1)}`);
    if (custom !== undefined) writer.write(CUSTOM_OUTPUT, marked(custom));
    // The run's archive, as the engine writes it beside the outputs (stream 13): what its -outfmt 11 would write. An own
    // -outfmt 11 is the archive, written above.
    if (archiveOutput(request.argv) === ARCHIVE_STREAM) writer.write(ARCHIVE_STREAM, marked('11'));
    writer.write(HITS_STREAM, encoder.encode(hits));
    writer.write(SUBJECT_SCORES_STREAM, encoder.encode(scores));
    writer.write(DIAGNOSTICS_STREAM, encoder.encode(`Warning: ${FAKE_MARKER}\n`));
  }

  private pause(): Promise<void> {
    return new Promise((resolve) => setTimeout(resolve, this.phaseDelayMs));
  }

  private pauseAbortable(signal: AbortSignal | undefined): Promise<void> {
    if (this.phaseDelayMs <= 0) return Promise.resolve();
    return new Promise((resolve) => {
      if (signal?.aborted === true) {
        resolve();
        return;
      }
      const onAbort = () => {
        clearTimeout(timer);
        resolve();
      };
      const timer = setTimeout(() => {
        signal?.removeEventListener('abort', onAbort);
        resolve();
      }, this.phaseDelayMs);
      signal?.addEventListener('abort', onAbort, { once: true });
    });
  }
}

/**
 * The engine's argument error for a word that the fake does not read, in its form: a short usage,
 * a line of 72 `=`, an empty line and the two posts (the second with two spaces after `Error:`).
 * An option word is `Unknown argument` without its first dash and without a value joined by `=`
 * (`-foo=3` is `"foo"`, as NCBI's reader splits the word at its first `=`); a word that is not one
 * is a positional argument, of which the programs take none.
 */
function unknownArgument(program: ProgramId, word: string): string {
  const post = word.startsWith('-') ? `Unknown argument: "${word.slice(1).split('=')[0]!}"` : `Too many positional arguments (1), the offending value: ${word}`;
  return [
    'USAGE',
    `  ${program} [-h] [-help] [-query input_file] [-subject subject_input_file] [-out output_file]`,
    '',
    'DESCRIPTION',
    '   Fake engine',
    '',
    "Use '-help' to print detailed descriptions of command line arguments",
    '='.repeat(72),
    '',
    `Error: ${post}`,
    `Error:  ${post}`,
    '',
  ].join('\n');
}

/**
 * What a tool's run writes to its standard error when its `-out` opens no file (`runFileName`: through a folder that the
 * run's directory does not have, a name ending in `/`, a folder), with exit status 1, as the engine's run (WW4h probe,
 * 2026-11-28: the reactors of Web run 46124737526): NCBI's "File is not accessible" after a short usage, a line of 72
 * `=` and an empty line for dustmasker and windowmasker's mask (`-ustat`; the engine prints the tool's usage there),
 * alone for segmasker and convert2blastmask, as a command line argument error for blast_formatter. Undefined for
 * windowmasker's `-mk_counts` and `-convert`, which open `-out` without checking it, write no file and end as usual.
 */
function outputNotAccessible(argv: readonly string[], name: string): string | undefined {
  const post = `Argument "out". File is not accessible:  \`${name}'`;
  const tool = argv[0]!;
  switch (tool) {
    case 'segmasker':
    case 'convert2blastmask':
      return `${post}\n\n`;
    case 'blast_formatter':
      return `Command line argument error: ${post}\n`;
    case 'dustmasker':
    case 'windowmasker':
      if (tool === 'windowmasker' && toolOptionValue(argv, '-ustat') === undefined) return undefined;
      return [
        'USAGE',
        `  ${tool} [-h] [-help] [-in input_file_name] [-out output_file_name] (${FAKE_MARKER})`,
        '='.repeat(72),
        '',
        `Error: ${post}`,
        "Error: Application's execution failed",
        `Error:  ${post}`,
        '',
      ].join('\n');
    default:
      return undefined;
  }
}

/** The program of a run: the first word of its argv. */
function programOf(request: EngineRunRequest): ProgramId {
  return request.argv[0] as ProgramId;
}

function fakeArgValue(argv: readonly string[], flag: string): string | undefined {
  for (let i = argv.length - 1; i >= 1; i--) {
    const word = argv[i]!;
    if (word === flag) return argv[i + 1];
    if (word.startsWith(`${flag}=`)) return word.slice(flag.length + 1);
  }
  return undefined;
}

function fakeQueryFileId(argv: readonly string[]): string {
  return fakeArgValue(argv, '-in_pssm') ?? fakeArgValue(argv, '-in_msa') ?? 'query_pssm';
}

function fakePssmRunFiles(argv: readonly string[]): readonly { readonly name: string; readonly bytes: Uint8Array; readonly option: 'out_pssm' | 'out_ascii_pssm' }[] {
  const encoder = new TextEncoder();
  const files: { readonly name: string; readonly bytes: Uint8Array; readonly option: 'out_pssm' | 'out_ascii_pssm' }[] = [];
  const outPssm = fakeArgValue(argv, '-out_pssm');
  if (outPssm !== undefined && outPssm !== '') {
    files.push({ name: outPssm, bytes: encoder.encode(`PssmWithParameters ::= {\n  -- ${FAKE_MARKER}\n}\n`), option: 'out_pssm' });
  }
  const outAscii = fakeArgValue(argv, '-out_ascii_pssm');
  if (outAscii !== undefined && outAscii !== '') {
    files.push({ name: outAscii, bytes: encoder.encode(`Last position-specific scoring matrix computed (${FAKE_MARKER})\n`), option: 'out_ascii_pssm' });
  }
  return files;
}
