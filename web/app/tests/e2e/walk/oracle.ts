// The random walk's rules that need no browser (walk/steps.ts and walk/runner.ts use them; tests/unit/walk.test.ts tests them):
// which comparisons a command of a run gets, the files that the CLI's command writes against those that the page offers, what a
// database run's argv holds, the command of a failed run, the CLI's error that a page's failure or refusal carries, and the walk's
// files that a test leaves in its output folder (which CI uploads).
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, posix, relative, sep } from 'node:path';
import { seqdbNameList } from '../../../src/domain/list-flags';
import { runFileName } from '../../../src/domain/tool-argv';
import { parseShellWords } from './model';

/**
 * Which comparisons a command of a run gets besides its output's bytes: the run's files (-logfile, -export_search_strategy,
 * -out_pssm, -out_ascii_pssm) are those of the run's own command (`own`, the one that Run details shows) only. The page ran that
 * command; the CLI writes another strategy for another -outfmt where an option's effect depends on the format (NCBI 2.17.0
 * blast_args.cpp CFormattingArgs::ExtractAlgorithmOptions: -num_descriptions is ignored above outfmt 4, so `-num_descriptions 5
 * -num_alignments 3` writes a hitlist of 5 at outfmt 0 and of 3 at outfmt 6). The warnings start with the own command's standard
 * error, and the other outputs add theirs to it (expectedWarnings, warningsDifference).
 */
export function nativeChecksOf(format: string, own: string): { readonly runFiles: boolean } {
  return { runFiles: format === own };
}

/** The lines of a text, each with its line end (the last one without, where the text does not end with one). */
export function linesOf(text: string): string[] {
  return text.match(/[^\n]*\n|[^\n]+$/g) ?? [];
}

/** The key, among a run's formats, of the archive that every search run writes besides its outputs (ABI v2 §5 stream 13). */
export const ARCHIVE = '11';

/** The value of the last `-outfmt` of a command's words (`-outfmt V` or `-outfmt=V`), or undefined where it has none. */
function outfmtOf(words: readonly string[]): string | undefined {
  let value: string | undefined;
  for (const [at, word] of words.entries()) {
    if (word === '-outfmt') value = words[at + 1];
    else if (word.startsWith('-outfmt=')) value = word.slice('-outfmt='.length);
  }
  return value;
}

/**
 * The CLI's command of a completed run's archive (ABI v2 §5 stream 13, since version 19): every run that searches writes it, the
 * bytes of the CLI's `losat <argv> -outfmt 11`, with no word of the argv asking for it. It is the run's own command (`words`, as
 * the page shows it) with `-outfmt 11` in place of its -outfmt; none (undefined) where its own -outfmt is 11, the archive then
 * being that output.
 */
export function archiveCommand(words: readonly string[]): string[] | undefined {
  if ((outfmtOf(words) ?? '0').trim().split(/\s+/)[0] === ARCHIVE) return undefined;
  const kept = words.filter((word, at) => word !== '-outfmt' && words[at - 1] !== '-outfmt' && !word.startsWith('-outfmt='));
  return [...kept, '-outfmt', ARCHIVE];
}

/**
 * The order in which the other outputs of a completed run add what their CLI runs write to its warnings, after the run's own
 * output (`own`, of the command `ownWords`), among those it has (`formats`: 0, 6, 7, custom and ARCHIVE): ABI v2 §5 stream 3,
 * "the argv's search first and each search's formats in its order (the tabular ones, then those up to 4)", the archive "in the
 * tabular search after 6 and 7, and before 0 where 0 shares that search and is not the argv's own format". For an own format of
 * 0 or above 4 (all that the walk's runs have: walk/steps.ts EXTRAS draws -outfmt 10 and custom columns of 6 and 7) this is 6, 7,
 * custom, the archive, 0, with one search or two (§7: the tabular search and that of format 0, the argv's own first), but in one
 * case: in psiblast, where the archive keeps a search of its own (§7: a PSSM file saved after one round with
 * `-save_pssm_after_last_round`, `-phi_pattern`, `-subject` with `-in_pssm` or `-in_msa`; with an own -outfmt 18, which the walk does not draw, it would join that one) and format 0 shares the
 * tabular search, the engine (search_groups,
 * web/adapter/src/run.rs) writes the own output, 6, 7, 0, then the archive. The walk keeps 0 last there too, as where it comes
 * changes no text: sharing the own output's search, format 0 adds no line (expectedWarnings) - the search's lines (the queries')
 * are the own output's, and format 0's handler writes none of the warnings that tell formats apart (of -num_descriptions,
 * -line_length and -sorthits above format 4 only, of -sorthsps for formats other than 0: search_groups' comment,
 * blast_args.cpp:2947-2989). Where
 * format 0's hit list size differs, it searches apart, after the archive, as here. A walk that draws an option on which format 0
 * alone warns needs this order to follow search_groups first (hit list sizes and psiblast's cuts). For an own format of 1 to 4 it
 * would depend on whether the run makes two searches (§7), which the walk does not compute: it throws, as a walk that draws such a
 * format needs this order extended first.
 */
export function warningsOrder(formats: readonly string[], own: string, ownWords: readonly string[]): string[] {
  const number = Number((outfmtOf(ownWords) ?? '0').trim().split(/\s+/)[0]);
  if (number >= 1 && number <= 4) throw new Error(`the walk's order of the warnings has no rule for an own -outfmt ${number} (1 to 4): ${ownWords.join(' ')}`);
  return ['6', '7', 'custom', ARCHIVE, '0'].filter((format) => format !== own && formats.includes(format));
}

/**
 * The warnings that Run details shows for a completed run (ABI v2 §5 stream 3), from what the CLI writes for each of the run's
 * outputs alone: the standard error of the run's own command (`own.stderr`), then, output by output in the ABI's order
 * (`others`, warningsOrder: each output's messages), the lines that the output writes more often than the text holds them, the
 * own command's messages counted (`own.messages`: its standard error, and in TBLASTX with `-logfile NAME` the file, which holds
 * them in place of the standard error), so that each text comes once and a post that the output writes several times (the
 * archive writer's `Bad char` post of each byte of a title that it cannot encode) comes as many times.
 */
export function expectedWarnings(own: { readonly stderr: string; readonly messages: string }, others: readonly string[]): string {
  const held = new Map<string, number>();
  for (const line of linesOf(own.messages)) held.set(line, (held.get(line) ?? 0) + 1);
  let text = own.stderr;
  for (const messages of others) {
    const written = new Map<string, number>();
    for (const line of linesOf(messages)) {
      const times = (written.get(line) ?? 0) + 1;
      written.set(line, times);
      if (times > (held.get(line) ?? 0)) {
        text += line;
        held.set(line, times);
      }
    }
  }
  return text;
}

/**
 * How the warnings that Run details shows (`shown`) differ from those that the CLI's runs compose (expectedWarnings, whose order
 * of `own` and `others` this has); undefined where they do not. Where an output writes a line more often than the text holds it,
 * the CLI's texts do not tell which of its copies are the ones held already: the page leaves out those that the run of every
 * format writes, which the archive's run of psiblast with a PSSM file writes after its own posts (each `Bad char` post of a title
 * then keeps its title line), and expectedWarnings the first ones. So any choice of the copies left out is right, and nothing
 * else: the own command's standard error byte for byte, then for each output, in the order, the lines of its text in their order,
 * each as many times as the text needs it.
 */
export function warningsDifference(shown: string, own: { readonly stderr: string; readonly messages: string }, others: readonly string[]): string | undefined {
  const expected = expectedWarnings(own, others);
  const difference = firstDifference(shown, expected);
  if (difference === undefined || !shown.startsWith(own.stderr)) return difference;
  const page = linesOf(shown.slice(own.stderr.length));
  let at = 0;
  let before = own.stderr;
  for (const [index, messages] of others.entries()) {
    const after = expectedWarnings(own, others.slice(0, index + 1));
    const added = linesOf(after.slice(before.length));
    before = after;
    const section = page.slice(at, at + added.length);
    at += added.length;
    if ([...section].sort().join('') !== [...added].sort().join('')) return difference;
    let next = 0;
    for (const line of linesOf(messages)) if (line === section[next]) next += 1;
    if (next < section.length) return difference;
  }
  return at === page.length ? undefined : difference;
}

/** Where a page's text (`shown`) first differs from the CLI's (`expected`): that line of each, whole; undefined where they are equal. */
export function firstDifference(shown: string, expected: string): string | undefined {
  if (shown === expected) return undefined;
  const page = linesOf(shown);
  const cli = linesOf(expected);
  const say = (line: string | undefined): string => (line === undefined ? 'nothing (the text ends)' : JSON.stringify(line));
  let at = 0;
  while (page[at] === cli[at]) at += 1;
  return `line ${at + 1} of the page's ${page.length} is ${say(page[at])}; line ${at + 1} of the CLI's ${cli.length} is ${say(cli[at])}`;
}

/**
 * The folder, inside a native run's own folder, in which the CLI runs: a name of the folder above (`-logfile ../walk.log`) then
 * stays in the run's folder, where `filesUnder` finds it.
 */
export const RUN_FOLDER = 'run';

/** Where the CLI, run in RUN_FOLDER, writes a file that the command names `name`: its path from the run's folder (`run/walk.log`, `walk.log` for `../walk.log`). */
export function writtenPath(name: string): string {
  return name.startsWith('/') ? name : posix.normalize(posix.join(RUN_FOLDER, name));
}

/**
 * Where, from a native run's folder, the CLI's run of `words` (run in RUN_FOLDER) writes its messages to a file: TBLASTX with
 * `-logfile NAME`, which takes the run's warnings and its error in place of the standard error (ABI v2 §5 stream 10), writes the
 * file that NCBI's reading of the name opens, the writtenPath of the name that the engine gives that file (src/domain/tool-argv.ts
 * runFileName, the app's one model of the engine's `RunFiles::log_host_name`: `dir` for `dir/`, `walk.log` for `./walk.log` and
 * `walk.log/`, `../walk.log`). Undefined for another program, without a -logfile, for NCBI's special names (`-`, `""`,
 * `/dev/null`), `.` and a name too long to open, and a file outside the run's folder (an absolute name); a name through a folder
 * that is missing gets its path, where no file is (the CLI then writes to the standard error).
 */
export function loggedPath(words: readonly string[]): string | undefined {
  const step = words.slice(words.lastIndexOf('losat'));
  const at = step.indexOf('-logfile');
  const value = at < 0 ? undefined : step[at + 1];
  if (step[1] !== 'tblastx' || value === undefined) return undefined;
  const name = runFileName('-logfile', value);
  return name === undefined || name.startsWith('/') ? undefined : writtenPath(name);
}

/** The files under `folder`, as path from it (with `/`) → bytes, but those whose path is in `skip` (the inputs that the walk wrote there). */
export function filesUnder(folder: string, skip: ReadonlySet<string> = new Set()): Record<string, Buffer> {
  const files: Record<string, Buffer> = {};
  const visit = (directory: string): void => {
    for (const entry of readdirSync(directory, { withFileTypes: true })) {
      const path = join(directory, entry.name);
      if (entry.isDirectory()) visit(path);
      else {
        const key = relative(folder, path).split(sep).join('/');
        if (!skip.has(key)) files[key] = readFileSync(path);
      }
    }
  };
  visit(folder);
  return files;
}

/**
 * The files of a run that the page offers (name → bytes) against those that the CLI's own command writes (`written`: `filesUnder`
 * the run's folder): each file offered is the CLI's file of its name byte for byte, and each file that the CLI writes is offered.
 * Returns what differs, in both directions ([] where nothing does).
 */
export function runFileProblems(offered: Readonly<Record<string, Uint8Array>>, written: Readonly<Record<string, Uint8Array>>): string[] {
  const problems: string[] = [];
  const covered = new Set<string>();
  for (const [name, bytes] of Object.entries(offered)) {
    const path = writtenPath(name);
    covered.add(path);
    const native = written[path];
    if (native === undefined) problems.push(`${name}: the page offers it (${bytes.length} bytes); the CLI writes no such file`);
    else if (Buffer.compare(Buffer.from(native), Buffer.from(bytes)) !== 0) problems.push(`${name}: the page's ${bytes.length} bytes differ from the CLI's ${native.length}`);
  }
  for (const [path, bytes] of Object.entries(written)) {
    if (!covered.has(path)) problems.push(`${path}: the CLI writes it (${bytes.length} bytes); the page offers no such file`);
  }
  return problems;
}

/** The options of a database's filters and masks that the walk's database step sets (walk/steps.ts DB_FILTERS). */
export const DATABASE_OPTIONS = Object.freeze(['-taxids', '-negative_taxids', '-seqidlist', '-db_soft_mask', '-db_hard_mask']);

/** The names of the databases among a folder's files (one volume each, as the walk's are): the name of each `.nin`/`.pin` index and `.nal`/`.pal` alias. */
export function databaseNames(fileNames: readonly string[]): string[] {
  const names = new Set<string>();
  for (const name of fileNames) {
    const found = /^(.+)\.[np](?:in|al)$/.exec(name);
    if (found !== null) names.add(found[1]!);
  }
  return [...names].sort();
}

/**
 * What the argv of a database run says against what the step set: `-db` names the database chosen (`db`), and of the filters and
 * masks (DATABASE_OPTIONS) the argv holds exactly those set (`set`: option → value), with their values. Returns what differs.
 */
export function databaseArgvProblems(argv: readonly string[], db: string, set: ReadonlyArray<readonly [string, string]>): string[] {
  const valueOf = (flag: string): string | undefined => {
    const at = argv.indexOf(flag);
    return at < 0 ? undefined : (argv[at + 1] ?? '');
  };
  const problems: string[] = [];
  if (valueOf('-db') !== db) problems.push(`-db ${JSON.stringify(valueOf('-db') ?? null)}, not ${JSON.stringify(db)}`);
  const wanted = new Map(set);
  for (const flag of DATABASE_OPTIONS) {
    const value = valueOf(flag);
    const want = wanted.get(flag);
    if (value === want) continue;
    problems.push(want === undefined ? `${flag} ${JSON.stringify(value)}, which the step did not set` : `${flag} ${value === undefined ? 'missing' : JSON.stringify(value)}, not ${JSON.stringify(want)}`);
  }
  return problems;
}

const collapsed = (text: string): string => text.replace(/\s+/g, ' ').trim();

/**
 * The CLI's error, as a page that fails or refuses the same words says it, from what the CLI writes after the warnings that the
 * page shows (`text`): every non-empty line of it, joined, its spaces collapsed (LOSAT's options error is two lines, `LOSAT
 * query/options error: <reason>` and `Please refer to the LOSAT user manual.`, and the reason is the line that tells two such
 * errors apart); where NCBI's argument reader posts its error (the usage, then `Error: <post>` and `Error:  <post>`), the last
 * post, from its `Error:` line on (a post may go on over lines), without its `Error:`.
 */
export function cliError(text: string): string {
  const lines = text.split('\n').filter((line) => line.trim() !== '');
  let post = lines.length - 1;
  while (post >= 0 && !lines[post]!.startsWith('Error:')) post -= 1;
  return collapsed((post < 0 ? lines : lines.slice(post)).join('\n').replace(/^Error:\s*/, ''));
}

/**
 * What the CLI writes for a failed run, read as compareWithNative reads a run's messages (steps.ts messagesOf: its standard error,
 * `stderr`, and the file of TBLASTX's `-logfile NAME`, `logged`, '' where none): the standard error, then the file's text after
 * its leading warning posts (its first lines that start with NCBI's `Warning:`). In TBLASTX with `-logfile NAME` the file holds the
 * run's warnings and its error in place of the standard error (ABI v2 §5 stream 10), and the page shows the file among the run's
 * files, not those warnings before its error; what stays on the standard error (LOSAT's own refusals, and the `WARNING:  <token> is
 * not a valid seqid string.` lines of an alias file's id list, which the page shows before its error: LOSAT/src/api/start_tests.rs
 * alias_list_lines_go_to_the_calls_diagnostics_with_a_logfile) comes first, so that the warnings shown are its start and the error
 * that failureWordsProblem takes after them is the CLI's error, not the file's warnings. Elsewhere it is the standard error. The
 * file's warnings are not judged here: the walk does not read a failed run's kept files (line WQA, coordinator's call on review
 * r2 L1 of #2177, 2026-12-22).
 */
export function failedRunMessages(logged: string, stderr: string): string {
  const lines = logged.split(/(?<=\n)/);
  let at = 0;
  while (at < lines.length && (lines[at]!.startsWith('Warning:') || lines[at]!.trim() === '')) at += 1;
  return stderr + lines.slice(at).join('');
}

/**
 * A page's failure (or refusal) against what the CLI writes for the same words (`stderr`: its standard error, or for a failed run
 * failedRunMessages): the warnings that the page shows before its error (`shown`, '' where none) are the start of it as the CLI
 * wrote it, and the page's message carries the CLI's error that follows them (`cliError`: every line of it, or NCBI's last
 * argument post). Returns what differs, or undefined.
 */
export function failureWordsProblem(message: string, shown: string, stderr: string): string | undefined {
  if (!stderr.startsWith(shown)) return `the warnings shown (${JSON.stringify(shown.slice(0, 200))}) are not the start of the CLI's standard error (${JSON.stringify(stderr.slice(0, 200))})`;
  const error = cliError(stderr.slice(shown.length));
  if (error === '') return `the CLI writes no error after the warnings shown (${JSON.stringify(stderr.slice(0, 200))})`;
  if (collapsed(message).includes(error)) return undefined;
  return `the page says ${JSON.stringify(collapsed(message).slice(0, 300))}; the CLI's error is ${JSON.stringify(error)}`;
}

/**
 * The input that a refusal of Run LOSAT asks for, where the refusal is one of the form's asks for its inputs that judgeRefusal
 * (steps.ts) checks against the walk's inputs (src/application/draft.ts problemOf): `add` ("Add the query sequences: paste them or
 * open FASTA files."), `excluded` ("Every subject record is excluded."). Undefined for any other refusal.
 */
export function inputRefusal(message: string): { readonly role: 'query' | 'subject'; readonly ask: 'add' | 'excluded' } | undefined {
  for (const role of ['query', 'subject'] as const) {
    if (message.startsWith(`Add the ${role} sequences`)) return { role, ask: 'add' };
    if (message === `Every ${role} record is excluded.`) return { role, ask: 'excluded' };
  }
  return undefined;
}

/**
 * A refusal of a press against the CLI's standard error for the press's words (failureWordsProblem, no warnings shown). The form
 * asks for its inputs before it judges the words (draft.ts prepareAndEnqueue: problemOf comes first for any argv that prints
 * nothing), so where the walk gave no inputs (`inputsGiven` false) a refusal that asks for an input (`inputRefusal`) is the form's
 * verdict on the inputs, which judgeRefusal judges, not on the words; with inputs given (ones that fit the mode), the press is
 * decided on the words, and the refusal carries the CLI's error. Returns what differs, or undefined.
 */
export function refusalWordsProblem(refused: string, stderr: string, inputsGiven: boolean): string | undefined {
  if (!inputsGiven && inputRefusal(refused) !== undefined) return undefined;
  return failureWordsProblem(refused, '', stderr);
}

/**
 * The help and version words of the command line that the walk's printed step presses (line WQA's D14). Each prints its text, exit
 * status 0, with inputs or without, but `--help`, which NCBI BLAST+ 2.17.0 refuses as LOSAT's CLI does: its usage, then `Error:
 * Unknown argument: "-help"`, exit status 1 (printedRuns; the step checks both against the CLI: printed-refused, printed-bytes).
 */
export const PRINTED = Object.freeze(['-h', '-help', '-help-full', '--help', '-xmlhelp', '-version', '-version-full', '-version-full-xml', '-version-full-json']);

/**
 * The runs that Run LOSAT says that it starts (its label) for the printed word `word` (PRINTED) where the inputs make `searches`
 * searches: one for a word that prints, whatever the inputs (line WQA's D20, S3-2: src/application/draft.ts runCount), and the
 * searches for `--help`, whose argv prints nothing (the press then refuses it with the CLI's error).
 */
export function printedRuns(word: string, searches: number): number {
  return word === '--help' ? searches : 1;
}

/**
 * The inputs that the printed step gives the form, drawn from `draws`: none (7 in 10; a word that prints runs without them,
 * `--help` is asked for its inputs: judgeRefusal),
 * or ones that hit in the mode (steps.ts fitTexts), of which half also search two inputs of one role apart (`apart`: a file that
 * fits besides the role's pasted text, mode separate), so that the inputs make two searches and the walk presses a printed word
 * where they make several (S3-2's case, printedRuns).
 */
export function printedInputs(draws: { next(): number; pick<T>(items: readonly T[]): T }): { readonly given: boolean; readonly apart?: 'query' | 'subject' } {
  if (draws.next() >= 0.3) return { given: false };
  return draws.next() < 0.5 ? { given: true, apart: draws.pick(['query', 'subject'] as const) } : { given: true };
}

/**
 * Whether a failed run's message is the reader's error on an input that starts with a byte order mark (line WQA's D10, D13), in
 * the page's words, which are the CLI's: the engine writes NCBI's `CFastaReader: ` as `FASTA input: ` (LOSAT/src/wording.rs
 * CLASS_PREFIXES): `LOSAT query error: FASTA input: Near line 1, there's a line that doesn't look like plausible data, ...`. The
 * judge of such a run in a walk without the native CLI (steps.ts verifyRun); with it, the CLI's error is (failedAsNative).
 */
export function isReaderLineError(message: string): boolean {
  return /FASTA input: Near line \d+, there's a line that doesn't look like plausible data/.test(message);
}

/**
 * What the page shows of a failed search run, which has no Run details (src/application/results.ts: phase 'unavailable' for a
 * search run that did not complete; ResultsPanel.vue renders RunDetails for phase 'ready' only): the command of its kept outputs
 * (`result-command` in `results-failed-outputs`, '' where it keeps none), and its summary (ResultsPanel.vue): the Options
 * (`results-run-options`: the argv's words after the program and the two inputs, `defaults` where none, then ` · group run P of
 * S` for a run of a group), the Database (`results-database`) and the Query file (`results-query-file`: -in_pssm or -in_msa and
 * its name), each undefined where the page does not show it.
 */
export interface FailedRunShown {
  readonly kept: string;
  readonly options: string | undefined;
  readonly database: string | undefined;
  readonly queryFile: string | undefined;
}

/**
 * The name under which the walk gives the CLI an input of a failed run: the user's file as given by its own name (`given`), and a
 * file that LOSAT makes (pasted text, several files, records left out) by the run's number, the mode and the role
 * (`losat-run3-blastp.query.fa`). The page's own name of a made file also has the argv's task, where it sets one, and the time the
 * run was queued (madeNameOf in steps.ts reads them from the run's outfmt 6 file, which a failed run lacks); the errors of a failed
 * run do not name a made input (the reader's names a line, the engine's none), so the CLI's error is the same.
 */
export function failedInputName(run: number, program: string, role: 'query' | 'subject', given?: string): string {
  return given ?? `losat-run${run}-${program}.${role}.fa`;
}

/**
 * The command of a failed search run, from one owner per run: the command of its kept outputs where the page shows outputs (the
 * command that the CLI runs to write them, as the page shows it), else `losat <program>`, the query, the subject and the words of
 * the summary's Options: the query by the summary's Query file or by `-query <names.query>`, the subject by the summary's Database
 * (`-db`, written as the argv writes a database's name: seqdbNameList) or by `-subject <names.subject>`. The program and the
 * names are the walk's own record of the press (failedInputName); what the page shows decides the rest. The built command has no
 * `BLASTDB=`, which the page's commands write only for a database whose search finds a file in a folder below the pick's root
 * (src/domain/blast-db.ts searchPathFiles), and the walk picks a database's files without folders (the database step). Undefined
 * where the page shows neither kept outputs nor the summary's Options.
 */
export function failedRunCommand(shown: FailedRunShown, program: string, names: Readonly<Record<'query' | 'subject', string>>): string[] | undefined {
  if (shown.kept.trim() !== '') return parseShellWords(shown.kept.trim());
  if (shown.options === undefined) return undefined;
  const text = shown.options.trim().replace(/\s*·\s*group run \d+ of \d+$/, '');
  const options = text === 'defaults' ? [] : parseShellWords(text);
  const query = shown.queryFile !== undefined ? parseShellWords(shown.queryFile.trim()) : ['-query', names.query];
  const subject = shown.database !== undefined ? ['-db', seqdbNameList('-db', [shown.database])] : ['-subject', names.subject];
  return ['losat', program, ...query, ...subject, ...options];
}

/** The files of a failed run's command (failedRunCommand): of each role whose bytes the walk gave, those bytes under the name that the command's `-query` or `-subject` gives them (none for a `-db` or a Query file). */
export function failedRunInputs(words: readonly string[], bytes: Readonly<Record<'query' | 'subject', Uint8Array | undefined>>): Array<{ readonly name: string; readonly bytes: Uint8Array }> {
  return (['query', 'subject'] as const).flatMap((role) => {
    const at = words.indexOf(`-${role}`);
    const name = at < 0 ? undefined : words[at + 1];
    const given = bytes[role];
    return name === undefined || given === undefined ? [] : [{ name, bytes: given }];
  });
}

/** Writes the walk's record `value` (walk-steps.json, walk-shrunk.json) as the file `name` of the test's output folder (`outputPath`, which CI uploads); returns its path. */
export function saveWalkFile(outputPath: (name: string) => string, name: string, value: unknown): string {
  const path = outputPath(name);
  mkdirSync(dirname(path), { recursive: true });
  writeFileSync(path, JSON.stringify(value, null, 1));
  return path;
}
