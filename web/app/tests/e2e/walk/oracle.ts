// The random walk's rules that need no browser (walk/steps.ts and walk/runner.ts use them; tests/unit/walk.test.ts tests them):
// which comparisons a command of a run gets, the files that the CLI's command writes against those that the page offers, what a
// database run's argv holds, the CLI's error that a page's failure or refusal carries, and the walk's files that a test leaves in
// its output folder (which CI uploads).
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, posix, relative, sep } from 'node:path';

/**
 * Which comparisons a command of a run gets besides its output's bytes: the warnings and the run's files (-logfile,
 * -export_search_strategy, -out_pssm, -out_ascii_pssm) are those of the run's own command (`own`, the one that Run details
 * shows) only. The page ran that command; the CLI writes other warnings and another strategy for another -outfmt where an
 * option's effect depends on the format (NCBI 2.17.0 blast_args.cpp CFormattingArgs::ExtractAlgorithmOptions: -num_descriptions
 * is ignored above outfmt 4, so `-num_descriptions 5 -num_alignments 3` writes a hitlist of 5 at outfmt 0 and of 3 at outfmt 6).
 */
export function nativeChecksOf(format: string, own: string): { readonly warnings: boolean; readonly runFiles: boolean } {
  const isOwn = format === own;
  return { warnings: isOwn, runFiles: isOwn };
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

/** The CLI's error, as a page that fails or refuses the same words says it: the last line of its standard error, without a first `Error:`, its spaces collapsed. */
export function cliError(stderr: string): string {
  const lines = stderr.split('\n').filter((line) => line.trim() !== '');
  return collapsed((lines[lines.length - 1] ?? '').trim().replace(/^Error:\s*/, ''));
}

/**
 * A page's failure (or refusal) against the CLI's standard error for the same words: the warnings that the page shows before its
 * error (`shown`, '' where none) are the start of the CLI's standard error as it wrote it, and the page's message carries the CLI's
 * error (`cliError`) that follows them. Returns what differs, or undefined.
 */
export function failureWordsProblem(message: string, shown: string, stderr: string): string | undefined {
  if (!stderr.startsWith(shown)) return `the warnings shown (${JSON.stringify(shown.slice(0, 200))}) are not the start of the CLI's standard error (${JSON.stringify(stderr.slice(0, 200))})`;
  const error = cliError(stderr.slice(shown.length));
  if (error === '') return `the CLI writes no error after the warnings shown (${JSON.stringify(stderr.slice(0, 200))})`;
  if (collapsed(message).includes(error)) return undefined;
  return `the page says ${JSON.stringify(collapsed(message).slice(0, 300))}; the CLI's error is ${JSON.stringify(error)}`;
}

/** Writes the walk's record `value` (walk-steps.json, walk-shrunk.json) as the file `name` of the test's output folder (`outputPath`, which CI uploads); returns its path. */
export function saveWalkFile(outputPath: (name: string) => string, name: string, value: unknown): string {
  const path = outputPath(name);
  mkdirSync(dirname(path), { recursive: true });
  writeFileSync(path, JSON.stringify(value, null, 1));
  return path;
}
