// Search conditions are represented only as a LOSAT CLI argv (plan §5.3). The same argv
// is validated and run by the engine, shown as the CLI command, and stored in sessions.
import { ARCHIVE_STREAM, CUSTOM_OUTPUT, type InputRole, type ProgramId, type RunOutput, type StoredOutput } from 'losat/domain';
import { seqdbNameList } from './list-flags';
import { FILES_OUT, isFilesOutput, OUTFMT_FLAG, outfmtOption, sideFileExtension } from './output-format';

/**
 * Flags that the application manages itself; users cannot set them. A run writes outfmt 0, 6
 * and 7, and -outfmt in "Additional options" may add one (domain/output-format.ts).
 */
export const RESERVED_FLAGS: readonly string[] = Object.freeze(['-query', '-subject', '-out', '-num_threads']);

/** The modes whose CLI has -mt_mode, which needs -num_threads (TBLASTX's has none). */
const MT_MODE_PROGRAMS: readonly ProgramId[] = Object.freeze(['blastn', 'blastp', 'blastx', 'tblastn']);

/**
 * Why a word of "Additional options" is refused before the engine reads it: options that the
 * application manages, and `-db` which is chosen in the Subject panel. The words of the CLI's
 * help and version (`-h`, `-help`, `-help-full`, `-xmlhelp`, `-version` and its full forms) are
 * not refused: the engine prints the command line's text for them and searches nothing (*start*'s
 * `prints`; line WQA's D14, 2026-11-20). Database filters (`-seqidlist`, `-taxids`, `-db_soft_mask`,
 * etc.) and BLASTN's `-filtering_db` are no longer refused here (WQA D12b + RG-D4 W2); `-remote`
 * and `-entrez_query` remain refused by the engine.
 */
export function refusedWord(program: ProgramId, word: string): string | undefined {
  // -flag=value is the command line's form of -flag value too.
  const flag = word.split('=', 1)[0]!;
  if (flag === '-num_threads') return '-num_threads is set in the form: Threads';
  if (flag === '-db') return '-db is set in the form: Subject';
  if (flag === '-in_pssm' && (program === 'psiblast' || program === 'tblastn')) return '-in_pssm is set in the form: Query';
  if (flag === '-in_msa' && program === 'psiblast') return '-in_msa is set in the form: Query';
  if (RESERVED_FLAGS.includes(flag) || (flag === '-mt_mode' && MT_MODE_PROGRAMS.includes(program))) return `${flag} is managed by LOSAT`;
  return undefined;
}

/**
 * The names that stand for a pasted text in the source list and in the argv that the form validates. The argv of a run names a
 * file that LOSAT makes (pasted text, several files, a file with records left out) by the run's own name (`inputFileName`:
 * `losat-run3-blastn-20261123T101530Z.query.fa`; line WQA's D22, DECISIONS 44), which the run has only when it is queued.
 */
export const PASTED_NAMES = Object.freeze({ query: 'query.fa', subject: 'subject.fa' } as const);

export interface ArgvInput {
  readonly program: ProgramId;
  /** Query FASTA name (`-query`). Provide either `queryName` or `queryFile`. */
  readonly queryName?: string;
  /** File-based query (`-in_pssm` or `-in_msa`). Takes precedence over `queryName` when present. */
  readonly queryFile?: { readonly flag: '-in_pssm' | '-in_msa'; readonly name: string };
  /** Subject FASTA name (`-subject`). Provide either `subjectName` or `databaseName`. */
  readonly subjectName?: string;
  /**
   * Local BLAST database name (`-db`), as the database is called (`my dbs/nt`): the argv writes it as the command line
   * reads it (`seqdbNameList`: `"my dbs/nt"`), and throws for a name it cannot carry (a double quote). Takes precedence
   * over `subjectName` when present.
   */
  readonly databaseName?: string;
  /**
   * The inputs that the file of `-import_search_strategy` supplies (`losat/ports`, `StrategyInputs`): the argv does not name
   * them, as an input that it names takes the place of the file's.
   */
  readonly supplied?: readonly InputRole[];
  /** Parameters the user set explicitly, in display order. `true` means a bare flag. */
  readonly parameters: ReadonlyArray<readonly [flag: string, value: string | true]>;
  /** Words of other options, as on a command line ("Additional options", `splitOptions`), after the parameters. */
  readonly extra?: readonly string[];
}

/**
 * The argv of a run as the user's command: a run that printed the command line's help or version (`RunSnapshot.prints`) read
 * no input, so its command names none (`blastn -version`), where the engine's argv has the names that `buildArgv` writes
 * (the run's own names of its two inputs, `Coordinator.enqueueAll`). Where the run is shown as a command, it takes the argv from here (line WQA's
 * D20, 2026-11-23).
 */
export function userArgv(run: { readonly argv: readonly string[]; readonly prints?: unknown }): readonly string[] {
  return run.prints === undefined ? run.argv : [run.argv[0]!, ...argvParts(run.argv).options];
}

/** The options by which `buildArgv` names an input, of each role. */
const INPUT_OPTIONS: Readonly<Record<InputRole, readonly string[]>> = { query: ['-query', '-in_pssm', '-in_msa'], subject: ['-subject', '-db'] };

/** The parts of an argv of `buildArgv`. */
export interface ArgvParts {
  /** The option of the role's input and its value; none for an input that the search strategy file supplies (`ArgvInput.supplied`). */
  readonly query?: readonly [flag: string, name: string];
  readonly subject?: readonly [flag: string, name: string];
  /** The words after the inputs. */
  readonly options: readonly string[];
}

export function argvParts(argv: readonly string[]): ArgvParts {
  const pair = (role: InputRole) => {
    const at = nameAt(argv, role);
    return at === undefined ? {} : { [role]: [argv[at - 1]!, argv[at]!] as const };
  };
  return { ...pair('query'), ...pair('subject'), options: argv.slice(Math.max(nameAt(argv, 'query') ?? 0, nameAt(argv, 'subject') ?? 0) + 1) };
}

/** Where the name of the role's input is in an argv of `buildArgv`; undefined for an input that the argv does not name. */
function nameAt(argv: readonly string[], role: InputRole): number | undefined {
  const at = role === 'subject' && nameAt(argv, 'query') !== undefined ? 4 : 2;
  return at < argv.length && INPUT_OPTIONS[role].includes(argv[at - 1]!) ? at : undefined;
}

/**
 * Builds `[program, -query|-in_pssm|-in_msa, name, -subject|-db, name, ...parameters]`, without the pair of an input that
 * the search strategy file supplies (`argvParts` reads it back).
 * Engine defaults are never written out, so the CLI command stays minimal.
 */
export function buildArgv(input: ArgvInput): readonly string[] {
  const supplies = (role: InputRole) => input.supplied?.includes(role) === true;
  const queryPair: readonly string[] = supplies('query')
    ? []
    : input.queryFile !== undefined
      ? [input.queryFile.flag, input.queryFile.name]
      : ['-query', input.queryName ?? PASTED_NAMES.query];
  const subjectPair: readonly string[] = supplies('subject')
    ? []
    : input.databaseName !== undefined
      ? ['-db', seqdbNameList('-db', [input.databaseName])]
      : ['-subject', input.subjectName ?? PASTED_NAMES.subject];
  const argv = [input.program, ...queryPair, ...subjectPair];
  for (const [flag, value] of input.parameters) {
    if (!flag.startsWith('-')) throw new Error(`parameter must start with "-": ${flag}`);
    if (RESERVED_FLAGS.includes(flag) || flag === '-db' || flag === '-in_pssm' || flag === '-in_msa') {
      throw new Error(`${flag} is managed by LOSAT`);
    }
    argv.push(flag);
    if (value !== true) argv.push(value);
  }
  for (const word of input.extra ?? []) {
    const refused = refusedWord(input.program, word);
    if (refused !== undefined) throw new Error(refused);
    // The engine reads the argv as one NUL-separated text whose last empty word it drops, and a
    // run adds -num_threads after the words, which a last -- would leave out of the options: a
    // word that the validation and the run would read differently is refused.
    const unread = word === '' ? "''" : word === '--' ? '--' : word.includes('\0') ? 'a NUL character' : undefined;
    if (unread !== undefined) throw new Error(`Additional options: ${unread} is not accepted`);
    argv.push(word);
  }
  return Object.freeze(argv);
}

/**
 * The words of options typed as on a POSIX shell's command line ("Additional options"):
 * separated by white space, with '…' and "…" quoting and \ escaping, so that the words of
 * `toShellCommand` read back as they were written. Throws on an unclosed quote.
 */
export function splitOptions(text: string): readonly string[] {
  const words: string[] = [];
  let word: string | undefined;
  for (let i = 0; i < text.length; i++) {
    const c = text[i]!;
    if (/\s/.test(c)) {
      if (word !== undefined) words.push(word);
      word = undefined;
    } else if (c === "'") {
      const end = text.indexOf("'", i + 1);
      if (end < 0) throw new Error("Additional options: a quote (') is not closed");
      word = (word ?? '') + text.slice(i + 1, end);
      i = end;
    } else if (c === '"') {
      let part = '';
      for (i++; i < text.length && text[i] !== '"'; i++) {
        // In double quotes, \ escapes only " \ $ ` (POSIX).
        if (text[i] === '\\' && i + 1 < text.length && '"\\$`'.includes(text[i + 1]!)) i++;
        part += text[i];
      }
      if (i >= text.length) throw new Error('Additional options: a quote (") is not closed');
      word = (word ?? '') + part;
    } else if (c === '\\' && i + 1 < text.length) {
      word = (word ?? '') + text[++i];
    } else {
      word = (word ?? '') + c;
    }
  }
  if (word !== undefined) words.push(word);
  return Object.freeze(words);
}

/** The line that ends the usage of an argument error of the engine (72 `=`): its posts follow. */
const POSTS_RULE = '='.repeat(72);

/**
 * What the posts of an argument error of the engine name: the options (`flags`, as `-name`), and
 * the words as they were typed (`words`: `Unknown argument: "foo"` names `-foo`, `Invalid argument: W`
 * and `the offending value: W` name W). The posts write option names without their dash, except
 * `Argument "-name". Value is missing`; a backquoted word after `argument:  ` is an option name only
 * after "Incompatible with" and "required by" (after "cannot be converted" and "Illegal value" it
 * is the value), and a name after "defined already: ". No look-behind (older Safari).
 */
function namedByPosts(posts: string): { readonly flags: ReadonlySet<string>; readonly words: ReadonlySet<string> } {
  const flags = new Set<string>();
  const words = new Set<string>();
  for (const found of posts.matchAll(/Argument "-?([^"\s]+)"/g)) flags.add(`-${found[1]!}`);
  for (const found of posts.matchAll(/(?:Incompatible with|required by) argument:\s+`([^'\s]+)'/g)) flags.add(`-${found[1]!}`);
  for (const found of posts.matchAll(/defined already: (\S+)/g)) flags.add(`-${found[1]!}`);
  for (const found of posts.matchAll(/Unknown argument: "([^"]*)"/g)) words.add(`-${found[1]!}`);
  for (const found of posts.matchAll(/(?:Invalid argument: |the offending value: )(.+)/g)) words.add(found[1]!.trimEnd());
  return { flags, words };
}

/**
 * The fields of the form that a refusal of the argv names (WA2-AX-05), which are marked as refused
 * and point to it: the options that it names (`-word_size`, not the `e-value` of a sentence), and
 * whether "Additional options" is one of them, as the Web's own messages about its words say
 * ("Additional options: …", "-evalue is set in the form: …"), or as an option or a word typed there
 * is named. An option typed in "Additional options" is that field's, not the form's field of the
 * same flag.
 *
 * Two kinds of message are read. The engine's argument error is its usage, a line of 72 `=`, an
 * empty line and two posts: only the posts are read, since the usage names every option of the
 * program (`namedByPosts`). Any other message (the engine's one-line refusal, the Web's own) is
 * read whole up to its first empty line, with options named by their dash.
 */
export function refusedFields(message: string, extra: string): { readonly extra: boolean; readonly flags: ReadonlySet<string> } {
  const lines = message.split(/\r?\n/);
  const rule = lines.indexOf(POSTS_RULE);
  let words: readonly string[];
  try {
    words = splitOptions(extra);
  } catch {
    words = [];
  }
  const typed = words.map((word) => word.split('=', 1)[0]!);
  if (rule >= 0) {
    const { flags, words: named } = namedByPosts(lines.slice(rule + 1).join('\n'));
    return {
      extra: words.some((word) => named.has(word)) || typed.some((word) => flags.has(word) || named.has(word)),
      flags: new Set([...flags].filter((flag) => !typed.includes(flag))),
    };
  }
  // The sentence ends at its first empty line.
  const sentence = message.split(/\n[ \t]*\n/, 1)[0]!;
  // No look-behind (`(?<!…)`): a bundle with one does not load in an older Safari.
  const named = new Set([...sentence.matchAll(/(?:^|[^\w-])(-[A-Za-z][A-Za-z0-9_]*)/g)].map((found) => found[1]!));
  // A word typed there that is not an option name (`--help`, `evalue` without its `-`) is named as
  // the start of the sentence ("--help is not available in the browser") or in quotes; the whole
  // word is named (`'evalue=10'`).
  const quoted = (word: string) => word !== '' && (sentence.includes(`'${word}'`) || (sentence.startsWith(word) && /^\s|^$/.test(sentence.slice(word.length))));
  return {
    extra: message.startsWith('Additional options') || typed.some((word) => named.has(word) || quoted(word)) || words.some(quoted),
    flags: new Set([...named].filter((flag) => !typed.includes(flag))),
  };
}

/** Environment variables that a CLI reproduction command sets before `losat`. */
export interface CommandEnv {
  /**
   * The relative folders for `BLASTDB=<folders>` (`:` between them) whose taxonomy or GI mask files a folder-picked `-db`
   * finds along NCBI's search path (`AssembledSearchDirectory.blastdbEnv`).
   */
  readonly blastdb?: string;
}

/**
 * Renders the CLI command that reproduces one output of a run, as a copyable POSIX shell
 * command. `-outfmt` is always written: several programs reject their CLI default format, so a
 * command without it may not run. The command of a format that every run writes has the
 * format's -outfmt in place of the argv's; that of the argv's own -outfmt is the argv, with
 * `-out results` for 13 and 14, which the CLI writes as files (the files of the archive).
 */
export function toShellCommand(argv: readonly string[], output: RunOutput, env?: CommandEnv): string {
  return shellWords(commandWords(argv, output, env));
}

/**
 * The words of `toShellCommand`'s command, also of the run's archive (stream 13), which is what -outfmt 11 writes (an own
 * -outfmt 11 is the argv's own output). An input stands under the name that LOSAT reads it under (`renamedInputs`).
 */
export function commandWords(argv: readonly string[], output: StoredOutput, env?: CommandEnv, inputs: CommandInputs = {}): readonly string[] {
  return [...envWords(env), 'losat', ...withInputNames(outputArgv(argv, output), inputs, 'losat')];
}

/** What the commands of a search know of one of its inputs (`InputSnapshot`). */
export interface CommandInput {
  /** The name that a compressed input has once decompressed (`InputSnapshot.plainName`, `q.fa` of `q.fa.gz`). */
  readonly plainName?: string | undefined;
  /**
   * The SHA-256 of the input's exact bytes, as the engine read them (`InputSnapshot.sha256`, headers and line ends included):
   * two inputs of one name with other bytes are two files.
   */
  readonly sha256?: string | undefined;
}

/** A search's inputs by role, as its commands know them. */
export interface CommandInputs {
  readonly query?: CommandInput | undefined;
  readonly subject?: CommandInput | undefined;
}

/** Whose command reads the inputs: LOSAT reads a compressed file as it is, NCBI BLAST+ does not. */
export type CommandReader = 'losat' | 'ncbi';

/** An input that a command reads under another name than the argv's, and how the file gets that name. */
export interface RenamedInput {
  readonly role: 'query' | 'subject';
  /** The file as the user gave it (`q.fa.gz`): the argv's word of `role`, or the query's where one file is given twice. */
  readonly name: string;
  /** The name that the command reads it under (`q.fa`). */
  readonly to: string;
  /** Whether the file is decompressed to `to` (a compressed file, for BLAST+), or copied to it. */
  readonly decompress: boolean;
}

/**
 * The inputs that the command of one output of a search reads under a name of its own (`commandWords`, `ncbiCommandWords`),
 * so that each name of the command is one file. The one rule of both commands; `reader` says whose.
 */
export function renamedInputs(argv: readonly string[], output: StoredOutput, inputs: CommandInputs, reader: CommandReader): readonly RenamedInput[] {
  return inputNames(outputArgv(argv, output), [], inputs)[reader];
}

/**
 * The inputs that both commands of `words` read under a name of their own, chosen once for both (REV-NCBICMD3 SF2): one line
 * says to make the files of both in one folder, so a name that the line gives is one file. `words` are a search's argv as
 * its command writes it, `after` the words of a command that runs after it in the same folder (`madeCommandWords`'
 * blast_formatter). An input gets a name of its own
 * - for BLAST+, where it is compressed: BLAST+ does not read it, so it is decompressed to the name that it has without its
 *   suffix (`plainName`);
 * - where the query and the subject are two files of one name (other bytes, `sha256`): one name would read one of them for
 *   both, so the subject is copied;
 * - where a command writes a file of its name (`writesName`: an -outfmt 13 or 14 report, an archive, REV-NCBICMD2 O2):
 *   BLAST+ 2.17.0 opens -out first and empties the input, so it is copied.
 * A copy is the same file for both commands, unless BLAST+ reads the input decompressed. Each name is the first free one
 * with `_1`, `_2`, … before its extension (`x_1.fa`): one that no word of the commands has (the other input as given, a
 * -logfile, the value of a `-flag=value` word, each also as the last part of its path: `commandNames`), that no command
 * writes, and that no file named before it has. Names are compared as `fileNameKey` does. A query and a subject of one
 * name and the same bytes (or bytes not known) are one file, read under one name.
 */
function inputNames(words: readonly string[], after: readonly string[], inputs: CommandInputs): Readonly<Record<CommandReader, readonly RenamedInput[]>> {
  const names: Record<CommandReader, RenamedInput[]> = { losat: [], ncbi: [] };
  const at = { query: fileAt(words, 'query'), subject: fileAt(words, 'subject') };
  const oneName = isOneName(words);
  const twoFiles = oneName && twoFilesOfOneName(words, inputs);
  const writes = writesName([words, after]);
  const made: string[] = [];
  /** The free name for a file of `role` that is `base` as given: the role's own word is no other file. */
  const free = (role: 'query' | 'subject', base: string) => {
    const taken = new Set([...commandNames([...words.filter((_, index) => index !== at[role]), ...after]), ...made].map(fileNameKey));
    const name = freeName(base, (candidate) => taken.has(fileNameKey(candidate)) || writes(candidate));
    made.push(name);
    return name;
  };
  for (const role of ['query', 'subject'] as const) {
    const place = at[role];
    if (place === undefined) continue;
    const name = words[place]!;
    if (role === 'subject' && oneName && !twoFiles) {
      for (const reader of ['losat', 'ncbi'] as const) {
        const same = names[reader].find((other) => other.role === 'query');
        if (same !== undefined) names[reader].push({ ...same, role });
      }
      continue;
    }
    const plain = inputs[role]?.plainName;
    if (plain !== undefined) names.ncbi.push({ role, name, to: free(role, plain), decompress: true });
    if ((role === 'subject' && twoFiles) || writes(name)) {
      const copy = { role, name, to: free(role, name), decompress: false };
      names.losat.push(copy);
      if (plain === undefined) names.ncbi.push(copy);
    }
  }
  return names;
}

/** Where the words name the input file of `role` (`nameAt`); undefined for a database, which is no file of its name. */
function fileAt(words: readonly string[], role: InputRole): number | undefined {
  const at = nameAt(words, role);
  return at === undefined || words[at - 1] === '-db' ? undefined : at;
}

/** Whether the words name a query file and a subject file of one name (`fileNameKey`). */
function isOneName(words: readonly string[]): boolean {
  const [query, subject] = [fileAt(words, 'query'), fileAt(words, 'subject')];
  return query !== undefined && subject !== undefined && fileNameKey(words[query]!) === fileNameKey(words[subject]!);
}

/**
 * Whether the query and the subject of a search are two files of one name (`fileNameKey`): other bytes (`sha256`). One file
 * given twice, or files whose bytes are not known, are one file.
 */
export function twoFilesOfOneName(argv: readonly string[], inputs: CommandInputs): boolean {
  const query = inputs.query?.sha256;
  const subject = inputs.subject?.sha256;
  return (
    isOneName(argv) &&
    query !== undefined &&
    subject !== undefined &&
    query !== subject
  );
}

/**
 * The names that words give: each word, and the value of each `-flag=value` word (`-export_search_strategy=x.fa`), each
 * also as the last part of its path (`lastName`: `./x.fa`, `sub/../x.fa`, `/proc/self/cwd/x.fa`, REV-NCBICMD3 SF1,
 * REV-NCBICMD4 R1).
 */
function commandNames(words: readonly string[]): readonly string[] {
  return words
    .flatMap((word) => (/^-[^=]+=/.test(word) ? [word, word.slice(word.indexOf('=') + 1)] : [word]))
    .flatMap((word) => {
      const last = lastName(word);
      return last === undefined || last === word ? [word] : [word, last];
    });
}

/** A drive at the start of a Windows path (`C:`), which `C:\work\x.fa` and `C:x.fa` (drive C's current folder) have. */
const WINDOWS_DRIVE = /^[A-Za-z]:/;

/**
 * The name of the file that a word names as a path: the last part of its path, read as written (`/` and Windows' `\`
 * between the parts, `.` parts dropped, `dir/..` folded); undefined where none is left or it is `..` (`/`, `..`, `x/..`).
 * Any path may name a file of the command's folder (a path from `/` or `C:\` into the user's folder, a symbolic link),
 * and the page knows neither that folder nor the links, so each is taken as one: a name taken that is no file of the
 * folder only moves the chosen name on to the next free one. Read as Windows reads a path too (REV-NCBICMD5 N1): a drive
 * at its start (`C:x_1.fa` is x_1.fa of drive C's current folder) is no part of it, and the last part ends at a `:`
 * (`x_1.fa::$DATA` is the data of x_1.fa); Windows' dropping of a name's last `.` and spaces is `fileNameKey`'s.
 */
function lastName(word: string): string | undefined {
  const parts: string[] = [];
  for (const part of word.replace(WINDOWS_DRIVE, '').split(/[/\\]/)) {
    if (part === '' || part === '.') continue;
    if (part === '..' && parts.length > 0 && parts[parts.length - 1] !== '..') parts.pop();
    else parts.push(part);
  }
  const last = parts[parts.length - 1]?.split(':', 1)[0];
  return last === '..' || last === '' ? undefined : last;
}

/**
 * Whether one of `commands` writes a file of `name` (`fileNameKey`, `lastName`): the value of its `-out`, and with
 * -outfmt 13 or 14 the reports `<-out>_1.json`, `<-out>_2.json`, … or `.xml` (BLAST+ 2.17.0 writes one for each query,
 * REV-NCBICMD3 N1), their extension from the one table of those formats (`sideFileExtension`, which reads the number as the
 * command reads it, as `isFilesOutput` does: `014`, `+14`, REV-NCBICMD4 R2). The argv has no -out (RESERVED_FLAGS): those are
 * the page's own.
 */
function writesName(commands: readonly (readonly string[])[]): (name: string) => boolean {
  const written = commands.flatMap((words) => {
    const outs = words.flatMap((word, index) => (word === '-out' && index + 1 < words.length ? [words[index + 1]!] : word.startsWith('-out=') ? [word.slice(5)] : []));
    const reports = sideFileExtension(outfmtOption(words)?.value ?? '');
    return outs.map((out) => ({ out: fileNameKey(lastName(out) ?? out), reports }));
  });
  return (name) => {
    const key = fileNameKey(lastName(name) ?? name);
    return written.some(({ out, reports }) => {
      const number = reports !== undefined && key.startsWith(`${out}_`) && key.endsWith(reports) ? key.slice(out.length + 1, key.length - reports.length) : '';
      return key === out || /^[0-9]+$/.test(number);
    });
  };
}

/**
 * The inputs that a command as shown (`commandWords`, `ncbiCommandWords`, the first step of `madeCommandWords`) reads under
 * another name than `argv`'s: what Run details and the Outputs say to do before it. Read from the words, so that a command
 * kept with an output says what it was made with.
 */
export function inputsRenamedIn(argv: readonly string[], command: readonly string[]): readonly Pick<RenamedInput, 'role' | 'name' | 'to'>[] {
  const start = command.indexOf(argv[0]!);
  if (start < 0) return [];
  return (['query', 'subject'] as const)
    .flatMap((role) => {
      const at = fileAt(argv, role);
      return at === undefined ? [] : [{ role, name: argv[at]!, to: command[start + at]! }];
    })
    .filter(({ name, to }) => to !== undefined && to !== name);
}

/**
 * A file name as a file system that ignores case may compare it (macOS, Windows; `caseless`), without the dots and spaces at
 * its end, which Windows drops from a file's name (`withoutEnd`: `x_1.fa.` and `x_1.fa ` are x_1.fa there, REV-NCBICMD5
 * N1): two names that differ only there are one name, of the other words' and of the names chosen.
 */
function fileNameKey(name: string): string {
  return withoutEnd(caseless(name));
}

/**
 * Unicode's composed form (NFC), then Unicode's caseless match, which folds case in full (U+017F `ſ` is `s`, final `ς` is
 * `σ`, `ß` is `ss`), where `toLowerCase` alone does not. It takes more names for one than NTFS does, which maps one
 * character to one (`ß.fa` and `ss.fa` are two files there): such an input is copied where it need not be, which costs a
 * copy and loses nothing (REV-NCBICMD3 N4).
 */
function caseless(name: string): string {
  return name.normalize('NFC').toUpperCase().toLowerCase();
}

/** `name` without the dots and spaces at its end, which Windows drops from a file's name. */
function withoutEnd(name: string): string {
  return name.replace(/[. ]+$/, '');
}

/**
 * Where two names that `fileNameKey` takes for one differ as written (REV-NCBICMD6 F1): in case (`inCase`: `X.fa` and
 * `x.fa`, `ß.fa` and `ss.fa`), in the dots and spaces at their end (`atEnd`: `x.fa` and `x.fa.`), or in both (`X.fa` and
 * `x.fa.`); in neither where they are one name in Unicode's composed form (NFC).
 */
export function namesDiffer(a: string, b: string): { readonly inCase: boolean; readonly atEnd: boolean } {
  return { inCase: withoutEnd(a.normalize('NFC')) !== withoutEnd(b.normalize('NFC')), atEnd: caseless(a) !== caseless(b) };
}

/** `name`, or the first of `name_1`, `name_2`, … (before the extension) that is not `taken`. */
function freeName(name: string, taken: (name: string) => boolean): string {
  const dot = name.lastIndexOf('.');
  const [stem, extension] = dot > 0 ? [name.slice(0, dot), name.slice(dot)] : [name, ''];
  let free = name;
  for (let n = 1; taken(free); n++) free = `${stem}_${n}${extension}`;
  return free;
}

/**
 * `words` (a search's argv as its command writes it) with each input under the name that `reader` reads it under
 * (`inputNames`); `after`: the words of a command that runs after it in the same folder.
 */
function withInputNames(words: readonly string[], inputs: CommandInputs, reader: CommandReader, after: readonly string[] = []): readonly string[] {
  const named = [...words];
  for (const { role, to } of inputNames(words, after, inputs)[reader]) named[fileAt(words, role)!] = to;
  return named;
}

/**
 * The words of NCBI BLAST+'s command for the search of `commandWords`: the same words without `losat`. No word is left
 * out: the engine reads the options of BLAST+ 2.17.0's own descriptions (LOSAT/build/ncbi_args.rs), and the one value that
 * BLAST+ refuses has no command (`refusedByNcbi`, ncbi-difference.ts). `BLASTDB` is a variable of BLAST+. An input stands
 * under the name that the command reads it under (`renamedInputs`): a compressed one decompressed.
 */
export function ncbiCommandWords(argv: readonly string[], output: StoredOutput, env?: CommandEnv, inputs: CommandInputs = {}): readonly string[] {
  return [...envWords(env), ...withInputNames(outputArgv(argv, output), inputs, 'ncbi')];
}

/** An argv that writes one output of a run: `toShellCommand` says which -outfmt and -out it has. */
function outputArgv(argv: readonly string[], output: StoredOutput): readonly string[] {
  if (output === CUSTOM_OUTPUT) return isFilesOutput(argv, output) ? [...argv, '-out', FILES_OUT] : argv;
  return [...withoutOutfmt(argv), '-outfmt', output === ARCHIVE_STREAM ? '11' : String(output)];
}

/**
 * The steps of the command that makes an output of a run from its archive (WUX-3 design §5.4), each with `commandWords`'
 * prefix and `losat`: the command of the run's archive (`commandWords`) with `-out <archive name>`, which writes it under
 * its name (`archiveFileName`), then blast_formatter's words (`madeFormatterArgv`), which make the output from it. The
 * shell runs the second after the first has succeeded (`&&`). The first reads the inputs under the names of `inputNames`,
 * which takes the names that both steps write (blast_formatter's `-out results` and its reports too).
 */
export function madeCommandWords(
  argv: readonly string[],
  archiveName: string,
  formatterArgv: readonly string[],
  env?: CommandEnv,
  inputs: CommandInputs = {},
): readonly (readonly string[])[] {
  return [
    [...envWords(env), 'losat', ...withInputNames([...outputArgv(argv, ARCHIVE_STREAM), '-out', archiveName], inputs, 'losat', formatterArgv)],
    [...envWords(env), 'losat', ...formatterArgv],
  ];
}

/** The `BLASTDB=<folders>` before the program, where the run has one (also of a tool's command, `toolCommandWords`). */
export function envWords(env: CommandEnv | undefined): readonly string[] {
  return env?.blastdb !== undefined && env.blastdb !== '' ? [`BLASTDB=${env.blastdb}`] : [];
}

/** An argv without its -outfmt (`outfmtOption`). */
function withoutOutfmt(argv: readonly string[]): readonly string[] {
  const option = outfmtOption(argv);
  return option === undefined ? argv : [...argv.slice(0, option.at), ...argv.slice(option.at + option.words)];
}

const SAFE_SHELL_WORD = /^[A-Za-z0-9_@%+=:,./-]+$/;
const ENV_ASSIGNMENT = /^([A-Za-z_][A-Za-z0-9_]*)=(.*)$/s;

/** A word as a POSIX shell reads it back (`splitOptions`): quoted only where it needs it. */
export function shellWord(word: string): string {
  if (SAFE_SHELL_WORD.test(word)) return word;
  const env = ENV_ASSIGNMENT.exec(word);
  if (env !== null) {
    const [, name, value] = env;
    return `${name}=${SAFE_SHELL_WORD.test(value!) ? value! : `'${value!.replaceAll("'", "'\\''")}'`}`;
  }
  return `'${word.replaceAll("'", "'\\''")}'`;
}

/** Words as a POSIX shell reads them back (`splitOptions`): quoted only where they need it. */
export function shellWords(words: readonly string[]): string {
  return words.map(shellWord).join(' ');
}

/**
 * The words of an argv or a command line as `shellWords` writes them, and which of them name an
 * option: a word that starts with '-' where an option starts, not where the option before it
 * takes its value (`-penalty -3`). `takesValue` (`describe`'s `takes_value`) tells the options
 * that take a value, besides those that the application manages; without it, every word that
 * starts with '-' names an option.
 */
export function optionNames(
  words: readonly string[],
  takesValue: ((flag: string) => boolean) | undefined,
): ReadonlyArray<{ readonly text: string; readonly name: boolean }> {
  let value = false;
  return words.map((word) => {
    const name = !value && word.startsWith('-');
    // -flag=value carries its value.
    value =
      name &&
      takesValue !== undefined &&
      !word.includes('=') &&
      (RESERVED_FLAGS.includes(word) ||
        word === '-db' ||
        word === '-in_pssm' ||
        word === '-in_msa' ||
        word === OUTFMT_FLAG ||
        takesValue(word));
    return { text: shellWord(word), name };
  });
}

/**
 * The value of an option in an argv as the engine reads it (NCBI's reader takes `-flag value` and
 * `-flag=value`): the word after its last occurrence, or the text after `=` where that occurrence is
 * `-flag=value`; undefined where it is not given.
 */
export function optionValue(argv: readonly string[], flag: string): string | undefined {
  for (let at = argv.length - 1; at >= 0; at--) {
    const word = argv[at]!;
    if (word === flag) return argv[at + 1];
    if (word.startsWith(`${flag}=`)) return word.slice(flag.length + 1);
  }
  return undefined;
}

/**
 * The task that the engine runs for an argv: its -task (`-task value` or `-task=value`), else the
 * default task of the program's options (`describe`'s `default` of -task); undefined for a program
 * without -task, and where the options are unknown and the argv gives none.
 */
export function runTask(argv: readonly string[], options: ReadonlyArray<{ readonly flag: string; readonly defaultValue?: string }>): string | undefined {
  return optionValue(argv, '-task') ?? options.find((option) => option.flag === '-task')?.defaultValue;
}
