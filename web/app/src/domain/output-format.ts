import { ARCHIVE_STREAM, CUSTOM_OUTPUT, OUTPUT_FORMATS, type PrintedKind, type RunFileOption, type RunOutput, type StoredOutput } from 'losat/domain';
// The compatibility outputs that LOSAT Web stores and exports byte for byte: the formats that every
// run writes, and the output of the argv's own -outfmt: any other format that the CLI writes, and
// 6 or 7 with fields (WA2-OP-03 and W11, Owner 2026-11-05; docs/web/abi_v2.md §5, §7).

/** The flag whose value the engine reads as the CLI does (Additional options). */
export const OUTFMT_FLAG = '-outfmt';

/** NCBI's white space around an -outfmt value (`NStr::TruncateSpaces`). */
const NCBI_SPACE = /^[ \t\n\v\f\r]+|[ \t\n\v\f\r]+$/g;

/**
 * Where an argv gives -outfmt, as `-outfmt value` or `-outfmt=value` (the CLI takes it once), and
 * its value; undefined where it does not. The names of the inputs (file names) are values, not
 * options.
 */
export function outfmtOption(argv: readonly string[]): { readonly at: number; readonly words: 1 | 2; readonly value: string } | undefined {
  for (let i = 1; i < argv.length; i++) {
    const word = argv[i]!;
    if (
      word === '-query' ||
      word === '-subject' ||
      word === '-db' ||
      word === '-in_pssm' ||
      word === '-in_msa' ||
      word === '-out_pssm' ||
      word === '-out_ascii_pssm'
    ) {
      i++;
      continue;
    }
    if (word === OUTFMT_FLAG && i + 1 < argv.length) return { at: i, words: 2, value: argv[i + 1]! };
    if (word.startsWith(`${OUTFMT_FLAG}=`)) return { at: i, words: 1, value: word.slice(OUTFMT_FLAG.length + 1) };
  }
  return undefined;
}

/**
 * The -outfmt value of an argv whose run adds an output of its own (CUSTOM_OUTPUT), without
 * NCBI's white space around it, as the adapter reads it (`run::parse_run`): a format number
 * besides 0, 6 and 7 (with or without words after it), or 6 or 7 with words after the number. The
 * rule reads the words, not the fields that they give: `6 std` adds an output too (with the bytes
 * of outfmt 6). Undefined for any other argv (0 with words is outfmt 0, as the CLI reads it); the
 * engine refuses the values that are not formats that the program writes.
 */
export function customOutfmt(argv: readonly string[]): string | undefined {
  const value = outfmtOption(argv)?.value.replace(NCBI_SPACE, '');
  if (value === undefined) return undefined;
  const space = value.indexOf(' ');
  const number = formatNumber(value);
  if (number === undefined || number === 0) return undefined;
  return space >= 0 || (number !== 6 && number !== 7) ? value : undefined;
}

/** The format number of an -outfmt value (its first word, as NCBI reads it), or undefined where it is not a number. */
export function formatNumber(value: string): number | undefined {
  const head = value.replace(NCBI_SPACE, '').split(' ', 1)[0]!;
  return /^\+?\d+$/.test(head) ? Number(head) : undefined;
}

/** The formats that read the words after the number (BLAST+'s -outfmt help: "Options 6, 7, 10, 17 and 20 can be additionally configured"); the others ignore them. */
const CONFIGURABLE: ReadonlySet<number> = new Set([6, 7, 10, 17, 20]);

/** Whether an -outfmt value configures its format: words after a number of CONFIGURABLE (fields, `delim=`, SAM's tags). */
function configures(value: string): boolean {
  const number = formatNumber(value);
  return number !== undefined && CONFIGURABLE.has(number) && value.replace(NCBI_SPACE, '').includes(' ');
}

/** BLAST+'s names of the formats (its -outfmt help), for `formatLabel` (the Outputs, "Download All", Format Archive's -outfmt). */
export const FORMAT_NAMES: Readonly<Record<number, string>> = Object.freeze({
  0: 'Pairwise',
  1: 'Query-anchored showing identities',
  2: 'Query-anchored no identities',
  3: 'Flat query-anchored showing identities',
  4: 'Flat query-anchored no identities',
  5: 'BLAST XML',
  6: 'Tabular',
  7: 'Tabular with comment lines',
  8: 'Seqalign (Text ASN.1)',
  9: 'Seqalign (Binary ASN.1)',
  10: 'Comma-separated values',
  11: 'BLAST archive (ASN.1)',
  12: 'Seqalign (JSON)',
  13: 'Multiple-file BLAST JSON',
  14: 'Multiple-file BLAST XML2',
  15: 'Single-file BLAST JSON',
  16: 'Single-file BLAST XML2',
  17: 'Sequence Alignment/Map (SAM)',
  18: 'Organism Report',
  20: 'Comma-separated values with header lines',
});

/**
 * The formats that Format Archive's -outfmt offers, by number, in BLAST+'s order: blast_formatter's -outfmt list without 13
 * and 14, whose several files the tab, which writes to the standard output, does not name (they need `-out`). The formats of
 * a run (Outputs, "Download All") are its program's (`ProgramOutfmts.outfmts`), 13 and 14 among them.
 */
export const FORMATTER_FORMATS: readonly number[] = Object.freeze([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 15, 16, 17, 18, 20]);

/**
 * The columns that a format with fields takes after its number, as the engine's *describe* of a program gives them
 * (`ProgramDescription.fields`, ABI v2 §9, version 19): each its -outfmt name and its name on outfmt 7's `# Fields:` line
 * (`['qseqid', 'query id']`), in the engine's order (its one table, `report::tabular::FIELDS`).
 */
export type OutfmtFields = ReadonlyArray<readonly [name: string, header: string]>;

/**
 * What the engine's *describe* of a program says of its -outfmt (ABI v2 §9, version 19; WUX-3 design §5.5): its numbers in
 * NCBI's order (`outfmts`: 0 to 16, 18 and 20, and 17 for BLASTN; the formats of a run, those that it did not write made
 * from its archive), its columns (`fields`), and whether it reads `delim=` (`delimiter`). The one source of the Outputs'
 * and "Download All"'s formats, of the Columns and of the reading of a value's words (`outfmtWords`).
 */
export interface ProgramOutfmts {
  readonly outfmts: readonly number[];
  readonly fields: OutfmtFields;
  readonly delimiter: boolean;
}

/**
 * The name of -outfmt `value` on the page (the Outputs, "Download All", Format Archive's -outfmt): the value, then BLAST+'s
 * name of its format (`6 qseqid — Tabular`), as its -outfmt help lists them (`0 = Pairwise`). The value comes first so that a
 * select too narrow for the whole name still shows it (a phone's width; coordinator decision D-31-2, 2026-12-09).
 */
export function formatLabel(value: string): string {
  return `${value.replace(NCBI_SPACE, '')} — ${FORMAT_NAMES[formatNumber(value) ?? 0]}`;
}

/** The formats whose columns are chosen (BLAST+'s format specifiers: "Columns"). */
const COLUMN_FORMATS: ReadonlySet<number> = new Set([6, 7, 10, 20]);
/** The formats that take a delimiter (`delim=`; BLAST+'s -outfmt help: "in the case of options 6, 7, and 10"). */
const DELIMITER_FORMATS: ReadonlySet<number> = new Set([6, 7, 10]);
/** The format whose words are SAM's tags (`SQ`, `SR`). */
const SAM_FORMAT = 17;
/**
 * The words that SAM reads (LOSAT/src/report/sam.rs `SamSpec`, NCBI's sam.cpp:84-104), exactly these (it ignores any other),
 * each with BLAST+'s words for it (its -outfmt help: `SQ means Include Sequence Data`): the Outputs' "Tags" of 17.
 */
export const SAM_TAGS: readonly { readonly name: string; readonly help: string }[] = Object.freeze([
  { name: 'SQ', help: 'Include Sequence Data' },
  { name: 'SR', help: 'Subject as Reference Seq' },
]);
const SAM_TAG_NAMES: ReadonlySet<string> = new Set(SAM_TAGS.map((tag) => tag.name));
/** The keyword of a delimiter (BLAST+'s -outfmt help: it "must appear after the numeric output format specification"). */
const DELIMITER_KEY = 'delim=';
/** The start of the words after the number that the engine reads as a delimiter's token (`parse_formatting_string`). */
const DELIMITER_START = 'delim';
/** NCBI's white space other than ' ' in a word: the engine splits the words at ' ' alone, and such a word names nothing. */
const SPACE_IN_WORD = /[\t\n\v\f\r]/;
/** The keyword of a tabular format's default columns (report/tabular.rs `parse_fields`). */
const STD_KEYWORD = 'std';
/** The start of a word that takes a column out (`-evalue`; report/tabular.rs `parse_fields`). */
const NOT_COLUMN = '-';

/** The words of an -outfmt value as the Outputs choose them (`outfmtWords`, `outfmtValue`). */
export interface OutfmtWords {
  readonly number: number;
  /** The text after `=` in the `delim` token (6, 7, 10, 20); '' for none. */
  readonly delimiter: string;
  /** The format specifiers in order (6, 7, 10, 20); none for the format's default (`std`). */
  readonly columns: readonly string[];
  /** SAM's tags (17: `SQ`, `SR`), each once, in their order. */
  readonly tags: readonly string[];
}

/** What the Outputs choose of the words of format `number`: columns, a delimiter, SAM's tags, or nothing. */
export function outfmtChoices(number: number): { readonly columns: boolean; readonly delimiter: boolean; readonly tags: boolean } {
  return { columns: COLUMN_FORMATS.has(number), delimiter: DELIMITER_FORMATS.has(number), tags: number === SAM_FORMAT };
}

/**
 * The words of an -outfmt value as the engine reads them (LOSAT/src/blastinput/app.rs `parse_formatting_string`, NCBI's
 * blast_args.cpp:2801-2851): without NCBI's white space at both ends, the number is the text before the first ' ' and
 * the words are the text after it. Where that text starts with `delim`, its first word is the delimiter's token (the text
 * after its `=`), which the engine takes out of the text wherever it is. Only 6, 7, 10, 17 and 20 keep their words
 * (CONFIGURABLE). The words are split at ' ' alone (report/tabular.rs `parse_fields`, report/sam.rs `SamSpec`): an empty
 * word, a word with other white space in it (`qseqid\tsseqid`), and a word other than the delimiter's token that holds
 * `=` or starts with `delim` (no column's name does: `6  delim=, qseqid`, whose token is not right after the number's
 * space, is `6 qseqid`) name nothing and are left out, whether the columns' list is read or not. SAM (17) reads no
 * delimiter, and of its words only its tags (SAM_TAGS), each once. Of a tabular format's words, given the columns that the
 * engine knows (`fields`: its *describe* of the program, `ProgramOutfmts.fields`), those that name none are left
 * out, as the engine writes no column for them (`6 qseqid foo` is `6 qseqid`); `std` and a column taken out (`-evalue`)
 * name columns. While that list is not read (`fields` undefined), such a word stays where it is, as a column. Undefined
 * where the value does not start with a number. The one reading of a value's words: the Outputs' Columns, Delimiter and
 * Tags show it, and `storedOutputOf` compares a run's own value by it (PR #2072 review round 3).
 */
export function outfmtWords(value: string, fields?: OutfmtFields): OutfmtWords | undefined {
  const trimmed = value.replace(NCBI_SPACE, '');
  const number = formatNumber(trimmed);
  if (number === undefined) return undefined;
  if (!CONFIGURABLE.has(number)) return { number, delimiter: '', columns: [], tags: [] };
  const space = trimmed.indexOf(' ');
  let rest = space < 0 ? '' : trimmed.slice(space + 1);
  let delimiter = '';
  const token = rest.startsWith(DELIMITER_START) ? rest.split(' ', 1)[0]! : '';
  // A token without `=` is refused by the engine ("Delimiter format is invalid"): it stays the value's first word, one
  // that names no column.
  let refused = token;
  if (token.includes('=')) {
    refused = '';
    delimiter = token.slice(token.indexOf('=') + 1);
    rest = rest.split(token).join('').replace(NCBI_SPACE, '');
  }
  // No other word that holds `=` or starts with `delim` names a column (no column's name does): it is left out, so that
  // no edit of the words makes it the delimiter's token (PR #2072 review round 4, R4-2).
  const kept = (word: string, at: number) =>
    word !== '' && !SPACE_IN_WORD.test(word) && ((at === 0 && word === refused) || (!word.includes('=') && !word.startsWith(DELIMITER_START)));
  const words = rest.split(' ').filter(kept);
  if (number === SAM_FORMAT) return { number, delimiter: '', columns: [], tags: [...new Set(words.filter((word) => SAM_TAG_NAMES.has(word)))] };
  const named = (known: OutfmtFields, name: string) => known.some(([field]) => field === name);
  const names = (known: OutfmtFields, word: string) => word === STD_KEYWORD || named(known, word.startsWith(NOT_COLUMN) ? word.slice(NOT_COLUMN.length) : word);
  return { number, delimiter, columns: fields === undefined ? words : words.filter((word) => names(fields, word)), tags: [] };
}

/** Whether two readings of -outfmt values (`outfmtWords`) are the same: number, delimiter, and the words in order. */
function sameWords(a: OutfmtWords, b: OutfmtWords): boolean {
  const same = (x: readonly string[], y: readonly string[]) => x.length === y.length && x.every((word, at) => word === y[at]);
  return a.number === b.number && a.delimiter === b.delimiter && same(a.columns, b.columns) && same(a.tags, b.tags);
}

/**
 * The columns with the one at `at` moved one place up (`by` -1) or down (1); the same columns where it cannot move. By place, not
 * by name: an -outfmt value may name a column twice (`6 qseqid qseqid`), and each is moved on its own.
 */
export function movedColumn(columns: readonly string[], at: number, by: -1 | 1): readonly string[] {
  const to = at + by;
  if (at < 0 || at >= columns.length || to < 0 || to >= columns.length) return columns;
  const moved = [...columns];
  [moved[at], moved[to]] = [moved[to]!, moved[at]!];
  return moved;
}

/** The columns without the one at `at` (by place, as `movedColumn`: of a column named twice, the other stays). */
export function removedColumn(columns: readonly string[], at: number): readonly string[] {
  return columns.filter((_, index) => index !== at);
}

/**
 * SAM's tags `tags` with `name` ticked or not. The words of the run's own value (`own`, the tags of its -outfmt as the engine
 * reads them, `outfmtWords`: each once, so an own `17 SR SR` gives `17 SR`) keep their place in that value, so the tags that
 * the run asked for, ticked again, give its own value, the output it wrote, served as written (own `17 SR SQ`: SR unticked
 * and ticked again is `17 SR SQ`, not `17 SQ SR`); a tag that the run did not ask for goes after them, in the order ticked
 * (PR #2072 review round 1 B L3, round 2 L3, round 3).
 */
export function tickedTags(tags: readonly string[], name: string, ticked: boolean, own: readonly string[]): readonly string[] {
  const next = ticked ? (tags.includes(name) ? tags : [...tags, name]) : tags.filter((tag) => tag !== name);
  return [...own.filter((tag) => next.includes(tag)), ...next.filter((tag) => !own.includes(tag))];
}

/**
 * The -outfmt value of chosen words (`outfmtWords`): the number, then `delim=` and the columns, or SAM's tags. A delimiter
 * that ends in white space (a tab) has the columns named after it, `std` for the format's own: at the value's end it would
 * be dropped. Undefined where the value would not hold the delimiter, one with a space: the engine and NCBI end it there and
 * read what follows as columns (`6 delim=, foo` is the delimiter `,` and a column foo).
 */
export function outfmtValue(words: OutfmtWords): string | undefined {
  const delimiter = words.delimiter === '' ? [] : [`${DELIMITER_KEY}${words.delimiter}`];
  const columns = words.columns.length === 0 && words.delimiter.replace(NCBI_SPACE, '') !== words.delimiter ? [STD_KEYWORD] : words.columns;
  const value = [String(words.number), ...delimiter, ...columns, ...words.tags].join(' ');
  return outfmtWords(value)?.delimiter === words.delimiter ? value : undefined;
}

/** The file extension and media type of each format's file; text for the rest. */
const FILE_TYPES: Readonly<Record<number, { readonly extension: string; readonly type: string }>> = Object.freeze({
  5: { extension: 'xml', type: 'application/xml' },
  8: { extension: 'asn', type: 'text/plain' },
  9: { extension: 'asnb', type: 'application/octet-stream' },
  10: { extension: 'csv', type: 'text/csv' },
  11: { extension: 'asn', type: 'text/plain' },
  12: { extension: 'json', type: 'application/json' },
  // The master file and the side files of 13 and 14, as one ZIP archive (the adapter's).
  13: { extension: 'zip', type: 'application/zip' },
  14: { extension: 'zip', type: 'application/zip' },
  15: { extension: 'json', type: 'application/json' },
  16: { extension: 'xml', type: 'application/xml' },
  17: { extension: 'sam', type: 'text/plain' },
  20: { extension: 'csv', type: 'text/csv' },
});
const TEXT_FILE = Object.freeze({ extension: 'txt', type: 'text/plain' });

/** The format number of one output of a run of `argv`. */
export function outputNumber(argv: readonly string[], output: RunOutput): number {
  return output === CUSTOM_OUTPUT ? (formatNumber(customOutfmt(argv) ?? '') ?? 0) : output;
}

/**
 * The `-out` of the files of outfmt 13 and 14 (the adapter's `run::SIDE_FILE_BASE`): the archive holds
 * the files that the CLI writes with `-out results` (the side files `results_<n>.json|xml`, the master
 * file as `results.json|xml`), so the command of that output names it.
 */
export const FILES_OUT = 'results';

/**
 * The formats whose output is several files under -out's name, which the engine gives as one ZIP file of them (13 and 14),
 * each with the extension of the files that it writes beside -out, one for each query (`results_1.json`, `results_2.json`,
 * … with -out results; `sideFileExtension`).
 */
const FILES_FORMATS: ReadonlyMap<number, string> = new Map([
  [13, '.json'],
  [14, '.xml'],
]);

/** Whether an output of a run of `argv` is the archive of the files of outfmt 13 or 14 (FILES_FORMATS). */
export function isFilesOutput(argv: readonly string[], output: RunOutput): boolean {
  return output === CUSTOM_OUTPUT && FILES_FORMATS.has(outputNumber(argv, output));
}

/** Whether -outfmt `value` writes several files (FILES_FORMATS), its number read as the CLI reads it (`formatNumber`: `013`, `+14`). */
export function isFilesFormat(value: string): boolean {
  return sideFileExtension(value) !== undefined;
}

/**
 * The extension of the files that -outfmt `value` writes beside -out (FILES_FORMATS: `.json` for 13, `.xml` for 14), its number
 * read as the CLI reads it (`formatNumber`); undefined for a format of one file.
 */
export function sideFileExtension(value: string): string | undefined {
  return FILES_FORMATS.get(formatNumber(value) ?? 0);
}

/** The formats whose output is binary: outfmt 9, and the ZIP archive of the files of 13 and 14. */
const BINARY: ReadonlySet<number> = new Set([9, 13, 14]);

/** Whether an output of a run of `argv` is binary (BINARY), which the Outputs do not show as text. */
export function isBinaryOutput(argv: readonly string[], output: RunOutput): boolean {
  return BINARY.has(outputNumber(argv, output));
}

/** Whether the output of -outfmt `value` is binary (BINARY), stored or made. */
export function isBinaryFormat(value: string): boolean {
  return BINARY.has(formatNumber(value) ?? 0);
}

/** The media type of an output's file. */
export function outputMediaType(argv: readonly string[], output: RunOutput): string {
  return (FILE_TYPES[outputNumber(argv, output)] ?? TEXT_FILE).type;
}

/** The outputs that a run of `argv` writes, in the order of the Outputs and "Download All". */
export function runOutputs(argv: readonly string[]): readonly RunOutput[] {
  return customOutfmt(argv) === undefined ? OUTPUT_FORMATS : [...OUTPUT_FORMATS, CUSTOM_OUTPUT];
}

/** The format of the BLAST archive (`-outfmt 11`), from which the other formats are made. */
const ARCHIVE_FORMAT = 11;

/** Where a run keeps its archive (`archiveOutput`): the output of its own -outfmt 11, or stream 13. */
export type ArchiveOutput = typeof CUSTOM_OUTPUT | typeof ARCHIVE_STREAM;

/**
 * Where a run of `argv` keeps its archive, the BLAST archive (outfmt 11) from which the other formats are made: its own
 * output where the argv asks for -outfmt 11 (the engine writes it once), else the archive that every search writes
 * beside its outputs (stream 13, docs/web/abi_v2.md §5). The one rule of where the archive is: the data layer opens it
 * (`openRun`), the fake engine writes it by it, and `archiveOf` (application/run-kept.ts) reads it by it.
 */
export function archiveOutput(argv: readonly string[]): ArchiveOutput {
  return outputNumber(argv, CUSTOM_OUTPUT) === ARCHIVE_FORMAT ? CUSTOM_OUTPUT : ARCHIVE_STREAM;
}

/**
 * The streams that a run of `argv` stores (`RunStore.openRun`): its outputs (`runOutputs`) and its archive
 * (`archiveOutput`; an own -outfmt 11 is both, and the data layer opens it once). Every run that searches is opened
 * by it: the engine writes the archive of every search (stream 13), and a stream that the run did not open fails it.
 */
export function runStreams(argv: readonly string[]): readonly StoredOutput[] {
  return [...runOutputs(argv), archiveOutput(argv)];
}

/**
 * The run's own output for the single command line in Run details: `CUSTOM_OUTPUT` when the argv
 * adds a custom output, else the argv's standard `-outfmt` number (`0`, `6`, or `7`), else `0`.
 */
export function ownRunOutput(argv: readonly string[]): RunOutput {
  if (customOutfmt(argv) !== undefined) return CUSTOM_OUTPUT;
  const value = outfmtOption(argv)?.value;
  if (value !== undefined) {
    const number = formatNumber(value);
    if (number === 0 || number === 6 || number === 7) return number;
  }
  return 0;
}

/** The -outfmt value of one output of a run of `argv`: "6", or the argv's own ("6 qseqid sseqid"). */
export function outfmtOf(argv: readonly string[], output: RunOutput): string {
  return output === CUSTOM_OUTPUT ? (customOutfmt(argv) ?? '') : String(output);
}

/**
 * The file name of an exported output: the run's number, program and task (none for a program
 * without tasks), and the UTC time of its "Run LOSAT" in ISO 8601's basic format, so that the
 * runs of the four BLASTN tasks, and runs of the same number in other tabs, get other names
 * (`losat-run3-blastn-megablast-20261104T111530Z.outfmt6.txt`). The output of the argv's -outfmt
 * has the extension of its format (`…outfmt5.xml`, `…outfmt10.csv`, `…outfmt9.asnb`, `…outfmt13.zip`), and
 * `-custom` after the number where words configure it (`…outfmt6-custom.txt`, BLAST+'s "custom
 * format" of its -outfmt help; outfmt 5 ignores words). The output of an own -outfmt 11 is the run's archive, named
 * by `archiveFileName`.
 */
export function outputFileName(run: ExportedRun, output: RunOutput): string {
  // The run's own -outfmt 11 is its archive: the archive's one name.
  if (output === archiveOutput(run.argv)) return archiveFileName(run);
  return formatFileName(run, outfmtOf(run.argv, output));
}

/**
 * The file name of -outfmt `value` of a run, stored (`outputFileName`) or made from its archive (DESIGN §5.3): the run's
 * start of names, the format's number (`-custom` after it where words configure it) and its extension.
 */
export function formatFileName(run: NamedRun, value: string): string {
  const number = formatNumber(value) ?? 0;
  const format = configures(value) ? `${number}-custom` : String(number);
  const { extension } = FILE_TYPES[number] ?? TEXT_FILE;
  return `${exportPrefix(run)}.outfmt${format}.${extension}`;
}

/** The media type of the file of -outfmt `value` (`formatFileName`). */
export function formatMediaType(value: string): string {
  return (FILE_TYPES[formatNumber(value) ?? 0] ?? TEXT_FILE).type;
}

/**
 * Where a run of `argv` keeps -outfmt `value`, if it does (DESIGN §5.3): the argv's own -outfmt value is its own output,
 * 0, 6 and 7 without the words that configure them are the formats that every run writes, and 11 is the run's archive
 * (`archiveOutput`); undefined for a value that is made from the archive by blast_formatter. Values are compared as the
 * engine reads them (`outfmtWords`, with the names of the columns that it knows, `fields`, where they are read), not as
 * text: an own `17  SR SQ` is served for `17 SR SQ`, the value that its Tags give again after an edit and back, and an own
 * `6 qseqid foo` for `6 qseqid` once the list is read (PR #2072 review round 3).
 */
export function storedOutputOf(argv: readonly string[], value: string, fields?: OutfmtFields): StoredOutput | undefined {
  const words = outfmtWords(value, fields);
  if (words === undefined) return undefined;
  const own = outfmtWords(customOutfmt(argv) ?? '', fields);
  if (own !== undefined && sameWords(words, own)) return CUSTOM_OUTPUT;
  const { number } = words;
  if (number === ARCHIVE_FORMAT) return archiveOutput(argv);
  if ((number === 0 || number === 6 || number === 7) && sameWords(words, { number, delimiter: '', columns: [], tags: [] })) return number;
  return undefined;
}

/** What the start of the names of a run's files is made of (`exportPrefix`). */
type NamedRun = Pick<ExportedRun, 'number' | 'program' | 'task' | 'strategy' | 'queuedAt'>;

/**
 * What names the files of a run: its number, program, task and the time of its "Run LOSAT". A search's names are given
 * its snapshot itself (`RunSnapshot`), whose task was resolved once, when the run was queued, so that every file of the
 * run carries the same task.
 */
export interface ExportedRun {
  readonly number: number;
  readonly program: string;
  /** The run's task (`RunSnapshot.task`; a tool run's stage); absent for none. */
  readonly task?: string;
  /** The search strategy file of a run that has one (`RunSnapshot.strategy`): the search's program and task are the file's. */
  readonly strategy?: unknown;
  readonly queuedAt: number;
  readonly argv: readonly string[];
}

/**
 * The file name of a run's archive, the BLAST archive (`archiveOutput`) from which the other formats are made: the run's
 * start of the names of its files, then `outfmt11` and the format's extension
 * (`losat-run3-blastn-megablast-20261204T003015Z.outfmt11.asn`). The one name of the archive: its Download, the file in
 * Format Archive's run directory and the session's archive list (`sessionArchiveOf`) all use it, and `outputFileName`
 * gives it for the output of a run's own -outfmt 11.
 */
export function archiveFileName(run: NamedRun): string {
  return `${exportPrefix(run)}.outfmt${ARCHIVE_FORMAT}.${FILE_TYPES[ARCHIVE_FORMAT]!.extension}`;
}

/** The media type of a run's archive (`archiveFileName`): that of its format, whichever output holds it. */
export function archiveMediaType(): string {
  return FILE_TYPES[ARCHIVE_FORMAT]!.type;
}

/**
 * The start of the name of every file of a run that the page saves (`losat-run3-blastn-megablast-20261104T111530Z`). A run
 * with a search strategy file has the file's program and task, which nothing tells when its inputs are named: its files say
 * `search-strategy` in their place, all of them alike.
 */
export function exportPrefix(run: NamedRun): string {
  const time = new Date(run.queuedAt).toISOString().replace(/[-:]/g, '').replace(/\.\d+Z$/, 'Z');
  const task = run.task === undefined ? '' : `-${run.task}`;
  const search = run.strategy === undefined ? `${run.program}${task}` : 'search-strategy';
  return `losat-run${run.number}-${search}-${time}`;
}

/**
 * The file type of the text that a run printed (line WQA's D14 review, 2026-11-20), as its producer writes it: NCBI's
 * XML (`-xmlhelp`, `-version-full-xml`) begins with the XML declaration, the JSON of `-version-full-json` with `{`; the
 * help and the other versions are text.
 */
export function printedFileType(bytes: Uint8Array): { readonly extension: string; readonly type: string } {
  const start = new TextDecoder().decode(bytes.subarray(0, 5));
  if (start === '<?xml') return FILE_TYPES[5]!;
  return start.startsWith('{') ? FILE_TYPES[12]! : TEXT_FILE;
}

/**
 * The file name of an input that the page made for a run (pasted text, several files searched together, a file with records left out;
 * line WQA's D22, DECISIONS 44): the run's start of the names of its files and the input's role
 * (`losat-run3-tblastx-20261123T101530Z.query.fa`). It is the name in the run's argv and the name the page saves the file under; it has
 * only letters, digits, `-` and `.`, which every browser keeps, and it differs from the file of any other run (number and time).
 */
export function inputFileName(run: NamedRun, role: 'query' | 'subject'): string {
  return `${exportPrefix(run)}.${role}.fa`;
}

/**
 * The file name of the text that a run printed in place of a search (the command line's help or version; line WQA's
 * D14, 2026-11-20): the run's start of the names of its files, then `help` or `version` and the text's file type
 * (`printedFileType`: `losat-run3-blastn-megablast-20261104T111530Z.help.txt`, `….help.xml` for `-xmlhelp`,
 * `….version.json` for `-version-full-json`).
 */
export function printedFileName(run: ExportedRun, kind: PrintedKind, bytes: Uint8Array): string {
  return `${exportPrefix(run)}.${kind}.${printedFileType(bytes).extension}`;
}

/**
 * The file name of a file that a run made besides its outputs (the file of `-logfile NAME`, line RG
 * E1w-3b; and of `-export_search_strategy NAME`, line RG F1w): the run's start of the names of its
 * outputs, the option that named the file (`option`: `logfile`, `export_search_strategy`), then the
 * file's own name (`losat-run3-tblastx-20261104T111530Z.logfile.run.log`), so that the files of two
 * runs get other names, and no file of a run gets the name of one of its outputs (`-logfile
 * outfmt6.txt`) or of its other file. The engine gives the command line's file name (`logs` for
 * `-logfile logs/`, `run.log` for `-logfile ./run.log`). A name with a directory (`logs/run.log`,
 * `/tmp/run.log`) is saved with each `/` as `_` (`…logfile.logs_run.log`): a saved file has a name
 * and no directory, and the page names it the same in every browser, where browsers would each
 * replace the `/` in their own way.
 */
export function runFileName(run: ExportedRun, name: string, option: RunFileOption = 'logfile'): string {
  return `${exportPrefix(run)}.${option}.${name.replaceAll('/', '_')}`;
}
