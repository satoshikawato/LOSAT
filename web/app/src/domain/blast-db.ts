// Local BLAST database discovery, molecule-type matching, filter option metadata,
// run-directory path normalization, duplicate checks and run-directory assembly
// (WQA D12b + RG-D4 W2). Single owner reused by Subject "Database" (-db),
// BLASTN "Repeats database" (-filtering_db), and WindowMasker (-infmt blastdb).
import { WINDOW_MASKER_FLAG, WINDOW_MASKER_TAXID_FLAG, type DirectoryFile, type ProgramId, type SequenceKind } from 'losat/domain';
import { seqdbNames } from './list-flags';

export const DB_FLAG = '-db';
export const FILTERING_DB_FLAG = '-filtering_db';
export const DB_SOFT_MASK_FLAG = '-db_soft_mask';
export const DB_HARD_MASK_FLAG = '-db_hard_mask';
export const NO_TAXID_EXPANSION_FLAG = '-no_taxid_expansion';
export const TAXDB_INDEX_FILE = 'taxdb.bti';
export const TAXDB_DATA_FILE = 'taxdb.btd';
export const TAXONOMY_SQLITE_FILE = 'taxonomy4blast.sqlite3';
/**
 * The extensions of a GI-indexed mask's index, offset and data files (`makeblastdb -gi_mask`) that a little-endian host
 * reads, the browser's engine and the command line on x86-64 and arm64 (LOSAT `seqdb/gi_mask.rs` `EXTENSIONS`): a mask of
 * several data volumes has `<mask>.NN.gnd`. The big-endian files (`.gmi`, `.gmo`, `.gmd`) are not read.
 */
const GI_MASK_EXTENSIONS = ['gni', 'gno', 'gnd'] as const;

/** Safety cap for reading small `.nal`/`.pal` alias text files during folder discovery. */
const MAX_ALIAS_BYTES = 256 * 1024;

/**
 * The files of a volume's IDs, after the letter of its molecule type (`.pos`, `.nsi`), that makeblastdb writes only with
 * -parse_seqids (NCBI BLAST+ 2.17.0): the GI of each OID (`og`), the IDs of each OID of version 5 (`os`, whose accessions its
 * LMDB file holds), and the string, GI, trace ID and PIG indexes (`si`/`sd`, `ni`/`nd`, `ti`/`td`, `pi`/`pd`). A volume made
 * without -parse_seqids has none of them, and blastdbcmd finds none of its sequences by an ID.
 */
const ID_FILE_EXTENSIONS = ['og', 'os', 'si', 'sd', 'ni', 'nd', 'ti', 'td', 'pi', 'pd'] as const;

/**
 * Whether a database of `kind` in a run's directory (`fileNames`) may have IDs of its own: false where no volume of that kind
 * has a file of its IDs (`ID_FILE_EXTENSIONS`), as in a directory of a database made without -parse_seqids.
 */
export function databaseFilesHaveIds(fileNames: readonly string[], kind: SequenceKind): boolean {
  const molecule = kind === 'protein' ? 'p' : 'n';
  return fileNames.some((name) => ID_FILE_EXTENSIONS.some((extension) => name.endsWith(`.${molecule}${extension}`)));
}

export type DbMaskMode = 'none' | 'soft' | 'hard';

export interface DbMaskState {
  readonly mode: DbMaskMode;
  readonly flag?: typeof DB_SOFT_MASK_FLAG | typeof DB_HARD_MASK_FLAG;
  readonly value: string;
}

export interface DatabaseFilterField {
  readonly flag: string;
  readonly label: string;
  readonly kind: 'file' | 'text' | 'flag';
  readonly placeholder?: string;
}

/** Database masking options (`-db_soft_mask`, `-db_hard_mask`); mutually exclusive in NCBI BLAST+ 2.17.0. */
export const DB_MASK_FIELDS: readonly DatabaseFilterField[] = Object.freeze([
  { flag: DB_SOFT_MASK_FLAG, label: 'Database soft mask', kind: 'text', placeholder: '11 or dust' },
  { flag: DB_HARD_MASK_FLAG, label: 'Database hard mask', kind: 'text', placeholder: '11 or dust' },
]);

/** Database taxonomy filter options that take comma-separated taxids. */
export const DB_TAXONOMY_TEXT_FIELDS: readonly DatabaseFilterField[] = Object.freeze([
  { flag: '-taxids', label: 'Include taxonomy IDs', kind: 'text', placeholder: '9606,10090' },
  { flag: '-negative_taxids', label: 'Exclude taxonomy IDs', kind: 'text', placeholder: '9606' },
]);

/** Database taxonomy list file options mounted by name into the run directory. */
export const DB_TAXONOMY_FILE_FIELDS: readonly DatabaseFilterField[] = Object.freeze([
  { flag: '-taxidlist', label: 'Include taxonomy IDs list', kind: 'file' },
  { flag: '-negative_taxidlist', label: 'Exclude taxonomy IDs list', kind: 'file' },
]);

/** Database sequence/GI/IPG list file options mounted by name into the run directory. */
export const DB_ID_LIST_FILE_FIELDS: readonly DatabaseFilterField[] = Object.freeze([
  { flag: '-seqidlist', label: 'Include SeqIDs list', kind: 'file' },
  { flag: '-negative_seqidlist', label: 'Exclude SeqIDs list', kind: 'file' },
  { flag: '-gilist', label: 'Include GI list', kind: 'file' },
  { flag: '-negative_gilist', label: 'Exclude GI list', kind: 'file' },
  { flag: '-ipglist', label: 'Include IPG list', kind: 'file' },
  { flag: '-negative_ipglist', label: 'Exclude IPG list', kind: 'file' },
]);

const DB_FILE_FILTER_BY_FLAG: ReadonlyMap<string, DatabaseFilterField> = new Map(
  [...DB_TAXONOMY_FILE_FIELDS, ...DB_ID_LIST_FILE_FIELDS].map((field) => [field.flag, field]),
);

/**
 * Explicit argv order for database list-file filter options mounted into the run directory,
 * independent of how fields are grouped in the UI.
 */
const DB_FILE_FILTER_ARGV_ORDER = [
  '-seqidlist',
  '-negative_seqidlist',
  '-taxidlist',
  '-negative_taxidlist',
  '-gilist',
  '-negative_gilist',
  '-ipglist',
  '-negative_ipglist',
] as const;

/** Database filter options whose value is a list file mounted by name into the run directory, in argv order. */
export const DB_FILE_FILTER_FIELDS: readonly DatabaseFilterField[] = Object.freeze(
  DB_FILE_FILTER_ARGV_ORDER.map((flag) => DB_FILE_FILTER_BY_FLAG.get(flag)!),
);

/** Database filter options that take text values (comma-separated taxids or masking algorithm IDs/names). */
export const DB_TEXT_FILTER_FIELDS: readonly DatabaseFilterField[] = Object.freeze([
  ...DB_TAXONOMY_TEXT_FIELDS,
  ...DB_MASK_FIELDS,
]);

/** Bare boolean flags for database filtering. */
export const DB_BOOL_FILTER_FIELDS: readonly DatabaseFilterField[] = Object.freeze([
  { flag: NO_TAXID_EXPANSION_FLAG, label: 'Do not expand taxonomy IDs to descendants', kind: 'flag' },
]);

export const ALL_DB_FILTER_FIELDS: readonly DatabaseFilterField[] = Object.freeze([
  ...DB_TEXT_FILTER_FIELDS,
  ...DB_BOOL_FILTER_FIELDS,
  ...DB_FILE_FILTER_FIELDS,
]);

export const ALL_DB_FILTER_FLAGS: ReadonlySet<string> = new Set(ALL_DB_FILTER_FIELDS.map((field) => field.flag));
export const DB_FILE_FILTER_FLAGS: ReadonlySet<string> = new Set(DB_FILE_FILTER_FIELDS.map((field) => field.flag));
export const DB_MASK_FLAGS: ReadonlySet<string> = new Set([DB_SOFT_MASK_FLAG, DB_HARD_MASK_FLAG]);

/**
 * Non-taxonomy ID list flags that NCBI declares incompatible with `-no_taxid_expansion`
 * (`blast_args.cpp:2284-2288`). `-ipglist`/`-negative_ipglist` are not in NCBI's exclusion list.
 */
export const NO_TAXID_EXPANSION_INCOMPATIBLE_LIST_FLAGS: readonly string[] = Object.freeze([
  '-gilist',
  '-negative_gilist',
  '-seqidlist',
  '-negative_seqidlist',
]);

/** Active database masking selection (`-db_soft_mask` vs `-db_hard_mask`, mutually exclusive). */
export function dbMaskState(filterValues: Readonly<Record<string, string | boolean>>): DbMaskState {
  const soft = filterValues[DB_SOFT_MASK_FLAG];
  if (soft === true || typeof soft === 'string') {
    return Object.freeze({ mode: 'soft', flag: DB_SOFT_MASK_FLAG, value: typeof soft === 'string' ? soft : '' });
  }
  const hard = filterValues[DB_HARD_MASK_FLAG];
  if (hard === true || typeof hard === 'string') {
    return Object.freeze({ mode: 'hard', flag: DB_HARD_MASK_FLAG, value: typeof hard === 'string' ? hard : '' });
  }
  return Object.freeze({ mode: 'none', value: '' });
}

/** Placeholder hint for a database masking algorithm ID or name, matching the subject molecule type. */
export function dbMaskPlaceholder(kind: SequenceKind): string {
  return kind === 'nucleotide' ? '11 or dust' : '21 or seg';
}

/** Prompt shown when Soft or Hard database masking is selected without an algorithm ID or name. */
export function dbMaskMissingMessage(mode: 'soft' | 'hard'): string {
  return mode === 'soft'
    ? 'Enter a database soft mask algorithm ID or name.'
    : 'Enter a database hard mask algorithm ID or name.';
}

/** The database filters of the form: a text or a checked box per option, and the chosen list files. */
export interface DatabaseFilterValues {
  readonly filterValues: Readonly<Record<string, string | boolean>>;
  readonly filterFiles: Readonly<Record<string, unknown>>;
  /** The list files that "Edit Search" asks to be chosen again, by option (SubjectDatabaseDraft.filterFilesAsked). */
  readonly filterFilesAsked?: Readonly<Record<string, string>>;
}

/**
 * Whether a database filter is set, so that the command line has its option: a chosen file, a checked box, or text. A list
 * file that "Edit Search" asks for is set too: no search starts without it.
 */
export function isDatabaseFilterSet(
  { flag, kind }: DatabaseFilterField,
  { filterValues, filterFiles, filterFilesAsked }: DatabaseFilterValues,
): boolean {
  if (kind === 'file') return filterFiles[flag] !== undefined || filterFilesAsked?.[flag] !== undefined;
  const value = filterValues[flag];
  return kind === 'flag' ? value === true : typeof value === 'string' && value.trim() !== '';
}

/** Whether BLASTN's `-window_masker_taxid` mode is currently active in the search form (checked or filled). */
export function isWindowMaskerTaxidActive(
  program: ProgramId,
  values: Readonly<Record<string, string | boolean>>,
): boolean {
  if (program !== 'blastn') return false;
  const val = values[WINDOW_MASKER_TAXID_FLAG];
  return val === true || (typeof val === 'string' && val.trim() !== '');
}

/**
 * The database filters set in the form beside which a BLASTN database search with `-window_masker_taxid` ends with an
 * error in NCBI BLAST+ 2.17.0: a taxonomy list, which reads the flag `-no_taxid_expansion` whether or not it is given
 * (`blast_args.cpp:2493-2504`), and that flag itself. `-window_masker_taxid` excludes the flag (`blast_args.cpp:2285`).
 */
export function windowMaskerTaxidBlockers(form: {
  readonly program: ProgramId;
  readonly subjectSource: 'fasta' | 'database';
  readonly database: DatabaseFilterValues;
}): readonly string[] {
  if (form.program !== 'blastn' || form.subjectSource !== 'database') return [];
  return Object.freeze(
    [...DB_TAXONOMY_TEXT_FIELDS, ...DB_TAXONOMY_FILE_FIELDS, ...DB_BOOL_FILTER_FIELDS]
      .filter((field) => isDatabaseFilterSet(field, form.database))
      .map((field) => field.flag),
  );
}

/** Whether `-window_masker_taxid` can stay when `-no_taxid_expansion` is cleared: no taxonomy list is set beside it. */
export function clearingNoTaxidExpansionHelps(blockers: readonly string[]): boolean {
  return blockers.length === 1 && blockers[0] === NO_TAXID_EXPANSION_FLAG;
}

/** What the form says while `-window_masker_taxid` meets `blockers` (`windowMaskerTaxidBlockers`), with the steps that its buttons take. */
export function windowMaskerTaxidConflictMessage(blockers: readonly string[]): string {
  const clear = clearingNoTaxidExpansionHelps(blockers) ? ` or clear ${NO_TAXID_EXPANSION_FLAG}` : '';
  return `${WINDOW_MASKER_TAXID_FLAG} is incompatible with ${blockers.join(', ')}. Switch WindowMasker to Counts file (${WINDOW_MASKER_FLAG})${clear}.`;
}

/**
 * Form options currently set that NCBI BLAST+ 2.17.0 declares incompatible with `-no_taxid_expansion`:
 * BLASTN `-window_masker_taxid` and non-taxonomy ID list files (`-gilist`, `-negative_gilist`,
 * `-seqidlist`, `-negative_seqidlist`).
 */
export function noTaxidExpansionConflicts(input: {
  readonly program: ProgramId;
  readonly values: Readonly<Record<string, string | boolean>>;
  readonly filterFiles: Readonly<Record<string, unknown>>;
}): readonly string[] {
  const conflicts: string[] = [];
  if (isWindowMaskerTaxidActive(input.program, input.values)) {
    conflicts.push(WINDOW_MASKER_TAXID_FLAG);
  }
  for (const flag of NO_TAXID_EXPANSION_INCOMPATIBLE_LIST_FLAGS) {
    if (input.filterFiles[flag] !== undefined) conflicts.push(flag);
  }
  return Object.freeze(conflicts);
}

export interface BlastDbCandidate {
  /**
   * The database's relative path as it is called (without `.nal`/`.pal`/`.nin`/`.pin`), which `-db` or `-filtering_db` names
   * as the command line reads it (`seqdbNameList`).
   */
  readonly name: string;
  readonly kind: SequenceKind;
  readonly entry: 'alias' | 'volume';
  /** Optional `TITLE` line from `.nal`/`.pal`. */
  readonly title?: string;
  /** Component volumes listed in `DBLIST` (for alias files). */
  readonly volumes?: readonly string[];
  /** The GI-indexed masks named in the alias file's `MASKLIST` (`makeblastdb -gi_mask`), which a search of it reads. */
  readonly giMasks?: readonly string[];
  /** An alias of the pick lists this database in its `DBLIST`: the alias, not this member, is the default. */
  readonly listed?: true;
}

export type DirectoryEntries = readonly DirectoryFile[];

/** The taxonomy files that a search of a database finds along the search path (`searchPathFiles`). */
export interface BlastDbTaxonomy {
  /** `taxdb.bti` and the `taxdb.btd` beside it. */
  readonly taxdb: boolean;
  readonly sqlite: boolean;
}

export interface BlastDbDiscovery {
  /** Top-level folder name when chosen via folder picker (`webkitRelativePath`), else undefined. */
  readonly folder?: string;
  /** Valid BLAST databases discovered (with alias-component volumes hidden), sorted by name. */
  readonly databases: readonly BlastDbCandidate[];
  /** All safe picked files, ready for zero-copy mounting into `RunDirectory`. */
  readonly files: readonly DirectoryFile[];
  /** Total bytes across all mounted files. */
  readonly totalBytes: number;
}

export interface AssembledSearchDirectory {
  readonly files: DirectoryEntries;
  /**
   * The folders of the selected `-db` where its search finds the files that NCBI looks for by name along its search path
   * (`searchPathFiles`), nearest the database first, `:` between them: the command line's `BLASTDB`. CLI reproduction
   * commands prepend `BLASTDB=<blastdbEnv>`, and the run's engine has it in its environment (EngineRunRequest.blastdb),
   * so that the run looks for every file along the path of its command.
   */
  readonly blastdbEnv?: string;
}

/** Standard user-facing error when two different files claim the same run-directory path. */
export function duplicateRunFileMessage(name: string): string {
  return `A file named "${name}" is already in the run directory.`;
}

/**
 * Normalizes a picked or folder-relative entry name for a run directory: uses `/` separators,
 * strips leading `./` and `/` segments, and rejects empty, interior `.`, `..`, or NUL-containing
 * paths (matching `RunDirectory`'s path rules in `packages/losat`). Spaces are part of a name, as
 * in the user's folder and on the command line: the file is mounted, and named in the argv, as it
 * is called (line WQA's D33, S4-3).
 */
export function normalizeRunPath(raw: string): string | undefined {
  const cleaned = raw.replaceAll('\\', '/');
  if (cleaned === '' || cleaned.includes('\0')) return undefined;
  const parts: string[] = [];
  for (const segment of cleaned.split('/')) {
    if (segment === '' || (parts.length === 0 && segment === '.')) continue;
    if (segment === '.' || segment === '..') return undefined;
    parts.push(segment);
  }
  return parts.length === 0 ? undefined : parts.join('/');
}

/** Safe relative run-directory path for a picked File (preferring `relativeName`, then `webkitRelativePath`, then `file.name`). */
export function pickedFilePath(file: File, relativeName?: string): string | undefined {
  const rel = relativeName ?? (file as File & { readonly webkitRelativePath?: string }).webkitRelativePath;
  return normalizeRunPath(rel && rel.trim() !== '' ? rel : file.name);
}

/**
 * The one folder every picked file lies in (its first path segment), or undefined for a pick of
 * files: a folder pick gives every file the folder's name in its relative path, a files pick does not.
 */
export function pickedFolder(picked: readonly File[]): string | undefined {
  let folder: string | undefined;
  for (const file of picked) {
    const path = pickedFilePath(file);
    if (path === undefined) continue;
    const slash = path.indexOf('/');
    if (slash <= 0) return undefined;
    const top = path.slice(0, slash);
    if (folder === undefined) folder = top;
    else if (folder !== top) return undefined;
  }
  return folder;
}

/** What the user chose to give a database: a folder, or files. */
export type DatabasePickKind = 'folder' | 'files';

export function databasePickKind(picked: readonly File[]): DatabasePickKind {
  return pickedFolder(picked) === undefined ? 'files' : 'folder';
}

/** The kind of a pick remembered across a reload: `rememberDb` keeps a folder for a folder pick only. */
export function rememberedPickKind(remembered: { readonly folder?: string }): DatabasePickKind {
  return remembered.folder === undefined ? 'files' : 'folder';
}

/** Asking again for what the user picked, after a reload. */
export function chooseAgainMessage(kind: DatabasePickKind): string {
  return `Choose the ${kind === 'folder' ? 'folder' : 'files'} again.`;
}

/** Status while a pick is read; `what` is "database" or "repeats database". */
export function readingDatabaseMessage(what: string, kind: DatabasePickKind): string {
  return `Reading the ${what} ${kind === 'folder' ? 'folder' : 'files'}.`;
}

function parentPrefixes(name: string): string[] {
  const segments = name.split('/');
  const prefixes: string[] = [];
  let prefix = '';
  for (let i = 0; i < segments.length - 1; i++) {
    prefix = prefix === '' ? segments[i]! : `${prefix}/${segments[i]!}`;
    prefixes.push(prefix);
  }
  return prefixes;
}

/** Two picks of one disk file: the browser creates a new File each time; name, size, and lastModified are what it exposes. */
function sameDiskFile(a: Blob, b: Blob): boolean {
  return a instanceof File && b instanceof File && a.name === b.name && a.size === b.size && a.lastModified === b.lastModified;
}

/**
 * Single owner for assembling unique run-directory entries: allows the exact same Blob/File
 * reference or a second pick of the same disk File (`name`, `size`, and `lastModified` equal)
 * to be added twice under the same path (mounting it once), and throws `duplicateRunFileMessage`
 * whenever two different files claim the same path or collide as file vs. directory.
 */
export class RunDirectoryBuilder {
  private readonly entries = new Map<string, Blob>();
  private readonly directories = new Set<string>();

  add(name: string, file: Blob): void {
    const existing = this.entries.get(name);
    if (existing === file || (existing !== undefined && sameDiskFile(existing, file))) return;
    if (existing !== undefined || this.directories.has(name)) {
      throw new Error(duplicateRunFileMessage(name));
    }
    for (const prefix of parentPrefixes(name)) {
      if (this.entries.has(prefix)) {
        throw new Error(duplicateRunFileMessage(prefix));
      }
    }
    this.entries.set(name, file);
    for (const prefix of parentPrefixes(name)) this.directories.add(prefix);
  }

  has(name: string): boolean {
    return this.entries.has(name);
  }

  build(): readonly DirectoryFile[] {
    return Object.freeze([...this.entries.entries()].map(([name, file]) => Object.freeze({ name, file })));
  }
}

/**
 * The `TITLE`, the `DBLIST` names and the `MASKLIST` names of a BLAST `.nal` or `.pal` alias file, as NCBI's SeqDB reads them: its lines by
 * `aliasValues`, and `DBLIST`'s value as a SeqDB name list (`seqdbNames`: only a space separates two names, a double
 * quote starts or ends one), each name with its backslashes read as slashes (SeqDB's `SeqDB_ConvertOSPath`).
 */
export function parseAliasMetadata(text: string): {
  readonly title?: string;
  readonly dblist: readonly string[];
  readonly masklist?: readonly string[];
} {
  const values = aliasValues(text);
  const title = values.get('TITLE');
  const dblist = seqdbNames(values.get('DBLIST') ?? '').map((name) => name.replaceAll('\\', '/'));
  // `MASKLIST`'s names as NCBI splits them (a SeqDB name list, LOSAT `seqdb/alias.rs` `gi_mask_list`), each a file name
  // as it is written: NCBI looks for `<name>.gni` along its search path without changing the name's backslashes.
  const masklist = seqdbNames(values.get('MASKLIST') ?? '');
  return {
    ...(title === undefined || title === '' ? {} : { title }),
    dblist,
    ...(masklist.length === 0 ? {} : { masklist }),
  };
}

/**
 * The keys and values of an alias file's lines, as NCBI's SeqDB reads them (LOSAT `seqdb/alias.rs` `read_values`; line
 * WW, WW4d R1): a line ends at a newline or a carriage return; the spaces before it are skipped, and a line that then
 * starts with `#` is a comment; the key is the line up to its first space or tab, exactly (`DBLISTX` is another key);
 * the value is the rest without the spaces and tabs at its ends, each tab read as a space; a key given again replaces
 * the earlier value.
 */
function aliasValues(text: string): ReadonlyMap<string, string> {
  const values = new Map<string, string>();
  for (const raw of text.split(/[\r\n]/)) {
    const line = raw.replace(/^ +/, '');
    if (line === '' || line.startsWith('#')) continue;
    const key = /^[^ \t]*/.exec(line)![0];
    if (key === '') continue;
    values.set(key, line.slice(key.length).replace(/^[ \t]+|[ \t]+$/g, '').replaceAll('\t', ' '));
  }
  return values;
}

function parentDir(path: string): string {
  const slash = path.lastIndexOf('/');
  return slash < 0 ? '' : path.slice(0, slash);
}

function joinPath(dir: string, rel: string): string {
  const clean = rel.replace(/^\/+/, '');
  return dir === '' ? clean : `${dir}/${clean}`;
}

/**
 * The volume names of an alias's DBLIST as makeblastdb writes it: `A.00`, `A.01` ... `A.(n-1)`, every
 * number written to one width of 2 digits or more (`core_nt.000`); each name relative to the alias's
 * folder, or as the alias's own path. Empty for any other DBLIST.
 */
function numberedVolumes(alias: string, dir: string, dblist: readonly string[]): readonly string[] {
  const names: string[] = [];
  const numbers = new Set<number>();
  let width = 0;
  for (const token of dblist) {
    const name = [token, joinPath(dir, token)].find((candidate) => candidate.startsWith(`${alias}.`));
    const digits = name?.slice(alias.length + 1);
    if (name === undefined || digits === undefined || !/^\d{2,}$/.test(digits)) return [];
    if (width === 0) width = digits.length;
    else if (digits.length !== width) return [];
    numbers.add(Number(digits));
    names.push(name);
  }
  if (names.length === 0 || numbers.size !== names.length) return [];
  for (let n = 0; n < names.length; n++) if (!numbers.has(n)) return [];
  return names;
}

function classifyBlastDbFile(
  name: string,
): { readonly stem: string; readonly kind: SequenceKind; readonly entry: 'alias' | 'volume' } | undefined {
  // Case-sensitive extensions matching NCBI `FindBlastDBs` (`seqdb.cpp:1438-1449`: *.pin, *.pal, *.nin, *.nal).
  if (name.length <= 4) return undefined;
  const ext = name.slice(-4);
  const stem = name.slice(0, -4);
  if (ext === '.nal') return { stem, kind: 'nucleotide', entry: 'alias' };
  if (ext === '.nin') return { stem, kind: 'nucleotide', entry: 'volume' };
  if (ext === '.pal') return { stem, kind: 'protein', entry: 'alias' };
  if (ext === '.pin') return { stem, kind: 'protein', entry: 'volume' };
  return undefined;
}

/**
 * Synchronous, name-only BLAST database discovery shared by Subject Database (`-db`),
 * BLASTN Repeats database (`-filtering_db`), and WindowMasker (`-infmt blastdb`).
 * Matches NCBI `FindBlastDBs` case-sensitive `.nal`/`.nin`/`.pal`/`.pin` extensions and
 * prefers aliases over index volumes of the same stem. Every database is listed, as
 * `blastdbcmd -list` lists them; `discoverBlastDatabases` hides the volumes of one database
 * after it has read the aliases (`DBLIST`).
 */
export function discoverBlastDatabaseNames(fileNames: readonly string[]): readonly BlastDbCandidate[] {
  const byKey = new Map<string, { readonly name: string; readonly kind: SequenceKind; readonly entry: 'alias' | 'volume' }>();

  for (const name of fileNames) {
    const classified = classifyBlastDbFile(name);
    if (classified === undefined) continue;
    const key = `${classified.kind}:${classified.stem}`;
    const existing = byKey.get(key);
    if (existing === undefined || (existing.entry === 'volume' && classified.entry === 'alias')) {
      byKey.set(key, { name: classified.stem, kind: classified.kind, entry: classified.entry });
    }
  }

  const databases: BlastDbCandidate[] = [...byKey.values()].map((item) =>
    Object.freeze({ name: item.name, kind: item.kind, entry: item.entry }),
  );

  databases.sort((a, b) => (a.name < b.name ? -1 : a.name > b.name ? 1 : a.kind < b.kind ? -1 : a.kind > b.kind ? 1 : 0));
  return Object.freeze(databases);
}

const byShortestName = (a: BlastDbCandidate, b: BlastDbCandidate) => a.name.length - b.name.length || a.name.localeCompare(b.name);

/**
 * Picks the primary BLAST database name from a list of run-directory paths: an alias file
 * (`.nal`/`.pal`) first, otherwise a volume (`.nin`/`.pin`), shortest name first; of the molecule
 * kind `kind` where the option that reads it takes one kind (WindowMasker's `-in`: nucleotide), of
 * either kind where that is not known.
 */
export function primaryBlastDbName(fileNames: readonly string[], kind?: SequenceKind): string | undefined {
  return primaryBlastDb(fileNames, kind)?.name;
}

/** The primary BLAST database of a list of run-directory paths (`primaryBlastDbName`), with its molecule type. */
export function primaryBlastDb(fileNames: readonly string[], kind?: SequenceKind): BlastDbCandidate | undefined {
  const candidates = discoverBlastDatabaseNames(fileNames).filter((db) => kind === undefined || db.kind === kind);
  if (candidates.length === 0) return undefined;
  const aliases = candidates.filter((db) => db.entry === 'alias').sort(byShortestName);
  if (aliases.length > 0) return aliases[0]!;
  return [...candidates].sort(byShortestName)[0]!;
}

/**
 * Discovers valid BLAST databases (`.nal`/`.pal`, `.nin`/`.pin`, multi-volume sets) from picked
 * files (at `relativeNames` where given: the paths of the files that a makeblastdb run made). Reads
 * only tiny `.nal`/`.pal` alias text files; binary volume files are never read into memory.
 */
export async function discoverBlastDatabases(picked: readonly File[], relativeNames?: readonly string[]): Promise<BlastDbDiscovery> {
  const builder = new RunDirectoryBuilder();
  const filesByName = new Map<string, File>();
  let totalBytes = 0;
  const folder = pickedFolder(picked);

  for (const [index, file] of picked.entries()) {
    const path = pickedFilePath(file, relativeNames?.[index]);
    if (path === undefined) continue;
    if (builder.has(path)) {
      builder.add(path, file);
      continue;
    }
    builder.add(path, file);
    filesByName.set(path, file);
    totalBytes += file.size;
  }

  const files = builder.build();
  const names = files.map((entry) => entry.name);
  const initial = discoverBlastDatabaseNames(names);

  // Read alias metadata (`TITLE`, `DBLIST`) for the picker's words, and `MASKLIST` for the search's run directory.
  const aliasMeta = new Map<string, ReturnType<typeof parseAliasMetadata>>();

  for (const item of initial) {
    if (item.entry !== 'alias') continue;
    const ext = item.kind === 'nucleotide' ? '.nal' : '.pal';
    const aliasFile = filesByName.get(`${item.name}${ext}`);
    if (aliasFile === undefined || aliasFile.size > MAX_ALIAS_BYTES) continue;
    try {
      // The bytes as SeqDB reads them: a UTF-8 byte order mark stays, as part of the first line's key (`Blob.text()` would
      // take it off; NCBI BLAST+ 2.17.0 and LOSAT read `<BOM>DBLIST a` as no DBLIST; line WW, WW4d R2).
      const text = new TextDecoder('utf-8', { ignoreBOM: true }).decode(await aliasFile.arrayBuffer());
      const meta = parseAliasMetadata(text);
      aliasMeta.set(`${item.kind}:${item.name}`, meta);
    } catch {
      // Unreadable alias file is still surfaced so the engine can report its own error if chosen.
    }
  }

  // A database an alias of its kind lists in its DBLIST stays a choice, except the volumes of one
  // database: a DBLIST that is exactly `A.00`, `A.01` ... (consecutive from 0, one width) is what
  // makeblastdb writes for the alias `A` of a multi-volume database, and those names are not choices.
  // A `foo.NN` that no alias lists, or that `foo` lists among other names, is a database like any other.
  const known = new Set(initial.map((db) => `${db.kind}:${db.name}`));
  const listed = new Set<string>();
  const volumes = new Set<string>();
  for (const [key, meta] of aliasMeta) {
    const kind = key.slice(0, key.indexOf(':'));
    const alias = key.slice(key.indexOf(':') + 1);
    const dir = parentDir(alias);
    const written = new Set(numberedVolumes(alias, dir, meta.dblist));
    for (const token of meta.dblist) {
      for (const member of [token, joinPath(dir, token)]) {
        if (!known.has(`${kind}:${member}`)) continue;
        listed.add(`${kind}:${member}`);
        if (written.has(member)) volumes.add(`${kind}:${member}`);
      }
    }
  }

  const databases = initial
    .filter((db) => !volumes.has(`${db.kind}:${db.name}`))
    .map((db) => {
      // The default skips the databases that an alias lists, not the aliases that another alias lists.
      const item = db.entry === 'volume' && listed.has(`${db.kind}:${db.name}`) ? Object.freeze({ ...db, listed: true as const }) : db;
      const meta = aliasMeta.get(`${item.kind}:${item.name}`);
      if (meta === undefined) return item;
      return Object.freeze({
        ...item,
        ...(meta.title === undefined ? {} : { title: meta.title }),
        ...(meta.dblist.length > 0 ? { volumes: Object.freeze([...meta.dblist]) } : {}),
        ...(meta.masklist === undefined ? {} : { giMasks: Object.freeze([...meta.masklist]) }),
      });
    });

  return Object.freeze({
    ...(folder === undefined ? {} : { folder }),
    databases: Object.freeze(databases),
    files,
    totalBytes,
  });
}

/**
 * The places where a search of the database `selectedName` of a pick finds a file by its name along NCBI's search path
 * (the current directory, `BLASTDB`, the registry; `SeqDB_ResolveDbPath`), in NCBI's order: the run directory's root
 * (`''`, the command line's current directory), then the folders of the database's path, its own first and then each
 * folder above it up to the pick's top folder (`a/b/db`: `a/b`, `a`), which the command line's `BLASTDB` holds. A
 * folder whose path has a `:` is left out: NCBI splits `BLASTDB` at `:`, so it cannot be one of its folders.
 */
function searchPlaces(selectedName: string): readonly string[] {
  const parts = parentDir(selectedName).split('/');
  const folders: string[] = [];
  for (let end = parts.length; end > 0 && parts[0] !== ''; end--) folders.push(parts.slice(0, end).join('/'));
  return ['', ...folders.filter((folder) => !folder.includes(':'))];
}

/**
 * The path of a pick that the file name `name` (`taxdb.bti`, `<mask>.gni` of a `MASKLIST` name) reads as from its folder
 * `place`, as the file system looks a path up (run-directory.ts `lookup`): each name before the last is one of the pick's
 * folders (`folders`), `.` and empty parts stay in the folder, and `..` goes to the folder above. `undefined` for an
 * absolute name, a name that leaves the root (which the run directory cannot hold) and a name through a folder that the
 * pick does not have.
 */
function pathFrom(folders: ReadonlySet<string>, place: string, name: string): string | undefined {
  if (name.startsWith('/')) return undefined;
  const parts = place === '' ? [] : place.split('/');
  const names = name.split('/');
  const last = names.pop()!;
  for (const part of names) {
    if (part === '' || part === '.') continue;
    if (part !== '..') parts.push(part);
    else if (parts.pop() === undefined) return undefined;
    if (parts.length > 0 && !folders.has(parts.join('/'))) return undefined;
  }
  return last === '' || last === '.' || last === '..' ? undefined : [...parts, last].join('/');
}

/**
 * The files of a pick that a search of its database `selectedName` finds by their names along NCBI's search path
 * (`searchPlaces`), each name at the first place that holds it (`pathFrom`), never in a sibling folder: the taxonomy
 * files (`taxdb.bti`, with the `taxdb.btd` beside it, LOSAT `seqdb/taxdb.rs`; `taxonomy4blast.sqlite3`) and the index,
 * offset and data files of each GI-indexed mask of `giMasks` (the database alias file's `MASKLIST`, which makeblastdb
 * names from its current directory, LOSAT `seqdb/gi_mask.rs`: `<mask>.gni`, `.gno`, `.gnd` or `<mask>.NN.gnd`; a name
 * with `..` from a folder below the one it names). `names`: the names found. `blastdb`: the folders where a name was
 * found outside the root, nearest the database first, `:` between them: the command line's `BLASTDB`. The run's engine
 * has the same `BLASTDB` (EngineRunRequest.blastdb) and looks every file up itself, as the command does: these, and the
 * others that NCBI looks for along its search path (a `DBLIST` member that the alias's folder does not hold, an index's
 * volumes).
 */
function searchPathFiles(
  discovery: BlastDbDiscovery,
  selectedName: string,
  giMasks: readonly string[],
): { readonly names: ReadonlySet<string>; readonly blastdb?: string } {
  const picked = new Set(discovery.files.map((entry) => entry.name));
  const folders = new Set<string>();
  for (const name of picked) for (let at = name.indexOf('/'); at !== -1; at = name.indexOf('/', at + 1)) folders.add(name.slice(0, at));
  const places = searchPlaces(selectedName);
  // Each name found, and the place that holds it.
  const found = new Map<string, string>();
  const lookUp = (name: string): void => {
    if (found.has(name)) return;
    const place = places.find((candidate) => {
      const path = pathFrom(folders, candidate, name);
      return path !== undefined && picked.has(path);
    });
    if (place !== undefined) found.set(name, place);
  };

  lookUp(TAXDB_INDEX_FILE);
  const index = found.get(TAXDB_INDEX_FILE);
  if (index !== undefined && picked.has(joinPath(index, TAXDB_DATA_FILE))) found.set(TAXDB_DATA_FILE, index);
  lookUp(TAXONOMY_SQLITE_FILE);
  for (const mask of giMasks) {
    for (const extension of GI_MASK_EXTENSIONS) lookUp(`${mask}.${extension}`);
    // The data volumes `<mask>.NN.gnd` of a mask written in several volumes, each looked up by its own name.
    for (const place of places) {
      const data = pathFrom(folders, place, `${mask}.gnd`);
      if (data === undefined) continue;
      const stem = data.slice(0, -'gnd'.length);
      for (const name of picked) {
        if (!name.startsWith(stem) || !name.endsWith('.gnd')) continue;
        const volume = name.slice(stem.length, -'.gnd'.length);
        if (/^\d{2,}$/.test(volume)) lookUp(`${mask}.${volume}.gnd`);
      }
    }
  }

  const used = new Set(found.values());
  const blastdb = places.filter((place) => place !== '' && used.has(place));
  const names = new Set(found.keys());
  return blastdb.length === 0 ? { names } : { names, blastdb: blastdb.join(':') };
}

/** The taxonomy files that a search of the database `selectedName` finds along NCBI's search path (`searchPathFiles`). */
export function databaseTaxonomy(discovery: BlastDbDiscovery, selectedName: string): BlastDbTaxonomy {
  const { names } = searchPathFiles(discovery, selectedName, []);
  return Object.freeze({
    taxdb: names.has(TAXDB_INDEX_FILE) && names.has(TAXDB_DATA_FILE),
    sqlite: names.has(TAXONOMY_SQLITE_FILE),
  });
}

/** Databases from `discovery` matching the required molecule type. */
export function matchingDatabases(discovery: BlastDbDiscovery | undefined, kind: SequenceKind): readonly BlastDbCandidate[] {
  if (discovery === undefined) return [];
  return discovery.databases.filter((db) => db.kind === kind);
}

/**
 * The database a pick starts with: the one chosen before a reload (`remembered`) when the pick has it,
 * else the first that no alias of the pick lists, else the first.
 */
export function defaultDatabase(matches: readonly BlastDbCandidate[], remembered?: string): BlastDbCandidate | undefined {
  return matches.find((db) => db.name === remembered) ?? matches.find((db) => db.listed !== true) ?? matches[0];
}

/** Clear user-facing message when picked files hold no BLAST database of the required molecule type. */
export function noMatchingDatabaseMessage(discovery: BlastDbDiscovery, kind: SequenceKind, contextLabel: string): string {
  const otherKind: SequenceKind = kind === 'nucleotide' ? 'protein' : 'nucleotide';
  const others = discovery.databases.filter((db) => db.kind === otherKind);
  if (others.length > 0) {
    const shown = others
      .slice(0, 3)
      .map((db) => db.name)
      .join(', ');
    const more = others.length > 3 ? ` and ${others.length - 3} more` : '';
    return `Found ${otherKind} database (${shown}${more}), not a ${kind} database for ${contextLabel}.`;
  }
  const exts = kind === 'nucleotide' ? '.nal or .nin' : '.pal or .pin';
  return `No ${kind} BLAST database (${exts}) was found in the chosen files.`;
}

/**
 * Builds the `DirectoryFile[]` mounted into `RunDirectory` for a search run:
 * - all picked files of the subject DB, at their paths, recording as `blastdbEnv` the folders where its search finds the
 *   files that NCBI looks for by name along its search path (`searchPathFiles`: the taxonomy files and the GI masks of
 *   the database's `MASKLIST`): CLI reproduction commands prepend `BLASTDB=<folders>`, and the run's engine has the
 *   same `BLASTDB` (EngineRunRequest.blastdb)
 * - all picked files of BLASTN's `-filtering_db` repeats DB
 * - all picked DB filter list files (`-seqidlist`, `-taxidlist`, etc.), mounted at root by `file.name`
 * - the files of the form's options of the kind `file` that the run reads from its directory (PSIBLAST's
 *   `-phi_pattern`), mounted at root by `file.name` as the filter list files are
 *
 * Refuses with `duplicateRunFileMessage` whenever two different files claim the same mount path
 * or collide as file vs. directory. The same `File` reference or a second pick of the same disk
 * file (`name`, `size`, and `lastModified` equal) is mounted once.
 */
export function assembleSearchDirectory(parts: {
  /** The database of `-db`: its pick, its name and its molecule type (whose alias file `-db` names: `.nal` or `.pal`). */
  readonly subjectDb?: { readonly discovery: BlastDbDiscovery; readonly selectedName: string; readonly kind: SequenceKind };
  readonly filterFiles?: Readonly<Record<string, File>>;
  /** The files of the form's `file` options that the run reads from its directory, by flag (`-phi_pattern`). */
  readonly optionFiles?: Readonly<Record<string, File>>;
  readonly filteringDb?: { readonly discovery: BlastDbDiscovery; readonly selectedName: string };
  /** File-based query (`-in_pssm` or `-in_msa`) mounted at root by `file.name`. */
  readonly queryFile?: File;
}): AssembledSearchDirectory {
  const dir = new RunDirectoryBuilder();
  let blastdbEnv: string | undefined;

  if (parts.subjectDb !== undefined) {
    const { discovery, selectedName, kind } = parts.subjectDb;
    for (const entry of discovery.files) dir.add(entry.name, entry.file);
    // The folders on the search path of the command (`BLASTDB=<folders>`), which the run's engine is given too.
    const giMasks = discovery.databases.find((db) => db.name === selectedName && db.kind === kind)?.giMasks ?? [];
    blastdbEnv = searchPathFiles(discovery, selectedName, giMasks).blastdb;
  }

  if (parts.filteringDb !== undefined) {
    for (const entry of parts.filteringDb.discovery.files) dir.add(entry.name, entry.file);
  }

  for (const file of [...Object.values(parts.filterFiles ?? {}), ...Object.values(parts.optionFiles ?? {})]) {
    const name = normalizeRunPath(file.name);
    if (name === undefined) throw new Error(`Invalid file name: "${file.name}".`);
    dir.add(name, file);
  }

  if (parts.queryFile !== undefined) {
    const name = normalizeRunPath(parts.queryFile.name);
    if (name === undefined) throw new Error(`Invalid file name: "${parts.queryFile.name}".`);
    dir.add(name, parts.queryFile);
  }

  const files = dir.build();
  return Object.freeze(blastdbEnv === undefined ? { files } : { files, blastdbEnv });
}
