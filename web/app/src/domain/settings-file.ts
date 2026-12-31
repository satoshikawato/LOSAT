// Settings files (REQ-15; line WPUB, S15B): the search conditions of the form or of a run - the
// program, the options of its command line and the threads - as a small JSON document of LOSAT Web.
// Never the sequences, the names of the FASTA inputs, the Job Title or results. A file is not
// trusted: it is read with limits, and one that is not exactly this document is refused with what is
// wrong and where. What the options mean for the form is application/settings-plan.ts.
import { PROGRAM_INPUTS, type ProgramId } from 'losat/domain';
import { argvParts } from './argv';

export const SETTINGS_FORMAT = 'LOSAT Web search settings';
/** The schema this build writes and reads; a newer one is refused. */
export const SETTINGS_SCHEMA = 1;
const SETTINGS_NOTE =
  'A LOSAT Web file, not an NCBI BLAST+ file: the program, the command-line options and the threads of a search. ' +
  'It holds no sequences and no results; an option that takes a file or a database holds its name only.';
export const SETTINGS_MIME = 'application/json';
export const SETTINGS_MAX_BYTES = 1024 * 1024;
export const SETTINGS_MAX_OPTIONS = 1000;
export const SETTINGS_MAX_OPTION_CHARS = 10_000;
/** The most threads that the search form offers (on a processor with that many or more; Auto's maximum too). */
export const MAX_THREADS = 32;

/** The threads that the search form offers besides Auto: up to the browser's logical processors, 4 where it does not say. */
export function threadLimit(hardware: number | undefined): number {
  return Math.max(1, Math.min(MAX_THREADS, hardware !== undefined && Number.isInteger(hardware) ? hardware : 4));
}

export interface SearchSettings {
  readonly program: ProgramId;
  /**
   * The words of the command line after the program, without the FASTA inputs (`-query`, `-subject`) and the threads: a query
   * from a file (`-in_pssm`, `-in_msa`) and a database (`-db`) say what kind of search it is, so they are among them.
   */
  readonly options: readonly string[];
  readonly threads: number | 'auto';
}

export type SettingsRead = { readonly ok: true; readonly settings: SearchSettings } | { readonly ok: false; readonly message: string };

const FIELDS = ['format', 'schema', 'note', 'program', 'options', 'threads'];

export function settingsFileName(program: ProgramId): string {
  return `losat-settings-${program}.json`;
}

/** The settings of an argv of `buildArgv`: without the names of FASTA inputs. */
export function settingsOfArgv(program: ProgramId, argv: readonly string[], threads: number | 'auto'): SearchSettings {
  const { query, subject, options } = argvParts(argv);
  const inputs = [query, subject].flatMap((pair) => (pair === undefined || pair[0] === '-query' || pair[0] === '-subject' ? [] : pair));
  return { program, options: Object.freeze([...inputs, ...options]), threads };
}

/** The file's bytes. Throws where they would not be read back (an option longer than a settings file takes). */
export function writeSettings(settings: SearchSettings): Uint8Array {
  const document = { format: SETTINGS_FORMAT, schema: SETTINGS_SCHEMA, note: SETTINGS_NOTE, ...settings };
  const bytes = new TextEncoder().encode(`${JSON.stringify(document, null, 2)}\n`);
  const read = readSettings(bytes);
  if (!read.ok) throw new Error(read.message);
  return bytes;
}

/** Reads a settings file's bytes; every refusal says what is wrong and where. */
export function readSettings(bytes: Uint8Array): SettingsRead {
  const refuse = (message: string): SettingsRead => ({ ok: false, message });
  if (bytes.length > SETTINGS_MAX_BYTES) return refuse(tooLarge(bytes.length));
  let text: string;
  try {
    text = new TextDecoder('utf-8', { fatal: true }).decode(bytes);
  } catch {
    return refuse('It is not a LOSAT Web settings file: it is not UTF-8 text.');
  }
  let document: unknown;
  try {
    document = JSON.parse(text);
  } catch {
    return refuse('It is not a LOSAT Web settings file: it is not JSON.');
  }
  if (typeof document !== 'object' || document === null || Array.isArray(document)) {
    return refuse('It is not a LOSAT Web settings file: it is not a JSON object.');
  }
  const fields = document as Record<string, unknown>;
  if (fields.format !== SETTINGS_FORMAT) {
    return refuse(`It is not a LOSAT Web settings file: its "format" is ${shown(fields.format)}, not "${SETTINGS_FORMAT}".`);
  }
  const schema = fields.schema;
  if (typeof schema !== 'number' || !Number.isSafeInteger(schema) || schema < 1) {
    return refuse(`"schema" must be a whole number from 1 (it is ${shown(schema)}).`);
  }
  if (schema > SETTINGS_SCHEMA) return refuse(`A newer LOSAT Web saved it: its "schema" is ${schema}, and this one reads ${SETTINGS_SCHEMA}.`);
  const unknown = Object.keys(fields).find((key) => !FIELDS.includes(key));
  if (unknown !== undefined) return refuse(`It has a field that a settings file does not have: ${shown(unknown)}.`);
  if (fields.note !== undefined && typeof fields.note !== 'string') return refuse(`"note" must be a text (it is ${shown(fields.note)}).`);
  const programs = Object.keys(PROGRAM_INPUTS) as ProgramId[];
  const program = programs.find((id) => id === fields.program);
  if (program === undefined) return refuse(`"program" must be one of ${programs.join(', ')} (it is ${shown(fields.program)}).`);
  const options = fields.options;
  if (!Array.isArray(options)) return refuse(`"options" must be a list of texts (it is ${shown(options)}).`);
  if (options.length > SETTINGS_MAX_OPTIONS) {
    return refuse(`"options" has ${options.length} entries; a settings file has at most ${SETTINGS_MAX_OPTIONS}.`);
  }
  for (const [i, word] of (options as readonly unknown[]).entries()) {
    const where = `"options" entry ${i + 1}`;
    if (typeof word !== 'string') return refuse(`${where} must be a text (it is ${shown(word)}).`);
    if (word.length > SETTINGS_MAX_OPTION_CHARS) {
      return refuse(`${where} has ${word.length} characters; an entry has at most ${SETTINGS_MAX_OPTION_CHARS}.`);
    }
    // The engine reads an argv as one text whose words NUL separates: a word with one would be several.
    if (word.includes('\0')) return refuse(`${where} has a NUL character.`);
  }
  const threads = fields.threads;
  if (threads !== 'auto' && !(typeof threads === 'number' && Number.isInteger(threads) && threads >= 1 && threads <= MAX_THREADS)) {
    return refuse(`"threads" must be "auto" or a whole number from 1 to ${MAX_THREADS} (it is ${shown(threads)}).`);
  }
  return { ok: true, settings: { program, options: Object.freeze([...(options as string[])]), threads } };
}

/** The refusal of a file above the limit, which is not read. */
export function tooLarge(size: number): string {
  return `It has ${size} bytes; a settings file has at most ${SETTINGS_MAX_BYTES} (1 MiB).`;
}

/** One option of an argv: its flag, its value (`true` for a flag alone), and its words (`-flag value`, or `-flag=value`). */
export interface ArgvOption {
  readonly flag: string;
  readonly value: string | true;
  readonly words: readonly string[];
}

/**
 * The options of an argv's words, in order, by the engine's grammar: `takesValue(flag)` says whether the flag takes a value (so
 * `-penalty -3` is one option), and is undefined for a flag that it does not know, which then takes the next word unless that
 * word looks like an option. A word that is no option (a value without a flag, a flag without its value at the end) stands
 * alone, with the flag ''.
 */
export function readOptions(words: readonly string[], takesValue: (flag: string) => boolean | undefined): readonly ArgvOption[] {
  const options: ArgvOption[] = [];
  for (let i = 0; i < words.length; i++) {
    const word = words[i]!;
    const equals = word.indexOf('=');
    const next = words[i + 1];
    if (!looksLikeOption(word)) options.push({ flag: '', value: true, words: [word] });
    else if (equals > 0) options.push({ flag: word.slice(0, equals), value: word.slice(equals + 1), words: [word] });
    else if (!(takesValue(word) ?? (next !== undefined && !looksLikeOption(next)))) options.push({ flag: word, value: true, words: [word] });
    else if (next === undefined) options.push({ flag: '', value: true, words: [word] });
    else {
      options.push({ flag: word, value: next, words: [word, next] });
      i++;
    }
  }
  return options;
}

/** A word that starts like an option name (`-word_size`); a negative number (`-3`) does not. */
function looksLikeOption(word: string): boolean {
  return /^-[A-Za-z_]/.test(word);
}

/** A value of a file that the user opens as a message shows it: JSON, cut as `cutText` does. */
export function shown(value: unknown): string {
  if (value === undefined) return 'missing';
  // JSON.parse makes a number too large for a double Infinity, which JSON.stringify would write as null.
  return cutText(typeof value === 'number' ? String(value) : (JSON.stringify(value) ?? String(value)));
}

/** A text from a settings file as a message shows it: its first few dozen characters. */
export function cutText(text: string): string {
  return text.length > 60 ? `${text.slice(0, 57)}...` : text;
}
