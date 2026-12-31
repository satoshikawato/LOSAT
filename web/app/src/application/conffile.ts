// The files that a search reads by an option of "Additional options": the registry file of `-conffile` (line RG item
// E1w-3b) and the search strategy file of `-import_search_strategy` (REQ-15). Here are the names under which the argv
// reads them (one rule for the form, the draft and the runs) and the sentence for a chosen file that can no longer be read.
import type { StartInfo } from 'losat/ports';
import { failureText } from 'losat/domain';
import { optionValue, splitOptions } from '../domain/argv';

export const CONFFILE_FLAG = '-conffile';
export const STRATEGY_FLAG = '-import_search_strategy';

/**
 * The name of the registry file that the argv's `-conffile` gives, as the engine's start read it: the
 * form asks for a file under it, and the validation and the runs read the one chosen. Undefined without
 * `-conffile`, and for an empty name (`-conffile=`), which names no file that the engine can hold: the
 * engine's message then stands.
 */
export function registryName(start: StartInfo | undefined): string | undefined {
  return start?.conffile || undefined;
}

/**
 * The name of the search strategy file that the words' `-import_search_strategy` gives (the engine reads the option
 * itself; its *start* does not say the name). Undefined without the option, and for an empty name and `-` (the command
 * line's standard input), which name no file that the engine can hold: its message then stands.
 */
export function strategyName(words: readonly string[]): string | undefined {
  const name = optionValue(words, STRATEGY_FLAG);
  return name === undefined || name === '' || name === '-' ? undefined : name;
}

/** The same name in the text of "Additional options"; undefined also where its words cannot be read (an unclosed quote). */
export const strategyNameOf = (extra: string): string | undefined => nameIn(extra, strategyName);

/** The name that the text of "Additional options" gives the file of `-conffile`, before the engine's start has read it (`registryName`). */
export const conffileNameOf = (extra: string): string | undefined => nameIn(extra, (words) => optionValue(words, CONFFILE_FLAG));

function nameIn(extra: string, of: (words: readonly string[]) => string | undefined): string | undefined {
  try {
    return of(splitOptions(extra));
  } catch {
    return undefined;
  }
}

/**
 * Why the file chosen for an option (`-conffile NAME`, `-import_search_strategy NAME`) cannot be given to the engine: it
 * could not be read (a browser refuses a file from the disk that changed, or went, after it was chosen), with the
 * browser's reason, and what to do.
 */
export function unreadableFile(flag: string, name: string, fileName: string, error: unknown): string {
  const reason = (failureText(error).message).trim().replace(/\.$/, '');
  return `The file chosen for ${flag} ${name} (${fileName}) could not be read: ${reason}. Choose it again.`;
}
