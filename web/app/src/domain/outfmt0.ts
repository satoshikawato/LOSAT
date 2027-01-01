// Reading the outfmt 0 text that the engine wrote (plan §4.5). Only the subject heading's
// title is cut out for the subject list; the detail shows the heading and the HSP's
// section as written. The text of a run made with -html is htmlShownText's (outfmt0-html.ts),
// a module of its own that the viewer loads only for such a run.

/**
 * The title of a subject heading (the bytes of an HSP's `out0_subject` range): the text
 * after the leading "> " up to the "Length=" line, as NCBI wrapped it. A list cell shows
 * it on one line (HTML white space), so the wrapping needs no change.
 */
export function headingTitle(heading: string): string {
  const end = heading.lastIndexOf('\nLength=');
  const title = end < 0 ? heading : heading.slice(0, end);
  return title.replace(/^>\s?/, '');
}

/**
 * The title of a subject heading on one line, as the record has it: without the line ends of NCBI's wrapping, each after
 * a white space of the title (`s_WrapOutputLine`, showalign.cpp:336-359), and with a space between two definition lines
 * (the second of which begins with one).
 */
export function headingLine(heading: string): string {
  return headingTitle(heading).replace(/([ \t\v\f\r]?)\n(?=([ \t\v\f\r]?))/g, (_, before: string, after: string) => before || (after === '' ? ' ' : ''));
}
