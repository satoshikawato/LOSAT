// The title in a subject heading of the outfmt 0 text: what the tests compare the engine's title with.

/**
 * The title of a subject heading (the bytes of an HSP's `out0_subject` range): the text
 * after the leading "> " up to the "Length=" line, as NCBI wrapped it.
 */
export function headingTitle(heading: string): string {
  const end = heading.lastIndexOf('\nLength=');
  const title = end < 0 ? heading : heading.slice(0, end);
  return title.replace(/^>\s?/, '');
}
