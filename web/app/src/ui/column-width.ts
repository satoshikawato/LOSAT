// What the Descriptions measure to make a column as wide as its texts (SubjectTable's
// measureColumns): the texts of a column that can be its widest, and the pieces of a header that
// stay whole.

/**
 * The texts of a column that can be its widest: its longest by their count of letters, down to
 * `slack` letters shorter (a shorter text in wider letters can be wider), the longest first, at most
 * `limit`. One pass over the items; `text` gives an item's text, or undefined for an empty cell.
 */
export function widestTexts<T>(items: Iterable<T>, text: (item: T) => string | undefined, limit = 64, slack = 4): string[] {
  let longest = -1;
  /** byLength[k]: the first `limit` texts of `longest - k` letters. */
  let byLength: string[][] = [];
  for (const item of items) {
    const value = text(item);
    if (value === undefined) continue;
    if (value.length > longest) {
      const longer = Math.min(value.length - longest, slack + 1);
      byLength = [...Array.from({ length: longer }, (): string[] => []), ...byLength].slice(0, slack + 1);
      longest = value.length;
    }
    const kept = byLength[longest - value.length];
    if (kept !== undefined && kept.length < limit) kept.push(value);
  }
  return byLength.flat().slice(0, limit);
}

/**
 * The pieces of a header's label that stay whole: its words, and for a header that sorts, its last
 * word with each sort mark (`marks`) after it, as the header shows them when it is sorted.
 */
export function headerPieces(label: string, marks: readonly string[]): string[] {
  // A line breaks at the spaces that white-space collapses (not at a no-break space).
  const words = label.split(/[ \t\n\r\f]+/).filter((word) => word !== '');
  const last = words.at(-1);
  return last === undefined ? [] : [...words, ...marks.map((mark) => `${last}${mark}`)];
}
