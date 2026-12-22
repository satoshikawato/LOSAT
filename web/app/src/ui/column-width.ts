// What the results tables measure to make a column as wide as its texts (useColumnWidths, for
// the Descriptions and the HSPs): the texts of a column that can be its widest, and the pieces of a
// header that stay whole.

/** The texts of one letter count that widestTexts keeps, and their keys. */
interface Kept {
  readonly texts: string[];
  readonly keys: Set<string>;
}

/**
 * The texts of a column that can be its widest: its longest by their count of letters, down to
 * `slack` letters shorter (a shorter text in wider letters can be wider), the longest first, at most
 * `limit`; of the texts of one `key` (as wide as each other: by default the same text), the first.
 * One pass over the items; `text` gives an item's text, or undefined for an empty cell.
 */
export function widestTexts<T>(
  items: Iterable<T>,
  text: (item: T) => string | undefined,
  limit = 64,
  slack = 4,
  key: (value: string) => string = (value) => value,
): string[] {
  let longest = -1;
  /** byLength[k]: the first `limit` texts of `longest - k` letters, one of each key, and their keys. */
  let byLength: Kept[] = [];
  const none = (): Kept => ({ texts: [], keys: new Set() });
  for (const item of items) {
    const value = text(item);
    if (value === undefined) continue;
    if (value.length > longest) {
      const longer = Math.min(value.length - longest, slack + 1);
      byLength = [...Array.from({ length: longer }, none), ...byLength].slice(0, slack + 1);
      longest = value.length;
    }
    const kept = byLength[longest - value.length];
    if (kept === undefined || kept.texts.length >= limit) continue;
    const shape = key(value);
    if (kept.keys.has(shape)) continue;
    kept.keys.add(shape);
    kept.texts.push(value);
  }
  return byLength.flatMap((kept) => kept.texts).slice(0, limit);
}

/**
 * A text's digit shape: each digit as 0. In tabular digits ('.num' cells) the texts of one shape are
 * as wide as each other ("1000" and "9999", "1.02e-129" and "9.99e-199"), so one of them is measured.
 */
export function digitShape(value: string): string {
  return value.replace(/[0-9]/g, '0');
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
