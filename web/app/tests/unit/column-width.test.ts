// What the Descriptions measure to make a column as wide as its texts (src/ui/column-width.ts).
import { describe, expect, it } from 'vitest';
import { headerPieces, widestTexts } from '../../src/ui/column-width';
import { SORT_MARKS } from '../../src/ui/sort-mark';

const same = (text: string) => text;

describe('widestTexts', () => {
  it('measures the longest texts first, also when more than the limit are nearly as long', () => {
    // The row numbers 1 to 1100: the 4-digit ones, not the first 64 numbers (FU2: 4ch cut "1100").
    const orders = Array.from({ length: 1100 }, (_, i) => String(i + 1));
    const measured = widestTexts(orders, same);
    expect(measured).toHaveLength(64);
    expect(measured.every((text) => text.length === 4)).toBe(true);
    expect(measured[0]).toBe('1000');
  });

  it('keeps texts down to `slack` letters shorter, longest first, in the items order within a length', () => {
    expect(widestTexts(['0.0', '2e-50', '1.21e-102', '8e-18', '100', 'abcde', 'abcd'], same)).toEqual(['1.21e-102', '2e-50', '8e-18', 'abcde']);
    expect(widestTexts(['iiiiii', 'WW', 'iiiii', 'WWW'], same, 64, 3)).toEqual(['iiiiii', 'iiiii', 'WWW']);
  });

  it('drops the shorter texts as a longer one comes, and keeps within the limit per length', () => {
    expect(widestTexts(['1', '22', '333', '4444', '55555', '666666', '7777777'], same, 3, 2)).toEqual(['7777777', '666666', '55555']);
    expect(widestTexts(['aa', 'bb', 'cc', 'ddd'], same, 2, 1)).toEqual(['ddd', 'aa']);
  });

  it('skips empty cells, and gives nothing for no texts', () => {
    expect(widestTexts([{ text: undefined }, { text: '99.5' }, { text: undefined }], (item) => item.text)).toEqual(['99.5']);
    expect(widestTexts([], same)).toEqual([]);
  });
});

describe('headerPieces', () => {
  const marks = [SORT_MARKS.ascending, SORT_MARKS.descending];
  it('gives the words of a label and, for a header that sorts, its last word with each mark', () => {
    expect(headerPieces('Max Score', marks)).toEqual(['Max', 'Score', 'Score\u00a0▲', 'Score\u00a0▼']);
    expect(headerPieces('#', marks)).toEqual(['#', '#\u00a0▲', '#\u00a0▼']);
    expect(headerPieces('Subject ID', [])).toEqual(['Subject', 'ID']);
  });

  it('breaks a label only where a line can break', () => {
    expect(headerPieces('  Length (nt)\n', [])).toEqual(['Length', '(nt)']);
    expect(headerPieces('1\u00a0kb', [])).toEqual(['1\u00a0kb']);
    expect(headerPieces('', marks)).toEqual([]);
  });
});
