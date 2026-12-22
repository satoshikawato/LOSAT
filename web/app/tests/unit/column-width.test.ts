// What the results tables measure to make a column as wide as its texts (src/ui/column-width.ts).
import { describe, expect, it } from 'vitest';
import { digitShape, headerPieces, widestTexts } from '../../src/ui/column-width';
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

  it('keeps one text of each key, so that a text of another key is not left out by the limit', () => {
    // A text that comes again is measured once.
    expect(widestTexts(['1100', '1100', '999', '1100', '999'], same)).toEqual(['1100', '999']);
    // Bit scores sorted ascending: 70 texts of the shape 00.0 come before "1234", which a limit on
    // texts of one count of letters alone leaves out.
    const scores = [...Array.from({ length: 70 }, (_, i) => `${10 + i}.5`), '1234', '12345'];
    expect(widestTexts(scores, same).includes('1234')).toBe(false);
    expect(widestTexts(scores, same, 64, 4, digitShape)).toEqual(['12345', '10.5', '1234']);
    // Frames and E values of one count of letters and other shapes are each kept.
    expect(widestTexts(['+1/+1', '+2/+3', '-1/-1', '-3/+2', '+3/-1'], same, 64, 4, digitShape)).toEqual(['+1/+1', '-1/-1', '-3/+2', '+3/-1']);
    expect(widestTexts(['0.012', '0.999', '1e-50', '2e-44'], same, 64, 4, digitShape)).toEqual(['0.012', '1e-50']);
  });

  it('applies the limit to the texts of distinct keys', () => {
    const shapes = Array.from({ length: 100 }, (_, i) => `${'a'.repeat(i % 10)}${'b'.repeat(9 - (i % 10))}`);
    expect(widestTexts(shapes, same)).toEqual(shapes.slice(0, 10));
    expect(widestTexts(['ab', 'ba', 'cd'], same, 2)).toEqual(['ab', 'ba']);
  });
});

describe('digitShape', () => {
  it('writes each digit as 0 and keeps every other letter', () => {
    expect(digitShape('1.02e-129')).toBe('0.00e-000');
    expect(digitShape('1.213e+06')).toBe('0.000e+00');
    expect(digitShape('1000000001–1001234567')).toBe('0000000000–0000000000');
    expect(digitShape('-3/+2')).toBe('-0/+0');
    expect(digitShape('4,641,652')).toBe('0,000,000');
    expect(digitShape('  inf')).toBe('  inf');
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
