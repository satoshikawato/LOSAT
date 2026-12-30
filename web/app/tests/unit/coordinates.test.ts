// The one coordinate module (domain/coordinates.ts, instruction item 1, design §11.3): HSP record
// coordinates (outfmt 6's: 1-based, both ends included, start > end on the minus strand, in the
// record's own letters) to record intervals; flanks and the ends of a record. The strand that the
// coordinates and frames give is read in one place too (hsp-table.ts), which the results' views use.
import { describe, expect, it } from 'vitest';
import {
  clipToRecord,
  covered,
  flanked,
  interval,
  intervalLength,
  intervalText,
  isClipped,
  NO_FLANKS,
  withinRecord,
} from '../../src/domain/coordinates';
import { strandOf, translates } from '../../src/domain/hsp-table';

describe('record intervals and strands of HSP coordinates', () => {
  it('orders the two coordinates, which give the strand', () => {
    expect(interval(10, 50)).toEqual({ from: 10, to: 50 });
    expect(interval(50, 10)).toEqual({ from: 10, to: 50 });
    expect(interval(30, 30)).toEqual({ from: 30, to: 30 });
    expect(strandOf(10, 50, null, 'nucleotide')).toBe('plus');
    expect(strandOf(50, 10, null, 'nucleotide')).toBe('minus');
    // A one-letter BLASTN HSP: the record does not give its strand.
    expect(strandOf(30, 30, null, 'nucleotide')).toBe('unknown');
    expect(intervalLength({ from: 10, to: 50 })).toBe(41);
    expect(intervalText({ from: 10, to: 50 })).toBe('10-50');
  });

  it('the coordinates say the strand of a translated sequence too, and its frame only where start = end; a protein has the one', () => {
    // TBLASTN: subject frame -2 on nucleotides 908 down to 801 (36 codons). BLASTX: query frames -3 and 1. TBLASTX: 3 and -1.
    expect(interval(908, 801)).toEqual({ from: 801, to: 908 });
    expect(strandOf(908, 801, -2, 'nucleotide')).toBe('minus');
    expect(strandOf(300, 181, -3, 'nucleotide')).toBe('minus');
    expect(strandOf(4, 63, 1, 'nucleotide')).toBe('plus');
    expect(strandOf(12, 101, 3, 'nucleotide')).toBe('plus');
    expect(strandOf(400, 311, -1, 'nucleotide')).toBe('minus');
    expect(strandOf(5, 40, null, 'protein')).toBe('plus');
    expect(strandOf(9, 9, -1, 'nucleotide')).toBe('minus');
    expect(strandOf(9, 9, 2, 'nucleotide')).toBe('plus');
    expect(strandOf(9, 9, 0, 'nucleotide')).toBe('unknown');
    expect(strandOf(9, 9, undefined, 'protein')).toBe('plus');
  });

  it('knows which sequences a program translates', () => {
    expect(translates('blastn', 'nucleotide')).toBe(false);
    expect(translates('blastp', 'protein')).toBe(false);
    expect(translates('tblastn', 'nucleotide')).toBe(true);
    expect(translates('tblastn', 'protein')).toBe(false);
    expect(translates('tblastx', 'nucleotide')).toBe(true);
    expect(translates('blastx', 'nucleotide')).toBe(true);
    expect(translates('psiblast', 'protein')).toBe(false);
  });
});

describe('flanks and the ends of a record', () => {
  it('adds left and right flanks on the record axis whatever the strand', () => {
    const minus = interval(500, 401);
    expect(flanked(minus, { left: 10, right: 30 }, 1000)).toEqual({
      requested: { from: 391, to: 530 },
      actual: { from: 391, to: 530 },
      clippedLeft: false,
      clippedRight: false,
    });
    expect(flanked(minus, NO_FLANKS, 1000).actual).toEqual({ from: 401, to: 500 });
  });

  it('cuts at both ends and keeps the requested interval', () => {
    const clipped = flanked({ from: 5, to: 95 }, { left: 20, right: 20 }, 100);
    expect(clipped).toEqual({ requested: { from: -15, to: 115 }, actual: { from: 1, to: 100 }, clippedLeft: true, clippedRight: true });
    expect(clipToRecord({ from: 1, to: 100 }, 100)).toMatchObject({ clippedLeft: false, clippedRight: false });
    expect(isClipped(clipped)).toBe(true);
    expect(isClipped(clipToRecord({ from: 1, to: 100 }, 100))).toBe(false);
    expect(clipToRecord({ from: 0, to: 3 }, 100)).toMatchObject({ actual: { from: 1, to: 3 }, clippedLeft: true, clippedRight: false });
  });

  it('refuses intervals outside the record, negative or fractional flanks', () => {
    expect(() => clipToRecord({ from: 101, to: 120 }, 100)).toThrow(/outside the record/);
    expect(() => clipToRecord({ from: -5, to: 0 }, 100)).toThrow(/outside the record/);
    expect(() => clipToRecord({ from: 5, to: 4 }, 100)).toThrow(/not an interval/);
    expect(() => clipToRecord({ from: 1, to: 1 }, 0)).toThrow(RangeError);
    expect(() => flanked({ from: 5, to: 9 }, { left: -1, right: 0 }, 100)).toThrow(/left flank/);
    expect(() => flanked({ from: 5, to: 9 }, { left: 0, right: 1.5 }, 100)).toThrow(/right flank/);
  });

  it('gives the positions that intervals cover once, in ascending order', () => {
    expect(covered([{ from: 40, to: 60 }, { from: 10, to: 20 }, { from: 50, to: 55 }, { from: 21, to: 25 }])).toEqual([
      { from: 10, to: 25 },
      { from: 40, to: 60 },
    ]);
    expect(covered([])).toEqual([]);
  });

  it('checks that an interval lies in its record', () => {
    expect(withinRecord({ from: 1, to: 100 }, 100)).toBe(true);
    expect(withinRecord({ from: 0, to: 10 }, 100)).toBe(false);
    expect(withinRecord({ from: 90, to: 101 }, 100)).toBe(false);
    expect(withinRecord({ from: 5, to: 4 }, 100)).toBe(false);
    expect(withinRecord({ from: 1.5, to: 4 }, 100)).toBe(false);
  });
});
