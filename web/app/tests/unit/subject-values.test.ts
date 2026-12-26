// The lines of stream 15 by query (domain/subject-values.ts): what the Data worker finds and the screen reads.
import { describe, expect, it } from 'vitest';
import { subjectTable, subjectValues } from '../../src/domain/subject-values';

const line = (q: number, s: number, round?: number, more = {}) => JSON.stringify({ q_idx: q, s_idx: s, ...(round === undefined ? {} : { round }), max_score: 100 * q + s, ...more });
const table = (...lines: string[]) => subjectTable(new TextEncoder().encode(lines.join('\n')));

describe('the values of the subjects by query', () => {
  it('reads the lines of one query, whatever the letters before them', () => {
    const values = table(line(0, 3, undefined, { note: 'é漢' }), line(0, 1), line(2, 1), line(2, 0), '');
    expect(values.blocks.map((block) => block.qIdx)).toEqual([0, 2]);
    expect([...subjectValues(values, 0, 0)].map(([sIdx, value]) => [sIdx, value.max_score])).toEqual([[3, 3], [1, 1]]);
    expect([...subjectValues(values, 2, 0)].map(([sIdx, value]) => [sIdx, value.max_score])).toEqual([[1, 201], [0, 200]]);
    expect(subjectValues(values, 1, 0).size).toBe(0);
  });

  it('keeps the rounds of a query apart, also where their lines do not stand together', () => {
    const values = table(line(0, 0, 1), line(0, 0, 2, { max_score: 7 }), line(0, 5, 1));
    expect([...subjectValues(values, 0, 1).keys()]).toEqual([0, 5]);
    expect(subjectValues(values, 0, 2).get(0)?.max_score).toBe(7);
    expect(subjectValues(values, 0, 0).size).toBe(0);
  });

  it("keeps the pattern occurrences of PHI-BLAST's round apart: a subject has a row in each occurrence's table", () => {
    const values = table(
      line(0, 2, 1, { occurrence: 1, max_score: 3.6 }),
      line(0, 1, 1, { occurrence: 1 }),
      line(0, 2, 1, { occurrence: 2, max_score: 5.8 }),
      line(0, 2, 2, { max_score: 9 }),
    );
    expect(values.blocks.map((block) => [block.round, block.occurrence])).toEqual([[1, 1], [1, 2], [2, 0]]);
    expect([...subjectValues(values, 0, 1, 1)].map(([sIdx, value]) => [sIdx, value.max_score])).toEqual([[2, 3.6], [1, 1]]);
    expect([...subjectValues(values, 0, 1, 2)].map(([sIdx, value]) => [sIdx, value.max_score])).toEqual([[2, 5.8]]);
    // The round itself has no table of its own: its rows are its occurrences'.
    expect(subjectValues(values, 0, 1).size).toBe(0);
    expect(subjectValues(values, 0, 2).get(2)?.max_score).toBe(9);
  });

  it('reads an empty stream, and a last line without a newline', () => {
    expect(subjectTable(new Uint8Array())).toEqual({ bytes: new Uint8Array(), blocks: [] });
    expect(subjectValues(table(line(0, 0)), 0, 0).size).toBe(1);
  });
});
