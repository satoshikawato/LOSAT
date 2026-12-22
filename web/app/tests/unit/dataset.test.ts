import { describe, expect, it } from 'vitest';
import { recordMismatch } from 'losat/domain';
import {
  excludedIndicesFor,
  foundQueries,
  includedRecords,
  normalizeExclusion,
  recordExclusionKey,
  recordName,
  type DatasetRecord,
  type DatasetRevision,
} from '../../src/domain/dataset';

const record = (index: number, id: string): DatasetRecord => ({
  index,
  id,
  header_offset: index * 10,
  sequence_offset: index * 10 + 3,
  end_offset: index * 10 + 10,
  length: 6,
  kind: 'nucleotide',
});

describe('dataset revisions', () => {
  const revision: DatasetRevision = {
    revisionId: 'r',
    sourceId: 's',
    parser: 1,
    records: [record(0, 'a'), record(1, 'b'), record(2, 'c')],
    excluded: [1],
  };

  it('lists the included records in the original order', () => {
    expect(includedRecords(revision).map((r) => r.id)).toEqual(['a', 'c']);
  });

  it('sorts and deduplicates an exclusion and rejects indices outside the table', () => {
    expect(normalizeExclusion([2, 0, 2], 3)).toEqual([0, 2]);
    expect(() => normalizeExclusion([3], 3)).toThrow(RangeError);
    expect(() => normalizeExclusion([-1], 3)).toThrow(RangeError);
    expect(() => normalizeExclusion([0.5], 3)).toThrow(RangeError);
  });

  // Line WQA's D16 (Owner Q2=B): exclusions match by byte offset and ID so duplicate IDs,
  // untitled records, and newly parsed records under another reader are handled accurately.
  it('maps excluded keys to indices across reader tables without leaking onto duplicate or new records', () => {
    const dup1 = { index: 0, id: 'dup', header_offset: 0 };
    const dup2 = { index: 1, id: 'dup', header_offset: 20 };
    const untitled1 = { index: 2, id: '', header_offset: 40 };
    const untitled2 = { index: 3, id: '', header_offset: 55 };
    const excludedKeys = new Set([recordExclusionKey(dup1), recordExclusionKey(untitled2)]);
    expect(excludedIndicesFor([dup1, dup2, untitled1, untitled2], excludedKeys)).toEqual([0, 3]);
    // A new record parsed between dup1 and dup2 enters as included while dup1 and untitled2 stay excluded.
    const nextReader = [
      { index: 0, id: 'dup', header_offset: 0 },
      { index: 1, id: 'newly-parsed', header_offset: 10 },
      { index: 2, id: 'dup', header_offset: 20 },
      { index: 3, id: '', header_offset: 40 },
      { index: 4, id: '', header_offset: 55 },
    ];
    expect(excludedIndicesFor(nextReader, excludedKeys)).toEqual([0, 4]);
  });
});

describe('record names in the results', () => {
  it("names a record without a title as NCBI's tabular outputs do", () => {
    expect(recordName('q1', 'query', 0)).toBe('q1');
    expect(recordName('', 'query', 0)).toBe('Query_1');
    expect(recordName('', 'subject', 1)).toBe('Subject_2');
  });

  // line WQA's sweep, D7, 2026-11-19: a run of -parse_deflines names its records as its outputs do.
  it('names a record by the ID that the outputs show, where the engine read the ids of the deflines', () => {
    const shown = { query: ['AB000001.1'], subject: ['s1', 'NP_000006.1'] };
    expect(recordName('gb|AB000001.1|', 'query', 0, shown)).toBe('AB000001.1');
    expect(recordName('gi|6|ref|NP_000006.1|', 'subject', 1, shown)).toBe('NP_000006.1');
    expect(recordName('gb|AB000001.1|', 'query', 0)).toBe('gb|AB000001.1|');
  });

  it('finds the query that a subject is shown as by its shown ID and length, and does not choose between several', () => {
    const queries = [
      { id: 'q1', length: 100 },
      { id: 'q2', length: 200 },
      { id: 'q2', length: 300 },
      { id: 'q2', length: 300 },
    ];
    const shown = { query: ['q1', 'q2', 'q2', 'q2'], subject: ['s1', 'q2', 'q2', 'q9', 'q1'], subjectLengths: { 1: 200, 2: 300, 3: 100, 4: 200 } };
    expect(shown.subject.map((_, index) => index).map(foundQueries(queries, shown))).toEqual([
      undefined, // Not found as a query: its own record.
      1, // One query of this ID and length.
      null, // Two of them.
      null, // No query of this ID.
      null, // The ID, with another length.
    ]);
    expect(foundQueries(queries, undefined)(0)).toBeUndefined();
    expect(foundQueries(queries, { query: shown.query, subject: shown.subject })(1)).toBeUndefined();
    // The shown ID, not the ID of the record table, which can be another with -parse_deflines.
    expect(foundQueries([{ id: 'gb|A1.1|', length: 9 }], { query: ['A1.1'], subject: ['A1.1'], subjectLengths: { 0: 9 } })(0)).toBe(0);
  });
});

describe('record tables at register', () => {
  const table = [
    { id: 'q1', length: 8 },
    { id: 'q2', length: 4 },
  ];

  it('agrees when every ID and length is the same', () => {
    expect(recordMismatch(table, [...table])).toBeUndefined();
  });

  it('names the first record that differs', () => {
    expect(recordMismatch(table, [table[0]!, { id: 'q2', length: 5 }])).toBe(
      'record 2 is "q2" (length 4) in the record table, but the engine read "q2" (length 5)',
    );
    expect(recordMismatch(table, [{ id: 'x', length: 8 }, table[1]!])).toContain('record 1 is "q1"');
  });

  it('reports a different number of records', () => {
    expect(recordMismatch(table, table.slice(0, 1))).toBe('the record table has 2 records, but the engine read 1');
  });
});
