import { describe, expect, it } from 'vitest';
import { recordKeys, recordMismatch } from 'losat/domain';
import {
  excludedIndicesFor,
  forEachIncluded,
  normalizeExclusion,
  recordExclusionKey,
  recordName,
  recordTableOf,
  tableRecord,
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
    records: recordTableOf([record(0, 'a'), record(1, 'b'), record(2, 'c')]),
    excluded: [1],
  };

  it('lists the included records in the original order', () => {
    const ids: string[] = [];
    forEachIncluded(revision.records, revision.excluded, (i) => ids.push(tableRecord(revision.records, i).id));
    expect(ids).toEqual(['a', 'c']);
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
    const at = (index: number, id: string, header_offset: number): DatasetRecord => ({ ...record(index, id), header_offset });
    const dup1 = at(0, 'dup', 0);
    const dup2 = at(1, 'dup', 20);
    const untitled1 = at(2, '', 40);
    const untitled2 = at(3, '', 55);
    const excludedKeys = new Set([recordExclusionKey(dup1), recordExclusionKey(untitled2)]);
    expect(excludedIndicesFor(recordTableOf([dup1, dup2, untitled1, untitled2]), excludedKeys)).toEqual([0, 3]);
    // A new record parsed between dup1 and dup2 enters as included while dup1 and untitled2 stay excluded.
    const nextReader = recordTableOf([
      at(0, 'dup', 0),
      at(1, 'newly-parsed', 10),
      at(2, 'dup', 20),
      at(3, '', 40),
      at(4, '', 55),
    ]);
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
});

describe('record tables at register', () => {
  const q1 = { id: 'q1', length: 8 };
  const q2 = { id: 'q2', length: 4 };
  const table = recordKeys([q1, q2]);

  it('agrees when every ID and length is the same', () => {
    expect(recordMismatch(table, recordKeys([q1, q2]))).toBeUndefined();
  });

  it('names the first record that differs', () => {
    expect(recordMismatch(table, recordKeys([q1, { id: 'q2', length: 5 }]))).toBe(
      'record 2 is "q2" (length 4) in the record table, but the engine read "q2" (length 5)',
    );
    expect(recordMismatch(table, recordKeys([{ id: 'x', length: 8 }, q2]))).toContain('record 1 is "q1"');
  });

  it('reports a different number of records', () => {
    expect(recordMismatch(table, recordKeys([q1]))).toBe('the record table has 2 records, but the engine read 1');
  });
});
