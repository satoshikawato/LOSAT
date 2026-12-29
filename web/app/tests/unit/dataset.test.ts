import { afterEach, describe, expect, it, vi } from 'vitest';
import { recordId, recordIds, recordKeys, recordMismatch } from 'losat/domain';
import {
  duplicateMarks,
  excludedIndicesFor,
  foundQueries,
  forEachIncluded,
  includedIndex,
  includedLetters,
  includedOfKind,
  normalizeExclusion,
  queriesWithText,
  recordExclusionKey,
  recordName,
  recordsWithText,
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

  // The offsets of a table rise, but the binary search must not lose a record of an offset that another has too.
  it('maps an excluded key to every record of its offset and ID, and to no other record of that offset', () => {
    const at = (index: number, id: string, header_offset: number): DatasetRecord => ({ ...record(index, id), header_offset });
    const table = recordTableOf([at(0, 'a', 0), at(1, 'x', 10), at(2, 'y', 10), at(3, 'x', 10), at(4, 'x', 20)]);
    const key = (id: string, header_offset: number) => recordExclusionKey({ id, header_offset });
    expect(excludedIndicesFor(table, new Set([key('x', 10)]))).toEqual([1, 3]);
    expect(excludedIndicesFor(table, new Set([key('y', 10)]))).toEqual([2]);
    // Ascending whatever the order of the keys; a key of no record finds none.
    expect(excludedIndicesFor(table, new Set([key('x', 20), key('x', 10), key('a', 0), key('a', 5), key('x', 30)]))).toEqual([0, 1, 3, 4]);
  });

  it('gives the index of the n-th included record, and none past the last', () => {
    const list = (count: number, excluded: number[]) => Array.from({ length: count + 2 }, (_, n) => includedIndex({ count }, excluded, n));
    expect(list(3, [])).toEqual([0, 1, 2, undefined, undefined]);
    expect(list(6, [0, 1, 3])).toEqual([2, 4, 5, undefined, undefined, undefined, undefined, undefined]);
    expect(list(3, [2])).toEqual([0, 1, undefined, undefined, undefined]);
    expect(list(2, [0, 1])).toEqual([undefined, undefined, undefined, undefined]);
    expect(includedIndex({ count: 3 }, [], -1)).toBeUndefined();
    expect(includedIndex({ count: 3 }, [], 0.5)).toBeUndefined();
  });
});

describe('the letters and kinds of the included records', () => {
  const kinds = ['nucleotide', 'protein', undefined, 'protein', 'nucleotide'] as const;
  const table = recordTableOf(
    kinds.map((kind, i): DatasetRecord => {
      const { kind: _, ...row } = record(i, `r${i}`);
      void _;
      return { ...row, length: 10 ** i, ...(kind === undefined ? {} : { kind }) };
    }),
  );

  it('counts no letters and no kind of a record that is left out', () => {
    const counts = (excluded: readonly number[]) => [
      includedLetters(table, excluded),
      includedOfKind(table, excluded, 'nucleotide'),
      includedOfKind(table, excluded, 'protein'),
    ];
    expect(counts([])).toEqual([11111, 2, 2]);
    expect(counts([0])).toEqual([11110, 1, 2]);
    expect(counts([1, 4])).toEqual([1101, 1, 1]);
    expect(counts([1, 2, 3])).toEqual([10001, 2, 0]);
    expect(counts([0, 1, 2, 3, 4])).toEqual([0, 0, 0]);
  });
});

describe('duplicateMarks', () => {
  afterEach(() => {
    vi.restoreAllMocks();
  });

  const marks = (...ids: string[]) => Array.from(duplicateMarks(recordTableOf(ids.map((id, i) => record(i, id)))));

  it('marks every record of an ID that another has, an empty ID as any other', () => {
    expect(marks('a', 'b', 'a', '', 'c', '', 'a')).toEqual([1, 0, 1, 1, 0, 1, 1]);
    expect(marks('', 'a')).toEqual([0, 0]);
  });

  // The 32-bit FNV-1a hashes of these two words are equal.
  it('tells apart two IDs of the same hash', () => {
    expect(marks('costarring', 'liquid')).toEqual([0, 0]);
    expect(marks('costarring', 'liquid', 'liquid')).toEqual([0, 1, 1]);
    expect(marks('costarring', 'liquid', 'x', 'costarring')).toEqual([1, 0, 0, 1]);
  });

  it('marks IDs whose bytes differ and whose text is the same', () => {
    // Bytes 0xff and 0xfe are no UTF-8: each reads as U+FFFD, as the third ID's own bytes do.
    const idBytes = new Uint8Array([0xff, 0x0a, 0xfe, 0x0a, 0xef, 0xbf, 0xbd, 0x0a, 0x61, 0x0a]);
    const table = { ...recordTableOf(['1', '2', '3', '4'].map((id, i) => record(i, id))), idBytes, idEnds: new Float64Array([1, 3, 7, 9]) };
    expect(Array.from({ length: 4 }, (_, i) => recordId(table, i))).toEqual(['\ufffd', '\ufffd', '\ufffd', 'a']);
    expect(Array.from(duplicateMarks(table))).toEqual([1, 1, 1, 0]);
  });
});

describe('duplicateMarks of a large table', () => {
  // Review 2 of WPUB-DB-READ (2026-12-26): every record that shared a slot was compared, and unequal IDs were decoded for it, two
  // strings for each record of the input.
  it('decodes no ID to tell apart ASCII IDs that share a slot, and none to find those of the same bytes', () => {
    const ids = Array.from({ length: 3000 }, (_, i) => `SRR12345678.${i + 1}`);
    const table = recordTableOf([...ids, ids[7]!].map((id, i) => record(i, id)));
    const decode = vi.spyOn(TextDecoder.prototype, 'decode');
    const marks = duplicateMarks(table);
    const decodes = decode.mock.calls.length;
    decode.mockRestore();
    expect(decodes).toBe(0);
    expect(Array.from(marks).flatMap((mark, i) => (mark === 1 ? [i] : []))).toEqual([7, 3000]);
  });
});

describe('recordsWithText', () => {
  /** The filter as it reads: each ID in lower case by itself. */
  const byId = (ids: readonly string[], text: string) => ids.flatMap((id, i) => (id.toLowerCase().includes(text) ? [i] : []));

  it('finds the records whose own ID in lower case holds the text', () => {
    // 'ab' and 'cd' stand side by side and make 'abcd' only together. A final sigma, and an I with a dot that lower case makes
    // two characters; a text of a byte order mark.
    const ids = ['ab', 'cd', 'xABCDx', '', 'ΟΔΟΣ', 'ΣΟΦΟΣ', 'İZMİR', 'Ünïcode', 'abab', '\ufeffab', '配列1', '😀z', 'ab'];
    const keys = recordIds(ids);
    for (const text of ['abcd', 'bc', 'ab', 'b', 'ς', 'σ', 'οσ', 'ος', 'i̇', 'i', 'ünï', '\ufeff', '列', '😀', 'zz', 'b\nc', '\n', '']) {
      expect(Array.from(recordsWithText(keys, text)), JSON.stringify(text)).toEqual(byId(ids, text));
    }
    expect(Array.from(recordsWithText(keys, 'abcd'))).toEqual([2]);
    expect(Array.from(recordsWithText(recordIds([]), 'a'))).toEqual([]);
  });

  it('finds them past the block that it decodes at a time', () => {
    // About 2.4 MB of IDs, more than two blocks of 1 MiB; more matches than the first room for them.
    const ids = Array.from({ length: 6000 }, (_, i) => `${i % 3 === 0 ? 'ΣHit' : 'read'}${'x'.repeat(390)}é${i}`);
    const keys = recordIds(ids);
    for (const text of ['σhit', 'é5999', 'é1', 'x']) expect(Array.from(recordsWithText(keys, text)), text).toEqual(byId(ids, text));
  });
});

describe('queriesWithText', () => {
  it('finds the queries whose name in the results holds the text: the shown ID, else the own one, else the number', () => {
    const own = ['ab', '', 'CD', 'ΟΔΟΣ', 'query_1x', '', 'ab'];
    // IDs shown for no record, for some, for all of them, and for more than there are; an empty one is shown as it is.
    const shownIds = ['X1', 'ab', '', 'Σab', 'Query_9', 'x6', 'x7', 'ab8'];
    for (const count of [undefined, 0, 1, 3, 7, 8]) {
      const shown = count === undefined ? undefined : { query: recordIds(shownIds.slice(0, count)), subject: recordIds(['ab']) };
      for (const text of ['ab', 'x', 'query', 'query_2', 'query_6', '_1', 'cd', 'οσ', 'ς', 'zz', '']) {
        const byName = own.map((id, i) => (recordName(id, 'query', i, shown).toLowerCase().includes(text) ? 1 : 0));
        expect(Array.from(queriesWithText(recordIds(own), text, shown)), `${count} shown, ${text}`).toEqual(byName);
      }
    }
    expect(Array.from(queriesWithText(recordIds(own), 'query_2'))).toEqual([0, 1, 0, 0, 0, 0, 0]);
    expect(Array.from(queriesWithText(recordIds([]), 'a'))).toEqual([]);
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
    const shown = { query: recordIds(['AB000001.1']), subject: recordIds(['s1', 'NP_000006.1']) };
    expect(recordName('gb|AB000001.1|', 'query', 0, shown)).toBe('AB000001.1');
    expect(recordName('gi|6|ref|NP_000006.1|', 'subject', 1, shown)).toBe('NP_000006.1');
    expect(recordName('gb|AB000001.1|', 'query', 0)).toBe('gb|AB000001.1|');
  });

  it('finds the query that a subject is shown as by its shown ID and length, and does not choose between several', () => {
    const queries = recordKeys([
      { id: 'q1', length: 100 },
      { id: 'q2', length: 200 },
      { id: 'q2', length: 300 },
      { id: 'q2', length: 300 },
    ]);
    const shown = {
      query: recordIds(['q1', 'q2', 'q2', 'q2']),
      subject: recordIds(['s1', 's2', 's3', 's4', 's5']),
      foundIds: { 1: 'q2', 2: 'q2', 3: 'q9', 4: 'q1' },
      subjectLengths: { 1: 200, 2: 300, 3: 100, 4: 200 },
    };
    expect([0, 1, 2, 3, 4].map(foundQueries(queries, shown))).toEqual([
      undefined, // Not found as a query: its own record.
      1, // One query of this ID and length.
      null, // Two of them.
      null, // No query of this ID.
      null, // The ID, with another length.
    ]);
    // The next question about the run does not go through its queries again.
    expect(foundQueries(queries, shown)).toBe(foundQueries(queries, shown));
    expect(foundQueries(queries, undefined)(0)).toBeUndefined();
    expect(foundQueries(queries, { query: shown.query, subject: shown.subject })(1)).toBeUndefined();
    // The shown ID, not the ID of the record table, which can be another with -parse_deflines.
    expect(foundQueries(recordKeys([{ id: 'gb|A1.1|', length: 9 }]), { query: recordIds(['A1.1']), subject: recordIds(['s1']), foundIds: { 0: 'A1.1' }, subjectLengths: { 0: 9 } })(0)).toBe(0);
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
