// The card of an input (SourceCard.vue): what it says of the records that runs take.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { SequenceKind } from 'losat/domain';
import type { DraftSource } from '../../src/application/draft';
import { recordTableOf, type DatasetRecord } from '../../src/domain/dataset';
import { htmlShownText } from '../../src/domain/outfmt0-html';
import SourceCard from '../../src/ui/SourceCard.vue';
import { renderHtml } from './support/ssr';

/** The text of a card of a query that holds a record of each of these kinds, the first of 1 letter, the next of 10, of 100 ... */
async function card(program: 'blastn' | 'blastp', kinds: readonly SequenceKind[], excluded: readonly number[]): Promise<string> {
  const records = recordTableOf(
    kinds.map((kind, i): DatasetRecord => ({ index: i, id: `r${i}`, header_offset: 10 * i, sequence_offset: 10 * i + 4, end_offset: 10 * i + 10, length: 10 ** i, kind })),
  );
  const source = {
    key: 'k',
    origin: 'file',
    name: 'q.fa',
    file: new File([], 'q.fa'),
    size: 40,
    head: '>r0',
    status: 'ready',
    excluded,
    base: { revisionId: 'r', sourceId: 's', parser: 1, records, excluded: [] },
    check: { state: 'ok', records: kinds.length - excluded.length },
  } as unknown as DraftSource;
  const role = { mode: 'combined', paste: '', sources: [source] };
  const html = await renderHtml(SourceCard, { draft: {}, state: { program, query: role, subject: role }, role: 'query', source, index: 0, subjectDatabase: {} });
  return htmlShownText(html).replace(/\s+/g, ' ');
}

describe('SourceCard', () => {
  beforeEach(() => {
    vi.stubGlobal('window', { matchMedia: () => ({ matches: false, addEventListener: () => undefined, removeEventListener: () => undefined }) });
  });
  afterEach(() => {
    vi.unstubAllGlobals();
  });

  it('sums the letters of the included records only', async () => {
    const kinds = ['nucleotide', 'nucleotide', 'nucleotide'] as const;
    expect(await card('blastn', kinds, [])).toContain('111 nt');
    expect(await card('blastn', kinds, [1])).toContain('101 nt');
  });

  it("counts the included records that look like the other kind than the program's", async () => {
    const kinds = ['nucleotide', 'protein', 'protein', 'protein', 'nucleotide'] as const;
    expect(await card('blastn', kinds, [1])).toContain('2 records look like protein');
    expect(await card('blastp', kinds, [1])).toContain('2 records look like nucleotide');
    expect(await card('blastp', kinds, [1, 4])).toContain('1 record looks like nucleotide');
    expect(await card('blastn', kinds, [1, 2, 3])).not.toContain('look');
  });
});
