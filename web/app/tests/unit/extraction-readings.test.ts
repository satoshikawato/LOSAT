// The FASTA files of the hits of real searches (support/extraction-check.ts) whose letters come from one reading of a whole
// input: files with other line ends, joined into one -subject, where NCBI's line reader reads a line by what came before it
// (`recordReadings`, losat/domain). The expected letters are the test's own (support/fasta-writer.ts).
// It needs LOSAT_WEB_REACTORS.
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { findReactors } from '../../build/reactors';
import type { SequenceInput } from '../../src/application/coordinator';
import { checkExtraction, searched, type EngineSession } from './support/extraction-check';
import { FastaWriter, randomLetters, seeded, type LineEnd } from './support/fasta-writer';
import { reverseComplement } from './support/genetic-code';
import { engineSession } from './support/node-engine';

const reactors = findReactors();
afterEach(() => vi.restoreAllMocks());

describe.skipIf(reactors === undefined)('the letters of a run from one reading of its input', () => {
  let session: EngineSession;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  /** The subject of a search made of several files, as the page adds them. */
  async function joined(texts: readonly string[]): Promise<SequenceInput> {
    const revisionIds: string[] = [];
    for (const text of texts) {
      const { sourceId } = await session.data.addSource(new File([text], 'part.fa'));
      revisionIds.push((await session.data.indexSource(sourceId, { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false })).revisionId);
    }
    return { dataset: { revisionIds, from: texts.map(() => ({ name: 'part.fa', records: 1, leftOut: [], leftOutCount: 0 })) } };
  }

  // A comment after a lone CR in a file of LF: read alone, the record loses the line before the comment.
  const commented = (text: string) => text.replace(/(>[^\n]*\n[^\n]*\n[^\n]*)\n/g, '$1\r;note\n');

  it.each<readonly [string, readonly LineEnd[], (text: string) => string]>([
    ['CR, then LF', ['\r', '\n'], (text) => text],
    ['LF, then CR', ['\n', '\r'], (text) => text],
    ['CRLF, then CR, then LF', ['\r\n', '\r', '\n'], (text) => text],
    ['CR, then LF with a comment after a lone CR', ['\r', '\n'], commented],
  ])('files of %s: the letters of every record, in one pass by rising position for each file written', async (_, ends, last) => {
    const random = seeded(7);
    const query = randomLetters(random, 900, 'ACGT');
    const letters: string[] = [];
    const texts = ends.map((eol, file) => {
      const writer = new FastaWriter(random, 1);
      for (let i = 0; i < 4; i++) {
        const from = (file * 4 + i) * 70;
        // Later records have longer hits, so the results do not list the records in the input's order.
        const part = query.slice(from, from + 60 + 20 * (i + 2 * file));
        const record = randomLetters(random, 80 * i, 'ACGT') + (i % 2 === 1 ? reverseComplement(part) : part) + randomLetters(random, 200, 'ACGT');
        letters.push(writer.record(`file${file}_${i}`, record, { width: 60, eol }).letters);
      }
      return writer.toString();
    });
    texts.push(last(texts.pop()!));
    const run = await searched(session, { program: 'blastn', query: { text: `>q\n${query}\n` }, subject: await joined(texts), parameters: [] }, { query: [query], subject: letters });
    const open = vi.spyOn(session.data, 'openResidues');
    const seen = await checkExtraction(run);
    const all = letters.map((_, position) => position);
    expect([...seen.records.subject].sort((a, b) => a - b)).toEqual(all);
    expect([...seen.records.subject]).not.toEqual(all);
    expect(seen.strands.subject).toEqual(new Set(['plus', 'minus']));
    // For the queries' four files a reading of the one record, and for the subjects' four one of the whole input.
    const readings = open.mock.calls.map(([, reads]) => reads.map(({ records }) => records.map(({ record }) => record)));
    expect(readings).toEqual([...Array(4).fill([[0]]), ...Array(4).fill([all])]);
  });
});
