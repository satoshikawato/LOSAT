// The FASTA files of the hits of a search with a search strategy file (`-import_search_strategy`) that names another program
// than the form: the inputs are read as the program that searched read them. It needs LOSAT_WEB_REACTORS.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { findReactors } from '../../build/reactors';
import { searchedProgram } from '../../src/domain/run';
import { REPOSITORY } from '../e2e/support/harness-server';
import type { EngineSession } from './support/extraction-check';
import { engineSession } from './support/node-engine';

const CODING =
  'ATGTTTCCTTGTGATGTTGAAAATTGGTGTACTCATTGTGATCAACAAGATATTGATGTTCAATGTTGGGAAATTTGGTGTTGGTGGCCTTGTATTTGTGTTTTTCTGCAATTTGTTGAATGGCTGGTTGGTGAATGGTGGCATAATGAAGTTGATTGGTGTTATCATTCTGTTCAAATG';
const CODED = 'MFPCDVENWCTHCDQQDIDVQCWEIWCWWPCICVFLQFVEWLVGEWWHNEVDWCYHSVQM';
const STRATEGIES = join(REPOSITORY, 'LOSAT/tests/fixtures/strategy/import/ss');

const reactors = findReactors();

describe.skipIf(reactors === undefined)('the FASTA file of a run with a search strategy file of another program', () => {
  let session: EngineSession;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  // The reader of a nucleotide subject gives T for U, and a protein reader keeps all 60 letters, which a nucleotide one does not.
  it.each([
    ['blastx', 'tblastx', CODING.replaceAll('T', 'U'), CODING],
    ['tblastx', 'blastx', CODED, CODED],
  ] as const)('%s form, %s file', async (program, other, written, letters) => {
    const strategy = new File([readFileSync(join(STRATEGIES, `${other}.sub.ss`))], `${other}.sub.ss`);
    const run = await session.search({ program, query: { text: `>q1\n${CODING}\n` }, subject: { text: `>s1 a title\n${written}\n` }, parameters: [], extra: ['-import_search_strategy', 's.ss'], strategy });
    expect(searchedProgram(run)).toBe(other);
    const sources = (await session.sources(run.snapshot.runId)).slice(0, 1);
    const made = await session.files.extract({ form: 'ncbi', sources, fileName: 'x.fa', role: 'subject', region: { kind: 'whole' } });
    expect(made.ok, made.ok ? '' : made.message).toBe(true);
    const [title, ...lines] = new TextDecoder().decode(session.saved.at(-1)!.bytes).trim().split('\n');
    expect([title, lines.join('')]).toEqual(['>s1 a title', letters]);
  }, 60_000);
});
