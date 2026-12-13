// The mark of a run with the defaults (WA-RS-03): in the engine build, a run of every mode and
// task with its default options is Supported, with one thread and with Auto. The defaults'
// option set has NCBI's records in outfmt 0, 6 and 7 (build/verification.ts; the def7.* rows of
// LOSAT/tests/outfmt0_manifest.tsv), and V-BR ran each program at every thread count that Auto
// can choose (engine.spec.ts). Auto reads the processors from navigator.hardwareConcurrency in
// the page (web/packages/losat/src/infra/engine-worker/gateway.ts), which the tests set, so that its count is the same
// on every machine: 6 of 12 processors below 1 MB of input, 32 of 64 from 1 MB.
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { chooseRun, fasta, openFiles, openSearch, program, submit, task, waitStatus } from './support/search';

test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine build marks every run "Development build"');
// Engine searches are slower in Firefox and WebKit than in Chromium (results.spec.ts).
test.setTimeout(600_000);

/** Opens the search form in a page whose navigator reports `processors` logical processors. */
async function openWithProcessors(page: Page, processors: number): Promise<void> {
  await page.addInitScript((n) => Object.defineProperty(Navigator.prototype, 'hardwareConcurrency', { get: () => n }), processors);
  await openSearch(page);
}

interface Mode {
  readonly id: 'blastn' | 'blastp' | 'blastx' | 'tblastn' | 'tblastx';
  /** The tasks of its Task Selection, the default first (none for TBLASTX). */
  readonly tasks: readonly string[];
  /** Files of LOSAT/tests/fasta; together more than 20,000 bytes and less than 1 MB (Auto: half of the processors, at most 8). */
  readonly query: string;
  readonly subject: readonly string[];
}

const MODES: readonly Mode[] = [
  { id: 'blastn', tasks: ['megablast', 'dc-megablast', 'blastn', 'blastn-short', 'rmblastn'], query: 'outfmt0/multi_query.fasta', subject: ['LC738870.fasta'] },
  { id: 'blastp', tasks: ['blastp', 'blastp-fast'], query: 'outfmt0/e2e_protein_query.faa', subject: ['HtNMV.faa'] },
  { id: 'blastx', tasks: ['blastx', 'blastx-fast'], query: 'outfmt0/pd_sub_q.fna', subject: ['HtNMV.faa'] },
  { id: 'tblastn', tasks: ['tblastn', 'tblastn-fast'], query: 'outfmt0/e2e_protein_query.faa', subject: ['LC738870.fasta'] },
  { id: 'tblastx', tasks: [], query: 'outfmt0/multi_query.fasta', subject: ['LC738870.fasta'] },
];

/**
 * Runs the search as the form is, and returns the run's support level (the Mode row's data-level, there once the run is
 * read), whether any support badge showed, its text/title, and the runtime path/threads.
 */
async function runAndMark(page: Page, run: number): Promise<{ level: string; mark: string; why: string; engine: string }> {
  await submit(page);
  await waitStatus(page, run, 'completed');
  await chooseRun(page, run);
  const mode = page.getByTestId('results-mode');
  await expect(mode).toHaveAttribute('data-level', /^(certified|outside|development)$/);
  const level = (await mode.getAttribute('data-level')) ?? '';
  const badge = page.getByTestId('results-summary').getByTestId('verification-badge');
  const shown = (await badge.count()) > 0;
  const mark = shown ? ((await badge.textContent()) ?? '').trim() : '';
  const why = shown ? ((await badge.getAttribute('title')) ?? '') : '';
  await page.getByTestId('results-view-details').click();
  const record = page.getByTestId('run-record');
  const path = (await record.getAttribute('data-path')) ?? '';
  const threads = (await record.getAttribute('data-threads')) ?? '';
  const engine = `${path}, ${threads} ${threads === '1' ? 'thread' : 'threads'}`;
  await page.getByTestId('tab-search').click();
  return { level, mark, why, engine };
}

for (const mode of MODES) {
  test(`${mode.id}: a run with the defaults of each task is supported (no badge) with 1 thread and with Auto`, async ({ page }) => {
    await openWithProcessors(page, 12);
    await program(page, mode.id);
    await openFiles(page, 'query', [{ name: mode.query.split('/').at(-1)!, text: fasta(mode.query) }]);
    await openFiles(page, 'subject', mode.subject.map((path) => ({ name: path, text: fasta(path) })));
    let run = 0;
    for (const value of mode.tasks.length > 0 ? mode.tasks : [undefined]) {
      if (value !== undefined) await task(page, value);
      for (const threads of ['1', 'auto']) {
        await page.getByTestId('threads').selectOption(threads);
        const { level, mark, why, engine } = await runAndMark(page, ++run);
        const name = `${mode.id}${value === undefined ? '' : ` -task ${value}`}, Threads ${threads} (${engine})`;
        expect(level, `${name}: ${why}`).toBe('certified');
        expect(mark, `${name}: ${why}`).toBe('');
        expect(engine, name).toBe(threads === '1' ? 'serial, 1 thread' : 'threaded, 6 threads');
        test.info().annotations.push({ type: 'mark', description: `${name}: supported (no badge)` });
      }
    }
  });
}

test('blastn: Auto with an input of 1 MB or more on 64 processors (32 threads) is supported (no badge)', async ({ page }) => {
  // Four genomes of about 300 kB: Auto's larger limit (AUTO_MANY_THREADS_FROM_BYTES, AUTO_MAX_THREADS).
  await openWithProcessors(page, 64);
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: 'multi_query.fasta', text: fasta('outfmt0/multi_query.fasta') }]);
  const genomes = ['LC738868.fasta', 'LC738869.fasta', 'LC738870.fasta', 'LC738871.fasta'];
  await openFiles(page, 'subject', genomes.map((path) => ({ name: path, text: fasta(path) })));
  await page.getByTestId('threads').selectOption('auto');
  const { level, mark, why, engine } = await runAndMark(page, 1);
  expect(engine).toBe('threaded, 32 threads');
  expect(level, `${engine}: ${why}`).toBe('certified');
  expect(mark, `${engine}: ${why}`).toBe('');
  test.info().annotations.push({ type: 'mark', description: `blastn, 4 genomes, Threads auto (${engine}): supported (no badge)` });
});
