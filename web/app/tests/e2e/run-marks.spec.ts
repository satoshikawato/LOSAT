// What the results say of a run besides its outputs (plan DW-59): nothing on whether its options are supported, whatever
// the program, the options, the database or the tool; the approved difference from NCBI BLAST+ of a local subject's
// genetic code, in Run details; "Development build" in a build without the engine modules.
// The runs with the defaults of every mode and task are searched with one thread and with Auto, whose count reads the
// processors from navigator.hardwareConcurrency in the page (web/packages/losat/src/infra/engine-worker/gateway.ts),
// which the tests set, so that it is the same on every machine: 6 of 12 processors below 1 MB of input, 32 of 64 from 1 MB.
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { expectRunMarks } from './support/marks';
import { checked, chooseRun, described, fasta, openFiles, openParameters, openSearch, openToolTab, paste, pickRun, program, submit, task, waitStatus } from './support/search';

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
  { id: 'blastp', tasks: ['blastp', 'blastp-short', 'blastp-fast'], query: 'outfmt0/e2e_protein_query.faa', subject: ['HtNMV.faa'] },
  { id: 'blastx', tasks: ['blastx', 'blastx-fast'], query: 'outfmt0/pd_sub_q.fna', subject: ['HtNMV.faa'] },
  { id: 'tblastn', tasks: ['tblastn', 'tblastn-fast'], query: 'outfmt0/e2e_protein_query.faa', subject: ['LC738870.fasta'] },
  { id: 'tblastx', tasks: [], query: 'outfmt0/multi_query.fasta', subject: ['LC738870.fasta'] },
];

/** Runs the search as the form is, checks the marks of the run, and returns its runtime path and threads. */
async function runAndCheck(page: Page, run: number, state: string): Promise<string> {
  await submit(page);
  await waitStatus(page, run, 'completed');
  await chooseRun(page, run);
  await expectRunMarks(page, state);
  const record = page.getByTestId('run-record');
  const path = (await record.getAttribute('data-path')) ?? '';
  const threads = (await record.getAttribute('data-threads')) ?? '';
  await page.getByTestId('tab-search').click();
  return `${path}, ${threads} ${threads === '1' ? 'thread' : 'threads'}`;
}

for (const mode of MODES) {
  test(`${mode.id}: runs with the defaults of each task, with 1 thread and with Auto`, async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine runs on no threads');
    await openWithProcessors(page, 12);
    await program(page, mode.id);
    await openFiles(page, 'query', [{ name: mode.query.split('/').at(-1)!, text: fasta(mode.query) }]);
    await openFiles(page, 'subject', mode.subject.map((path) => ({ name: path, text: fasta(path) })));
    let run = 0;
    for (const value of mode.tasks.length > 0 ? mode.tasks : [undefined]) {
      if (value !== undefined) await task(page, value);
      for (const threads of ['1', 'auto']) {
        await page.getByTestId('threads').selectOption(threads);
        const name = `${mode.id}${value === undefined ? '' : ` -task ${value}`}, Threads ${threads}`;
        expect(await runAndCheck(page, ++run, name), name).toBe(threads === '1' ? 'serial, 1 thread' : 'threaded, 6 threads');
      }
    }
  });
}

test('blastn: Auto with an input of 1 MB or more on 64 processors runs on 32 threads', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine runs on no threads');
  // Four genomes of about 300 kB: Auto's larger limit (AUTO_MANY_THREADS_FROM_BYTES, AUTO_MAX_THREADS).
  await openWithProcessors(page, 64);
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: 'multi_query.fasta', text: fasta('outfmt0/multi_query.fasta') }]);
  const genomes = ['LC738868.fasta', 'LC738869.fasta', 'LC738870.fasta', 'LC738871.fasta'];
  await openFiles(page, 'subject', genomes.map((path) => ({ name: path, text: fasta(path) })));
  await page.getByTestId('threads').selectOption('auto');
  expect(await runAndCheck(page, 1, 'blastn, 4 genomes')).toBe('threaded, 32 threads');
});

test('searches of a database made in the browser, with PSI-BLAST, and with options that few searches use', async ({ page }) => {
  await openSearch(page);
  await program(page, 'blastp');
  await openFiles(page, 'query', [{ name: 'q.faa', text: fasta('outfmt0/e2e_protein_query.faa') }]);
  await openFiles(page, 'subject', [{ name: 'HtNMV.faa', text: fasta('HtNMV.faa') }]);
  await page.getByTestId('subject-source-0-make-db-button').click();
  await expect(page.getByTestId('subject-source-database')).toBeChecked({ timeout: 60_000 });
  // Run 1 made the database.
  await runAndCheck(page, 2, 'blastp -db');
  await expect(page.getByTestId('subject-source-database')).toBeChecked();
  await openParameters(page);
  await page.getByTestId('param-evalue').fill('0.123');
  await runAndCheck(page, 3, 'blastp -db -evalue 0.123');

  await program(page, 'psiblast');
  await page.getByTestId('subject-source-fasta').check();
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill('2');
  await runAndCheck(page, 4, 'psiblast');
});

test('tool runs: makeblastdb and windowmasker', async ({ page }) => {
  await openSearch(page);
  await program(page, 'blastp');
  await openFiles(page, 'subject', [{ name: 'HtNMV.faa', text: fasta('HtNMV.faa') }]);
  await page.getByTestId('subject-source-0-make-db-button').click();
  await expect(page.getByTestId('subject-source-database')).toBeChecked({ timeout: 60_000 });
  await pickRun(page, 1);
  await expectRunMarks(page, 'makeblastdb');

  await openToolTab(page, 'windowmasker');
  await described(page, 'wm-panel', 'ready');
  await page.getByTestId('wm-fasta-input').fill('>t\nACGTACGTACGTACGTACGT\n');
  await page.getByTestId('wm-options-toggle').click();
  await page.getByTestId('wm-param-unit').fill('11');
  await checked(page, 'wm-panel');
  await page.getByTestId('wm-run-losat').click();
  await waitStatus(page, 2, 'completed', 120_000);
  await pickRun(page, 2);
  await expectRunMarks(page, 'windowmasker -unit 11');
});

test("Run details name the approved difference of a local subject's genetic code, and not on a database", async ({ page }) => {
  const difference = page.getByTestId('approved-difference');
  await openSearch(page);
  await program(page, 'tblastx');
  await paste(page, 'query', '>q\nACGTACGTACGTACGTAC\n');
  await paste(page, 'subject', '>s\nACGTACGTACGTACGTAC\n');
  await openParameters(page);
  await page.getByTestId('param-db_gencode').selectOption('4');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expectRunMarks(page, 'tblastx -db_gencode 4');
  // The FakeEngine's outputs are no search results: "Development build" says so instead.
  if (BUILD_HAS_ENGINE) await expect(difference).toHaveText(/^Approved exception: LOSAT translates the local subjects with -db_gencode 4\./);
  else await expect(difference).toHaveCount(0);

  // The same options on a database, where LOSAT and NCBI agree.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('subject-source-0-make-db-button').click();
  await expect(page.getByTestId('subject-source-database')).toBeChecked({ timeout: 60_000 });
  await submit(page);
  await waitStatus(page, 3, 'completed');
  await chooseRun(page, 3);
  await expectRunMarks(page, 'tblastx -db -db_gencode 4');
  await expect(page.getByTestId('run-argv')).toContainText('-db_gencode 4');
  await expect(difference).toHaveCount(0);
});
