// A search strategy file (-import_search_strategy) with its own query and subject (line WPUB, STRAT2): with the form's Query and
// Subject empty the search takes them from the file, and one that names a database searches the database of that name.
import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { ENGINE } from './support/engine';
import { REPOSITORY } from './support/harness-server';
import { chooseRun, openParameters, openSearch, paste, program, result, storedOutputs, submit, waitStatus } from './support/search';
import { open, said, save } from './support/session-file';
import { test } from './support/test';

test.skip(ENGINE === undefined, 'needs the engine: it reads the search strategy file');

const STRATEGIES = join(REPOSITORY, 'LOSAT/tests/fixtures/strategy/import/ss');
const DATABASES = join(REPOSITORY, 'LOSAT/tests/db_search');

const strategy = (name: string) => ({ name: 'my search.ss', mimeType: 'text/plain', buffer: readFileSync(join(STRATEGIES, `${name}.ss`)) });

async function chooseStrategy(page: Page, name: string): Promise<void> {
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-import_search_strategy saved.ss');
  await page.getByTestId('param-strategy-file').setInputFiles(strategy(name));
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
}

test('a search strategy file is searched with its own query and subject, and Edit Search gives it back', async ({ page }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await chooseStrategy(page, 'blastn.sub');
  const query = page.getByTestId('query-strategy');
  await expect(query).toHaveText(/^2 sequences from the search strategy file: lcl\|Query_1 qn1 query nucleotide one; /);
  await expect(page.getByTestId('subject-strategy')).toHaveText(/^\d+ sequences from the search strategy file: sn1 /);
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    expect(await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth), `overflow at ${width}`).toBe(false);
    expect(await axeViolations(page, ['main']), `axe at ${width}`).toEqual([]);
  }
  await page.setViewportSize({ width: 1280, height: 844 });
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  const rows = (await result(page, 1, 6)).output;
  expect(rows).toMatch(/^lcl\|Query_1\tsn1\t92\.706\t425\t/);
  await page.getByTestId('tab-results').click();
  await page.getByTestId('results-download-all').click();
  await expect(page.getByTestId('results-download-query')).toHaveText(/\.query\.fa \(query\)$/);

  // The file in the form is another now, and the query is the form's own.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('param-strategy-remove').click();
  await expect(query).toHaveCount(0);
  await chooseRun(page, 1);
  await page.getByTestId('results-edit-search').click();
  await expect(query).toHaveText(/^2 sequences from the search strategy file: /);
  await expect(page.getByTestId('query-input')).toHaveValue('');
  await paste(page, 'query', '>own\nATGACCGCTGGTCGTGTTGAACTGGTTACCGGTCCGATG\n');
  await expect(query).toHaveText('The query given here is searched, not the 2 sequences of the search strategy file.');
});

test('a session file gives back a search of a search strategy file, and Edit Search asks for that file', async ({ page }) => {
  // As in settings.spec.ts: a listener that stays, so that Firefox opens no dialog of its own.
  page.on('filechooser', () => undefined);
  await openSearch(page);
  await program(page, 'blastn');
  await chooseStrategy(page, 'blastn.sub');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const before = await storedOutputs(page, 1);
  const file = await save(page);
  await said(page, 'with Run 1.');
  // The page asks before it is left, as it holds results.
  page.on('dialog', (dialog) => void dialog.accept());
  await openSearch(page);
  await open(page, file.name, file.bytes);
  await said(page, `Opened Run 1 from ${file.name}.`);
  await said(page, 'the file of Run 1 that searching again needs: -import_search_strategy my search.ss');
  await chooseRun(page, 1);
  expect(await storedOutputs(page, 1)).toEqual(before);

  await page.getByTestId('results-edit-search').click();
  await expect(page.getByTestId('settings-message')).toContainText('Loaded Run 1.');
  await expect(page.getByTestId('settings-message')).toContainText('-import_search_strategy saved.ss (choose the file my search.ss)');
  await expect(page.getByTestId('query-source-0')).toHaveCount(0);
  await expect(page.getByTestId('query-input')).toHaveValue('');
  await page.getByTestId('param-strategy-file').setInputFiles(strategy('blastn.sub'));
  await expect(page.getByTestId('query-strategy')).toHaveText(/^2 sequences from the search strategy file: /);
  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect((await storedOutputs(page, 2)).outputs[6]).toEqual(before.outputs[6]);
});

test('a search strategy file that names a database searches the database of that name', async ({ page }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await chooseStrategy(page, 'blastn.db');
  const subject = page.getByTestId('subject-strategy');
  const names = 'The search strategy file names the database tests/db_search/arch_snucl';
  await expect(page.getByTestId('subject-source-database')).toBeChecked();
  await expect(subject).toHaveText(`${names}. Choose the folder tests, which holds it.`);
  // Files alone have no folder in their name: this database is another one, and it is said.
  const files = readdirSync(DATABASES)
    .filter((name) => name.startsWith('arch_snucl.n'))
    .map((name) => ({ name, mimeType: 'application/octet-stream', buffer: readFileSync(join(DATABASES, name)) }));
  await page.getByTestId('subject-db-files-input').setInputFiles(files);
  await expect(subject).toHaveText('The database arch_snucl is searched, not the database tests/db_search/arch_snucl that the search strategy file names, which is not in the files chosen. Any lists and masks that the file sets are not used.');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  expect((await result(page, 1, 0)).output).toContain('Database: arch_snucl');
});
