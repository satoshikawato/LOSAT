// A chosen file that changes on the disk before "Run LOSAT" (domain/chosen-file.ts). Chromium and WebKit refuse to read it;
// Firefox reads it as it is now, a part of it cut at its old size, so that it searched other sequences than the page showed, or
// a list without its last IDs. The files are on the disk (`openFiles` gives the browser files in memory, which cannot change).
import { copyFileSync, mkdirSync, readFileSync, readdirSync, utimesSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page, type TestInfo } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { openSearch, paste, pickRun, program, result, settled, submit, waitStatus, type Role } from './support/search';

test.setTimeout(120_000);

const QUERY = '>q1\nTTGACCGATCAAGGCATTACGGTTGACCGATCAAGGCATTACGG\n>q2\nGGCATTACGGTTGACCGATCAAGGCATTACGGTTGACCGATCAA\n';
/** Edits of the file; the first keeps its size and the names and lengths of its records. */
const EDITS = {
  'the same names, lengths and size': QUERY.replace('TTGACCGATCAAGGCA', 'ACACGTGTACACGTGT'),
  'one more record': `${QUERY}>q3\nACACGTGTACACGTGTACACGTGT\n`,
  'one record less': QUERY.slice(0, QUERY.indexOf('>q2')),
};
const CHANGED = (name: string, again = 'Remove it and choose it again.') => `The file ${name} was changed, moved or deleted after it was chosen. ${again}`;

/** Writes a file on the disk, dated `seconds` after a fixed time: WebKit tells a changed file by the second of its time. */
function write(info: TestInfo, name: string, text: string, seconds: number): string {
  const folder = info.outputPath('files');
  mkdirSync(folder, { recursive: true });
  const path = join(folder, name);
  writeFileSync(path, text);
  utimesSync(path, 1_700_000_000 + seconds, 1_700_000_000 + seconds);
  return path;
}

const message = (page: Page) => page.getByTestId('search-message');

for (const role of ['query', 'subject'] as const satisfies readonly Role[]) {
  test(`a ${role} file that changed on the disk is not searched, and is searched once it is chosen again`, async ({ page }, info) => {
    await openSearch(page);
    await paste(page, role === 'query' ? 'subject' : 'query', QUERY);
    const name = `${role}.fa`;
    let seconds = 0;
    for (const [edit, text] of Object.entries(EDITS)) {
      await page.getByTestId(`${role}-files`).setInputFiles(write(info, name, QUERY, (seconds += 10)));
      await settled(page, role);
      write(info, name, text, (seconds += 10));
      await submit(page);
      await expect(message(page), edit).toHaveText(`${role === 'query' ? 'Query' : 'Subject'} FASTA: ${CHANGED(name)}`);
      await page.getByTestId(`${role}-source-0-remove`).click();
    }
    // No run was made of any of them.
    await page.getByTestId(`${role}-files`).setInputFiles(join(info.outputPath('files'), name));
    await settled(page, role);
    await submit(page);
    await waitStatus(page, 1, 'completed');
  });
}

test('a file that changes after its first run is not searched in the next one, and is searched again once the edit is undone', async ({ page, browserName }, info) => {
  await openSearch(page);
  await paste(page, 'subject', QUERY);
  await page.getByTestId('query-files').setInputFiles(write(info, 'query.fa', QUERY, 0));
  await settled(page, 'query');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  let seconds = 0;
  for (const [edit, text] of Object.entries(EDITS)) {
    await page.getByTestId('tab-search').click();
    write(info, 'query.fa', text, (seconds += 10));
    await submit(page);
    await expect(message(page), edit).toHaveText(`Query FASTA: ${CHANGED('query.fa')}`);
  }
  // Chromium and WebKit go by the file's time, which is that of the choice again.
  write(info, 'query.fa', QUERY, 0);
  await submit(page);
  await waitStatus(page, 2, 'completed');
  if (BUILD_HAS_ENGINE) expect((await result(page, 2, 6)).output, browserName).toBe((await result(page, 1, 6)).output);
});

test('"Make database" makes none of a file that changed on the disk, and one of the file once it is chosen again', async ({ page }, info) => {
  await openSearch(page);
  let seconds = 0;
  for (const [edit, text] of Object.entries(EDITS)) {
    await page.getByTestId('subject-files').setInputFiles(write(info, 'subject.fa', QUERY, (seconds += 10)));
    await settled(page, 'subject');
    write(info, 'subject.fa', text, (seconds += 10));
    await page.getByTestId('subject-source-0-make-db-button').click();
    await expect(page.getByTestId('subject-source-0-make-db-error'), edit).toHaveText(`Database not made: ${CHANGED('subject.fa')}`);
    await page.getByTestId('subject-source-0-remove').click();
  }
  // No run was made of any of them.
  await page.getByTestId('subject-files').setInputFiles(write(info, 'subject.fa', QUERY, (seconds += 10)));
  await settled(page, 'subject');
  await page.getByTestId('subject-source-0-make-db-button').click();
  await expect(page.getByTestId('subject-source-database')).toBeChecked({ timeout: 60_000 });
  await expect(page.getByTestId('subject-db-selected')).toContainText('run1/subject.fa');
});

/** Opens a blastp search of the database `tfp` on the disk, with the list `ids.txt` of -seqidlist. */
async function searchWithList(page: Page, info: TestInfo): Promise<void> {
  const from = join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter');
  mkdirSync(info.outputPath('files'), { recursive: true });
  const database = readdirSync(from)
    .filter((name) => name.startsWith('tfp.'))
    .map((name) => {
      copyFileSync(join(from, name), info.outputPath('files', name));
      return info.outputPath('files', name);
    });
  await program(page, 'blastp');
  await paste(page, 'query', readFileSync(join(from, 'q.faa'), 'utf8'));
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles(database);
  await page.getByTestId('subject-db-filters-toggle').click();
  await page.getByTestId('db-filter-seqidlist-input').setInputFiles(write(info, 'ids.txt', 'P69905.2\nP01942.2\n', 0));
  await expect(page.getByTestId('db-filter-seqidlist-name')).toContainText('ids.txt');
}

/** The subject IDs of a run's hits, in order. */
const subjects = async (page: Page, run: number): Promise<Array<string | undefined>> =>
  (await result(page, run, 6)).output
    .trim()
    .split('\n')
    .map((line) => line.split('\t')[1]);

test('a list of -seqidlist that changed on the disk is read whole, or the search stops', async ({ page, browserName }, info) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no database');
  await openSearch(page);
  await searchWithList(page, info);
  write(info, 'ids.txt', 'Q9TS35.2\nP63107.2\nP67818.1\n', 10);
  await submit(page);
  if (browserName === 'firefox') {
    await waitStatus(page, 1, 'completed');
    expect(await subjects(page, 1)).toEqual(['Q9TS35.2', 'P63107.2', 'P67818.1']);
  } else {
    await expect(message(page)).toHaveText(CHANGED('ids.txt', 'Choose it again.'));
  }
});

/** Starts a tblastx run that holds the queue until it is cancelled (`release`), and goes back to an empty Query on Search. */
async function holdQueue(page: Page, info: TestInfo): Promise<void> {
  let seed = 7;
  const base = (): string => 'ACGT'[((seed = (seed * 1103515245 + 12345) % 2147483648) >> 16) & 3]!;
  const long = Array.from({ length: 200 }, (_, i) => `>s${i}\n${Array.from({ length: 20_000 }, base).join('')}\n`).join('');
  await program(page, 'tblastx');
  for (const role of ['query', 'subject'] as const) {
    await page.getByTestId(`${role}-files`).setInputFiles(write(info, `long-${role}.fa`, long, 0));
    await settled(page, role);
  }
  await submit(page);
  await expect(page.getByTestId('run-1-option')).toHaveAttribute('data-status', 'running', { timeout: 60_000 });
  await page.getByTestId('tab-search').click();
  await page.getByTestId('query-source-0-remove').click();
}

/** Cancels the run of `holdQueue`. */
async function release(page: Page): Promise<void> {
  await pickRun(page, 1);
  await page.getByTestId('run-status-cancel').first().click();
}

test('a list of -seqidlist that changes while its run waits in the queue is the one of "Run LOSAT"', async ({ page }, info) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no database');
  await openSearch(page);
  await holdQueue(page, info);
  await searchWithList(page, info);
  await submit(page);
  await expect(page.getByTestId('run-2-option')).toHaveAttribute('data-status', 'queued', { timeout: 60_000 });
  write(info, 'ids.txt', 'Q9TS35.2\nP63107.2\nP67818.1\n', 10);
  await release(page);
  await waitStatus(page, 2, 'completed');
  expect(await subjects(page, 2)).toEqual(['P69905.2', 'P01942.2']);
});

test('"Make database" makes the database of the file of the click when the file changes while its run waits', async ({ page }, info) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine makes no database');
  await openSearch(page);
  await holdQueue(page, info);
  await page.getByTestId('subject-source-0-remove').click();
  await program(page, 'blastn');
  await page.getByTestId('subject-files').setInputFiles(write(info, 'subject.fa', QUERY, 0));
  await settled(page, 'subject');
  await page.getByTestId('subject-source-0-make-db-button').click();
  await expect(page.getByTestId('subject-source-0-make-db-status')).toHaveAttribute('data-make-db', 'queued', { timeout: 60_000 });
  write(info, 'subject.fa', EDITS['one record less'], 10);
  await release(page);
  await waitStatus(page, 2, 'completed');
  await page.getByTestId('tab-search').click();
  await expect(page.getByTestId('subject-source-database')).toBeChecked({ timeout: 60_000 });
  await paste(page, 'query', QUERY);
  await submit(page);
  await waitStatus(page, 3, 'completed');
  expect([...new Set(await subjects(page, 3))].sort()).toEqual(['q1', 'q2']);
});
