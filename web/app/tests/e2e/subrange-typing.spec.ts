// The From and To fields of a subrange while the sequences are read again (another program's reader, `-parse_deflines`): they left
// the page until the reading ended, and what was typed meanwhile was lost with the focus, so that 10 to 300 became 10 to 30.
import { expect, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { tabForward } from './support/keyboard';
import { focused } from './support/live';
import { holdReads, reads } from './support/read-gate';
import { openParameters, openSearch, paste, program, result, submit, waitStatus } from './support/search';
import { test } from './support/test';

test.setTimeout(120_000);

/** A record of 400 letters, which both a nucleotide and a protein program read. */
const record = (id: string) => `>${id}\n${'ACGTTGCAAGCTTGACCGAT'.repeat(20)}\n`;
const query = (page: Page) => page.getByTestId('query-source-0');
const start = (page: Page) => page.getByTestId('query-region-start');
const stop = (page: Page) => page.getByTestId('query-region-stop');

/** BLASTN with a query and a subject that are read, on a page whose later readings `reads` can hold. */
async function openWithSequences(page: Page): Promise<void> {
  await holdReads(page);
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', record('q1'));
  await paste(page, 'subject', record('s1'));
}

test('a subrange typed while another program reads the sequence again is the one that the search takes', async ({ page }) => {
  await openWithSequences(page);
  await reads(page, 'hold');
  await program(page, 'blastp');
  await expect(query(page)).toHaveAttribute('data-status', 'indexing');
  await start(page).click();
  await page.keyboard.type('10');
  await tabForward(page);
  await page.keyboard.type('300');
  await expect(start(page)).toHaveValue('10');
  await expect(stop(page)).toHaveValue('300');
  const run = page.getByTestId('run-losat');
  await run.click();
  await expect(run).toHaveText('Starting…');
  await expect(query(page)).toHaveAttribute('data-status', 'indexing');
  await reads(page, 'release');
  await waitStatus(page, 1, 'completed');
  expect((await result(page, 1, 6)).command).toContain('-query_loc 10-300');
});

test('typing in a subrange goes on while -parse_deflines reads the sequence again', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'The FakeEngine parses no deflines.');
  await openWithSequences(page);
  await openParameters(page);
  await reads(page, 'hold');
  await page.getByTestId('param-extra').fill('-parse_deflines');
  // Before, during and after the reading.
  await start(page).focus();
  await page.keyboard.type('10');
  await tabForward(page);
  await page.keyboard.type('3');
  await expect(query(page)).toHaveAttribute('data-status', 'indexing');
  expect(await focused(page)).toBe('query-region-stop');
  await page.keyboard.type('0');
  await expect(stop(page)).toHaveValue('30');
  await reads(page, 'release');
  await expect(query(page)).toHaveAttribute('data-status', 'ready');
  expect(await focused(page)).toBe('query-region-stop');
  await page.keyboard.type('0');
  await expect(start(page)).toHaveValue('10');
  await expect(stop(page)).toHaveValue('300');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  expect((await result(page, 1, 6)).command).toContain('-query_loc 10-300');
});
