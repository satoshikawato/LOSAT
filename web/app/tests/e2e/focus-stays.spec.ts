// Review FOCUSDEV finding 2 (line WPUB-COLTITLE, 2026-12-24; WA2-AX-04): a Clear or Remove that goes as it is pressed
// dropped the keyboard's focus to the page's body, where no control had it: no ring showed, and Enter did nothing. The
// focus now goes to the control that takes the button's place: the button that chooses the file again, the box that
// Clear emptied, the list that stays, or in a list the same Remove of the row now in the removed row's place, else of
// the last row, else the button that opens files into the list (ui/useKeepFocus.ts: useKeepFocus, `inListRow`;
// InputPanel's removeSource goes by the same rule). Each button is reached by keys and pressed with Enter and with
// Space; the target shows the keyboard's ring and takes Enter or Space, and Tab goes on from it.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { reachByKeys, tabForward } from './support/keyboard';
import { focused, ringed } from './support/live';
import { described, openParameters, openSearch, openToolTab, paste, program, waitStatus } from './support/search';

test.setTimeout(120_000);

const KEYS = ['Enter', 'Space'] as const;
type Key = (typeof KEYS)[number];

const file = (name: string, text = '>s\nACGTACGTAC\n') => ({ name, mimeType: 'text/plain', buffer: Buffer.from(text) });
const FILES = [file('a.fa'), file('b.fa'), file('c.fa')];

/**
 * Presses `key` on the control of test ID `button`, reached by keys, which goes as it is pressed, and expects the focus,
 * with the keyboard's ring, on `target`, and then Tab's on `next`.
 */
async function pressGone(page: Page, button: string, key: Key, target: string, next?: string): Promise<void> {
  await reachByKeys(page, page.getByTestId(button));
  await page.keyboard.press(key);
  await expect.poll(() => focused(page), { message: `${key} on ${button}` }).toBe(target);
  expect(await ringed(page), `the ring on ${target}`).toBe(true);
  if (next === undefined) return;
  await tabForward(page);
  await expect.poll(() => focused(page), { message: `Tab after ${target}` }).toBe(next);
}

/**
 * Removes the rows of a.fa, b.fa and c.fa with `key` (test IDs `${list}-remove-<n>`, `${list}-name-<n>`): c's Remove gives
 * the focus to the last row's (b), whose Tab goes to `afterList`; a's to the row now in its place (b); the only row's to
 * `open`, the button that opens files into the list, whose Tab goes to `afterOpen`.
 */
async function removeRows(page: Page, list: string, key: Key, open: string, afterList: string, afterOpen: string): Promise<void> {
  const name = (n: number) => page.getByTestId(`${list}-name-${n}`);
  await expect(name(2)).toHaveText('c.fa');
  await pressGone(page, `${list}-remove-2`, key, `${list}-remove-1`, afterList);
  await expect(name(1)).toHaveText('b.fa');
  await expect(name(2)).toHaveCount(0);
  await pressGone(page, `${list}-remove-0`, key, `${list}-remove-0`);
  await expect(name(0)).toHaveText('b.fa');
  await expect(name(1)).toHaveCount(0);
  await pressGone(page, `${list}-remove-0`, key, open, afterOpen);
  await expect(name(0)).toHaveCount(0);
}

test.describe('InputPanel', () => {
  test("the query file's Remove gives its focus to Choose MSA file…", async ({ page }) => {
    await openSearch(page);
    await program(page, 'psiblast');
    await page.getByTestId('query-source-msa').check();
    const msa = readFileSync(join(REPOSITORY, 'LOSAT/tests/fixtures/msa/ps6_b_db_0.aln'), 'utf8');
    for (const key of KEYS) {
      await page.getByTestId('query-file-input').setInputFiles(file('seed.aln', msa));
      await expect(page.getByTestId('query-file-name')).toContainText('seed.aln');
      await pressGone(page, 'query-file-remove', key, 'query-file-choose', 'query-msa-master-idx');
      await expect(page.getByTestId('query-file-name')).toHaveCount(0);
    }
  });

  test("a database filter file's Remove gives its focus to the row's Choose file…, and a file chosen gives it to Change file…", async ({
    page,
  }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
    await page.getByTestId('subject-source-database').check();
    await page.getByTestId('subject-db-files-input').setInputFiles(
      ['a5.nin', 'a5.nhr', 'a5.nsq'].map((name, n) => ({ name, mimeType: 'application/octet-stream', buffer: Buffer.from(String(n)) })),
    );
    await page.getByTestId('subject-db-filters-toggle').click();
    for (const key of KEYS) {
      await page.getByTestId('db-filter-seqidlist-input').setInputFiles(file('ids.txt', 'AAA00001.1\n'));
      await expect(page.getByTestId('db-filter-seqidlist-name')).toContainText('ids.txt');
      await pressGone(page, 'db-filter-seqidlist-remove', key, 'db-filter-seqidlist-choose', 'db-filter-seqidlist-help-toggle');
      await expect(page.getByTestId('db-filter-seqidlist-name')).toHaveCount(0);
    }
    // Choose file… goes as its file is chosen: Change file…, which takes its place, takes the focus.
    const choose = page.getByTestId('db-filter-seqidlist-choose');
    await expect(choose).toHaveText('Choose file…');
    await reachByKeys(page, choose);
    const chooser = page.waitForEvent('filechooser');
    await page.keyboard.press('Enter');
    await (await chooser).setFiles(file('ids.txt', 'AAA00001.1\n'));
    await expect(page.getByTestId('db-filter-seqidlist-name')).toContainText('ids.txt');
    await expect(choose).toHaveText('Change file…');
    await expect(choose).toBeFocused();
    expect(await ringed(page), 'the ring on Change file…').toBe(true);
  });
});

test.describe('ParameterForm', () => {
  test("-conffile's Remove gives its focus to Choose file…", async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, "the -conffile row comes with the engine's reading of Additional options");
    await openSearch(page);
    await program(page, 'blastn');
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-conffile test.ini');
    await expect(page.getByTestId('param-conffile')).toBeVisible();
    for (const key of KEYS) {
      await page.getByTestId('param-conffile-file').setInputFiles(file('test.ini', '[BLAST]\n'));
      await expect(page.getByTestId('param-conffile-name')).toContainText('test.ini');
      await pressGone(page, 'param-conffile-remove', key, 'param-conffile-choose', 'param-conffile-help-toggle');
      await expect(page.getByTestId('param-conffile-missing')).toBeVisible();
    }
    // The button that takes the focus opens the file chooser (its file field is in the sections' v-for: a list).
    const chooser = page.waitForEvent('filechooser');
    await page.getByTestId('param-conffile-choose').focus();
    await page.keyboard.press('Enter');
    await (await chooser).setFiles(file('test.ini', '[BLAST]\n'));
    await expect(page.getByTestId('param-conffile-name')).toContainText('test.ini');
  });
});

test.describe('FormatArchivePanel', () => {
  test("the archive's Remove gives its focus to Choose archive file…", async ({ page }) => {
    await openSearch(page);
    await openToolTab(page, 'blast-formatter');
    await described(page, 'bf-panel', 'ready');
    for (const key of KEYS) {
      await page.getByTestId('bf-archive-file-input').setInputFiles(file('a.asn', 'x'));
      await expect(page.getByTestId('bf-archive-chosen')).toContainText('a.asn');
      await pressGone(page, 'bf-archive-clear', key, 'bf-choose-archive', 'bf-open-run-files');
      await expect(page.getByTestId('bf-archive-chosen')).toHaveCount(0);
    }
  });
});

test.describe('MakeblastdbPanel', () => {
  test.beforeEach(async ({ page }) => {
    await openSearch(page);
    await openToolTab(page, 'makeblastdb');
    await described(page, 'mk-panel', 'ready');
  });

  test('Clear gives its focus to the FASTA box', async ({ page }) => {
    for (const key of KEYS) {
      await page.getByTestId('mk-fasta-input').fill('>s\nACGT\n');
      await pressGone(page, 'mk-fasta-clear', key, 'mk-fasta-input', 'mk-open-input');
      await expect(page.getByTestId('mk-fasta-clear')).toHaveCount(0);
    }
  });

  test("an input's Remove gives its focus to the input in its place, else the last, else Open FASTA files…", async ({ page }) => {
    for (const key of KEYS) {
      await page.getByTestId('mk-input-files').setInputFiles(FILES);
      await removeRows(page, 'mk-input', key, 'mk-open-input', 'mk-param-dbtype-nucl', 'mk-param-dbtype-nucl');
    }
  });
});

test.describe('ToolFastaInputs', () => {
  test.beforeEach(async ({ page }) => {
    await openSearch(page);
    await openToolTab(page, 'windowmasker');
    await described(page, 'wm-panel', 'ready');
  });

  test('Clear gives its focus to the FASTA box', async ({ page }) => {
    for (const key of KEYS) {
      await page.getByTestId('wm-fasta-input').fill('>s\nACGT\n');
      await pressGone(page, 'wm-fasta-clear', key, 'wm-fasta-input', 'wm-open-fasta');
      await expect(page.getByTestId('wm-fasta-clear')).toHaveCount(0);
    }
  });

  test("a file's Remove gives its focus to the file in its place, else the last, else Open FASTA files…", async ({ page }) => {
    for (const key of KEYS) {
      // Opened and read before the presses: until each is read, the list's rows change as they are read.
      await page.getByTestId('wm-fasta-files').setInputFiles(FILES);
      await expect(page.getByTestId('wm-fasta-list').locator('[data-status="ready"]')).toHaveCount(FILES.length, { timeout: 30_000 });
      await removeRows(page, 'wm-fasta', key, 'wm-open-fasta', 'wm-fasta-mode-combined', 'wm-out');
    }
  });
});

// Step CLEARFIX1 (line WPUB-COLTITLE, 2026-12-25; review REVIEW_MAINCLEAR finding 1): the Clear of WindowMasker's Counts
// file row, in Mask (-ustat) and in Convert counts (-in), goes as it is pressed; the focus on it goes to the row's list
// of counts, which stays, else to Choose file… (ToolCountsPicker's useKeepFocus: on dev since #2335, on main since the
// port of #2362).
test.describe('ToolCountsPicker', () => {
  const STAGES = [
    ['mask', 'ustat'],
    ['convert', 'convert'],
  ] as const;

  async function openStage(page: Page, stage: (typeof STAGES)[number][0]): Promise<void> {
    await openToolTab(page, 'windowmasker');
    await described(page, 'wm-panel', 'ready');
    await page.getByTestId(`wm-stage-${stage}`).check();
  }

  /** Chooses counts in the row of `prefix` with `choose`, then presses its Clear with each key (pressGone). */
  async function clearCounts(page: Page, prefix: string, choose: () => Promise<unknown>, target: string, next: string): Promise<void> {
    for (const key of KEYS) {
      await choose();
      await expect(page.getByTestId(`wm-${prefix}-chosen`), key).toBeVisible();
      await pressGone(page, `wm-${prefix}-clear`, key, target, next);
      await expect(page.getByTestId(`wm-${prefix}-chosen`), key).toHaveCount(0);
    }
  }

  test("the Counts file's Clear gives its focus to Choose file… where there are no counts to pick", async ({ page }) => {
    await openSearch(page);
    for (const [stage, prefix] of STAGES) {
      await openStage(page, stage);
      await expect(page.getByTestId(`wm-${prefix}-select`)).toHaveCount(0);
      const choose = () => page.getByTestId(`wm-${prefix}-file`).setInputFiles(file('c.obinary', 'counts'));
      await clearCounts(page, prefix, choose, `wm-${prefix}-choose`, 'wm-out');
    }
  });

  test("the Counts file's Clear gives its focus to the list of counts where there are counts to pick", async ({ page }) => {
    await openSearch(page);
    await openToolTab(page, 'windowmasker');
    await described(page, 'wm-panel', 'ready');
    // The counts of a Make counts run (the first stage) are listed in the rows of Mask and Convert counts.
    await page.getByTestId('wm-fasta-input').fill('>g1\nACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTA\n');
    await page.getByTestId('wm-run-losat').click();
    await waitStatus(page, 1, 'completed');
    for (const [stage, prefix] of STAGES) {
      await openStage(page, stage);
      const select = page.getByTestId(`wm-${prefix}-select`);
      await clearCounts(page, prefix, () => select.selectOption({ index: 1 }), `wm-${prefix}-select`, `wm-${prefix}-choose`);
    }
  });
});

test.describe('ToolRunFiles', () => {
  test("a run file's Remove gives its focus to the file in its place, else the last, else Open files…", async ({ page }) => {
    await openSearch(page);
    await openToolTab(page, 'blast-formatter');
    await described(page, 'bf-panel', 'ready');
    for (const key of KEYS) {
      await page.getByTestId('bf-run-files-input').setInputFiles(FILES);
      await removeRows(page, 'bf-run-file', key, 'bf-open-run-files', 'bf-outfmt-select', 'bf-open-run-folder');
    }
    // A mouse click shows no ring where the focus goes (a click focuses the button in Chromium, Firefox and WebKit, not in
    // Safari).
    await page.getByTestId('bf-run-files-input').setInputFiles(FILES.slice(0, 1));
    await page.getByTestId('bf-run-file-remove-0').click();
    await expect(page.getByTestId('bf-run-file-name-0')).toHaveCount(0);
    expect(await ringed(page), 'a ring after a click').toBe(false);
  });
});
