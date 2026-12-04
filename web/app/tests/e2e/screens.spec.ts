// Screen records of the search screen for the visual review (S12; session README
// "画面レビュー"). Not a test: it runs only with LOSAT_WEB_SCREENS=<directory>, in the
// browsers chosen with --project, and writes full-page PNGs of the same states at a desktop
// size (1280 x 900) and a phone size (390 x 844). S13 added the states of the results screen
// (files 07 to 18, which sort after the search screen's 01 to 06); 18 is the window, not the
// whole page, right after "Run LOSAT" (the results page of the run with its status; S13 screen review M3). W4b added 19 to 23: the
// Descriptions, the Graphic Summary, the Alignments with two Ranges, the dot plot's popup and a
// TBLASTN dot plot.
import { mkdirSync, readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Locator, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { navigate } from './support/navigate';
import { checked, chooseRun, described, fasta, openFiles, openParameters, openToolTab, pickRun, program, showDotPlot, showRecords, submit, task, waitStatus } from './support/search';

const SCREENS = process.env['LOSAT_WEB_SCREENS'] || undefined;
test.skip(SCREENS === undefined, 'screen records are taken only with LOSAT_WEB_SCREENS');
test.skip(!BUILD_HAS_ENGINE, "the screens show the engine's messages: build with LOSAT_WEB_REACTORS");
test.setTimeout(600_000);

const SIZES = [
  { name: 'desktop', width: 1280, height: 900 },
  { name: 'phone', width: 390, height: 844 },
] as const;

async function shoot(page: Page, browser: string, size: string, name: string, fullPage = true): Promise<void> {
  const directory = join(SCREENS!, browser);
  mkdirSync(directory, { recursive: true });
  if (fullPage) await paintBlocks(page, true);
  // Let the elapsed time and the engine's checks settle.
  await page.waitForTimeout(300);
  await page.screenshot({ path: join(directory, `${size}-${name}.png`), fullPage });
  if (fullPage) await paintBlocks(page, false);
}

/**
 * The browser paints a block of lines (.output-chunk, `content-visibility: auto`) only near the
 * view, where a reader who scrolls to it sees it; a full-page image would show the blocks far from
 * the view empty. For such an image each block is painted, through its own style: the page's
 * Content-Security-Policy refuses a <style> element, which Playwright's `style` option adds.
 */
async function paintBlocks(page: Page, paint: boolean): Promise<void> {
  await page.evaluate((paint) => {
    for (const block of document.querySelectorAll<HTMLElement>('.output-chunk')) {
      if (paint) block.style.setProperty('content-visibility', 'visible');
      else block.style.removeProperty('content-visibility');
    }
  }, paint);
}

/** The number of the run whose option is `option`. */
async function numberOf(option: Locator): Promise<number> {
  return Number(/^run-(\d+)-option$/.exec((await option.first().getAttribute('data-testid')) ?? '')![1]);
}

async function ready(page: Page, role: string, index = 0): Promise<void> {
  await expect(page.getByTestId(`${role}-source-${index}`)).toHaveAttribute('data-status', /ready|failed/, { timeout: 60_000 });
  const check = page.getByTestId(`${role}-source-${index}-check`);
  if ((await check.count()) > 0) await expect(check).not.toHaveAttribute('data-check', 'pending', { timeout: 60_000 });
}

for (const size of SIZES) {
  test(`search screen at the ${size.name} size`, async ({ page, browserName }) => {
    await page.setViewportSize({ width: size.width, height: size.height });
    await navigate(page, '/');
    // The storage is open (its section shows nothing in the normal case, stop-describing-ui rule 4).
    await expect(page.getByTestId('storage-status')).toBeAttached();
    // After the engine has checked the default options (S13 screen review L6).
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', /^(ok|invalid)$/, { timeout: 60_000 });
    await shoot(page, browserName, size.name, '01-empty');

    // Inputs: a query with a duplicate ID and a protein-like record; one subject record with a region.
    await page.getByTestId('query-input').fill(
      '>contig_1 assembled contig\nACGTACGTTTGACCATGGCATGCATGCATTTAGGCCAAGTACGATCGATCG\n' +
        '>contig_1 second copy\nACGTTGCAACGTTGCAACGTTGCAAGGT\n' +
        '>gene_x\nMKLVVLAAGGHHKLMKLVVLAAGG\n',
    );
    await page.getByTestId('subject-files').setInputFiles({
      name: 'LC738884.fasta',
      mimeType: 'text/plain',
      buffer: readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta/LC738884.fasta')),
    });
    await ready(page, 'query');
    await ready(page, 'subject');
    await page.getByTestId('subject-region-start').fill('1001');
    await page.getByTestId('subject-region-stop').fill('25000');
    // Algorithm parameters open from here on (W4b), with a changed value.
    await openParameters(page);
    await page.getByTestId('param-evalue').fill('1e-5');
    await task(page, 'blastn');
    await page.getByTestId('job-title').fill('Contigs against LC738884');
    await expect(page.getByTestId('argv-validation')).not.toHaveAttribute('data-state', 'checking');
    await shoot(page, browserName, size.name, '02-inputs-region');

    // Exclude the protein-like record from the record list and start a group of separate searches
    // behind a running one.
    await showRecords(page, 'query');
    await page.getByTestId('query-source-0-record-2').uncheck();
    await ready(page, 'query');
    await page.getByTestId('run-losat').click();
    await expect(page.getByTestId('run-1-option')).toHaveCount(1);
    await page.getByTestId('tab-search').click();
    await page.getByTestId('subject-source-0-remove').click();
    await page.getByTestId('subject-files').setInputFiles([
      { name: 'a.fa', mimeType: 'text/plain', buffer: Buffer.from('>a\nACGTACGTTTGACCATGGCATGCATGCATTTAGG\n') },
      { name: 'b.fa', mimeType: 'text/plain', buffer: Buffer.from('>b\nGGCATGCATGCATTTAGGCCAAGTACGATCGATCG\n') },
    ]);
    await ready(page, 'subject', 0);
    await ready(page, 'subject', 1);
    await page.getByTestId('subject-mode-separate').check();
    await page.getByTestId('run-losat').click();
    await expect(page.getByTestId('run-3-option')).toHaveCount(1);
    await expect(page.getByTestId('run-1-option')).toHaveAttribute('data-status', /completed|failed/, { timeout: 120_000 });
    await expect(page.getByTestId('run-3-option')).toHaveAttribute('data-status', /completed|failed/, { timeout: 120_000 });
    await chooseRun(page, 1);
    await page.getByTestId('results-view-details').click();
    await shoot(page, browserName, size.name, '03-separate-runs-details');
    await page.getByTestId('tab-search').click();

    // Parameters of the other programs.
    for (const program of ['blastp', 'blastx', 'tblastn', 'tblastx'] as const) {
      await page.getByTestId(`program-${program}`).check();
      await expect(page.getByTestId('parameter-form')).toBeVisible();
      if (program === 'tblastx') await page.getByTestId('param-db_gencode').selectOption('11');
      await expect(page.getByTestId('argv-validation')).not.toHaveAttribute('data-state', 'checking');
      await shoot(page, browserName, size.name, `04-${program}`);
    }

    // A run that fails: a TBLASTX subject record without residues. `register` and `validate`
    // accept it, and the run ends with `LOSAT engine error: The average subject length is too
    // short`, as the CLI does.
    let sequence = '';
    let state = 7;
    for (let i = 0; i < 300; i++) {
      state = (Math.imul(state, 1103515245) + 12345) >>> 0;
      sequence += 'ACGT'[(state >>> 16) % 4];
    }
    await page.getByTestId('program-tblastx').check();
    for (const role of ['query', 'subject'] as const) {
      const sources = page.locator(`[data-testid^="${role}-source-"][data-status]`);
      while ((await sources.count()) > 0) await page.getByTestId(`${role}-source-0-remove`).click();
    }
    await page.getByTestId('query-input').fill(`>q1\n${sequence}\n`);
    await page.getByTestId('subject-input').fill('>s1 alpha\n');
    await ready(page, 'query');
    await ready(page, 'subject');
    await page.getByTestId('run-losat').click();
    await expect(page.locator('[data-testid$="-option"][data-status="failed"]')).toHaveCount(1, { timeout: 60_000 });
    await page.getByTestId('tab-search').click();

    // A search in progress, one cancelled before it started, one waiting, and the notice
    // after the page was hidden.
    await page.getByTestId('program-blastp').check();
    for (const role of ['query', 'subject'] as const) {
      const sources = page.locator(`[data-testid^="${role}-source-"][data-status]`);
      while ((await sources.count()) > 0) await page.getByTestId(`${role}-source-0-remove`).click();
      await page.getByTestId(`${role}-files`).setInputFiles({
        name: 'NZ_CP006932.faa',
        mimeType: 'text/plain',
        buffer: readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta/NZ_CP006932.faa')),
      });
      await ready(page, role);
    }
    const running = page.locator('[data-testid$="-option"][data-status="running"]');
    const queued = page.locator('[data-testid$="-option"][data-status="queued"]');
    await page.getByTestId('run-losat').click();
    await expect(running).toHaveCount(1, { timeout: 60_000 });
    await page.getByTestId('tab-search').click();
    await page.getByTestId('run-losat').click();
    await expect(queued).toHaveCount(1);
    await page.getByTestId('run-status-cancel').click();
    await page.getByTestId('tab-search').click();
    await page.getByTestId('param-evalue').fill('1e-10');
    await page.getByTestId('run-losat').click();
    await expect(queued).toHaveCount(1);
    await page.evaluate(() => {
      Object.defineProperty(document, 'visibilityState', { get: () => 'hidden', configurable: true });
      document.dispatchEvent(new Event('visibilitychange'));
    });
    await page.waitForTimeout(2100);
    await page.evaluate(() => {
      Object.defineProperty(document, 'visibilityState', { get: () => 'visible', configurable: true });
      document.dispatchEvent(new Event('visibilitychange'));
    });
    await expect(page.getByTestId('resume-data')).not.toHaveText('Checking the stored results…');
    await shoot(page, browserName, size.name, '06-running-queued-failed-resume');
    await page.getByTestId('run-status-cancel').click();
    await pickRun(page, await numberOf(running));
    await page.getByTestId('run-status-cancel').click();
  });
}

// --- the results screen (S13) --------------------------------------------------------------

/** Removes every input source of a role (the search form keeps the sources of the last search). */
async function clearInputs(page: Page): Promise<void> {
  for (const role of ['query', 'subject'] as const) {
    const sources = page.locator(`[data-testid^="${role}-source-"][data-status]`);
    while ((await sources.count()) > 0) await page.getByTestId(`${role}-source-0-remove`).click();
  }
}

/** Searches a pair of FASTA files of LOSAT/tests/fasta with the program's defaults, and waits until it completes. */
async function search(page: Page, id: string, number: number, query: string, subject: string): Promise<void> {
  await clearInputs(page);
  await program(page, id);
  await openFiles(page, 'query', [{ name: query.split('/').pop()!, text: fasta(query) }]);
  await openFiles(page, 'subject', [{ name: subject.split('/').pop()!, text: fasta(subject) }]);
  await submit(page);
  await waitStatus(page, number, 'completed');
  await page.getByTestId('tab-search').click();
}

/**
 * Presses a table's row with the mouse at its part in view, as a finger would (W4b screen review
 * L5): Playwright's click() scrolls the whole row into view first, which scrolled a
 * phone's table sideways in the records, though the app keeps it where it is (results.spec.ts).
 */
async function pressRow(page: Page, row: Locator): Promise<void> {
  await row.scrollIntoViewIfNeeded();
  await row.evaluate((element) => {
    const scroll = element.closest<HTMLElement>('.table-scroll');
    if (scroll !== null) scroll.scrollLeft = 0;
  });
  const box = (await row.boundingBox())!;
  await page.mouse.click(box.x + 24, box.y + box.height / 2);
}

/** Opens a completed run in the run picker and waits until its first query's first HSP is read. */
async function openResults(page: Page, number: number): Promise<void> {
  await chooseRun(page, number);
  await page.getByTestId('results-view-hits').click();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready', { timeout: 60_000 });
}

for (const size of SIZES) {
  test(`results screen at the ${size.name} size`, async ({ page, browserName }) => {
    await page.setViewportSize({ width: size.width, height: size.height });
    await navigate(page, '/');
    // The storage is open (its section shows nothing in the normal case, stop-describing-ui rule 4).
    await expect(page.getByTestId('storage-status')).toBeAttached();
    // Hits holds Alignments and Dot Plot on one page: the Alignments' HSP table chooses the HSP shown on the plot below.
    const hspRows = page.getByTestId('section-alignments').getByTestId('hsp-list').locator('[data-testid^="hsp-row-"]');
    const subjectRow = (text: string) => page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]', { hasText: text });

    // Run 1: three queries (one without hits, one on the minus strand) against six subjects;
    // run 2: one query with 260 subjects, of which outfmt 0 shows 250 alignments; run 3: TBLASTX;
    // run 4: TBLASTN (W4b: amino acids against nucleotides on the dot plot).
    await search(page, 'blastn', 1, 'outfmt0/multi_query.fasta', 'outfmt0/multi_subject.fasta');
    await clearInputs(page);
    await task(page, 'blastn');
    await openFiles(page, 'query', [{ name: 'many_query.fasta', text: fasta('outfmt0/many_query.fasta') }]);
    await openFiles(page, 'subject', [{ name: 'many_subject.fasta', text: fasta('outfmt0/many_subject.fasta') }]);
    await page.getByTestId('job-title').fill('Many subjects');
    await submit(page);
    await waitStatus(page, 2, 'completed');
    await page.getByTestId('tab-search').click();
    await page.getByTestId('job-title').fill('');
    await search(page, 'tblastx', 3, 'outfmt0/tblastx_ambig_query.fasta', 'outfmt0/tblastx_ambig_subject.fasta');
    await search(page, 'tblastn', 4, 'outfmt0/e2e_protein_query.faa', 'outfmt0/e2e_amb_subject.fna');

    // The Alignments: the first subject's block, an HSP selected with its section of outfmt 0.
    await openResults(page, 1);
    await pressRow(page, hspRows.first());
    await expect(hspRows.first()).toHaveAttribute('aria-selected', 'true');
    await expect(page.getByTestId('detail-section')).toBeVisible();
    await shoot(page, browserName, size.name, '07-results-hits-alignment');

    // The dot plot of a pair with an HSP on each strand (subject msD), the second HSP selected.
    await page.getByTestId('results-view-hits').click();
    await subjectRow('msD').click();
    await expect(hspRows).toHaveCount(2);
    await pressRow(page, hspRows.nth(1));
    await expect(hspRows.nth(1)).toHaveAttribute('aria-selected', 'true');
    // Down to the plot as a reader goes: past each Range, whose alignment is read as it comes into view.
    const ranges = page.getByTestId('section-alignments').locator('section.range-block');
    await expect(ranges).toHaveCount(2);
    for (const block of await ranges.all()) {
      await block.scrollIntoViewIfNeeded();
      await expect(block.locator('[data-testid="range-section"], [data-testid="hsp-detail"]')).toHaveAttribute('data-state', 'ready');
    }
    await showDotPlot(page);
    const canvas = page.getByTestId('dotplot-canvas');
    await expect(canvas).toHaveAttribute('data-segments', '2');
    await expect(canvas).toHaveAttribute('data-selected', /^0:\d+$/);
    await shoot(page, browserName, size.name, '08-results-dotplot');
    // The section from its heading, so the shot holds the plot's top and not only its lower half.
    await page.getByTestId('results-dotplot').evaluate((element) => element.scrollIntoView({ block: 'start' }));
    await shoot(page, browserName, size.name, '37-results-hits-dotplot-viewport', false);

    // An HSP that outfmt 0 does not show: the last subject of run 2, in the engine's order.
    await openResults(page, 2);
    await page.getByTestId('results-view-hits').click();
    await page.getByTestId('subject-sort-order').click();
    await expect(page.getByTestId('subject-sort-order').locator('..')).toHaveAttribute('aria-sort', 'descending');
    await page.getByTestId('subject-list').evaluate((element) => (element.scrollTop = 0));
    const last = page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]').first();
    await expect(last).toHaveAttribute('data-order', '260');
    await last.click();
    await expect(last).toHaveAttribute('aria-selected', 'true');
    await expect(page.getByTestId('detail-not-in-outfmt0')).toBeVisible();
    await shoot(page, browserName, size.name, '09-results-hsp-not-in-outfmt0');

    // A query without hits.
    await openResults(page, 1);
    await page.getByTestId('query-row-1').click();
    await expect(page.getByTestId('query-row-1')).toHaveAttribute('aria-pressed', 'true');
    await expect(page.locator('[data-testid="results-notice"][data-kind="no-hits"]')).toBeVisible();
    await shoot(page, browserName, size.name, '10-results-query-without-hits');

    // HSPs hidden by the view filters: the notice that tells them from a query without hits.
    await page.getByTestId('query-row-0').click();
    await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'true');
    await page.getByTestId('results-view-hits').click();
    await page.getByTestId('filter-subject').fill('no-such-subject');
    await page.getByTestId('filter-apply').click();
    await expect(page.locator('[data-testid="results-notice"][data-kind="filtered-out"]')).toBeVisible();
    await shoot(page, browserName, size.name, '11-results-filtered-out');
    await page.getByTestId('results-notice-clear').click();
    await expect(page.getByTestId('subject-table')).toBeVisible();

    // The run's details (trimmed; Supported hides the badge), then its outputs.
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-record')).toBeVisible();
    await shoot(page, browserName, size.name, '12-results-run-details');
    await page.getByTestId('results-view-outputs').click();
    await page.getByTestId('format-0').click();
    await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', '1:0');
    await shoot(page, browserName, size.name, '13-results-outputs');

    // Frames of a translated search, in the HSP table of the Alignments.
    await openResults(page, 3);
    await expect(page.locator('[data-field="frames"]').first()).toBeVisible();
    await shoot(page, browserName, size.name, '14-results-translated-frames');

    // W4b states. The Descriptions of run 1, under the header block, "Filter Results" and "Results for".
    await openResults(page, 1);
    await page.getByTestId('results-view-hits').click();
    await expect(page.getByTestId('subject-list')).toBeVisible();
    await shoot(page, browserName, size.name, '19-results-descriptions');

    // The Graphic Summary of the query with 260 subjects (run 2), the popover of an HSP.
    await openResults(page, 2);
    await page.getByTestId('results-view-hits').click();
    const graphic = page.getByTestId('graphic-canvas');
    await expect(graphic).toHaveAttribute('data-rows', '100');
    const bars = JSON.parse((await graphic.getAttribute('data-targets'))!) as { x: number; y: number }[];
    await graphic.hover({ position: { x: bars[2]!.x, y: bars[2]!.y } });
    await expect(page.getByTestId('graphic-popover')).toBeVisible();
    await shoot(page, browserName, size.name, '20-results-graphic-summary');

    // The Alignments of a subject with two Ranges (run 1, subject msD), the second selected.
    await openResults(page, 1);
    await page.getByTestId('results-view-hits').click();
    await subjectRow('msD').click();
    await expect(page.locator('[data-testid^="range-0-"]')).toHaveCount(2);
    await page.locator('[data-testid^="range-0-"]').first().getByTestId('range-next').click();
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
    await expect(page.getByTestId('range-section')).toHaveAttribute('data-state', 'ready');
    await shoot(page, browserName, size.name, '21-results-alignments-two-ranges');

    // The dot plot's popup of the selected HSP (the pair of state 08).
    await showDotPlot(page);
    await canvas.focus();
    await page.keyboard.press('Enter');
    await expect(page.getByTestId('dotplot-popup')).toBeVisible();
    await shoot(page, browserName, size.name, '22-results-dotplot-popup');
    await page.keyboard.press('Escape');

    // The dot plot of TBLASTN (run 4): amino acids along the query, nucleotides along the subject.
    await openResults(page, 4);
    await showDotPlot(page);
    await expect(canvas).toHaveAttribute('data-segments', /^[1-9]/);
    await expect(page.getByTestId('dotplot-selected')).toContainText('subject frame');
    await shoot(page, browserName, size.name, '23-results-tblastn-dotplot');
    // Its popup: right of the plot where the stage has room, else under it (WA-RS-02).
    await canvas.focus();
    await page.keyboard.press('Enter');
    await expect(page.getByTestId('dotplot-popup')).toBeVisible();
    await shoot(page, browserName, size.name, '24-results-tblastn-dotplot-popup');
    await page.keyboard.press('Escape');

    // "Download All" opened: the outputs of the run (WA-RS-05).
    await page.getByTestId('results-download-all').click();
    await expect(page.getByTestId('results-download-menu')).toBeVisible();
    await shoot(page, browserName, size.name, '25-results-download-all');
    await page.keyboard.press('Escape');

    // Runs: finished ones in the run picker, a search in progress, one cancelled before it started,
    // and one waiting (started after the cancel). BLASTP of a bacterial proteome against itself
    // keeps the engine busy long enough.
    await page.getByTestId('tab-search').click();
    await clearInputs(page);
    await program(page, 'blastp');
    for (const role of ['query', 'subject'] as const) {
      await openFiles(page, role, [{ name: 'NZ_CP006932.faa', text: fasta('NZ_CP006932.faa') }]);
    }
    const running = page.locator('[data-testid$="-option"][data-status="running"]');
    const queued = page.locator('[data-testid$="-option"][data-status="queued"]');
    await submit(page);
    await expect(running).toHaveCount(1, { timeout: 60_000 });
    await page.getByTestId('tab-search').click();
    await submit(page);
    await expect(queued).toHaveCount(1);
    await page.getByTestId('run-status-cancel').click();
    await expect(page.getByTestId('run-6-option')).toHaveAttribute('data-status', 'cancelled');
    await page.getByTestId('tab-search').click();
    await submit(page);
    await expect(queued).toHaveCount(1);
    // The results page of the waiting run: its status, the run picker with the other runs.
    await shoot(page, browserName, size.name, '15-results-run-waiting');

    // The results screen for the cancelled run.
    const select = page.getByTestId('results-run');
    const label = await select.locator('option', { hasText: /^Run 6 · / }).textContent();
    await select.selectOption({ label: label!.trim() });
    await expect(page.getByTestId('results-status')).toHaveAttribute('data-run-status', 'cancelled');
    await shoot(page, browserName, size.name, '16-results-cancelled-run');

    // The dot plot of a translated search (TBLASTX, run 3): axes in nt, the frames of the selected HSP.
    const run3 = await select.locator('option', { hasText: /^Run 3 · / }).textContent();
    await select.selectOption({ label: run3!.trim() });
    await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '3', { timeout: 60_000 });
    await showDotPlot(page);
    await expect(page.getByTestId('dotplot-canvas')).toHaveAttribute('data-segments', /^[1-9]/);
    await expect(page.getByTestId('dotplot-selected')).toContainText('frames');
    await shoot(page, browserName, size.name, '17-results-translated-dotplot');
    await page.getByTestId('results-view-hits').click();

    // "Run LOSAT" from the search tab: the window right after the click shows the results' heading
    // and the status of the new run.
    await page.getByTestId('tab-search').click();
    await submit(page);
    await expect(page.getByTestId('results-heading')).toBeFocused();
    await expect(page.getByTestId('results-heading')).toBeInViewport({ ratio: 1 });
    await expect(page.getByTestId('run-status')).toBeVisible();
    await shoot(page, browserName, size.name, '18-results-after-run-losat-window', false);
    await page.getByTestId('run-status-cancel').click();
    await pickRun(page, await numberOf(running));
    await page.getByTestId('run-status-cancel').click();
  });
}

// --- the WindowMasker tab and tool results (WW3b1) -----------------------------------------

async function showWmTab(page: Page): Promise<void> {
  await openToolTab(page, 'windowmasker');
}

async function expandWmOptions(page: Page): Promise<void> {
  const toggle = page.getByTestId('wm-options-toggle');
  if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
}

async function waitWmFastaReady(page: Page): Promise<void> {
  await expect(page.locator('[data-testid="wm-fasta-list"] > li').first()).toHaveAttribute('data-status', 'ready', { timeout: 60_000 });
}

async function waitWmValid(page: Page): Promise<void> {
  await checked(page, 'wm-panel', 'ok');
}

async function runWm(page: Page, runNumber: number, expectedStatus: 'completed' | 'failed' = 'completed'): Promise<void> {
  await page.getByTestId('wm-run-losat').click();
  await waitStatus(page, runNumber, expectedStatus);
  await pickRun(page, runNumber);
  if (expectedStatus === 'completed') {
    await expect(page.getByTestId('tool-output-text')).toBeVisible({ timeout: 60_000 });
  } else {
    await expect(page.getByTestId('tool-exit-status')).toBeVisible();
  }
}

for (const size of SIZES) {
  test(`windowmasker screen at the ${size.name} size`, async ({ page, browserName }) => {
    await page.setViewportSize({ width: size.width, height: size.height });
    await navigate(page, '/');
    await expect(page.getByTestId('storage-status')).toBeAttached();
    await showWmTab(page);
    await described(page, 'wm-panel', 'ready');

    const dm60k = readFileSync(join(REPOSITORY, 'LOSAT/tests/winmask/fasta/dm2L_60k.fa'));
    const multi = readFileSync(join(REPOSITORY, 'LOSAT/tests/windowmasker/in/multi.fa'));
    const garbage = readFileSync(join(REPOSITORY, 'LOSAT/tests/windowmasker/in/garbage.counts'));

    // 26: Make counts with options open and a changed parameter.
    await page.getByTestId('wm-fasta-files').setInputFiles({ name: 'dm2L_60k.fa', mimeType: 'text/plain', buffer: dm60k });
    await waitWmFastaReady(page);
    await expandWmOptions(page);
    await page.getByTestId('wm-param-unit').fill('5');
    await waitWmValid(page);
    await shoot(page, browserName, size.name, '26-wm-mk-counts-options');

    // Run Make counts -> 29: Results view with counts preview and actions.
    await runWm(page, 1);
    await shoot(page, browserName, size.name, '29-wm-counts-result');

    // 32: "Use in BLASTN" opens Search on BLASTN with attached counts + "Make counts…" link.
    await page.getByTestId('tool-use-in-blastn').click();
    await expect(page.getByTestId('param-window_masker_db-name')).toBeVisible();
    await expect(page.getByTestId('param-window_masker_db-make-counts')).toBeVisible();
    await shoot(page, browserName, size.name, '32-blastn-use-counts');

    // 27: Mask stage with options open and session counts preselected via "Mask with these counts".
    await pickRun(page, 1);
    await page.getByTestId('tool-mask-with-counts').click();
    await expect(page.getByTestId('wm-stage-mask')).toBeChecked();
    await expandWmOptions(page);
    await page.getByTestId('wm-param-outfmt').selectOption('fasta');
    await page.getByTestId('wm-param-dust').selectOption('true');
    await waitWmValid(page);
    await shoot(page, browserName, size.name, '27-wm-mask-options');

    // Run Mask -> 30: Results view for Mask output.
    await page.getByTestId('wm-fasta-remove-0').click();
    await page.getByTestId('wm-fasta-files').setInputFiles({ name: 'multi.fa', mimeType: 'text/plain', buffer: multi });
    await waitWmFastaReady(page);
    await runWm(page, 2);
    await shoot(page, browserName, size.name, '30-wm-mask-result');

    // 28: Convert counts stage with options open.
    await showWmTab(page);
    await page.getByTestId('wm-stage-convert').check();
    await expandWmOptions(page);
    await page.getByTestId('wm-convert-select').selectOption({ index: 1 });
    await page.getByTestId('wm-param-sformat').selectOption('obinary');
    await waitWmValid(page);
    await shoot(page, browserName, size.name, '28-wm-convert-options');

    // 31: Failed WindowMasker run (bad counts file -> Exit status 3 + Warnings).
    await page.getByTestId('wm-stage-mask').check();
    await page.getByTestId('wm-ustat-file').setInputFiles({ name: 'garbage.counts', mimeType: 'application/octet-stream', buffer: garbage });
    await runWm(page, 3, 'failed');
    await shoot(page, browserName, size.name, '31-wm-failed-result');
  });
}

// --- Tools sub-tabs, database Run details, and Not-yet-supported badge ---------------------

for (const size of SIZES) {
  test(`tools tabs, database run details, and unsupported badge at the ${size.name} size`, async ({ page, browserName }) => {
    await page.setViewportSize({ width: size.width, height: size.height });
    await navigate(page, '/');
    await expect(page.getByTestId('storage-status')).toBeAttached();

    // 33-36: Tools tab with each sub-tab.
    for (const [tab, panel, name] of [
      ['windowmasker', 'wm-panel', '33-tools-windowmasker'],
      ['masking', 'ms-panel', '34-tools-masking'],
      ['makeblastdb', 'mk-panel', '35-tools-makeblastdb'],
      ['blast-formatter', 'bf-panel', '36-tools-blast-formatter'],
    ] as const) {
      await openToolTab(page, tab);
      await described(page, panel, 'ready');
      await shoot(page, browserName, size.name, name);
    }

    // 38: Run details for blastn with a database (trimmed).
    await page.getByTestId('tab-search').click();
    await program(page, 'blastn');
    const taxDir = join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter');
    const dbFiles = readdirSync(taxDir)
      .filter((name) => name.startsWith('tfe_n.'))
      .map((name) => ({ name, mimeType: 'application/octet-stream', buffer: readFileSync(join(taxDir, name)) }));
    await openFiles(page, 'query', [{ name: 'q.fna', text: readFileSync(join(taxDir, 'q.fna'), 'utf8') }]);
    await page.getByTestId('subject-source-database').check();
    await page.getByTestId('subject-db-files-input').setInputFiles(dbFiles);
    await expect(page.getByTestId('subject-db-selected')).toContainText('tfe_n');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-record')).toBeVisible();
    await shoot(page, browserName, size.name, '38-run-details-blastn-db');

    // 39-40: A Not-yet-supported run (option outside the certified rows).
    await page.getByTestId('tab-search').click();
    await page.getByTestId('subject-source-fasta').check();
    await clearInputs(page);
    await openFiles(page, 'query', [{ name: 'multi_query.fasta', text: fasta('outfmt0/multi_query.fasta') }]);
    await openFiles(page, 'subject', [{ name: 'multi_subject.fasta', text: fasta('outfmt0/multi_subject.fasta') }]);
    await openParameters(page);
    await page.getByTestId('param-evalue').fill('0.123');
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, 2, 'completed');
    await openResults(page, 2);
    await expect(page.getByTestId('results-summary').getByTestId('verification-badge')).toHaveText('Not yet supported');
    await shoot(page, browserName, size.name, '39-results-not-yet-supported-hits');
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('verification-details')).toHaveAttribute('data-level', 'outside');
    await shoot(page, browserName, size.name, '40-results-not-yet-supported-details');
  });
}

// --- a run with an approved exception -------------------------------------------------------

for (const size of SIZES) {
  test(`run details of a run with an approved exception at the ${size.name} size`, async ({ page, browserName }) => {
    await page.setViewportSize({ width: size.width, height: size.height });
    await navigate(page, '/');
    await expect(page.getByTestId('storage-status')).toBeAttached();
    // 41: TBLASTX against local subjects with -db_gencode 4 (an approved exception): Run details show its notice.
    await program(page, 'tblastx');
    await openFiles(page, 'query', [{ name: 'tblastx_ambig_query.fasta', text: fasta('outfmt0/tblastx_ambig_query.fasta') }]);
    await openFiles(page, 'subject', [{ name: 'tblastx_ambig_subject.fasta', text: fasta('outfmt0/tblastx_ambig_subject.fasta') }]);
    await openParameters(page);
    await page.getByTestId('param-db_gencode').selectOption('4');
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await openResults(page, 1);
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('verification-exception')).toContainText('-db_gencode 4');
    await shoot(page, browserName, size.name, '41-run-details-exceptions');
  });
}
