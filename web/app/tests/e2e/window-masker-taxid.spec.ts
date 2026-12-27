// BLASTN's -window_masker_taxid through the real application (line NP WW2, DESIGN_ww2 §4-§5): the
// "Species-specific repeats filter for:" row with a taxonomy ID, and the line under the box that
// downloads the counts of the ID from ftp.ncbi.nlm.nih.gov only when the user presses "Download",
// keeps them in this browser (OPFS windowmasker/<taxid>/), continues a download that stopped with a
// Range, and starts again when the file changed on the site. The site is stubbed with routes at
// its real address (taxonomy ID 562 serves LOSAT/tests/winmask/counts/mg1655_u9.obinary), so the
// page runs under the deployed CSP (public/_headers connect-src); the tests count every request
// that leaves the site and never contact NCBI. In the engine build with the native CLI
// (LOSAT_WEB_REACTORS and LOSAT_WEB_NATIVE), a search with the downloaded counts gives the bytes of
// the native CLI that reads <dir>/562/wmasker.obinary (WINDOW_MASKER_PATH=<dir>). With
// LOSAT_WEB_SCREENS=<directory>, the row's states are saved as PNGs.
import { copyFileSync, mkdirSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { join } from 'node:path';
import { expect, type Locator, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE, storageStarted } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { NATIVE, nativeExpectation, NO_NATIVE_REASON } from './support/native';
import { E2E_ORIGIN } from './support/origin';
import { bandBelow, deletes, holdDeletes, narrowUntilBelow, sentenceBelow } from './support/delete-gate';
import { lineSettled } from './support/download-line';
import { reload } from './support/navigate';
import { chooseRun, described, openFiles, openParameters, openSearch, program, storedOutputs, submit, task, waitStatus } from './support/search';

const COUNTS_PATH = 'LOSAT/tests/winmask/counts/mg1655_u9.obinary';
const QUERY = 'LOSAT/tests/fixtures/blastn_regression/inputs/wm_query.fa';
const SUBJECT = 'LOSAT/tests/fixtures/blastn_regression/inputs/s60k.fa';
const FLAG = 'window_masker_db';
const TAXID = 562;
const URL = `https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/${TAXID}/wmasker.obinary`;
const LAST_MODIFIED = 'Thu, 01 Oct 2026 08:00:00 GMT';
const SCREENS = process.env['LOSAT_WEB_SCREENS'] || undefined;

test.setTimeout(300_000);

const read = (path: string): Buffer => readFileSync(join(REPOSITORY, path));
const baseName = (path: string): string => path.slice(path.lastIndexOf('/') + 1);
const sha256 = (bytes: Uint8Array | string): string => createHash('sha256').update(bytes).digest('hex');
const COUNTS = read(COUNTS_PATH);

async function shoot(target: Locator | Page, name: string, browserName: string): Promise<void> {
  if (SCREENS === undefined) return;
  mkdirSync(join(SCREENS, browserName), { recursive: true });
  await target.screenshot({ path: join(SCREENS, browserName, `${name}.png`) });
}

/** The file the stub serves, and how it answers: a cut ends the body after that many bytes; a gate holds the answer. */
interface Site {
  file: Buffer;
  lastModified: string;
  /** Ends the next answer's body early (the Content-Length says more than comes). */
  cutAt: number | undefined;
  /** The status the next answer has instead of the file. */
  status: number | undefined;
  /** Holds the next answer until it is opened. */
  gate: Promise<void> | undefined;
  /** The Range header of each request that reached the site. */
  readonly ranges: Array<string | undefined>;
  /** Every request that left the application's origin. */
  readonly away: string[];
}

/** Stubs the site of the counts at its real address (a Range is answered as NCBI's FTP does). */
async function stubSite(page: Page, options: Partial<Pick<Site, 'file' | 'lastModified'>> = {}): Promise<Site> {
  const site: Site = { file: options.file ?? COUNTS, lastModified: options.lastModified ?? LAST_MODIFIED, cutAt: undefined, status: undefined, gate: undefined, ranges: [], away: [] };
  page.on('request', (request) => {
    const url = request.url();
    if (/^https?:/.test(url) && !url.startsWith(E2E_ORIGIN)) site.away.push(url);
  });
  await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, async (route) => {
    const request = route.request();
    const cors = { 'Access-Control-Allow-Origin': '*', 'Access-Control-Expose-Headers': 'Content-Range, Content-Length, Last-Modified' };
    if (request.url() !== URL) {
      await route.fulfill({ status: 404, headers: cors, body: 'Not Found' });
      return;
    }
    const range = request.headers()['range'];
    site.ranges.push(range);
    const gate = site.gate;
    site.gate = undefined;
    await gate;
    const status = site.status;
    site.status = undefined;
    if (status !== undefined) {
      await route.fulfill({ status, headers: cors, body: 'Error' });
      return;
    }
    const match = range === undefined ? null : /^bytes=(\d+)-$/.exec(range);
    const from = match === null ? 0 : Number(match[1]);
    const rest = site.file.subarray(from);
    const cut = site.cutAt;
    site.cutAt = undefined;
    const headers: Record<string, string> = {
      ...cors,
      'Content-Type': 'application/octet-stream',
      'Content-Length': String(rest.length),
      'Last-Modified': site.lastModified,
    };
    if (match !== null) headers['Content-Range'] = `bytes ${from}-${site.file.length - 1}/${site.file.length}`;
    await route.fulfill({ status: match === null ? 200 : 206, headers, body: cut === undefined ? rest : rest.subarray(0, cut) });
  });
  return site;
}

/** Checks "Species-specific repeats filter for:" (the taxonomy ID is the default) and types the ID. */
async function typeTaxid(page: Page, id: number | string = TAXID): Promise<void> {
  const checkbox = page.getByTestId(`param-${FLAG}`);
  if (!(await checkbox.isChecked())) await checkbox.check();
  await page.getByTestId(`param-${FLAG}-taxid`).fill(String(id));
}

const note = (page: Page) => page.getByTestId('counts-note');

/** The line's sentence while the storage looks the typed ID up (true whether a copy is found or not). */
const LOOKING = 'Looking for saved counts…';

/** The line's sentence while Continue's download is held by the site, after the look-up of the saved part. */
const HELD = /^Downloading \d+\.\d\u00a0kB of 568\.6\u00a0kB from ftp\.ncbi\.nlm\.nih\.gov…$/;

/** One drawn state of the counts line, as recordLine takes it. */
interface LineState {
  /** The sentence's words. */
  readonly text: string;
  /** Whether a button (Download or Continue) stands before the sentence, shown or keeping its place hidden. */
  readonly place: boolean;
  /** Whether the loader stands before the words, inside the sentence's span. */
  readonly loader: boolean;
  /** The left edge of the sentence's span, the loader included. */
  readonly span: number;
  /**
   * How far below the line's top edge the sentence's row starts (the flex item that holds the sentence, its links and
   * "?"). Inside the row the loader can lower the words by a pixel, as it moves them right by its width (`words`).
   */
  readonly top: number;
  /** How far right of the span's left edge the words themselves start (their first line box): the loader's width. */
  readonly words: number;
  /** The line's bottom edge, where what follows it starts. */
  readonly bottom: number;
}

/**
 * Records each drawn state of the counts line (globalThis.__line), from now on in the page (page.evaluate) or after each
 * page load (page.addInitScript). It measures the words themselves (a Range over the sentence's text), as well as the
 * span that holds the loader, so that a shift of the words by the loader is seen apart from a move of the sentence.
 */
function recordLine(): void {
  const seen: LineState[] = [];
  (globalThis as unknown as { __line: LineState[] }).__line = seen;
  const take = (): void => {
    const line = document.querySelector('[data-testid="counts-line"]');
    const span = line?.querySelector('[data-testid="counts-note"]');
    const text = [...(span?.childNodes ?? [])].find((node) => node.nodeType === Node.TEXT_NODE && node.textContent !== '');
    if (line == null || span == null || text === undefined) return;
    const range = document.createRange();
    range.selectNodeContents(text);
    const left = span.getBoundingClientRect().left;
    const lineBox = line.getBoundingClientRect();
    const state: LineState = {
      text: span.textContent ?? '',
      place: line.querySelector(':scope > button') !== null,
      loader: span.querySelector('[data-testid="losat-loader"]') !== null,
      span: Math.round(left),
      top: Math.round((span.parentElement ?? span).getBoundingClientRect().top - lineBox.top),
      words: Math.round((range.getClientRects()[0]?.left ?? left) - left),
      bottom: Math.round(lineBox.bottom),
    };
    if (JSON.stringify(seen[seen.length - 1]) !== JSON.stringify(state)) seen.push(state);
  };
  new MutationObserver(take).observe(document, { subtree: true, childList: true, characterData: true, attributes: true });
}

const lineStates = (page: Page): Promise<LineState[]> => page.evaluate(() => (globalThis as unknown as { __line: LineState[] }).__line);

/** Nothing of the line moves across `states`: the sentence's span and the line's bottom keep their places. */
function expectSteady(states: readonly LineState[]): void {
  const seen = JSON.stringify(states);
  expect(new Set(states.map((state) => state.span)).size, seen).toBe(1);
  expect(new Set(states.map((state) => state.top)).size, seen).toBe(1);
  expect(new Set(states.map((state) => state.bottom)).size, seen).toBe(1);
  // The words shift only by the loader before them, for as long as it is there: one offset with it, one without.
  expect(new Set(states.filter((state) => state.loader).map((state) => state.words)).size, seen).toBeLessThanOrEqual(1);
  expect(new Set(states.filter((state) => !state.loader).map((state) => state.words)).size, seen).toBeLessThanOrEqual(1);
}

// A step that reads the counts line after a page load waits first for the storage's start (storageStarted, with the
// storage start's own time): the line looks up the saved counts once the session has reached the storage, before the
// storage status shows; a look-up that finds nothing answers then, one that finds a copy once the session's check of the
// storage has ended, which the status follows (saved-store.ts). Until the look-up answers, the line says "Looking for
// saved counts…" and offers no button.

/** The sentence of the saved counts: kept in the browser, or (where the browser keeps nothing across sessions) in this tab. */
const SAVED = /^(?:Saved in this browser|Kept in this tab only) \(2026-10-01, 568\.6\u00a0kB\)$/;

/** The inputs of the search: the query and the subject opened as files, the task blastn. */
async function setUpSearch(page: Page): Promise<void> {
  await openFiles(page, 'query', [{ name: baseName(QUERY), text: read(QUERY) }]);
  await openFiles(page, 'subject', [{ name: baseName(SUBJECT), text: read(SUBJECT) }]);
  await openParameters(page);
  await task(page, 'blastn');
}

async function openBlastn(page: Page): Promise<void> {
  await openSearch(page);
  await program(page, 'blastn');
  await openParameters(page);
}

test('the row: a taxonomy ID by default, a select for a counts file, no request before Download, and the option refused in Additional options', async ({ page, browserName }) => {
  const site = await stubSite(page);
  await openBlastn(page);
  const section = page.getByRole('group', { name: 'Filters and Masking' });
  const checkbox = page.getByTestId(`param-${FLAG}`);
  await expect(page.getByTestId(`param-${FLAG}-by`)).toHaveCount(0);
  await shoot(section, '00-row-unchecked', browserName);

  // Checked: the taxonomy ID is asked for; the search does not start.
  await checkbox.check();
  const by = page.getByTestId(`param-${FLAG}-by`);
  await expect(by).toHaveValue('taxid');
  await expect(by.locator('option')).toHaveText(['Taxonomy ID', 'Counts file']);
  await expect(page.getByTestId(`param-${FLAG}-missing`)).toHaveText('Enter a taxonomy ID.');
  await expect(page.getByTestId('counts-line')).toHaveCount(0);
  await expect(page.getByTestId('algorithm-parameters-changed')).toHaveCount(0);
  await shoot(section, '01-taxid-empty', browserName);

  // Typed: the line that downloads, with its in-place sentence; nothing was asked of the site.
  await storageStarted(page);
  await page.getByTestId(`param-${FLAG}-taxid`).fill('562');
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
  await expect(page.getByTestId('counts-download')).toBeVisible();
  await expect(page.getByTestId(`param-${FLAG}-field`)).toHaveClass(/changed/);
  await expect(page.getByTestId('algorithm-parameters-changed')).toHaveText('(1 changed)');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await shoot(section, '02-not-downloaded', browserName);
  expect(site.away).toEqual([]);
  expect(site.ranges).toEqual([]);

  // Typed digit by digit, each digit is an ID that the line looks up. The first digit makes a new line, which has drawn
  // no answer: it keeps no place, and Download appears once with the answer. Each later digit keeps the place of the
  // Download that the line drew last, hidden, so the sentence stays where it is (review r1 L5 and r2 N2 of #2023).
  const field = page.getByTestId(`param-${FLAG}-taxid`);
  await field.fill('');
  await expect(page.getByTestId('counts-line')).toHaveCount(0);
  await page.evaluate(recordLine);
  await field.pressSequentially('9');
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 9 from ftp.ncbi.nlm.nih.gov');
  await field.pressSequentially('606');
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 9606 from ftp.ncbi.nlm.nih.gov');
  const typed = await lineStates(page);
  expect(typed[0], JSON.stringify(typed)).toMatchObject({ text: LOOKING, place: false, loader: true });
  expect(typed[1], JSON.stringify(typed)).toMatchObject({ text: 'Downloads wmasker.obinary for 9 from ftp.ncbi.nlm.nih.gov', place: true, loader: false });
  expect(typed.slice(1).every((state) => state.place)).toBe(true);
  expect(typed.slice(2).map((state) => state.text)).toContain(LOOKING);
  expectSteady(typed.slice(1));
  // At 412 px an answer's words take two rows under the button and the look-up's would fit beside it: the line keeps the
  // height of its last answer while the next digit is looked up, so that the form below it does not rise and fall at each
  // digit (round 3 of #2023), and the words keep their row, where they went up and came back down at each digit.
  const wide = page.viewportSize()!;
  await page.setViewportSize({ width: 412, height: 844 });
  await field.fill('');
  await expect(page.getByTestId('counts-line')).toHaveCount(0);
  // IDs that this page has not looked up yet (an ID is looked up once).
  await field.pressSequentially('1');
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 1 from ftp.ncbi.nlm.nih.gov');
  await page.evaluate(recordLine);
  await field.pressSequentially('0090');
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 10090 from ftp.ncbi.nlm.nih.gov');
  const narrow = await lineStates(page);
  expect(narrow.map((state) => state.text)).toContain(LOOKING);
  expectSteady(narrow);
  // An answer and the next keystroke in one task, with no frame between them (a fast typist on a busy page): the line
  // keeps the height of the answer that it drew, which a ResizeObserver, called once a frame, never measured (review r3
  // L1 of #2023). The page types the "8" of 78 in the callback that sees the answer for 7.
  await field.fill('');
  await expect(page.getByTestId('counts-line')).toHaveCount(0);
  await page.evaluate(recordLine);
  await page.evaluate((box) => {
    const answer = 'Downloads wmasker.obinary for 7 from ftp.ncbi.nlm.nih.gov';
    const typist = new MutationObserver(() => {
      if (document.querySelector('[data-testid="counts-note"]')?.textContent !== answer) return;
      typist.disconnect();
      const input = document.querySelector<HTMLInputElement>(`[data-testid="${box}"]`)!;
      input.value = '78';
      input.dispatchEvent(new Event('input', { bubbles: true }));
    });
    typist.observe(document, { subtree: true, childList: true, characterData: true });
  }, `param-${FLAG}-taxid`);
  await field.pressSequentially('7');
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 78 from ftp.ncbi.nlm.nih.gov');
  const quick = await lineStates(page);
  const words = quick.map((state) => state.text).filter((text, at, all) => at === 0 || all[at - 1] !== text);
  expect(words, JSON.stringify(quick)).toEqual([
    LOOKING,
    'Downloads wmasker.obinary for 7 from ftp.ncbi.nlm.nih.gov',
    LOOKING,
    'Downloads wmasker.obinary for 78 from ftp.ncbi.nlm.nih.gov',
  ]);
  expectSteady(quick.slice(quick.findIndex((state) => state.text !== LOOKING)));
  await page.setViewportSize(wide);
  await field.fill('562');
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');

  // The box takes digits only; an ID of 0 is not one.
  await page.getByTestId(`param-${FLAG}-taxid`).fill('5a6x2');
  await expect(page.getByTestId(`param-${FLAG}-taxid`)).toHaveValue('562');
  await page.getByTestId(`param-${FLAG}-taxid`).fill('0');
  await expect(page.getByTestId(`param-${FLAG}-missing`)).toHaveText('Enter a taxonomy ID.');
  await page.getByTestId(`param-${FLAG}-taxid`).fill('562');

  // A search needs the counts: the line above Run says so, and Run says it too.
  await openFiles(page, 'query', [{ name: baseName(QUERY), text: read(QUERY) }]);
  await openFiles(page, 'subject', [{ name: baseName(SUBJECT), text: read(SUBJECT) }]);
  await submit(page);
  await expect(page.getByTestId('search-message')).toHaveText('Download the counts for 562.');
  await expect(page.getByTestId('run-1-option')).toHaveCount(0);

  // "Additional options" does not take the option twice.
  await page.getByTestId('param-extra').fill('-window_masker_taxid 9606');
  await expect(page.getByTestId('argv-validation')).toContainText('-window_masker_taxid is set in the form: Species-specific repeats filter for:');
  await page.getByTestId('param-extra').fill('');

  // The other way: a counts file of the user's own (WW1), which lets the ID go.
  await by.selectOption('file');
  await expect(page.getByTestId(`param-${FLAG}-taxid`)).toHaveCount(0);
  await expect(page.getByTestId('counts-line')).toHaveCount(0);
  await expect(page.getByTestId(`param-${FLAG}-missing`)).toHaveText('Choose the WindowMasker counts file.');
  await shoot(section, '03-counts-file', browserName);
  await by.selectOption('taxid');
  await expect(page.getByTestId(`param-${FLAG}-missing`)).toHaveText('Enter a taxonomy ID.');

  // Restore default search parameters, and unchecking, let the ID go.
  await page.getByTestId(`param-${FLAG}-taxid`).fill('562');
  await page.getByTestId('restore-defaults').click();
  await expect(checkbox).not.toBeChecked();
  await expect(page.getByTestId('counts-line')).toHaveCount(0);
  expect(site.away).toEqual([]);
});

test('Download keeps the counts in this browser; a search reads them; they load again without a request; Delete removes them', async ({ page, browserName }) => {
  const site = await stubSite(page);
  await openBlastn(page);
  const backend = await storageStarted(page);
  const section = page.getByRole('group', { name: 'Filters and Masking' });
  await typeTaxid(page);
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');

  // Nothing is asked until Download is pressed; the request is for the file's URL, with no Range. Pressed with nothing
  // saved, the ID is looked up again before the request: the line says that it looks for saved counts, never that it
  // opens them (dev said "Opening the saved counts…"; round 3 of #2023).
  await page.evaluate(recordLine);
  await page.getByTestId('counts-download').click();
  await lineSettled(note(page));
  await expect(note(page)).toHaveText(SAVED);
  const pressed = (await lineStates(page)).map((state) => state.text);
  expect(pressed, JSON.stringify(pressed)).toContain(LOOKING);
  expect(pressed, JSON.stringify(pressed)).not.toContain('Opening the saved counts…');
  expect(site.away).toEqual([URL]);
  expect(site.ranges).toEqual([undefined]);
  await expect(page.getByTestId('counts-delete')).toBeVisible();
  await shoot(section, '05-saved', browserName);

  // The search reads the saved counts.
  await setUpSearch(page);
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-argv')).toContainText(`-window_masker_taxid ${TAXID}`);
  const line = page.getByTestId('run-window-masker');
  await expect(line).toContainText(`${TAXID}: wmasker.obinary from ftp.ncbi.nlm.nih.gov (2026-10-01), 568.6 kB`);
  await expect(line).not.toContainText('SHA-256');
  await expect(line).toHaveAttribute('data-sha256', sha256(COUNTS));
  await expect(page.getByTestId('run-window-masker-url')).toHaveText(URL);
  // Both commands name the ID only: the page says where they look for the file.
  await expect(page.getByTestId('run-command-ncbi')).toContainText(new RegExp(`^blastn .*-window_masker_taxid ${TAXID} `));
  await expect(page.getByTestId('run-command-counts')).toHaveText(
    `Both commands read the WindowMasker counts from ${TAXID}/wmasker.obinary in the folder where you run them, or in WINDOW_MASKER_PATH if it is set.`,
  );
  await shoot(page.getByTestId('run-record'), '06-run-details', browserName);
  expect(site.away).toEqual([URL]);

  if (backend !== 'opfs') return; // Nothing lasts without OPFS: the next load downloads again.

  // After a reload the counts are found in the browser: no request, and the search runs. The new line has drawn no
  // answer, so it keeps no place while it looks the ID up: nothing of it moves when the saved copy shows (review r2 N2 of
  // #2023).
  await page.addInitScript(recordLine);
  await reload(page);
  await described(page);
  await storageStarted(page);
  await program(page, 'blastn');
  await openParameters(page);
  await typeTaxid(page);
  await lineSettled(note(page));
  await expect(note(page)).toHaveText(SAVED);
  const found = await lineStates(page);
  expect(found.map((state) => state.text)).toEqual([LOOKING, expect.stringMatching(SAVED)]);
  expect(found.some((state) => state.place)).toBe(false);
  expectSteady(found);
  await setUpSearch(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-window-masker')).toHaveAttribute('data-sha256', sha256(COUNTS));
  expect(site.away).toEqual([URL]);

  // Delete removes them: the sentence returns, and a search needs the download again.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('counts-delete').click();
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
  await expect(page.getByTestId('counts-delete')).toHaveCount(0);
  await submit(page);
  await expect(page.getByTestId('search-message')).toHaveText('Download the counts for 562.');
  const storage = await page.evaluate(async () => {
    const root = await navigator.storage.getDirectory();
    try {
      const directory = await root.getDirectoryHandle('windowmasker');
      const names: string[] = [];
      for await (const name of (directory as unknown as { keys(): AsyncIterable<string> }).keys()) names.push(name);
      return names;
    } catch {
      return [];
    }
  });
  expect(storage).toEqual([]);
});

/** Cuts the first download after `bytes` bytes of the body (the connection ended early), and waits for the line to end it. */
async function cutFirstDownload(page: Page, site: Site, bytes: number): Promise<void> {
  await typeTaxid(page);
  site.cutAt = bytes;
  await page.getByTestId('counts-download').click();
  await lineSettled(note(page));
}

/** Where the browser keeps nothing across sessions, a download that stopped leaves nothing to continue: the error, and Download again. */
async function expectNothingKept(page: Page): Promise<void> {
  await expect(page.getByTestId('counts-error')).toContainText('ftp.ncbi.nlm.nih.gov could not be reached');
  await expect(page.getByTestId('counts-download')).toBeVisible();
  await expect(page.getByTestId('counts-continue')).toHaveCount(0);
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
}

test('a download that stopped keeps what came; Continue asks for the rest with a Range and the file is the same', async ({ page, browserName }) => {
  const site = await stubSite(page);
  await openBlastn(page);
  const backend = await storageStarted(page);
  const section = page.getByRole('group', { name: 'Filters and Masking' });
  await cutFirstDownload(page, site, 200_000);
  if (backend !== 'opfs') return expectNothingKept(page);
  await expect(page.getByTestId('counts-error')).toContainText('ftp.ncbi.nlm.nih.gov could not be reached');
  // Read once, without a retry: the failure comes in the same change of the line as what was saved (CountsLoader.load).
  const partial = await note(page).textContent();
  expect(partial).toMatch(/^Downloaded \d+\.\d\u00a0kB of 568\.6\u00a0kB$/);
  await expect(page.getByTestId('counts-continue')).toBeVisible();
  await expect(page.getByTestId('counts-delete')).toBeVisible();
  await shoot(section, '04-partial', browserName);

  // The partial copy outlives a reload.
  await reload(page);
  await described(page);
  await storageStarted(page);
  await program(page, 'blastn');
  await openParameters(page);
  await typeTaxid(page);
  await lineSettled(note(page));
  await expect(note(page)).toHaveText(partial!);
  expect(site.ranges).toEqual([undefined]);

  // Continue: held, to show the progress; then the rest comes by Range from the saved byte. The part is known to be
  // saved, so the line says that it opens it first; it shows the progress once it has read the part.
  const saved = Number(/^Downloaded ([\d.]+)\u00a0kB/.exec(partial!)![1]) * 1000;
  let open!: () => void;
  site.gate = new Promise<void>((resolve) => (open = resolve));
  await page.evaluate(recordLine);
  await page.getByTestId('counts-continue').click();
  await lineSettled(note(page), HELD);
  await expect(note(page)).toHaveText(HELD);
  await expect(page.getByTestId('counts-cancel')).toBeVisible();
  await shoot(section, '03b-downloading', browserName);
  open();
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Saved in this browser (2026-10-01, 568.6 kB)');
  expect((await lineStates(page)).map((state) => state.text)).toContain('Opening the saved counts…');
  expect(site.ranges).toHaveLength(2);
  expect(site.ranges[1]).toMatch(/^bytes=\d+-$/);
  expect(Math.abs(Number(site.ranges[1]!.slice(6, -1)) - saved)).toBeLessThan(100);

  await setUpSearch(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-window-masker')).toHaveAttribute('data-sha256', sha256(COUNTS));
});

/** The BroadcastChannel whose message lets the Data worker open the site's storage (holdStorage). */
const STORAGE_GATE = 'losat-e2e-storage-gate';

/**
 * Holds the site's storage closed in the Data worker until openStorage: every `getDirectory()` it asks for, the session's
 * first, waits for a message on STORAGE_GATE. The session takes its lock, which the engine's describe and the reading of
 * a source wait for (DATA_WORKER_NEEDS), but neither reaches the storage nor starts, and the stores of saved copies stay
 * unopened: the browser opening the storage is the wait of a loaded Firefox (measured for #2010, line WUX,
 * 2026-12-09: the lock took at most 16 ms, the first `getDirectory()` up to 2.5 s). The worker is served with that wait in front of it, as private-window.spec.ts serves a
 * refused storage. Holding the Web Locks instead held the describe of a build with the engine (Web CI's browser-engine
 * jobs, 2026-12-09): its form never came.
 */
async function holdStorage(page: Page): Promise<void> {
  await page.context().route('**/assets/data-worker-*.js', async (route) => {
    const response = await route.fetch();
    const hold =
      `{ const gate = new Promise((resolve) => { const channel = new BroadcastChannel('${STORAGE_GATE}'); ` +
      'channel.onmessage = () => { channel.close(); resolve(); }; }); ' +
      'const open = StorageManager.prototype.getDirectory; ' +
      "if (typeof open === 'function') " +
      'StorageManager.prototype.getDirectory = function (...args) { return gate.then(() => open.apply(this, args)); }; }\n';
    await route.fulfill({ response, body: hold + (await response.text()) });
  });
}

async function openStorage(page: Page): Promise<void> {
  await page.evaluate((name) => {
    const channel = new BroadcastChannel(name);
    channel.postMessage('open');
    channel.close();
  }, STORAGE_GATE);
}

/** Records every text that the counts line's sentence has after each page load, read back by notesSeen. */
async function recordNotes(page: Page): Promise<void> {
  await page.addInitScript(() => {
    const seen: string[] = [];
    (globalThis as unknown as { __countsNotes: string[] }).__countsNotes = seen;
    new MutationObserver(() => {
      const text = document.querySelector('[data-testid="counts-note"]')?.textContent ?? undefined;
      if (text !== undefined && seen[seen.length - 1] !== text) seen.push(text);
    }).observe(document, { subtree: true, childList: true, characterData: true });
  });
}

const notesSeen = (page: Page): Promise<string[]> =>
  page.evaluate(() => (globalThis as unknown as { __countsNotes: string[] }).__countsNotes);

// Review r1 L3 of #2010 (line WUX, 2026-12-09): the line drew a copy that had not been looked up yet as "nothing saved"
// ("Downloads …" and Download) for as long as the browser took to open its storage after a page load (Firefox on a busy
// machine, load 28-52: a median of 1.4 s, up to 18 s). Typed before the storage opens, the ID's line says that it looks
// for saved counts, offers no button, and then shows what is saved, with no wrong sentence in between.
test('an ID typed before the storage opens: the line looks for saved counts, and never shows a saved copy as missing', async ({ page, browserName }) => {
  const site = await stubSite(page);
  await openBlastn(page);
  const backend = await storageStarted(page);
  const section = page.getByRole('group', { name: 'Filters and Masking' });
  let saved: string;
  if (backend === 'opfs') {
    await cutFirstDownload(page, site, 200_000);
    await expect(page.getByTestId('counts-continue')).toBeVisible();
    saved = (await note(page).textContent())!;
    expect(saved).toMatch(/^Downloaded \d+\.\d kB of 568\.6 kB$/);
  } else {
    // Nothing is kept across page loads: the line has nothing to show but the download.
    saved = 'Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov';
  }

  await holdStorage(page);
  await recordNotes(page);
  await reload(page);
  await described(page);
  await program(page, 'blastn');
  await openParameters(page);
  await typeTaxid(page);
  await expect(note(page)).toHaveText(LOOKING);
  // The storage has not opened: no storage status yet, so the ID was typed before it. The line is new after the page
  // load and has drawn no answer, so it keeps no button's place (review r2 N2 of #2023): the answer's button appears once.
  await expect(page.getByTestId('storage-status')).toHaveCount(0);
  await expect(page.getByTestId('counts-download')).toHaveCount(0);
  await expect(page.getByTestId('counts-continue')).toHaveCount(0);
  await expect(page.getByTestId('counts-delete')).toHaveCount(0);
  for (const width of [390, 1280]) {
    await page.setViewportSize({ width, height: 844 });
    await shoot(section, `05-opening-${width}`, browserName);
  }

  await openStorage(page);
  // A found copy waits for the session's check of the storage (saved-store.ts), which a loaded Firefox takes more than
  // an expect's 5 s to end once the storage opens: the line goes on saying "Looking for saved counts…" until then.
  await storageStarted(page);
  await lineSettled(note(page));
  await expect(note(page)).toHaveText(saved);
  await expect(page.getByTestId(backend === 'opfs' ? 'counts-continue' : 'counts-download')).toBeVisible();
  expect(await notesSeen(page)).toEqual([LOOKING, saved]);
  expect(site.ranges).toHaveLength(backend === 'opfs' ? 1 : 0);
});

// Two phone widths: "Deleting the saved counts…" fits beside Continue at 412 px in Chromium and Firefox, and at 390 px in
// Firefox 162 only (by 0.2 px of its 308 px line; in Chromium it is 1.2 px too wide; on Windows and macOS, which draw the
// button and the gap about 2 px narrower than Linux, it fitted in Chromium 159 too). It went up there from the part's own
// row. The third case is the widest page where the part's sentence is under Continue: the Delete's has the most room
// beside it there, however the system draws the font.
const WIDEST = 'the widest page where its sentence is under its button';
for (const where of ['390 px', '412 px', WIDEST]) {
  test(`Cancel stops the download and keeps what came; Delete removes it, and nothing opens it meanwhile (${where})`, async ({ page }) => {
    const site = await stubSite(page);
    await holdDeletes(page);
    await openBlastn(page);
    const backend = await storageStarted(page);
    await cutFirstDownload(page, site, 200_000);
    if (backend !== 'opfs') return expectNothingKept(page);
    await expect(page.getByTestId('counts-continue')).toBeVisible();
    // The part's line is two rows: Continue, then its sentence with Delete.
    const line = page.getByTestId('counts-line');
    const width = where === WIDEST ? await narrowUntilBelow(page, line) : parseInt(where, 10);
    await page.setViewportSize({ width, height: 844 });
    let open!: () => void;
    site.gate = new Promise<void>((resolve) => (open = resolve));
    await page.getByTestId('counts-continue').click();
    // Cancel is pressed on the held download, after the look-up of the saved part: pressed during the look-up, it would
    // drop the line before any request.
    await lineSettled(note(page), HELD);
    await expect(note(page)).toHaveText(HELD);
    await page.getByTestId('counts-cancel').click();
    await page.evaluate(recordLine);
    open();
    await lineSettled(note(page));
    await expect(note(page)).toHaveText(/^Downloaded \d+\.\d\u00a0kB of 568\.6\u00a0kB$/);
    await expect(page.getByTestId('counts-continue')).toBeVisible();
    // While Delete removes the part, the line says so and offers neither Continue nor Delete: Continue keeps its place,
    // hidden, and a press of it does nothing. Dev said "Opening the saved counts…" of the part being removed (review r3 L2
    // of #2023).
    const asked = site.ranges.length;
    expect(await sentenceBelow(line)).toBe(true);
    const answer = (await line.boundingBox())!.height;
    await deletes(page, 'hold', '562');
    await page.getByTestId('counts-delete').click();
    await expect(note(page)).toHaveText('Deleting the saved counts…');
    await expect(page.getByTestId('counts-delete')).toHaveCount(0);
    await expect(page.getByTestId('counts-continue')).toBeHidden();
    await page.getByTestId('counts-continue').dispatchEvent('click');
    await expect(note(page)).toHaveText('Deleting the saved counts…');
    // Nothing moves from the part's line to the Delete's: the line keeps its box (review r3 L1 of #2023).
    const states = await lineStates(page);
    const deleting = states.findIndex((state) => state.text === 'Deleting the saved counts…');
    expect(states[deleting - 1]?.text, JSON.stringify(states)).toMatch(/^Downloaded /);
    expect(states.map((state) => state.text)).not.toContain('Opening the saved counts…');
    expectSteady(states.slice(deleting - 1));
    // The kept height holds at the width it was taken at (review r4 L2 of #2023): turned to 1280 px, the line is one row
    // with no blank band under it; back at the first width it keeps the part's height and rows.
    await page.setViewportSize({ width: 1280, height: 844 });
    await expect.poll(() => sentenceBelow(line)).toBe(false);
    await expect.poll(() => bandBelow(line), { message: 'the blank band under the line at 1280 px' }).toBeLessThan(1);
    await page.setViewportSize({ width, height: 844 });
    await expect.poll(async () => Math.abs((await line.boundingBox())!.height - answer)).toBeLessThan(1);
    await expect.poll(() => sentenceBelow(line)).toBe(true);
    await deletes(page, 'release', '562');
    await lineSettled(note(page));
    await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
    expect(site.ranges).toHaveLength(asked);
    expect((await lineStates(page)).map((state) => state.text)).not.toContain('Opening the saved counts…');
  });
}

// Line WUX's item WMF-XTAB (open point (a) of review 4 of #2023): another tab heard of a Delete only once the counts
// were removed. Until then it showed the part with Continue and Delete, and Continue said "Opening the saved counts…" of
// the part being removed. Now it says what the deleting tab says from the time that tab's Delete holds the counts,
// offers nothing, and shows the counts as the storage has them once the Delete has ended, also when the deleting tab
// closes before it removed them.
for (const end of ['its removal ends', 'its tab closes'] as const) {
  test(`while another tab's Delete removes the saved counts, a tab offers and opens nothing of them, until ${end}`, async ({ context }) => {
    const a = await context.newPage();
    const b = await context.newPage();
    await holdDeletes(a);
    const siteA = await stubSite(a);
    const siteB = await stubSite(b);
    await openBlastn(a);
    test.skip((await storageStarted(a)) !== 'opfs', 'nothing is saved without OPFS');
    await cutFirstDownload(a, siteA, 200_000);
    await expect(a.getByTestId('counts-continue')).toBeVisible();
    const part = /^Downloaded \d+\.\d\u00a0kB of 568\.6\u00a0kB$/;
    await expect(note(a)).toHaveText(part);
    await openBlastn(b);
    await storageStarted(b);
    await typeTaxid(b);
    await expect(note(b)).toHaveText(part);
    await expect(b.getByTestId('counts-continue')).toBeVisible();
    await expect(b.getByTestId('counts-delete')).toBeVisible();
    await b.evaluate(recordLine);

    await deletes(a, 'hold', '562');
    await a.getByTestId('counts-delete').click();
    await expect(note(a)).toHaveText('Deleting the saved counts…');
    await expect(note(b)).toHaveText('Deleting the saved counts…');
    await expect(b.getByTestId('counts-delete')).toHaveCount(0);
    await expect(b.getByTestId('counts-continue')).toBeHidden();
    await b.getByTestId('counts-continue').dispatchEvent('click');
    await expect(note(b)).toHaveText('Deleting the saved counts…');
    if (end === 'its removal ends') {
      await deletes(a, 'release', '562');
      await expect(note(b)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
      await expect(b.getByTestId('counts-download')).toBeVisible();
    } else {
      // The closed tab's Data worker ends with it, and with it its hold of the counts, which it never removed.
      await a.close();
      await expect(note(b)).toHaveText(part);
      await expect(b.getByTestId('counts-continue')).toBeVisible();
      await expect(b.getByTestId('counts-delete')).toBeVisible();
    }
    const states = (await lineStates(b)).map((state) => state.text);
    expect(states, JSON.stringify(states)).not.toContain('Opening the saved counts…');
    expect(states, JSON.stringify(states)).not.toContain(LOOKING);
    expect(siteB.ranges).toEqual([]);
  });
}

test('a file that changed on the site (another Last-Modified) is downloaded again from its first byte', async ({ page }) => {
  const site = await stubSite(page);
  await openBlastn(page);
  const backend = await storageStarted(page);
  await cutFirstDownload(page, site, 200_000);
  if (backend !== 'opfs') return expectNothingKept(page);
  await expect(page.getByTestId('counts-continue')).toBeVisible();
  // The site has another file now.
  const changed = Buffer.concat([COUNTS, Buffer.from([1, 2, 3])]);
  site.file = changed;
  site.lastModified = 'Fri, 02 Oct 2026 08:00:00 GMT';
  await page.getByTestId('counts-continue').click();
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Saved in this browser (2026-10-02, 568.6 kB)');
  // The Range was refused by the other file's date; the file was asked again whole.
  expect(site.ranges.length).toBe(3);
  expect(site.ranges[1]).toMatch(/^bytes=\d+-$/);
  expect(site.ranges[2]).toBeUndefined();
  await setUpSearch(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-window-masker')).toHaveAttribute('data-sha256', sha256(changed));
  await expect(page.getByTestId('run-window-masker')).toContainText('(2026-10-02)');
});

test('a site with no counts for the ID, and one that fails, are named and leave the form as it was', async ({ page }) => {
  const site = await stubSite(page);
  await openBlastn(page);
  await storageStarted(page);
  await typeTaxid(page, 12345);
  await page.getByTestId('counts-download').click();
  await lineSettled(note(page));
  await expect(page.getByTestId('counts-error')).toHaveText('ftp.ncbi.nlm.nih.gov has no WindowMasker counts for 12345.');
  await expect(page.getByTestId('counts-download')).toBeVisible();
  // The message belongs to the ID it was for and leaves with it: while the next ID is looked up, the line keeps the box
  // of its answer (the button's place and the sentence), not the message's row, so nothing moves at that answer
  // (round 3 of #2023). Measured from the look-up on: the message leaves at the keystroke, with its ID (a browser can
  // record the line once more before it).
  await page.evaluate(recordLine);
  await typeTaxid(page, TAXID);
  await lineSettled(note(page));
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
  const retyped = await lineStates(page);
  const looking = retyped.findIndex((state) => state.text === LOOKING);
  expect(looking, JSON.stringify(retyped)).toBeGreaterThanOrEqual(0);
  expectSteady(retyped.slice(looking));
  site.status = 500;
  await page.getByTestId('counts-download').click();
  await lineSettled(note(page));
  await expect(page.getByTestId('counts-error')).toHaveText('ftp.ncbi.nlm.nih.gov answered HTTP 500: try again in a moment.');
  await expect(note(page)).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
  // Without a retry of its own: one request each.
  expect(site.away).toEqual(['https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/12345/wmasker.obinary', URL]);
  await page.getByTestId('counts-download').click();
  await lineSettled(note(page));
  await expect(note(page)).toHaveText(SAVED);
});

test.describe('the engine and the native CLI', () => {
  test.skip(!BUILD_HAS_ENGINE, 'needs the engine build (LOSAT_WEB_REACTORS)');
  test.skip(NATIVE === undefined, NO_NATIVE_REASON);

  test('a search with the downloaded counts gives the bytes of the native CLI that reads <dir>/562/wmasker.obinary; a Continue gives the same bytes', async ({ page }, testInfo) => {
    // The native CLI runs the argv that the application builds, with the counts where WINDOW_MASKER_PATH names.
    const directory = testInfo.outputPath('native');
    mkdirSync(join(directory, 'wm', String(TAXID)), { recursive: true });
    copyFileSync(join(REPOSITORY, COUNTS_PATH), join(directory, 'wm', String(TAXID), 'wmasker.obinary'));
    for (const path of [QUERY, SUBJECT]) copyFileSync(join(REPOSITORY, path), join(directory, baseName(path)));
    const native = nativeExpectation(
      ['blastn', '-query', baseName(QUERY), '-subject', baseName(SUBJECT), '-task', 'blastn', '-window_masker_taxid', String(TAXID)],
      directory,
      { WINDOW_MASKER_PATH: join(directory, 'wm') },
    );

    const site = await stubSite(page);
    await openBlastn(page);
    const backend = await storageStarted(page);
    // A download that stopped and was continued (where the browser keeps it), or one download.
    if (backend === 'opfs') {
      await cutFirstDownload(page, site, 200_000);
      await expect(page.getByTestId('counts-continue')).toBeVisible();
      await page.getByTestId('counts-continue').click();
    } else {
      await typeTaxid(page);
      await page.getByTestId('counts-download').click();
    }
    await lineSettled(note(page));
    await expect(note(page)).toHaveText(SAVED);
    await setUpSearch(page);
    const threads = page.getByTestId('threads');
    await threads.selectOption('1');
    for (const [run, expected] of [[1, 'read'], [2, 'kept']] as const) {
      await submit(page);
      await waitStatus(page, run, 'completed');
      const { outputs, warnings } = await storedOutputs(page, run);
      expect({ run, 0: sha256(outputs[0]), 6: sha256(outputs[6]), 7: sha256(outputs[7]) }).toEqual({ run, 0: native.sha256[0], 6: native.sha256[6], 7: native.sha256[7] });
      expect(sha256(warnings), `run ${run}: the warnings`).toBe(native.stderrSha256);
      const line = page.getByTestId('run-window-masker');
      await expect(line).toHaveAttribute('data-retained', expected === 'kept' ? 'true' : 'false');
      await page.getByTestId('tab-search').click();
    }
  });
});
