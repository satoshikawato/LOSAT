// Line WF-2 (docs/web/fetch_design.md §9): "Example" downloads a mode's subject set only when the
// user presses it, puts the set in the subject list and the mode's query in the query box, and
// keeps the set in this browser (OPFS examples/), so that the next time it loads without a
// request. The download hosts are stubbed with routes at their real addresses, so the page runs
// under the deployed CSP (public/_headers connect-src); the tests count every request that
// leaves the site. Line WF-3: the saved copy goes to a folder that the user picks (Chromium; the
// picker is stubbed with a folder of OPFS) or to the browser's download (Firefox). The engine's
// decoders inflate a gzip body in the Data worker (swebok-improve SW8 D2): the engine build gets the
// set as two gzip members (as `cat a.gz b.gz` writes it, which the browsers' DecompressionStream
// refused), and a build without the engine, which has no decoder, gets it already decoded on the way.
import { readFileSync } from 'node:fs';
import { gzipSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { exampleById, exampleQuery } from '../../src/domain/examples';
import { BUILD_HAS_ENGINE } from './support/browser';
import { bandBelow, deletes, holdDeletes, narrowUntilBelow, sentenceBelow } from './support/delete-gate';
import { lineSettled, workEnded } from './support/download-line';
import { reload } from './support/navigate';
import { E2E_ORIGIN } from './support/origin';
import { openSearch, program, settled } from './support/search';

const SIXTEEN_S = exampleById('refseq-16s-bacteria');
const FIRST = '>NR_102783.2 Bacillus subtilis 16S\nACGTACGTACGTACGTACGT\n';
const SET = `${FIRST}>NR_114042.1 Escherichia coli 16S\nACGTTCGTACGTACGTTCGT\n`;
const HOSTS = /^https:\/\/(?:ftp\.ncbi\.nlm\.nih\.gov|rest\.uniprot\.org)\//;

/**
 * Stubs the download hosts (the 16S set as gzip, or the bytes given; UniProt with a 500), and
 * returns the requests that leave the site.
 */
async function stubHosts(page: Page, body?: Buffer): Promise<string[]> {
  const away: string[] = [];
  page.on('request', (request) => {
    const url = request.url();
    if (/^https?:/.test(url) && !url.startsWith(E2E_ORIGIN)) away.push(url);
  });
  const gz = body ?? (BUILD_HAS_ENGINE ? Buffer.concat([gzipSync(FIRST), gzipSync(SET.slice(FIRST.length))]) : Buffer.from(SET));
  await page.route(HOSTS, async (route) => {
    const url = route.request().url();
    if (url === SIXTEEN_S.url) {
      await route.fulfill({
        status: 200,
        contentType: 'application/x-gzip',
        headers: {
          'Access-Control-Allow-Origin': '*',
          'Content-Length': String(gz.length),
          'Last-Modified': 'Tue, 27 Oct 2026 12:04:14 GMT',
        },
        body: gz,
      });
    } else {
      await route.fulfill({ status: 500, headers: { 'Access-Control-Allow-Origin': '*' }, body: 'Error messages\nInternal server error' });
    }
  });
  return away;
}

/**
 * Records every text that the element `id` has (globalThis.__notes), read back by notesSeen: from now on in the page
 * (page.evaluate), or after each page load (recordNotes).
 */
function noteRecorder(id: string): void {
  const seen: string[] = [];
  (globalThis as unknown as { __notes: string[] }).__notes = seen;
  new MutationObserver(() => {
    const text = document.querySelector(`[data-testid="${id}"]`)?.textContent ?? undefined;
    if (text !== undefined && seen[seen.length - 1] !== text) seen.push(text);
  }).observe(document, { subtree: true, childList: true, characterData: true });
}

/** Records every text that the element `testId` has after each page load, read back by notesSeen. */
async function recordNotes(page: Page, testId: string): Promise<void> {
  await page.addInitScript(noteRecorder, testId);
}

const notesSeen = (page: Page): Promise<string[]> => page.evaluate(() => (globalThis as unknown as { __notes: string[] }).__notes);

/** Where the parts of an Example set's row stand in one drawn state, in px, as placeRecorder takes it. */
interface RowState {
  readonly words: string;
  /**
   * The row, whose first item is the set's button, from the top left of the whole Example line. Not the button itself: it
   * is drawn a little smaller while it is pressed.
   */
  readonly rowX: number;
  readonly rowY: number;
  /** The words beside or under the button, from the row's top left. */
  readonly wordsX: number;
  readonly wordsY: number;
  /** The row's size; the list is as wide as its widest row. */
  readonly width: number;
  readonly height: number;
  /** The left edge of the "?" after the list, and the height of the whole line, where the page goes on. */
  readonly help: number;
  readonly line: number;
}

/** Records each drawn state of the row of the set `id` from now on, the present one first; read back by rowStates. */
function placeRecorder(id: string): void {
  const seen: RowState[] = [];
  (globalThis as unknown as { __rows: RowState[] }).__rows = seen;
  const take = (): void => {
    const box = (selector: string) => document.querySelector(selector)?.getBoundingClientRect();
    const [line, help] = [box('[data-testid="example-line"]'), box('[data-testid="example-line"] .help-tip')];
    const [row, note] = ['row', 'note'].map((part) => box(`[data-testid="example-${id}-${part}"]`));
    if (line === undefined || help === undefined || row === undefined || note === undefined) return;
    const state: RowState = {
      words: document.querySelector(`[data-testid="example-${id}-note"]`)?.textContent ?? '',
      rowX: row.left - line.left,
      rowY: row.top - line.top,
      wordsX: note.left - row.left,
      wordsY: note.top - row.top,
      width: row.width,
      height: row.height,
      help: help.left - line.left,
      line: line.height,
    };
    if (JSON.stringify(seen[seen.length - 1]) !== JSON.stringify(state)) seen.push(state);
  };
  take();
  new MutationObserver(take).observe(document, { subtree: true, childList: true, characterData: true, attributes: true });
}

const rowStates = (page: Page): Promise<RowState[]> => page.evaluate(() => (globalThis as unknown as { __rows: RowState[] }).__rows);

const PLACES = ['rowX', 'rowY', 'wordsX', 'wordsY', 'width', 'height', 'help', 'line'] as const;

/** None of `places` moves across `states` (by a px or more). */
function expectStill(states: readonly RowState[], places: readonly (typeof PLACES)[number][] = PLACES): void {
  for (const place of places) {
    const at = states.map((state) => state[place]);
    expect(Math.max(...at) - Math.min(...at), `${place}: ${JSON.stringify(states)}`).toBeLessThan(1);
  }
}

test('an Example downloads its set only when asked; the saved copy loads again without a request; Delete removes it', async ({
  page,
}) => {
  const away = await stubHosts(page);
  await openSearch(page);
  const backend = await page.getByTestId('storage-status').getAttribute('data-backend');
  console.log(`examples on the ${backend} store`);
  const note = page.getByTestId('example-refseq-16s-bacteria-note');
  await lineSettled(note);
  await expect(note).toHaveText('Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov');
  await lineSettled(page.getByTestId('example-refseq-its-fungi-note'));
  await expect(page.getByTestId('example-refseq-its-fungi-note')).toHaveText('Downloads 3.0 MB from ftp.ncbi.nlm.nih.gov');
  await page.getByTestId('query-input').fill('>old\nACGT\n');
  expect(away).toEqual([]);

  // Pressed with nothing saved, the set is looked up again before it downloads: the line says that it looks for a saved
  // copy, never that it opens one (dev said "Opening the saved copy…"; round 3 of #2023).
  await page.evaluate(noteRecorder, 'example-refseq-16s-bacteria-note');
  await page.getByTestId('example-refseq-16s-bacteria').click();
  await lineSettled(note);
  await expect(page.getByTestId('query-input')).toHaveValue(exampleQuery(SIXTEEN_S, 'blastn'));
  await expect(page.getByTestId('subject-source-0')).toContainText('bacteria.16SrRNA.fna', { timeout: 60_000 });
  await settled(page, 'subject');
  await expect(page.getByTestId('subject-source-0-summary')).toHaveText('2 records · 40 nt');
  expect(away).toEqual([SIXTEEN_S.url]);
  const pressed = await notesSeen(page);
  expect(pressed, JSON.stringify(pressed)).toContain('Looking for a saved copy…');
  expect(pressed, JSON.stringify(pressed)).not.toContain('Opening the saved copy…');
  if (backend !== 'opfs') {
    // Nothing lasts without OPFS: the sentence stays, and the next load downloads again.
    await expect(note).toHaveText('Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov');
    return;
  }
  await expect(note).toHaveText('Saved in this browser (2026-10-27, 111 bytes)');

  // After a page load the line looks the saved copy up: until the storage answers, it says that it looks for a saved copy
  // (true whether one is found or not; review r2 N1 of #2023), and it never reads as if nothing were saved ("Downloads
  // 8.0 MB …" without Delete; review r1 M1 of #2023, 2026-12-14).
  // A found copy waits for the session's check of the storage, which the storage status follows (saved-store.ts).
  await recordNotes(page, 'example-refseq-16s-bacteria-note');
  await reload(page);
  await page.getByTestId('storage-status').getAttribute('data-backend');
  await lineSettled(note);
  await expect(note).toHaveText('Saved in this browser (2026-10-27, 111 bytes)');
  // The texts as they are: the size and its unit are joined by a no-break space, which toHaveText reads as a space.
  expect(await notesSeen(page)).toEqual(['Looking for a saved copy…', 'Saved in this browser (2026-10-27, 111\u00a0bytes)']);
  // Pressed with the copy known to be saved, the line says that it opens it.
  await page.getByTestId('example-refseq-16s-bacteria').click();
  await lineSettled(note);
  await settled(page, 'subject');
  await expect(page.getByTestId('subject-source-0')).toContainText('bacteria.16SrRNA.fna', { timeout: 60_000 });
  expect(away).toEqual([SIXTEEN_S.url]);
  expect((await notesSeen(page)).slice(2)).toContain('Opening the saved copy…');

  await page.getByTestId('example-refseq-16s-bacteria-delete').click();
  await lineSettled(note);
  await expect(note).toHaveText('Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov');
  await expect(page.getByTestId('subject-source-0')).toHaveCount(0);
  await expect(page.getByTestId('example-refseq-16s-bacteria-delete')).toHaveCount(0);
});

// Review r3 L2 of #2023: a set pressed while its Delete ran said "Opening the saved copy…" of the copy being removed
// (dev too), with Save and Delete still offered. While a Delete runs the row says so and offers neither. At 412 px the
// saved set's row wraps: it keeps its height while the Delete runs, so that the rows below do not rise at the Delete
// and fall back at its answer; that height holds only at the width it was taken at (review r4 L2: a page turned during
// a Delete kept a blank band under the row). The words keep their row too: in pages of 410 to 520 px "Deleting the
// saved copy…" fits beside the set's button and the saved copy's sentence does not, and the words went up. The set's
// button cannot be pressed meanwhile: pressed, it showed "Deleting the saved copy…" with a Cancel that stopped the
// press, not the Delete (review r4 L1). The second case is the widest page where the words are under the button: the
// Delete's have the most room beside it there, however the system draws the font.
const WIDEST = 'the widest page where its words are under its button';
for (const where of ['412 px', WIDEST]) {
  test(`while its Delete runs, a set cannot be pressed and never says that it opens the copy being removed (${where})`, async ({ page }) => {
    await holdDeletes(page);
    const away = await stubHosts(page);
    await page.setViewportSize({ width: 412, height: 844 });
    await openSearch(page);
    test.skip((await page.getByTestId('storage-status').getAttribute('data-backend')) !== 'opfs', 'nothing is saved without OPFS');
    const id = SIXTEEN_S.id;
    const note = page.getByTestId(`example-${id}-note`);
    const row = page.getByTestId(`example-${id}-row`);
    const set = page.getByTestId(`example-${id}`);
    await set.click();
    await lineSettled(note);
    await settled(page, 'subject');
    await expect(note).toHaveText('Saved in this browser (2026-10-27, 111 bytes)');
    const width = where === WIDEST ? await narrowUntilBelow(page, row) : 412;
    expect(await sentenceBelow(row)).toBe(true);
    const answer = (await row.boundingBox())!.height;
    const place = (await note.boundingBox())!;

    await deletes(page, 'hold', id);
    await page.evaluate(noteRecorder, `example-${id}-note`);
    await page.getByTestId(`example-${id}-delete`).click();
    await expect(note).toHaveText('Deleting the saved copy…');
    await expect(page.getByTestId(`example-${id}-save`)).toHaveCount(0);
    await expect(page.getByTestId(`example-${id}-delete`)).toHaveCount(0);
    const deleting = (await row.boundingBox())!.height;
    console.log(`the row at ${width} px: ${answer} px with the saved copy, ${deleting} px while its Delete runs`);
    expect(Math.abs(deleting - answer)).toBeLessThan(1);
    // The words stay where the saved copy's stood (ExampleLine.vue, kept).
    const words = (await note.boundingBox())!;
    expect(Math.abs(words.x - place.x), `${words.x} for ${place.x}`).toBeLessThan(1);
    expect(Math.abs(words.y - place.y), `${words.y} for ${place.y}`).toBeLessThan(2);

    // Turned to 1280 px, the row is one row high with no blank band under it; back at the first width it keeps
    // the answer's height and the words' row.
    await page.setViewportSize({ width: 1280, height: 844 });
    await expect.poll(() => sentenceBelow(row)).toBe(false);
    await expect.poll(() => bandBelow(row), { message: 'the blank band under the row at 1280 px' }).toBeLessThan(1);
    await page.setViewportSize({ width, height: 844 });
    await expect.poll(async () => Math.abs((await row.boundingBox())!.height - answer)).toBeLessThan(1);
    await expect.poll(() => sentenceBelow(row)).toBe(true);

    // Pressed, with the mouse or the keyboard, the set does nothing: no load, no Cancel.
    await expect(set).toHaveAttribute('aria-disabled', 'true');
    await set.click({ force: true });
    await set.focus();
    await page.keyboard.press('Enter');
    await expect(page.getByTestId(`example-${id}-cancel`)).toHaveCount(0);
    await expect(note).toHaveText('Deleting the saved copy…');
    await deletes(page, 'release', id);
    await lineSettled(note);
    await expect(note).toHaveText('Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov');
    await expect(set).not.toHaveAttribute('aria-disabled');
    const seen = await notesSeen(page);
    expect(seen, JSON.stringify(seen)).not.toContain('Opening the saved copy…');
    expect(seen, JSON.stringify(seen)).not.toContain('Looking for a saved copy…');
    expect(away).toEqual([SIXTEEN_S.url]);
  });
}

// From a press or a Delete to the answer, the row only grows, for a sentence longer than the ones before it
// (ExampleLine.vue, kept): nothing moves while a saved copy is opened or deleted, and at 412 px the words of a download
// stay where they are too (at 600 px its longer sentences still move the list under "Example", once). On dev (2026-12-21)
// the words went up beside the button and back at 412 px, and at 600 px the whole list went up beside "Example" and back
// under it: at a press of a saved set, twice in a second.
for (const width of [412, 600]) {
  test(`until a set's answer its row never shrinks, and nothing moves while a saved copy is opened or deleted (${width} px)`, async ({ page }) => {
    await holdDeletes(page);
    await stubHosts(page);
    await page.setViewportSize({ width, height: 844 });
    await openSearch(page);
    const backend = await page.getByTestId('storage-status').getAttribute('data-backend');
    const id = SIXTEEN_S.id;
    const note = page.getByTestId(`example-${id}-note`);
    const remove = page.getByTestId(`example-${id}-delete`);
    const offer = 'Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov';
    await lineSettled(note);
    await expect(note).toHaveText(offer);

    await page.evaluate(placeRecorder, id);
    await page.getByTestId(`example-${id}`).click();
    await lineSettled(note);
    await settled(page, 'subject');
    await expect(note).toHaveText(backend === 'opfs' ? /^Saved in this browser/ : offer);
    const download = await rowStates(page);
    const waiting = download.slice(0, -1);
    expect(waiting.map((state) => state.words), JSON.stringify(download)).toContain('Looking for a saved copy…');
    for (const [i, state] of waiting.entries()) {
      const before = waiting[i - 1];
      if (before === undefined) continue;
      expect(state.width - before.width, JSON.stringify(download)).toBeGreaterThan(-1);
      expect(state.height - before.height, JSON.stringify(download)).toBeGreaterThan(-1);
    }
    // At 412 px every sentence of a download stands on the row under the button.
    if (width === 412) expectStill(download, ['rowX', 'rowY', 'wordsX', 'wordsY']);
    if (backend !== 'opfs') return;

    // A saved copy opened again: the same sentence before and after, and nothing moves between.
    await page.evaluate(placeRecorder, id);
    await page.getByTestId(`example-${id}`).click();
    await expect.poll(async () => (await rowStates(page)).map((state) => state.words)).toContain('Opening the saved copy…');
    await lineSettled(note);
    await settled(page, 'subject');
    await expect(remove).toHaveCount(1);
    expectStill(await rowStates(page));

    await deletes(page, 'hold', id);
    await page.evaluate(placeRecorder, id);
    await remove.click();
    await expect(note).toHaveText('Deleting the saved copy…');
    expectStill(await rowStates(page));
    await deletes(page, 'release', id);
    await lineSettled(note);
    await expect(note).toHaveText(offer);
  });
}

test('a failed download names the site and the status and leaves the boxes as they were', async ({ page }) => {
  const away = await stubHosts(page);
  await openSearch(page);
  await program(page, 'blastp');
  await lineSettled(page.getByTestId('example-uniprot-ecoli-k12-note'));
  await expect(page.getByTestId('example-uniprot-ecoli-k12-note')).toHaveText('Downloads 981.2 kB from rest.uniprot.org');
  await lineSettled(page.getByTestId('example-pdbaa-note'));
  await expect(page.getByTestId('example-pdbaa-note')).toHaveText('Downloads 36.8 MB from ftp.ncbi.nlm.nih.gov');
  // toHaveText reads a no-break space as a space; the size and its unit are joined by one (line WQA's sweep, D9, 2026-11-19).
  expect(await page.getByTestId('example-pdbaa-note').textContent()).toBe('Downloads 36.8\u00a0MB from ftp.ncbi.nlm.nih.gov');
  await page.getByTestId('query-input').fill('>old\nMKV\n');
  await page.getByTestId('example-uniprot-ecoli-k12').click();
  await lineSettled(page.getByTestId('example-uniprot-ecoli-k12-note'));
  await expect(page.getByTestId('example-error')).toHaveText('rest.uniprot.org answered HTTP 500: try again in a moment.');
  await expect(page.getByTestId('query-input')).toHaveValue('>old\nMKV\n');
  await expect(page.getByTestId('subject-source-0')).toHaveCount(0);
  expect(away).toEqual([exampleById('uniprot-ecoli-k12').url]);
});

test("a damaged gzip body names the site and the engine's sentence, and leaves the boxes as they were", async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, "the engine's decoders inflate the set (engine build)");
  const gz = gzipSync(SET);
  const away = await stubHosts(page, gz.subarray(0, gz.length >> 1));
  await openSearch(page);
  await page.getByTestId('query-input').fill('>old\nACGT\n');
  await page.getByTestId('example-refseq-16s-bacteria').click();
  await lineSettled(page.getByTestId('example-refseq-16s-bacteria-note'));
  await expect(page.getByTestId('example-error')).toHaveText(
    "The file from ftp.ncbi.nlm.nih.gov could not be decompressed ('bacteria.16SrRNA.fna.gz' is named .gz but is not gzip data (incomplete deflate stream); LOSAT reads a file named .gz through gzip).",
  );
  await expect(page.getByTestId('query-input')).toHaveValue('>old\nACGT\n');
  await expect(page.getByTestId('subject-source-0')).toHaveCount(0);
  expect(away).toEqual([SIXTEEN_S.url]);
});

test('Delete in one tab removes the subject source made from the copy in another tab', async ({ context }) => {
  const a = await context.newPage();
  const b = await context.newPage();
  await stubHosts(a);
  await stubHosts(b);
  await openSearch(a);
  test.skip((await a.getByTestId('storage-status').getAttribute('data-backend')) !== 'opfs', 'nothing is saved without OPFS');
  await a.getByTestId('example-refseq-16s-bacteria').click();
  await lineSettled(a.getByTestId('example-refseq-16s-bacteria-note'));
  await settled(a, 'subject');
  await openSearch(b);
  await lineSettled(b.getByTestId('example-refseq-16s-bacteria-note'));
  await expect(b.getByTestId('example-refseq-16s-bacteria-note')).toHaveText('Saved in this browser (2026-10-27, 111 bytes)');
  await b.getByTestId('example-refseq-16s-bacteria-delete').click();
  await lineSettled(b.getByTestId('example-refseq-16s-bacteria-note'));
  await expect(a.getByTestId('subject-source-0')).toHaveCount(0);
  await expect(a.getByTestId('example-refseq-16s-bacteria-note')).toHaveText('Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov');
});

// Line WUX's item WMF-XTAB (open point (a) of review 4 of #2023): another tab heard of a Delete only once the copy was
// removed. Until then it said "Saved in this browser …" with Save and Delete, and a press of the set opened the copy
// being removed. Now it says what the deleting tab says from the time that tab's Delete holds the copy, drops its source
// of the copy, offers nothing, and shows the copy as the storage has it once the Delete has ended, also when the deleting
// tab closes before it removed the copy.
for (const end of ['its removal ends', 'its tab closes'] as const) {
  test(`while another tab's Delete removes the saved copy, a tab offers and opens nothing of it, until ${end}`, async ({ context }) => {
    const a = await context.newPage();
    const b = await context.newPage();
    await holdDeletes(a);
    await stubHosts(a);
    const away = await stubHosts(b);
    await openSearch(a);
    test.skip((await a.getByTestId('storage-status').getAttribute('data-backend')) !== 'opfs', 'nothing is saved without OPFS');
    const id = SIXTEEN_S.id;
    await a.getByTestId(`example-${id}`).click();
    await settled(a, 'subject');
    await openSearch(b);
    const note = b.getByTestId(`example-${id}-note`);
    const set = b.getByTestId(`example-${id}`);
    await expect(note).toHaveText('Saved in this browser (2026-10-27, 111 bytes)');
    await set.click();
    await settled(b, 'subject');
    await expect(b.getByTestId('subject-source-0')).toHaveCount(1);
    await b.evaluate(noteRecorder, `example-${id}-note`);

    await deletes(a, 'hold', id);
    await a.getByTestId(`example-${id}-delete`).click();
    await expect(a.getByTestId(`example-${id}-note`)).toHaveText('Deleting the saved copy…');
    await expect(note).toHaveText('Deleting the saved copy…');
    await expect(b.getByTestId('subject-source-0')).toHaveCount(0);
    await expect(b.getByTestId(`example-${id}-save`)).toHaveCount(0);
    await expect(b.getByTestId(`example-${id}-delete`)).toHaveCount(0);
    // Pressed, with the mouse or the keyboard, the set does nothing: no load, no Cancel.
    await expect(set).toHaveAttribute('aria-disabled', 'true');
    await set.click({ force: true });
    await set.focus();
    await b.keyboard.press('Enter');
    await expect(b.getByTestId(`example-${id}-cancel`)).toHaveCount(0);
    await expect(note).toHaveText('Deleting the saved copy…');
    if (end === 'its removal ends') {
      await deletes(a, 'release', id);
      await expect(note).toHaveText('Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov');
    } else {
      // The closed tab's Data worker ends with it, and with it its hold of the copy, which it never removed.
      await a.close();
      await expect(note).toHaveText('Saved in this browser (2026-10-27, 111 bytes)');
      await expect(b.getByTestId(`example-${id}-delete`)).toBeVisible();
    }
    await expect(set).not.toHaveAttribute('aria-disabled');
    await expect(b.getByTestId('subject-source-0')).toHaveCount(0);
    const seen = await notesSeen(b);
    expect(seen, JSON.stringify(seen)).not.toContain('Opening the saved copy…');
    expect(seen, JSON.stringify(seen)).not.toContain('Looking for a saved copy…');
    expect(away).toEqual([]);
  });
}

test("the saved copy goes to a folder that the user picks, or to the browser's download, without a request", async ({ page }) => {
  const away = await stubHosts(page);
  // The folder picker cannot be driven: where the browser has one, it picks the folder "picked" of OPFS,
  // and refuses as the real one does when the click's activation has passed.
  await page.addInitScript(() => {
    const target = window as { showDirectoryPicker?: unknown };
    if (typeof target.showDirectoryPicker === 'function') {
      target.showDirectoryPicker = async () => {
        if (!navigator.userActivation.isActive) {
          throw new DOMException('Must be handling a user gesture to show a file picker.', 'SecurityError');
        }
        return (await navigator.storage.getDirectory()).getDirectoryHandle('picked', { create: true });
      };
    }
  });
  await openSearch(page);
  test.skip((await page.getByTestId('storage-status').getAttribute('data-backend')) !== 'opfs', 'nothing is saved without OPFS');
  const folders = await page.evaluate(() => typeof (window as { showDirectoryPicker?: unknown }).showDirectoryPicker === 'function');
  console.log(`the copy goes to ${folders ? 'a folder' : 'the download'}`);
  await page.getByTestId('example-refseq-16s-bacteria').click();
  await lineSettled(page.getByTestId('example-refseq-16s-bacteria-note'));
  await settled(page, 'subject');
  const save = page.getByTestId('example-refseq-16s-bacteria-save');
  if (folders) {
    await expect(save).toHaveText('Save to folder…');
    await save.click();
    // The copy is written while Save and Delete are aria-disabled, from the press until the change that draws the note.
    // The row is waited on, not Save: a copy found gone takes Save off the row, and the note below still fails at once.
    await workEnded(page.getByTestId('example-refseq-16s-bacteria-row').filter({ hasNot: page.locator('[aria-disabled]') }));
    await expect(page.getByTestId('example-note')).toHaveText('Saved bacteria.16SrRNA.fna in picked.');
    const written = await page.evaluate(async () => {
      const folder = await (await navigator.storage.getDirectory()).getDirectoryHandle('picked');
      return (await (await folder.getFileHandle('bacteria.16SrRNA.fna')).getFile()).text();
    });
    expect(written).toBe(SET);
  } else {
    await expect(save).toHaveText('Download');
    const [download] = await Promise.all([page.waitForEvent('download'), save.click()]);
    expect(download.suggestedFilename()).toBe('bacteria.16SrRNA.fna');
    expect(readFileSync(await download.path(), 'utf8')).toBe(SET);
  }
  expect(away).toEqual([SIXTEEN_S.url]);
});
