// Chosen files on a network share that does not answer: "Run LOSAT" has a way out of the wait for one that the search takes, waits
// for no other, and a file that the form lets go keeps no place that a later one needs. "Edit Search" and "Load settings" have such
// a way out, too (tests/unit/start-cancel.test.ts, edit-search-cancel.test.ts and load-settings-cancel.test.ts have each input).
import { gzipSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { tabForward } from './support/keyboard';
import { openParameters, openSearch, paste, pickRun, program, submit, waitStatus } from './support/search';
import { test } from './support/test';

test.setTimeout(120_000);

const QUERY = '>q1\nTTGACCGATCAAGGCATTACGGTTGACCGATCAAGGCATTACGG\n>q2\nGGCATTACGGTTGACCGATCAAGGCATTACGGTTGACCGATCAA\n';

/** The readings of a file whose name starts with "dead", on the page and in the Data worker, wait until `answer`. */
const DEAD_FILES = `(() => {
  const parts = new WeakSet();
  const isDead = (blob) => (blob instanceof File && blob.name.startsWith('dead')) || parts.has(blob);
  const answered = new Promise((resolve) => { new BroadcastChannel('share').onmessage = resolve; });
  const { arrayBuffer, slice } = Blob.prototype;
  Blob.prototype.slice = function (...range) { const part = slice.apply(this, range); if (isDead(this)) parts.add(part); return part; };
  Blob.prototype.arrayBuffer = async function () { if (isDead(this)) await answered; return arrayBuffer.call(this); };
})();`;

async function openWithDeadFiles(page: Page): Promise<void> {
  // A listener that stays keeps Firefox's own file dialog away, as settings.spec.ts says.
  page.on('filechooser', () => undefined);
  await page.addInitScript(DEAD_FILES);
  await page.context().route(/\/assets\/data-worker-[^/]*\.js/, async (route) => {
    const response = await route.fetch();
    await route.fulfill({ response, body: `${DEAD_FILES}\n${await response.text()}` });
  });
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
}
const answer = (page: Page) => page.evaluate(() => new BroadcastChannel('share').postMessage('answers'));

/** A file for `setInputFiles`; one of the disk would add nothing, since its readings are the ones held. */
const file = (name: string, content: string | Buffer) => ({ name, mimeType: 'application/octet-stream', buffer: Buffer.from(content) });

async function fitsBothWidths(page: Page): Promise<void> {
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    expect(await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth), `overflow at ${width}`).toBe(false);
    expect(await axeViolations(page, ['main']), `axe at ${width}`).toEqual([]);
  }
}

test('Cancel beside "Starting…" ends the start of a search whose file lies on a share that does not answer', async ({ page }) => {
  await openWithDeadFiles(page);
  await page.getByTestId('subject-files').setInputFiles(file('dead.fa', QUERY));
  const card = page.getByTestId('subject-source-0');
  await expect(card).toHaveAttribute('data-status', 'indexing');
  const run = page.getByTestId('run-losat');
  const cancel = page.getByTestId('start-cancel');
  await run.scrollIntoViewIfNeeded();
  const place = await run.boundingBox();
  await run.click();
  await expect(cancel).toHaveText('Cancel');
  await expect(run).toHaveText('Starting…');
  expect(await run.boundingBox(), 'Cancel moves no button').toEqual(place);
  await fitsBothWidths(page);
  await run.focus();
  await tabForward(page);
  await expect(cancel).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(cancel).toHaveCount(0);
  await expect(run).toBeFocused();
  await expect(run).toHaveText('Run LOSAT');
  await expect(page.getByTestId('search-message')).toHaveCount(0);
  await expect(card).toHaveAttribute('data-status', 'indexing');
  // Cancel is where the start is shown: beside the button above once the options with the one below are closed.
  // (`openParameters` waits for the files to be read, and this one is not.)
  const toggle = page.getByTestId('algorithm-parameters-toggle');
  await toggle.click();
  const bottom = page.getByTestId('run-losat-bottom');
  await bottom.click();
  await expect(cancel).toHaveCount(1);
  await expect(page.getByTestId('announce-status')).toContainText('Starting…');
  expect((await cancel.boundingBox())!.y).toBeGreaterThan((await toggle.boundingBox())!.y);
  await toggle.click();
  await expect(bottom).toHaveCount(0);
  await expect(run).toHaveText('Starting…');
  await cancel.click();
  await expect(run).toHaveText('Run LOSAT');
  await answer(page);
  await expect(card).toHaveAttribute('data-status', 'ready');
  await submit(page);
  await waitStatus(page, 1, 'completed');
});

test('"Edit Search" says that it reads the files of the form, and Cancel or taking the file out of the form ends that', async ({ page }) => {
  await openWithDeadFiles(page);
  await paste(page, 'subject', QUERY);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await page.getByTestId('tab-search').click();
  await page.getByTestId('subject-input').fill('');
  await page.getByTestId('subject-files').setInputFiles(file('dead.fa', QUERY));
  const card = page.getByTestId('subject-source-0');
  await expect(card).toHaveAttribute('data-status', 'indexing');
  await pickRun(page, 1);
  const edit = page.getByTestId('results-edit-search');
  const line = page.getByTestId('results-edit-wait');
  await edit.click();
  await expect(line).toHaveText(/^Reading the files…\s*Cancel$/);
  await expect(page.getByTestId('announce-status')).toHaveText('Reading the files…');
  await expect(edit).toHaveAttribute('aria-disabled', 'true');
  await fitsBothWidths(page);
  await page.getByTestId('results-edit-cancel').focus();
  await page.keyboard.press('Enter');
  await expect(line).toHaveCount(0);
  await expect(edit).toBeFocused();
  await expect(edit).not.toHaveAttribute('aria-disabled');
  await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
  await edit.click();
  await expect(line).toBeVisible();
  await page.getByTestId('tab-search').click();
  await expect(card).toHaveAttribute('data-status', 'indexing');
  await expect(page.getByTestId('settings-message')).toHaveCount(0);
  await page.getByTestId('subject-source-0-remove').click();
  // The subject of the run, which the page has.
  await expect(card).toHaveAttribute('data-status', 'ready');
  await expect(page.getByTestId('settings-message')).toHaveCount(0);
  await submit(page);
  await waitStatus(page, 2, 'completed');
});

const settingsText = (evalue: string, ...options: readonly string[]) =>
  JSON.stringify({ format: 'LOSAT Web search settings', schema: 1, program: 'blastn', options: ['-evalue', evalue, ...options], threads: 'auto' });

test('Cancel under "Load settings…" ends the wait for a settings file, or for a file that it names', async ({ page }) => {
  await openWithDeadFiles(page);
  await openParameters(page);
  const evalue = page.getByTestId('param-evalue');
  await evalue.fill('3');
  const button = page.getByTestId('settings-load');
  const cancel = page.getByTestId('settings-cancel');
  const load = async (name: string, text: string) => {
    await button.focus();
    const [chooser] = await Promise.all([page.waitForEvent('filechooser'), page.keyboard.press('Enter')]);
    await chooser.setFiles(file(name, text));
  };
  const cancelled = async () => {
    await expect(cancel).toHaveText('Cancel');
    await expect(button).toHaveAttribute('aria-disabled', 'true');
    await tabForward(page);
    await expect(cancel).toBeFocused();
    await page.keyboard.press('Enter');
    await expect(cancel).toHaveCount(0);
    await expect(button).toBeFocused();
    for (const id of ['settings-load', 'settings-save']) await expect(page.getByTestId(id)).not.toHaveAttribute('aria-disabled');
    await expect(page.getByTestId('settings-message')).toHaveCount(0);
    await expect(evalue).toHaveValue('3');
  };
  const row = ['restore-defaults', 'settings-save', 'settings-load'].map((id) => page.getByTestId(id));
  await button.scrollIntoViewIfNeeded();
  const places = await Promise.all(row.map((each) => each.boundingBox()));
  await load('dead.json', settingsText('1'));
  await expect(page.getByTestId('announce-status')).toHaveText('Loading settings…');
  await expect(page.getByTestId('settings-wait')).toHaveText(/^Loading settings…\s*Cancel$/);
  expect(await Promise.all(row.map((each) => each.boundingBox())), 'Cancel moves no button').toEqual(places);
  await fitsBothWidths(page);
  await cancelled();
  // The file in Additional options goes with its words, and is still being read when a settings file names it again.
  await page.getByTestId('param-extra').fill('-import_search_strategy dead.ss');
  await page.getByTestId('param-strategy-file').setInputFiles(file('dead.ss', 'x'));
  await page.getByTestId('param-extra').fill('');
  await load('named.json', settingsText('1', '-import_search_strategy', 'dead.ss'));
  await cancelled();
  await load('local.json', settingsText('2'));
  await expect(page.getByTestId('settings-message')).toHaveText('Loaded local.json.');
  await expect(cancel).toHaveCount(0);
  await expect(evalue).toHaveValue('2');
});

// As many as are read at once (MAX_SCANS, MAX_INFLATIONS): each kept its place, and no later file was read before a reload.
for (const suffix of ['.fa', '.fa.gz']) {
  test(`eight ${suffix} files and a search strategy file on a share that does not answer hold nothing once the form lets them go`, async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no search strategy file');
    await openWithDeadFiles(page);
    const content = suffix === '.fa' ? QUERY : gzipSync(QUERY);
    await page.getByTestId('subject-files').setInputFiles(Array.from({ length: 8 }, (_, i) => file(`dead${i}${suffix}`, content)));
    await expect(page.getByTestId('subject-source-7')).toHaveAttribute('data-status', 'indexing');
    for (let i = 0; i < 8; i++) await page.getByTestId('subject-source-0-remove').click();
    await expect(page.getByTestId('subject-source-0')).toHaveCount(0);
    await page.getByTestId('subject-files').setInputFiles(file(`local${suffix}`, content));
    await expect(page.getByTestId('subject-source-0')).toHaveAttribute('data-status', 'ready');
    // Its row goes with the words that name it, and the button to remove it with the row.
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-import_search_strategy s.ss');
    await page.getByTestId('param-strategy-file').setInputFiles(file('dead.ss', 'x'));
    await page.getByTestId('run-losat').click();
    await expect(page.getByTestId('run-losat')).toHaveText('Starting…');
    await page.getByTestId('param-extra').fill('');
    await waitStatus(page, 1, 'completed');
  });
}
