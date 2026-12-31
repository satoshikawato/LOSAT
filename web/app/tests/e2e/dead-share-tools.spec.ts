// "Run LOSAT" of the Tools forms with a file on a network share that does not answer: a Cancel ends the start, and neither that file
// nor one that the form lets go keeps the engine from the next run (tests/unit/tool-start-cancel.test.ts has each wait).
import { expect, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { tabForward } from './support/keyboard';
import { checked, described, ENGINE_CHECK_TIMEOUT, openSearch, openToolFasta, openToolTab, paste, submit, waitStatus, type ToolTabName } from './support/search';
import { test, withStepTime } from './support/test';

test.setTimeout(120_000);

const FASTA = '>s1\nTTGACCGATCAAGGCATTACGGTTGACCGATCAAGGCATTACGG\n';
const file = (name: string, content = FASTA) => ({ name, mimeType: 'text/plain', buffer: Buffer.from(content) });

const isShare = `const parts = new WeakSet();
  const isShare = (blob) => (blob instanceof File && blob.name.startsWith('share')) || parts.has(blob);
  const { slice, arrayBuffer } = Blob.prototype;
  Blob.prototype.slice = function (...range) { const part = slice.apply(this, range); if (isShare(this)) parts.add(part); return part; };`;
/** The page's readings of a file whose name starts with "share" wait from the event "share-stops" to "share-answers". */
const PAGE = `(() => { ${isShare}
  let answered = Promise.resolve();
  addEventListener('share-stops', () => { answered = new Promise((resolve) => addEventListener('share-answers', resolve, { once: true })); });
  Blob.prototype.arrayBuffer = async function () { if (isShare(this)) await answered; return arrayBuffer.call(this); };
})();`;
/** The Engine worker's readings of such a file never end: they hold its thread, as those of a share do. The page counts them. */
const ENGINE = `(() => { ${isShare}
  const begun = new BroadcastChannel('share');
  const { readAsArrayBuffer } = FileReaderSync.prototype;
  FileReaderSync.prototype.readAsArrayBuffer = function (blob) {
    if (isShare(blob)) {
      begun.postMessage('read');
      Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 0);
    }
    return readAsArrayBuffer.call(this, blob);
  };
})();`;
const COUNT = `(() => {
  let reads = 0;
  new BroadcastChannel('share').onmessage = () => (document.documentElement.dataset.shareReads = String(++reads));
})();`;
const reads = async (page: Page) => Number(await page.locator('html').getAttribute('data-share-reads'));
/** Waits until the engine's check has begun a reading of a file of the share, which does not end, after the first `before`. */
const engineReads = (page: Page, before = 0) =>
  withStepTime(ENGINE_CHECK_TIMEOUT, () => expect.poll(() => reads(page), { timeout: ENGINE_CHECK_TIMEOUT }).toBeGreaterThan(before));
/** The Engine worker's part of a share that does not answer. */
async function shareInEngine(page: Page): Promise<void> {
  await page.context().route(/\/assets\/engine-worker-[^/]*\.js/, async (route) => {
    const response = await route.fetch();
    await route.fulfill({ response, body: `${ENGINE}\n${await response.text()}` });
  });
  await page.addInitScript(COUNT);
}
const share = (page: Page, does: 'stops' | 'answers') => page.evaluate((name) => dispatchEvent(new Event(name)), `share-${does}`);

type Prefix = 'wm' | 'ms' | 'mk' | 'bf';
async function openTool(page: Page, tab: ToolTabName, prefix: Prefix): Promise<void> {
  await openToolTab(page, tab);
  await described(page, `${prefix}-panel`, 'ready');
}

for (const [tab, prefix] of [['windowmasker', 'wm'], ['masking', 'ms']] as const) {
  test(`Cancel beside "Starting…" ends the start of a ${tab} run whose file lies on a share that does not answer`, async ({ page }) => {
    await page.addInitScript(PAGE);
    await openSearch(page);
    await openTool(page, tab, prefix);
    await openToolFasta(page, prefix, [file('share.fa'), file('local.fa')]);
    await checked(page, `${prefix}-panel`, 'ok');
    await share(page, 'stops');
    const run = page.getByTestId(`${prefix}-run-losat`);
    const cancel = page.getByTestId('start-cancel');
    await run.scrollIntoViewIfNeeded();
    const place = await run.boundingBox();
    await run.click();
    await expect(cancel).toHaveText('Cancel');
    await expect(run).toHaveText('Starting…');
    expect(await run.boundingBox(), 'Cancel moves no button').toEqual(place);
    await expect(page.getByTestId('announce-status')).toContainText('Starting…');
    for (const width of [1280, 390]) {
      await page.setViewportSize({ width, height: 844 });
      expect(await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth), `overflow at ${width}`).toBe(false);
      expect(await axeViolations(page, ['main']), `axe at ${width}`).toEqual([]);
    }
    await run.focus();
    await tabForward(page);
    await expect(cancel).toBeFocused();
    await page.keyboard.press('Enter');
    await expect(cancel).toHaveCount(0);
    await expect(run).toBeFocused();
    await expect(run).toHaveText('Run LOSAT');
    await expect(page.getByTestId(`${prefix}-message`)).toHaveCount(0);
    await expect(page.getByTestId(`${prefix}-fasta-name-0`)).toHaveText('share.fa');
    // Cancel is where the start is shown: beside the button above once the options with the one below are closed.
    const toggle = page.getByTestId(`${prefix}-options-toggle`);
    await toggle.click();
    const bottom = page.getByTestId(`${prefix}-run-losat-bottom`);
    await bottom.click();
    await expect(cancel).toHaveCount(1);
    expect((await cancel.boundingBox())!.y).toBeGreaterThan((await toggle.boundingBox())!.y);
    await cancel.click();
    await expect(bottom).toHaveText('Run LOSAT');
    await bottom.click();
    await expect(cancel).toHaveCount(1);
    await toggle.click();
    await expect(bottom).toHaveCount(0);
    await expect(run).toHaveText('Starting…');
    await cancel.click();
    await expect(run).toHaveText('Run LOSAT');
    // The same form runs once the share answers, one run for one press.
    await share(page, 'answers');
    await run.click();
    await waitStatus(page, 1, 'completed');
    await expect(page.getByTestId('run-2-option')).toHaveCount(0);
  });
}

/** Puts a file of the share where the check of each form's options reads it: of WindowMasker's that of Mask, as Make counts reads its input in the run only. */
const CHECKED: ReadonlyArray<{ readonly tab: ToolTabName; readonly prefix: Prefix; readonly fill: (page: Page) => Promise<void>; readonly remove: string }> = [
  { tab: 'windowmasker', prefix: 'wm', fill: mask, remove: 'wm-fasta-remove-0' },
  { tab: 'masking', prefix: 'ms', fill: (page) => page.getByTestId('ms-fasta-files').setInputFiles(file('share.fa')), remove: 'ms-fasta-remove-0' },
  { tab: 'makeblastdb', prefix: 'mk', fill: (page) => conffile(page, 'mk'), remove: 'mk-run-file-remove-0' },
  { tab: 'blast-formatter', prefix: 'bf', fill: (page) => conffile(page, 'bf'), remove: 'bf-run-file-remove-0' },
];
async function mask(page: Page): Promise<void> {
  await page.getByTestId('wm-stage-mask').check();
  await page.getByTestId('wm-ustat-file').setInputFiles(file('c.counts', 'counts'));
  await page.getByTestId('wm-fasta-files').setInputFiles(file('share.fa'));
}
async function conffile(page: Page, prefix: 'mk' | 'bf'): Promise<void> {
  if (prefix === 'mk') {
    await page.getByTestId('mk-fasta-input').fill(FASTA);
    await page.getByTestId('mk-param-dbtype-nucl').check();
    await page.getByTestId('mk-param-out').fill('mydb');
  } else {
    await page.getByTestId('bf-source-paste').check();
    await page.getByTestId('bf-archive-paste').fill('Blast4-archive ::= {}');
  }
  await page.getByTestId(`${prefix}-options-toggle`).click();
  await page.getByTestId(`${prefix}-run-files-input`).setInputFiles(file('share.ini', '[BLAST]\n'));
  await page.getByTestId(`${prefix}-param-extra`).fill('-conffile share.ini');
}

for (const { tab, prefix, fill, remove } of CHECKED) {
  test(`a file that does not answer in the ${tab} form keeps no search waiting after a Cancel, nor after it is removed`, async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, "the FakeEngine's check reads no file");
    await shareInEngine(page);
    await openSearch(page);
    await paste(page, 'query', FASTA);
    await paste(page, 'subject', FASTA);
    await openTool(page, tab, prefix);
    await fill(page);
    await engineReads(page);
    const toggle = page.getByTestId(`${prefix}-options-toggle`);
    const cancel = page.getByTestId('start-cancel');
    // Beside each button; the test above has the lower one of the two forms whose options are closed here.
    const open = (await toggle.getAttribute('aria-expanded')) === 'true';
    expect(open).toBe(prefix === 'mk' || prefix === 'bf');
    for (const below of open ? [false, true] : [false]) {
      const run = page.getByTestId(`${prefix}-run-losat${below ? '-bottom' : ''}`);
      await run.click();
      await expect(cancel).toHaveCount(1);
      expect((await cancel.boundingBox())!.y > (await toggle.boundingBox())!.y).toBe(below);
      await cancel.click();
      await expect(cancel).toHaveCount(0);
      await expect(run).toHaveText('Run LOSAT');
      await expect(page.getByTestId(`${prefix}-message${below ? '-bottom' : ''}`)).toHaveCount(0);
    }
    await page.getByTestId('tab-search').click();
    await submit(page);
    await waitStatus(page, 1, 'completed');
    // Chosen once more by a change of the form, and removed with no press.
    await openToolTab(page, tab);
    if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
    const extra = page.getByTestId(`${prefix}-param-extra`);
    const before = await reads(page);
    await extra.fill(`${await extra.inputValue()} `);
    await engineReads(page, before);
    await page.getByTestId(remove).click();
    await checked(page, `${prefix}-panel`, 'answered');
    await page.getByTestId('tab-search').click();
    await submit(page);
    await waitStatus(page, 2, 'completed');
  });
}

test('a search on two threads that was started while such a file holds the engine begins by itself after a Cancel, and once the file is removed', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, "the FakeEngine's check reads no file");
  await shareInEngine(page);
  await openSearch(page);
  await paste(page, 'query', FASTA);
  await paste(page, 'subject', FASTA);
  await page.getByTestId('threads').selectOption('2');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await openTool(page, 'masking', 'ms');
  for (const [run, how] of [[2, 'Cancel'], [3, 'removed']] as const) {
    const before = await reads(page);
    await page.getByTestId('ms-fasta-files').setInputFiles(file(`share${run}.fa`));
    await engineReads(page, before);
    // Before the search: a press while a run is there only queues its own.
    if (how === 'Cancel') await page.getByTestId('ms-run-losat').click();
    await page.getByTestId('tab-search').click();
    await submit(page);
    await expect(page.getByTestId(`run-${run}-option`)).toHaveAttribute('data-status', 'preparing');
    await openToolTab(page, 'masking');
    await page.getByTestId(how === 'Cancel' ? 'start-cancel' : 'ms-fasta-remove-0').click();
    await page.getByTestId('tab-results').click();
    await waitStatus(page, run, 'completed');
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-record')).toHaveAttribute('data-path', 'threaded');
    await openToolTab(page, 'masking');
    if (how === 'Cancel') await page.getByTestId('ms-fasta-remove-0').click();
  }
  await expect(page.getByTestId('run-4-option')).toHaveCount(0);
});
