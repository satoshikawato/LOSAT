// The check of an input runs in a worker of its own (WorkerInputChecker), with the real engine: the page's other inputs are
// answered while a large one is checked, and no such worker is left when a check has ended, has failed or has lost its source.
// The reads of a large input are held in its worker, as a long check holds it: the engine waits in its one call.
import { mkdtempSync, readdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { navigate } from './support/navigate';
import { described, openFiles, openParameters, paste, program, settled, SOURCE_READ_TIMEOUT } from './support/search';
import { DeployedSite, DIST } from './support/site';
import { test as base, withStepTime } from './support/test';

base.skip(!BUILD_HAS_ENGINE, 'The FakeEngine checks an input on the thread that asks.');

const SMALL = '>s1\nACGTACGTACGTACGTACGTACGT\n';
/** More than one window of a check (BLOB_WINDOW_BYTES), so an input that waits for the check of another such one. */
const LARGE = Buffer.from(`>large\n${`${'ACGTTGCA'.repeat(10)}\n`.repeat(220_000)}`);
/** What each browser says of a file that is gone, in the page's own reads (DataService.checkInput). */
const GONE = {
  chromium: 'A requested file or directory could not be found',
  firefox: 'The operation was aborted',
  webkit: 'The object can not be found here',
} as const;
/** Reads of more bytes than this are held. */
const HELD_BYTES = 1024 * 1024;
const HELD = '/held-check';
const HELD_START = '/held-check-start';

/**
 * A site whose check worker holds each read of a large input until `release`: it asks the site again and again, and gives its
 * thread to nothing else meanwhile. The site serves the script so, as `page.route` does not see the script of a worker that
 * another worker starts, except in WebKit.
 */
const test = base.extend<{ site: { readonly origin: string; readonly held: () => number; readonly release: () => void } }>({
  site: async ({}, use) => {
    const site = new DeployedSite(DIST);
    const name = readdirSync(join(DIST, 'assets')).find((file) => /^check-worker-.*\.js$/.test(file))!;
    const gate =
      '{ const ask = (path) => { const request = new XMLHttpRequest(); request.open("GET", path, false); request.send(); return request.responseText; }; ' +
      'const read = FileReaderSync.prototype.readAsArrayBuffer; FileReaderSync.prototype.readAsArrayBuffer = function (blob) { ' +
      `if (blob.size > ${HELD_BYTES}) { ask('${HELD_START}'); ` +
      `while (ask('${HELD}') === 'held') Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 0, 20); } ` +
      'return read.call(this, blob); }; }\n';
    const answer = (body: string, type = 'text/plain') => ({ type, body });
    site.instead.set(`/assets/${name}`, answer(gate + readFileSync(join(DIST, 'assets', name), 'utf8'), 'text/javascript'));
    site.instead.set(HELD_START, answer(''));
    site.instead.set(HELD, answer('held'));
    await site.start();
    await use({
      origin: site.origin,
      held: () => site.asked.filter((path) => path === HELD_START).length,
      release: () => void site.instead.set(HELD, answer('released')),
    });
    await site.stop();
  },
});

/** How many workers of checks live: each holds a Web Lock until it ends (worker-life.ts). */
const checkWorkers = (page: Page): Promise<number> =>
  page.evaluate(async () => (await navigator.locks.query()).held!.filter(({ name }) => name!.startsWith('losat-web:check-life:')).length);

async function open(page: Page, origin: string): Promise<void> {
  await navigate(page, `${origin}/`);
  await described(page, 'search-panel', 'ready');
  await program(page, 'blastn');
}

const check = (page: Page, role: 'query' | 'subject') => page.getByTestId(`${role}-source-0-check`);

/** Opens `file` as the subject and waits until its check is held in its worker. */
async function openHeld(page: Page, file: string | { name: string; mimeType: string; buffer: Buffer }, held: () => number): Promise<void> {
  const before = held();
  await page.getByTestId('subject-files').setInputFiles(file);
  await withStepTime(SOURCE_READ_TIMEOUT, () => expect.poll(held, { timeout: SOURCE_READ_TIMEOUT }).toBe(before + 1));
  await expect(check(page, 'subject')).toHaveAttribute('data-check', 'pending');
  expect(await checkWorkers(page)).toBe(1);
}

const large = { name: 'large.fna', mimeType: 'text/plain', buffer: LARGE };

test('small inputs are answered while a large one is checked, and each check ends its worker', async ({ page, site }) => {
  const { held, release } = site;
  await open(page, site.origin);
  // With it the engine refuses two subjects of one Seq-id.
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-parse_deflines');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await openHeld(page, large, held);
  await paste(page, 'query', SMALL);
  await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
  await openFiles(page, 'subject', [{ name: 'twice.fna', text: `${SMALL}${SMALL}` }]);
  await expect(page.getByTestId('subject-source-1-check')).toHaveAttribute('data-check', 'refused');
  await expect(check(page, 'subject')).toHaveAttribute('data-check', 'pending');
  await expect.poll(() => checkWorkers(page)).toBe(1);
  release();
  await settled(page, 'subject');
  await expect(check(page, 'subject')).toHaveAttribute('data-check', 'ok');
  await expect.poll(() => checkWorkers(page)).toBe(0);
});

test('the removal of an input ends its check, and the next large input is checked', async ({ page, site }) => {
  const { held, release } = site;
  await open(page, site.origin);
  await openHeld(page, large, held);
  await page.getByTestId('subject-source-0-remove').click();
  await expect.poll(() => checkWorkers(page)).toBe(0);
  // It would wait for the check of the one before.
  await openHeld(page, large, held);
  release();
  await settled(page, 'subject');
  await expect(check(page, 'subject')).toHaveAttribute('data-check', 'ok');
  await expect.poll(() => checkWorkers(page)).toBe(0);
});

test('a file that is gone during its check is said to be unreadable, and the worker has ended', async ({ page, site, browserName }) => {
  const folder = mkdtempSync(join(tmpdir(), 'losat-check-'));
  try {
    const file = join(folder, 'large.fna');
    writeFileSync(file, LARGE);
    const { held, release } = site;
    await open(page, site.origin);
    await openHeld(page, file, held);
    rmSync(file);
    release();
    await settled(page, 'subject');
    await expect(check(page, 'subject')).toHaveAttribute('data-check', 'error');
    await expect(check(page, 'subject')).toContainText(GONE[browserName]);
    await expect.poll(() => checkWorkers(page)).toBe(0);
    await paste(page, 'query', SMALL);
    await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
  } finally {
    rmSync(folder, { recursive: true, force: true });
  }
});
