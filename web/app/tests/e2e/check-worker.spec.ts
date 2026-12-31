// The checks of inputs run in workers (WorkerInputChecker), with the real engine: the page's other inputs are answered while a
// large one is checked, and when no check runs one worker is left, whose engine holds no memory of an input: that of a large
// check, of one that failed and of one that lost its source is gone.
// The reads of a large input are held, as a slow disk holds them: the engine waits in its one call. The Data worker makes them
// where the page is cross-origin isolated, and the check's worker elsewhere (read-ahead.ts); both are tested.
import { mkdtempSync, readdirSync, readFileSync, rmSync, truncateSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { navigate } from './support/navigate';
import { DOWNLOAD_STALL_MS } from '../../../packages/losat/src/infra/reactor/download';
import { described, openFiles, openParameters, paste, program, settled, SOURCE_READ_TIMEOUT, submit, waitStatus } from './support/search';
import { DeployedSite, DIST } from './support/site';
import { test as base, withStepTime } from './support/test';

base.skip(!BUILD_HAS_ENGINE, 'The FakeEngine checks an input on the thread that asks.');

const SMALL = '>s1\nACGTACGTACGTACGTACGTACGT\n';
/** A record that takes more than two windows of a check (BLOB_WINDOW_BYTES), so an input that waits for the check of another such one. */
const LARGE = Buffer.from(`>large\n${`${'ACGTTGCA'.repeat(10)}\n`.repeat(420_000)}`);
/** What the page says of a file that is gone, or shorter, in each browser (domain/chosen-file.ts). */
const CHANGED = 'The file large.fna was changed, moved or deleted after it was chosen. Remove it and choose it again.';
/** Reads of more bytes than this are held: those of a check's whole windows alone, not of the records before it. */
const HELD_BYTES = 8 * 1024 * 1024;
const HELD = '/held-check';
const HELD_START = '/held-check-start';
/** What the script of a check's worker asks the site as it starts, where the test counts the starts. */
const STARTED = '/check-worker-started';
const REFUSED_LOCKS = "LockManager.prototype.request = () => Promise.reject(new DOMException('The request was denied.', 'SecurityError'));\n";

/**
 * A site whose workers hold each read of a check's whole window until `release`: they ask the site again and again, the check's
 * worker without giving its thread to anything else meanwhile. The site serves the scripts so, as `page.route` does not see the script of a worker that
 * another worker starts, except in WebKit.
 */
const test = base.extend<{ site: { readonly origin: string; readonly held: () => number; readonly release: () => void; readonly stop: () => Promise<void>; readonly notIsolated: () => void; readonly withoutLocks: () => () => number; readonly silence: (limitMs?: number) => { readonly asked: () => number; readonly end: () => void } } }>({
  site: async ({}, use) => {
    const site = new DeployedSite(DIST);
    const scriptOf = (worker: string) => readdirSync(join(DIST, 'assets')).find((file) => file.startsWith(`${worker}-`) && file.endsWith('.js'))!;
    const name = scriptOf('check-worker');
    const gate =
      '{ const ask = (path) => { const request = new XMLHttpRequest(); request.open("GET", path, false); request.send(); return request.responseText; }; ' +
      'const read = FileReaderSync.prototype.readAsArrayBuffer; FileReaderSync.prototype.readAsArrayBuffer = function (blob) { ' +
      `if (blob.size > ${HELD_BYTES}) { ask('${HELD_START}'); ` +
      `while (ask('${HELD}') === 'held') for (const end = performance.now() + 20; performance.now() < end; ); } ` +
      'return read.call(this, blob); }; }\n';
    const dataGate =
      '{ const ask = async (path) => (await fetch(path, { cache: "no-store" })).text(); ' +
      'const read = Blob.prototype.arrayBuffer; Blob.prototype.arrayBuffer = async function () { ' +
      `if (this.size > ${HELD_BYTES}) { await ask('${HELD_START}'); ` +
      `while (await ask('${HELD}') === 'held') await new Promise((resolve) => setTimeout(resolve, 20)); } ` +
      'return read.call(this); }; }\n';
    const answer = (body: string, type = 'text/plain') => ({ type, body });
    for (const [script, first] of [[name, gate], [scriptOf('data-worker'), dataGate]] as const) {
      site.instead.set(`/assets/${script}`, answer(first + readFileSync(join(DIST, 'assets', script), 'utf8'), 'text/javascript'));
    }
    site.instead.set(HELD_START, answer(''));
    site.instead.set(HELD, answer('held'));
    await site.start();
    await use({
      origin: site.origin,
      held: () => site.asked.filter((path) => path === HELD_START).length,
      release: () => void site.instead.set(HELD, answer('released')),
      stop: () => site.stop(),
      notIsolated: () => void (site.isolated = false),
      withoutLocks: () => {
        const start = `{ const request = new XMLHttpRequest(); request.open('GET', '${STARTED}', false); request.send(); }\n`;
        for (const [script, first] of [[scriptOf('data-worker'), REFUSED_LOCKS], [name, REFUSED_LOCKS + start]] as const) {
          site.instead.set(`/assets/${script}`, answer(first + readFileSync(join(DIST, 'assets', script), 'utf8'), 'text/javascript'));
        }
        site.instead.set(STARTED, answer(''));
        return () => site.asked.filter((path) => path === STARTED).length;
      },
      // The requests for the script get no answer until `end`, which answers the later ones only. `limitMs`: the limit of a start,
      // by a line before the script of the worker that starts it, as `page.clock` does not reach a worker.
      silence: (limitMs) => {
        const path = `/assets/${name}`;
        site.silent.add(path);
        if (limitMs !== undefined) {
          const data = `/assets/${scriptOf('data-worker')}`;
          const line = `{ const set = self.setTimeout; self.setTimeout = (work, ms, ...rest) => set(work, ms === ${DOWNLOAD_STALL_MS} ? ${limitMs} : ms, ...rest); }\n`;
          site.before = (asked) => (asked === data ? line : undefined);
        }
        return { asked: () => site.asked.filter((asked) => asked === path).length, end: () => void site.silent.delete(path) };
      },
    });
    await site.stop();
  },
});

/** The workers of checks that live: each holds a Web Lock of its own name until it ends (worker-life.ts). */
const checkWorkers = (page: Page): Promise<string[]> =>
  page.evaluate(async () => (await navigator.locks.query()).held!.map(({ name }) => name!).filter((name) => name.startsWith('losat-web:check-life:')));

/** Waits until one worker is left that is none of `gone`. */
async function oneOther(page: Page, gone: readonly string[]): Promise<void> {
  await expect.poll(async () => (await checkWorkers(page)).map((name) => (gone.includes(name) ? 'an earlier one' : 'a new one'))).toEqual(['a new one']);
}

async function open(page: Page, origin: string): Promise<void> {
  await navigate(page, `${origin}/`);
  await described(page, 'search-panel', 'ready');
  await program(page, 'blastn');
  // The worker of the first check is there before it.
  await expect.poll(() => checkWorkers(page)).toHaveLength(1);
}

const check = (page: Page, role: 'query' | 'subject') => page.getByTestId(`${role}-source-0-check`);

/** Opens `file` as the subject and waits until its check is held in the one worker, whose lock's name it gives. */
async function openHeld(page: Page, file: string | { name: string; mimeType: string; buffer: Buffer }, held: () => number): Promise<string> {
  const before = held();
  await page.getByTestId('subject-files').setInputFiles(file);
  await withStepTime(SOURCE_READ_TIMEOUT, () => expect.poll(held, { timeout: SOURCE_READ_TIMEOUT }).toBe(before + 1));
  await expect(check(page, 'subject')).toHaveAttribute('data-check', 'pending');
  const workers = await checkWorkers(page);
  expect(workers).toHaveLength(1);
  return workers[0]!;
}

const large = { name: 'large.fna', mimeType: 'text/plain', buffer: LARGE };

/** The two ways in which a check reads its input: the page's threads share memory, or they do not. */
for (const isolated of [true, false]) {
  const where = isolated ? '' : ', in a page that is not cross-origin isolated';
  const openAs = async (page: Page, site: { readonly origin: string; readonly notIsolated: () => void }): Promise<void> => {
    if (!isolated) site.notIsolated();
    await open(page, site.origin);
    expect(await page.evaluate(() => crossOriginIsolated)).toBe(isolated);
  };

  test(`small inputs are answered while a large one is checked, by one worker that stays, and the large check ends its own${where}`, async ({ page, site }) => {
    const { held, release } = site;
    await openAs(page, site);
    // With it the engine refuses two subjects of one Seq-id.
    await openParameters(page);
    // The answer to the words before stays until the check of the new ones starts: from a refusal on, "ok" is that of the option.
    for (const [words, state] of [['-parse_deflinesx', 'invalid'], ['-parse_deflines', 'ok']] as const) {
      await page.getByTestId('param-extra').fill(words);
      await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', state);
    }
    const holding = await openHeld(page, large, held);
    await paste(page, 'query', SMALL);
    await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
    const both = await checkWorkers(page);
    expect(both).toHaveLength(2);
    expect(both).toContain(holding);
    await openFiles(page, 'subject', [{ name: 'twice.fna', text: `${SMALL}${SMALL}` }]);
    await expect(page.getByTestId('subject-source-1-check')).toHaveAttribute('data-check', 'refused');
    await expect(check(page, 'subject')).toHaveAttribute('data-check', 'pending');
    expect((await checkWorkers(page)).sort()).toEqual(both.sort());
    release();
    await settled(page, 'subject');
    await expect(check(page, 'subject')).toHaveAttribute('data-check', 'ok');
    await expect.poll(() => checkWorkers(page)).toEqual(both.filter((name) => name !== holding));
  });

  test(`the removal of an input ends its check, and the next large input is checked${where}`, async ({ page, site }) => {
    const { held, release } = site;
    await openAs(page, site);
    const removed = await openHeld(page, large, held);
    await page.getByTestId('subject-source-0-remove').click();
    await oneOther(page, [removed]);
    // It would wait for the check of the one before.
    const next = await openHeld(page, large, held);
    release();
    await settled(page, 'subject');
    await expect(check(page, 'subject')).toHaveAttribute('data-check', 'ok');
    // Its engine holds the memory of the input.
    await oneOther(page, [removed, next]);
  });

  for (const [what, change] of [['gone', (file: string) => rmSync(file)], ['cut short', (file: string) => truncateSync(file, 1000)]] as const) {
    test(`a file that is ${what} during its check is said to be so, and the worker has ended${where}`, async ({ page, site }) => {
      const folder = mkdtempSync(join(tmpdir(), 'losat-check-'));
      try {
        const file = join(folder, 'large.fna');
        writeFileSync(file, LARGE);
        const { held, release } = site;
        await openAs(page, site);
        const failed = await openHeld(page, file, held);
        change(file);
        release();
        await settled(page, 'subject');
        await expect(check(page, 'subject')).toHaveAttribute('data-check', 'error');
        await expect(check(page, 'subject')).toContainText(CHANGED);
        await oneOther(page, [failed]);
        const [ready] = await checkWorkers(page);
        await paste(page, 'query', SMALL);
        await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
        expect(await checkWorkers(page)).toEqual([ready]);
      } finally {
        rmSync(folder, { recursive: true, force: true });
      }
    });
  }

  test(`every window of a large input is read: the engine refuses a Seq-id of its last one that its first one has${where}`, async ({ page, site }) => {
    site.release();
    await openAs(page, site);
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-parse_deflines');
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await page.getByTestId('subject-files').setInputFiles({ ...large, buffer: Buffer.concat([Buffer.from(SMALL), LARGE, Buffer.from(SMALL)]) });
    await settled(page, 'subject');
    await expect(check(page, 'subject')).toHaveAttribute('data-check', 'refused');
    await expect(check(page, 'subject')).toContainText('s1');
  });
}

test('200 files given together are all checked, and one worker is left', async ({ page, site }) => {
  site.release();
  await open(page, site.origin);
  const files = Array.from({ length: 200 }, (_, i) => ({ name: `s${i}.fna`, mimeType: 'text/plain', buffer: Buffer.from(`>s${i}\n${'ACGTTGCA'.repeat(125)}\n`) }));
  await page.getByTestId('subject-files').setInputFiles(files);
  // One wait for all: `openFiles` asks the page three times for each file, which took longer than the checks did on a loaded computer.
  const accepted = page.locator('[data-testid^="subject-source-"][data-check="ok"]');
  await withStepTime(2 * SOURCE_READ_TIMEOUT, () => expect(accepted).toHaveCount(files.length, { timeout: 2 * SOURCE_READ_TIMEOUT }));
  await expect.poll(() => checkWorkers(page)).toHaveLength(1);
});

test('inputs are checked after the site has gone, small and large ones', async ({ page, site }) => {
  site.release();
  await open(page, site.origin);
  await site.stop();
  await paste(page, 'query', SMALL);
  await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
  const first = await checkWorkers(page);
  await openFiles(page, 'subject', [{ name: 'some.fna', text: `>some\n${'ACGTTGCA'.repeat(50_000)}\n` }]);
  await expect(check(page, 'subject')).toHaveAttribute('data-check', 'ok');
  // The script of the next worker comes from the browser's cache.
  await oneOther(page, first);
  await paste(page, 'query', `${SMALL}ACGT\n`);
  await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
});

test('a second search after the site has gone still looks whether its file changed', async ({ page, site }) => {
  site.release();
  await open(page, site.origin);
  await paste(page, 'query', SMALL);
  await openFiles(page, 'subject', [{ name: 's.fna', text: SMALL }]);
  await settled(page, 'subject');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await site.stop();
  await page.getByTestId('tab-search').click();
  await submit(page);
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '2');
  await expect(page.getByTestId('results-unchecked-files')).toHaveCount(0);
});

/** Opens the page, whose first worker of checks is asked for and does not start, and pastes a query, whose check waits for it. */
async function openWaiting(page: Page, origin: string, asked: () => number): Promise<void> {
  await navigate(page, `${origin}/`);
  await described(page, 'search-panel', 'ready');
  await program(page, 'blastn');
  await expect.poll(asked).toBe(1);
  await page.getByTestId('query-input').fill(SMALL);
  await expect(check(page, 'query')).toHaveAttribute('data-check', 'pending');
}

test('an edit does not wait for a worker whose script gets no answer: its check starts another', async ({ page, site, browserName }) => {
  test.skip(browserName === 'webkit', 'WebKit gives the second worker the request of the first (worker-start.ts).');
  test.setTimeout(60_000);
  // With the limit as it is. The browser holds the second request back for 20 s, so a shorter limit would end that start too.
  const script = site.silence();
  await openWaiting(page, site.origin, script.asked);
  script.end();
  await paste(page, 'query', `${SMALL}ACGT\n`);
  await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
  expect(script.asked()).toBe(2);
});

test("a check whose worker gets no script fails at the limit as LOSAT's failure, and a search does not need it", async ({ page, site }) => {
  const script = site.silence(4000);
  await openWaiting(page, site.origin, script.asked);
  await expect(page.getByTestId('losat-unavailable')).toHaveText('LOSAT could not start its engine (its script did not run within 30 seconds). Reload the page.', { timeout: 20_000 });
  await expect(check(page, 'query')).toHaveText('Not checked.');
  await paste(page, 'subject', SMALL);
  await expect(check(page, 'subject')).toHaveText('Not checked.');
  // Run asks for the checks again, and waits until they have failed.
  await page.getByTestId('run-losat').click();
  await waitStatus(page, 1, 'completed');
});

// As in a browser that blocks the site's data (private-window.spec.ts). The end of a worker is not seen there, and the next
// check would wait for good for a worker that has ended.
test('a site that is refused Web Locks starts a worker for each check, and none before it', async ({ page, site }) => {
  const starts = site.withoutLocks();
  await navigate(page, `${site.origin}/`);
  await described(page, 'search-panel', 'ready');
  await program(page, 'blastn');
  for (const [i, text] of [SMALL, `${SMALL}ACGT\n`, `${SMALL}ACGTACGT\n`].entries()) {
    await paste(page, 'query', text);
    await expect(check(page, 'query')).toHaveAttribute('data-check', 'ok');
    // One that was prepared, or that stayed, would make it another number.
    await expect.poll(starts).toBe(i + 1);
  }
});
