// Use without a network and the update that only the user makes (requirement REQ-17, plan 6.2 V-OFF), on a built site
// that the test itself serves (support/site.ts): the site can be down, or serve another release. What the browser keeps
// is read from Cache Storage and from the page's own release id.
//
// The specs run without a service worker by default (playwright.config.ts); this one tests it, in a profile on disk as a
// user has it (support/profile.ts), but for one test: Playwright's default context is a private window, where WebKit
// keeps what the site stored only while a page or the service worker of the site runs.
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { readFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { expect, type BrowserContext, type Page } from '@playwright/test';
import { RELEASE_FAILURES } from '../../src/application/release';
import { FAKE_ENGINE } from '../../src/application/self-test-run';
import { TUTORIAL_STEPS } from '../../src/application/tutorial-words';
import { headersOf, isNamedByContent, SERVICE_WORKER_PATH, type Release, type ReleaseFile } from '../../src/domain/release';
import { OPENING_MS } from '../../src/infra/browser/release-store';
import { formatBytes } from '../../src/ui/format';
import { newPin, PIN_CACHE, PIN_PATH, releaseCacheName } from '../../src/infra/service-worker/release-caches';
import { LICENSE_LINKS } from '../../src/ui/licenses';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { focused, listen, spoken, type Spoken } from './support/live';
import { arrives, navigate, reload } from './support/navigate';
import { KEEP_MS, notice, offered, offlineReady, offlineState, opened, releaseOf, update, workers } from './support/offline';
import { reportProcessors } from './support/processors';
import { checked, chooseRun, described, openParameters, openToolTab, paste, program, settled, showOutput, submit, waitStatus } from './support/search';
import { openProfile, test as base } from './support/profile';
import { buildNextRelease, buildWithoutRelease, buildWithOtherHeaders, DeployedSite, DIST, releaseIn } from './support/site';
import { standInWakeLock, withStepTime } from './support/test';

/** WebKit's wake lock can end the page in the middle of a search (support/test.ts). */
async function standIn(context: BrowserContext, browserName: string): Promise<BrowserContext> {
  if (browserName === 'webkit') await context.addInitScript(standInWakeLock);
  return context;
}

const test = base.extend<{ site: DeployedSite; folder: string }, { next: string }>({
  /** The folder of the release that the site deploys after the one of `npm run build`. */
  next: [
    async ({}, use) => {
      const folder = mkdtempSync(join(tmpdir(), 'losat-next-'));
      buildNextRelease(DIST, join(folder, 'site'));
      await use(join(folder, 'site'));
      rmSync(folder, { recursive: true, force: true });
    },
    { scope: 'worker' },
  ],
  context: async ({ profile, browserName }, use) => {
    await use(await standIn(profile.context, browserName));
    await profile.context.close();
    // One or two releases, each with the engine unpacked.
    rmSync(profile.dir, { recursive: true, force: true });
  },
  // Beside the empty tab that the browser starts with: it stays open when a test closes the tabs of the site.
  page: async ({ context }, use) => use(await context.newPage()),
  site: async ({}, use) => {
    const site = new DeployedSite(DIST);
    await site.start();
    await use(site);
    await site.stop();
  },
  /** A folder for a site that one test alone deploys. */
  folder: async ({}, use) => {
    const folder = mkdtempSync(join(tmpdir(), 'losat-site-'));
    await use(folder);
    rmSync(folder, { recursive: true, force: true });
  },
});
test.use({ serviceWorkers: 'allow' });
// Firefox waits 20 s before it asks again for a file whose transfer broke off, only while Playwright records its trace.
test.setTimeout(BUILD_HAS_ENGINE ? 240_000 : 150_000);

/** The service worker that removes the site's own (web/deploy/README.md). */
const EMERGENCY_WORKER = fileURLToPath(new URL('../../../deploy/remove-service-worker.js', import.meta.url));
const NUCLEOTIDES = 'GATTACAGGCTTACGATCGATTGCCATAGCTAGGCTAACGTTAGCCATGCAAGTCCGATAC';
const PROTEIN = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK';

const unavailable = (reason: string) => `Not available offline: ${reason}.`;

/** Opens LOSAT in `page`, or in a new tab, and waits until its search form is there. */
async function open(site: DeployedSite, on: Page | BrowserContext): Promise<Page> {
  const page = 'newPage' in on ? await on.newPage() : on;
  await navigate(page, `${site.origin}/`);
  await described(page, 'search-panel', 'ready');
  return page;
}

async function openAgain(page: Page): Promise<void> {
  await reload(page);
  await described(page, 'search-panel', 'ready');
}

/** The release that a visit of this browser opens. */
const pinned = (page: Page) =>
  page.evaluate(async ([cacheName, path]) => (await caches.match(path, { cacheName }))?.text(), [PIN_CACHE, PIN_PATH] as const);

/** Every cache of the site: its files' paths, each with the SHA-256 of what is stored. */
const kept = (page: Page) =>
  page.evaluate(async () => {
    const all: Record<string, Record<string, string>> = {};
    for (const name of await caches.keys()) {
      const cache = await caches.open(name);
      const files: Record<string, string> = (all[name] = {});
      for (const request of await cache.keys()) {
        const bytes = await (await cache.match(request))!.arrayBuffer();
        const digest = new Uint8Array(await crypto.subtle.digest('SHA-256', bytes));
        files[new URL(request.url).pathname] = Array.from(digest, (byte) => byte.toString(16).padStart(2, '0')).join('');
      }
    }
    return all;
  });

/** As if the pin had changed OPENING_MS ago: from then on a page start deletes the releases that no tab uses. */
async function afterOpeningTime(page: Page): Promise<void> {
  const id = (await pinned(page))!;
  const { headers } = newPin({ id, at: Date.now() - OPENING_MS });
  await page.evaluate(
    async ([cacheName, path, id, headers]) => (await caches.open(cacheName)).put(path, new Response(id, { headers })),
    [PIN_CACHE, PIN_PATH, id, Object.fromEntries(headers)] as const,
  );
}

const keptCaches = (page: Page) => page.evaluate(async () => (await caches.keys()).sort());

/** What `kept` gives for the files of `release`, without its list. */
const filesOf = (release: Release) => Object.fromEntries(release.files.map((file) => [file.path, file.sha256]));

/** Moves the focus to the control `testid` and presses Enter, as a user of the keyboard does. */
async function pressEnter(page: Page, testid: string): Promise<void> {
  await page.getByTestId(testid).focus();
  await page.keyboard.press('Enter');
}

/** What a screen reader was told of the site's versions and of use without a network, in order; `listen` has recorded it. */
const toldOfReleases = async (page: Page) => (await spoken(page)).filter(({ text }) => /offline|version|Downloading|updated/i.test(text));

/** Sees that the footer and the notices pass axe and that the page does not scroll sideways, on a wide and on a narrow screen. */
async function fits(page: Page): Promise<void> {
  for (const [width, height] of [
    [390, 844],
    [1280, 720],
  ] as const) {
    await page.setViewportSize({ width, height });
    expect(await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth), `at ${width} px`).toBeLessThanOrEqual(0);
    expect(await axeViolations(page, ['[aria-label="System notices"]', 'footer']), `at ${width} px`).toEqual([]);
  }
}

/** The scripts that the page has loaded. */
const scripts = (page: Page) =>
  page.evaluate(() =>
    performance
      .getEntriesByType('resource')
      .map((entry) => new URL(entry.name).pathname)
      .filter((path) => path.endsWith('.js')),
  );

const paths = (release: Release) => release.files.map((file) => file.path);
const isScript = (path: string) => path.endsWith('.js');

/** The files of `release` that `before` does not have. */
function newFiles(release: Release, before: Release): ReleaseFile[] {
  const had = new Set(before.files.map((file) => `${file.path} ${file.sha256}`));
  return release.files.filter((file) => !had.has(`${file.path} ${file.sha256}`));
}

/** Runs a search, whose results open; it is run `number` of the tab. */
async function search(page: Page, number: number, mode = 'blastn'): Promise<void> {
  await page.getByTestId('tab-search').click();
  await program(page, mode);
  const query = mode === 'blastp' || mode === 'psiblast' || mode === 'tblastn' ? PROTEIN : NUCLEOTIDES;
  const subject = mode === 'blastp' || mode === 'psiblast' || mode === 'blastx' ? PROTEIN : NUCLEOTIDES;
  await paste(page, 'query', `>q1\n${query}\n`);
  await paste(page, 'subject', `>s1\n${subject}\n`);
  await submit(page);
  await waitStatus(page, number, 'completed');
  await chooseRun(page, number);
}

/** Adds the HSPs of every subject in the results shown to the Candidates and shows that tab. */
async function collect(page: Page): Promise<void> {
  await page.getByTestId('results-view-hits').click();
  await page.getByTestId('subject-mark-all').check();
  await page.getByTestId('subject-add').click();
  await page.getByTestId('tab-candidates').click();
  await expect(page.getByTestId('candidate-1')).toBeVisible();
}

/** Runs dustmasker on the Tools tab, as run `number`. */
async function mask(page: Page, number: number): Promise<void> {
  await openToolTab(page, 'masking');
  await described(page, 'ms-panel', 'ready');
  await page.getByTestId('ms-fasta-input').fill(`>m1\n${NUCLEOTIDES}${'A'.repeat(60)}\n`);
  await checked(page, 'ms-panel', 'ok');
  await page.getByTestId('ms-run-losat').click();
  await waitStatus(page, number, 'completed');
  await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', String(number));
}

test('after one visit LOSAT opens without a network, cross-origin isolated, and searches, runs a tool, and saves an output and the sequence of a hit', async ({
  page,
  context,
  profile,
  playwright,
  browserName,
  site,
}) => {
  // No file can come from the browser's HTTP cache.
  site.noStore = true;
  const release = releaseIn(DIST);
  await open(site, page);
  await offlineReady(page);
  expect(await pinned(page)).toBe(release.id);
  const stored = await kept(page);
  expect(Object.keys(stored).sort()).toEqual([PIN_CACHE, releaseCacheName(release.id)]);
  const { '/release.json': list, ...files } = stored[releaseCacheName(release.id)]!;
  expect(list).toBeDefined();
  expect(files).toEqual(filesOf(release));

  await site.stop();
  await openAgain(page);
  // Also after the browser was closed: nothing is left in its memory.
  await context.close();
  const again = await standIn(await openProfile(playwright[browserName], profile.dir), browserName);
  const other = await open(site, again);
  expect(await releaseOf(other)).toBe(release.id);
  expect(await other.evaluate(() => globalThis.crossOriginIsolated)).toBe(true);
  await offlineReady(other);

  const modes = BUILD_HAS_ENGINE ? ['blastn', 'blastp', 'blastx', 'tblastn', 'tblastx', 'psiblast'] : ['blastn'];
  for (const [i, mode] of modes.entries()) await search(other, i + 1, mode);
  await showOutput(other, 1, 0);
  const download = other.waitForEvent('download');
  await other.getByTestId('export-output').click();
  expect(await readFile((await (await download).path())!, 'latin1')).toContain(BUILD_HAS_ENGINE ? 'BLASTN (LOSAT ' : 'FAKE ENGINE OUTPUT');
  await chooseRun(other, 1);
  await collect(other);
  const sequence = other.waitForEvent('download');
  await other.getByTestId('extract-download').click();
  expect(await readFile((await (await sequence).path())!, 'latin1')).toMatch(/^>\S.*\n[A-Z\n]+$/);
  await mask(other, modes.length + 1);
  await expect(offlineState(other)).toHaveText('Works offline');
  await expect(notice(other)).toHaveCount(0);
  await again.close();
});

test('a search on several threads takes both engine modules from the kept release, also where the network does not answer', async ({ page, site }) => {
  test.skip(!BUILD_HAS_ENGINE, 'The FakeEngine loads no module.');
  site.noStore = true;
  await open(site, page);
  await offlineReady(page);
  // A request for a file of the release would hold the search until the test ends.
  for (const path of paths(releaseIn(DIST))) site.stalled.add(path);
  site.asked.length = 0;
  // With more than one thread, the page's first use of the engine asks for both modules together (module-loader.ts).
  await page.getByTestId('threads').selectOption('2');
  await search(page, 1);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-record')).toHaveAttribute('data-threads', '2');
  expect(site.asked.filter((path) => path !== '/release.json' && path !== SERVICE_WORKER_PATH)).toEqual([]);
});

test('inputs are checked, two at once too, in workers from the kept release, where the network does not answer', async ({ page, site }) => {
  test.skip(!BUILD_HAS_ENGINE, 'The FakeEngine checks an input without a worker.');
  site.noStore = true;
  await open(site, page);
  await offlineReady(page);
  for (const path of paths(releaseIn(DIST))) site.stalled.add(path);
  site.asked.length = 0;
  // Both checks ask for their worker's script at the same time (startInTurn, for WebKit).
  const file = (name: string) => ({ name: `${name}.fna`, mimeType: 'text/plain', buffer: Buffer.from(`>${name}\n${NUCLEOTIDES}\n`) });
  await Promise.all((['query', 'subject'] as const).map((role) => page.getByTestId(`${role}-files`).setInputFiles([file(`${role}1`), file(`${role}2`)])));
  for (const role of ['query', 'subject'] as const) {
    for (const index of [0, 1]) {
      await settled(page, role, index);
      await expect(page.getByTestId(`${role}-source-${index}-check`)).toHaveAttribute('data-check', 'ok');
    }
  }
  expect(site.asked.filter((path) => path !== '/release.json' && path !== SERVICE_WORKER_PATH)).toEqual([]);
});

test('another release on the site changes nothing until the user updates, which opens it whole', async ({ page, context, site, next }) => {
  const first = releaseIn(DIST);
  const second = releaseIn(next);
  await open(site, page);
  await offlineReady(page);

  site.dist = next;
  site.asked.length = 0;
  await openAgain(page);
  await offered(page);
  // The engine and the fonts are the same files, which this browser has.
  const bytes = newFiles(second, first).reduce((sum, file) => sum + file.size, 0);
  await expect(notice(page)).toContainText(`Downloads ${formatBytes(bytes)}`);
  await openAgain(page);
  expect(await releaseOf(page)).toBe(first.id);
  // The browser looks for a new service worker by itself, some time after a visit; here at once. It waits for the tabs.
  expect(await workers(page, true)).toEqual({ active: true, waiting: true });
  // Also after every tab was closed, when the new service worker takes over.
  await page.close();
  const tab = await open(site, context);
  await expect.poll(() => workers(tab)).toEqual({ active: true, waiting: false });
  expect(await releaseOf(tab)).toBe(first.id);
  expect(await pinned(tab)).toBe(first.id);
  await offered(tab);
  expect(await keptCaches(tab)).toEqual([PIN_CACHE, releaseCacheName(first.id)]);
  for (const path of await scripts(tab)) expect(paths(first)).toContain(path);
  // The site was asked for its newest release and for its service worker, and for nothing that another release has too.
  expect(new Set(site.asked)).toEqual(new Set(['/release.json', '/sw.js']));

  site.asked.length = 0;
  await update(tab);
  await opened(tab, second.id);
  await described(tab, 'search-panel', 'ready');
  await offlineReady(tab);
  await expect(notice(tab)).toHaveCount(0);
  expect(await pinned(tab)).toBe(second.id);
  const loaded = await scripts(tab);
  expect(loaded.length).toBeGreaterThan(0);
  for (const path of loaded) expect(paths(second)).toContain(path);
  // Only the new files were downloaded, each once.
  const wanted = newFiles(second, first).map((file) => file.path);
  expect(site.asked.filter((path) => path !== '/release.json' && path !== '/sw.js').sort()).toEqual([...wanted].sort());
  expect((await kept(tab))[releaseCacheName(second.id)]).toMatchObject(filesOf(second));
  // No tab is on the old release any more, but one that was opened from it may still load.
  expect(await keptCaches(tab)).toEqual([PIN_CACHE, ...[first.id, second.id].map(releaseCacheName)].sort());
  await afterOpeningTime(tab);

  await site.stop();
  await openAgain(tab);
  await expect.poll(() => keptCaches(tab)).toEqual([PIN_CACHE, releaseCacheName(second.id)]);
  expect(await releaseOf(tab)).toBe(second.id);
  await search(tab, 1);
});

test('each step of an update is told once and keeps the focus; Cancel and a failure leave the release', async ({ page, site, next }) => {
  const first = releaseIn(DIST);
  const download = newFiles(releaseIn(next), first);
  // A told text has plain spaces only (announcer.ts).
  const total = formatBytes(download.reduce((sum, file) => sum + file.size, 0)).replace(/\s/g, ' ');
  const last = download.filter((file) => isNamedByContent(file.path)).at(-1)!.path;
  const status = (text: string): Spoken => ({ kind: 'status', text });
  const available = status('A new version of LOSAT is available.');
  const starts = status(`Downloading ${total}…`);
  await listen(page);
  await open(site, page);
  await offlineReady(page);
  // The first visit tells that the site was saved; a later one only shows it.
  await expect.poll(() => toldOfReleases(page)).toEqual([status('Works offline')]);

  site.dist = next;
  site.stalled.add(last);
  await openAgain(page);
  await offered(page);
  const steps = [available];
  await expect.poll(() => toldOfReleases(page)).toEqual(steps);
  await fits(page);

  await pressEnter(page, 'update');
  // The files that both releases have, the engine among them, are copied before the first byte arrives.
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText(/Downloading .+ of .+…/, { timeout: KEEP_MS }));
  await expect.poll(() => focused(page)).toBe('update-cancel');
  await fits(page);
  await page.keyboard.press('Enter');
  await offered(page);
  await expect.poll(() => focused(page)).toBe('update');
  // Not the progress of the download.
  steps.push(starts, available);
  await expect.poll(() => toldOfReleases(page)).toEqual(steps);
  expect(await pinned(page)).toBe(first.id);
  expect(await keptCaches(page)).toEqual([PIN_CACHE, releaseCacheName(first.id)]);

  site.stalled.clear();
  site.cut.add(last);
  await page.keyboard.press('Enter');
  const failed = `LOSAT was not updated: ${RELEASE_FAILURES.network}.`;
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText(failed, { timeout: KEEP_MS }));
  await expect.poll(() => focused(page)).toBe('update');
  steps.push(starts, { kind: 'alert', text: failed });
  await expect.poll(() => toldOfReleases(page)).toEqual(steps);
  await fits(page);

  site.cut.clear();
  await paste(page, 'query', `>q1\n${NUCLEOTIDES}\n`);
  await pressEnter(page, 'update');
  const ready = 'The new version is ready. Reloading clears the inputs, options and results of this tab.';
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText(ready, { timeout: KEEP_MS }));
  await expect.poll(() => focused(page)).toBe('update-reload');
  steps.push(starts, status(ready));
  await expect.poll(() => toldOfReleases(page)).toEqual(steps);
  await fits(page);
  await pressEnter(page, 'update-later');
  await expect(notice(page)).toHaveCount(0);
  // The notice has gone: the focus goes on to what comes after it.
  await expect.poll(() => focused(page)).toBe('tab-search');
  expect(await toldOfReleases(page)).toEqual(steps);
});

test('the footer shows the whole release id and opens the licenses, also without a network', async ({ page, context, site }) => {
  const release = releaseIn(DIST);
  site.noStore = true;
  await open(site, page);
  await offlineReady(page);
  await site.stop();
  await openAgain(page);
  const footer = page.getByRole('contentinfo');
  await expect(footer.getByTestId('release').locator('summary')).toHaveText(`LOSAT ${release.version} (${release.id.slice(0, 8)})`);
  await expect(footer.getByTestId('release')).toHaveJSProperty('open', false);
  await footer.getByTestId('release').locator('summary').click();
  await expect(footer.getByTestId('release')).toHaveJSProperty('open', true);
  await expect(footer.getByTestId('release')).toContainText(`Release ${release.id}`);
  await footer.getByTestId('licenses').locator('summary').click();
  await fits(page);
  for (const { label, path } of LICENSE_LINKS) {
    const [file] = await Promise.all([context.waitForEvent('page'), footer.getByRole('link', { name: label, exact: true }).click()]);
    // The tab's address is empty until the file's response comes, which in WebKit it now and then never does.
    await arrives(file, new URL(path, page.url()).href);
    expect((await file.locator('body').innerText()).length, path).toBeGreaterThan(100);
    await file.close();
  }
});

test('the scripts that only a press loads are kept with the others: "Getting started", the self-test, the small example and the reader of -html results', async ({ page, site }) => {
  const release = releaseIn(DIST);
  // The self-test then runs 12 searches on every machine.
  await reportProcessors(page, 4);
  // Not in the browser's HTTP cache either.
  site.noStore = true;
  await open(site, page);
  await offlineReady(page);
  // The results of a run made with -html read them with a script of its own (application/results.ts).
  const byPress = ['GettingStarted', 'SelfTestPanel', 'self-test-run', 'small-example-digests', 'small-examples', 'outfmt0-html'].map((name) => {
    const [path, ...others] = paths(release).filter((path) => path.startsWith(`/assets/${name}-`) && isScript(path));
    expect([path, others], name).toEqual([expect.any(String), []]);
    return path!;
  });
  const loaded = async () => (await scripts(page)).filter((path) => byPress.includes(path));
  await site.stop();
  // A page of its own: the first one asked for every file, to keep it.
  await openAgain(page);
  expect(await loaded()).toEqual([]);
  await page.getByTestId('getting-started').click();
  await expect(page.getByTestId('getting-started-step')).toHaveCount(TUTORIAL_STEPS.length);
  await page.getByTestId('self-test').click();
  await page.getByTestId('self-test-start').click();
  await withStepTime(KEEP_MS, () => expect(page.getByTestId('self-test-panel')).toHaveAttribute('data-status', 'finished', { timeout: KEEP_MS }));
  await expect(page.getByTestId('self-test-summary')).toHaveText(BUILD_HAS_ENGINE ? /^All 12 searches gave the outputs of NCBI BLAST\+ / : FAKE_ENGINE);
  await page.getByTestId('example-small-16s').click();
  await expect(page.getByTestId('subject-source-0')).toContainText('16S_rRNA.fasta');
  await settled(page, 'subject');
  await settled(page, 'query');
  await expect(page.getByTestId('subject-source-0-summary')).toContainText('6 records');
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-html');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '1');
  await expect.poll(async () => new Set(await loaded())).toEqual(new Set(byPress));
  await expect(page.getByTestId('losat-unavailable')).toHaveCount(0);
});

test('a release that differs only in the response headers is offered, and every kept file then has its headers', async ({ page, site, folder }) => {
  const host = 'https://new.example';
  const second = buildWithOtherHeaders(DIST, join(folder, 'site'), host);
  await open(site, page);
  await offlineReady(page);
  site.dist = join(folder, 'site');
  await openAgain(page);
  await offered(page);
  await update(page);
  await opened(page, second.id);
  await offlineReady(page);
  await site.stop();
  await openAgain(page);
  const answered = await page.evaluate(
    async (asked) => {
      const all: Record<string, Record<string, string | null>> = {};
      for (const [path, names] of asked) {
        const { headers } = await fetch(path);
        all[path] = Object.fromEntries(names.map((name) => [name, headers.get(name)]));
      }
      return all;
    },
    second.files.map(({ path }) => [path, Object.keys(headersOf(second.headers, path))] as const),
  );
  expect(answered).toEqual(Object.fromEntries(second.files.map(({ path }) => [path, headersOf(second.headers, path)])));
  expect(answered['/']!['Content-Security-Policy']).toContain(host);
  await search(page, 1);
});

test('a site that goes back to an earlier release offers it, and Update opens it', async ({ page, site, next }) => {
  const earlier = releaseIn(DIST);
  site.dist = next;
  await open(site, page);
  await offlineReady(page);
  site.dist = DIST;
  await openAgain(page);
  await offered(page);
  expect(await releaseOf(page)).toBe(releaseIn(next).id);
  await update(page);
  await opened(page, earlier.id);
  await described(page, 'search-panel', 'ready');
  await offlineReady(page);
  await expect(notice(page)).toHaveCount(0);
  await site.stop();
  await openAgain(page);
  expect(await releaseOf(page)).toBe(earlier.id);
});

/** The site serves the service worker of web/deploy, after the script `before`, and the browser runs it. */
async function removeWorker(page: Page, site: DeployedSite, before = ''): Promise<void> {
  site.instead.set(SERVICE_WORKER_PATH, { type: 'text/javascript', body: before + readFileSync(EMERGENCY_WORKER, 'utf8') });
  // The browser looks for a new service worker by itself, some time after a visit; here at once. Firefox fails the call
  // when it has just done so.
  await page.evaluate(async () => (await navigator.serviceWorker.getRegistration('/'))?.update().catch(() => undefined));
  const removed = () => page.evaluate(async () => (await navigator.serviceWorker.getRegistration('/')) === undefined);
  // It waits 10 s for the deletions.
  await expect.poll(removed, { timeout: 30_000 }).toBe(true);
}

test('the emergency service worker of web/deploy opens the page of the site again, and a later release is kept as before', async ({
  page,
  site,
  next,
  folder,
}) => {
  const first = releaseIn(DIST);
  const old = join(folder, 'site');
  buildWithoutRelease(DIST, old);
  await open(site, page);
  await offlineReady(page);
  // A build of before a browser could keep a release: nothing tells this browser of it.
  site.dist = old;
  await openAgain(page);
  expect(await releaseOf(page)).toBe(first.id);

  await removeWorker(page, site);
  expect(await keptCaches(page)).toEqual([]);
  await openAgain(page);
  expect(await releaseOf(page)).toBeUndefined();
  await search(page, 1);
  // Where there is nothing to remove it does not install, so that a page does not take it for the real one.
  const refused = await page.evaluateHandle(async (path) => {
    const { installing, waiting, active } = await navigator.serviceWorker.register(path);
    return installing ?? waiting ?? active;
  }, SERVICE_WORKER_PATH);
  await expect.poll(() => refused.evaluate((worker) => worker?.state ?? 'redundant')).toBe('redundant');

  site.instead.clear();
  site.dist = next;
  page.on('dialog', (dialog) => void dialog.accept());
  await openAgain(page);
  expect(await releaseOf(page)).toBe(releaseIn(next).id);
  await offlineReady(page);
  expect(await pinned(page)).toBe(releaseIn(next).id);
});

for (const [how, answer] of [
  ['fails', "Promise.reject(new DOMException('broken', 'UnknownError'))"],
  ['never ends', 'new Promise(() => undefined)'],
] as const) {
  test(`the emergency service worker goes when the deletion of a release ${how}, and that release does not come back`, async ({ page, site, next }) => {
    const old = releaseCacheName(releaseIn(DIST).id);
    await open(site, page);
    await offlineReady(page);
    site.dist = next;
    const broken = `const remove = CacheStorage.prototype.delete;
      CacheStorage.prototype.delete = function (name) { return name === '${old}' ? ${answer} : remove.call(this, name); };\n`;
    await removeWorker(page, site, broken);
    expect(await keptCaches(page)).toEqual([old]);

    // The site's own service worker again.
    site.instead.clear();
    await openAgain(page);
    await offlineReady(page);
    await openAgain(page);
    expect(await releaseOf(page)).toBe(releaseIn(next).id);
    expect(await pinned(page)).toBe(releaseIn(next).id);
  });
}

for (const [name, breakSite, reason] of [
  ['a transfer breaks off', (site: DeployedSite, path: string) => void site.cut.add(path), RELEASE_FAILURES.network],
  ['a file is missing', (site: DeployedSite, path: string) => void site.instead.set(path, undefined), RELEASE_FAILURES.changed],
  [
    'a file has another content',
    (site: DeployedSite, path: string) => void site.instead.set(path, { type: 'text/html', body: '<title>Sign in</title>' }),
    RELEASE_FAILURES.changed,
  ],
] as const) {
  test(`an update that fails because ${name} keeps the release, and can be tried again`, async ({ page, site, next }) => {
    const first = releaseIn(DIST);
    const second = releaseIn(next);
    await open(site, page);
    await offlineReady(page);
    site.dist = next;
    breakSite(site, newFiles(second, first).filter((file) => isNamedByContent(file.path)).at(-1)!.path);
    await openAgain(page);
    await offered(page);
    await update(page);
    await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText(`LOSAT was not updated: ${reason}.`, { timeout: KEEP_MS }));
    expect(await pinned(page)).toBe(first.id);
    expect(await keptCaches(page)).toEqual([PIN_CACHE, releaseCacheName(first.id)]);
    await site.stop();
    await openAgain(page);
    expect(await releaseOf(page)).toBe(first.id);
    await offlineReady(page);

    await site.start();
    site.cut.clear();
    site.instead.clear();
    await openAgain(page);
    await offered(page);
    await update(page);
    await opened(page, second.id);
  });
}

test('two tabs of two releases both work, and the old release goes only when its last tab is closed', async ({ page, context, site, next }) => {
  const first = releaseIn(DIST);
  const second = releaseIn(next);
  const both = [PIN_CACHE, ...[first.id, second.id].map(releaseCacheName)].sort();
  // The site does not have the old release's scripts any more, and the browser's HTTP cache does not either.
  site.noStore = true;
  const old = page;
  await open(site, old);
  await offlineReady(old);
  await paste(old, 'query', `>q1\n${NUCLEOTIDES}\n`);

  site.dist = next;
  const tab = await open(site, context);
  await offered(tab);
  // With inputs in the form the page asks before it reloads.
  await paste(tab, 'query', `>q1\n${NUCLEOTIDES}\n`);
  await update(tab);
  await withStepTime(KEEP_MS, () => expect(notice(tab)).toContainText('The new version is ready. Reloading clears the inputs, options and results of this tab.', { timeout: KEEP_MS }));
  expect(await releaseOf(tab)).toBe(first.id);
  await notice(tab).getByRole('button', { name: 'Later' }).click();
  await expect(notice(tab)).toHaveCount(0);
  await expect(tab.getByTestId('query-source-0')).toBeVisible();

  // The next visit opens the new release, and the browser does not ask when the user reloads.
  const visit = await open(site, context);
  expect(await releaseOf(visit)).toBe(second.id);
  await tab.close();
  // The old tab loads the parts that it had not loaded yet: the results, the tools and the engine's workers.
  await search(old, 1);
  await mask(old, 2);
  await search(visit, 1);
  await mask(visit, 2);
  for (const path of await scripts(old)) expect(paths(second).filter(isScript)).not.toContain(path);
  for (const path of await scripts(visit)) expect(paths(first).filter(isScript)).not.toContain(path);
  await afterOpeningTime(visit);
  // A page start deletes before it finds that it is ready.
  await offlineReady(await open(site, context));
  expect(await keptCaches(visit)).toEqual(both);

  await old.close();
  const last = await open(site, context);
  await withStepTime(KEEP_MS, () => expect.poll(() => keptCaches(last), { timeout: KEEP_MS }).toEqual([PIN_CACHE, releaseCacheName(second.id)]));
  await search(visit, 3);
});

test('Reload after an update ends the work of the tab without the question of the browser', async ({ page, site, next }) => {
  await open(site, page);
  await offlineReady(page);
  site.dist = next;
  await openAgain(page);
  await offered(page);
  await search(page, 1);
  await update(page);
  const reloads = notice(page).getByRole('button', { name: 'Reload' });
  await withStepTime(KEEP_MS, () => expect(reloads).toBeVisible({ timeout: KEEP_MS }));
  const asked: string[] = [];
  page.on('dialog', (dialog) => {
    asked.push(dialog.type());
    void dialog.accept();
  });
  await reloads.click();
  await opened(page, releaseIn(next).id);
  expect(asked).toEqual([]);
});

test('Update asks before it clears an option, though the form holds no input', async ({ page, site, next }) => {
  await open(site, page);
  await offlineReady(page);
  site.dist = next;
  await openAgain(page);
  await offered(page);
  await openParameters(page);
  const extra = page.getByTestId('param-extra');
  await extra.fill('-html');
  await update(page);
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText('The new version is ready. Reloading clears the inputs, options and results of this tab.', { timeout: KEEP_MS }));
  await notice(page).getByRole('button', { name: 'Later' }).click();
  expect(await releaseOf(page)).toBe(releaseIn(DIST).id);
  await expect(extra).toHaveValue('-html');
});

test('an update asks before it clears the candidates and their notes, which stay when the user goes on', async ({ page, site, next }) => {
  await open(site, page);
  await offlineReady(page);
  site.dist = next;
  await openAgain(page);
  await offered(page);
  await search(page, 1);
  await collect(page);
  const note = page.getByTestId('candidate-note-1');
  await note.fill('the second exon');
  await update(page);
  const ready = 'The new version is ready. Reloading clears the inputs, options, results, candidates and notes of this tab.';
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText(ready, { timeout: KEEP_MS }));
  await fits(page);
  await notice(page).getByRole('button', { name: 'Later' }).click();
  await expect(notice(page)).toHaveCount(0);
  expect(await releaseOf(page)).toBe(releaseIn(DIST).id);
  await expect(note).toHaveValue('the second exon');
  // The browser asks a user who reloads the page.
  const question = page.waitForEvent('dialog');
  void page.evaluate(() => window.location.reload()).catch(() => undefined);
  const asked = await question;
  expect(asked.type()).toBe('beforeunload');
  await asked.dismiss();
  await expect(note).toHaveValue('the second exon');
});

test('Update during the self-test asks, as a reload ends it, and Later lets it end', async ({ page, site, next }) => {
  test.skip(!BUILD_HAS_ENGINE, 'The FakeEngine has no self-test.');
  await reportProcessors(page, 4);
  await open(site, page);
  await offlineReady(page);
  site.dist = next;
  await openAgain(page);
  await offered(page);
  // The self-test waits for the SHA-256 of its first outfmt 0, whose first line names the program; no file of the site begins so.
  await page.evaluate(() => {
    const digest = SubtleCrypto.prototype.digest;
    const held = new Promise<void>((resolve) => Object.assign(window, { letGo: resolve }));
    SubtleCrypto.prototype.digest = async function (algorithm, data) {
      const start = ArrayBuffer.isView(data) ? new Uint8Array(data.buffer, data.byteOffset, data.byteLength) : new Uint8Array(data);
      if (String.fromCharCode(...start.subarray(0, 7)) === 'BLASTN ') await held;
      return digest.call(this, algorithm, data);
    };
  });
  await page.getByTestId('self-test').click();
  await page.getByTestId('self-test-start').click();
  const selfTest = page.getByTestId('self-test-panel');
  await expect(selfTest).toHaveAttribute('data-status', 'running');
  await update(page);
  const ends = 'The new version is ready. Reloading ends the self-test and clears the inputs, options and results of this tab.';
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText(ends, { timeout: KEEP_MS }));
  await notice(page).getByRole('button', { name: 'Later' }).click();
  await page.evaluate(() => (window as unknown as { letGo: () => void }).letGo());
  await withStepTime(KEEP_MS, () => expect(selfTest).toHaveAttribute('data-status', 'finished', { timeout: KEEP_MS }));
  await expect(page.getByTestId('self-test-summary')).toHaveText(/^All 12 searches gave the outputs of NCBI BLAST\+ /);
  expect(await releaseOf(page)).toBe(releaseIn(DIST).id);
});

/** From the next opening of `page` on, it is not told that a search has ended: a search that runs goes on until the page is left. */
async function holdSearches(page: Page): Promise<void> {
  await page.addInitScript(() => {
    window.Worker = class extends Worker {
      constructor(url: string | URL, options?: WorkerOptions) {
        super(url, options);
        if (options?.name !== 'losat-engine') return;
        // Before the listener of the page (engine-worker/gateway.ts); a search that fails is told.
        this.addEventListener('message', (event: MessageEvent<{ type: string; phase?: string; ok?: boolean }>) => {
          const { type, phase, ok } = event.data;
          if ((type === 'phase' && phase === 'finalizing') || (type === 'done' && ok)) event.stopImmediatePropagation();
        });
      }
    };
  });
}

test('Reload after an update during a search says that it ends the search', async ({ page, site, next }) => {
  test.skip(!BUILD_HAS_ENGINE, 'The FakeEngine has no worker, and its search ends at once.');
  await holdSearches(page);
  await open(site, page);
  await offlineReady(page);
  site.dist = next;
  await openAgain(page);
  await offered(page);
  for (const role of ['query', 'subject'] as const) await paste(page, role, `>${role}\n${NUCLEOTIDES}\n`);
  await submit(page);
  const run = page.getByTestId('run-1-option');
  await withStepTime(KEEP_MS, () => expect(run).toHaveAttribute('data-status', 'running', { timeout: KEEP_MS }));
  await update(page);
  const ends = 'The new version is ready. Reloading ends the running search and clears the inputs, options and results of this tab.';
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText(ends, { timeout: KEEP_MS }));
  await expect(run).toHaveAttribute('data-status', 'running');
  const asked: string[] = [];
  page.on('dialog', (dialog) => {
    asked.push(dialog.type());
    void dialog.accept();
  });
  await notice(page).getByRole('button', { name: 'Reload' }).click();
  await opened(page, releaseIn(next).id);
  expect(asked).toEqual([]);
});

test('a first visit that cannot keep the site works, says why, and can try again', async ({ page, site }) => {
  const release = releaseIn(DIST);
  // A proxy's page instead of the service worker, then a transfer that breaks off.
  site.instead.set('/sw.js', { type: 'text/html', body: '<title>Sign in</title>' });
  await listen(page);
  await open(site, page);
  await withStepTime(KEEP_MS, () => expect(offlineState(page)).toContainText(unavailable(RELEASE_FAILURES.worker), { timeout: KEEP_MS }));
  site.instead.clear();
  // The last file of the list that the page has not loaded.
  site.cut.add('/THIRD_PARTY_NOTICES.txt');
  expect(await toldOfReleases(page)).toEqual([]);
  await pressEnter(page, 'offline-try-again');
  await withStepTime(KEEP_MS, () => expect(offlineState(page)).toContainText(unavailable(RELEASE_FAILURES.network), { timeout: KEEP_MS }));
  // What the user asked for is told, and the button that can help keeps the focus.
  const steps: Spoken[] = [{ kind: 'status', text: unavailable(RELEASE_FAILURES.network) }];
  await expect.poll(() => toldOfReleases(page)).toEqual(steps);
  expect(await focused(page)).toBe('offline-try-again');
  await fits(page);
  expect(await pinned(page)).toBeUndefined();
  expect(await keptCaches(page)).toEqual([]);
  await search(page, 1);
  site.cut.clear();
  await pressEnter(page, 'offline-try-again');
  await offlineReady(page);
  expect(await pinned(page)).toBe(release.id);
  steps.push({ kind: 'status', text: 'Works offline' });
  await expect.poll(() => toldOfReleases(page)).toEqual(steps);
  await expect.poll(() => focused(page)).toBe('offline-state');
  // The line holds the focus that its Try again left only until the focus moves on (WA2-AX-04): then it is text again, so
  // a mouse click on it focuses nothing, as on any text, and Shift+Tab after the click goes to the control before it.
  const line = offlineState(page);
  await page.keyboard.press('Tab');
  expect.soft(await focused(page), 'Tab from the line').not.toBe('offline-state');
  await expect.soft(line, 'the line once the focus moved on').not.toHaveAttribute('tabindex');
  const box = (await line.boundingBox())!;
  await page.mouse.click(box.x + 10, box.y + box.height / 2);
  expect.soft(await focused(page), 'the line clicked').toBe('BODY');
  await page.keyboard.press('Shift+Tab');
  expect.soft(await focused(page), 'Shift+Tab after the line clicked').toBe('self-test');
});

test('in a private window LOSAT is kept again when the browser dropped what it kept', async ({ browser, browserName, site }) => {
  const release = releaseIn(DIST);
  const context = await standIn(await browser.newContext(), browserName);
  try {
    const first = await open(site, context);
    await offlineReady(first);
    // A new service worker takes over once the tabs of the old one are closed: at that moment nothing of the site runs.
    site.instead.set(SERVICE_WORKER_PATH, { type: 'text/javascript', body: `${readFileSync(join(DIST, SERVICE_WORKER_PATH), 'utf8')}\n// next` });
    expect(await workers(first, true)).toEqual({ active: true, waiting: true });
    await first.close();
    const page = await open(site, context);
    await expect.poll(() => workers(page)).toEqual({ active: true, waiting: false });
    await offlineReady(page);
    expect(await pinned(page)).toBe(release.id);
    expect((await kept(page))[releaseCacheName(release.id)]).toMatchObject(filesOf(release));

    await site.stop();
    await openAgain(page);
    await offlineReady(page);
    await search(page, 1);
  } finally {
    await context.close();
  }
});

test("where the browser blocks the site's data LOSAT works, says that it does not open without a network, and is always the newest", async ({
  playwright,
  browserName,
  site,
  next,
}) => {
  // As in private-window.spec.ts: Firefox has the setting; the others only refuse the service worker.
  const browser = await playwright[browserName].launch(
    browserName === 'firefox' ? { firefoxUserPrefs: { 'network.cookie.cookieBehavior': 2 } } : {},
  );
  try {
    const context = await standIn(await browser.newContext(browserName === 'firefox' ? {} : { serviceWorkers: 'block' }), browserName);
    const page = await open(site, context);
    // Without "Try again", which could not help.
    const refused = unavailable(RELEASE_FAILURES.blocked);
    await withStepTime(KEEP_MS, () => expect(offlineState(page)).toHaveText(refused, { timeout: KEEP_MS }));
    await search(page, 1);
    page.on('dialog', (dialog) => void dialog.accept());
    site.dist = next;
    await openAgain(page);
    expect(await releaseOf(page)).toBe(releaseIn(next).id);
    await withStepTime(KEEP_MS, () => expect(offlineState(page)).toHaveText(refused, { timeout: KEEP_MS }));
    await expect(notice(page)).toHaveCount(0);
    await search(page, 1);
  } finally {
    await browser.close();
  }
});
