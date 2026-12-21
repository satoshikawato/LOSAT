// Use without a network and the update that only the user makes (requirement REQ-17, plan 6.2 V-OFF), on a built site
// that the test itself serves (support/site.ts): the site can be down, or serve another release. What the browser keeps
// is read from Cache Storage and from the page's own release id.
//
// The other specs run without a service worker (playwright.config.ts); this one tests it, in a profile on disk as a user
// has it (support/profile.ts). In WebKit's default context, which is a private window, once a new service worker has taken
// over from an older one, no visit is answered from what the browser keeps: each opens the site's newest release from the
// network (a probe, 2026-12-21; in a profile on disk the kept release opens).
import { mkdtempSync, rmSync } from 'node:fs';
import { readFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { expect, type BrowserContext, type JSHandle, type Page } from '@playwright/test';
import type { ReleaseState, ReleaseUpdates } from '../../src/application/release';
import { isNamedByContent, type Release, type ReleaseFile } from '../../src/domain/release';
import { OPENING_MS } from '../../src/infra/browser/release-store';
import { newPin, PIN_CACHE, PIN_PATH, releaseCacheName } from '../../src/infra/service-worker/release-caches';
import { BUILD_HAS_ENGINE } from './support/browser';
import { navigate, reload } from './support/navigate';
import { checked, chooseRun, described, openToolTab, paste, program, showOutput, submit, waitStatus } from './support/search';
import { openProfile, test as base } from './support/profile';
import { buildNextRelease, DeployedSite, DIST, releaseIn } from './support/site';
import { standInWakeLock } from './support/test';

/** WebKit's wake lock can end the page in the middle of a search (support/test.ts). */
async function standIn(context: BrowserContext, browserName: string): Promise<BrowserContext> {
  if (browserName === 'webkit') await context.addInitScript(standInWakeLock);
  return context;
}

const test = base.extend<{ site: DeployedSite }, { next: string }>({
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
});
test.use({ serviceWorkers: 'allow' });
test.setTimeout(BUILD_HAS_ENGINE ? 240_000 : 90_000);

/** Keeping a release: with the engine, 18.5 MB are downloaded, checked and stored. */
const KEEP_MS = 60_000;
const NUCLEOTIDES = 'GATTACAGGCTTACGATCGATTGCCATAGCTAGGCTAACGTTAGCCATGCAAGTCCGATAC';
const PROTEIN = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK';

const READY: ReleaseState['offline'] = { kind: 'ready' };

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

/** The release that the page belongs to. */
const releaseOf = (page: Page) => page.evaluate(() => document.querySelector<HTMLMetaElement>('meta[name="losat-release"]')?.content);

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

/**
 * The state of the page's release and the user's acts (application/release.ts), from the props of the page's Vue
 * application, where every build has them.
 */
function updates(page: Page): Promise<JSHandle<ReleaseUpdates>> {
  return page.evaluateHandle(() => {
    const root = document.querySelector('#app') as unknown as { __vue_app__: { _props: { releases: ReleaseUpdates } } };
    return root.__vue_app__._props.releases;
  });
}

const stateOf = async (page: Page): Promise<ReleaseState> => (await updates(page)).evaluate((releases) => releases.state.get());

/** Waits until this browser keeps the page's release for use without a network and the service worker answers the page. */
async function offlineReady(page: Page): Promise<void> {
  await expect.poll(async () => (await stateOf(page)).offline, { timeout: KEEP_MS }).toEqual(READY);
  await expect.poll(() => page.evaluate(() => navigator.serviceWorker.controller?.state)).toBe('activated');
}

/** Which service workers the site has in this browser; `look`: after the browser has looked for a new one on the site. */
const workers = (page: Page, look = false) =>
  page.evaluate(async (look) => {
    const found = (await navigator.serviceWorker.getRegistration('/'))!;
    if (look) await found.update();
    // The new one is installed before it waits.
    for (let left = 100; found.installing !== null && left > 0; left--) await new Promise((next) => setTimeout(next, 50));
    return { active: found.active !== null, waiting: found.waiting !== null };
  }, look);

/** The user's Update; `ends`: the state of the update that it comes to. */
async function update(page: Page, ends: 'downloaded' | 'failed'): Promise<ReleaseState['update']> {
  await (await updates(page)).evaluate((releases) => void releases.update());
  await expect.poll(async () => (await stateOf(page)).update.kind, { timeout: KEEP_MS }).toBe(ends);
  return (await stateOf(page)).update;
}

async function offered(page: Page): Promise<ReleaseState['update']> {
  await expect.poll(async () => (await stateOf(page)).update.kind, { timeout: KEEP_MS }).toBe('available');
  return (await stateOf(page)).update;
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

test('after one visit LOSAT opens without a network, cross-origin isolated, and searches, runs a tool and saves an output', async ({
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
  await mask(other, modes.length + 1);
  expect(await stateOf(other)).toMatchObject({ offline: READY, update: { kind: 'none' } });
  await again.close();
});

test('another release on the site changes nothing until the user updates, which opens it whole', async ({ page, context, site, next }) => {
  const first = releaseIn(DIST);
  const second = releaseIn(next);
  await open(site, page);
  await offlineReady(page);

  site.dist = next;
  site.asked.length = 0;
  await openAgain(page);
  expect(await offered(page)).toEqual({
    kind: 'available',
    release: second.id,
    // The engine and the fonts are the same files, which this browser has.
    bytes: newFiles(second, first).reduce((sum, file) => sum + file.size, 0),
  });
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
  await (await updates(tab)).evaluate((releases) => void releases.update());
  await expect.poll(() => releaseOf(tab).catch(() => undefined), { timeout: KEEP_MS }).toBe(second.id);
  await described(tab, 'search-panel', 'ready');
  await offlineReady(tab);
  expect(await stateOf(tab)).toMatchObject({ own: second.id, update: { kind: 'none' } });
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

for (const [name, breakSite, reason] of [
  ['a transfer breaks off', (site: DeployedSite, path: string) => void site.cut.add(path), 'the files could not be downloaded; check the network connection'],
  ['a file is missing', (site: DeployedSite, path: string) => void site.instead.set(path, undefined), 'the site changed while LOSAT was downloading it'],
  [
    'a file has another content',
    (site: DeployedSite, path: string) => void site.instead.set(path, { type: 'text/html', body: '<title>Sign in</title>' }),
    'the site changed while LOSAT was downloading it',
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
    expect(await update(page, 'failed')).toMatchObject({ kind: 'failed', release: second.id, reason });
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
    await (await updates(page)).evaluate((releases) => void releases.update());
    await expect.poll(() => releaseOf(page).catch(() => undefined), { timeout: KEEP_MS }).toBe(second.id);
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
  expect(await update(tab, 'downloaded')).toEqual({ kind: 'downloaded', release: second.id });
  expect(await releaseOf(tab)).toBe(first.id);
  await (await updates(tab)).evaluate((releases) => releases.later());
  expect((await stateOf(tab)).update).toEqual({ kind: 'none' });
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
  await expect.poll(() => keptCaches(last), { timeout: KEEP_MS }).toEqual([PIN_CACHE, releaseCacheName(second.id)]);
  await search(visit, 3);
});

test('Reload after an update ends the work of the tab without the question of the browser', async ({ page, site, next }) => {
  await open(site, page);
  await offlineReady(page);
  site.dist = next;
  await openAgain(page);
  await offered(page);
  await search(page, 1);
  await update(page, 'downloaded');
  const asked: string[] = [];
  page.on('dialog', (dialog) => {
    asked.push(dialog.type());
    void dialog.accept();
  });
  await (await updates(page)).evaluate((releases) => releases.reload());
  await expect.poll(() => releaseOf(page).catch(() => undefined), { timeout: KEEP_MS }).toBe(releaseIn(next).id);
  expect(asked).toEqual([]);
});

test('a first visit that cannot keep the site works, says why, and can try again', async ({ page, site }) => {
  const release = releaseIn(DIST);
  // A proxy's page instead of the service worker, then a transfer that breaks off.
  site.instead.set('/sw.js', { type: 'text/html', body: '<title>Sign in</title>' });
  await open(site, page);
  const unavailable = (reason: string) => ({ kind: 'unavailable', reason, retry: true });
  await expect
    .poll(async () => (await stateOf(page)).offline, { timeout: KEEP_MS })
    .toEqual(unavailable('this browser could not start LOSAT for use without a network'));
  site.instead.clear();
  // The last file of the list that the page has not loaded.
  site.cut.add('/THIRD_PARTY_NOTICES.txt');
  await (await updates(page)).evaluate((releases) => releases.tryAgain());
  await expect
    .poll(async () => (await stateOf(page)).offline, { timeout: KEEP_MS })
    .toEqual(unavailable('the files could not be downloaded; check the network connection'));
  expect(await pinned(page)).toBeUndefined();
  expect(await keptCaches(page)).toEqual([]);
  await search(page, 1);
  site.cut.clear();
  await (await updates(page)).evaluate((releases) => releases.tryAgain());
  await offlineReady(page);
  expect(await pinned(page)).toBe(release.id);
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
    const refused = { kind: 'unavailable', reason: 'this browser does not let the site store files in this window', retry: false };
    await expect.poll(async () => (await stateOf(page)).offline, { timeout: KEEP_MS }).toEqual(refused);
    await search(page, 1);
    page.on('dialog', (dialog) => void dialog.accept());
    site.dist = next;
    await openAgain(page);
    expect(await releaseOf(page)).toBe(releaseIn(next).id);
    await expect.poll(async () => (await stateOf(page)).offline, { timeout: KEEP_MS }).toEqual(refused);
    expect((await stateOf(page)).update).toEqual({ kind: 'none' });
    await search(page, 1);
  } finally {
    await browser.close();
  }
});
