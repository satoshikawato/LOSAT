// The releases that a browser keeps (src/infra/browser/release-store.ts; requirement REQ-17), on in-memory stand-ins of
// Cache Storage, Web Locks and the site, with several tabs of one browser.
import { describe, expect, it, vi } from 'vitest';
import type { DownloadProgress } from '../../src/ports/release';
import { browserReleases, OPENING_MS, ReleaseStore } from '../../src/infra/browser/release-store';
import { PIN_CACHE, PIN_PATH, PINNED_AT, releaseCacheName } from '../../src/infra/service-worker/release-caches';
import { keptAnswer, ruleOf } from '../../src/infra/service-worker/rules';
import { FakeBrowser, ORIGIN, release } from './support/release-browser';

const ENGINE = 'e'.repeat(2 * 1024 * 1024);
/** Two releases that share the engine and differ in the page, the app and an icon. */
const FILES_A = { '/': 'page a', '/assets/app-aaaaaaaa.js': 'app a', '/engine/serial-01.wasm.gzip': ENGINE, '/favicon.svg': 'icon a', '/LICENSE.txt': 'licence' };
const FILES_B = { '/': 'page b', '/assets/app-bbbbbbbb.js': 'app b', '/engine/serial-01.wasm.gzip': ENGINE, '/favicon.svg': 'icon b', '/LICENSE.txt': 'licence' };
const [ID_A, ID_B, ID_C] = ['a', 'b', 'c'].map((digit) => digit.repeat(16)) as [string, string, string];
const [A, B, C] = [ID_A, ID_B, ID_C].map(releaseCacheName) as [string, string, string];

/** A browser that keeps release A, pinned; the site serves B. */
async function updated() {
  const browser = new FakeBrowser();
  const a = browser.site.publish('a', FILES_A);
  const tab = browser.tab(ID_A);
  expect(await tab.store.hold()).toEqual({ ok: true, value: undefined });
  expect(await tab.store.keep(a, { onlyIfNoneIsPinned: true })).toEqual({ ok: true, value: undefined });
  const b = browser.site.publish('b', FILES_B);
  browser.site.asked.length = 0;
  return { browser, tab, a, b };
}

async function pin(browser: FakeBrowser): Promise<string | undefined> {
  return (await browser.caches.match(PIN_PATH, { cacheName: PIN_CACHE }))?.text();
}

const visit = { method: 'GET', url: `${ORIGIN}/`, mode: 'navigate', cache: 'default' } as const;

describe('keep', () => {
  it('stores every file, the list last, and pins the release, which the service worker then opens with its headers', async () => {
    const browser = new FakeBrowser();
    const a = browser.site.publish('a', FILES_A);
    const { store } = browser.tab(ID_A);
    const progress: DownloadProgress[] = [];
    expect(await store.pinned()).toEqual({ ok: true, value: undefined });
    expect(await store.latest()).toEqual({ ok: true, value: a });
    expect(await store.keep(a, { onProgress: (each) => progress.push(each) })).toEqual({ ok: true, value: undefined });

    expect(browser.files(A)?.slice().sort()).toEqual([...Object.keys(FILES_A), '/release.json'].sort());
    expect(browser.files(A)?.at(-1)).toBe('/release.json');
    expect(await store.pinned()).toEqual({ ok: true, value: ID_A });
    const total = a.files.reduce((sum, file) => sum + file.size, 0);
    expect(progress[0]).toEqual({ bytes: 0, total });
    expect(progress.at(-1)).toEqual({ bytes: total, total });

    const page = await keptAnswer(ruleOf(visit, ORIGIN), browser.caches as unknown as CacheStorage);
    expect(await page?.text()).toBe('page a');
    expect(page?.headers.get('Cross-Origin-Opener-Policy')).toBe('same-origin');
    expect(page?.headers.get('Cross-Origin-Embedder-Policy')).toBe('require-corp');
    // The stored file is the decompressed one.
    for (const name of ['Content-Encoding', 'Content-Length', 'Vary']) expect(page?.headers.has(name), name).toBe(false);
  });

  it('asks the site itself for a file whose name is the same in every release, and the browser first for the others', async () => {
    const browser = new FakeBrowser();
    const { store } = browser.tab(ID_A);
    await store.keep(browser.site.publish('a', FILES_A));
    expect(Object.fromEntries(browser.site.asked.map(({ path, cache }) => [path, cache]))).toEqual({
      '/': 'no-store',
      '/favicon.svg': 'no-store',
      '/LICENSE.txt': 'no-store',
      '/assets/app-aaaaaaaa.js': 'default',
      '/engine/serial-01.wasm.gzip': 'default',
    });
  });

  it('downloads of another release only what no kept release has', async () => {
    const { browser, tab, b } = await updated();
    const changed = ['/', '/assets/app-bbbbbbbb.js', '/favicon.svg'];
    const bytes = b.files.filter((file) => changed.includes(file.path)).reduce((sum, file) => sum + file.size, 0);
    expect(await tab.store.toDownload(b)).toBe(bytes);
    expect(browser.files(B)).toBeUndefined();
    const progress: DownloadProgress[] = [];
    expect(await tab.store.keep(b, { onProgress: (each) => progress.push(each) })).toEqual({ ok: true, value: undefined });
    expect(browser.site.downloaded.sort()).toEqual(changed);
    expect(progress.at(-1)).toEqual({ bytes, total: bytes });
    expect(await pin(browser)).toBe(ID_B);
    expect(browser.files(B)).toHaveLength(6);
    expect(await tab.store.toDownload(b)).toBe(0);
    // Release A, which this tab still runs, is as it was.
    expect(await (await browser.caches.match('/favicon.svg', { cacheName: A }))?.text()).toBe('icon a');
  });

  it('gives every file the headers of its release, also one that comes from an older release or from the HTTP cache', async () => {
    const { browser, tab } = await updated();
    const b = browser.site.publish('b', FILES_B, [
      ['/*', { 'Content-Security-Policy': "default-src 'self'" }],
      ['/engine/*', { 'Content-Type': 'application/gzip' }],
    ]);
    // The HTTP cache has the script since a time when the site sent other headers.
    browser.site.instead.set('/assets/app-bbbbbbbb.js', [() => new Response('app b', { headers: { 'Content-Type': 'text/javascript', 'X-Old': '1' } })]);
    expect(await tab.store.keep(b)).toEqual({ ok: true, value: undefined });
    const kept = async (path: string) => Object.fromEntries((await browser.caches.match(path, { cacheName: B }))!.headers);
    const csp = { 'content-security-policy': "default-src 'self'" };
    expect(await kept('/')).toEqual({ ...csp, 'content-type': 'text/html; charset=utf-8' });
    expect(await kept('/LICENSE.txt')).toEqual({ ...csp, 'content-type': 'text/plain' });
    expect(await kept('/engine/serial-01.wasm.gzip')).toEqual({ ...csp, 'content-type': 'application/gzip' });
    expect(await kept('/assets/app-bbbbbbbb.js')).toEqual({ ...csp, 'content-type': 'text/javascript' });
    expect(await (await browser.caches.match('/engine/serial-01.wasm.gzip', { cacheName: B }))?.text()).toBe(ENGINE);
  });

  it('downloads a large file with no other beside it, and never more than four', async () => {
    const browser = new FakeBrowser();
    const small = Object.fromEntries(Array.from({ length: 12 }, (_, i) => [`/assets/chunk${i}-01234567.js`, `chunk ${i}`]));
    const a = browser.site.publish('a', { ...FILES_A, '/engine/threads-01.wasm.gzip': `${ENGINE}t`, ...small });
    const open = new Set<string>();
    let most = 0;
    browser.site.onBody = (path, change) => {
      if (change === 1) open.add(path);
      else open.delete(path);
      most = Math.max(most, open.size);
      if (path.startsWith('/engine/')) expect([...open].filter((each) => each !== path)).toEqual([]);
    };
    expect((await browser.tab(ID_A).store.keep(a)).ok).toBe(true);
    expect(most).toBe(4);
  });

  it('lets a second tab that prepares the same release wait, and find it kept', async () => {
    const browser = new FakeBrowser();
    const a = browser.site.publish('a', FILES_A);
    const [one, two] = [browser.tab(ID_A), browser.tab(ID_A)];
    const options = { onlyIfNoneIsPinned: true };
    expect(await Promise.all([one.store.keep(a, options), two.store.keep(a, options)])).toEqual([
      { ok: true, value: undefined },
      { ok: true, value: undefined },
    ]);
    expect(browser.site.downloaded.sort()).toEqual(Object.keys(FILES_A).sort());
  });

  it('keeps a whole release in the second tab when the first one fails and deletes what it stored', async () => {
    const browser = new FakeBrowser();
    const a = browser.site.publish('a', FILES_A);
    browser.site.instead.set('/engine/serial-01.wasm.gzip', [() => new Response('', { status: 503 })]);
    const [one, two] = [browser.tab(ID_A), browser.tab(ID_A)];
    expect(await Promise.all([one.store.keep(a), two.store.keep(a)])).toEqual([
      { ok: false, why: 'network' },
      { ok: true, value: undefined },
    ]);
    expect(browser.files(A)).toHaveLength(6);
    expect(await two.store.pinned()).toEqual({ ok: true, value: ID_A });
  });

  it('goes on where a tab that was closed stopped, as a pin to an incomplete release opens nothing', async () => {
    const browser = new FakeBrowser();
    const a = browser.site.publish('a', FILES_A);
    const { store } = browser.tab(ID_A);
    await store.keep(a);
    for (const path of ['/release.json', '/engine/serial-01.wasm.gzip']) browser.caches.stored.get(A)!.delete(path);
    browser.site.asked.length = 0;

    expect(await store.pinned()).toEqual({ ok: true, value: undefined });
    expect(await keptAnswer(ruleOf(visit, ORIGIN), browser.caches as unknown as CacheStorage)).toBeUndefined();
    expect((await store.keep(a, { onlyIfNoneIsPinned: true })).ok).toBe(true);
    expect(browser.site.downloaded).toEqual(['/engine/serial-01.wasm.gzip']);
    expect(await store.pinned()).toEqual({ ok: true, value: ID_A });
  });

  it.each([
    ['a', FILES_A],
    ['b', FILES_B],
  ] as const)('keeps release %s where the browser emptied its caches, as a private window of WebKit does', async (digit, files) => {
    const { browser, tab } = await updated();
    const newest = browser.site.publish(digit, files);
    browser.caches.empty();
    expect(await tab.store.pinned()).toEqual({ ok: true, value: undefined });
    expect(await tab.store.keep(newest, { onlyIfNoneIsPinned: true })).toEqual({ ok: true, value: undefined });
    expect(await tab.store.pinned()).toEqual({ ok: true, value: newest.id });
    expect(browser.files(releaseCacheName(newest.id))?.slice().sort()).toEqual([...Object.keys(files), '/release.json'].sort());
  });

  it('changes the pin in one step: a visit finds the old one until the new one is there', async () => {
    const { browser, tab, b } = await updated();
    const deleted = vi.spyOn(browser.caches, 'delete');
    await tab.store.keep(b);
    expect(await pin(browser)).toBe(ID_B);
    expect(deleted).not.toHaveBeenCalledWith(PIN_CACHE);
  });

  it('moves no pin for a page that only prepares its own release', async () => {
    const { browser, a, b, tab } = await updated();
    await tab.store.keep(b);
    expect((await browser.tab(ID_A).store.keep(a, { onlyIfNoneIsPinned: true })).ok).toBe(true);
    expect(await pin(browser)).toBe(ID_B);
  });

  it('pins a release that is kept already without asking the site', async () => {
    const { browser, a, b, tab } = await updated();
    await tab.store.keep(b);
    browser.site.asked.length = 0;
    browser.site.online = false;
    expect((await tab.store.keep(a)).ok).toBe(true);
    expect(await pin(browser)).toBe(ID_A);
    expect(browser.site.asked).toEqual([]);
  });
});

describe('a failure of keep leaves the pin and deletes the incomplete release', () => {
  /** What became of an update to B, and that nothing of it is left. */
  async function failed(prepare: (browser: FakeBrowser, stop: AbortController) => void, limits: Parameters<FakeBrowser['tab']>[1] = {}) {
    const { browser, b } = await updated();
    const stop = new AbortController();
    prepare(browser, stop);
    const kept = await browser.tab(ID_A, limits).store.keep(b, { signal: stop.signal });
    browser.caches.refusal = undefined;
    expect(await pin(browser)).toBe(ID_A);
    expect(browser.files(B)).toBeUndefined();
    expect(browser.files(A)).toHaveLength(6);
    return { kept, browser };
  }

  it('says that the site changed when it no longer has a file', async () => {
    const { kept, browser } = await failed(({ site }) => site.publish('c', Object.fromEntries(Object.entries(FILES_B).filter(([path]) => path !== '/assets/app-bbbbbbbb.js'))));
    expect(kept).toEqual({ ok: false, why: 'changed' });
    expect(browser.site.asked.filter(({ path }) => path === '/assets/app-bbbbbbbb.js').map(({ cache }) => cache)).toEqual(['default', 'reload']);
  });

  it('says so when a file has another content, of the same size, shorter or longer', async () => {
    for (const other of ['icon c', 'icon', 'icon b, longer']) {
      const { kept } = await failed(({ site }) => site.publish('c', { ...FILES_B, '/favicon.svg': other }));
      expect(kept, other).toEqual({ ok: false, why: 'changed' });
    }
  });

  it.each<[string, (browser: FakeBrowser) => void]>([
    ['without a network', ({ site }) => void (site.online = false)],
    ['for an error of the server', ({ site }) => void site.instead.set('/', [() => new Response('', { status: 503 })])],
    [
      'for a download that breaks off',
      ({ site }) => void site.instead.set('/', [() => new Response(new ReadableStream({ start: (controller) => controller.error(new TypeError('network error')) }))]),
    ],
  ])('says that the files could not be downloaded %s', async (_, prepare) => {
    expect((await failed(prepare)).kept).toEqual({ ok: false, why: 'network' });
  });

  it('ends a download that stands still', async () => {
    const stall = (init: RequestInit) =>
      new Promise<Response>((_, reject) => init.signal!.addEventListener('abort', () => reject(new DOMException('aborted', 'AbortError'))));
    const { kept } = await failed(({ site }) => void site.instead.set('/', [stall]), { stalledMs: 20 });
    expect(kept).toEqual({ ok: false, why: 'network' });
  });

  it('says that there is no space when it runs out in the middle, and works again once there is', async () => {
    const { kept, browser } = await failed(({ caches }) => void (caches.quota = ENGINE.length + 200));
    expect(kept).toEqual({ ok: false, why: 'full' });
    browser.caches.quota = Number.POSITIVE_INFINITY;
    expect((await browser.tab(ID_A).store.keep(release('b', FILES_B))).ok).toBe(true);
  });

  it('says that the browser could not store the files for another refusal, and that it blocks them for a SecurityError', async () => {
    expect((await failed(({ caches }) => void (caches.refusal = new DOMException('disk', 'UnknownError')))).kept).toEqual({ ok: false, why: 'storage' });
    expect((await failed(({ caches }) => void (caches.refusal = new DOMException('refused', 'SecurityError')))).kept).toEqual({ ok: false, why: 'blocked' });
  });

  it('is cancelled by the signal, before and during the download', async () => {
    expect((await failed((_, stop) => stop.abort())).kept).toEqual({ ok: false, why: 'cancelled' });
    const { kept } = await failed(({ site }, stop) => {
      site.onBody = () => stop.abort();
    });
    expect(kept).toEqual({ ok: false, why: 'cancelled' });
  });

  it('is cancelled while it waits for another tab', async () => {
    const { browser, tab, b } = await updated();
    let answer: (response: Response) => void = () => undefined;
    browser.site.instead.set('/', [() => new Promise<Response>((resolve) => (answer = resolve))]);
    const first = tab.store.keep(b);
    await vi.waitFor(() => expect(browser.site.downloaded).toContain('/'));
    const stop = new AbortController();
    const second = browser.tab(ID_A).store.keep(b, { signal: stop.signal });
    await new Promise((resolve) => setTimeout(resolve));
    stop.abort();
    expect(await second).toEqual({ ok: false, why: 'cancelled' });
    answer(new Response(FILES_B['/']));
    expect((await first).ok).toBe(true);
    expect(await pin(browser)).toBe(ID_B);
  });
});

it('asks once more, past the HTTP cache, for a file that the cache has wrongly', async () => {
  const { browser, tab, b } = await updated();
  browser.site.instead.set('/assets/app-bbbbbbbb.js', [() => new Response('gone', { status: 404 })]);
  const progress: DownloadProgress[] = [];
  expect((await tab.store.keep(b, { onProgress: (each) => progress.push(each) })).ok).toBe(true);
  browser.site.instead.set('/assets/app-cccccccc.js', [() => new Response('app b')]);
  const c = browser.site.publish('c', { ...FILES_B, '/': 'page c', '/assets/app-cccccccc.js': 'app c' });
  expect((await tab.store.keep(c, { onProgress: (each) => progress.push(each) })).ok).toBe(true);
  // The bytes of the wrong answer do not count.
  expect(progress.at(-1)).toEqual({ bytes: 11, total: 11 });
  expect(await (await browser.caches.match('/assets/app-cccccccc.js', { cacheName: C }))?.text()).toBe('app c');
});

describe('cleanUp', () => {
  it('deletes a release once it is not pinned and its last tab is closed', async () => {
    const { browser, tab, b } = await updated();
    const other = browser.tab(ID_A);
    await other.store.hold();
    expect(await tab.store.cleanUp()).toEqual({ ok: true, value: false });
    await tab.store.keep(b);
    tab.close();
    const next = browser.tab(ID_B);
    await next.store.hold();
    browser.now += OPENING_MS;
    expect(await next.store.cleanUp()).toEqual({ ok: true, value: false });
    expect(browser.files(A)).toHaveLength(6);
    other.close();
    expect(await next.store.cleanUp()).toEqual({ ok: true, value: true });
    expect([...browser.caches.stored.keys()].sort()).toEqual([PIN_CACHE, B].sort());
  });

  it('deletes what a closed tab left incomplete, and nothing that is not a release', async () => {
    const { browser, tab } = await updated();
    await browser.caches.open(C);
    await browser.caches.open('other');
    browser.now += OPENING_MS;
    expect(await tab.store.cleanUp()).toEqual({ ok: true, value: true });
    expect([...browser.caches.stored.keys()].sort()).toEqual([A, PIN_CACHE, 'other'].sort());
  });

  it('deletes at once what a closed tab left in a browser that keeps no release', async () => {
    const browser = new FakeBrowser();
    await browser.caches.open(C);
    expect(await browser.tab(ID_A).store.cleanUp()).toEqual({ ok: true, value: true });
    expect([...browser.caches.stored.keys()]).toEqual([]);
  });

  it('leaves the release that lost the pin for ten minutes to a page that was opened from it before', async () => {
    const { browser, tab, b } = await updated();
    // Far from the time at which A was pinned: only that of B counts.
    browser.now += 24 * OPENING_MS;
    // Opened by the service worker; its script, which takes the lock, has not run yet.
    const opened = browser.tab(ID_A);
    await tab.store.keep(b);
    tab.close();
    const next = browser.tab(ID_B);
    browser.now += OPENING_MS - 1;
    expect(await next.store.cleanUp()).toEqual({ ok: true, value: false });
    expect(browser.files(A)).toHaveLength(6);

    // Its script runs: from now on its lock keeps the files.
    await opened.store.hold();
    browser.now += 1;
    expect(await next.store.cleanUp()).toEqual({ ok: true, value: false });
    expect(browser.files(A)).toHaveLength(6);
    opened.close();
    expect(await next.store.cleanUp()).toEqual({ ok: true, value: true });
    expect(browser.files(A)).toBeUndefined();
  });

  it.each<[string, (now: number) => Record<string, string>]>([
    ['not known', () => ({})],
    ['no time', () => ({ [PINNED_AT]: 'today' })],
    ['ahead, as the clock was set back', (now) => ({ [PINNED_AT]: String(now + 1) })],
  ])('counts the ten minutes from now when the time of the pin is %s', async (_, headers) => {
    const { browser, tab, b } = await updated();
    await tab.store.keep(b);
    tab.close();
    await (await browser.caches.open(PIN_CACHE)).put(PIN_PATH, new Response(ID_B, { headers: headers(browser.now) }));
    const next = browser.tab(ID_B).store;
    expect(await next.cleanUp()).toEqual({ ok: true, value: false });
    expect(await next.pinned()).toEqual({ ok: true, value: ID_B });
    browser.now += OPENING_MS - 1;
    expect(await next.cleanUp()).toEqual({ ok: true, value: false });
    expect(browser.files(A)).toHaveLength(6);
    browser.now += 1;
    expect(await next.cleanUp()).toEqual({ ok: true, value: true });
    expect(browser.files(A)).toBeUndefined();
  });

  it('leaves everything while another tab keeps a release', async () => {
    const { browser, tab, b } = await updated();
    let answer: (response: Response) => void = () => undefined;
    browser.site.instead.set('/', [() => new Promise<Response>((resolve) => (answer = resolve))]);
    const keeping = browser.tab(ID_A).store.keep(b);
    await vi.waitFor(() => expect(browser.site.downloaded).toContain('/'));
    expect(await tab.store.cleanUp()).toEqual({ ok: true, value: false });
    expect(browser.files(B)).toBeDefined();
    answer(new Response(FILES_B['/']));
    expect((await keeping).ok).toBe(true);
  });

  it('that ends in the middle leaves no release that looks whole, and the next one deletes the rest', async () => {
    const { browser, tab, b } = await updated();
    await tab.store.keep(b);
    tab.close();
    browser.now += OPENING_MS;
    const openCache = browser.caches.open.bind(browser.caches);
    browser.caches.open = async (name) => {
      const cache = await openCache(name);
      const remove = cache.delete.bind(cache);
      let calls = 0;
      cache.delete = (file) => ((calls += 1) === 1 ? remove(file) : Promise.reject(new DOMException('disk', 'UnknownError')));
      return cache;
    };
    const { store } = browser.tab(ID_B);
    expect(await store.cleanUp()).toEqual({ ok: false, why: 'storage' });
    browser.caches.open = openCache;
    expect(browser.files(A)?.slice().sort()).toEqual(Object.keys(FILES_A).sort());
    expect(await store.cleanUp()).toEqual({ ok: true, value: true });
    expect(browser.files(A)).toBeUndefined();
  });
});

describe('an update that has no space beside the old release', () => {
  /** Release B, just pinned; A, which only a page that still loads can need; and a release C whose app is large. */
  async function twoReleases() {
    const { browser, tab, b } = await updated();
    await tab.store.keep(b);
    tab.close();
    const next = browser.tab(ID_B);
    await next.store.hold();
    const c = browser.site.publish('c', { ...FILES_B, '/': 'page c', '/assets/app-cccccccc.js': 'app c', '/engine/tools-01.wasm.gzip': `${ENGINE}t` });
    browser.site.asked.length = 0;
    return { browser, next, c };
  }

  it('deletes that release, also in its ten minutes, and downloads nothing twice', async () => {
    const { browser, next, c } = await twoReleases();
    // C fits in the place of A and not beside it.
    browser.caches.quota = browser.caches.used + ENGINE.length + 1000;
    const progress: DownloadProgress[] = [];
    expect(await next.store.keep(c, { onProgress: (each) => progress.push(each) })).toEqual({ ok: true, value: undefined });
    expect([...browser.caches.stored.keys()].sort()).toEqual([B, C, PIN_CACHE].sort());
    expect(browser.files(C)).toHaveLength(8);
    expect(await pin(browser)).toBe(ID_C);
    // The file that found no space is asked for again, and no other.
    expect(browser.site.downloaded.sort()).toEqual(['/', '/assets/app-cccccccc.js', '/engine/tools-01.wasm.gzip', '/engine/tools-01.wasm.gzip']);
    const total = c.files.filter(({ path }) => browser.site.downloaded.includes(path)).reduce((sum, { size }) => sum + size, 0);
    expect(new Set(progress.map((each) => each.total))).toEqual(new Set([total]));
    expect(Math.max(...progress.map(({ bytes }) => bytes))).toBe(total);
    expect(progress.at(-1)).toEqual({ bytes: total, total });
  });

  it('fails when a tab runs that release, whose files stay', async () => {
    const { browser, next, c } = await twoReleases();
    await browser.tab(ID_A).store.hold();
    browser.caches.quota = browser.caches.used + ENGINE.length + 1000;
    expect(await next.store.keep(c)).toEqual({ ok: false, why: 'full' });
    expect([A, B, C].map((name) => browser.files(name)?.length)).toEqual([6, 6, undefined]);
    expect(await pin(browser)).toBe(ID_B);
    expect(browser.site.downloaded.filter((path) => path === '/engine/tools-01.wasm.gzip')).toHaveLength(1);
  });

  it('fails when the space is still not enough, and keeps the pinned release', async () => {
    const { browser, next, c } = await twoReleases();
    const kept = browser.caches.used;
    const bytesOfA = [...browser.caches.stored.get(A)!.values()].reduce((sum, { bytes }) => sum + bytes.byteLength, 0);
    browser.caches.quota = kept;
    expect(await next.store.keep(c)).toEqual({ ok: false, why: 'full' });
    expect([A, B, C].map((name) => browser.files(name)?.length)).toEqual([undefined, 6, undefined]);
    expect(await next.store.pinned()).toEqual({ ok: true, value: ID_B });
    // Neither what it stored nor the old release takes space any more.
    expect(browser.caches.used).toBe(kept - bytesOfA);
  });

  it('that fails for another reason deletes nothing else', async () => {
    const { browser, next, c } = await twoReleases();
    browser.site.online = false;
    expect(await next.store.keep(c)).toEqual({ ok: false, why: 'network' });
    expect([A, B, C].map((name) => browser.files(name)?.length)).toEqual([6, 6, undefined]);
  });
});

describe('latest', () => {
  it('asks the site at every call', async () => {
    const { browser, tab, b } = await updated();
    expect(await tab.store.latest()).toEqual({ ok: true, value: b });
    expect(browser.site.asked).toEqual([{ path: '/release.json', cache: 'no-cache' }]);
  });

  it.each<[string, () => Response]>([
    ["a network's login page", () => new Response('<html>Log in</html>')],
    ['another JSON', () => new Response('{}')],
    ['an error', () => new Response(JSON.stringify(release('b', FILES_B)), { status: 500 })],
  ])('takes %s for no answer of the site', async (_, answer) => {
    const { browser, tab } = await updated();
    browser.site.instead.set('/release.json', [answer]);
    expect(await tab.store.latest()).toEqual({ ok: false, why: 'network' });
  });

  it('is ended by the signal', async () => {
    const { tab } = await updated();
    expect(await tab.store.latest(AbortSignal.abort())).toEqual({ ok: false, why: 'cancelled' });
  });
});

describe('the service worker', () => {
  it.each([
    ['blocked', 'blocked'],
    ['replaced', 'blocked'],
    ['no script', 'worker'],
    ['never starts', 'worker'],
  ] as const)('that is %s fails the release before any download (%s)', async (behaviour, why) => {
    const browser = new FakeBrowser();
    browser.workers.behaviour = behaviour;
    const a = browser.site.publish('a', FILES_A);
    const { store } = browser.tab(ID_A, { workerStartMs: 10 });
    expect(await store.startWorker()).toEqual({ ok: false, why });
    expect(await store.keep(a)).toEqual({ ok: false, why });
    expect(browser.site.asked).toEqual([]);
    expect([...browser.caches.stored.keys()]).toEqual([]);
  });

  it('is registered once, and again when the browser lost it but kept the release', async () => {
    const { browser, tab, b } = await updated();
    await tab.store.keep(b);
    expect(browser.workers.registered).toBe(1);
    // For a new sw.js the browser asks the site itself, not its HTTP cache.
    expect(browser.workers.asked).toEqual([['/sw.js', { scope: '/', updateViaCache: 'none' }]]);
    browser.workers.registered = 0;
    expect(await tab.store.pinned()).toEqual({ ok: true, value: ID_B });
    expect(browser.workers.registered).toBe(1);
  });
});

describe('a browser that cannot keep a release', () => {
  it('asks nothing of the network', async () => {
    const fetched = vi.fn(() => Promise.reject(new Error('no request expected')));
    const store = new ReleaseStore({ own: ID_A, browser: undefined, fetch: fetched, now: () => 0 });
    expect(store.supported).toBe(false);
    const refused = { ok: false, why: 'unsupported' };
    expect(await Promise.all([store.hold(), store.pinned(), store.startWorker(), store.latest(), store.keep(release('a', FILES_A)), store.cleanUp()])).toEqual(Array(6).fill(refused));
    expect(fetched).not.toHaveBeenCalled();
  });

  it('is told by the lock of the page where the site\'s data is blocked', async () => {
    const browser = new FakeBrowser();
    const locks = { request: () => Promise.reject(new DOMException('refused', 'SecurityError')) };
    const store = new ReleaseStore({ own: ID_A, browser: { caches: browser.caches as unknown as CacheStorage, locks, workers: browser.workers }, fetch: browser.site.fetch, now: () => 0 });
    expect(await store.hold()).toEqual({ ok: false, why: 'blocked' });
  });

  it('is one that refuses even to be asked, and the page is of no release without its id', () => {
    vi.stubGlobal('document', { querySelector: () => ({ content: '' }) });
    vi.stubGlobal('navigator', {
      get locks() {
        throw new DOMException('refused', 'SecurityError');
      },
    });
    try {
      const store = browserReleases();
      expect([store.supported, store.own]).toEqual([false, undefined]);
    } finally {
      vi.unstubAllGlobals();
    }
  });
});
