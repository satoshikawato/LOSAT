// The version of LOSAT that a browser opens (src/application/release.ts; requirement REQ-17): use without a network and
// the update that only the user makes, with the real release store on in-memory stand-ins of the browser and the site.
import { describe, expect, it } from 'vitest';
import type { AppState } from '../../src/application/coordinator';
import { RELEASE_FAILURES, ReleaseUpdates, type ReleaseState } from '../../src/application/release';
import { Store } from '../../src/application/store';
import type { RunStatus } from '../../src/domain/run';
import { OPENING_MS, ReleaseStore } from '../../src/infra/browser/release-store';
import { PIN_CACHE, pinnedRelease, releaseCacheName } from '../../src/infra/service-worker/release-caches';
import type { ReleasePort } from '../../src/ports/release';
import { FakeBrowser, release } from './support/release-browser';
import { settle, until } from './support/wait';

const HOUR = 60 * 60 * 1000;
/** Releases that share the engine and differ in the page and the app; C's app is larger. */
const FILES = {
  a: { '/': 'page a', '/assets/app-aaaaaaaa.js': 'app a', '/engine/serial-01.wasm.gzip': 'the engine' },
  b: { '/': 'page b', '/assets/app-bbbbbbbb.js': 'app b', '/engine/serial-01.wasm.gzip': 'the engine' },
  c: { '/': 'page c', '/assets/app-cccccccc.js': 'the larger app c', '/engine/serial-01.wasm.gzip': 'the engine' },
};
const [ID_A, ID_B, ID_C] = ['a', 'b', 'c'].map((digit) => digit.repeat(16)) as [string, string, string];
const [A, B, C] = [ID_A, ID_B, ID_C].map(releaseCacheName) as [string, string, string];
/** What an update from A downloads: the page and the app. */
const BYTES_B = 11;
const BYTES_C = 22;
const NEW_FILES_B = ['/', '/assets/app-bbbbbbbb.js'];

const runs = (...statuses: RunStatus[]) => ({ runs: statuses.map((status) => ({ status })) }) as unknown as AppState;

/** One browser and the site, which serves release A. */
function newBrowser(): FakeBrowser {
  const browser = new FakeBrowser();
  browser.site.publish('a', FILES.a);
  return browser;
}

interface TabOptions {
  readonly engine?: Promise<unknown>;
  readonly runs?: Store<AppState>;
}

/** A tab with a page of the release `own`, not started yet. */
function open(browser: FakeBrowser, own: string | undefined, options: TabOptions = {}, tab: { readonly store: ReleasePort; close(): void } = browser.tab(own)) {
  let calls = 0;
  const counted = <T>(call: Promise<T>): Promise<T> => {
    calls += 1;
    return call.finally(() => (calls -= 1));
  };
  const { store, close } = tab;
  const releases: ReleasePort = {
    own: store.own,
    supported: store.supported,
    hold: () => counted(store.hold()),
    pinned: () => counted(store.pinned()),
    startWorker: () => counted(store.startWorker()),
    latest: (signal) => counted(store.latest(signal)),
    toDownload: (release) => counted(store.toDownload(release)),
    keep: (release, keep) => counted(store.keep(release, keep)),
    cleanUp: () => counted(store.cleanUp()),
  };
  const listeners: ((visible: boolean) => void)[] = [];
  const page = { workOpen: false, reloads: 0, stored: 0 };
  const updates = new ReleaseUpdates({
    releases,
    engineLoaded: () => options.engine ?? Promise.resolve(),
    runs: options.runs ?? new Store(runs()),
    page: {
      onVisibilityChange: (listener) => {
        listeners.push(listener);
        return () => undefined;
      },
    },
    attention: { state: { get: () => page }, reload: () => (page.reloads += 1) },
    onStored: () => (page.stored += 1),
    now: () => browser.now,
  });
  const states: ReleaseState[] = [];
  updates.state.subscribe((state) => states.push(state));
  /** Until the page waits for something else than the browser and the site: the user, the time or the engine. */
  const quiet = async () => {
    do {
      await until(() => calls === 0);
      await settle();
    } while (calls > 0);
  };
  return {
    updates,
    page,
    states,
    listeners,
    close,
    quiet,
    state: () => updates.state.get(),
    start: async () => {
      updates.start();
      await quiet();
    },
    /** The page is hidden, and shown again `ms` later. */
    shownAfter: async (ms: number) => {
      for (const listener of listeners) listener(false);
      browser.now += ms;
      for (const listener of listeners) listener(true);
      await quiet();
    },
  };
}

/** The release that a visit opens: the pinned one, or without one the site's. */
const opens = (browser: FakeBrowser) => pinnedRelease(browser.caches as unknown as CacheStorage);

/** A browser that keeps release A, with a started tab of it; the site then publishes B. */
async function offered({ workOpen = false } = {}) {
  const browser = newBrowser();
  const tab = open(browser, ID_A);
  tab.page.workOpen = workOpen;
  await tab.start();
  browser.site.publish('b', FILES.b);
  await tab.shownAfter(HOUR);
  expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'available', release: ID_B, bytes: BYTES_B } });
  browser.site.asked.length = 0;
  tab.states.length = 0;
  tab.page.stored = 0;
  return { browser, tab };
}

/** The site's next answer for `path` waits for `go`; what it waits with is ended by the request's signal, as a browser does. */
function heldBack(browser: FakeBrowser, path: string, content: string): { go(): void } {
  let go: () => void = () => undefined;
  browser.site.instead.set(path, [
    (init) =>
      new Promise((resolve, reject) => {
        go = () => resolve(new Response(content));
        init.signal?.addEventListener('abort', () => reject(new DOMException('aborted', 'AbortError')));
      }),
  ]);
  return { go: () => go() };
}

describe('the first visit', () => {
  it('keeps its release for use without a network, and offers nothing', async () => {
    const browser = newBrowser();
    const tab = open(browser, ID_A);
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'waiting' }, update: { kind: 'none' } });
    tab.updates.start();
    await tab.start();

    const shares = tab.states.flatMap(({ offline }) => (offline.kind === 'preparing' ? [offline.share] : []));
    expect(shares[0]).toBe(0);
    expect(shares.at(-1)).toBe(1);
    expect(shares).toEqual([...shares].sort((x, y) => x - y));
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'none' } });
    expect(await opens(browser)).toBe(ID_A);
    expect(tab.page).toMatchObject({ reloads: 0, stored: 1 });
    // Started twice, it did everything once.
    expect(browser.site.asked).toHaveLength(1 + Object.keys(FILES.a).length);
    expect(tab.listeners).toHaveLength(1);
  });

  it("asks nothing of the site until the engine has loaded and no run is being prepared, but holds the page's release at once", async () => {
    const browser = newBrowser();
    let loaded: () => void = () => undefined;
    const state = new Store(runs('preparing', 'queued'));
    const tab = open(browser, ID_A, { engine: new Promise<void>((resolve) => (loaded = resolve)), runs: state });
    await tab.start();
    // Another tab that keeps B deletes no file of this page.
    await browser.caches.open(A);
    const other = browser.tab(ID_B).store;
    expect(await other.cleanUp()).toEqual({ ok: true, value: false });

    loaded();
    await tab.quiet();
    state.set(runs('preparing', 'preparing'));
    await tab.quiet();
    expect(browser.site.asked).toEqual([]);
    expect(tab.state().offline).toEqual({ kind: 'waiting' });
    state.set(runs('running', 'queued'));
    await tab.quiet();
    expect(tab.state().offline).toEqual({ kind: 'ready' });
  });

  it('asks nothing of the site while a self-test is being prepared on a first visit', async () => {
    const browser = newBrowser();
    const state = new Store<AppState>({ runs: [], selfTest: 'preparing' });
    const tab = open(browser, ID_A, { engine: Promise.resolve(), runs: state });
    await tab.start();
    await tab.quiet();
    expect(browser.site.asked).toEqual([]);
    expect(tab.state().offline).toEqual({ kind: 'waiting' });
    state.set({ runs: [], selfTest: 'running' });
    await tab.quiet();
    expect(tab.state().offline).toEqual({ kind: 'ready' });
  });

  it('keeps its release also when the engine could not be loaded', async () => {
    const tab = open(newBrowser(), ID_A, { engine: Promise.reject(new Error('no engine')) });
    await tab.start();
    expect(tab.state().offline).toEqual({ kind: 'ready' });
  });

  it('offers the newer release when the site changed since the page was loaded, and says why this one is not kept', async () => {
    const browser = newBrowser();
    browser.site.publish('b', FILES.b);
    const tab = open(browser, ID_A);
    await tab.start();
    expect(tab.state()).toEqual({
      own: ID_A,
      offline: { kind: 'unavailable', reason: RELEASE_FAILURES.newer, retry: false },
      update: { kind: 'available', release: ID_B, bytes: BYTES_B + 'the engine'.length },
    });
    expect(browser.site.downloaded).toEqual([]);

    await tab.updates.update();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'reloading', release: ID_B } });
    expect(await opens(browser)).toBe(ID_B);
  });

  it('leaves the release that another tab made the one of the next visit meanwhile', async () => {
    const browser = newBrowser();
    const app = heldBack(browser, '/assets/app-bbbbbbbb.js', FILES.b['/assets/app-bbbbbbbb.js']);
    const other = browser.tab(ID_B).store.keep(browser.site.publish('b', FILES.b));
    await until(() => browser.site.downloaded.includes('/assets/app-bbbbbbbb.js'));
    browser.site.publish('a', FILES.a);
    const tab = open(browser, ID_A);
    tab.updates.start();
    await until(() => tab.state().offline.kind === 'preparing' && browser.site.asked.at(-1)?.path === '/release.json');
    await settle();
    app.go();
    expect(await other).toMatchObject({ ok: true });
    await tab.quiet();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'none' } });
    expect(await opens(browser)).toBe(ID_B);
  });

  it('says so when the site changes during the download; trying again then offers the newer release', async () => {
    const browser = newBrowser();
    const app = heldBack(browser, '/assets/app-aaaaaaaa.js', 'another app');
    const tab = open(browser, ID_A);
    tab.updates.start();
    await until(() => browser.site.downloaded.includes('/assets/app-aaaaaaaa.js'));
    browser.site.publish('b', FILES.b);
    app.go();
    await tab.quiet();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.changed, retry: true }, update: { kind: 'none' } });
    expect(await opens(browser)).toBeUndefined();

    tab.updates.tryAgain();
    await tab.quiet();
    expect(tab.state()).toMatchObject({ offline: { reason: RELEASE_FAILURES.newer, retry: false }, update: { kind: 'available', release: ID_B } });
  });
});

describe('a later visit', () => {
  it('is ready without a network, says nothing of it, and offers nothing', async () => {
    const browser = newBrowser();
    const first = open(browser, ID_A);
    await first.start();
    first.close();
    browser.site.online = false;
    browser.site.asked.length = 0;

    const tab = open(browser, ID_A);
    await tab.start();
    expect(tab.states.map(({ offline }) => offline.kind)).toEqual(['ready']);
    expect(tab.state().update).toEqual({ kind: 'none' });
    expect(browser.site.asked.map(({ path }) => path)).toEqual(['/release.json']);
    expect(tab.page.stored).toBe(0);
  });

  it('is offered it at once, also when the engine never loads and a run is never prepared', async () => {
    const browser = newBrowser();
    await open(browser, ID_A).start();
    browser.site.publish('b', FILES.b);
    const tab = open(browser, ID_A, { engine: new Promise(() => undefined), runs: new Store(runs('preparing')) });
    await tab.start();
    expect(tab.state()).toMatchObject({ offline: { kind: 'ready' }, update: { kind: 'available', release: ID_B } });
  });

  it('is offered the release that the site has published since, and stays on its own', async () => {
    const browser = newBrowser();
    const first = open(browser, ID_A);
    await first.start();
    first.close();
    browser.site.publish('b', FILES.b);
    browser.site.asked.length = 0;

    const tab = open(browser, ID_A);
    await tab.start();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'available', release: ID_B, bytes: BYTES_B } });
    expect(browser.site.downloaded).toEqual([]);
    expect(await opens(browser)).toBe(ID_A);
  });
});

describe('the question for the newest release', () => {
  it('is asked once when the page is shown again an hour after the last answer, and not before', async () => {
    const browser = newBrowser();
    const tab = open(browser, ID_A);
    await tab.start();
    browser.site.publish('b', FILES.b);
    browser.site.asked.length = 0;
    await tab.shownAfter(HOUR - 1);
    browser.now += 1;
    tab.listeners[0]!(false);
    await tab.quiet();
    expect(browser.site.asked).toEqual([]);
    expect(tab.state().update).toEqual({ kind: 'none' });
    tab.listeners[0]!(true);
    await tab.shownAfter(0);
    expect(browser.site.asked.map(({ path }) => path)).toEqual(['/release.json']);
    expect(tab.state().update).toEqual({ kind: 'available', release: ID_B, bytes: BYTES_B });
    await tab.shownAfter(HOUR - 1);
    expect(browser.site.asked).toHaveLength(1);
  });

  it('is asked again at once when it had no answer', async () => {
    const browser = newBrowser();
    const tab = open(browser, ID_A);
    await tab.start();
    browser.site.publish('b', FILES.b);
    browser.site.online = false;
    await tab.shownAfter(HOUR);
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'none' } });
    browser.site.online = true;
    await tab.shownAfter(0);
    expect(tab.state().update).toMatchObject({ kind: 'available', release: ID_B });
  });

  it('takes back an offer that the site took back', async () => {
    const { browser, tab } = await offered();
    browser.site.publish('a', FILES.a);
    await tab.shownAfter(HOUR);
    expect(tab.state().update).toEqual({ kind: 'none' });
  });
});

describe('an update', () => {
  it('downloads the new files and reloads the tab; a page of ten minutes later deletes the old release', async () => {
    const { browser, tab } = await offered();
    // The answers to the question that follows a download do nothing before it.
    tab.updates.reload();
    tab.updates.later();
    expect(tab.states).toEqual([]);
    // The second click does nothing.
    await Promise.all([tab.updates.update(), tab.updates.update()]);
    expect(browser.site.downloaded.sort()).toEqual(NEW_FILES_B);
    const progress = tab.states.flatMap(({ update }) => (update.kind === 'downloading' ? [update.progress] : []));
    expect(progress[0]).toEqual({ bytes: 0, total: BYTES_B });
    expect(progress.at(-1)).toEqual({ bytes: BYTES_B, total: BYTES_B });
    expect(tab.state().update).toEqual({ kind: 'reloading', release: ID_B });
    expect(tab.page).toMatchObject({ reloads: 1, stored: 1 });
    expect(await opens(browser)).toBe(ID_B);

    tab.close();
    const next = open(browser, ID_B);
    await next.start();
    expect(next.state()).toEqual({ own: ID_B, offline: { kind: 'ready' }, update: { kind: 'none' } });
    expect(browser.files(A)).toHaveLength(4);
    expect(next.page).toMatchObject({ reloads: 0, stored: 0 });
    browser.now += OPENING_MS;
    const later = open(browser, ID_B);
    await later.start();
    expect(browser.files(A)).toBeUndefined();
    expect(later.page).toMatchObject({ reloads: 0, stored: 1 });
  });

  it('asks before it reloads when that would lose work, also work of after the click', async () => {
    const { browser, tab } = await offered();
    const app = heldBack(browser, '/assets/app-bbbbbbbb.js', FILES.b['/assets/app-bbbbbbbb.js']);
    const update = tab.updates.update();
    await until(() => browser.site.downloaded.length === NEW_FILES_B.length);
    tab.page.workOpen = true;
    app.go();
    await update;
    expect(tab.state().update).toEqual({ kind: 'downloaded', release: ID_B });
    expect(tab.page.reloads).toBe(0);
    expect(await opens(browser)).toBe(ID_B);
    // An hour later the question still stands.
    await tab.shownAfter(HOUR);
    expect(tab.state().update).toEqual({ kind: 'downloaded', release: ID_B });

    tab.updates.reload();
    expect(tab.state().update).toEqual({ kind: 'reloading', release: ID_B });
    expect(tab.page.reloads).toBe(1);
  });

  it('is for the next visit after "Later", and is not offered again; a later release is', async () => {
    const { browser, tab } = await offered({ workOpen: true });
    await tab.updates.update();
    tab.updates.later();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'none' } });
    await tab.shownAfter(HOUR);
    expect(tab.state().update).toEqual({ kind: 'none' });
    expect(tab.page.reloads).toBe(0);
    expect(await opens(browser)).toBe(ID_B);
    // This tab still runs A.
    expect(browser.files(A)).toHaveLength(4);

    browser.site.publish('c', FILES.c);
    await tab.shownAfter(HOUR);
    expect(tab.state().update).toEqual({ kind: 'available', release: ID_C, bytes: BYTES_C });
    await tab.updates.update();
    tab.updates.later();
    // B, which nobody runs, goes at the next question.
    await tab.shownAfter(HOUR);
    expect([A, B, C].map((name) => browser.files(name)?.length)).toEqual([4, undefined, 4]);
  });

  it('to an older release, when the site was put back to one, is offered and opens it', async () => {
    const { browser, tab } = await offered();
    await tab.updates.update();
    tab.close();
    const updated = open(browser, ID_B);
    browser.site.publish('a', FILES.a);
    await updated.start();
    expect(updated.state().update).toMatchObject({ kind: 'available', release: ID_A });
    expect(await opens(browser)).toBe(ID_B);
    await updated.updates.update();
    expect(updated.state().update).toEqual({ kind: 'reloading', release: ID_A });
    expect(await opens(browser)).toBe(ID_A);
  });

  it('is offered again when the browser deleted what "Later" left for the next visit', async () => {
    const { browser, tab } = await offered({ workOpen: true });
    await tab.updates.update();
    tab.updates.later();
    browser.caches.stored.clear();
    await tab.shownAfter(HOUR);
    expect(tab.state()).toEqual({
      own: ID_A,
      offline: { kind: 'unavailable', reason: RELEASE_FAILURES.newer, retry: false },
      update: { kind: 'available', release: ID_B, bytes: BYTES_B + 'the engine'.length },
    });
  });

  it('that is cancelled is offered as before, and leaves nothing behind', async () => {
    const { browser, tab } = await offered();
    for (const path of ['/release.json', '/assets/app-bbbbbbbb.js']) {
      heldBack(browser, path, '');
      const update = tab.updates.update();
      await until(() => browser.site.asked.at(-1)?.path === path);
      tab.updates.cancel();
      await update;
      expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'available', release: ID_B, bytes: BYTES_B } });
      expect(browser.files(B)).toBeUndefined();
      expect(await opens(browser)).toBe(ID_A);
    }
    expect(tab.page.reloads).toBe(0);
    await tab.updates.update();
    expect(tab.page.reloads).toBe(1);
  });

  it('that is cancelled too late is for the next visit: the page asks, as the user expects no reload any more', async () => {
    const { browser, tab } = await offered();
    const openCache = browser.caches.open.bind(browser.caches);
    browser.caches.open = (name) => {
      if (name === PIN_CACHE) tab.updates.cancel();
      return openCache(name);
    };
    await tab.updates.update();
    expect(tab.state().update).toEqual({ kind: 'downloaded', release: ID_B });
    expect(tab.page.reloads).toBe(0);
    expect(await opens(browser)).toBe(ID_B);
  });

  it.each<[keyof typeof RELEASE_FAILURES, (browser: FakeBrowser) => void, (browser: FakeBrowser) => void]>([
    ['network', ({ site }) => (site.online = false), ({ site }) => (site.online = true)],
    ['network', ({ site }) => site.instead.set('/', [() => new Response('', { status: 503 })]), () => undefined],
    ['changed', ({ site }) => site.instead.set('/', [() => new Response('another page')]), () => undefined],
    ['full', ({ caches }) => (caches.quota = 60), ({ caches }) => (caches.quota = Number.POSITIVE_INFINITY)],
    ['worker', ({ workers }) => Object.assign(workers, { registered: 0, behaviour: 'no script' }), ({ workers }) => (workers.behaviour = 'works')],
  ])('that fails (%s) changes nothing and can be tried again', async (why, breaks, mends) => {
    const { browser, tab } = await offered();
    breaks(browser);
    await tab.updates.update();
    expect(tab.state()).toEqual({
      own: ID_A,
      offline: { kind: 'ready' },
      update: { kind: 'failed', release: ID_B, bytes: BYTES_B, reason: RELEASE_FAILURES[why] },
    });
    expect(await opens(browser)).toBe(ID_A);
    expect(browser.files(B)).toBeUndefined();
    expect(tab.page).toMatchObject({ reloads: 0, stored: 0 });
    mends(browser);
    await tab.updates.update();
    expect(tab.state().update).toEqual({ kind: 'reloading', release: ID_B });
    expect(await opens(browser)).toBe(ID_B);
  });

  it('takes the release that the site has now, when that is newer than the one offered', async () => {
    const { browser, tab } = await offered();
    browser.site.publish('c', FILES.c);
    heldBack(browser, '/assets/app-cccccccc.js', '');
    const cancelled = tab.updates.update();
    await until(() => browser.site.downloaded.includes('/assets/app-cccccccc.js'));
    tab.updates.cancel();
    await cancelled;
    // Its id and its size, not those of the first offer.
    expect(tab.state().update).toEqual({ kind: 'available', release: ID_C, bytes: BYTES_C });
    await tab.updates.update();
    expect(tab.state().update).toEqual({ kind: 'reloading', release: ID_C });
    expect(await opens(browser)).toBe(ID_C);
  });

  it("is over when the site has this tab's release again", async () => {
    const { browser, tab } = await offered();
    browser.site.publish('a', FILES.a);
    await tab.updates.update();
    expect(tab.state().update).toEqual({ kind: 'none' });
    expect(browser.site.downloaded).toEqual([]);
    expect(tab.page.reloads).toBe(0);
  });

  it('is left alone by a question that is asked meanwhile', async () => {
    const { browser, tab } = await offered();
    const app = heldBack(browser, '/assets/app-bbbbbbbb.js', FILES.b['/assets/app-bbbbbbbb.js']);
    const update = tab.updates.update();
    await until(() => browser.site.downloaded.length === NEW_FILES_B.length);
    const asked = browser.site.asked.length;
    for (const listener of tab.listeners) {
      browser.now += HOUR;
      listener(true);
    }
    await until(() => browser.site.asked.length > asked);
    await settle();
    expect(tab.state().update).toMatchObject({ kind: 'downloading', release: ID_B });
    app.go();
    await update;
    expect(tab.state().update).toEqual({ kind: 'reloading', release: ID_B });
  });

  it.each(['a', 'b'] as const)('is not undone by a question that read before it what a visit opens (the site had %s at first)', async (first) => {
    const browser = new FakeBrowser();
    browser.site.publish(first, FILES[first]);
    const own = browser.tab(ID_A);
    const tab = open(browser, ID_A, {}, own);
    tab.page.workOpen = true;
    await tab.start();
    browser.site.publish('b', FILES.b);
    await tab.shownAfter(HOUR);
    expect(tab.state()).toMatchObject({ offline: { kind: first === 'a' ? 'ready' : 'unavailable' }, update: { kind: 'available', release: ID_B } });

    const pinned = own.store.pinned.bind(own.store);
    let answer: () => void = () => undefined;
    let read = false;
    own.store.pinned = async () => {
      const before = await pinned();
      read = true;
      await new Promise<void>((resolve) => (answer = resolve));
      return before;
    };
    browser.now += HOUR;
    tab.listeners[0]!(true);
    await until(() => read);
    own.store.pinned = pinned;
    await tab.updates.update();
    answer();
    await tab.quiet();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'downloaded', release: ID_B } });
    tab.updates.later();
    await tab.shownAfter(HOUR);
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'none' } });
  });

  it('that another tab made is offered with nothing to download', async () => {
    const { browser, tab } = await offered();
    const other = open(browser, ID_A);
    await other.start();
    await other.updates.update();
    browser.site.asked.length = 0;
    await tab.shownAfter(HOUR);
    expect(tab.state().update).toEqual({ kind: 'available', release: ID_B, bytes: 0 });
    await tab.updates.update();
    expect(tab.state().update).toEqual({ kind: 'reloading', release: ID_B });
    expect(browser.site.downloaded).toEqual([]);
  });

  it('leaves its files to a page that was opened from the old release before and still loads, however many pages clean up', async () => {
    const { browser, tab } = await offered();
    // Opened from A by the service worker; its script does not run yet.
    const slow = open(browser, ID_A);
    await tab.updates.update();
    tab.close();
    for (const wait of [0, OPENING_MS - 1]) {
      browser.now += wait;
      await open(browser, ID_B).start();
      expect(browser.files(A)).toHaveLength(4);
    }
    await slow.start();
    browser.now += HOUR;
    await open(browser, ID_B).start();
    expect(browser.files(A)).toHaveLength(4);
    expect(slow.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'available', release: ID_B, bytes: 0 } });
  });

  it('is offered, already here, to a page whose script took more than ten minutes to run and whose release is deleted', async () => {
    const { browser, tab } = await offered();
    const slow = open(browser, ID_A);
    await tab.updates.update();
    tab.close();
    browser.now += OPENING_MS;
    await open(browser, ID_B).start();
    expect(browser.files(A)).toBeUndefined();

    browser.site.asked.length = 0;
    await slow.start();
    expect(slow.state()).toEqual({ own: ID_A, offline: { kind: 'ready' }, update: { kind: 'available', release: ID_B, bytes: 0 } });
    await slow.updates.update();
    expect(slow.page.reloads).toBe(1);
    expect(browser.site.downloaded).toEqual([]);
  });
});

describe('"Try again"', () => {
  it('prepares the release after a visit without a network, and so does the next time that the page is shown', async () => {
    for (const again of ['tryAgain', 'shown'] as const) {
      const browser = newBrowser();
      browser.site.online = false;
      const tab = open(browser, ID_A);
      await tab.start();
      expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.network, retry: true }, update: { kind: 'none' } });
      browser.site.online = true;
      if (again === 'tryAgain') tab.updates.tryAgain();
      else await tab.shownAfter(0);
      await tab.quiet();
      expect(tab.state().offline, again).toEqual({ kind: 'ready' });
    }
  });

  it('starts the service worker again that a browser lost', async () => {
    const browser = newBrowser();
    const first = open(browser, ID_A);
    await first.start();
    first.close();
    Object.assign(browser.workers, { registered: 0, behaviour: 'no script' });
    const tab = open(browser, ID_A);
    await tab.start();
    expect(tab.state().offline).toEqual({ kind: 'unavailable', reason: RELEASE_FAILURES.worker, retry: true });
    browser.workers.behaviour = 'works';
    tab.updates.tryAgain();
    await tab.quiet();
    expect(tab.state().offline).toEqual({ kind: 'ready' });
  });
});

describe('a browser that keeps no release', () => {
  it.each<[string, readonly string[], (browser: FakeBrowser) => void]>([
    ["the site's files", [], ({ caches }) => (caches.refusal = new DOMException('denied', 'SecurityError'))],
    // The store learns this when it registers the worker, once it has a release to keep.
    ['service workers', ['/release.json'], ({ workers }) => (workers.behaviour = 'blocked')],
    ['Web Locks', [], ({ locks }) => (locks.tab = () => ({ locks: { request: () => Promise.reject(new DOMException('denied', 'SecurityError')) }, close: () => undefined }))],
  ])('as it blocks %s says so, and is offered nothing: it opens the newest release', async (_, asked, blocks) => {
    const browser = newBrowser();
    blocks(browser);
    const tab = open(browser, ID_A);
    await tab.start();
    const refused = { own: ID_A, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.blocked, retry: false }, update: { kind: 'none' } };
    expect(tab.state()).toEqual(refused);
    expect(browser.site.asked.map(({ path }) => path)).toEqual(asked);
    browser.site.publish('b', FILES.b);
    browser.site.asked.length = 0;
    await tab.shownAfter(HOUR);
    tab.updates.tryAgain();
    await tab.quiet();
    expect(tab.state()).toEqual(refused);
    expect(browser.site.asked).toEqual([]);
  });

  it.each(['blocked', 'replaced'] as const)('as service workers are %s is not offered the release that the site has published since the page was loaded', async (behaviour) => {
    const browser = newBrowser();
    browser.workers.behaviour = behaviour;
    browser.site.publish('b', FILES.b);
    const tab = open(browser, ID_A);
    await tab.start();
    const refused = { own: ID_A, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.blocked, retry: false }, update: { kind: 'none' } };
    expect(tab.states.map(({ update }) => update.kind)).not.toContain('available');
    expect(tab.state()).toEqual(refused);
    await tab.shownAfter(HOUR);
    expect(tab.state()).toEqual(refused);
    // Nothing is kept, so a reload opens the site's page.
    expect(browser.site.asked.map(({ path }) => path)).toEqual(['/release.json']);
    expect(await opens(browser)).toBeUndefined();
  });

  it('as its service worker does not start offers the newer release once that works', async () => {
    const browser = newBrowser();
    browser.workers.behaviour = 'no script';
    browser.site.publish('b', FILES.b);
    const tab = open(browser, ID_A);
    await tab.start();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.worker, retry: true }, update: { kind: 'none' } });
    browser.workers.behaviour = 'works';
    tab.updates.tryAgain();
    await tab.quiet();
    expect(tab.state()).toMatchObject({ offline: { reason: RELEASE_FAILURES.newer }, update: { kind: 'available', release: ID_B } });
  });

  it('as it has come to block service workers since an offer takes the offer back, at the update or at the next question', async () => {
    for (const act of ['update', 'failed update', 'question'] as const) {
      const { browser, tab } = await offered();
      if (act === 'failed update') {
        browser.site.online = false;
        await tab.updates.update();
        expect(tab.state().update.kind).toBe('failed');
        browser.site.online = true;
      }
      browser.workers.behaviour = 'blocked';
      if (act === 'update') await tab.updates.update();
      else await tab.shownAfter(HOUR);
      expect(tab.state(), act).toEqual({ own: ID_A, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.blocked, retry: false }, update: { kind: 'none' } });
      expect(tab.page.reloads).toBe(0);
    }
  });

  it('as it has come to block service workers during a download leaves the update as it is until it ends', async () => {
    const { browser, tab } = await offered();
    const app = heldBack(browser, '/assets/app-bbbbbbbb.js', FILES.b['/assets/app-bbbbbbbb.js']);
    const update = tab.updates.update();
    await until(() => browser.site.downloaded.length === NEW_FILES_B.length);
    browser.workers.behaviour = 'blocked';
    browser.now += HOUR;
    tab.listeners[0]!(true);
    await until(() => tab.state().offline.kind === 'unavailable');
    expect(tab.state()).toMatchObject({ offline: { reason: RELEASE_FAILURES.blocked }, update: { kind: 'downloading', release: ID_B } });
    app.go();
    await update;
    expect(tab.state().update).toEqual({ kind: 'reloading', release: ID_B });
  });

  it('as it blocks service workers is not offered a release by a question that was on its way', async () => {
    const { browser, tab } = await offered();
    const list = heldBack(browser, '/release.json', JSON.stringify(release('b', FILES.b)));
    browser.now += HOUR;
    tab.listeners[0]!(true);
    await until(() => browser.site.asked.length === 1);
    browser.workers.behaviour = 'blocked';
    await tab.updates.update();
    list.go();
    await tab.quiet();
    expect(tab.state()).toEqual({ own: ID_A, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.blocked, retry: false }, update: { kind: 'none' } });
  });

  it.each([
    ['without service workers, Cache Storage or Web Locks', ID_A],
    ['with a page of no release', undefined],
  ])('%s asks nothing of the site', async (_, own) => {
    const browser = newBrowser();
    const tab = own === undefined ? open(browser, own) : open(browser, own, {}, { store: new ReleaseStore({ own, browser: undefined, fetch: browser.site.fetch, now: () => browser.now }), close: () => undefined });
    await tab.start();
    await tab.shownAfter(HOUR);
    tab.updates.tryAgain();
    await tab.quiet();
    expect(tab.state()).toEqual({ own, offline: { kind: 'unavailable', reason: RELEASE_FAILURES.unsupported, retry: false }, update: { kind: 'none' } });
    expect(browser.site.asked).toEqual([]);
    expect([...browser.caches.stored.keys()]).toEqual([]);
  });
});
