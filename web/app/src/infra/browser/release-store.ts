// The releases that this browser keeps (ports/release.ts; requirement REQ-17), in Cache Storage under the names of
// infra/service-worker/release-caches.ts. The page does all the work: it downloads a release, checks every file, pins it
// and deletes the old ones; the service worker only answers from what is kept. (A browser stops an idle worker, also in a
// long download, and a page and a worker of two releases would need a protocol between them.)
//
// Two Web Locks keep the tabs of the site apart:
// - each page holds the lock of its release (named as its cache) in shared mode for its life, and a release is deleted
//   only under that lock in exclusive mode: a tab keeps its files after another tab updated. A page takes the lock once
//   its script runs, so nothing is deleted either until OPENING_MS after the pin changed: until then a page that was
//   opened from the release pinned before may still load. Only an update that finds no space does not wait (`fill`);
// - one tab at a time keeps or deletes releases (WORK_LOCK). A second tab that prepares the same release waits and then
//   finds it kept, instead of downloading it too, or of losing it when the first one fails and deletes what is incomplete.
import { failureName, isInstanceOf } from 'losat/domain';
import { sha256Hex } from 'losat';
import { isNamedByContent, parseRelease, RELEASE_LIST_PATH, RELEASE_META, SERVICE_WORKER_PATH, type Release, type ReleaseFile } from '../../domain/release';
import type { DownloadProgress, KeepOptions, Outcome, ReleaseFailure, ReleasePort } from '../../ports/release';
import { isStorageFull } from '../data/block-store';
import { keptFile, keptList, keptReleases, newPin, PIN_CACHE, PIN_PATH, pinnedRelease, readPin, releaseCacheName } from '../service-worker/release-caches';
import { TIMEOUT_MS } from './http';

/** Held by the tab that keeps or deletes releases. */
const WORK_LOCK = 'losat-releases';
/** The time that a page has from its opening to `hold`: the release that it was opened from stays that long after the pin changed. */
export const OPENING_MS = 10 * 60 * 1000;
/** The scope of the service worker: the whole site. */
const SCOPE = '/';
/** The files downloaded at once. */
const IN_FLIGHT = 4;
/** From this size a file (an engine module) is downloaded with no other beside it: a file is checked whole, in memory. */
const ALONE_BYTES = 1024 * 1024;
/** How long the service worker may take to start after it is registered. */
const WORKER_START_MS = 30_000;
/**
 * The headers of an answer that do not hold for its stored copy: those of the transfer, as the copy is the decompressed
 * file, and Vary, which could keep a cache from storing or finding it. The others stay: with COOP, COEP and the CSP the
 * page opens from the cache as it does from the site.
 */
const TRANSFER_HEADERS: readonly string[] = ['Content-Encoding', 'Content-Length', 'Transfer-Encoding', 'Vary'];

/** The part of the Web Locks API used here. */
export interface ReleaseLocks {
  request<T>(
    name: string,
    options: { readonly mode?: 'exclusive' | 'shared'; readonly ifAvailable?: boolean; readonly signal?: AbortSignal },
    callback: (lock: object | null) => Promise<T>,
  ): Promise<T>;
}

/** The part of `navigator.serviceWorker` used here. */
export interface WorkerContainer {
  /** The worker that answers this page's requests; null in a page that the browser opened past it (a forced reload). */
  readonly controller: object | null;
  getRegistration(scope: string): Promise<{ readonly active: object | null } | undefined>;
  /** Something that blocks service workers by replacing `register` may resolve with nothing. */
  register(url: string, options: RegistrationOptions): Promise<{ readonly active: object | null } | undefined>;
  readonly ready: Promise<unknown>;
}

/** What of the browser keeping a release takes. */
export interface ReleaseBrowser {
  readonly caches: CacheStorage;
  readonly locks: ReleaseLocks;
  readonly workers: WorkerContainer;
}

export interface ReleaseStoreDeps {
  /** The release of the page (index.html's RELEASE_META); undefined or '' for a page of no release. */
  readonly own: string | undefined;
  /** Undefined where the browser lacks a part of it. */
  readonly browser: ReleaseBrowser | undefined;
  readonly fetch: (path: string, init: RequestInit) => Promise<Response>;
  /** The time, in ms since 1970: it outlasts the page. */
  readonly now: () => number;
  /** How long a download may stand still. */
  readonly stalledMs?: number;
  readonly workerStartMs?: number;
}

/** Ends the work with the failure `why`. */
class Failure extends Error {
  constructor(readonly why: ReleaseFailure) {
    super(why);
  }
}

function failureOf(error: unknown): ReleaseFailure {
  if (isInstanceOf(error, Failure)) return error.why;
  if (isStorageFull(error)) return 'full';
  return failureName(error) === 'SecurityError' ? 'blocked' : 'storage';
}

/** Where a file of a release comes from: the kept release `from`, or the site. */
interface MissingFile {
  readonly file: ReleaseFile;
  readonly from: string | undefined;
}

export class ReleaseStore implements ReleasePort {
  readonly own: string | undefined;
  readonly supported: boolean;

  constructor(private readonly deps: ReleaseStoreDeps) {
    this.own = deps.own === '' ? undefined : deps.own;
    this.supported = deps.browser !== undefined;
  }

  hold(): Promise<Outcome> {
    const own = this.own;
    return this.outcome(({ locks }) => {
      if (own === undefined) return Promise.resolve();
      return new Promise<void>((resolve, reject) => {
        const held = () => {
          resolve();
          return new Promise<never>(() => undefined);
        };
        locks.request(releaseCacheName(own), { mode: 'shared' }, held).catch(reject);
      });
    });
  }

  pinned(): Promise<Outcome<string | undefined>> {
    return this.outcome(async ({ caches, workers }) => {
      const id = await pinnedRelease(caches);
      if (id !== undefined) {
        await this.runWorker(workers);
        await this.workerFindsPin(workers);
      }
      return id;
    });
  }

  startWorker(): Promise<Outcome> {
    return this.outcome(({ workers }) => this.runWorker(workers));
  }

  latest(signal?: AbortSignal): Promise<Outcome<Release>> {
    return this.outcome(async () => {
      const release = await this.request(RELEASE_LIST_PATH, 'no-cache', signal, async (response) =>
        response.ok ? parseRelease(await response.json()) : undefined,
      );
      if (release === undefined) throw new Failure('network');
      return release;
    }, signal);
  }

  async toDownload(release: Release): Promise<number> {
    const missing = await this.outcome(async ({ caches }) => ((await isKept(caches, release.id)) ? [] : missingFiles(caches, release)));
    // Without a readable cache, nothing is there to reuse.
    const files = missing.ok ? missing.value.filter((each) => each.from === undefined).map((each) => each.file) : release.files;
    return files.reduce((sum, file) => sum + file.size, 0);
  }

  keep(release: Release, { signal, onProgress, onlyIfNoneIsPinned }: KeepOptions = {}): Promise<Outcome> {
    return this.outcome(async (browser) => {
      const { caches, locks, workers } = browser;
      // First, as it tells before any download when the browser refuses service workers.
      await this.runWorker(workers);
      await locks.request(WORK_LOCK, signal === undefined ? {} : { signal }, async () => {
        if (onlyIfNoneIsPinned === true && (await pinnedRelease(caches)) !== undefined) return;
        if (!(await isKept(caches, release.id))) await this.fill(browser, release, signal, onProgress);
        signal?.throwIfAborted();
        await this.pin(caches, release.id);
      });
      await this.workerFindsPin(workers);
    }, signal);
  }

  cleanUp(): Promise<Outcome<boolean>> {
    return this.outcome((browser) =>
      // Not while another tab keeps a release: the next page start cleans up.
      browser.locks.request(WORK_LOCK, { ifAvailable: true }, async (free) => {
        if (free === null) return false;
        const pin = await readPin(browser.caches);
        // Without a pin, no visit opened any of them.
        if (pin === undefined) return this.deleteUnused(browser);
        const age = this.deps.now() - pin.at;
        if (age >= OPENING_MS) return this.deleteUnused(browser);
        // A time that is not known, or that the clock has not reached since it was set back, counts from now.
        if (!(age >= 0)) await this.pin(browser.caches, pin.id);
        return false;
      }),
    );
  }

  /** Under WORK_LOCK: from now on a visit opens the release `id`. */
  private async pin(caches: CacheStorage, id: string): Promise<void> {
    await (await caches.open(PIN_CACHE)).put(PIN_PATH, newPin({ id, at: this.deps.now() }));
  }

  /** Under WORK_LOCK: deletes the releases that are neither pinned nor in use by a tab, but not `filling`; whether it deleted one. */
  private async deleteUnused({ caches, locks }: ReleaseBrowser, filling?: string): Promise<boolean> {
    const pinned = await pinnedRelease(caches);
    let deleted = false;
    for (const id of await keptReleases(caches)) {
      if (id === pinned || id === filling) continue;
      // Refused while a page of that release is open, this one too.
      await locks.request(releaseCacheName(id), { ifAvailable: true }, async (unused) => {
        if (unused === null) return;
        await deleteRelease(caches, id);
        deleted = true;
      });
    }
    return deleted;
  }

  /** What `work` gives, or why it failed; `signal`: the caller's, whose end is 'cancelled' whatever it broke. */
  private async outcome<T>(work: (browser: ReleaseBrowser) => Promise<T>, signal?: AbortSignal): Promise<Outcome<T>> {
    if (this.deps.browser === undefined) return { ok: false, why: 'unsupported' };
    try {
      return { ok: true, value: await work(this.deps.browser) };
    } catch (error) {
      return { ok: false, why: signal?.aborted === true ? 'cancelled' : failureOf(error) };
    }
  }

  /** Registers the service worker if this browser does not have it yet, and waits until it runs. */
  private async runWorker(workers: WorkerContainer): Promise<void> {
    // A browser that blocks the site's data refuses this too, not only `register`: Chromium with NotSupportedError,
    // Firefox with SecurityError. A script that does not load fails `register` alone.
    const found = await workers.getRegistration(SCOPE).catch(() => {
      throw new Failure('blocked');
    });
    // The browser looks for a new sw.js itself, at each visit.
    if (found !== undefined && found.active !== null) return;
    const registered = await workers.register(SERVICE_WORKER_PATH, { scope: SCOPE, updateViaCache: 'none' }).catch(() => {
      throw new Failure('worker');
    });
    if (registered === undefined) throw new Failure('blocked');
    if (registered.active !== null) return;
    let timer: ReturnType<typeof setTimeout> | undefined;
    const late = new Promise<never>((_, reject) => {
      timer = setTimeout(() => reject(new Failure('worker')), this.deps.workerStartMs ?? WORKER_START_MS);
    });
    await Promise.race([workers.ready, late]).finally(() => clearTimeout(timer));
  }

  /**
   * Sees that the service worker finds the pinned release, so that a visit opens it. In a private session of WebKit it
   * does not once a changed sw.js has taken over: the pin's entry is gone, a new one is not kept although `put` succeeds,
   * and every visit opens the newest release from the network (a probe, 2026-12-21). A page without a worker cannot ask,
   * and what is kept there holds for the next visit.
   */
  private async workerFindsPin(workers: WorkerContainer): Promise<void> {
    if (workers.controller === null) return;
    // Any release: another tab may have moved the pin just now. An answer of the site is not an id.
    const found = await this.request(PIN_PATH, 'no-store', undefined, async (response) => /^[0-9a-f]{16}$/.test(await response.text())).catch(() => false);
    if (!found) throw new Failure('unread');
  }

  /** Stores `release` whole; deletes what it stored when that fails. */
  private async fill(browser: ReleaseBrowser, release: Release, signal: AbortSignal | undefined, onProgress: KeepOptions['onProgress']): Promise<void> {
    const { caches } = browser;
    const progress = { bytes: 0, total: 0 };
    const store = () => this.store(caches, release, signal, progress, onProgress);
    try {
      await store().catch(async (error: unknown) => {
        // The space of an update comes before the pages that may still load from an old release (cleanUp).
        if (!isStorageFull(error) || !(await this.deleteUnused(browser, release.id))) throw error;
        await store();
      });
    } catch (error) {
      // Its space is needed, or the site no longer has the rest of it. What cannot be deleted now goes at a page start.
      await deleteRelease(caches, release.id).catch(() => undefined);
      throw error;
    }
  }

  /** Stores the files of `release` that its cache does not have, and its list last. `progress` goes on where an earlier call left it. */
  private async store(
    caches: CacheStorage,
    release: Release,
    signal: AbortSignal | undefined,
    progress: { bytes: number; total: number },
    onProgress: KeepOptions['onProgress'],
  ): Promise<void> {
    const cache = await caches.open(releaseCacheName(release.id));
    const downloads: ReleaseFile[] = [];
    for (const { file, from } of await missingFiles(caches, release)) {
      signal?.throwIfAborted();
      const kept = from === undefined ? undefined : await keptFile(caches, from, file.path);
      if (kept === undefined) downloads.push(file);
      else await cache.put(file.path, kept);
    }

    const left = downloads.reduce((sum, file) => sum + file.size, 0);
    progress.total = Math.max(progress.total, left);
    progress.bytes = progress.total - left;
    const count = (bytes: number) => {
      progress.bytes += bytes;
      onProgress?.({ ...progress } satisfies DownloadProgress);
    };
    count(0);
    const store = async (file: ReleaseFile, stop: AbortSignal) => cache.put(file.path, await this.download(file, stop, count));
    await inTurns(downloads.filter((file) => file.size < ALONE_BYTES), IN_FLIGHT, signal, store);
    await inTurns(downloads.filter((file) => file.size >= ALONE_BYTES), 1, signal, store);

    await cache.put(RELEASE_LIST_PATH, new Response(JSON.stringify(release), { headers: { 'Content-Type': 'application/json' } }));
  }

  /** The file as the release lists it, to be stored. `count` is told the bytes that arrive, and takes them back when they were not the file's. */
  private async download(file: ReleaseFile, signal: AbortSignal, count: (bytes: number) => void): Promise<Response> {
    // A name without a digest: the browser's HTTP cache and the service worker may hold another release's file under it,
    // so the site is asked past both. The others come from the HTTP cache where the page has just loaded them, and are
    // asked for once more past it when that has something else, such as an answer "not found" that it kept.
    const modes: readonly RequestCache[] = isNamedByContent(file.path) ? ['default', 'reload'] : ['no-store'];
    for (const mode of modes) {
      let counted = 0;
      const copy = await this.request(file.path, mode, signal, (response, arrived) =>
        checkedCopy(file, response, (bytes) => {
          arrived();
          counted += bytes;
          count(bytes);
        }),
      );
      if (copy !== undefined) return copy;
      count(-counted);
    }
    throw new Failure('changed');
  }

  /**
   * Asks the site for `path` and gives what `read` makes of the answer. A download that stands still for too long is
   * ended: `read` calls `arrived` for each part. Every failure of it is one of the network.
   */
  private async request<T>(
    path: string,
    cache: RequestCache,
    signal: AbortSignal | undefined,
    read: (response: Response, arrived: () => void) => Promise<T>,
  ): Promise<T> {
    const request = new AbortController();
    const end = () => request.abort();
    signal?.addEventListener('abort', end, { once: true });
    if (signal?.aborted === true) end();
    let timer: ReturnType<typeof setTimeout> | undefined;
    const arrived = () => {
      clearTimeout(timer);
      timer = setTimeout(end, this.deps.stalledMs ?? TIMEOUT_MS);
    };
    try {
      arrived();
      return await read(await this.deps.fetch(path, { cache, signal: request.signal }), arrived);
    } catch {
      throw new Failure('network');
    } finally {
      clearTimeout(timer);
      signal?.removeEventListener('abort', end);
    }
  }
}

async function isKept(caches: CacheStorage, id: string): Promise<boolean> {
  return (await keptList(caches, id)) !== undefined;
}

/**
 * Deletes what is kept of the release `id`, file by file: Chromium frees the space of a deleted file at once, but that of
 * a deleted cache later, once nothing in the browser refers to it any more. The list goes first, as it says that the
 * release is whole.
 */
async function deleteRelease(caches: CacheStorage, id: string): Promise<void> {
  const cacheName = releaseCacheName(id);
  const cache = await caches.open(cacheName);
  await cache.delete(RELEASE_LIST_PATH);
  for (const file of await cache.keys()) await cache.delete(file);
  await caches.delete(cacheName);
}

/** The files of `release` that its cache does not have, and the kept release that has the same file, if one does. */
async function missingFiles(caches: CacheStorage, release: Release): Promise<MissingFile[]> {
  const cacheName = releaseCacheName(release.id);
  // Files that a tab stored before it was closed; each was checked against the list of the same id.
  const stored = (await caches.has(cacheName)) ? await (await caches.open(cacheName)).keys() : [];
  const have = new Set(stored.map((request) => new URL(request.url).pathname));
  const key = (file: ReleaseFile) => `${file.sha256} ${file.path}`;
  const elsewhere = new Map<string, string>();
  for (const id of await keptReleases(caches)) {
    if (id === release.id) continue;
    const list = parseRelease(await (await keptList(caches, id))?.json());
    for (const file of list?.files ?? []) elsewhere.set(key(file), id);
  }
  return release.files.filter((file) => !have.has(file.path)).map((file) => ({ file, from: elsewhere.get(key(file)) }));
}

/**
 * The answer of the site as a copy to be stored, or undefined when it is not `file`: it is missing, or it has another
 * size or SHA-256. Holds the file once in memory: its size is known.
 */
async function checkedCopy(file: ReleaseFile, response: Response, count: (bytes: number) => void): Promise<Response | undefined> {
  if (response.status === 404 || response.status === 410) return undefined;
  if (!response.ok) throw new Failure('network');
  const bytes = new Uint8Array(file.size);
  let length = 0;
  const reader = (response.body ?? new Blob([]).stream()).getReader();
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    if (length + value.byteLength > file.size) {
      await reader.cancel();
      return undefined;
    }
    bytes.set(value, length);
    length += value.byteLength;
    count(value.byteLength);
  }
  if (length !== file.size || (await sha256Hex(bytes)) !== file.sha256) return undefined;
  const headers = new Headers(response.headers);
  for (const name of TRANSFER_HEADERS) headers.delete(name);
  return new Response(bytes, { headers });
}

/** Does `work` on every item, `width` at a time. The first failure ends the others, and is thrown once they have ended. */
async function inTurns<T>(items: readonly T[], width: number, signal: AbortSignal | undefined, work: (item: T, stop: AbortSignal) => Promise<void>): Promise<void> {
  const left = [...items];
  const stop = new AbortController();
  const end = () => stop.abort();
  signal?.addEventListener('abort', end, { once: true });
  let failed: { readonly error: unknown } | undefined;
  const next = async () => {
    for (let item = left.shift(); item !== undefined && failed === undefined; item = left.shift()) {
      try {
        signal?.throwIfAborted();
        await work(item, stop.signal);
      } catch (error) {
        failed ??= { error };
        end();
      }
    }
  };
  await Promise.all(Array.from({ length: width }, next));
  signal?.removeEventListener('abort', end);
  if (failed !== undefined) throw failed.error;
}

/** A part of the browser; undefined where it has none, or refuses even to be asked for it. */
function partOf<T>(read: () => T | undefined): T | undefined {
  try {
    return read() ?? undefined;
  } catch {
    return undefined;
  }
}

/** The releases of this page's site in this browser. */
export function browserReleases(): ReleasePort {
  const caches = partOf<CacheStorage>(() => globalThis.caches);
  const locks = partOf(() => navigator.locks as unknown as ReleaseLocks);
  const workers = partOf<WorkerContainer>(() => navigator.serviceWorker);
  return new ReleaseStore({
    own: document.querySelector<HTMLMetaElement>(`meta[name="${RELEASE_META}"]`)?.content,
    browser: caches === undefined || locks === undefined || workers === undefined ? undefined : { caches, locks, workers },
    fetch: (path, init) => fetch(path, init),
    now: () => Date.now(),
  });
}
