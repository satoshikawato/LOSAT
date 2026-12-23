// In-memory stand-ins of what a browser gives the release store (src/infra/browser/release-store.ts): Cache Storage and
// Web Locks, shared by the tabs of one browser, the service worker's container, and the site with its releases.
import { createHash } from 'node:crypto';
import { headersOf, RELEASE_FORMAT, type HeaderRule, type Release } from '../../../src/domain/release';
import { ReleaseStore, type ReleaseLocks, type WorkerContainer } from '../../../src/infra/browser/release-store';

export const ORIGIN = 'https://losat.example';

interface StoredFile {
  readonly bytes: ArrayBuffer;
  readonly headers: readonly (readonly [string, string])[];
}

const bytesOf = (files: ReadonlyMap<string, StoredFile>) => [...files.values()].reduce((sum, { bytes }) => sum + bytes.byteLength, 0);

/** Cache Storage: the files by cache name and path. */
export class FakeCaches {
  readonly stored = new Map<string, Map<string, StoredFile>>();
  /** The bytes that fit; QuotaExceededError beyond. */
  quota = Number.POSITIVE_INFINITY;
  /** The bytes of the deleted caches: still in use, as in Chromium while something refers to them. */
  private deletedBytes = 0;
  /** What every call is refused with. */
  refusal: DOMException | undefined;
  /** The paths that a cache had when the browser emptied it (`empty`). */
  private readonly lost = new WeakMap<Map<string, StoredFile>, Set<string>>();

  /**
   * As a private window of WebKit does some seconds after the site's last tab is closed: every cache is still there and has
   * no files, and it drops what is stored under a path that it had, until that path or the cache is deleted.
   */
  empty(): void {
    for (const files of this.stored.values()) {
      this.lost.set(files, new Set(files.keys()));
      files.clear();
    }
  }

  private check(): void {
    if (this.refusal !== undefined) throw this.refusal;
  }

  /** The bytes in use. */
  get used(): number {
    return this.deletedBytes + [...this.stored.values()].map(bytesOf).reduce((sum, bytes) => sum + bytes, 0);
  }

  async open(name: string): Promise<Cache> {
    this.check();
    const files = this.stored.get(name) ?? new Map<string, StoredFile>();
    this.stored.set(name, files);
    const cache = {
      put: async (path: string, response: Response) => {
        const bytes = await response.arrayBuffer();
        if (this.used + bytes.byteLength > this.quota) throw new DOMException('no space', 'QuotaExceededError');
        if (this.lost.get(files)?.has(path) === true) return;
        // Into this cache, also when it was deleted meanwhile: then nobody finds the file, as in a browser.
        files.set(path, { bytes, headers: [...response.headers] });
      },
      keys: () => Promise.resolve([...files.keys()].map((path) => ({ url: ORIGIN + path }))),
      delete: (file: string | { readonly url: string }) => {
        const path = typeof file === 'string' ? file : new URL(file.url).pathname;
        this.lost.get(files)?.delete(path);
        return Promise.resolve(files.delete(path));
      },
    };
    return cache as unknown as Cache;
  }

  async match(path: string, options?: { readonly cacheName?: string }): Promise<Response | undefined> {
    this.check();
    const file = this.stored.get(options?.cacheName ?? '')?.get(path);
    return file === undefined ? undefined : new Response(file.bytes, { headers: file.headers.map(([name, value]) => [name, value] as [string, string]) });
  }

  async has(name: string): Promise<boolean> {
    this.check();
    return this.stored.has(name);
  }

  async keys(): Promise<string[]> {
    this.check();
    return [...this.stored.keys()];
  }

  async delete(name: string): Promise<boolean> {
    this.check();
    this.deletedBytes += bytesOf(this.stored.get(name) ?? new Map());
    return this.stored.delete(name);
  }
}

interface LockRequest {
  readonly name: string;
  readonly shared: boolean;
  readonly tab: object;
  readonly grant: () => void;
}

/** The Web Locks of one browser; each tab has its own `ReleaseLocks`, whose locks end with it. */
export class FakeLocks {
  private held: LockRequest[] = [];
  private waiting: LockRequest[] = [];

  tab(): { readonly locks: ReleaseLocks; close(): void } {
    const tab = {};
    const locks: ReleaseLocks = {
      request: <T>(name: string, options: { mode?: string; ifAvailable?: boolean; signal?: AbortSignal }, callback: (lock: object | null) => Promise<T>) =>
        new Promise<T>((resolve, reject) => {
          const request: LockRequest = {
            name,
            shared: options.mode === 'shared',
            tab,
            grant: () => {
              this.held.push(request);
              callback({ name })
                .then(resolve, reject)
                .finally(() => {
                  this.held = this.held.filter((each) => each !== request);
                  this.advance();
                });
            },
          };
          if (options.ifAvailable === true && !this.free(request, this.waiting)) return void callback(null).then(resolve, reject);
          const aborted = () => {
            if (!this.waiting.includes(request)) return;
            this.waiting = this.waiting.filter((each) => each !== request);
            reject(options.signal!.reason as Error);
          };
          options.signal?.addEventListener('abort', aborted);
          this.waiting.push(request);
          if (options.signal?.aborted === true) aborted();
          this.advance();
        }),
    };
    return {
      locks,
      close: () => {
        this.held = this.held.filter((each) => each.tab !== tab);
        this.waiting = this.waiting.filter((each) => each.tab !== tab);
        this.advance();
      },
    };
  }

  private free(request: LockRequest, before: readonly LockRequest[]): boolean {
    return [...this.held, ...before].every((other) => other.name !== request.name || (other.shared && request.shared));
  }

  private advance(): void {
    for (const request of [...this.waiting]) {
      const before = this.waiting.slice(0, this.waiting.indexOf(request));
      if (!this.waiting.includes(request) || !this.free(request, before)) continue;
      this.waiting = this.waiting.filter((each) => each !== request);
      request.grant();
    }
  }
}

/** `navigator.serviceWorker`: how a registration goes. */
export class FakeWorkers implements WorkerContainer {
  registered = 0;
  /** The arguments of each `register`. */
  readonly asked: (readonly [url: string, options: RegistrationOptions])[] = [];
  private started: () => void = () => undefined;
  readonly ready = new Promise<void>((resolve) => (this.started = resolve));

  constructor(public behaviour: 'works' | 'blocked' | 'no script' | 'replaced' | 'never starts' = 'works') {}

  getRegistration(): Promise<{ active: object | null } | undefined> {
    if (this.behaviour === 'blocked') return Promise.reject(new DOMException('denied', 'NotSupportedError'));
    return Promise.resolve(this.registered > 0 ? { active: {} } : undefined);
  }

  register(url: string, options: RegistrationOptions): Promise<{ active: object | null } | undefined> {
    this.asked.push([url, options]);
    if (this.behaviour === 'blocked') return Promise.reject(new DOMException('denied', 'NotSupportedError'));
    if (this.behaviour === 'no script') return Promise.reject(new TypeError('Failed to register'));
    if (this.behaviour === 'replaced') return Promise.resolve(undefined);
    if (this.behaviour === 'works') {
      this.registered += 1;
      setTimeout(this.started);
    }
    return Promise.resolve({ active: null });
  }
}

/** The rules of the site's headers, where a test does not give others. */
export const HEADERS: readonly HeaderRule[] = [['/*', { 'Cross-Origin-Opener-Policy': 'same-origin', 'Cross-Origin-Embedder-Policy': 'require-corp' }]];

/** A release with the files given (path: content); `id` is one hex digit, repeated. */
export function release(id: string, files: Readonly<Record<string, string>>, headers: readonly HeaderRule[] = HEADERS): Release {
  return {
    format: RELEASE_FORMAT,
    id: id.repeat(16),
    version: '0.2.0',
    files: Object.entries(files).map(([path, content]) => ({ path, sha256: createHash('sha256').update(content).digest('hex'), size: Buffer.byteLength(content) })),
    headers,
  };
}

/** The site: it serves the files of one release, as the host does, and logs what is asked of it. */
export class FakeSite {
  readonly asked: { readonly path: string; readonly cache: string | undefined }[] = [];
  online = true;
  /** Answers instead of the site for a path, once for each entry: a stale HTTP cache, an error, a stall. */
  readonly instead = new Map<string, ((init: RequestInit) => Response | Promise<Response>)[]>();
  /** Told as each answer's body starts (+1) and ends (-1). */
  onBody: (path: string, change: 1 | -1) => void = () => undefined;
  private files: Readonly<Record<string, string>> = {};
  private list = '';
  private headers: readonly HeaderRule[] = HEADERS;

  /** Publishes `files` as a release. */
  publish(id: string, files: Readonly<Record<string, string>>, headers: readonly HeaderRule[] = HEADERS): Release {
    const published = release(id, files, headers);
    this.headers = headers;
    this.files = files;
    this.list = JSON.stringify(published);
    return published;
  }

  /** The files asked for, without the list. */
  get downloaded(): string[] {
    return this.asked.map(({ path }) => path).filter((path) => path !== '/release.json');
  }

  fetch = async (path: string, init: RequestInit): Promise<Response> => {
    this.asked.push({ path, cache: init.cache });
    await Promise.resolve();
    init.signal?.throwIfAborted();
    if (!this.online) throw new TypeError('Failed to fetch');
    const instead = this.instead.get(path)?.shift();
    if (instead !== undefined) return instead(init);
    const content = path === '/release.json' ? this.list : this.files[path];
    if (content === undefined) return new Response('<h1>404</h1>', { status: 404 });
    return new Response(this.body(path, content, init.signal ?? undefined), {
      headers: {
        'Content-Type': path === '/' ? 'text/html; charset=utf-8' : 'text/plain',
        'Content-Encoding': 'br',
        'Content-Length': '3',
        Vary: 'Accept-Encoding',
        ...headersOf(this.headers, path),
      },
    });
  };

  /** The content in two parts. */
  private body(path: string, content: string, signal: AbortSignal | undefined): ReadableStream<Uint8Array> {
    const bytes = new TextEncoder().encode(content);
    const parts = [bytes.slice(0, bytes.length >> 1), bytes.slice(bytes.length >> 1)].filter((part) => part.length > 0);
    this.onBody(path, 1);
    return new ReadableStream({
      pull: (controller) => {
        if (signal?.aborted === true) return controller.error(new DOMException('aborted', 'AbortError'));
        const part = parts.shift();
        if (part !== undefined) return controller.enqueue(part);
        this.onBody(path, -1);
        controller.close();
      },
    });
  }
}

/** One browser with its tabs, and the site. */
export class FakeBrowser {
  readonly caches = new FakeCaches();
  readonly locks = new FakeLocks();
  readonly workers = new FakeWorkers();
  readonly site = new FakeSite();
  /** The browser's clock. */
  now = Date.UTC(2026, 11, 21);

  /** A tab that opened the site's page of the release `own`. */
  tab(own: string | undefined, limits: { readonly stalledMs?: number; readonly workerStartMs?: number } = {}): { readonly store: ReleaseStore; close(): void } {
    const { locks, close } = this.locks.tab();
    const browser = { caches: this.caches as unknown as CacheStorage, locks, workers: this.workers };
    return { store: new ReleaseStore({ own, browser, fetch: this.site.fetch, now: () => this.now, ...limits }), close };
  }

  /** The paths stored under a cache name; undefined when there is no such cache. */
  files(cacheName: string): string[] | undefined {
    const files = this.caches.stored.get(cacheName);
    return files === undefined ? undefined : [...files.keys()];
  }
}
