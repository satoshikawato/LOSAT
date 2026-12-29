// The download of an engine file (instance.ts, loadReactor): its body as one stream, over as many requests as it takes. A
// request that gives nothing for DOWNLOAD_STALL_MS, or whose connection breaks or ends before the end of the file, is given
// up and the rest of the file asked again, until three requests in a row have brought nothing new.
import { UnavailableError, type EngineDownloadProgress } from '../../ports/engine.js';
import type { ReactorAsset } from './assets.js';

/**
 * Milliseconds without a byte (the answer's headers, or the next chunk of its body) after which a request is given up. Not
 * a limit on the download: a slow connection that still delivers is never given up. Longer than the pauses of a poor
 * connection that recovers by itself (a handover between networks, a few lost packets sent again), and longer than the
 * 20 seconds for which Chromium may hold a request back while another request of the browser (a second tab, the page's
 * other worker) still writes the same file to its HTTP cache; then it sends the request past the cache (measured with
 * Chromium 159: the first byte after 20.3 s). At 20 seconds such a request would be given up just before its answer, and
 * count as one that brought nothing (the next one was answered at once). With three requests a connection that is dead is
 * named after a minute and a half. After the computer slept the time may have passed at once: that costs one request.
 */
export const DOWNLOAD_STALL_MS = 30_000;

/**
 * The least time from the start of a request that brought nothing new to the next one, by how many such requests there are
 * in a row; after the last the download fails. After a request that stood still for DOWNLOAD_STALL_MS it has passed, and the
 * next follows at once. A request that fails at once (no network, a server that restarts) would otherwise be followed by the
 * others within a millisecond, and a connection that is gone for a second would end the download: so the three requests
 * reach over at least ten seconds.
 */
export const RETRY_MS: readonly number[] = [2000, 8000];

/** `onProgress` is not called before this many milliseconds: a file that comes from the browser's cache tells nothing. */
const FIRST_PROGRESS_MS = 1000;
/** The least time between two calls of `onProgress`. */
const PROGRESS_MS = 250;

/** How an engine file is loaded (instance.ts, `loadReactor`). */
export interface LoadOptions {
  /** Told how much of the file came, also that nothing did: first after a second, then at most four times a second, and only what changed. */
  readonly onProgress?: (progress: EngineDownloadProgress) => void;
}

const STALLED = Symbol('stalled');
const ENDED_EARLY = Symbol('ended early');

export class EngineDownload {
  /** The file's bytes, in order and once each, whichever request brought them. */
  readonly body: ReadableStream<Uint8Array<ArrayBuffer>>;
  /** Why the download failed, once it has; `body` then fails with it. */
  failure: UnavailableError | undefined;
  /** The `Content-Encoding` of the answer that began the file. */
  encoding: string | null = null;

  /** Requests since the last new byte. */
  private empty = 0;
  /** When the last request began. */
  private began = 0;
  /** Bytes given to `body`. */
  private received = 0;
  /** The bytes of the file, where its answer says them. */
  private total: number | undefined;
  /** The file comes from another origin, whose `Content-Encoding` the page may not see. */
  private foreign = false;
  /** What `onProgress` was told last. */
  private told: EngineDownloadProgress | undefined;
  /** Calls `onProgress`, now or once it may be called again; undefined while there is nothing to tell. */
  private telling: ReturnType<typeof setTimeout> | undefined;
  /** Bytes still to come of the current answer that `body` has already. */
  private repeated = 0;
  private reader: ReadableStreamDefaultReader<Uint8Array<ArrayBuffer>> | undefined;
  private request = new AbortController();
  /** Aborted by `cancel`: ends the wait before a request too. */
  private readonly cancelled = new AbortController();

  constructor(
    private readonly asset: ReactorAsset,
    private readonly options: LoadOptions = {},
  ) {
    this.tellIn(FIRST_PROGRESS_MS);
    this.body = new ReadableStream({
      pull: async (controller) => {
        const chunk = await this.next();
        if (chunk === undefined) controller.close();
        else controller.enqueue(chunk);
      },
      cancel: (reason) => {
        this.cancelled.abort(reason);
        this.request.abort(reason);
        clearTimeout(this.telling);
      },
    });
  }

  /** The next bytes of the file; undefined at its end. */
  private async next(): Promise<Uint8Array<ArrayBuffer> | undefined> {
    for (;;) {
      try {
        this.reader ??= await this.ask();
        const { done, value } = await this.inTime(this.reader.read());
        if (done) {
          // A browser may give the end of a connection that broke as the end of the body: Chromium 159 and Firefox 159 over
          // HTTP/2, Playwright's WebKit 27.2 where the server closes the connection with the answer.
          if (this.received < (this.total ?? 0)) throw ENDED_EARLY;
          return this.ended();
        }
        const fresh = value.subarray(this.repeated);
        this.repeated -= value.byteLength - fresh.byteLength;
        if (fresh.byteLength === 0) continue;
        this.received += fresh.byteLength;
        this.empty = 0;
        this.tellIn(0);
        return fresh;
      } catch (error) {
        this.request.abort();
        this.reader = undefined;
        if (this.cancelled.signal.aborted || this.failure !== undefined) throw error;
        // The first request that brings nothing is followed by one for each pause of RETRY_MS.
        if (this.empty <= RETRY_MS.length) continue;
        // `total` may be the length of a body that the browser decoded unseen, and this the file's end after all. If it is
        // not, the module's SHA-256 tells.
        if (error === ENDED_EARLY && this.foreign) return this.ended();
        throw this.failed(error === STALLED ? `no data for ${DOWNLOAD_STALL_MS / 1000} seconds` : 'network error', error);
      }
    }
  }

  /** Asks for the file, or for what is missing of it. */
  private async ask(): Promise<ReadableStreamDefaultReader<Uint8Array<ArrayBuffer>>> {
    // From the last byte that came: a range that starts at the end of the file, where the connection broke after its last
    // byte, is refused (416). Where a server encoded the body, its ranges may count other bytes: the whole file again.
    const from = this.encoding === null ? Math.max(this.received - 1, 0) : 0;
    if (this.empty > 0) await this.wait(this.began + RETRY_MS[this.empty - 1]! - performance.now());
    // A `cancel` just after the wait ended would meet no request to end.
    this.cancelled.signal.throwIfAborted();
    this.began = performance.now();
    this.empty++;
    this.tellIn(0);
    this.request = new AbortController();
    let response = await this.answerOf(from, 'default');
    // The refusal may be one that the browser kept: a host whose rule lets a browser keep a folder's files for good can say
    // so of a missing file too (Cloudflare does for losat.app's /engine/, 2026-12-29). A file that was missing for a moment,
    // while a release was put up, would then stay missing in this browser, also after a reload of the page.
    if (!response.ok) response = await this.answerOf(from, 'reload');
    // A page of another origin may not see the Content-Range of a 206: the module's SHA-256 then tells a wrong part.
    const range = response.headers.get('Content-Range');
    const rest = from > 0 && response.status === 206 && (range === null || range.startsWith(`bytes ${from}-`));
    if (!rest && (!response.ok || response.status === 206)) throw this.failed(`HTTP ${response.status}`);
    if (!rest) {
      this.encoding = response.headers.get('Content-Encoding');
      this.foreign = response.type === 'cors';
      // The length of an encoded body is not that of the bytes that arrive here.
      this.total = this.encoding === null ? Number(response.headers.get('Content-Length')) || undefined : undefined;
    } else {
      // Where the first answer had no length, that of the rest says it (`bytes 99-199/200`; `*` where it is not known).
      this.total ??= Number(range?.split('/')[1]) || undefined;
    }
    // A 200 is the whole file (a server without ranges, or the service worker of LOSAT Web with a file that it keeps).
    this.repeated = this.received - (rest ? from : 0);
    return (response.body ?? new Blob([]).stream()).getReader();
  }

  /** What the site answers for the file from byte `from` on; `reload` asks past the browser's HTTP cache. */
  private answerOf(from: number, cache: 'default' | 'reload'): Promise<Response> {
    return this.inTime(
      fetch(this.asset.url, {
        signal: this.request.signal,
        cache,
        ...(from > 0 ? { headers: { Range: `bytes=${from}-` } } : {}),
      }),
    );
  }

  /** `work`, or the end of the request when `work` takes longer than DOWNLOAD_STALL_MS. */
  private inTime<T>(work: Promise<T>): Promise<T> {
    const request = this.request;
    return new Promise<T>((resolve, reject) => {
      const timer = setTimeout(() => {
        reject(STALLED);
        request.abort();
      }, DOWNLOAD_STALL_MS);
      work.then(resolve, reject).finally(() => clearTimeout(timer));
    });
  }

  /** Settles in `ms` milliseconds; fails at once when `body` is cancelled. */
  private async wait(ms: number): Promise<void> {
    if (ms <= 0) return;
    const { signal } = this.cancelled;
    await new Promise<void>((resolve, reject) => {
      const timer = setTimeout(resolve, ms);
      signal.addEventListener('abort', () => {
        clearTimeout(timer);
        reject(signal.reason as Error);
      });
    });
  }

  /**
   * Calls `onProgress` in `ms` milliseconds if there is news since its last call, unless a call is on its way already. From a
   * timer of its own, so that an `onProgress` that throws takes no byte from `body`.
   */
  private tellIn(ms: number): void {
    const { onProgress } = this.options;
    if (onProgress === undefined || this.telling !== undefined || this.cancelled.signal.aborted) return;
    this.telling = setTimeout(() => {
      this.telling = undefined;
      // The first request of the file is not one that asks again.
      const askedAgain = this.empty > (this.received === 0 ? 1 : 0);
      if (this.received === this.told?.bytes && askedAgain === (this.told.askedAgain ?? false)) return;
      this.told = { bytes: this.received, ...(this.total === undefined ? {} : { total: this.total }), ...(askedAgain ? { askedAgain } : {}) };
      this.tellIn(PROGRESS_MS);
      onProgress(this.told);
    }, ms);
  }

  private ended(): undefined {
    clearTimeout(this.telling);
  }

  private failed(why: string, cause?: unknown): UnavailableError {
    clearTimeout(this.telling);
    this.failure = new UnavailableError(`LOSAT could not download its engine file ${this.asset.url} (${why})`, cause instanceof Error ? { cause } : undefined);
    return this.failure;
  }
}
