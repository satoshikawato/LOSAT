// The download of an engine file (instance.ts, loadReactor): its body as one stream, over as many requests as it takes. A
// request that gives nothing for `stallMs`, or whose connection breaks, is given up and the rest of the file asked again,
// until three requests in a row have brought nothing new.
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

/** Requests in a row that bring nothing new, after which the download fails. */
const EMPTY_REQUESTS = 3;

/** `onProgress` is not called before this many milliseconds: a file that comes from the browser's cache tells nothing. */
const FIRST_PROGRESS_MS = 1000;
/** The least time between two calls of `onProgress`. */
const PROGRESS_MS = 250;

/** How an engine file is loaded (instance.ts, `loadReactor`). */
export interface LoadOptions {
  /** Milliseconds without a byte after which a request is given up; DOWNLOAD_STALL_MS by default. */
  readonly stallMs?: number;
  /** Told how much of the file came, also that nothing did: first after a second, then at most four times a second, and only what changed. */
  readonly onProgress?: (progress: EngineDownloadProgress) => void;
}

const STALLED = Symbol('stalled');

export class EngineDownload {
  /** The file's bytes, in order and once each, whichever request brought them. */
  readonly body: ReadableStream<Uint8Array<ArrayBuffer>>;
  /** Why the download failed, once it has; `body` then fails with it. */
  failure: UnavailableError | undefined;
  /** The `Content-Encoding` of the answer that began the file. */
  encoding: string | null = null;

  private readonly stallMs: number;
  /** Requests since the last new byte. */
  private empty = 0;
  /** Bytes given to `body`. */
  private received = 0;
  /** The bytes of the file, where its answer says them. */
  private total: number | undefined;
  /** What `onProgress` was told last. */
  private told: EngineDownloadProgress | undefined;
  /** Set until `onProgress` may be called again. */
  private pause: ReturnType<typeof setTimeout> | undefined;
  /** Bytes still to come of the current answer that `body` has already. */
  private repeated = 0;
  private reader: ReadableStreamDefaultReader<Uint8Array<ArrayBuffer>> | undefined;
  private request = new AbortController();
  private cancelled = false;

  constructor(
    private readonly asset: ReactorAsset,
    private readonly options: LoadOptions = {},
  ) {
    this.stallMs = options.stallMs ?? DOWNLOAD_STALL_MS;
    this.pauseProgress(FIRST_PROGRESS_MS);
    this.body = new ReadableStream({
      pull: async (controller) => {
        const chunk = await this.next();
        if (chunk === undefined) controller.close();
        else controller.enqueue(chunk);
      },
      cancel: (reason) => {
        this.cancelled = true;
        clearTimeout(this.pause);
        this.request.abort(reason);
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
          clearTimeout(this.pause);
          return undefined;
        }
        const fresh = value.subarray(this.repeated);
        this.repeated -= value.byteLength - fresh.byteLength;
        if (fresh.byteLength === 0) continue;
        this.received += fresh.byteLength;
        this.empty = 0;
        if (this.pause === undefined) this.tellProgress();
        return fresh;
      } catch (error) {
        this.request.abort();
        this.reader = undefined;
        if (this.cancelled || this.failure !== undefined) throw error;
        if (this.empty < EMPTY_REQUESTS) continue;
        throw this.failed(error === STALLED ? `no data for ${this.stallMs / 1000} seconds` : 'network error', error);
      }
    }
  }

  /** Asks for the file, or for what is missing of it. */
  private async ask(): Promise<ReadableStreamDefaultReader<Uint8Array<ArrayBuffer>>> {
    // From the last byte that came: a range that starts at the end of the file, where the connection broke after its last
    // byte, is refused (416). Where a server encoded the body, its ranges may count other bytes: the whole file again.
    const from = this.encoding === null ? Math.max(this.received - 1, 0) : 0;
    this.empty++;
    if (this.pause === undefined) this.tellProgress();
    this.request = new AbortController();
    const response = await this.inTime(
      fetch(this.asset.url, {
        signal: this.request.signal,
        ...(from > 0 ? { headers: { Range: `bytes=${from}-` } } : {}),
      }),
    );
    // A page of another origin may not see the Content-Range of a 206: the module's SHA-256 then tells a wrong part.
    const range = response.headers.get('Content-Range');
    const rest = from > 0 && response.status === 206 && (range === null || range.startsWith(`bytes ${from}-`));
    if (!rest && (!response.ok || response.status === 206)) throw this.failed(`HTTP ${response.status}`);
    if (!rest) {
      this.encoding = response.headers.get('Content-Encoding');
      // The length of an encoded body is not that of the bytes that arrive here.
      this.total = this.encoding === null ? Number(response.headers.get('Content-Length')) || undefined : undefined;
    }
    // A 200 is the whole file (a server without ranges, or the service worker of LOSAT Web with a file that it keeps).
    this.repeated = this.received - (rest ? from : 0);
    return (response.body ?? new Blob([]).stream()).getReader();
  }

  /** `work`, or the end of the request when `work` takes longer than `stallMs`. */
  private inTime<T>(work: Promise<T>): Promise<T> {
    const request = this.request;
    return new Promise<T>((resolve, reject) => {
      const timer = setTimeout(() => {
        reject(STALLED);
        request.abort();
      }, this.stallMs);
      work.then(resolve, reject).finally(() => clearTimeout(timer));
    });
  }

  /** Calls `onProgress` when there is news since the last call; the next call waits for PROGRESS_MS. */
  private tellProgress(): void {
    // The first request of the file is not one that asks again.
    const askedAgain = this.empty > (this.received === 0 ? 1 : 0);
    if (this.received === this.told?.bytes && askedAgain === (this.told.askedAgain ?? false)) return;
    this.told = { bytes: this.received, ...(this.total === undefined ? {} : { total: this.total }), ...(askedAgain ? { askedAgain } : {}) };
    this.pauseProgress(PROGRESS_MS);
    this.options.onProgress?.(this.told);
  }

  private pauseProgress(ms: number): void {
    if (this.options.onProgress === undefined) return;
    this.pause = setTimeout(() => {
      this.pause = undefined;
      this.tellProgress();
    }, ms);
  }

  private failed(why: string, cause?: unknown): UnavailableError {
    clearTimeout(this.pause);
    this.failure = new UnavailableError(`LOSAT could not download its engine file ${this.asset.url} (${why})`, cause instanceof Error ? { cause } : undefined);
    return this.failure;
  }
}
