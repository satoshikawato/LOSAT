// The download of an engine file (instance.ts, loadReactor): its body as one stream, over at most three requests. A
// request that gives nothing for `stallMs`, or whose connection breaks, is given up and the rest of the file asked again.
import { UnavailableError } from '../../ports/engine.js';
import type { ReactorAsset } from './assets.js';

/**
 * Milliseconds without a byte (the answer's headers, or the next chunk of its body) after which a request is given up. Not
 * a limit on the download: a slow connection that still delivers is never given up. Longer than the pauses of a poor
 * connection that recovers by itself (a handover between networks, a few lost packets sent again), and with three
 * requests a connection that is dead is named after a minute. After the computer slept the time may have passed at once:
 * that costs one request.
 */
export const DOWNLOAD_STALL_MS = 20_000;

/** Requests of one download, the first included. */
const REQUESTS = 3;

const STALLED = Symbol('stalled');

export class EngineDownload {
  /** The file's bytes, in order and once each, whichever request brought them. */
  readonly body: ReadableStream<Uint8Array<ArrayBuffer>>;
  /** Why the download failed, once it has; `body` then fails with it. */
  failure: UnavailableError | undefined;
  /** The `Content-Encoding` of the answer that began the file. */
  encoding: string | null = null;

  private requests = 0;
  /** Bytes given to `body`. */
  private received = 0;
  /** Bytes still to come of the current answer that `body` has already. */
  private repeated = 0;
  private reader: ReadableStreamDefaultReader<Uint8Array<ArrayBuffer>> | undefined;
  private request = new AbortController();
  private cancelled = false;

  constructor(
    private readonly asset: ReactorAsset,
    private readonly stallMs: number,
  ) {
    this.body = new ReadableStream({
      pull: async (controller) => {
        const chunk = await this.next();
        if (chunk === undefined) controller.close();
        else controller.enqueue(chunk);
      },
      cancel: (reason) => {
        this.cancelled = true;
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
        if (done) return undefined;
        const fresh = value.subarray(this.repeated);
        this.repeated -= value.byteLength - fresh.byteLength;
        this.received += fresh.byteLength;
        if (fresh.byteLength > 0) return fresh;
      } catch (error) {
        this.request.abort();
        this.reader = undefined;
        if (this.cancelled || this.failure !== undefined) throw error;
        if (this.requests < REQUESTS) continue;
        throw this.failed(error === STALLED ? `no data for ${this.stallMs / 1000} seconds` : 'network error', error);
      }
    }
  }

  /** Asks for the file, or for what is missing of it. */
  private async ask(): Promise<ReadableStreamDefaultReader<Uint8Array<ArrayBuffer>>> {
    // From the last byte that came: a range that starts at the end of the file, where the connection broke after its last
    // byte, is refused (416). Where a server encoded the body, its ranges may count other bytes: the whole file again.
    const from = this.encoding === null ? Math.max(this.received - 1, 0) : 0;
    this.requests++;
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
    if (!rest) this.encoding = response.headers.get('Content-Encoding');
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

  private failed(why: string, cause?: unknown): UnavailableError {
    this.failure = new UnavailableError(`LOSAT could not download its engine file ${this.asset.url} (${why})`, cause instanceof Error ? { cause } : undefined);
    return this.failure;
  }
}
