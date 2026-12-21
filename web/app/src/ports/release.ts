// Release port (requirement REQ-17): the releases of the site that this browser keeps, so that LOSAT opens without a
// network and changes only when the user updates. The browser implementation is src/infra/browser/release-store.ts;
// tests run it on in-memory stand-ins of the browser (tests/unit/support/release-browser.ts).
import type { Release } from '../domain/release';

/** Why something of the port was not done; application/release.ts has the words that the page shows. */
export type ReleaseFailure =
  /** The browser lacks what keeping a release takes: service workers, Cache Storage and Web Locks. */
  | 'unsupported'
  /** The browser refuses them to this site: blocked site data, some private windows. */
  | 'blocked'
  /** The browser stores the files, but its service worker does not find them: a visit opens the site from the network. */
  | 'unread'
  /** The browser has no space left for the site's files. */
  | 'full'
  /** The browser failed to read or write the files for another reason. */
  | 'storage'
  /** The service worker did not start. */
  | 'worker'
  /** No answer of the site, or not one of the site: offline, timed out, a network's login page, an error of the server. */
  | 'network'
  /** The site no longer has a file of the release: another release was published meanwhile. */
  | 'changed'
  /** The caller's signal ended it. */
  | 'cancelled';

export type Outcome<T = void> = { readonly ok: true; readonly value: T } | { readonly ok: false; readonly why: ReleaseFailure };

/** The bytes of a download: those that arrived, of those of the files that this browser does not have yet. */
export interface DownloadProgress {
  readonly bytes: number;
  readonly total: number;
}

export interface KeepOptions {
  /** Ends the work; it has no effect once the release is pinned. */
  readonly signal?: AbortSignal;
  readonly onProgress?: (progress: DownloadProgress) => void;
  /** Do nothing when a whole release is pinned already, this one or another: only the user changes the pin. */
  readonly onlyIfNoneIsPinned?: boolean;
}

/** Nothing here rejects: every failure is a value. */
export interface ReleasePort {
  /** The release that this page belongs to; undefined for a page of no release (`vite dev`, a test harness). */
  readonly own: string | undefined;
  /** Whether the browser has what keeping a release takes; without it, nothing here asks the network. */
  readonly supported: boolean;
  /** Marks this page's release as in use until the page ends, so that no tab deletes it (cleanUp). */
  hold(): Promise<Outcome>;
  /**
   * The release that a visit opens, also without a network: the pinned one, if it is kept whole and the service worker
   * runs (it is started if need be) and finds it; undefined when none is pinned.
   */
  pinned(): Promise<Outcome<string | undefined>>;
  /** Starts the service worker if it does not run yet: whether this browser can keep a release at all, before one is offered. */
  startWorker(): Promise<Outcome>;
  /** The newest release: the one that the site serves now. */
  latest(signal?: AbortSignal): Promise<Outcome<Release>>;
  /** The bytes that keeping `release` would download: the files that no kept release has. */
  toDownload(release: Release): Promise<number>;
  /**
   * Keeps every file of `release`, each checked against its SHA-256 before it is stored, and pins the release: from then
   * on a visit opens it. On a failure (but 'unread') nothing is pinned and an incomplete release is deleted. Tabs do this in turn. When
   * the space runs out, the releases that are neither pinned nor in use go at once, and what is missing is stored again.
   */
  keep(release: Release, options?: KeepOptions): Promise<Outcome>;
  /**
   * Deletes the releases that are neither pinned nor in use by a tab; whether it deleted one. Not in the first minutes
   * after the pin changed: a page that a visit opened just before may not have come to `hold` yet.
   */
  cleanUp(): Promise<Outcome<boolean>>;
}
