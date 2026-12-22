// The version of LOSAT that this browser opens (requirement REQ-17): use without a network, and the update that only the
// user makes. On a first visit, once LOSAT's engine has loaded, the page keeps its own release (ports/release.ts), so that
// the next visit opens it without a network. From then on this browser stays on that release: at its start, and when it is
// shown again at least an hour after it last asked, the page asks the site for the newest release and offers another one.
// The user's Update downloads it, checks it and makes it the one that a visit opens; this tab then reloads, after a
// question if that ends or loses its work. A failure leaves everything as it was, and LOSAT works without all of this.
import type { Release } from '../domain/release';
import type { DownloadProgress, ReleaseFailure, ReleasePort } from '../ports/release';
import type { PagePort } from '../ports/page';
import type { AttentionState } from './attention';
import type { AppState } from './coordinator';
import { Store } from './store';

/** The reasons as the page shows them, after "Not available offline:" or as the reason of an update that failed. */
export const RELEASE_FAILURES: Readonly<Record<Exclude<ReleaseFailure, 'cancelled'> | 'newer', string>> = {
  unsupported: 'this browser cannot keep a site for use without a network',
  blocked: 'this browser does not let the site store files in this window',
  full: 'this browser has not enough space left to store the files',
  storage: 'this browser could not store the files',
  worker: 'this browser could not start LOSAT for use without a network',
  network: 'the files could not be downloaded; check the network connection',
  changed: 'the site changed while LOSAT was downloading it',
  newer: 'the site has a newer version of LOSAT',
};

export type OfflineState =
  /** Nothing is known yet: on a first visit, the engine still loads. */
  | { readonly kind: 'waiting' }
  /** This page's release is being kept; `share` of its download is done (0 to 1). */
  | { readonly kind: 'preparing'; readonly share: number }
  /** A visit opens LOSAT without a network. */
  | { readonly kind: 'ready' }
  /** `retry`: whether trying again can help (`tryAgain`). */
  | { readonly kind: 'unavailable'; readonly reason: string; readonly retry: boolean };

/** Another release than this tab's, which the site serves; `bytes`: what an update downloads (0: this browser has it). */
export interface OfferedRelease {
  readonly release: string;
  readonly bytes: number;
}

export type UpdateState =
  | { readonly kind: 'none' }
  | ({ readonly kind: 'available' } & OfferedRelease)
  | ({ readonly kind: 'downloading'; readonly progress: DownloadProgress } & OfferedRelease)
  /** Nothing has changed: this browser stays on its release, and `update` tries again. */
  | ({ readonly kind: 'failed'; readonly reason: string } & OfferedRelease)
  /** The next visit opens it. The user is asked, as a reload ends or loses this tab's work: `reload` or `later`. */
  | { readonly kind: 'downloaded'; readonly release: string }
  | { readonly kind: 'reloading'; readonly release: string };

export interface ReleaseState {
  /** The id of this tab's release; undefined in a page of no release. */
  readonly own: string | undefined;
  readonly offline: OfflineState;
  readonly update: UpdateState;
}

export interface ReleaseUpdatesDeps {
  readonly releases: ReleasePort;
  /** Settles once the engine's files have loaded, or could not: what a first visit downloads must not delay them. */
  readonly engineLoaded: () => Promise<unknown>;
  /** The runs and the self-test: one that is being prepared may still load a part of the engine. */
  readonly runs: Store<AppState>;
  readonly page: Pick<PagePort, 'onVisibilityChange'>;
  /** What a reload ends or loses, and the reload (application/attention.ts). */
  readonly attention: { readonly state: { get(): Pick<AttentionState, 'workOpen'> }; reload(): void };
  /** Told when the files that this browser stores for the site changed: its storage has another free space. */
  readonly onStored?: () => void;
  readonly now: () => number;
  /** The least time between two questions for the newest release. */
  readonly askEveryMs?: number;
}

const HOUR_MS = 60 * 60 * 1000;
/** What does not change while the page is open: the browser refuses, or the site has no more of this page's release. */
const FINAL: ReadonlySet<string> = new Set<keyof typeof RELEASE_FAILURES>(['unsupported', 'blocked', 'newer']);

function unavailable(why: ReleaseFailure | 'newer'): OfflineState {
  // This page cancels only updates, whose failures are not told here.
  const reason = RELEASE_FAILURES[why === 'cancelled' ? 'storage' : why];
  return { kind: 'unavailable', reason, retry: !FINAL.has(why) };
}

export class ReleaseUpdates {
  readonly state: Store<ReleaseState>;
  private started = false;
  private checking = false;
  /** The browser refuses to keep the site: a visit opens the newest release from the network, so nothing is offered. */
  private refused = false;
  /** When the site last answered with its newest release. */
  private askedAt = Number.NEGATIVE_INFINITY;
  /** The release that the user updated to in this tab: not offered again while a visit opens it. */
  private next: string | undefined;
  private download: AbortController | undefined;

  constructor(private readonly deps: ReleaseUpdatesDeps) {
    const { own } = deps.releases;
    this.state = new Store<ReleaseState>({ own, offline: this.keepsReleases() ? { kind: 'waiting' } : unavailable('unsupported'), update: { kind: 'none' } });
  }

  /** Called once, at the page's start. A page of no release, and one in a browser that cannot keep any, asks nothing of the network. */
  start(): void {
    if (this.started || !this.keepsReleases()) return;
    this.started = true;
    void this.begin();
  }

  /** "Try again", after `unavailable`. */
  tryAgain(): void {
    const { offline } = this.state.get();
    if (offline.kind === 'unavailable' && offline.retry) void this.check();
  }

  /** "Update": downloads and checks the newest release and makes it the one that a visit opens, then reloads or asks. */
  async update(): Promise<void> {
    const { update } = this.state.get();
    if (update.kind !== 'available' && update.kind !== 'failed') return;
    let offered: OfferedRelease = { release: update.release, bytes: update.bytes };
    const download = new AbortController();
    this.download = download;
    const { signal } = download;
    this.set({ update: { kind: 'downloading', ...offered, progress: { bytes: 0, total: offered.bytes } } });

    // Asked again: the offer may be hours old, and the site only has the files of its newest release.
    const latest = await this.deps.releases.latest(signal);
    if (!latest.ok) return this.notUpdated(offered, latest.why);
    const release = latest.value;
    if (release.id === this.state.get().own) return this.set({ update: { kind: 'none' } });
    const kept = await this.deps.releases.keep(release, {
      signal,
      onProgress: (progress) => {
        offered = { release: release.id, bytes: progress.total };
        this.set({ update: { kind: 'downloading', ...offered, progress } });
      },
    });
    if (!kept.ok) return this.notUpdated(offered, kept.why);

    this.next = release.id;
    this.set({ offline: { kind: 'ready' } });
    this.deps.onStored?.();
    // A cancel that came too late: the user did not expect a reload any more, so the page asks.
    if (!signal.aborted && !this.deps.attention.state.get().workOpen) return this.leave(release.id);
    this.set({ update: { kind: 'downloaded', release: release.id } });
  }

  /** "Cancel", while an update downloads. */
  cancel(): void {
    this.download?.abort();
  }

  /** "Reload", once an update is downloaded: the user agreed to lose what this tab holds. */
  reload(): void {
    const { update } = this.state.get();
    if (update.kind === 'downloaded') this.leave(update.release);
  }

  /** "Later": this tab goes on, and the next visit opens the new release. */
  later(): void {
    if (this.state.get().update.kind === 'downloaded') this.set({ update: { kind: 'none' } });
  }

  private keepsReleases(): boolean {
    return this.deps.releases.own !== undefined && this.deps.releases.supported;
  }

  private async begin(): Promise<void> {
    const { releases } = this.deps;
    // First: until this page holds its release, another tab may delete it.
    const hold = await releases.hold();
    if (!hold.ok) return this.notReady(hold.why);
    // What a first visit downloads must not delay the engine. A browser that keeps a release asks for a newer one at once:
    // that may be the repair of an engine that never loads, or of a run that never starts.
    const pinned = await releases.pinned();
    if (pinned.ok && pinned.value === undefined) {
      await this.deps.engineLoaded().catch(() => undefined);
      await this.nothingIsPreparing();
    }
    this.deps.page.onVisibilityChange((visible) => {
      if (visible && this.deps.now() - this.askedAt >= (this.deps.askEveryMs ?? HOUR_MS)) void this.check();
    });
    await this.check();
  }

  /** Sees that a visit opens LOSAT without a network, with this page's release if none is kept, and asks for a newer one. */
  private async check(): Promise<void> {
    if (this.checking || this.refused) return;
    this.checking = true;
    try {
      await this.checkOnce();
    } finally {
      this.checking = false;
    }
  }

  private async checkOnce(): Promise<void> {
    const { releases } = this.deps;
    // What an update replaced stays for some minutes, so the first question after them deletes it: of a later page, or
    // of this one an hour later.
    const deleted = await releases.cleanUp();
    if (deleted.ok && deleted.value) this.deps.onStored?.();
    // Also where a release was kept before: the browser may have deleted the site's data since.
    const { next } = this;
    const pinned = await releases.pinned();
    // Not when an update ended meanwhile: this answer may be of before it.
    if (this.next === next) {
      if (!pinned.ok) return this.notReady(pinned.why);
      if (pinned.value !== next) this.next = undefined;
      this.set({ offline: pinned.value === undefined ? { kind: 'preparing', share: 0 } : { kind: 'ready' } });
    }

    const latest = await releases.latest();
    if (latest.ok) {
      this.askedAt = this.deps.now();
      // Before any offer: a browser that blocks service workers could not update, and a reload opens the newest release
      // by itself. (Where a release is kept, the worker runs already.)
      const started = await releases.startWorker();
      if (!started.ok) return this.notReady(started.why);
      await this.offer(latest.value);
    }
    // Kept before, or by an update that the user started meanwhile.
    if (this.state.get().offline.kind === 'ready') return;
    if (!latest.ok) return this.notReady(latest.why);
    // The site no longer has this page's files; the newer release is offered.
    if (latest.value.id !== releases.own) return this.notReady('newer');
    const kept = await releases.keep(latest.value, {
      onlyIfNoneIsPinned: true,
      onProgress: ({ bytes, total }) => this.set({ offline: { kind: 'preparing', share: total === 0 ? 0 : bytes / total } }),
    });
    if (kept.ok) this.set({ offline: { kind: 'ready' } });
    else this.notReady(kept.why);
    this.deps.onStored?.();
  }

  private notReady(why: ReleaseFailure | 'newer'): void {
    if (why === 'blocked') this.refused = true;
    this.set({ offline: unavailable(why), update: this.refused && this.isOffering() ? { kind: 'none' } : this.state.get().update });
  }

  /** Whether `update` is what the page offers, or could offer. */
  private isOffering(): boolean {
    return ['none', 'available', 'failed'].includes(this.state.get().update.kind);
  }

  /** Offers the newest release, unless this tab runs it or the next visit opens it. An update that is on its way is left as it is. */
  private async offer(newest: Release): Promise<void> {
    const isAnother = () => newest.id !== this.state.get().own && newest.id !== this.next;
    const bytes = isAnother() ? await this.deps.releases.toDownload(newest) : 0;
    if (!this.isOffering()) return;
    this.set({ update: isAnother() ? { kind: 'available', release: newest.id, bytes } : { kind: 'none' } });
  }

  private notUpdated(offered: OfferedRelease, why: ReleaseFailure): void {
    if (why === 'cancelled') return this.set({ update: { kind: 'available', ...offered } });
    this.set({ update: { kind: 'failed', ...offered, reason: RELEASE_FAILURES[why] } });
    // The browser has come to refuse the site since the offer, so trying again cannot help either.
    if (why === 'blocked') this.notReady(why);
  }

  private leave(release: string): void {
    this.set({ update: { kind: 'reloading', release } });
    this.deps.attention.reload();
  }

  /** Until no run and no self-test is being prepared (`AppState.selfTest`): either may still load a part of the engine. */
  private nothingIsPreparing(): Promise<void> {
    const preparing = () => {
      const app = this.deps.runs.get();
      return app.selfTest === 'preparing' || app.runs.some((run) => run.status === 'preparing');
    };
    if (!preparing()) return Promise.resolve();
    return new Promise((resolve) => {
      const stop = this.deps.runs.subscribe(() => {
        if (preparing()) return;
        stop();
        resolve();
      });
    });
  }

  private set(change: Partial<ReleaseState>): void {
    this.state.set({ ...this.state.get(), ...change });
  }
}
