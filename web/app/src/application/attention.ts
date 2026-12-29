// Keeping a search alive (design §9.4, REQ-22). Browsers slow down or stop the work of a
// hidden page, mobile browsers end it, and closing the tab ends the search: LOSAT Web does
// not say that a search continues without the tab. This module
// - holds the screen wake lock while runs are active or queued, unless the user turned that off
//   ("Keep searching while you're away", on by default, Owner 2026-11-03; the choice is shown on
//   handheld devices, whose screens turn off by themselves and end the search), not released and
//   requested again between the runs of a queue;
// - asks the browser to warn before the page is left while runs are active or queued, and also
//   while the search form holds inputs, a run has results or the Candidates have entries: LOSAT
//   Web keeps nothing for the next visit (REQ-20) and sends nothing to a server, so a reload loses
//   them for good (WA-IN-06), and with the candidates the notes that the user wrote;
// - when the page becomes visible again after being hidden with runs in progress, reports
//   how long it was hidden, what became of those runs, whether the Data worker (which
//   keeps the results) still answers, and which completed runs lost their stored results: the
//   browser can remove them under an open tab (WA2-SC-05). The two are asked apart: the
//   Data worker's answer comes at once or not at all, while the check of the stored results
//   takes longer the more runs there are, so it has no time limit.
import { failureText } from 'losat/domain';
import type { StoredResultsCheck } from '../ports/data';
import type { PagePort, WakeLockHandle } from '../ports/page';
import type { RunStatus } from '../domain/run';
import type { AnyRunView, AppState } from './coordinator';
import type { CandidatesState } from './candidates';
import { isToolRun } from './run-kept';
import { holdsInputs, holdsOptions, type DraftState } from './draft';
import { Store } from './store';
import type { ToolForm } from './tool-draft-core';

export type WakeLockState = 'unsupported' | 'off' | 'requesting' | 'held' | 'failed';

export interface ResumeReport {
  /** How long the page was hidden. */
  readonly hiddenMs: number;
  /** The runs that were active or queued when the page was hidden: their status then and now. */
  readonly runs: ReadonlyArray<{ readonly number: number; readonly before: RunStatus; readonly now: RunStatus }>;
  /** Whether the Data worker answered after the page came back (`probe`, within probeTimeoutMs). */
  readonly dataWorker: 'checking' | 'responding' | 'not-responding';
  /** The check of the stored results (`checkStored`): it has no time limit; 'failed' when the Data worker refused it. */
  readonly stored: 'checking' | 'checked' | 'failed';
  /** The completed runs whose stored results the browser removed, by number, once the check answered. */
  readonly removed: readonly number[];
  /** The completed runs whose stored results could not be read for another reason, by number. */
  readonly unreadable: readonly number[];
}

export interface AttentionState {
  /** Keep the screen on while a search runs ("Keep searching while you're away"): on unless turned off. */
  readonly keepAwake: boolean;
  /** Whether the device is handheld (PagePort.handheld): the choice is shown there. */
  readonly handheld: boolean;
  readonly wakeLock: WakeLockState;
  readonly wakeLockError?: string;
  /** A run is active (preparing, running or finalizing). */
  readonly active: boolean;
  /** A run is active or queued; leaving the page would end it. */
  readonly busy: boolean;
  /** A run holds results, which a reload loses. */
  readonly resultsHeld: boolean;
  /** The Candidates have entries, which a reload loses with their notes. */
  readonly candidatesHeld: boolean;
  /** The self-test has the engine (`AppState.selfTest`): a reload ends it. It holds neither the screen nor the leave guard: it takes seconds. */
  readonly selfTest: boolean;
  /**
   * Reloading the page would end a search or the self-test, or lose results, candidates, inputs, options or a Job Title: the page asks before it
   * reloads for a new version (application/release.ts). The leave guard, the browser's question to a user who leaves or
   * reloads the page, is not for options alone: there the user acts, and here the page.
   */
  readonly workOpen: boolean;
  readonly resume?: ResumeReport;
}

/** What of this session a reload loses, as far as a message that asks for one names it (`lostByReload`). */
export type HeldBySession = Pick<AttentionState, 'resultsHeld' | 'candidatesHeld'>;

export interface AttentionDeps {
  readonly page: PagePort;
  /** Whether keepAwake starts on (the default) or off. */
  readonly keepAwake?: boolean | undefined;
  readonly runs: Store<AppState>;
  /** The search form, whose inputs a reload would lose. */
  readonly draft?: Store<DraftState>;
  /** The tool tabs' forms (WindowMasker, Masking, Format Archive), whose inputs a reload would lose. */
  readonly tools?: readonly ToolForm[];
  /** The Candidates, whose entries and notes a reload would lose. */
  readonly candidates?: Store<CandidatesState>;
  /** A call that the Data worker answers at once (its storage status): whether it still answers. */
  readonly probe: () => Promise<unknown>;
  /** Asks the Data worker whether the stored results of the completed runs are still there (RunStore.checkStoredResults). */
  readonly checkStored: () => Promise<StoredResultsCheck>;
  readonly now: () => number;
  /** How long the Data worker may take to answer `probe` after the page comes back; `checkStored` has no limit. */
  readonly probeTimeoutMs?: number;
  /** Shorter hides (a quick switch of tabs) make no report. */
  readonly minHiddenMs?: number;
}

const ACTIVE: ReadonlySet<RunStatus> = new Set(['preparing', 'running', 'finalizing']);

export class Attention {
  readonly state: Store<AttentionState>;
  private lock: WakeLockHandle | undefined;
  /**
   * Counts the occasions to ask again after a refusal: runs starting after none were in progress, the
   * page shown again, the choice turned on. A refusal holds until the next one, so that each change
   * of the runs does not ask again and the refusal is not shown on and off (WA-RN-04).
   */
  private occasion = 0;
  /** The occasion at whose request the browser last refused the lock. */
  private refusedAt: number | undefined;
  private hidden: { readonly at: number; readonly runs: ReadonlyMap<string, { number: number; status: RunStatus }> } | undefined;
  private probeGeneration = 0;
  private leaveGuard: boolean | undefined;
  /** The user agreed to lose what this tab holds (`reload`): the browser must not ask again. */
  private leaving = false;

  constructor(private readonly deps: AttentionDeps) {
    this.state = new Store<AttentionState>({
      keepAwake: deps.keepAwake ?? true,
      wakeLock: deps.page.wakeLockSupported ? 'off' : 'unsupported',
      handheld: deps.page.handheld,
      active: false,
      busy: false,
      resultsHeld: false,
      candidatesHeld: false,
      selfTest: false,
      workOpen: false,
    });
    deps.runs.subscribe(() => this.update());
    deps.draft?.subscribe(() => this.updateLeaveGuard());
    for (const tool of deps.tools ?? []) tool.state.subscribe(() => this.updateLeaveGuard());
    deps.candidates?.subscribe(() => this.updateLeaveGuard());
    deps.page.onVisibilityChange((visible) => (visible ? this.shown() : this.hide()));
    this.update();
  }

  setKeepAwake(keepAwake: boolean): void {
    if (keepAwake) this.occasion++;
    this.set({ keepAwake });
    this.update();
  }

  dismissResume(): void {
    this.set({ resume: undefined });
  }

  /** Reloads the page without the browser's question: for a user who already agreed to lose what this tab holds. */
  reload(): void {
    this.leaving = true;
    this.deps.page.setLeaveGuard(false);
    this.deps.page.reload();
  }

  private update(): void {
    const { runs, selfTest: test } = this.deps.runs.get();
    const selfTest = test !== undefined;
    const active = runs.some((run) => ACTIVE.has(run.status));
    const busy = active || runs.some((run) => run.status === 'queued');
    const state = this.state.get();
    if (busy && !state.busy) this.occasion++;
    if (state.active !== active || state.busy !== busy || state.selfTest !== selfTest) this.set({ active, busy, selfTest });
    this.updateLeaveGuard();
    this.updateWakeLock();
    // A report whose runs have all finished keeps its numbers: they describe the past.
  }

  /** The leave guard, on while leaving would end a search or lose results, candidates or inputs; what of them is held; and `workOpen`. */
  private updateLeaveGuard(): void {
    if (this.leaving) return;
    const draft = this.deps.draft?.get();
    const { tools = [] } = this.deps;
    const resultsHeld = this.deps.runs.get().runs.some(holdsResults);
    const candidatesHeld = (this.deps.candidates?.get().candidates.length ?? 0) > 0;
    const on =
      this.state.get().busy ||
      resultsHeld ||
      candidatesHeld ||
      (draft !== undefined && holdsInputs(draft)) ||
      tools.some((tool) => tool.holdsInputs());
    if (on !== this.leaveGuard) {
      this.leaveGuard = on;
      this.deps.page.setLeaveGuard(on);
    }
    const state = this.state.get();
    const workOpen = on || state.selfTest || (draft !== undefined && holdsOptions(draft)) || tools.some((tool) => tool.holdsOptions());
    if (workOpen !== state.workOpen || resultsHeld !== state.resultsHeld || candidatesHeld !== state.candidatesHeld) {
      this.set({ workOpen, resultsHeld, candidatesHeld });
    }
  }

  private updateWakeLock(): void {
    const { keepAwake, busy, wakeLock } = this.state.get();
    if (wakeLock === 'unsupported') return;
    const wanted = keepAwake && busy && this.deps.page.isVisible();
    if (wanted && (wakeLock === 'off' || (wakeLock === 'failed' && this.refusedAt !== this.occasion))) {
      const occasion = this.occasion;
      this.set({ wakeLock: 'requesting', wakeLockError: undefined });
      this.deps.page.requestWakeLock().then(
        (lock) => {
          this.lock = lock;
          lock.onRelease(() => {
            if (this.lock !== lock) return;
            this.lock = undefined;
            this.set({ wakeLock: 'off' });
            // The browser ends the lock when the page is hidden; take it again when it is shown.
            this.updateWakeLock();
          });
          this.set({ wakeLock: 'held' });
          // The search may have ended, or the choice changed, while the lock was requested.
          this.updateWakeLock();
        },
        (error: unknown) => {
          this.refusedAt = occasion;
          this.set({ wakeLock: 'failed', wakeLockError: failureText(error).message });
          // An occasion came while the request was made (the page was shown again): ask once more.
          if (occasion !== this.occasion) this.updateWakeLock();
        },
      );
    } else if (!wanted && wakeLock === 'held' && this.lock !== undefined) {
      const lock = this.lock;
      this.lock = undefined;
      this.set({ wakeLock: 'off' });
      void lock.release().catch(() => undefined);
    }
  }

  private hide(): void {
    const runs = new Map<string, { number: number; status: RunStatus }>();
    for (const run of this.deps.runs.get().runs) {
      if (ACTIVE.has(run.status) || run.status === 'queued') {
        runs.set(run.snapshot.runId, { number: run.snapshot.number, status: run.status });
      }
    }
    this.hidden = runs.size === 0 ? undefined : { at: this.deps.now(), runs };
  }

  private shown(): void {
    const hidden = this.hidden;
    this.hidden = undefined;
    this.occasion++;
    this.updateWakeLock();
    if (hidden === undefined || this.deps.now() - hidden.at < (this.deps.minHiddenMs ?? 1000)) return;
    const current = new Map(this.deps.runs.get().runs.map((run) => [run.snapshot.runId, run.status]));
    const runs = [...hidden.runs].map(([runId, before]) => ({
      number: before.number,
      before: before.status,
      now: current.get(runId) ?? before.status,
    }));
    this.set({
      resume: { hiddenMs: this.deps.now() - hidden.at, runs, dataWorker: 'checking', stored: 'checking', removed: [], unreadable: [] },
    });
    const generation = ++this.probeGeneration;
    const report = (change: Partial<ResumeReport>) => {
      const resume = this.state.get().resume;
      if (generation === this.probeGeneration && resume !== undefined) this.set({ resume: { ...resume, ...change } });
    };
    let answered = false;
    const responded = () => {
      answered = true;
      clearTimeout(timer);
    };
    const timer = setTimeout(() => {
      if (!answered) report({ dataWorker: 'not-responding' });
    }, this.deps.probeTimeoutMs ?? 10_000);
    // A late answer still corrects the report.
    this.deps.probe().then(
      () => {
        responded();
        report({ dataWorker: 'responding' });
      },
      () => {
        // The answer of the check below already showed that the Data worker answers.
        if (answered) return;
        responded();
        report({ dataWorker: 'not-responding' });
      },
    );
    // Its answer is also an answer of the Data worker: what it found is shown even when `probe` is late or refused.
    this.deps.checkStored().then(
      (check) => {
        responded();
        report({
          dataWorker: 'responding',
          stored: 'checked',
          removed: this.completed(check.removed),
          unreadable: this.completed(check.unreadable),
        });
      },
      () => report({ stored: 'failed' }),
    );
  }

  /**
   * The numbers of the runs that hold results (a completed run, or a failed one that kept its outputs) among `runIds`,
   * in order. A run no longer in the list is left out, and so is one without results: a run whose commit reached the Data worker but whose answer did not is failed here.
   */
  private completed(runIds: readonly string[]): number[] {
    const ids = new Set(runIds);
    return this.deps.runs
      .get()
      .runs.filter((run) => holdsResults(run) && ids.has(run.snapshot.runId))
      .map((run) => run.snapshot.number)
      .sort((a, b) => a - b);
  }

  private set(change: { readonly [K in keyof AttentionState]?: AttentionState[K] | undefined }): void {
    const next = { ...this.state.get(), ...change };
    for (const key of Object.keys(change) as Array<keyof AttentionState>) {
      if (change[key] === undefined) delete next[key];
    }
    this.state.set(next as AttentionState);
  }
}

/** A run that holds results of its session: a completed run, a failed search that kept outputs, or a failed tool run that wrote outputs. */
function holdsResults(run: AnyRunView | { readonly status: string; readonly result?: unknown }): boolean {
  if (run.status === 'completed' || run.result !== undefined) return true;
  return 'snapshot' in run && isToolRun(run) && run.record.exitStatus !== undefined;
}
