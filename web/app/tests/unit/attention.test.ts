import { describe, expect, it, vi } from 'vitest';
import { Attention, type AttentionDeps } from '../../src/application/attention';
import type { CandidatesState } from '../../src/application/candidates';
import type { AppState, RunView } from '../../src/application/coordinator';
import type { DraftSource, DraftState, RoleDraft } from '../../src/application/draft';
import { Store } from '../../src/application/store';
import type { ToolForm } from '../../src/application/tool-draft-core';
import { PROGRAMS } from '../../src/domain/programs';
import type { RunStatus } from '../../src/domain/run';
import type { StoredResultsCheck } from '../../src/ports/data';
import type { PagePort, WakeLockHandle } from '../../src/ports/page';

class FakeLock implements WakeLockHandle {
  releaseCalls = 0;
  private listener: (() => void) | undefined;
  release = vi.fn(async () => {
    this.releaseCalls++;
    this.listener?.();
  });
  onRelease(listener: () => void): void {
    this.listener = listener;
  }
  /** The browser ends the lock. */
  endByBrowser(): void {
    this.listener?.();
  }
}

class FakePage implements PagePort {
  visible = true;
  leaveGuards: boolean[] = [];
  /** The leave guard at each reload. */
  reloads: (boolean | undefined)[] = [];
  locks: FakeLock[] = [];
  nextRequestError: Error | undefined;
  handheld = false;
  requestWakeLock = vi.fn(async (): Promise<WakeLockHandle> => {
    if (this.nextRequestError !== undefined) throw this.nextRequestError;
    const lock = new FakeLock();
    this.locks.push(lock);
    return lock;
  });
  private readonly listeners = new Set<(visible: boolean) => void>();

  constructor(readonly wakeLockSupported = true) {}

  setLeaveGuard(on: boolean): void {
    this.leaveGuards.push(on);
  }
  reload(): void {
    this.reloads.push(this.guard);
  }
  isVisible(): boolean {
    return this.visible;
  }
  onVisibilityChange(listener: (visible: boolean) => void): () => void {
    this.listeners.add(listener);
    return () => this.listeners.delete(listener);
  }
  setVisible(visible: boolean): void {
    this.visible = visible;
    for (const listener of this.listeners) listener(visible);
  }
  get guard(): boolean | undefined {
    return this.leaveGuards.at(-1);
  }
}

const run = (runId: string, number: number, status: RunStatus): RunView =>
  ({ snapshot: { runId, number }, status, record: {} }) as unknown as RunView;

/** A failed run that kept the outputs it wrote before its error (D15): it holds results, as a completed run does. */
const keptRun = (runId: string, number: number): RunView => ({ ...run(runId, number, 'failed'), result: { runId } }) as unknown as RunView;

/** The Data worker's answer when every stored result is still there. */
const KEPT: StoredResultsCheck = { removed: [], unreadable: [] };

const flush = async (): Promise<void> => {
  for (let i = 0; i < 5; i++) await Promise.resolve();
};
const sleep = (ms: number): Promise<void> => new Promise((resolve) => setTimeout(resolve, ms));

function setup(
  options: {
    supported?: boolean;
    handheld?: boolean;
    /** The initial choice; the default (on) unless given. */
    keepAwake?: boolean;
    runs?: RunView[];
    probe?: AttentionDeps['probe'];
    checkStored?: AttentionDeps['checkStored'];
    probeTimeoutMs?: number;
    minHiddenMs?: number;
    draft?: Store<DraftState>;
    tools?: readonly ToolForm[];
    candidates?: Store<CandidatesState>;
  } = {},
) {
  const page = new FakePage(options.supported ?? true);
  page.handheld = options.handheld ?? false;
  const runs = new Store<AppState>({ runs: options.runs ?? [] });
  const clock = { now: 1_000 };
  const attention = new Attention({
    page,
    runs,
    ...(options.draft === undefined ? {} : { draft: options.draft }),
    ...(options.tools === undefined ? {} : { tools: options.tools }),
    ...(options.candidates === undefined ? {} : { candidates: options.candidates }),
    keepAwake: options.keepAwake,
    probe: options.probe ?? (() => Promise.resolve()),
    checkStored: options.checkStored ?? (() => Promise.resolve(KEPT)),
    now: () => clock.now,
    probeTimeoutMs: options.probeTimeoutMs ?? 5_000,
    minHiddenMs: options.minHiddenMs ?? 0,
  });
  const setRuns = (next: RunView[]) => runs.set({ runs: next });
  return { page, runs, clock, attention, setRuns, state: () => attention.state.get() };
}

/** What the search form of a new page holds, as far as a reload can lose it. */
function newForm(): DraftState {
  const role: RoleDraft = { paste: '', sources: [], mode: 'combined' };
  const perProgram = <T>(value: T) => Object.fromEntries(PROGRAMS.map(({ id }) => [id, value]));
  return {
    program: 'blastn',
    query: role,
    subject: role,
    queryFile: { msaMasterIdx: '', ignoreMsaMaster: false },
    database: { filterValues: {}, filterFiles: {} },
    values: perProgram({}),
    extra: perProgram(''),
    title: '',
    threads: 'auto',
  } as unknown as DraftState;
}

describe('a form with options and no input', () => {
  it.each<[string, (form: DraftState) => Partial<DraftState>]>([
    ['a Job Title', () => ({ title: 'mine' })],
    ['a number of threads', () => ({ threads: 2 })],
    ['Additional options', ({ extra }) => ({ extra: { ...extra, blastn: '-html' } })],
    ['an option of a program that is not shown', ({ values }) => ({ values: { ...values, blastp: { '-evalue': '1e-9' } } })],
    ['a master sequence of the alignment', ({ queryFile }) => ({ queryFile: { ...queryFile, msaMasterIdx: '2' } })],
    ['an ignored master sequence', ({ queryFile }) => ({ queryFile: { ...queryFile, ignoreMsaMaster: true } })],
    ['a filter of the database', ({ database }) => ({ database: { ...database, filterValues: { '-taxids': '9606' } } })],
    ['a list file to choose again', ({ database }) => ({ database: { ...database, filterFilesAsked: { '-taxidlist': 'taxa.txt' } } })],
  ])('has work open for a new version, and no leave guard: %s', (_, change) => {
    const draft = new Store<DraftState>(newForm());
    const { page, state } = setup({ draft });
    expect(state().workOpen).toBe(false);
    draft.set({ ...newForm(), ...change(newForm()) });
    expect(state().workOpen).toBe(true);
    expect(page.guard).toBe(false);
    draft.set(newForm());
    expect(state().workOpen).toBe(false);
  });

  it('has none for an option at its default', () => {
    const draft = new Store<DraftState>(newForm());
    const { state } = setup({ draft });
    const parameters = [{ flag: '-evalue', defaultValue: '10', takesValue: true }];
    const at = (evalue: string) => ({ ...newForm(), description: { parameters }, values: { ...newForm().values, blastn: { '-evalue': evalue } } }) as unknown as DraftState;
    draft.set(at('10'));
    expect(state().workOpen).toBe(false);
    draft.set(at('1e-9'));
    expect(state().workOpen).toBe(true);
  });

  it('is asked of the tools too', () => {
    const [changes, form] = [new Store({}), { options: false }];
    const tool: ToolForm = { state: changes, askAgain: () => Promise.resolve(), unavailable: () => undefined, holdsInputs: () => false, holdsOptions: () => form.options };
    const { page, state } = setup({ tools: [tool] });
    expect(state().workOpen).toBe(false);
    form.options = true;
    changes.set({});
    expect(state().workOpen).toBe(true);
    expect(page.guard).toBe(false);
  });
});

it('the self-test on the engine is work open for a new version, without a leave guard and without the screen', () => {
  const { page, runs, state } = setup();
  runs.set({ runs: [], selfTest: 'preparing' });
  expect(state()).toMatchObject({ selfTest: true, workOpen: true, busy: false, wakeLock: 'off' });
  expect(page.guard).toBe(false);
  runs.set({ runs: [], selfTest: undefined });
  expect(state()).toMatchObject({ selfTest: false, workOpen: false });
});

describe('leave guard', () => {
  it('is off without runs', () => {
    const { page, state } = setup();
    expect(page.guard).toBe(false);
    expect(state()).toMatchObject({ active: false, busy: false });
  });

  it.each(['queued', 'preparing', 'running', 'finalizing'] as const)('is on while a run is %s', (status) => {
    const { page, state } = setup({ runs: [run('a', 1, status)] });
    expect(page.guard).toBe(true);
    expect(state().busy).toBe(true);
    expect(state().active).toBe(status !== 'queued');
  });

  it('follows the runs: on while any run is in progress, off when all have ended without results', () => {
    const { page, setRuns, state } = setup({ runs: [run('a', 1, 'running'), run('b', 2, 'queued')] });
    expect(page.guard).toBe(true);
    setRuns([run('a', 1, 'cancelled'), run('b', 2, 'queued')]);
    expect(page.guard).toBe(true);
    expect(state()).toMatchObject({ active: false, busy: true });
    setRuns([run('a', 1, 'cancelled'), run('b', 2, 'running')]);
    expect(state()).toMatchObject({ active: true, busy: true });
    setRuns([run('a', 1, 'cancelled'), run('b', 2, 'failed')]);
    expect(page.guard).toBe(false);
    expect(state()).toMatchObject({ active: false, busy: false });
    setRuns([run('a', 1, 'cancelled')]);
    expect(page.guard).toBe(false);
  });

  // Nothing is kept for the next visit (REQ-20), so a reload loses results and inputs for good (WA-IN-06).
  it('stays on while a run has results', () => {
    const { page, setRuns, state } = setup({ runs: [run('a', 1, 'running')] });
    setRuns([run('a', 1, 'completed')]);
    expect(page.guard).toBe(true);
    expect(state()).toMatchObject({ active: false, busy: false });
  });

  it('stays on while a failed run holds the outputs it kept, and not for one that kept none', () => {
    const { page, setRuns } = setup({ runs: [run('a', 1, 'running')] });
    setRuns([run('a', 1, 'failed')]);
    expect(page.guard).toBe(false);
    setRuns([keptRun('a', 1)]);
    expect(page.guard).toBe(true);
  });

  it('is on while the search form holds a pasted text or a source of either role', () => {
    const role = (change: Partial<RoleDraft> = {}): RoleDraft => ({ paste: '', sources: [], mode: 'combined', ...change });
    const fresh = newForm();
    const form = (query: RoleDraft, subject: RoleDraft): DraftState => ({ ...fresh, query, subject });
    const draft = new Store<DraftState>(form(role(), role()));
    const { page, attention } = setup({ draft });
    expect(page.guard).toBe(false);
    draft.set(form(role({ paste: '>q\nACGT\n' }), role()));
    expect(page.guard).toBe(true);
    draft.set(form(role(), role()));
    expect(page.guard).toBe(false);
    draft.set(form(role(), role({ sources: [{ key: 'file-1' } as DraftSource] })));
    expect(page.guard).toBe(true);
    // A box of accessions only has no source until it is fetched; it is an input too.
    draft.set(form(role({ paste: 'NC_045512.2' }), role()));
    expect(page.guard).toBe(true);
    expect(attention.state.get().workOpen).toBe(true);
    // A form change that leaves the guard as it is does not set it again.
    const calls = page.leaveGuards.length;
    draft.set(form(role({ paste: 'NC_045512.3' }), role()));
    expect(page.leaveGuards).toHaveLength(calls);
  });

  // The candidates' notes are the user's own words. They come only from completed runs, which no action removes today; the
  // guard asks the candidates themselves, so that it does not depend on that.
  it('is on while the Candidates have entries, also without a run that has results, and a new version then asks', () => {
    const list = (...notes: string[]) =>
      ({ candidates: notes.map((note, i) => ({ key: `r/0/0/${i}`, note })), selected: new Set(), lost: new Map() }) as unknown as CandidatesState;
    const candidates = new Store<CandidatesState>(list());
    const { page, state, setRuns } = setup({ candidates });
    expect(page.guard).toBe(false);
    expect(state()).toMatchObject({ workOpen: false, resultsHeld: false, candidatesHeld: false });
    candidates.set(list('the second exon'));
    expect(page.guard).toBe(true);
    expect(state()).toMatchObject({ workOpen: true, resultsHeld: false, candidatesHeld: true });
    candidates.set(list());
    expect(page.guard).toBe(false);
    expect(state()).toMatchObject({ workOpen: false, candidatesHeld: false });
    // Beside results: what is held changes though the guard stays on.
    setRuns([run('a', 1, 'completed')]);
    expect(state()).toMatchObject({ workOpen: true, resultsHeld: true, candidatesHeld: false });
    candidates.set(list(''));
    expect(state()).toMatchObject({ workOpen: true, resultsHeld: true, candidatesHeld: true });
    expect(page.guard).toBe(true);
  });

  it('is off for a reload that the user agreed to, whatever happens until the page is gone', () => {
    const { page, attention, setRuns, state } = setup({ runs: [run('a', 1, 'running')] });
    expect(state().workOpen).toBe(true);
    attention.reload();
    setRuns([]);
    setRuns([run('a', 1, 'running')]);
    expect(page.reloads).toEqual([false]);
    expect(page.guard).toBe(false);
  });
});

describe('wake lock', () => {
  it("is 'unsupported' when the page cannot hold one, and is never requested", async () => {
    const { page, attention, state } = setup({ supported: false, runs: [run('a', 1, 'running')] });
    expect(state().wakeLock).toBe('unsupported');
    attention.setKeepAwake(true);
    await flush();
    expect(state().wakeLock).toBe('unsupported');
    expect(page.requestWakeLock).not.toHaveBeenCalled();
  });

  it('is on by default, and requested as soon as a run is active', async () => {
    const { page, state } = setup({ runs: [run('a', 1, 'running')] });
    await flush();
    expect(state()).toMatchObject({ keepAwake: true, wakeLock: 'held', handheld: false });
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
  });

  it('reports a handheld device (where the choice is shown) from the page', () => {
    expect(setup({ handheld: true }).state().handheld).toBe(true);
    expect(setup({ handheld: true, supported: false }).state()).toMatchObject({ handheld: true, wakeLock: 'unsupported' });
  });

  it('is off, and not requested, while keepAwake is false', async () => {
    const { page, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    await flush();
    expect(state()).toMatchObject({ keepAwake: false, wakeLock: 'off' });
    expect(page.requestWakeLock).not.toHaveBeenCalled();
  });

  it('is not requested without runs, and is held from a queued run to the end of the queue', async () => {
    const { page, attention, setRuns, state } = setup({ keepAwake: false, runs: [run('a', 1, 'completed')] });
    attention.setKeepAwake(true);
    await flush();
    expect(page.requestWakeLock).not.toHaveBeenCalled();
    expect(state().wakeLock).toBe('off');
    setRuns([run('a', 1, 'completed'), run('b', 2, 'queued'), run('c', 3, 'queued')]);
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    // Between the runs of the queue the lock is kept, not released and requested again.
    setRuns([run('a', 1, 'completed'), run('b', 2, 'completed'), run('c', 3, 'preparing')]);
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    expect(page.locks[0]!.releaseCalls).toBe(0);
    setRuns([run('a', 1, 'completed'), run('b', 2, 'completed'), run('c', 3, 'completed')]);
    await flush();
    expect(page.locks[0]!.releaseCalls).toBe(1);
    expect(state().wakeLock).toBe('off');
  });

  it('is requested when keepAwake is turned on during a run, and released when the run completes', async () => {
    const { page, attention, setRuns, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    attention.setKeepAwake(true);
    expect(state()).toMatchObject({ keepAwake: true, wakeLock: 'requesting' });
    await flush();
    expect(state().wakeLock).toBe('held');
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    const lock = page.locks[0]!;
    expect(lock.releaseCalls).toBe(0);

    setRuns([run('a', 1, 'completed')]);
    await flush();
    expect(lock.releaseCalls).toBe(1);
    expect(state().wakeLock).toBe('off');
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
  });

  it('is released when keepAwake is turned off', async () => {
    const { page, attention, state } = setup({ runs: [run('a', 1, 'running')] });
    attention.setKeepAwake(true);
    await flush();
    attention.setKeepAwake(false);
    await flush();
    expect(page.locks[0]!.releaseCalls).toBe(1);
    expect(state()).toMatchObject({ keepAwake: false, wakeLock: 'off' });
  });

  it("is 'failed' with the error message when the request is rejected", async () => {
    const { page, attention, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    page.nextRequestError = new Error('Battery is low');
    attention.setKeepAwake(true);
    await flush();
    expect(state()).toMatchObject({ wakeLock: 'failed', wakeLockError: 'Battery is low' });
  });

  it('writes a non-Error rejection as a string', async () => {
    const { page, attention, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    page.requestWakeLock.mockRejectedValueOnce('refused');
    attention.setKeepAwake(true);
    await flush();
    expect(state()).toMatchObject({ wakeLock: 'failed', wakeLockError: 'refused' });
  });

  it('is not requested again while the same runs go on after a failure, so the failure stays shown (WA-RN-04)', async () => {
    const { page, setRuns, state } = setup();
    page.nextRequestError = new Error('Wake Lock permission request denied');
    setRuns([run('a', 1, 'queued'), run('b', 2, 'queued')]);
    await flush();
    const seen: string[] = [];
    const record = () => seen.push(`${state().wakeLock}:${state().wakeLockError ?? ''}`);
    record();
    // Two runs one after the other: every phase changes the runs.
    for (const next of [
      [run('a', 1, 'preparing'), run('b', 2, 'queued')],
      [run('a', 1, 'running'), run('b', 2, 'queued')],
      [run('a', 1, 'finalizing'), run('b', 2, 'queued')],
      [run('a', 1, 'completed'), run('b', 2, 'preparing')],
      [run('a', 1, 'completed'), run('b', 2, 'running')],
      [run('a', 1, 'completed'), run('b', 2, 'finalizing')],
    ]) {
      setRuns(next);
      await flush();
      record();
    }
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    expect(new Set(seen)).toEqual(new Set(['failed:Wake Lock permission request denied']));
  });

  it('is requested again after a failure when runs start again, and the error is cleared', async () => {
    const { page, attention, setRuns, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    page.nextRequestError = new Error('Battery is low');
    attention.setKeepAwake(true);
    await flush();
    expect(state().wakeLock).toBe('failed');
    page.nextRequestError = undefined;
    setRuns([run('a', 1, 'finalizing')]);
    await flush();
    expect(state().wakeLock).toBe('failed');
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    setRuns([run('a', 1, 'completed')]);
    setRuns([run('a', 1, 'completed'), run('b', 2, 'running')]);
    await flush();
    expect(state().wakeLock).toBe('held');
    expect(state().wakeLockError).toBeUndefined();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(2);
  });

  it('is requested once more when the page was hidden and shown while a request that the browser refuses was made', async () => {
    const { page, setRuns, state } = setup();
    let refuse!: (error: Error) => void;
    page.requestWakeLock.mockImplementationOnce(() => new Promise((_, reject) => (refuse = reject)));
    setRuns([run('a', 1, 'running')]);
    expect(state().wakeLock).toBe('requesting');
    page.setVisible(false);
    page.setVisible(true);
    refuse(new Error('Battery is low'));
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(2);
    expect(state().wakeLock).toBe('held');
  });

  it('is requested again after a failure when the page is shown again, or the choice is turned on again', async () => {
    const { page, attention, setRuns, state } = setup();
    page.nextRequestError = new Error('Battery is low');
    setRuns([run('a', 1, 'running')]);
    await flush();
    expect(state().wakeLock).toBe('failed');
    page.setVisible(false);
    page.setVisible(true);
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(2);
    expect(state().wakeLock).toBe('failed');
    page.nextRequestError = undefined;
    attention.setKeepAwake(false);
    attention.setKeepAwake(true);
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(3);
    expect(state().wakeLock).toBe('held');
  });

  it('is requested again when the browser releases it while the run is active and the page visible', async () => {
    const { page, attention, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    attention.setKeepAwake(true);
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    page.locks[0]!.endByBrowser();
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(2);
    expect(state().wakeLock).toBe('held');
    expect(page.locks).toHaveLength(2);
  });

  it('is not requested again when the browser releases it while the page is hidden', async () => {
    const { page, attention, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    attention.setKeepAwake(true);
    await flush();
    page.visible = false;
    page.locks[0]!.endByBrowser();
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    expect(state().wakeLock).toBe('off');
  });

  it('is not requested while the page is hidden, and is requested when it is shown', async () => {
    const { page, attention, state } = setup({ keepAwake: false, runs: [run('a', 1, 'running')] });
    page.setVisible(false);
    attention.setKeepAwake(true);
    await flush();
    expect(page.requestWakeLock).not.toHaveBeenCalled();
    expect(state().wakeLock).toBe('off');
    page.setVisible(true);
    await flush();
    expect(page.requestWakeLock).toHaveBeenCalledTimes(1);
    expect(state().wakeLock).toBe('held');
  });
});

describe('resume report', () => {
  it('reports how long the page was hidden and what became of the runs', async () => {
    const { page, clock, setRuns, state } = setup({
      runs: [run('a', 1, 'running'), run('b', 2, 'queued'), run('c', 3, 'completed')],
    });
    page.setVisible(false);
    expect(state().resume).toBeUndefined();
    clock.now += 42_000;
    setRuns([run('a', 1, 'completed'), run('b', 2, 'running'), run('c', 3, 'completed')]);
    page.setVisible(true);
    expect(state().resume).toEqual({
      hiddenMs: 42_000,
      runs: [
        { number: 1, before: 'running', now: 'completed' },
        { number: 2, before: 'queued', now: 'running' },
      ],
      dataWorker: 'checking',
      stored: 'checking',
      removed: [],
      unreadable: [],
    });
    await flush();
    expect(state().resume?.dataWorker).toBe('responding');
    expect(state().resume).toMatchObject({ stored: 'checked', removed: [], unreadable: [] });
    expect(state().resume?.hiddenMs).toBe(42_000);
  });

  it('keeps the earlier status for a run that is no longer in the list', () => {
    const { page, setRuns, state } = setup({ runs: [run('a', 1, 'running')] });
    page.setVisible(false);
    setRuns([]);
    page.setVisible(true);
    expect(state().resume?.runs).toEqual([{ number: 1, before: 'running', now: 'running' }]);
  });

  it("is 'not-responding' when the probe rejects", async () => {
    const { page, state } = setup({
      runs: [run('a', 1, 'running')],
      probe: () => Promise.reject(new Error('gone')),
      checkStored: () => new Promise(() => undefined), // an answer of the check is an answer of the Data worker too
    });
    page.setVisible(false);
    page.setVisible(true);
    expect(state().resume?.dataWorker).toBe('checking');
    await flush();
    expect(state().resume?.dataWorker).toBe('not-responding');
  });

  it("is 'not-responding' when the probe does not answer within probeTimeoutMs", async () => {
    const { page, state } = setup({
      runs: [run('a', 1, 'running')],
      probe: () => new Promise(() => undefined),
      checkStored: () => new Promise(() => undefined),
      probeTimeoutMs: 20,
    });
    page.setVisible(false);
    page.setVisible(true);
    expect(state().resume?.dataWorker).toBe('checking');
    await sleep(5);
    expect(state().resume?.dataWorker).toBe('checking');
    await sleep(80);
    expect(state().resume?.dataWorker).toBe('not-responding');
  });

  it('is not made when no run was in progress as the page was hidden', async () => {
    const probe = vi.fn(() => Promise.resolve());
    const checkStored = vi.fn(() => Promise.resolve(KEPT));
    const { page, state } = setup({ runs: [run('a', 1, 'completed'), run('b', 2, 'failed')], probe, checkStored });
    page.setVisible(false);
    page.setVisible(true);
    await flush();
    expect(state().resume).toBeUndefined();
    expect(probe).not.toHaveBeenCalled();
    expect(checkStored).not.toHaveBeenCalled();
  });

  it('is not made when there are no runs, nor when the page is shown without having been hidden', async () => {
    const { page, state } = setup({ runs: [run('a', 1, 'running')] });
    page.setVisible(true);
    await flush();
    expect(state().resume).toBeUndefined();
    const empty = setup();
    empty.page.setVisible(false);
    empty.page.setVisible(true);
    expect(empty.state().resume).toBeUndefined();
  });

  it('is not made again by a second show after dismissResume', async () => {
    const { page, attention, state } = setup({ runs: [run('a', 1, 'running')] });
    page.setVisible(false);
    page.setVisible(true);
    await flush();
    attention.dismissResume();
    page.setVisible(true);
    expect(state().resume).toBeUndefined();
  });

  it('is removed by dismissResume', async () => {
    const { page, attention, state } = setup({ runs: [run('a', 1, 'running')] });
    page.setVisible(false);
    page.setVisible(true);
    await flush();
    expect(state().resume).toBeDefined();
    attention.dismissResume();
    expect(state().resume).toBeUndefined();
    expect('resume' in state()).toBe(false);
  });

  it('does not bring the report back when a probe answers after dismissResume', async () => {
    let answer: () => void = () => undefined;
    const { page, attention, state } = setup({
      runs: [run('a', 1, 'running')],
      probe: () => new Promise<void>((resolve) => (answer = resolve)),
    });
    page.setVisible(false);
    page.setVisible(true);
    attention.dismissResume();
    answer();
    await flush();
    expect(state().resume).toBeUndefined();
  });

  it('lets the latest show decide the Data worker status', async () => {
    const answers: Array<() => void> = [];
    const { page, clock, state } = setup({
      runs: [run('a', 1, 'running')],
      probe: () => new Promise<void>((resolve) => answers.push(resolve)),
    });
    page.setVisible(false);
    page.setVisible(true);
    clock.now += 10;
    page.setVisible(false);
    page.setVisible(true);
    expect(answers).toHaveLength(2);
    answers[1]!();
    await flush();
    expect(state().resume?.dataWorker).toBe('responding');
    answers[0]!();
    await flush();
    expect(state().resume?.dataWorker).toBe('responding');
  });

  it('makes no report for a hide shorter than minHiddenMs', () => {
    const { page, clock, state } = setup({ runs: [run('a', 1, 'running')], minHiddenMs: 1000 });
    page.setVisible(false);
    clock.now += 999;
    page.setVisible(true);
    expect(state().resume).toBeUndefined();
    page.setVisible(false);
    clock.now += 1000;
    page.setVisible(true);
    expect(state().resume?.hiddenMs).toBe(1000);
  });

  it('lets a late answer of the Data worker correct "not-responding"', async () => {
    let answer: (() => void) | undefined;
    const { page, state } = setup({
      runs: [run('a', 1, 'running')],
      probe: () => new Promise<void>((resolve) => (answer = resolve)),
      checkStored: () => new Promise(() => undefined),
      probeTimeoutMs: 20,
    });
    page.setVisible(false);
    page.setVisible(true);
    await sleep(40);
    expect(state().resume?.dataWorker).toBe('not-responding');
    answer!();
    await flush();
    expect(state().resume?.dataWorker).toBe('responding');
  });

  // WA2-SC-05: after about half an hour hidden, the notice said "The stored results are available." while the
  // browser had removed the results of every run; the Data worker had only answered.
  describe('stored results', () => {
    it('names the completed runs whose stored results the browser removed, or could not read, by number', async () => {
      const checkStored = vi.fn(() =>
        Promise.resolve<StoredResultsCheck>({ removed: ['c', 'a', 'gone', 'e'], unreadable: ['d'] }),
      );
      const { page, setRuns, state } = setup({
        runs: [run('a', 1, 'completed'), run('b', 2, 'running'), run('c', 3, 'queued'), run('d', 4, 'completed')],
        checkStored,
      });
      page.setVisible(false);
      // Run 5's commit reached the Data worker, but its answer did not: it is failed here.
      setRuns([
        run('a', 1, 'completed'),
        run('b', 2, 'completed'),
        run('c', 3, 'completed'),
        run('d', 4, 'completed'),
        run('e', 5, 'failed'),
      ]);
      page.setVisible(true);
      expect(checkStored).toHaveBeenCalledTimes(1);
      expect(state().resume).toMatchObject({ stored: 'checking', removed: [], unreadable: [] });
      await flush();
      // A run that is no longer in the list ('gone') or not completed ('e') is left out.
      expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'checked', removed: [1, 3], unreadable: [4] });
    });

    it('names a failed run that kept its outputs among the runs whose stored results the browser removed', async () => {
      const checkStored = vi.fn(() => Promise.resolve<StoredResultsCheck>({ removed: ['a', 'b'], unreadable: [] }));
      const { page, setRuns, state } = setup({ runs: [keptRun('a', 1), run('b', 2, 'failed'), run('c', 3, 'running')], checkStored });
      page.setVisible(false);
      setRuns([keptRun('a', 1), run('b', 2, 'failed'), run('c', 3, 'cancelled')]);
      page.setVisible(true);
      await flush();
      expect(state().resume).toMatchObject({ stored: 'checked', removed: [1] });
    });

    it('has no time limit: a slow check leaves the report checking, never "not-responding"', async () => {
      vi.useFakeTimers();
      try {
        let answer: (check: StoredResultsCheck) => void = () => undefined;
        const { page, state } = setup({
          runs: [run('a', 1, 'completed'), run('b', 2, 'running')],
          checkStored: () => new Promise<StoredResultsCheck>((resolve) => (answer = resolve)),
          probeTimeoutMs: 10_000,
        });
        page.setVisible(false);
        page.setVisible(true);
        await vi.advanceTimersByTimeAsync(60_000);
        expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'checking' });
        answer({ removed: ['a'], unreadable: [] });
        await vi.advanceTimersByTimeAsync(0);
        expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'checked', removed: [1] });
      } finally {
        vi.useRealTimers();
      }
    });

    it('shows what the check found when it answers after the Data worker missed probeTimeoutMs', async () => {
      vi.useFakeTimers();
      try {
        const { page, state } = setup({
          runs: [run('a', 1, 'completed'), run('b', 2, 'running')],
          // storageInfo waits for navigator.storage.estimate(), which can be slow.
          probe: () => new Promise((resolve) => setTimeout(resolve, 20_000)),
          checkStored: () => new Promise((resolve) => setTimeout(() => resolve({ removed: ['a'], unreadable: [] }), 15_000)),
          probeTimeoutMs: 10_000,
        });
        page.setVisible(false);
        page.setVisible(true);
        await vi.advanceTimersByTimeAsync(10_001);
        expect(state().resume).toMatchObject({ dataWorker: 'not-responding', stored: 'checking' });
        await vi.advanceTimersByTimeAsync(5_000);
        expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'checked', removed: [1] });
        await vi.advanceTimersByTimeAsync(5_000);
        expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'checked', removed: [1] });
      } finally {
        vi.useRealTimers();
      }
    });

    it("keeps 'responding' when the Data worker answered the check and then refuses `probe`", async () => {
      let refuse: (error: Error) => void = () => undefined;
      const { page, state } = setup({
        runs: [run('a', 1, 'running')],
        probe: () => new Promise((_, reject) => (refuse = reject)),
      });
      page.setVisible(false);
      page.setVisible(true);
      await flush();
      expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'checked' });
      refuse(new Error('late'));
      await flush();
      expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'checked' });
    });

    it("is 'failed' when the Data worker refuses the check, and the Data worker's answer stays its own", async () => {
      const { page, state } = setup({ runs: [run('a', 1, 'running')], checkStored: () => Promise.reject(new Error('gone')) });
      page.setVisible(false);
      page.setVisible(true);
      await flush();
      expect(state().resume).toMatchObject({ dataWorker: 'responding', stored: 'failed', removed: [], unreadable: [] });
    });

    it('asks again at each show, and only the answer of the latest show counts', async () => {
      const answers: Array<(check: StoredResultsCheck) => void> = [];
      const { page, clock, state } = setup({
        runs: [run('a', 1, 'completed'), run('b', 2, 'running')],
        checkStored: () => new Promise<StoredResultsCheck>((resolve) => answers.push(resolve)),
      });
      page.setVisible(false);
      page.setVisible(true);
      clock.now += 10;
      page.setVisible(false);
      page.setVisible(true);
      expect(answers).toHaveLength(2);
      answers[1]!({ removed: ['a'], unreadable: [] });
      await flush();
      expect(state().resume).toMatchObject({ stored: 'checked', removed: [1] });
      answers[0]!(KEPT);
      await flush();
      expect(state().resume).toMatchObject({ stored: 'checked', removed: [1] });
    });
  });
});
