// The watch of the engine harness's calls (harness/watch.ts, line WQA's D38). A harness call runs in one page.evaluate,
// so a search that never ended used to fail its test only at the test's timeout, saying no more than "page.evaluate:
// Test timeout of 900000ms exceeded": on dev 4795982730 (Web run 46137021258, WebKit 1/3, 2026-11-28), V-BR's 19th
// search, BLASTP at 1 thread, made no progress for 889 s after 18 searches in 6.3 s, where it takes about 0.1 s and the
// whole list 21 to 32 s. The log could not tell where the search stopped, nor whether the browser's threads ran or
// waited. Now a search, or a wait of the harness's own, that has run for STALL_MS fails the test at once with the step
// its run had reached (harness/watch.ts, RunProgress), the last messages between the page and each of its workers
// (harness/workers.ts) and what the browser's threads do (browser-threads.ts).
import type { Page } from '@playwright/test';
import type { RenewalLimits } from 'losat';
import type { SearchCase, SearchResult } from '../harness/engine';
import type { HarnessProgress, RunProgress } from '../harness/watch';
import { describeBrowserThreads } from './browser-threads';

/**
 * How long one search, or one wait of the harness's own, may run before it counts as stalled. Of the 24,831 searches
 * of the harness's lists in 31 CI runs (2026-11-28/29, 93 browser-engine jobs), the slowest took 9.4 s (WebKit: TBLASTN
 * of 62,500 residues in query batches, the first search of a new runtime); 120 s is also the wait that the application's
 * tests give a run (search.ts, waitStatus).
 */
export const STALL_MS = 120_000;
/** How often the watch reads what the harness runs, and how long it waits for the page's answer. */
export const WATCH_MS = 5_000;

const sleep = (ms: number) => new Promise<void>((resolve) => setTimeout(resolve, ms));
const seconds = (ms: number) => `${(ms / 1000).toFixed(1)} s`;

export interface WatchOptions {
  /** How many searches the call runs, for a list ("Search 3 of 12"). */
  readonly total?: number;
  readonly stallMs?: number;
}

/**
 * `page.evaluate(call, arg)` for a call of the engine harness (window.losatHarness.engine) that fails at once, with what
 * it found, when one search or wait of the call has run for `stallMs`.
 */
export async function watched<A, R>(page: Page, call: (arg: A) => R | Promise<R>, arg: A, options: WatchOptions = {}): Promise<R> {
  const { total, stallMs = STALL_MS } = options;
  const read = () => page.evaluate(() => window.losatHarness!.engine.progress());
  const before = await read();
  // Playwright types the call's argument as Unboxed<A>, which is A for the plain data that the harness takes.
  const done = page.evaluate<R, A>(call as never, arg);
  // A watch that fails the test leaves the evaluation to end with the page.
  done.catch(() => undefined);
  let finished = false;
  void done.then(
    () => (finished = true),
    () => (finished = true),
  );
  // What ran when the watch saw it change last, and since when (by this process's clock, so that a page that does not
  // answer counts too); `progress` is the page's last answer.
  let seen: { changes: number; since: number; progress?: HarnessProgress } = { changes: before.changes, since: Date.now() };
  for (;;) {
    await Promise.race([done.then(() => undefined, () => undefined), sleep(WATCH_MS)]);
    if (finished) return done;
    const answer = await Promise.race([read().catch(() => undefined), sleep(WATCH_MS).then(() => undefined)]);
    const now = Date.now();
    if (answer !== undefined && answer.changes !== seen.changes) seen = { changes: answer.changes, since: now - answer.sinceChangeMs, progress: answer };
    else if (answer !== undefined) seen.progress = answer;
    if (finished || now - seen.since < stallMs) continue;
    const threads = await describeBrowserThreads();
    throw new Error(
      stalled({
        ...(total === undefined ? {} : { total }),
        before: before.searches,
        ...(seen.progress === undefined ? {} : { progress: seen.progress }),
        silent: answer === undefined,
        waitedMs: now - seen.since,
        ...(threads === undefined ? {} : { threads }),
      }),
    );
  }
}

/** Runs `list` with the harness's `searches` in `page` (a new session with `renewal`, as `searches` takes it), watched. */
export function harnessSearches(
  page: Page,
  list: readonly SearchCase[],
  options: { readonly renewal?: Partial<RenewalLimits>; readonly stallMs?: number } = {},
): Promise<SearchResult[]> {
  const { stallMs, ...session } = options;
  return watched(page, ([searches, given]) => window.losatHarness!.engine.searches(searches, given), [list, session] as const, {
    total: list.length,
    ...(stallMs === undefined ? {} : { stallMs }),
  });
}

/** What the watch found when it stopped a call (`stalled`). */
export interface Stall {
  /** How many searches the call runs, for a list. */
  readonly total?: number;
  /** HarnessProgress.searches before the call. */
  readonly before: number;
  /** The page's last answer; undefined when it gave none during the call. */
  readonly progress?: HarnessProgress;
  /** The page did not answer the watch's last read. */
  readonly silent: boolean;
  readonly waitedMs: number;
  /** What the browser's threads did (browser-threads.ts). */
  readonly threads?: string;
}

/** The failure of a stalled call: which search or wait, where its run had got to, the page's workers and the browser's threads. */
export function stalled({ total, before, progress, silent, waitedMs, threads }: Stall): string {
  const running = progress?.running;
  const lines: string[] = [];
  if (progress === undefined) lines.push(`No search or wait of the call ended or answered for ${seconds(waitedMs)}`);
  else if (running === undefined) lines.push(`The call ran no search or wait for ${seconds(waitedMs)}, after ${progress.searches - before} searches`);
  else if (running.search) {
    const of = total === undefined ? '' : ` of ${total}`;
    lines.push(`Search ${progress.searches - before}${of}, ${running.id}, did not end in ${seconds(waitedMs)}`);
    if (running.run !== undefined) lines.push(`Its run: ${whereRun(running.run)}.`);
  } else lines.push(`Waited ${seconds(waitedMs)} for ${running.id}`);
  if (progress !== undefined) lines.push("The page's workers:", ...progress.workers.map((line) => `  ${line}`));
  if (silent) lines.push(`The page did not answer the last read of the progress within ${seconds(WATCH_MS)}.`);
  if (threads !== undefined) lines.push(threads);
  return lines.join('\n');
}

const TERMINAL = new Set(['completed', 'cancelled', 'failed']);

/** Where a run had got to (harness/watch.ts, RunProgress). */
export function whereRun(run: RunProgress): string {
  const plus = (ms: number | undefined) => (ms === undefined ? '' : ` +${Math.round(ms)} ms`);
  const at = (ms: number | undefined) => (ms === undefined ? '' : ` at${plus(ms)}`);
  if (run.via === 'worker') return `inside ${run.worker}, which runs the whole search and tells no steps`;
  if (run.via === 'engine') {
    const { stage, stageMs, phases } = run;
    const where = ((): string => {
      if (stage === 'tool') return 'the harness fetching the input files of makeblastdb, makeblastdb running (WasmEngine.runTool), or the harness reading the files that it made';
      if (stage === 'inputs') return 'its inputs: the harness fetching them, or the Data worker storing them (addSource, indexSource, buildRunInput)';
      if (stage === 'outputs') return 'the Data worker opening its outputs (openRun)';
      if (stage === 'commit') return 'the run ended; the Data worker committing its outputs (commitRun)';
      if (stage === 'read') return 'committed; the harness reading its stored outputs';
      if (phases.finalizing !== undefined) return `the engine's search ended${at(phases.finalizing)}, and the Engine worker had not ended the run (its outputs' end, done)`;
      if (phases.running !== undefined) return `inside the engine's search since${plus(phases.running)}`;
      if (phases.preparing !== undefined) return `the Engine worker took it${at(phases.preparing)} and had not started the engine's search (module, instance, inputs)`;
      return 'posted to the EngineGateway, not yet taken by the Engine worker (the EngineGateway loading the modules, a worker starting, or the message to it)';
    })();
    return `through the package's WasmEngine: ${where} (this step for ${seconds(stageMs)}; times from its post to the EngineGateway)`;
  }
  const { status, steps, sinceStartMs, fetchedMs } = run;
  const started = sinceStartMs === undefined ? '' : ` (it started ${seconds(sinceStartMs)} ago)`;
  if (status === undefined && fetchedMs === undefined) return 'not queued yet: the harness was fetching its input files';
  if (status === undefined) {
    return `not queued yet: the harness had fetched its input files${at(fetchedMs)}, and the application was checking and storing them (the Data worker: start, validate, import, SHA-256)`;
  }
  if (status === 'queued') return 'queued: the application had not started it';
  if (status === 'read') return `ended${at(steps.ended)}; the harness was reading its stored outputs${started}`;
  if (TERMINAL.has(status)) return `${status}${at(steps.ended)}; the harness had not gone on${started}`;
  if (steps.commit !== undefined) {
    return `${status}: the engine's search ended${at(steps.commit)}, and its outputs were not stored yet (the Engine worker's end of them, or the Data worker's commit)${started}`;
  }
  if (steps.search !== undefined) return `${status}: inside the engine's search since${plus(steps.search)}${started}`;
  if (steps.engine !== undefined) {
    return `${status}: the Engine worker took it${at(steps.engine)} and had not started the engine's search (module, instance, inputs)${started}`;
  }
  return `${status}: started, not yet taken by the Engine worker (the Data worker opening its outputs, or the EngineGateway loading the modules, starting the worker or posting the run)${started}`;
}
