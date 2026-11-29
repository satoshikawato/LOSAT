// The searches of the engine harness (harness/engine.ts, `searches`), watched one by one. A list of searches runs in one
// page.evaluate, so a search that never ends used to fail its test only at the test's timeout, saying no more than
// "page.evaluate: Test timeout of 900000ms exceeded": on dev 4795982730 (Web run 46137021258, WebKit 1/3, 2026-11-28),
// V-BR's 19th search, BLASTP at 1 thread, made no progress for 889 s after 18 searches in 6.3 s, where it takes about
// 0.1 s and the whole list 21 to 32 s (line WQA's D38). The log could not tell where the search stopped, nor whether
// the browser's threads ran or waited. Now a search that has not ended after SEARCH_STALL_MS fails the test at once
// with the step its run had reached in the application (harness/engine.ts, SearchProgress), the last messages between
// the page and each of its workers (harness/workers.ts) and what the browser's threads do (browser-threads.ts).
import type { Page } from '@playwright/test';
import type { RenewalLimits } from 'losat';
import type { SearchCase, SearchProgress, SearchResult } from '../harness/engine';
import { describeBrowserThreads } from './browser-threads';

/**
 * How long one search of a list may run before it counts as stalled. Of the 24,831 searches of the harness's lists in
 * 31 CI runs (2026-11-28/29, 93 browser-engine jobs), the slowest took 9.4 s (WebKit: TBLASTN of 62,500 residues in
 * query batches, the first search of a new runtime); 120 s is also the wait that the application's tests give a run
 * (search.ts, waitStatus).
 */
export const SEARCH_STALL_MS = 120_000;
/** How often the watch reads the progress of the search, and how long it waits for the page's answer. */
const WATCH_MS = 5_000;

const sleep = (ms: number) => new Promise<void>((resolve) => setTimeout(resolve, ms));

/**
 * Runs `list` with the harness's `searches` in `page` (a new session with `renewal`, as `searches` takes it), failing at
 * once with what it found when one search has not ended after `stallMs`.
 */
export async function harnessSearches(
  page: Page,
  list: readonly SearchCase[],
  options: { readonly renewal?: Partial<RenewalLimits>; readonly stallMs?: number } = {},
): Promise<SearchResult[]> {
  const { stallMs = SEARCH_STALL_MS, ...session } = options;
  const done = page.evaluate(([searches, given]) => window.losatHarness!.engine.searches(searches, given), [list, session] as const);
  // A watch that fails the test leaves the evaluation to end with the page.
  done.catch(() => undefined);
  let finished = false;
  void done.then(
    () => (finished = true),
    () => (finished = true),
  );
  // The search that the watch saw last, and when it started (by this process's clock, so that a page that does not
  // answer counts too).
  let seen: { index: number; since: number; progress?: SearchProgress } = { index: -1, since: Date.now() };
  for (;;) {
    await Promise.race([done.then(() => undefined, () => undefined), sleep(WATCH_MS)]);
    if (finished) return done;
    // The progress, undefined between two searches; `silent` when the page did not answer.
    const read = await Promise.race([
      page.evaluate(() => window.losatHarness!.engine.progress()).then(
        (progress) => ({ silent: false, progress }),
        () => ({ silent: true, progress: undefined }),
      ),
      sleep(WATCH_MS).then(() => ({ silent: true, progress: undefined })),
    ]);
    const now = Date.now();
    const { progress } = read;
    if (progress !== undefined && progress.index !== seen.index) seen = { index: progress.index, since: now - progress.elapsedMs, progress };
    else if (progress !== undefined) seen.progress = progress;
    if (finished || now - seen.since < stallMs) continue;
    const threads = await describeBrowserThreads();
    throw new Error(stalled(list.length, seen.progress, read.silent, now - seen.since, threads));
  }
}

/** The failure of a stalled search: which one, where its run had got to, and the browser's threads. */
function stalled(total: number, progress: SearchProgress | undefined, silent: boolean, waitedMs: number, threads: string | undefined): string {
  const seconds = (ms: number) => `${(ms / 1000).toFixed(1)} s`;
  const head =
    progress === undefined
      ? `No search of the ${total} ended or answered for ${seconds(waitedMs)}`
      : `Search ${progress.index + 1} of ${total}, ${progress.id}, did not end in ${seconds(waitedMs)}`;
  const lines = [head, ...(progress === undefined ? [] : [`Its run: ${whereRun(progress)}.`, "The page's workers:", ...progress.workers.map((line) => `  ${line}`)])];
  if (silent) lines.push(`The page did not answer the last read of the progress within ${seconds(WATCH_MS)}.`);
  if (threads !== undefined) lines.push(threads);
  return lines.join('\n');
}

/** Where a run had got to, from its steps (harness/engine.ts, SearchProgress). */
function whereRun(progress: SearchProgress): string {
  const { status, steps, sinceStartMs, fetchedMs } = progress;
  const at = (ms: number | undefined) => (ms === undefined ? '' : ` at +${ms} ms`);
  const started = sinceStartMs === undefined ? '' : ` (it started ${(sinceStartMs / 1000).toFixed(1)} s ago)`;
  if (status === undefined && fetchedMs === undefined) return 'not queued yet: the harness was fetching its input files';
  if (status === undefined) {
    return `not queued yet: the harness had fetched its input files${at(Math.round(fetchedMs!))}, and the application was checking and storing them (the Data worker: start, validate, import, SHA-256)`;
  }
  if (status === 'queued') return 'queued behind another run';
  if (status === 'read') return `ended${at(steps.ended)}; the harness was reading its stored outputs${started}`;
  if (steps.commit !== undefined) return `${status}: the engine ended its outputs${at(steps.commit)}, and the data layer had not committed them${started}`;
  if (steps.search !== undefined) return `${status}: inside the engine's search since${at(steps.search)}${started}`;
  if (steps.engine !== undefined) {
    return `${status}: the Engine worker took it${at(steps.engine)} and had not started the engine's search (module, instance, inputs)${started}`;
  }
  return `${status}: the application had started it, and the Engine worker had not told that it took it${started}`;
}
