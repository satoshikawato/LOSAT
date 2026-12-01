// What the threads of the test's browser do, for a test whose run did not end in time. On CI (dev 35864267c,
// 2026-11-20) the second search of unavailable.spec.ts's "the next search runs" stayed "Searching" in WebKit for the
// whole 120 s; the test takes 5 to 22 s, and it never stalled in 223 WebKit, 20 Chromium and 20 Firefox runs on a
// 32-core machine, also on 2 or 4 cores and with dev's engine (line WQA, losat-baselines/web-qa-20261119/fix-d8/ci).
// A failure that says only "running" cannot tell a slow search (threads that run) from a stalled one (threads that
// wait, and where). The browser is a child of the test's worker process, so its threads are read from /proc (Linux
// only; elsewhere nothing is read).
//
// A thread that waits is idle, so only its state and where it waits can name it. On CI (Web run 46435707428, Chromium
// 1/2, 2026-12-01, line WQA's D47) the page of press-stays.spec.ts:180 stopped answering the test's calls right after a
// viewport resize, and the test failed at its time limit saying only "Test timeout of 120000ms exceeded"; the test
// passed in about 4,700 runs since, 3,161 of them in CI's own container. The main thread of each of the browser's
// processes (the one that runs a page's JavaScript in a renderer) is now named with its process id and its state
// whether it works or waits, and a test that runs out of time, or fails with a page that does not answer, says this
// and whether each of its pages answers a call (watchStalledTest, the `stalledTest` fixture of support/test.ts, which
// every test of every spec has; the pages that a failing test closes itself before it ends are not read: see there).
import type { Page, TestInfo } from '@playwright/test';
import { readdirSync, readFileSync } from 'node:fs';

interface Thread {
  readonly name: string;
  /** The kernel's state of the thread (R running, S sleeping, D waiting on I/O, T stopped, ...). */
  readonly state: string;
  /** The kernel function where the thread waits (wchan), or '' where it runs. */
  readonly wchan: string;
  /** User and system CPU time, in clock ticks. */
  readonly ticks: number;
  /**
   * On the process's first thread (its id is the process's), what the process is and its id: the thread's name, then
   * Chromium's `--type` (renderer, gpu-process, utility, zygote) and a utility's `--utility-sub-type` (the service it
   * runs), as Chromium leaves the program's name on that thread, then `(pid <id>)`: two renderers, or a Firefox's two
   * `Web Content`, differ by it. Undefined for other threads.
   */
  readonly process?: string;
}

/** The value of `--<flag>=` in a command line read from /proc/<pid>/cmdline, or ''. */
function flag(cmdline: string, name: string): string {
  // Chromium writes its command line over its arguments as one string, with spaces between them (its process title),
  // so an argument ends at a space as well as at a NUL.
  return new RegExp(`(?:^|[\\0 ])--${name}=([^\\0 ]*)`).exec(cmdline)?.[1] ?? '';
}

/** Each thread of the browser's processes, by "pid/tid". */
function browserThreads(): Map<string, Thread> {
  const parents = new Map<number, number>();
  for (const entry of readdirSync('/proc')) {
    if (!/^\d+$/.test(entry)) continue;
    try {
      const stat = readFileSync(`/proc/${entry}/stat`, 'utf8');
      parents.set(Number(entry), Number(stat.slice(stat.lastIndexOf(')') + 2).split(' ')[1]));
    } catch {
      // The process ended meanwhile.
    }
  }
  // The processes that this worker process started, and theirs: the browser's.
  const ours = new Set([process.pid]);
  for (let grew = true; grew; ) {
    grew = false;
    for (const [pid, parent] of parents) {
      if (!ours.has(pid) && ours.has(parent)) {
        ours.add(pid);
        grew = true;
      }
    }
  }
  ours.delete(process.pid);
  const threads = new Map<string, Thread>();
  for (const pid of ours) {
    let tids: string[];
    let role: string[];
    try {
      tids = readdirSync(`/proc/${pid}/task`);
      const cmdline = readFileSync(`/proc/${pid}/cmdline`, 'utf8');
      role = [flag(cmdline, 'type'), flag(cmdline, 'utility-sub-type')].filter((value) => value !== '');
    } catch {
      continue;
    }
    for (const tid of tids) {
      try {
        const stat = readFileSync(`/proc/${pid}/task/${tid}/stat`, 'utf8');
        const fields = stat.slice(stat.lastIndexOf(')') + 2).split(' ');
        let wchan = '';
        try {
          wchan = readFileSync(`/proc/${pid}/task/${tid}/wchan`, 'utf8').trim();
        } catch {
          // Not readable here.
        }
        const name = stat.slice(stat.indexOf('(') + 1, stat.lastIndexOf(')'));
        threads.set(`${pid}/${tid}`, {
          name,
          state: fields[0] ?? '?',
          wchan: wchan === '0' ? '' : wchan,
          ticks: Number(fields[11]) + Number(fields[12]),
          ...(tid === String(pid) ? { process: `${[name, ...role].join(' ')} (pid ${pid})` } : {}),
        });
      } catch {
        // The thread ended meanwhile.
      }
    }
  }
  return threads;
}

/** The threads of the workers: Chromium's DedicatedWorker, Firefox's DOM Worker, WebKit's "WebCore: Worker". */
const WORKER_THREAD = /DedicatedWorker|DOM Worker|WebCore: Worker/;

/**
 * The threads of the test's browser over `ms`: the main thread of each process with its share of a CPU, its state and
 * where it waits; the other threads that used more than a tenth of a CPU, with their share; the workers' threads with
 * their state and where they wait; and how many others there are. Undefined where /proc cannot be read.
 */
export async function describeBrowserThreads(ms = 2_000): Promise<string | undefined> {
  let before: Map<string, Thread>;
  try {
    before = browserThreads();
  } catch {
    return undefined;
  }
  await new Promise((resolve) => setTimeout(resolve, ms));
  const after = browserThreads();
  const ticksPerSecond = 100;
  const where = (thread: Thread) => `${thread.state}${thread.wchan ? ` ${thread.wchan}` : ''}`;
  const mains: string[] = [];
  const busy: string[] = [];
  const workers = new Map<string, number>();
  let others = 0;
  let total = 0;
  for (const [key, thread] of after) {
    const share = (thread.ticks - (before.get(key)?.ticks ?? thread.ticks)) / ticksPerSecond / (ms / 1000);
    total += share;
    if (thread.process !== undefined) mains.push(`${thread.process} ${share.toFixed(2)} (${where(thread)})`);
    else if (share > 0.1) busy.push(`${thread.name} ${share.toFixed(2)} (${where(thread)})`);
    else if (WORKER_THREAD.test(thread.name)) {
      const kind = `${thread.name} ${where(thread)}`;
      workers.set(kind, (workers.get(kind) ?? 0) + 1);
    } else others++;
  }
  const idleWorkers = [...workers].map(([kind, count]) => `${count} × ${kind}`);
  return (
    `The browser's ${after.size} threads over ${ms / 1000} s used ${total.toFixed(2)} CPUs. ` +
    `Main thread of each process: ${mains.length === 0 ? 'none' : mains.join(', ')}. ` +
    `Other busy threads: ${busy.length === 0 ? 'none' : busy.join(', ')}. ` +
    `Idle worker threads: ${idleWorkers.length === 0 ? 'none' : idleWorkers.join(', ')}. ${others} other idle threads.`
  );
}

/** Whether each page answers a call (describePages). */
export interface PageAnswers {
  readonly text: string;
  /** Some page did not answer within the time given. */
  readonly silent: boolean;
}

/**
 * Whether each of `pages` answers a call within `ms`. A page's JavaScript and the test's calls run on its renderer's
 * main thread, so a page that does not answer has that thread stuck, working or waiting (describeBrowserThreads).
 */
export async function describePages(pages: readonly Pick<Page, 'evaluate'>[], ms = 2_000): Promise<PageAnswers> {
  let silent = false;
  const answers = await Promise.all(
    pages.map(async (page, index) => {
      const start = Date.now();
      const call = page.evaluate(() => true).then(
        () => `answered a call in ${Date.now() - start} ms`,
        (error: unknown) => `failed a call: ${String(error instanceof Error ? error.message : error).split('\n')[0]}`,
      );
      const answer = await Promise.race([
        call,
        new Promise<undefined>((resolve) => {
          const timer = setTimeout(resolve, ms);
          void call.then(() => clearTimeout(timer));
        }),
      ]);
      if (answer === undefined) silent = true;
      return `page ${index + 1} of ${pages.length} ${answer ?? `did not answer a call in ${ms / 1000} s`}`;
    }),
  );
  return { text: answers.length === 0 ? 'The test had no open page.' : `The test's ${answers.join('; ')}.`, silent };
}

/**
 * For a test that ended otherwise than expected, by running out of its time or by failing with a page that does not
 * answer a call: whether each of its `pages` answers, and what the browser's threads do. Undefined for any other test.
 * watchStalledTest calls it before the pages close.
 */
export async function describeStalledTest(
  testInfo: Pick<TestInfo, 'status' | 'expectedStatus'>,
  pages: readonly Pick<Page, 'evaluate'>[],
  ms = 2_000,
): Promise<string | undefined> {
  const { status, expectedStatus } = testInfo;
  if (status === expectedStatus || (status !== 'timedOut' && status !== 'failed')) return undefined;
  const answers = await describePages(pages, ms);
  if (status === 'failed' && !answers.silent) return undefined;
  const threads = await describeBrowserThreads(ms);
  return (
    `The test ${status === 'timedOut' ? 'ran out of its time' : 'failed'}. ${answers.text}` +
    (threads === undefined ? '' : `\n\n${threads}`)
  );
}

/**
 * What watchStalledTest needs of Playwright (the `playwright` fixture): the pages of every browser that it started, and
 * a call before any of their contexts closes. Its public API has neither; its own test runner uses these two for a
 * failed test's screenshots and page snapshot (`_setupArtifacts` and ArtifactsRecorder, playwright/lib/index.js 1.65.1).
 */
export interface PlaywrightPages {
  _allPages(): readonly Pick<Page, 'evaluate'>[];
  readonly _instrumentation: {
    addListener(listener: { runBeforeCloseBrowserContext(): Promise<void> }): void;
    removeListener(listener: object): void;
  };
}

let watched: object | undefined;

/**
 * The test that watchStalledTest watches now (its TestInfo), or undefined: stalled-test.spec.ts checks with it that a
 * test of support/test.ts and one of support/profile.ts have the `stalledTest` fixture.
 */
export function watchedTest(): object | undefined {
  return watched;
}

/**
 * The `stalledTest` fixture of support/test.ts, around the test (`use`): a test that ran out of its time, or failed with
 * a page that does not answer a call, fails with describeStalledTest's text on every open page of every browser that
 * the worker's Playwright started (the `context` fixture's, support/profile.ts's, and the browsers and contexts that a
 * test opens itself). The pages are read once, after the test has ended and before the first context closes (the
 * `context` and `profile` fixtures close theirs after it), or at the end when no context closes (a browser of the test's
 * own, left open when its time ran out). Not read: the pages that the test closes itself before it ends. A test that
 * fails, other than by running out of its time, runs its own `finally` first, so the pages that it closes there are
 * gone (private-window.spec.ts's own Firefox browsers and its window of a normal profile, results.spec.ts's dot plot
 * test in a Chromium of its own, window-masker-save.spec.ts's second page, the random walks' context of
 * walk/runner.ts, guard-measure.spec.ts's page); when its time runs out, that `finally` has not run and they are read.
 * Thrown at the end, not attached: the reporters cut an attachment's text at 300 characters. The fixture has no time
 * limit of its own, so the end comes also when a close never returns (support/test.ts).
 *
 * Without `_allPages` or `_instrumentation` it fails every test at its setup. A Playwright that renames, or no longer
 * calls, `runBeforeCloseBrowserContext` passes that setup (its instrumentation answers every `run*` name with a
 * function) and loses the pages; stalled-test.spec.ts's first test fails then, in each browser.
 */
export async function watchStalledTest(
  playwright: object,
  use: () => Promise<void>,
  testInfo: Pick<TestInfo, 'status' | 'expectedStatus'>,
  ms = 2_000,
): Promise<void> {
  const { _allPages: allPages, _instrumentation: instrumentation } = playwright as Partial<PlaywrightPages>;
  if (typeof allPages !== 'function' || typeof instrumentation?.addListener !== 'function') {
    throw new Error(
      "Playwright no longer lists the pages of its browsers (_allPages) or calls before a context closes (_instrumentation), which the e2e tests' stall diagnostic reads (support/browser-threads.ts, watchStalledTest)",
    );
  }
  let stall: Promise<string | undefined> | undefined;
  const read = () => (stall ??= describeStalledTest(testInfo, allPages.call(playwright), ms));
  const listener = {
    // A context that closes while the test runs (status 'passed' until it ends) is not the test's end.
    runBeforeCloseBrowserContext: async () => {
      if (testInfo.status === 'timedOut' || testInfo.status === 'failed') await read().catch(() => undefined);
    },
  };
  const outer = watched;
  watched = testInfo;
  instrumentation.addListener(listener);
  try {
    await use();
  } finally {
    instrumentation.removeListener(listener);
    watched = outer;
  }
  const text = await read();
  if (text !== undefined) throw new Error(text);
}
