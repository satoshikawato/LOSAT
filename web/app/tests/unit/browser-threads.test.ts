// The words of the end-to-end tests' stall diagnostic (tests/e2e/support/browser-threads.ts, line WQA's D38 and D47).
// A thread that waits uses no CPU, so a list of the busy threads alone could not name a renderer stuck in a wait: on CI
// (Web run 46435707428, 2026-12-01) press-stays.spec.ts:180's page stopped answering and the test said only "Test
// timeout of 120000ms exceeded". The main thread of each of the browser's processes is named with its process id and
// its state whether it works or waits, and a test that ran out of its time, or failed with a page that does not answer,
// says so, with the pages read before the first context closes (watchStalledTest, the `stalledTest` fixture of every
// e2e test).
import { spawn, type ChildProcess } from 'node:child_process';
import { existsSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import {
  describeBrowserThreads,
  describePages,
  describeStalledTest,
  watchedTest,
  watchStalledTest,
} from '../e2e/support/browser-threads';

/** The browser's threads are read from /proc (Linux); elsewhere describeBrowserThreads reads nothing. */
const PROC = existsSync('/proc/self/task');

const children: ChildProcess[] = [];
afterEach(() => {
  for (const child of children.splice(0)) child.kill('SIGKILL');
});

/**
 * A child process that stands in for a Chromium process: `sh` with `flags` (`--type=renderer` by default) on its command
 * line, running `script` with shell built-ins only (so `sh` itself is the process that waits or works). `title`: the
 * arguments as one string with spaces, as Chromium's process title leaves them in /proc/<pid>/cmdline. Its process id.
 */
function renderer(script: string, title = false, flags = '--type=renderer'): number {
  const child = spawn('sh', ['-c', script, title ? `chrome ${flags} --lang=en-US` : flags], { stdio: ['pipe', 'ignore', 'ignore'] });
  children.push(child);
  return child.pid!;
}

/** The list that follows `label` in describeBrowserThreads' text. */
function list(text: string | undefined, label: string): string {
  const start = text?.indexOf(`${label}: `) ?? -1;
  expect(start, `"${label}" in: ${text}`).toBeGreaterThanOrEqual(0);
  const from = start + label.length + 2;
  return text!.slice(from, text!.indexOf('. ', from));
}

const page = (evaluate: () => Promise<unknown>) => ({ evaluate }) as never;
const answers = () => page(() => Promise.resolve(true));
const silent = () => page(() => new Promise(() => undefined));

describe.skipIf(!PROC)('describeBrowserThreads: the main thread of each process', () => {
  it('names one that waits, by its process and id and with its state', async () => {
    // `read` waits on the pipe that this process never writes to.
    const pid = renderer('read line');
    const mains = list(await describeBrowserThreads(500), 'Main thread of each process');
    expect(mains).toMatch(new RegExp(`(?:^|, )sh renderer \\(pid ${pid}\\) \\d+\\.\\d\\d \\(S[ )]`));
  });

  it('names one that works, with its share of a CPU (its command line as Chromium titles it)', async () => {
    const pid = renderer('while :; do :; done', true);
    const mains = list(await describeBrowserThreads(1_000), 'Main thread of each process');
    const share = new RegExp(`(?:^|, )sh renderer \\(pid ${pid}\\) (\\d+\\.\\d\\d) \\(R[ )]`).exec(mains);
    expect(share, mains).not.toBeNull();
    expect(Number(share![1])).toBeGreaterThan(0.1);
  });

  it('tells two processes of one kind apart by their ids, and a utility by the service it runs', async () => {
    const first = renderer('read line');
    const second = renderer('read line', true);
    const network = renderer('read line', true, '--type=utility --utility-sub-type=network.mojom.NetworkService');
    const mains = list(await describeBrowserThreads(500), 'Main thread of each process');
    expect(mains).toContain(`sh renderer (pid ${first}) `);
    expect(mains).toContain(`sh renderer (pid ${second}) `);
    expect(mains).toContain(`sh utility network.mojom.NetworkService (pid ${network}) `);
  });
});

describe('describePages: whether each page answers a call', () => {
  it('tells a page that answers from one that does not and from one that is gone', async () => {
    const gone = page(() => Promise.reject(new Error('Target page, context or browser has been closed\nCall log: ...')));
    const { text, silent: some } = await describePages([answers(), silent(), gone], 100);
    expect(text).toMatch(
      /^The test's page 1 of 3 answered a call in \d+ ms; page 2 of 3 did not answer a call in 0\.1 s; page 3 of 3 failed a call: Target page, context or browser has been closed\.$/,
    );
    expect(some).toBe(true);
  });

  it('is not silent when every page answers', async () => {
    expect(await describePages([answers(), answers()], 100)).toMatchObject({ silent: false });
    expect(await describePages([], 100)).toEqual({ text: 'The test had no open page.', silent: false });
  });
});

describe('describeStalledTest: which tests say what their pages and threads do', () => {
  it.each<[string, 'passed' | 'failed' | 'timedOut' | 'skipped' | 'interrupted', 'passed' | 'failed']>([
    ['passed', 'passed', 'passed'],
    ['skipped', 'skipped', 'passed'],
    ['interrupted', 'interrupted', 'passed'],
    ['failed as expected (test.fail)', 'failed', 'failed'],
  ])('nothing for a test that %s', async (_, status, expectedStatus) => {
    let calls = 0;
    const counted = page(() => {
      calls++;
      return new Promise(() => undefined);
    });
    expect(await describeStalledTest({ status, expectedStatus }, [counted], 100)).toBeUndefined();
    expect(calls).toBe(0);
  });

  it('nothing for a test that failed with every page answering', async () => {
    expect(await describeStalledTest({ status: 'failed', expectedStatus: 'passed' }, [answers()], 100)).toBeUndefined();
  });

  it('a test that failed with a page that does not answer', async () => {
    const text = await describeStalledTest({ status: 'failed', expectedStatus: 'passed' }, [answers(), silent()], 100);
    expect(text).toMatch(/^The test failed\. The test's page 1 of 2 answered a call in \d+ ms; page 2 of 2 did not answer a call in 0\.1 s\./);
    if (PROC) expect(text).toMatch(/\n\nThe browser's \d+ threads over 0\.1 s used /);
  });

  it('a test that ran out of its time, whether its pages answer or not', async () => {
    const text = await describeStalledTest({ status: 'timedOut', expectedStatus: 'passed' }, [answers()], 100);
    expect(text).toMatch(/^The test ran out of its time\. The test's page 1 of 1 answered a call in \d+ ms\./);
    if (PROC) expect(text).toContain('Main thread of each process: ');
  });
});

/**
 * A stand-in for what watchStalledTest reads of Playwright: the pages of its browsers' contexts, and the listeners that
 * a context's close() calls before its pages close, as Playwright's BrowserContext.close() does
 * (`runBeforeCloseBrowserContext`).
 */
function playwright(...contexts: unknown[][]) {
  const open = contexts.map((pages) => [...pages]);
  const listeners = new Set<{ runBeforeCloseBrowserContext(): Promise<void> }>();
  return {
    _allPages: () => open.flat() as never[],
    _instrumentation: {
      addListener: (listener: { runBeforeCloseBrowserContext(): Promise<void> }) => void listeners.add(listener),
      removeListener: (listener: object) => void listeners.delete(listener as never),
    },
    listeners,
    async close(index: number): Promise<void> {
      for (const listener of listeners) await listener.runBeforeCloseBrowserContext();
      open[index] = [];
    },
  };
}

type Status = 'passed' | 'failed' | 'timedOut' | 'skipped' | 'interrupted';

/** The test's status as Playwright keeps it: 'passed' while the test runs, then how it ended. */
const testInfo = (expectedStatus: 'passed' | 'failed' = 'passed') => ({ status: 'passed' as Status, expectedStatus });

describe('watchStalledTest: the `stalledTest` fixture of every e2e test', () => {
  it('reads the pages of every context once the test ran out of its time, before the first context closes', async () => {
    const browsers = playwright([answers()], [silent()]);
    const info = testInfo();
    const watched = watchStalledTest(
      browsers,
      async () => {
        info.status = 'timedOut';
        // The `context` fixture closes its context after the test; then the browser's.
        await browsers.close(0);
        await browsers.close(1);
      },
      info,
      100,
    );
    await expect(watched).rejects.toThrow(
      /^The test ran out of its time\. The test's page 1 of 2 answered a call in \d+ ms; page 2 of 2 did not answer a call in 0\.1 s\./,
    );
    expect(browsers.listeners.size).toBe(0);
  });

  it('reads the pages that a test left open in a browser of its own, where no context closes', async () => {
    const browsers = playwright([silent()]);
    const info = testInfo();
    const watched = watchStalledTest(browsers, async () => void (info.status = 'timedOut'), info, 100);
    await expect(watched).rejects.toThrow(/^The test ran out of its time\. The test's page 1 of 1 did not answer a call in 0\.1 s\./);
  });

  it('does not read at a close while the test runs, but at its end', async () => {
    let calls = 0;
    const counted = page(() => {
      calls++;
      return new Promise(() => undefined);
    });
    const browsers = playwright([answers()], [counted]);
    const info = testInfo();
    const watched = watchStalledTest(
      browsers,
      async () => {
        await browsers.close(0);
        expect(calls).toBe(0);
        info.status = 'failed';
        await browsers.close(1);
      },
      info,
      100,
    );
    await expect(watched).rejects.toThrow(/^The test failed\. The test's page 1 of 1 did not answer a call in 0\.1 s\./);
    expect(calls).toBe(1);
  });

  it('nothing for a test that passed, or failed as expected, and no page call', async () => {
    for (const [status, expected] of [
      ['passed', 'passed'],
      ['failed', 'failed'],
    ] as const) {
      let calls = 0;
      const counted = page(() => {
        calls++;
        return new Promise(() => undefined);
      });
      const browsers = playwright([counted]);
      const info = testInfo(expected);
      await watchStalledTest(browsers, async () => browsers.close(0).then(() => void (info.status = status)), info, 100);
      expect(calls).toBe(0);
    }
  });

  it('nothing for a test that failed with every page answering', async () => {
    const browsers = playwright([answers(), answers()]);
    const info = testInfo();
    await watchStalledTest(
      browsers,
      async () => {
        info.status = 'failed';
        await browsers.close(0);
      },
      info,
      100,
    );
  });

  it('is the test that it watches while that test runs, and an outer one again after a watch inside it (watchedTest)', async () => {
    const browsers = playwright();
    const outer = testInfo();
    const inner = testInfo();
    expect(watchedTest()).toBeUndefined();
    await watchStalledTest(
      browsers,
      async () => {
        expect(watchedTest()).toBe(outer);
        await watchStalledTest(browsers, async () => void expect(watchedTest()).toBe(inner), inner, 100);
        expect(watchedTest()).toBe(outer);
      },
      outer,
      100,
    );
    expect(watchedTest()).toBeUndefined();
  });

  it('fails every test where Playwright no longer offers its pages or its listeners', async () => {
    const { _allPages, _instrumentation } = playwright();
    const message = /no longer lists the pages of its browsers \(_allPages\) or calls before a context closes \(_instrumentation\)/;
    let used = false;
    const use = async () => void (used = true);
    await expect(watchStalledTest({ _instrumentation }, use, testInfo(), 100)).rejects.toThrow(message);
    await expect(watchStalledTest({ _allPages }, use, testInfo(), 100)).rejects.toThrow(message);
    expect(used).toBe(false);
  });
});
