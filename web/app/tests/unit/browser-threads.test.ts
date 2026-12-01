// The words of the end-to-end tests' stall diagnostic (tests/e2e/support/browser-threads.ts, line WQA's D38 and D47).
// A thread that waits uses no CPU, so a list of the busy threads alone could not name a renderer stuck in a wait: on CI
// (Web run 46435707428, 2026-12-01) press-stays.spec.ts:180's page stopped answering and the test said only "Test
// timeout of 120000ms exceeded". The main thread of each of the browser's processes is named with its state whether it
// works or waits, and a test that ran out of its time, or failed with a page that does not answer, says so.
import { spawn, type ChildProcess } from 'node:child_process';
import { existsSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { describeBrowserThreads, describePages, describeStalledTest } from '../e2e/support/browser-threads';

/** The browser's threads are read from /proc (Linux); elsewhere describeBrowserThreads reads nothing. */
const PROC = existsSync('/proc/self/task');

const children: ChildProcess[] = [];
afterEach(() => {
  for (const child of children.splice(0)) child.kill('SIGKILL');
});

/**
 * A child process that stands in for a Chromium renderer: `sh` with `--type=renderer` on its command line, running
 * `script` with shell built-ins only (so `sh` itself is the process that waits or works). `title`: the arguments as one
 * string with spaces, as Chromium's process title leaves them in /proc/<pid>/cmdline.
 */
function renderer(script: string, title = false): void {
  const type = title ? 'chrome --type=renderer --lang=en-US' : '--type=renderer';
  children.push(spawn('sh', ['-c', script, type], { stdio: ['pipe', 'ignore', 'ignore'] }));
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
  it('names one that waits, by its process and with its state', async () => {
    // `read` waits on the pipe that this process never writes to.
    renderer('read line');
    const mains = list(await describeBrowserThreads(500), 'Main thread of each process');
    expect(mains).toMatch(/(?:^|, )sh renderer \d+\.\d\d \(S[ )]/);
  });

  it('names one that works, with its share of a CPU (its command line as Chromium titles it)', async () => {
    renderer('while :; do :; done', true);
    const mains = list(await describeBrowserThreads(1_000), 'Main thread of each process');
    const share = /(?:^|, )sh renderer (\d+\.\d\d) \(R[ )]/.exec(mains);
    expect(share, mains).not.toBeNull();
    expect(Number(share![1])).toBeGreaterThan(0.1);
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
