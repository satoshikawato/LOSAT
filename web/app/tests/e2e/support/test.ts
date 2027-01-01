// The tests' `test`. In WebKit, the Screen Wake Lock of the pages of the `context` fixture is a
// stand-in. WebKit's GLib ports (WPE, GTK) connect to the session bus for each lock they take,
// and GLib's setuid check on the way reads errno after getauxval() and aborts the process if it
// is set. WebKit's thread suspend signal handler returns with errno = EINTR, and JavaScriptCore
// suspends the main thread thousands of times while it compiles WebAssembly: when a suspension
// fell inside that check, the web process died with "getauxval () failed: Interrupted system
// call" and the page closed in the middle of its test, more often on a busy machine. The test of
// the wake lock replaces navigator.wakeLock with its own double in every browser; Chromium and
// Firefox keep the real API in the others.
//
// Every test also fails if it leaves a file whose name CI's artifact upload refuses
// (support/artifact-names.ts): one such name made a failed job upload nothing. The fixture renames
// such files first (renamed-names.json keeps the names), so the upload keeps every test's evidence.
//
// A test that runs out of its time, or fails with a page that does not answer a call, also fails saying whether each
// of its pages answers and what the browser's threads do (`stalledTest`, browser-threads.ts's watchStalledTest): every
// test, whichever fixtures it uses (`page`, `context`, `browser`, support/profile.ts's `profile`, or a browser that it
// launches itself), with the pages of all of them, read before the first of them closes. Not read: the pages that a
// test closes itself in a `finally` when it fails other than by running out of its time (watchStalledTest names
// them). A stall of a page's call, as press-stays.spec.ts:180's on CI, otherwise said only "Test
// timeout of 120000ms exceeded". stalled-test.spec.ts fails where a test runs without the fixture.
//
// A test of the `context` (or support/profile.ts's `profile`) fixture also fails where the page threw an exception that
// LOSAT Web did not catch and that could be read (support/page-errors.ts), but for a test whose own script throws
// (`throwsItself`, which the `context` fixture alone reads).
import { test as base, type TestInfo } from '@playwright/test';
import { RENAMED_NAMES_FILE, renameUnuploadable } from './artifact-names';
import { watchStalledTest } from './browser-threads';
import { withoutPageErrors } from './page-errors';

/**
 * Per test, from the setup of the `ownTime` fixture (before the first beforeEach hook) to its teardown: whether the test's
 * function has ended. The test's own time runs from that setup to that end, and withStepTime changes its limit alone.
 */
const functionEnded = new WeakMap<TestInfo, () => boolean>();

export const test = base.extend<{ throwsItself: boolean; stalledTest: void; uploadableOutputs: void; ownTime: void }>({
  throwsItself: [false, { option: true }],
  context: async ({ context, browserName, throwsItself }, use) => {
    if (browserName === 'webkit') await context.addInitScript(standInWakeLock);
    await (throwsItself ? use(context) : withoutPageErrors(context, () => use(context)));
  },
  stalledTest: [
    async ({ playwright }, use, testInfo) => watchStalledTest(playwright, () => use(), testInfo),
    // No time limit of its own, as uploadableOutputs: a teardown before it that uses up the test's time must not skip
    // the text. Firefox's close of support/profile.ts's context on disk closes the browser, and with a page that
    // never answers that close never returns; the pages were read at its start.
    { auto: true, timeout: 0 },
  ],
  uploadableOutputs: [
    async ({}, use, testInfo) => {
      await use();
      const names = renameUnuploadable(testInfo.outputDir);
      if (names.length > 0) {
        throw new Error(
          `the test left files whose names CI's artifact upload refuses (" : < > | * ? CR LF), which would make a failed job upload no evidence of any test; ` +
            `renamed (see ${RENAMED_NAMES_FILE}): ${names.join(', ')}`,
        );
      }
    },
    // No time limit of its own (as Playwright's trace fixture): a teardown before it that uses up the
    // test's time must not skip the renaming. A worker that dies skips it: global-teardown.ts.
    { auto: true, timeout: 0 },
  ],
  // The last of the automatic fixtures, so that the setup and teardown of the two above, which have limits of their own,
  // fall outside it. withStepTime cannot tell the setup of a fixture with a limit of its own set up after it (none of the
  // e2e tests' fixtures with one runs its helpers) from the test's own time.
  ownTime: [
    async ({}, use, testInfo) => {
      // Playwright sets `duration` when the test's function ends, to the whole milliseconds of the test's own time. Its
      // value cannot say that the function has ended: zero before, it stays zero for a test whose own time took less than
      // a millisecond (a step-time.spec.ts test in WebKit). Its setting says it.
      let duration = testInfo.duration;
      let ended = false;
      Object.defineProperty(testInfo, 'duration', {
        configurable: true,
        enumerable: true,
        get: () => duration,
        set: (value: number) => {
          duration = value;
          ended = true;
        },
      });
      functionEnded.set(testInfo, () => ended);
      try {
        await use();
      } finally {
        functionEnded.delete(testInfo);
      }
    },
    { auto: true },
  ],
});

/** Per test: the limit that withStepTime last set, and how many times the test has set its limit itself since. */
const stepLimits = new WeakMap<TestInfo, { limit: number; settings: number }>();

/**
 * Whether the test's own time runs: its beforeEach hooks, its function, and the setup of its fixtures. Playwright's
 * `testInfo.timeout` reads the limit of that time, but `setTimeout` sets the limit of whatever runs: a beforeAll or
 * afterAll hook, the afterEach hooks and the fixtures' teardown (one limit, after the test), or a fixture with a limit
 * of its own. The `ownTime` fixture says when the test's function has ended.
 */
function inOwnTime(info: TestInfo): boolean {
  const ended = functionEnded.get(info);
  return ended !== undefined && !ended();
}

/**
 * Runs `step`, a wait inside the running test that bounds itself by `ms` and whose time follows the machine's load, with
 * `ms` added to the test's time limit while it runs; once it has ended, the part of `ms` that it did not use is taken
 * back. The step thus ends by its own bound, failing with its own name, and not by the test's limit; and the test's limit
 * grows by the time the step took, so that the rest of it stays for what the test does in its own time (the browsers it
 * starts, its pages), however many such steps it has. Each step adds its own time: a test that starts the application
 * three times gets three starts' time, and steps that run at once (Promise.all) each add theirs. A test without a limit
 * (0) keeps none.
 *
 * It runs in the test's own time alone (beforeEach, the test's function, a fixture's setup) and fails at once, before
 * the step, elsewhere: in a beforeAll or afterAll hook, an afterEach hook, a fixture's teardown, or a test's function
 * that goes on after the test has ended, where Playwright gives no way to read the limit that it would change. A limit
 * that the test sets itself while a step waits (test.setTimeout, buildHarness) stays as the test set it: the steps that
 * wait then take nothing back. Not told apart from the test's own time: the setup of a fixture with a time limit of its
 * own (the `ownTime` fixture says which).
 */
export async function withStepTime<T>(ms: number, step: () => Promise<T>): Promise<T> {
  const info = test.info();
  if (!inOwnTime(info)) {
    throw new Error(
      `withStepTime(${ms}) runs in the test's own time (beforeEach, the test's function, a fixture's setup): here (a beforeAll, afterAll ` +
        `or afterEach hook, a fixture's teardown, or the test's function after the test ended) Playwright gives no way to read the time ` +
        `limit that it would add the step's time to`,
    );
  }
  if (info.timeout === 0) return step();
  const ledger = stepLimits.get(info) ?? { limit: Number.NaN, settings: 0 };
  stepLimits.set(info, ledger);
  // A limit other than the one that the steps left is one that the test has set itself.
  const settingsSoFar = () => {
    if (info.timeout !== ledger.limit) ledger.settings += 1;
    return ledger.settings;
  };
  const settings = settingsSoFar();
  const start = performance.now();
  info.setTimeout(info.timeout + ms);
  ledger.limit = info.timeout;
  try {
    return await step();
  } finally {
    const unused = Math.floor(ms - (performance.now() - start));
    if (settingsSoFar() === settings && unused > 0 && inOwnTime(info)) {
      info.setTimeout(info.timeout - unused);
      ledger.limit = info.timeout;
    }
  }
}

/** A wake lock that the browser grants at once and that ends on release(), as WakeLockSentinel does. */
export function standInWakeLock(): void {
  type Sentinel = EventTarget & { released: boolean; readonly type: 'screen'; release(): Promise<void> };
  Object.defineProperty(navigator, 'wakeLock', {
    configurable: true,
    value: {
      request: async () => {
        const sentinel = Object.assign(new EventTarget(), { released: false, type: 'screen' as const }) as Sentinel;
        sentinel.release = async () => {
          if (sentinel.released) return;
          sentinel.released = true;
          sentinel.dispatchEvent(new Event('release'));
        };
        return sentinel;
      },
    },
  });
}
