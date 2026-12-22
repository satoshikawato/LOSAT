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
import { test as base } from '@playwright/test';
import { RENAMED_NAMES_FILE, renameUnuploadable } from './artifact-names';
import { watchStalledTest } from './browser-threads';

export const test = base.extend<{ stalledTest: void; uploadableOutputs: void }>({
  context: async ({ context, browserName }, use) => {
    if (browserName === 'webkit') await context.addInitScript(standInWakeLock);
    await use(context);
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
});

/**
 * Adds `ms` to the time limit of the running test, for a step inside it that bounds its own wait by `ms` and whose time
 * follows the machine's load. The step then ends by its own bound, failing with its own name, and not by the test's
 * limit, which stays for what the test does in its own time (the browsers it starts, its pages, its searches). Each call
 * adds its step's time: a test that starts the application three times gets three starts' time. A test without a limit
 * (0) keeps none.
 */
export function addStepTime(ms: number): void {
  const limit = test.info().timeout;
  if (limit !== 0) test.setTimeout(limit + ms);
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
