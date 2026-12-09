// The `stalledTest` fixture of support/test.ts (browser-threads.ts's watchStalledTest) on the real Playwright of each
// browser. The unit tests (tests/unit/browser-threads.test.ts) reach watchStalledTest with a fake
// Playwright only. These fail where Playwright renames, or no longer calls, the hook before a context closes that the
// fixture reads by its name (Playwright's instrumentation answers every `run*` name with a function, so no check at
// setup can see it), and where a test of support/test.ts or of support/profile.ts runs without the fixture.
import { expect } from '@playwright/test';
import { watchedTest, watchStalledTest } from './support/browser-threads';
import { test as profileTest } from './support/profile';
import { test } from './support/test';

test('a test that runs out of its time names its page that does not answer and its main thread, read before the context closes', async ({
  playwright,
  browser,
}) => {
  const info: { status: 'passed' | 'timedOut'; expectedStatus: 'passed' } = { status: 'passed', expectedStatus: 'passed' };
  const error = await watchStalledTest(
    playwright,
    async () => {
      const context = await browser.newContext();
      const page = await context.newPage();
      await page.setContent('<p>busy</p>');
      // The page's main thread works for 5 s, longer than the reads below: no call reaches the page meanwhile. Not for
      // ever: this test passes, and its worker's later tests must not share the CPU with a page that never stops.
      // The context closes only once the page says on its console that its loop starts. Playwright holds the loop's
      // call until the page answers the trace's snapshot taken before that call (it stops waiting after 3 s), but sends
      // the reads' call at once (the test runner stops the trace as the context closes): a page that answers the
      // snapshot late gets the reads' call first. In WebKit on CI (Web run 48077223343, 2026-12-08) the page answered
      // the reads' call in 8 ms, and its loop ran after.
      const looping = page.waitForEvent('console', { predicate: (message) => message.text() === 'busy' });
      void page
        .evaluate(() => {
          console.log('busy');
          const end = Date.now() + 5_000;
          while (Date.now() < end) {
            // busy
          }
        })
        .catch(() => undefined);
      await looping;
      info.status = 'timedOut';
      // As the `context` fixture closes its context after a test that ran out of its time.
      await context.close();
    },
    info,
    500,
  ).then(
    () => undefined,
    (thrown: unknown) => thrown,
  );
  expect(error).toBeInstanceOf(Error);
  const message = (error as Error).message;
  expect(message).toMatch(
    /^The test ran out of its time\. The test's (?:page \d+ of \d+ answered a call in \d+ ms; )*page \d+ of \d+ did not answer a call in 0\.5 s/,
  );
  // The threads are read from /proc (Linux): Chromium's renderer, Firefox's content process, WebKit's web process.
  if (process.platform === 'linux') {
    expect(message).toMatch(
      /\nThe browser's \d+ threads over 0\.5 s used \d+\.\d\d CPUs\. Main thread of each process: [^\n]*(?:renderer|Web Content|Isolated Web Co|WPEWebProcess) \(pid \d+\) \d+\.\d\d \(R/,
    );
  }
});

test('a test of support/test.ts has the stalledTest fixture', async () => {
  expect(watchedTest() === test.info(), 'watchStalledTest watches this test').toBe(true);
});

profileTest('a test of support/profile.ts has the stalledTest fixture', async () => {
  expect(watchedTest() === profileTest.info(), 'watchStalledTest watches this test').toBe(true);
});
