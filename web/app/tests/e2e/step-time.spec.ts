// withStepTime (support/test.ts) on the real Playwright of each browser's run: the test's limit grows by the time that
// a step took, a limit that the test sets while a step waits stays as the test set it, and the helper fails at once,
// before its step, where Playwright gives no way to read the limit that it would change (a beforeAll hook, an afterEach
// hook, a fixture's teardown). Playwright's `testInfo.timeout` reads the test's own limit while `setTimeout` sets the
// limit of whatever runs: in an afterEach hook the helper had set "Test timeout of -29999ms" (line WUX,
// WUX-WMF-OPENAPP, review 2 of #2231). These fail where Playwright changes which limit each of them reaches, or when
// it sets `duration`. No browser starts.
import { expect } from '@playwright/test';
import { test as base, withStepTime } from './support/test';

const pause = (ms: number) => new Promise<void>((resolve) => setTimeout(resolve, ms));

/** The helper's refusal outside the test's own time. */
const REFUSED = /^withStepTime\(1000\) runs in the test's own time/;

/** What withStepTime did where it ran: 'ran', or its error. */
const outcome = (): Promise<string> =>
  withStepTime(1_000, async () => 'ran').catch((error: unknown) => (error instanceof Error ? error.message : String(error)));

const seen = { beforeAll: '', afterEach: '', teardown: '' };

const test = base.extend<{ tornDown: void }>({
  tornDown: async ({}, use) => {
    await use();
    seen.teardown = await outcome();
  },
});

test.describe('withStepTime', () => {
  // In order, in one worker: a test reads what the hooks and the teardown after the test before it saw.
  test.describe.configure({ mode: 'serial' });
  test.beforeAll(async () => {
    seen.beforeAll = await outcome();
  });
  test.afterEach(async () => {
    seen.afterEach = await outcome();
  });

  test('adds the time that a step took to the test’s limit, and takes back the rest', async () => {
    const limit = test.info().timeout;
    await withStepTime(60_000, async () => {
      expect(test.info().timeout).toBe(limit + 60_000);
      await pause(300);
    });
    const one = test.info().timeout - limit;
    expect(one).toBeGreaterThanOrEqual(290);
    expect(one).toBeLessThan(30_000);
    // Two steps at once each add theirs; a step that throws gives back the rest too.
    await Promise.all([withStepTime(60_000, () => pause(300)), withStepTime(60_000, () => pause(600))]);
    await expect(withStepTime(60_000, () => pause(200).then(() => Promise.reject(new Error('the step failed'))))).rejects.toThrow(
      'the step failed',
    );
    const all = test.info().timeout - limit;
    expect(all - one).toBeGreaterThanOrEqual(1_080);
    expect(all - one).toBeLessThan(30_000);
  });

  test('keeps a limit that the test sets while a step waits, and adds the next step’s time to it', async () => {
    // As buildHarness raises the limit to at least its build's time.
    await withStepTime(60_000, async () => {
      test.setTimeout(Math.max(test.info().timeout, 180_000));
      await pause(100);
    });
    expect(test.info().timeout).toBe(180_000);
    await withStepTime(60_000, () => pause(100));
    expect(test.info().timeout - 180_000).toBeGreaterThanOrEqual(90);
    expect(test.info().timeout - 180_000).toBeLessThan(30_000);
  });

  test('fails at once in a beforeAll hook and in the afterEach hooks', () => {
    expect(seen.beforeAll).toMatch(REFUSED);
    // The afterEach hooks after the test before this one.
    expect(seen.afterEach).toMatch(REFUSED);
  });

  test('a test whose fixture runs withStepTime in its teardown', async ({ tornDown }) => {
    expect(tornDown).toBeUndefined();
  });

  test('fails at once in a fixture’s teardown', () => {
    expect(seen.teardown).toMatch(REFUSED);
  });

  test('counts the test’s function as ended once Playwright sets its duration, to zero too', async () => {
    // Playwright sets zero for a test whose own time took less than a millisecond, as the second test above often does:
    // in WebKit the helper had then run in its fixture's teardown.
    test.info().duration = 0;
    expect(await outcome()).toMatch(REFUSED);
  });
});
