// What support/page-errors.ts takes for an exception of the page; page-errors.spec.ts runs it in each browser.
import type { BrowserContext } from '@playwright/test';
import { expect, test } from 'vitest';
import { watchPageErrors } from '../e2e/support/page-errors';

/** What is said of the uncaught errors `errors`, as Playwright gives them. */
function said(...errors: ReadonlyArray<{ name: string; message: string }>): Promise<string | undefined> {
  let uncaught: ((webError: { error: () => unknown }) => void) | undefined;
  const context = { on: (event: string, listener: typeof uncaught) => void (event === 'weberror' && (uncaught = listener)) };
  const pageErrors = watchPageErrors(context as unknown as BrowserContext);
  for (const error of errors) uncaught!({ error: () => error });
  return pageErrors();
}

test("WebKit's own notices are no exceptions", async () => {
  const notices = [
    { name: '', message: 'ResizeObserver loop completed with undelivered notifications.' },
    { name: 'Fetch API cannot load http', message: '/localhost:4173/release.json due to access control checks.' },
    { name: 'XMLHttpRequest cannot load http', message: '/localhost:4173/release.json due to access control checks.' },
    { name: 'Cannot load http', message: '/localhost:4173/assets/engine-worker.js due to access control checks.' },
    { name: 'FetchEvent.respondWith received an error', message: 'Load failed' },
    { name: '', message: 'Connection terminated unexpectedly' },
  ];
  expect(await said(...notices)).toBeUndefined();
  expect(await said(...notices, { name: 'TypeError', message: 'Load failed' })).toMatch(/threw 1 exception that .*\nTypeError: Load failed$/s);
  expect(await said({ name: '', message: 'Connection terminated unexpectedly while saving' })).toMatch(/unexpectedly while saving$/);
  expect(await said({ name: 'Error', message: 'Connection terminated unexpectedly' })).toMatch(/\nError: Connection terminated unexpectedly$/);
  const uncaught = { name: 'Unhandled Promise Rejection', message: 'TypeError: FetchEvent.respondWith received an error: Load failed' };
  expect(await said(...notices, uncaught)).toMatch(/threw 1 exception that .*\nUnhandled Promise Rejection: TypeError: /s);
});

test('a thrown value that is no Error is said as it is', async () => {
  expect(await said({ name: '', message: 'abc' })).toMatch(/\nabc$/);
});
