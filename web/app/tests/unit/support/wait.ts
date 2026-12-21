// The unit tests' waits, kept here once (LOSAT/tests/check_owner_sites.py, family web-wait, counts the copies kept
// elsewhere). `settle` lets what is already queued run: promise reactions and a test double's releases, one macrotask.
// `until` is for a state the code under test reaches without anything a test can subscribe to: it polls the
// condition, and the test fails when it still does not hold after the last poll. Wait for a state where the code
// offers one (`runEnd` in run-end.ts); neither of these is a fixed sleep that hopes the work is done.
import { expect } from 'vitest';

/** Resolves after one macrotask (`setTimeout(resolve, 0)`), when the reactions queued before the call have run. */
export function settle(): Promise<void> {
  return new Promise<void>((resolve) => setTimeout(resolve, 0));
}

/**
 * A check of whether `promise` has settled: each call lets what is already queued run (`settle`) and then tells. For a
 * test that shows an operation still waiting for something it holds back, then going on once that is let go.
 */
export function hasSettled(promise: Promise<unknown>): () => Promise<boolean> {
  let done = false;
  promise.then(
    () => (done = true),
    () => (done = true),
  );
  return async () => {
    await settle();
    return done;
  };
}

/** Waits until `condition` holds, checking it up to `tries` times `ms` ms apart; fails the test if it never does. */
export async function until(condition: () => boolean, tries = 1000, ms = 1): Promise<void> {
  for (let i = 0; i < tries && !condition(); i++) await new Promise((resolve) => setTimeout(resolve, ms));
  expect(condition()).toBe(true);
}
