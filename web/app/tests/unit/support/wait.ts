// The unit tests' two waits, kept here once (LOSAT/tests/check_owner_sites.py, family web-wait, counts the copies kept
// elsewhere). `settle` lets what is already queued run: promise reactions and a test double's releases, one macrotask.
// `until` is for a state the code under test reaches without anything a test can subscribe to: it polls the
// condition, and the test fails when it still does not hold after the last poll. Wait for a state where the code
// offers one (`runEnd` in run-end.ts); neither of these is a fixed sleep that hopes the work is done.
import { expect } from 'vitest';

/** Resolves after one macrotask (`setTimeout(resolve, 0)`), when the reactions queued before the call have run. */
export function settle(): Promise<void> {
  return new Promise<void>((resolve) => setTimeout(resolve, 0));
}

/** Waits until `condition` holds, checking it up to `tries` times `ms` ms apart; fails the test if it never does. */
export async function until(condition: () => boolean, tries = 1000, ms = 1): Promise<void> {
  for (let i = 0; i < tries && !condition(); i++) await new Promise((resolve) => setTimeout(resolve, ms));
  expect(condition()).toBe(true);
}
