// The processors that a page reports, from which LOSAT Web chooses the threads of Auto and of the self-test
// (web/packages/losat/src/infra/engine-worker/policy.ts, chooseThreads: half of them). A test that counts on them sets
// them, so that it does the same on every machine: GitHub's macOS runner has 3 processors, its Linux runner 4.
import type { Page } from '@playwright/test';

/** From its next opening on, `page` reports `processors` logical processors. Once per page: which of two would hold is not defined. */
export async function reportProcessors(page: Page, processors: number): Promise<void> {
  await page.addInitScript((n) => Object.defineProperty(Navigator.prototype, 'hardwareConcurrency', { get: () => n }), processors);
}
