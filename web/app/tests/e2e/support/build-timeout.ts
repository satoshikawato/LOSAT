// How long a Vite build of the E2E run may take: the application build that `webServer` runs before the tests
// (playwright.config.ts, `webServer.timeout`), and at least the hook or test that builds the harness (`buildHarness`,
// support/browser.ts). Both are this process's CPU work (Vite bundles the page and reads and hashes both engine
// modules), so their time follows the machine's load; Playwright gives a `beforeAll` hook the project's 30 s whatever
// the file's `test.setTimeout` says, and makeblastdb.spec.ts's hook ran out of it in Firefox at a local load average of
// 39-52 (line WW, WW4g's gate) and passed on rerun.
export const BUILD_TIMEOUT = 180_000;
