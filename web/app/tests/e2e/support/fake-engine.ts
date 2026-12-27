// The tests of the build without the engine alone. The browser-engine jobs of web.yml run every E2E test but these
// on the build with the engine, which the site ships; the app jobs run these on the FakeEngine build
// (`--grep @fake-engine`; Owner, 2026-12-27). The tag is the only mark of such a test, so each test runs in one of the
// two: `test.skip` under a condition that the build has the engine would run it in neither (eslint.config.js refuses it).
import type { TestDetails } from '@playwright/test';

const FAKE_ENGINE_TAG = '@fake-engine';

/** What playwright.config.ts leaves out of a run on the build with the engine. */
export const FAKE_ENGINE_TESTS = new RegExp(`${FAKE_ENGINE_TAG}\\b`);

/** The details of a test (or describe) that needs the FakeEngine, with the reason. */
export function fakeEngineOnly(reason: string): TestDetails {
  return { tag: FAKE_ENGINE_TAG, annotation: { type: 'FakeEngine only', description: reason } };
}
