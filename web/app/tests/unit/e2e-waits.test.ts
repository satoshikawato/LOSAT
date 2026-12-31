// Two waits of the end-to-end tests go through one helper each, whose time limit allows for the work under load, and the
// waits of the helpers whose time follows the load add their time to the test's time limit.
//
// The end-to-end tests wait for the answer to a tool tab's check (the `data-state` of `wm-`, `ms-`, `mk-` or
// `bf-argv-validation`) through `checked` alone (tests/e2e/support/search.ts), whose time limit allows for the start
// of the Engine worker that the page's first check makes (ENGINE_CHECK_TIMEOUT). A spec that read the state with its
// own expect waited Playwright's 5 s, and failed under load in WebKit and Chromium while its check waited for the
// engine's two files to be fetched and compiled (line WW, WW4j). A spec does not keep the check in a name either: the
// state read through that name in a later statement is out of this test's sight.
//
// They wait for the storage's start after a page load (the `storage-status` read and its start-up cleanup ended) through
// `storageStarted` alone (tests/e2e/support/browser.ts), with the storage start's own time (STORAGE_START_TIMEOUT), which
// it adds to the test's time limit. Specs had waited for it in three other forms: the cleanup, or the status attached,
// within Playwright's 5 s (openApp, screens.spec.ts), which failed in Firefox under load, and the backend read within the
// test's limit alone (a helper of window-masker-taxid.spec.ts with 13 calls, and 17 reads in 6 specs; line WUX, WUX-WMF-OPENAPP,
// 2026-12-23). A later read of the status through a name (its backend, the sessions it removed) is out of this test's
// sight, as the reads of the specs that start the application first are.
//
// The waits of the helpers that every spec calls, whatever its limit, and whose time follows the machine's load, are
// bounded by the step's own time, which each adds to the test's time limit while it waits (`withStepTime`,
// tests/e2e/support/test.ts): the storage's start, every describe of the engine and every check of a tool tab's words
// (STORAGE_START_TIMEOUT, ENGINE_DESCRIBE_TIMEOUT, ENGINE_CHECK_TIMEOUT, 60 s each), an input source's read and its
// check (SOURCE_READ_TIMEOUT, 30 s), a tool tab's files read (TOOL_FILES_READ_TIMEOUT, 60 s), a download
// (DOWNLOAD_TIMEOUT, 60 s), a run's end (RUN_END_TIMEOUT, 120 s, or the bound that the test gives `waitStatus`) and the
// keeping of a release by the site's service worker, with what follows it (KEEP_MS, 90 s; tests/e2e/support/offline.ts).
// Without it, a test with Playwright's default 30 s (about a sixth of the tests that `playwright test --list` gives for
// Chromium) stopped at its own limit before the step's bound: the step never had its time, and the test failed by "Test
// timeout of 30000ms exceeded" instead of the step's name (line WUX, WUX-WMF-OPENAPP, 2026-12-23). A helper's wait whose
// bound is 30 s or more is one of these: support/ names no such bound outside them.
import { readdirSync, readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { describe, expect, it } from 'vitest';

const E2E = resolve(import.meta.dirname, '../e2e');
const HELPER = join(E2E, 'support/search.ts');
const STORAGE_HELPER = join(E2E, 'support/browser.ts');

/** A tool tab's check, by a literal prefix or by one that a template gives (not its refusal, `<prefix>-argv-validation-message`). */
const TOOL_CHECK = /(?:\b(?:wm|ms|mk|bf)|\$\{[^}]*\})-argv-validation(?![-\w])/;
/** A statement that reads a `data-state`. */
const READS_STATE = /\bdata-state\b/;
/** A statement that keeps a value in a name, which a later statement could read the state of. */
const KEEPS = /\b(?:const|let|var)\s+[\w$]+\s*=/;

function files(dir: string): string[] {
  return readdirSync(dir, { withFileTypes: true }).flatMap((entry) =>
    entry.isDirectory() ? files(join(dir, entry.name)) : entry.name.endsWith('.ts') ? [join(dir, entry.name)] : [],
  );
}

/** The statements of `text` that name `target` and that `waits` accepts, with their line numbers. */
function statements(text: string, target: RegExp, waits: (statement: string) => boolean): string[] {
  const found: string[] = [];
  let at = 0;
  for (const statement of text.split(';')) {
    const named = statement.search(target);
    if (named >= 0 && waits(statement)) {
      found.push(`${text.slice(0, at + named).split('\n').length}: ${statement.trim().replace(/\s+/g, ' ')}`);
    }
    at += statement.length + 1;
  }
  return found;
}

/**
 * The statements of `text` that read the state of a tool tab's check themselves, or keep the check in a name (whose
 * state the next statement could read out of this test's sight), with their line numbers.
 */
function ownWaits(text: string): string[] {
  return statements(text, TOOL_CHECK, (statement) => READS_STATE.test(statement) || KEEPS.test(statement));
}

/** The storage status, by its test id. */
const STORAGE_STATUS = /['"`]storage-status['"`]/;
/** A wait for the storage's start: the status attached, its backend read, or the state of its start-up cleanup. */
const START_WAIT = /\btoBeAttached\(|\bgetAttribute\(\s*['"`]data-backend['"`]|\bdata-cleanup\b/;

/** The bounds of the steps, which the waits add to the test's time limit (`withStepTime`). */
const STEP_BOUNDS = [
  'STORAGE_START_TIMEOUT',
  'ENGINE_DESCRIBE_TIMEOUT',
  'ENGINE_CHECK_TIMEOUT',
  'SOURCE_READ_TIMEOUT',
  'TOOL_FILES_READ_TIMEOUT',
  'DOWNLOAD_TIMEOUT',
  'SESSION_TIMEOUT',
  'RUN_END_TIMEOUT',
  'KEEP_MS',
];

/** Playwright's default time limit of a test, which about 100 of the e2e tests keep. */
const DEFAULT_TEST_TIMEOUT = 30_000;

/** The text of the function that a parameter at `at` belongs to: up to the first line that closes a block at the start. */
function functionFrom(text: string, at: number): string {
  const end = text.indexOf('\n}', at);
  return text.slice(at, end < 0 ? text.length : end);
}

/**
 * The statements of `text` that wait within a step's bound without adding that bound to the test's limit: an option
 * `timeout: <bound>` outside `withStepTime(<bound>`, and a parameter `timeout = <bound>` whose function does not wait
 * through `withStepTime(timeout`.
 */
function unaddedStepTimes(text: string): string[] {
  return STEP_BOUNDS.flatMap((bound) => [
    ...statements(text, new RegExp(`\\btimeout:\\s*${bound}\\b`), (statement) => !new RegExp(`\\bwithStepTime\\(\\s*${bound}\\b`).test(statement)),
    ...[...text.matchAll(new RegExp(`\\btimeout\\s*=\\s*${bound}\\b`, 'g'))]
      .filter((match) => !/\bwithStepTime\(\s*timeout\b/.test(functionFrom(text, match.index)))
      .map((match) => `${text.slice(0, match.index).split('\n').length}: ${match[0]}`),
  ]);
}

/** The bounds of STEP_BOUNDS that `text` adds to the test's limit, by name or through a parameter that defaults to it. */
function addedBounds(text: string): string[] {
  return STEP_BOUNDS.filter(
    (bound) =>
      new RegExp(`\\bwithStepTime\\(\\s*${bound}\\b`).test(text) ||
      [...text.matchAll(new RegExp(`\\btimeout\\s*=\\s*${bound}\\b`, 'g'))].some((match) =>
        /\bwithStepTime\(\s*timeout\b/.test(functionFrom(text, match.index)),
      ),
  );
}

/** A number of milliseconds as the source writes it (60_000). */
const millis = (literal: string): number => Number(literal.replace(/_/g, ''));

/** A bound of a wait: an option `timeout: <bound>`, or a name `timeout = <bound>` (a parameter's default, a constant). */
const BOUND = /\btimeout(?::|\s*=(?!=))\s*([\w$]+)/g;

/**
 * The statements of a helper's `text` that wait 30 s or more within a bound that is not a step's: a number, or a
 * constant of `constants` (name: milliseconds) outside STEP_BOUNDS.
 */
function longOwnBounds(text: string, constants: ReadonlyMap<string, number>): string[] {
  return statements(text, new RegExp(BOUND.source), (statement) =>
    [...statement.matchAll(BOUND)].some(([, bound = '']) => {
      const ms = /^\d[\d_]*$/.test(bound) ? millis(bound) : constants.get(bound);
      return ms !== undefined && ms >= DEFAULT_TEST_TIMEOUT && !STEP_BOUNDS.includes(bound);
    }),
  );
}

/** The constants of `texts` that hold a number of milliseconds (`const NAME = 60_000`). */
function millisecondConstants(texts: readonly string[]): Map<string, number> {
  return new Map(
    texts.flatMap((text) =>
      [...text.matchAll(/\bconst\s+([A-Z][A-Z0-9_]*)\s*=\s*(\d[\d_]*)\s*;/g)].map(([, name = '', ms = '']) => [name, millis(ms)] as const),
    ),
  );
}

/** The statements of `text` that wait for the storage's start themselves, with their line numbers. */
function ownStartWaits(text: string): string[] {
  return statements(text, STORAGE_STATUS, (statement) => START_WAIT.test(statement));
}

describe('the waits of the end-to-end tests for a tool tab’s check', () => {
  it('finds the forms that a spec could write', () => {
    const found = [
      "await expect(page.getByTestId('wm-argv-validation')).toHaveAttribute('data-state', 'ok');",
      "await expect(page.getByTestId('mk-argv-validation')).not.toHaveAttribute('data-state', 'checking');",
      "await expect(page.getByTestId('ms-argv-validation'))\n    .toHaveAttribute('data-state', state, { timeout: 30_000 });",
      "await expect(page.getByTestId(`${prefix}-argv-validation`)).toHaveAttribute('data-state', 'ok');",
      "await expect(page.locator('[data-testid=\"bf-argv-validation\"]')).toHaveAttribute('data-state', 'invalid');",
      "const state = await page.getByTestId('wm-argv-validation').getAttribute('data-state');",
      // The check kept in a name, whose state the next statement reads.
      "const check = page.getByTestId('mk-argv-validation');\nawait expect(check).toHaveAttribute('data-state', 'ok');",
    ];
    for (const text of found) expect(ownWaits(text), text).toHaveLength(1);
    const kept = [
      // The search form's check is the Data worker's, which the describe already started.
      "await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');",
      // The text of an answer, read after `checked`.
      "await expect(page.getByTestId('wm-argv-validation')).toHaveText(refused);\nawait expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');",
      "await checked(page, 'wm-panel', 'ok');",
      // A name kept for something else, then the text of an answer.
      "const refused = 'Error: x';\nawait expect(page.getByTestId('wm-argv-validation')).toHaveText(refused);",
      // The refusal's own element (the id that a refused option's `aria-describedby` names).
      "const refusal = page.locator('#wm-argv-validation-message');",
      "for (const run of [2, 3]) {\n  await checked(page, 'wm-panel');\n  await expect(page.getByTestId('wm-argv-validation')).toHaveText('');\n}",
    ];
    for (const text of kept) expect(ownWaits(text), text).toEqual([]);
  });

  it('go through `checked` in every spec', () => {
    const all = files(E2E);
    expect(all.length).toBeGreaterThan(40);
    const own = all
      .filter((file) => file !== HELPER)
      .flatMap((file) => ownWaits(readFileSync(file, 'utf8')).map((wait) => `${file.slice(E2E.length + 1)}:${wait}`));
    expect(own).toEqual([]);
  });
});

describe('the waits of the end-to-end tests for the storage’s start', () => {
  it('finds the forms that a spec could write', () => {
    const found = [
      "await expect(page.getByTestId('storage-status')).toHaveAttribute('data-cleanup', 'done');",
      "await expect(page.getByTestId('storage-status')).toBeAttached();",
      "const backend = await page.getByTestId('storage-status').getAttribute('data-backend');",
      "test.skip((await a.getByTestId(\"storage-status\").getAttribute(\"data-backend\")) !== 'opfs', 'nothing is saved');",
      "await expect(page.locator('[data-testid=\"storage-status\"]')).not.toHaveAttribute('data-cleanup', 'pending');",
      "return page\n    .getByTestId('storage-status')\n    .getAttribute('data-backend');",
    ];
    for (const text of found) expect(ownStartWaits(text), text).toHaveLength(1);
    const kept = [
      'const backend = await storageStarted(page);',
      'await appStarted(page);',
      // Reads of a status that has started (after openApp or storageStarted).
      "await expect(page.getByTestId('storage-status')).toHaveAttribute('data-backend', 'opfs');",
      "await expect(next.getByTestId('storage-status')).toHaveAttribute('data-removed-sessions', '1');",
      "tabs.map((tab) => tab.getByTestId('storage-status').getAttribute('data-removed-sessions'))",
      // A page whose storage is held closed has no status yet.
      "await expect(page.getByTestId('storage-status')).toHaveCount(0);",
      // Another element's attachment.
      "const status = page.getByTestId('storage-status');\nawait expect(page.getByTestId('tab-search')).toBeAttached();",
    ];
    for (const text of kept) expect(ownStartWaits(text), text).toEqual([]);
  });

  it('go through `storageStarted` in every spec', () => {
    const own = files(E2E)
      .filter((file) => file !== STORAGE_HELPER)
      .flatMap((file) => ownStartWaits(readFileSync(file, 'utf8')).map((wait) => `${file.slice(E2E.length + 1)}:${wait}`));
    expect(own).toEqual([]);
  });
});

describe('the waits for the steps', () => {
  it('finds the forms that a helper could write', () => {
    const found = [
      "await expect(status).toHaveAttribute('data-cleanup', 'done', { timeout: STORAGE_START_TIMEOUT });",
      "await expect(page.getByTestId(panel)).toHaveAttribute('data-describe', /^(ready|failed)$/, {\n  timeout: ENGINE_DESCRIBE_TIMEOUT,\n});",
      "await expect(check).toHaveAttribute('data-state', state, { timeout: ENGINE_CHECK_TIMEOUT });",
      // The time of another step added.
      "await withStepTime(STORAGE_START_TIMEOUT, () => expect(check).toHaveAttribute('data-state', 'ok', { timeout: ENGINE_CHECK_TIMEOUT }));",
      "await expect(source).toHaveAttribute('data-status', /ready|failed/, { timeout: SOURCE_READ_TIMEOUT });",
      // A bound given as a parameter, waited on without adding it.
      "export async function waitStatus(page: Page, run: number, timeout = RUN_END_TIMEOUT): Promise<void> {\n  await expect(option).toHaveAttribute('data-status', /^(completed|failed)$/, { timeout });\n}",
    ];
    for (const text of found) expect(unaddedStepTimes(text), text).toHaveLength(1);
    const kept = [
      "await withStepTime(STORAGE_START_TIMEOUT, () =>\n  expect(status).toHaveAttribute('data-cleanup', /^(?:done|unavailable)$/, {\n    timeout: STORAGE_START_TIMEOUT,\n  }),\n);",
      "await withStepTime(ENGINE_CHECK_TIMEOUT, () => expect(check).toHaveAttribute('data-state', state, { timeout: ENGINE_CHECK_TIMEOUT }));",
      'export const ENGINE_DESCRIBE_TIMEOUT = 60_000;',
      "export async function waitStatus(page: Page, run: number, timeout = RUN_END_TIMEOUT): Promise<void> {\n  await withStepTime(timeout, async () => {\n    await expect(option).toHaveAttribute('data-status', /^(completed|failed)$/, { timeout });\n  });\n}",
      "await expect(page.getByTestId('search-panel')).toHaveAttribute('data-describe', 'ready', { timeout: 30_000 });",
    ];
    for (const text of kept) expect(unaddedStepTimes(text), text).toEqual([]);
  });

  it('finds a helper’s long wait outside the steps', () => {
    const constants = new Map([
      ['SAVE_MS', 60_000],
      ['FIRST_WAIT_MS', 15_000],
    ]);
    const found = [
      "await expect(items).toHaveCount(0, { timeout: 60_000 });",
      "await expect(source).toHaveAttribute('data-status', /ready|failed/, { timeout: 30_000 });",
      "const [file] = await Promise.all([page.waitForEvent('download', { timeout: SAVE_MS }), button.click()]);",
      "export async function ended(page: Page, timeout = 120_000): Promise<void> {\n  await expect(page.getByTestId('run-1-option')).toHaveAttribute('data-status', 'completed', { timeout });\n}",
    ];
    for (const text of found) expect(longOwnBounds(text, constants), text).toHaveLength(1);
    const kept = [
      "await expect(items).toHaveCount(0, { timeout: 10_000 });",
      'await go({ timeout: FIRST_WAIT_MS });',
      "await withStepTime(DOWNLOAD_TIMEOUT, () => page.waitForEvent('download', { timeout: DOWNLOAD_TIMEOUT }));",
      'test.setTimeout(120_000);',
      'if (info.timeout === 0) return step();',
      "export async function waitStatus(page: Page, run: number, timeout = RUN_END_TIMEOUT): Promise<void> {",
    ];
    for (const text of kept) expect(longOwnBounds(text, constants), text).toEqual([]);
  });

  it('wait 30 s or more in a helper only within a step’s bound', () => {
    const support = files(join(E2E, 'support'));
    const constants = millisecondConstants(files(E2E).map((file) => readFileSync(file, 'utf8')));
    const own = support.flatMap((file) =>
      longOwnBounds(readFileSync(file, 'utf8'), constants).map((wait) => `${file.slice(E2E.length + 1)}:${wait}`),
    );
    expect(own).toEqual([]);
  });

  it('add the step’s time to the test’s limit in every e2e file', () => {
    const all = files(E2E);
    const own = all.flatMap((file) =>
      unaddedStepTimes(readFileSync(file, 'utf8')).map((wait) => `${file.slice(E2E.length + 1)}:${wait}`),
    );
    expect(own).toEqual([]);
    // Each bound is still waited on (a rename would leave this test nothing to hold).
    const added = new Set(all.flatMap((file) => addedBounds(readFileSync(file, 'utf8'))));
    expect(STEP_BOUNDS.filter((bound) => !added.has(bound))).toEqual([]);
  });
});
