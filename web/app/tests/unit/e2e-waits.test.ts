// Two waits of the end-to-end tests go through one helper each, whose time limit allows for the work under load.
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
