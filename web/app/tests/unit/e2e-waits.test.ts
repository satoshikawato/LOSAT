// The end-to-end tests wait for the answer to a tool tab's check (the `data-state` of `wm-`, `ms-`, `mk-` or
// `bf-argv-validation`) through `checked` alone (tests/e2e/support/search.ts), whose time limit allows for the start
// of the Engine worker that the page's first check makes (ENGINE_CHECK_TIMEOUT). A spec that read the state with its
// own expect waited Playwright's 5 s, and failed under load in WebKit and Chromium while its check waited for the
// engine's two files to be fetched and compiled (line WW, WW4j). A spec does not keep the check in a name either: the
// state read through that name in a later statement is out of this test's sight.
import { readdirSync, readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { describe, expect, it } from 'vitest';

const E2E = resolve(import.meta.dirname, '../e2e');
const HELPER = join(E2E, 'support/search.ts');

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

/**
 * The statements of `text` that read the state of a tool tab's check themselves, or keep the check in a name (whose
 * state the next statement could read out of this test's sight), with their line numbers.
 */
function ownWaits(text: string): string[] {
  const found: string[] = [];
  let at = 0;
  for (const statement of text.split(';')) {
    const check = statement.search(TOOL_CHECK);
    if (check >= 0 && (READS_STATE.test(statement) || KEEPS.test(statement))) {
      found.push(`${text.slice(0, at + check).split('\n').length}: ${statement.trim().replace(/\s+/g, ' ')}`);
    }
    at += statement.length + 1;
  }
  return found;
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
