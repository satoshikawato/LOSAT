// Helpers of the E2E tests that search through the real application (S12, S13): inputs
// pasted or opened as files, the program, the runs, and the stored outputs of a run as the
// results screen's Outputs view shows them.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Locator, type Page } from '@playwright/test';
import { describeBrowserThreads } from './browser-threads';
import { REPOSITORY } from './harness-server';
import { navigate } from './navigate';
import { withStepTime } from './test';
import { parseShellWords } from '../walk/model';

export type Role = 'query' | 'subject';

/** A FASTA file of LOSAT/tests/fasta. */
export const fasta = (path: string): Buffer => readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta', path));

/** The panels whose `data-describe` tells whether the engine answered their describe: the search form and the tool tabs. */
export type DescribedPanel = 'search-panel' | 'wm-panel' | 'ms-panel' | 'mk-panel' | 'bf-panel';

/**
 * How long a test waits for the engine to answer a panel's describe (`described`). In a build with the engine, the first
 * describe of a page starts it: the Data worker fetches and compiles its serial reactor (without waiting for the session's
 * storage since line WUX's fix of 2026-12-06). A build without it (the e2e tests' default; CI runs them with the engine
 * too) answers from the FakeEngine on the page's thread, and starts nothing in the Data worker: there `described` says
 * nothing of the Data worker. Its time follows the machine's load: 30 s ran out for the search form under a local load
 * average of 36-97 (masking-tool.spec.ts, WW4c R1 Firefox and WW4c final WebKit) where the same test passed alone, and the
 * tool tabs had waited 60 s. `described` adds it to the test's time limit while it waits (withStepTime), for every
 * describe: after the page opens, after each change of the program or task (`program`), and in each tool tab. Each one
 * waits for the engine, whose time follows the load, and not for the test's own work. In a test with Playwright's
 * default 30 s (about a sixth of the tests that `playwright test --list` gives for Chromium keep it) the test's limit had
 * come first, and the describe never had this time (line WUX, WUX-WMF-OPENAPP, 2026-12-23).
 */
export const ENGINE_DESCRIBE_TIMEOUT = 60_000;

/**
 * Waits until the engine has answered the describe of `panel` (the search form's program, or a tool tab's `-xmlhelp`):
 * `answered` accepts either answer, `ready` or `failed` waits for that one. The one wait for the engine's describe in the
 * e2e tests (`ENGINE_DESCRIBE_TIMEOUT`, which the wait adds to the test's time limit). The search form's describe comes after the page opens (with the engine, once the
 * Data worker has loaded its serial reactor) or the mode changes, and its help and task
 * move every control below "Task Selection" down. A click on such a control while it moves is lost: Firefox and WebKit
 * press and release some 20-300 ms apart, Playwright checks the target at the press only, and the release lands on the
 * panel (WF1, losat-baselines/web-flaky-20261016).
 */
export async function described(
  page: Page,
  panel: DescribedPanel = 'search-panel',
  answer: 'answered' | 'ready' | 'failed' = 'answered',
): Promise<void> {
  await withStepTime(ENGINE_DESCRIBE_TIMEOUT, () =>
    expect(page.getByTestId(panel)).toHaveAttribute('data-describe', answer === 'answered' ? /^(ready|failed)$/ : answer, {
      timeout: ENGINE_DESCRIBE_TIMEOUT,
    }),
  );
}

/** The tool tabs, whose words the engine checks (`ToolEngine.validateTool`) and shows in `<prefix>-argv-validation`. */
export type CheckedPanel = Exclude<DescribedPanel, 'search-panel'>;

/** The states of a tool tab's check (`data-state` of `<prefix>-argv-validation`) that end it. */
export type CheckAnswer = 'idle' | 'ok' | 'invalid' | 'unavailable';

/**
 * How long a test waits for the answer to a tool tab's check (`checked`). The check runs on the Engine worker, not on
 * the Data worker that answers the describe: the first check of a page starts that worker (the engine's two files
 * fetched, their SHA-256 checked and both compiled, then the worker and its serial instance started), and every check
 * takes its turn there after the run in progress. Playwright's 5 s ran out before the first check reached the worker
 * under a local load average of 60-97: in WebKit the two files took 3.0 s to arrive and the worker was created 5.0 s
 * after the check was asked (line WW, WW4j: seqdb-names.spec.ts in WebKit, window-masker-tool.spec.ts in Chromium).
 * `checked` adds it to the test's time limit while it waits (withStepTime), for every check of a tool tab's words and not
 * only the first, as `described` does ENGINE_DESCRIBE_TIMEOUT: each waits for its turn on the Engine worker.
 */
export const ENGINE_CHECK_TIMEOUT = 60_000;

/**
 * Waits until the engine has answered the check of the words of a tool tab (`wm-panel`: WindowMasker, `ms-panel`:
 * Masking, `mk-panel`: makeblastdb, `bf-panel`: Format Archive): `answered` accepts any answer (no longer `checking`),
 * the others wait for that one. The one wait for a tool tab's check in the e2e tests (`ENGINE_CHECK_TIMEOUT`, which the
 * wait adds to the test's time limit; tests/unit/e2e-waits.test.ts holds the specs to it). A check asked within the last 150 ms (the draft's debounce) has
 * not started yet: until it does, the state is the answer to the words before (`idle` before the tab's first check),
 * which `answered` accepts. `checking`: until the engine has the check, which a file that does not answer keeps there.
 */
export async function checked(page: Page, panel: CheckedPanel, answer: CheckAnswer | 'answered' | 'checking' = 'answered'): Promise<void> {
  const check = page.getByTestId(`${panel.slice(0, -'-panel'.length)}-argv-validation`);
  const state = answer === 'answered' ? /^(idle|ok|invalid|unavailable)$/ : answer;
  await withStepTime(ENGINE_CHECK_TIMEOUT, () => expect(check).toHaveAttribute('data-state', state, { timeout: ENGINE_CHECK_TIMEOUT }));
}

/** Opens the application at its search form, once the form no longer moves (`described`). */
export async function openSearch(page: Page, waitUntil?: 'load' | 'domcontentloaded'): Promise<void> {
  await navigate(page, '/', waitUntil);
  await described(page);
}

export type ToolTabName = 'windowmasker' | 'masking' | 'makeblastdb' | 'blast-formatter';
export type ToolTabId = `tab-${ToolTabName}`;

/** Opens the top-level Tools tab and chooses one of its tool sub-tabs. */
export async function openToolTab(page: Page, tab: ToolTabName | ToolTabId): Promise<void> {
  const testid = tab.startsWith('tab-') ? tab : `tab-${tab}`;
  await page.getByTestId('tab-tools').click();
  await page.getByTestId(testid).click();
  await expect(page.getByTestId(testid)).toHaveAttribute('aria-selected', 'true');
}

/** Shows Hits and brings the Dot Plot section into view so its canvas mounts. */
export async function showDotPlot(page: Page): Promise<void> {
  await page.getByTestId('results-view-hits').click();
  const section = page.getByTestId('results-dotplot');
  await section.scrollIntoViewIfNeeded();
  await expect(section.getByTestId('dotplot-canvas')).toBeVisible();
}

/**
 * How long a test waits for an input source to be read, and then for the engine's check of it (`settled`), each. Both
 * add it to the test's time limit while they wait (withStepTime): a helper's wait of 30 s or more (Playwright's default
 * test limit) goes through withStepTime (tests/unit/e2e-waits.test.ts), since the specs of every limit call it.
 */
export const SOURCE_READ_TIMEOUT = 30_000;

/**
 * Waits until no query or subject source is being read. The card of a source grows when its records are read, and moves the
 * form below it; a press whose release comes after the move is no click (WebKit and Firefox release later than they press,
 * and Playwright checks the target at the press only). Tests that waited for one of their two sources alone lost their press
 * so in WebKit: "Run LOSAT" (small-examples.spec.ts) and "Algorithm parameters" (offline.spec.ts), 2026-12-30.
 */
async function sourcesRead(page: Page): Promise<void> {
  const reading = (role: Role) => `[data-testid^="${role}-source-"][data-status="indexing"]`;
  await withStepTime(SOURCE_READ_TIMEOUT, () =>
    expect(page.locator(`${reading('query')}, ${reading('subject')}`)).toHaveCount(0, { timeout: SOURCE_READ_TIMEOUT }),
  );
}

/** Waits until input source `index` of a role is read, and its engine check (if any) has answered. */
export async function settled(page: Page, role: Role, index = 0): Promise<void> {
  const source = page.getByTestId(`${role}-source-${index}`);
  await withStepTime(SOURCE_READ_TIMEOUT, () => expect(source).toHaveAttribute('data-status', /ready|failed/, { timeout: SOURCE_READ_TIMEOUT }));
  if ((await source.getAttribute('data-status')) === 'ready') {
    await withStepTime(SOURCE_READ_TIMEOUT, () =>
      expect(page.getByTestId(`${role}-source-${index}-check`)).not.toHaveAttribute('data-check', 'pending', {
        timeout: SOURCE_READ_TIMEOUT,
      }),
    );
  }
  // The other sources too: what the test presses next stands still.
  await sourcesRead(page);
}

export async function paste(page: Page, role: Role, text: string): Promise<void> {
  await page.getByTestId(`${role}-input`).fill(text);
  await settled(page, role);
}

export async function openFiles(
  page: Page,
  role: Role,
  files: ReadonlyArray<{ name: string; text: string | Buffer }>,
): Promise<void> {
  const before = await page.locator(`[data-testid^="${role}-source-"][data-status]`).count();
  await page.getByTestId(`${role}-files`).setInputFiles(
    files.map((file) => ({ name: file.name, mimeType: 'text/plain', buffer: Buffer.from(file.text) })),
  );
  for (let i = 0; i < files.length; i++) await settled(page, role, before + i);
}

/**
 * How long a test waits for the FASTA files opened in a tool tab to be read (`openToolFasta`), which it adds to the test's
 * time limit while it waits (withStepTime), as `settled` does SOURCE_READ_TIMEOUT.
 */
export const TOOL_FILES_READ_TIMEOUT = 60_000;

/**
 * Opens FASTA files in WindowMasker (`wm`) or Masking (`ms`), and waits until all of the form are read: until then Run LOSAT
 * can start no run and say "Wait until the opened files finish reading." (application/fasta-tool-draft.ts, `runInputs`).
 */
export async function openToolFasta(page: Page, prefix: 'wm' | 'ms', files: Parameters<Locator['setInputFiles']>[0]): Promise<void> {
  await page.getByTestId(`${prefix}-fasta-files`).setInputFiles(files);
  const items = page.getByTestId(`${prefix}-fasta-list`).locator('[data-status]');
  await expect(items).not.toHaveCount(0);
  await withStepTime(TOOL_FILES_READ_TIMEOUT, () =>
    expect(items.and(page.locator(':not([data-status="ready"])'))).toHaveCount(0, { timeout: TOOL_FILES_READ_TIMEOUT }),
  );
}

/** Opens the record list of a source (it starts closed). */
export async function showRecords(page: Page, role: Role, index = 0): Promise<void> {
  await page
    .getByTestId(`${role}-source-${index}`)
    .locator('details.records')
    .evaluate((details) => ((details as HTMLDetailsElement).open = true));
}

/** Chooses a program, and waits for its describe (`described`). */
export async function program(page: Page, id: string): Promise<void> {
  if (id === 'psiblast') {
    await page.getByTestId('program-blastp').check();
    await described(page);
    await page.getByTestId('param-task-psiblast').check();
    await described(page);
    return;
  }
  await page.getByTestId(`program-${id}`).check();
  await described(page);
}

/** Opens "Algorithm parameters" (W4b: it starts closed), where most options are set. */
export async function openParameters(page: Page): Promise<void> {
  await sourcesRead(page);
  const toggle = page.getByTestId('algorithm-parameters-toggle');
  if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
  await expect(page.getByTestId('parameter-form')).toBeVisible();
}

/** Chooses a task in "Task Selection" (W4b: radio buttons). */
export async function task(page: Page, value: string): Promise<void> {
  await page.getByTestId(`param-task-${value}`).check();
}

/** Presses "Run LOSAT", once the form stands still (`sourcesRead`). */
export async function submit(page: Page): Promise<void> {
  await sourcesRead(page);
  await expect(page.getByTestId('argv-validation')).not.toHaveAttribute('data-state', 'checking');
  await page.getByTestId('run-losat').click();
}

/**
 * How long a test waits for a run to end by default (`waitStatus`; a test with longer runs gives its own). The wait adds
 * it to the test's time limit while it waits (withStepTime): with Playwright's default 30 s, the tests that wait for a run
 * (smoke.spec.ts, unavailable.spec.ts and psiblast-ui.spec.ts among them) stopped at their own limit first, with "Test
 * timeout of 30000ms exceeded" in place of the run's number and the browser's threads (line WUX, WUX-WMF-OPENAPP,
 * 2026-12-23).
 */
export const RUN_END_TIMEOUT = 120_000;

/** Waits until run `run` ends, and fails with its error if it ends otherwise than `status`. */
export async function waitStatus(
  page: Page,
  run: number,
  status: 'completed' | 'cancelled' | 'failed',
  timeout = RUN_END_TIMEOUT,
): Promise<void> {
  const option = page.getByTestId(`run-${run}-option`);
  await withStepTime(timeout, async () => {
    try {
      await expect(option).toHaveAttribute('data-status', /^(completed|cancelled|failed)$/, { timeout });
    } catch (error) {
      // A run that did not end: whether the browser's threads run (a slow search) or wait, and where (browser-threads.ts).
      const threads = await describeBrowserThreads();
      if (threads === undefined || !(error instanceof Error)) throw error;
      error.message = `${error.message}\n\n${threads}`;
      throw error;
    }
  });
  const actual = await option.getAttribute('data-status');
  if (actual !== status) {
    const error = await runMessage(page, run);
    throw new Error(`run ${run} ended ${actual}, not ${status}: ${error}`);
  }
}

/** Selects run `run` in the results page's run picker (the page may show no results for it). */
export async function pickRun(page: Page, run: number): Promise<void> {
  await page.getByTestId('tab-results').click();
  // By the option's value (the run's ID), not its label: the label ends in " (running)" until the
  // run ends, so a label read just before then matched no option, and "several runs" timed out
  // (CI of #731 and #732; found by the SX line).
  const value = await page.getByTestId(`run-${run}-option`).getAttribute('value');
  await page.getByTestId('results-run').selectOption(value!);
}

/** The text the results page gives for run `run` when it has no results (a failed or cancelled run). */
export async function runMessage(page: Page, run: number): Promise<string> {
  await pickRun(page, run);
  const status = page.getByTestId('results-status');
  await expect(status).toHaveAttribute('data-phase', 'unavailable');
  await expect(status).toContainText(`Run ${run} `);
  return ((await status.textContent()) ?? '').trim();
}

/** Chooses run `run` in the results tab's run picker and waits until its results are read. */
export async function chooseRun(page: Page, run: number): Promise<void> {
  await pickRun(page, run);
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', String(run));
}

/**
 * Shows the stored output of one format of run `run` in the Outputs view (the run already
 * shown in the results tab, or chosen there), and waits until it is read.
 */
export async function showOutput(page: Page, run: number, format: 0 | 6 | 7, choose = true): Promise<void> {
  if (choose) await chooseRun(page, run);
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('output-format').selectOption(String(format));
  await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', `${run}:${format}`);
}

/** The CLI command of a completed run, and its stored output of one format. */
export async function result(page: Page, run: number, format: 0 | 6 | 7): Promise<{ command: string; output: string }> {
  await showOutput(page, run, format);
  const command = (await page.getByTestId('result-command').textContent()) ?? '';
  const output = (await page.getByTestId('result-output').textContent()) ?? '';
  await page.getByTestId('tab-search').click();
  return { command, output };
}

/**
 * The stored outputs of run `run` (outfmt 0, 6 and 7), saved from "Download All" as the bytes the
 * application stores, and the run's warnings (empty when the engine wrote none).
 */
export async function storedOutputs(page: Page, run: number): Promise<{ outputs: Record<0 | 6 | 7, Buffer>; warnings: string }> {
  await chooseRun(page, run);
  const outputs: Partial<Record<0 | 6 | 7, Buffer>> = {};
  for (const format of [0, 6, 7] as const) {
    await page.getByTestId('results-download-all').click();
    const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('results-download-menu').getByTestId(`results-download-${format}`).click()]);
    outputs[format] = readFileSync((await download.path())!);
  }
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-details')).toBeVisible();
  const shown = await page.getByTestId('run-diagnostics').count();
  const warnings = shown === 0 ? '' : ((await page.getByTestId('run-diagnostics').textContent()) ?? '');
  return { outputs: outputs as Record<0 | 6 | 7, Buffer>, warnings };
}

/** The part of a file's name that is the UTC time of a run's "Run LOSAT" (`20261123T101530Z`). */
export const RUN_TIME = String.raw`\d{8}T\d{6}Z`;

/**
 * The source of a regular expression for the name that run `run` of `program` gives a file that the page makes for it (pasted text,
 * several files, a file with records left out; line WQA's D22, DECISIONS 44): the run's prefix of the names of its outputs, with the task
 * where the program has one, and the role (`losat-run3-blastn-megablast-20261123T101530Z.query.fa`).
 */
export function madeName(run: number, program: string, role: Role): string {
  return String.raw`losat-run${run}-${program}(?:-[a-z0-9-]+)?-${RUN_TIME}\.${role}\.fa`;
}

/** The names that a shown command (`losat PROGRAM -query A -subject B ...`, or the argv without `losat`) gives its inputs. */
export function inputNames(command: string): Record<Role, string> {
  const words = parseShellWords(command);
  return { query: words[words.indexOf('-query') + 1]!, subject: words[words.indexOf('-subject') + 1]! };
}

/** A regular expression that a whole command matches: `parts` are literal text, or `{ source }` for a part that is a regular expression. */
export function commandPattern(...parts: Array<string | { readonly source: string }>): RegExp {
  return new RegExp(`^${parts.map((part) => (typeof part === 'string' ? part.replace(/[.*+?^${}()|[\]\\]/g, '\\$&') : part.source)).join('')}$`);
}

/** The names that run `run`'s command (Run details) gives its query and subject: the user's file names, or the run's own for files that the page makes. */
export async function runInputNames(page: Page, run: number): Promise<Record<Role, string>> {
  await chooseRun(page, run);
  await page.getByTestId('results-view-details').click();
  return inputNames((await page.getByTestId('run-argv').textContent()) ?? '');
}
