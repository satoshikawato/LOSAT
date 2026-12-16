// A tool form without its input (line NP WW4f, review R0's F1, 2026-11-28; R2's D-WW4f-R2-1, 2026-11-29). Since WW4f
// the engine's check of a masking tool's argv opens `-in` as the run does (and reads its start). The check of a form
// without an input names none: it reads the tool's default `-in`, `-`, its standard input, which is empty in the check,
// as FASTA (the `-infmt blastdb` that would make `-` a database left out, from the form or Additional options), and
// WindowMasker's counts not chosen yet are the empty name (`-ustat ''`), which the masking opens only after `-out`; no
// file of the check's directory stands in for an input (review R1's F1). So the Masking tab (dustmasker, segmasker,
// convert2blastmask) and WindowMasker's Mask stage show no refusal when they open, with a FASTA input or a BLAST
// database not named yet (`-infmt blastdb` in the form or in Additional options), nor for an `-out` of the name that
// R1's stand-ins took (`input.fa`, `counts.ascii`); Run LOSAT asks for the input; and the check still reports the form's
// other errors: with the real engine, an `-out` in a folder that the run does not have, which segmasker,
// convert2blastmask and WindowMasker's masking open after `-in`.
//
// LOSAT_E2E_SCREENSHOT_DIR=<dir> saves the Masking tab of each tool and WindowMasker's Mask stage once their check
// answered (<browser>-empty-<tool>.png).
import { mkdirSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { checked, described, openSearch, openToolTab } from './support/search';
import { fullPageScreenshot } from './support/screenshot';

const SCREENSHOT_DIR = process.env['LOSAT_E2E_SCREENSHOT_DIR'];
const FASTA_ASKED = 'Enter sequences or open FASTA files.';
const NAME_ASKED = 'Enter an input name or open files.';
const OUT = 'nodir/m.out';

test.setTimeout(120_000);

async function shot(page: Page, name: string): Promise<void> {
  if (!SCREENSHOT_DIR) return;
  mkdirSync(SCREENSHOT_DIR, { recursive: true });
  await fullPageScreenshot(page, { path: join(SCREENSHOT_DIR, `${test.info().project.name}-empty-${name}.png`), animations: 'disabled' });
}

/** The check of the tab (`ms`, `wm`) has answered `state` (`checked`); for `ok` no refusal is shown. */
async function checkIs(page: Page, prefix: 'ms' | 'wm', state: 'ok' | 'invalid'): Promise<void> {
  await checked(page, `${prefix}-panel` as const, state);
  if (state === 'ok') await expect(page.getByTestId(`${prefix}-argv-validation`)).toHaveText('');
}

/** Run LOSAT says `message` and queues no run. */
async function runAsks(page: Page, prefix: 'ms' | 'wm', message: string): Promise<void> {
  await page.getByTestId(`${prefix}-run-losat`).click();
  await expect(page.getByTestId(`${prefix}-message`)).toHaveText(message);
  await expect(page.getByTestId('run-1-option')).toHaveCount(0);
}

/**
 * Additional options `words`, after `change`, have no refusal, as a check of them answers: the words are an unclosed
 * quote, the tab's own refusal, while `change` is made, so the `ok` that follows answers the check of the changed form.
 */
async function okOnceChecked(page: Page, prefix: 'ms' | 'wm', words: string, change?: () => Promise<void>): Promise<void> {
  const toggle = page.getByTestId(`${prefix}-options-toggle`);
  if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
  const extra = page.getByTestId(`${prefix}-param-extra`);
  await extra.fill("'");
  await checkIs(page, prefix, 'invalid');
  await expect(page.getByTestId(`${prefix}-argv-validation`)).toContainText('quote');
  await change?.();
  await extra.fill(words);
  await checkIs(page, prefix, 'ok');
}

/** An `-out` of `name` on the form without an input has no refusal (no file of the check's directory takes `name`). */
async function outNotRefused(page: Page, prefix: 'ms' | 'wm', name: string): Promise<void> {
  const out = page.getByTestId(`${prefix}-out`);
  const before = await out.inputValue();
  await okOnceChecked(page, prefix, '', () => out.fill(name));
  await okOnceChecked(page, prefix, '', () => out.fill(before));
}

/** With the real engine, an `-out` in a missing folder is the check's refusal, which names it; the form is then clean again. */
async function outRefused(page: Page, prefix: 'ms' | 'wm'): Promise<void> {
  if (!BUILD_HAS_ENGINE) return;
  const out = page.getByTestId(`${prefix}-out`);
  const before = await out.inputValue();
  await out.fill(OUT);
  await checkIs(page, prefix, 'invalid');
  await expect(page.getByTestId(`${prefix}-argv-validation`)).toContainText(OUT);
  await out.fill(before);
  await checkIs(page, prefix, 'ok');
}

const MASKING = [
  { tool: 'dustmasker', database: true },
  { tool: 'segmasker', database: true },
  { tool: 'convert2blastmask', database: false },
] as const;

for (const { tool, database } of MASKING) {
  test(`${tool}: the empty Masking form shows no refusal, Run LOSAT asks for the input, and the check reports -out`, async ({ page }) => {
    const msReady = () => described(page, 'ms-panel', 'ready');
    await openSearch(page);
    await openToolTab(page, 'masking');
    await msReady();
    if (tool !== 'dustmasker') {
      await page.getByTestId(`ms-tool-${tool}`).check();
      await msReady();
    }
    if (tool === 'convert2blastmask') {
      // Its mandatory options are the check's refusal until typed (WW4c), as the command line's.
      await checkIs(page, 'ms', 'invalid');
      await expect(page.getByTestId('ms-argv-validation')).toContainText('masking_algorithm');
      await page.getByTestId('ms-param-masking_algorithm').fill('dust');
      await page.getByTestId('ms-param-masking_options').fill('window=64');
    }
    await checkIs(page, 'ms', 'ok');
    await shot(page, tool);
    await runAsks(page, 'ms', FASTA_ASKED);
    await outRefused(page, 'ms');
    // An -out named as R1's stand-in of the input was: no file of the check's directory (review R1, F1 c).
    await outNotRefused(page, 'ms', 'input.fa');
    if (!database) return;

    // -infmt blastdb typed in Additional options: the check reads no database either (review R1, F1 a), and Run LOSAT
    // asks for the FASTA input that the form's -infmt reads.
    await okOnceChecked(page, 'ms', '-infmt blastdb');
    await runAsks(page, 'ms', FASTA_ASKED);
    await okOnceChecked(page, 'ms', '');

    // A BLAST database not named yet: no refusal either, and Run LOSAT asks for its name.
    // dustmasker's -infmt is a text field, segmasker's a list (their -xmlhelp).
    const infmt = page.getByTestId('ms-param-infmt');
    if ((await infmt.evaluate((element) => element.tagName)) === 'SELECT') await infmt.selectOption('blastdb');
    else await infmt.fill('blastdb');
    await expect(page.getByTestId('ms-in-name')).toBeVisible();
    await checkIs(page, 'ms', 'ok');
    await runAsks(page, 'ms', NAME_ASKED);
    await outRefused(page, 'ms');
  });
}

test("WindowMasker's Mask stage: the empty form shows no refusal, Run LOSAT asks for the counts and the input, and the check reports -out", async ({
  page,
}) => {
  await openSearch(page);
  await openToolTab(page, 'windowmasker');
  await described(page, 'wm-panel', 'ready');
  await page.getByTestId('wm-stage-mask').check();
  await checkIs(page, 'wm', 'ok');
  await shot(page, 'windowmasker-mask');
  await runAsks(page, 'wm', 'Choose a counts file for -ustat.');
  // Counts not chosen yet are no file of the check's directory: an -out of R1's stand-in name is no refusal (review R1,
  // F1 b), nor -infmt blastdb typed in Additional options (F1 a).
  await outNotRefused(page, 'wm', 'counts.ascii');
  await okOnceChecked(page, 'wm', '-infmt blastdb');
  await runAsks(page, 'wm', 'Choose a counts file for -ustat.');
  await okOnceChecked(page, 'wm', '');
  await page.getByTestId('wm-ustat-file').setInputFiles({ name: 'c.counts', mimeType: 'text/plain', buffer: Buffer.from('') });
  await expect(page.getByTestId('wm-ustat-chosen')).toContainText('c.counts');
  await checkIs(page, 'wm', 'ok');
  await runAsks(page, 'wm', FASTA_ASKED);
  await outRefused(page, 'wm');
  await okOnceChecked(page, 'wm', '-infmt blastdb');
  await runAsks(page, 'wm', FASTA_ASKED);
  await okOnceChecked(page, 'wm', '');

  // A BLAST database not named yet.
  await page.getByTestId('wm-param-infmt').selectOption('blastdb');
  await expect(page.getByTestId('wm-in-name')).toBeVisible();
  await checkIs(page, 'wm', 'ok');
  await runAsks(page, 'wm', NAME_ASKED);
  await outRefused(page, 'wm');
});
