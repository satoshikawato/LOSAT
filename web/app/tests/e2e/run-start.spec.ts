// NCBI's application start through the real application (line RG item E1w-3b; docs/web/abi_v2.md
// §4 `losat_web2_start`, §5 stream 8): `-logfile NAME`, `-conffile NAME` and `-dryrun` typed in
// Additional options work as on the command line. The file of -logfile comes with the run, in the
// Outputs of a completed run, in "Download All" and under the status of a failed run (TBLASTX writes
// NCBI's error into it); the form asks for the file that -conffile names and the run reads it under
// that name, and the file of -import_search_strategy likewise; a dry run says that it searched nothing. With LOSAT_WEB_NATIVE, the downloaded file of
// -logfile and the outputs of the -conffile run are the bytes of the native CLI of the same commit.
// The FakeEngine does not imitate the start (its validate refuses the three words), so the tests run
// in the engine build (LOSAT_WEB_REACTORS). With LOSAT_WEB_SCREENS=<directory>, the states are saved
// as PNGs.
import { spawnSync } from 'node:child_process';
import { existsSync, mkdirSync, mkdtempSync, readFileSync, statSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Download, type Locator, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { NATIVE, NO_NATIVE_REASON } from './support/native';
import { chooseRun, openFiles, openParameters, openSearch, paste, pickRun, program, result, runInputNames, showDotPlot, storedOutputs, submit, waitStatus } from './support/search';

const SCREENS = process.env['LOSAT_WEB_SCREENS'] || undefined;

test.setTimeout(180_000);
test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine does not read -logfile, -conffile or -dryrun: the engine build runs these tests');

test.beforeEach(async ({ page }) => {
  await openSearch(page);
});

async function shoot(target: Locator | Page, name: string, browserName: string): Promise<void> {
  if (SCREENS === undefined) return;
  mkdirSync(join(SCREENS, browserName), { recursive: true });
  await target.screenshot({ path: join(SCREENS, browserName, `${name}.png`) });
}

/**
 * `target` at 1280 and 390 px: the page is no wider than the window and axe finds nothing; a picture of each width. The results
 * draw only what is near the view, so their pictures take a window of their `height`, once `drawn` settles.
 */
async function look(page: Page, target: Locator, name: string, browserName: string, height = 900, drawn: () => Promise<void> = async () => undefined): Promise<void> {
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height });
    // The results' canvases take the new width with the first frame after the change, which a busy machine draws late: until then
    // the page is as wide as they were, and `drawn` would find them settled at their old size.
    await expect.poll(() => page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth), `${name} at ${width} px`).toBeLessThanOrEqual(0);
    await drawn();
    expect(await axeViolations(page, ['main']), `axe: ${name} at ${width} px`).toEqual([]);
    await shoot(target, `${name}-${width}`, browserName);
  }
  await page.setViewportSize({ width: 1280, height: 900 });
}

/** Pseudo-random nucleotides (a linear congruential generator): the same letters in every run. */
function dna(seed: number, length: number): string {
  let state = seed;
  let out = '';
  for (let i = 0; i < length; i++) {
    state = (Math.imul(state, 1103515245) + 12345) >>> 0;
    out += 'ACGT'[(state >>> 16) % 4];
  }
  return out;
}

const QUERY = `>q1 first query\n${dna(7, 300)}\n`;
const SUBJECT = `>s1 first subject\n${dna(9, 120)}${dna(7, 300).slice(30, 270)}${dna(10, 120)}\n`;
/** A TBLASTX subject record without residues: `register` and `validate` take it, and the run ends with NCBI's error (results.spec.ts). */
const EMPTY_SUBJECT = '>s1 alpha\n';
const AVERAGE_TOO_SHORT = 'The average subject length is too short';

/** The bytes of the file that `click` downloads. */
async function downloaded(page: Page, click: () => Promise<void>): Promise<{ readonly name: string; readonly bytes: Buffer }> {
  const [download]: [Download, void] = await Promise.all([page.waitForEvent('download'), click()]);
  return { name: download.suggestedFilename(), bytes: readFileSync((await download.path())!) };
}

/** A new directory of the test's output for a native run, with the inputs as query.fa and subject.fa. */
function nativeDirectory(query: string, subject: string | Uint8Array): string {
  mkdirSync(test.info().outputPath(), { recursive: true });
  const directory = mkdtempSync(join(test.info().outputPath(), 'native-'));
  writeFileSync(join(directory, 'query.fa'), query);
  writeFileSync(join(directory, 'subject.fa'), subject);
  return directory;
}

/**
 * The file of `-logfile run.log` and the standard error that the native CLI writes for the search `words` (program
 * first) on the inputs, with the run's one thread: undefined without LOSAT_WEB_NATIVE.
 */
function nativeLogRun(words: readonly string[], query: string, subject: string | Uint8Array): { file: Buffer; stderr: Buffer } | undefined {
  if (NATIVE === undefined) return undefined;
  const directory = nativeDirectory(query, subject);
  const run = spawnSync(NATIVE, [words[0]!, '-query', 'query.fa', '-subject', 'subject.fa', ...words.slice(1), '-logfile', 'run.log', '-num_threads', '1'], { cwd: directory });
  return { file: readFileSync(join(directory, 'run.log')), stderr: run.stderr };
}

/** The file of `-logfile run.log` of `nativeLogRun`. */
function nativeLogFile(words: readonly string[], query: string, subject: string | Uint8Array): Buffer | undefined {
  return nativeLogRun(words, query, subject)?.file;
}

// The file of -logfile of a completed run: TBLASTX writes the warning of -max_target_seqs 1 into it,
// BLASTN to its warnings (the file is made, empty), as NCBI BLAST+ 2.17.0 does. The Outputs show it
// after the formats, and it is saved unchanged under the run's name, from there and from "Download All".
test('the file of -logfile is a file of the run: shown after the formats and saved as the CLI writes it', async ({ page, browserName }, testInfo) => {
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the files: ${NO_NATIVE_REASON}` });
  const extra = page.getByTestId('param-extra');
  const cases = [
    ['blastn', ''],
    ['tblastx', 'Warning: [tblastx] Examining 5 or more matches is recommended\n'],
  ] as const;
  for (const [index, [id, text]] of cases.entries()) {
    const run = index + 1;
    if (run > 1) await page.getByTestId('tab-search').click();
    await program(page, id);
    await paste(page, 'query', QUERY);
    await paste(page, 'subject', SUBJECT);
    await openParameters(page);
    // "Max target sequences" is a field of the form.
    await page.getByTestId('param-max_target_seqs').selectOption('other');
    await page.getByTestId('param-max_target_seqs-other').fill('1');
    await extra.fill('-logfile run.log');
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
    await chooseRun(page, run);
    await page.getByTestId('results-view-outputs').click();
    const tab = page.getByTestId('format-run-files');
    await expect(tab).toHaveText('-logfile run.log');
    await tab.click();
    const file = page.getByTestId('run-file-0');
    await expect(file.getByTestId('run-file-name')).toHaveText('run.log');
    if (text === '') await expect(file.getByTestId('run-file-empty')).toHaveText('The file is empty.');
    else await expect(file.getByTestId('run-file-text')).toHaveText(text);
    if (id === 'tblastx') await shoot(page.getByTestId('results-outputs'), '03-outputs-logfile', browserName);
    const saved = await downloaded(page, () => page.getByTestId('run-file-download-0').click());
    expect(saved.name).toMatch(new RegExp(`^losat-run${run}-${id}-.*Z\\.logfile\\.run\\.log$`));
    expect(saved.bytes.toString('utf8')).toBe(text);
    // "Download All" lists it after the outputs, and saves the same bytes under the same name.
    await page.getByTestId('results-download-all').click();
    const item = page.getByTestId('results-download-menu').getByTestId('results-download-run-file-0');
    await expect(item).toHaveText('run.log (-logfile)');
    const again = await downloaded(page, () => item.click());
    expect(again).toEqual(saved);
    const native = nativeLogFile([id, '-max_target_seqs', '1'], QUERY, SUBJECT);
    if (native !== undefined) expect(saved.bytes.equals(native), `${id} -logfile run.log`).toBe(true);
  }
});

/**
 * What the native CLI writes for the search `words` (program first) with `-logfile NAME` on the inputs, with the run's
 * one thread, in a new working directory holding only `query.fa`, `subject.fa` and `extraFiles`: its standard error,
 * and the file that the name makes (undefined where it makes none). Undefined without LOSAT_WEB_NATIVE.
 */
function nativeNamedLog(
  words: readonly string[],
  name: string,
  query: string,
  subject: string,
  extraFiles: Readonly<Record<string, string>> = {},
): { readonly stderr: Buffer; readonly file: Buffer | undefined; readonly madeName: string | undefined } | undefined {
  if (NATIVE === undefined) return undefined;
  const directory = nativeDirectory(query, subject);
  for (const [rel, content] of Object.entries(extraFiles)) {
    const full = join(directory, rel);
    const slash = rel.lastIndexOf('/');
    if (slash > 0) mkdirSync(join(directory, rel.slice(0, slash)), { recursive: true });
    writeFileSync(full, content);
  }
  const run = spawnSync(NATIVE, [words[0]!, '-query', 'query.fa', '-subject', 'subject.fa', ...words.slice(1), '-logfile', name, '-num_threads', '1'], { cwd: directory });
  expect(run.status, `native ${words.join(' ')} -logfile ${name}: ${run.stderr.toString('utf8')}`).toBe(0);
  const made = name.trim().replace(/\/+$/, '');
  const candidate = made === '' || made.startsWith('/') ? undefined : join(directory, made);
  const exists = candidate !== undefined && existsSync(candidate) && statSync(candidate).isFile();
  return { stderr: run.stderr, file: exists ? readFileSync(candidate) : undefined, madeName: exists ? made : undefined };
}

// A -logfile name is read against the run's real files (ABI v2 §4 `losat_web2_start`): a name in a missing folder
// (`logs/run.log` without `logs`) or naming a folder (`sub` from `-conffile sub/settings.ini`) keeps the warnings on
// Warnings with no file; `logs/` makes the file `logs`, `run.log` makes `run.log`, and `sub/run.log` (when the run
// holds `sub/settings.ini`) makes `sub/run.log`, saved with `/` as `_`; `/dev/stderr` keeps the warnings on Warnings;
// and a `-logfile` naming a file of the run (`sub/settings.ini`, `query.fa`) is refused at validation.
test('a -logfile name follows the run directory files, and /dev/stderr is the Warnings', async ({ page, browserName }, testInfo) => {
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the files: ${NO_NATIVE_REASON}` });
  const settings = '[BLAST]\n';
  const cases: ReadonlyArray<{
    readonly id: 'tblastx' | 'blastn';
    readonly name: string;
    readonly shown: string | undefined;
    readonly saved: string | undefined;
    readonly conffile?: string;
  }> = [
    { id: 'tblastx', name: 'logs/run.log', shown: undefined, saved: undefined },
    { id: 'tblastx', name: 'run.log', shown: 'run.log', saved: 'run\\.log' },
    { id: 'tblastx', name: 'logs/', shown: 'logs', saved: 'logs' },
    { id: 'tblastx', name: '/dev/stderr', shown: undefined, saved: undefined },
    { id: 'tblastx', name: 'sub/run.log', shown: 'sub/run.log', saved: 'sub_run\\.log', conffile: 'sub/settings.ini' },
    { id: 'tblastx', name: 'sub', shown: undefined, saved: undefined, conffile: 'sub/settings.ini' },
  ];
  for (const [index, { id, name, shown, saved, conffile }] of cases.entries()) {
    // Each case on a page of its own: its run is run 1.
    if (index > 0) await openSearch(page);
    await program(page, id);
    await paste(page, 'query', QUERY);
    await paste(page, 'subject', SUBJECT);
    await openParameters(page);
    await page.getByTestId('param-max_target_seqs').selectOption('other');
    await page.getByTestId('param-max_target_seqs-other').fill('1');
    const extra = conffile === undefined ? `-logfile ${name}` : `-conffile ${conffile} -logfile ${name}`;
    await page.getByTestId('param-extra').fill(extra);
    if (conffile !== undefined) {
      await page.getByTestId('param-conffile-file').setInputFiles({ name: 'settings.ini', mimeType: 'text/plain', buffer: Buffer.from(settings) });
    }
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    const message = page.getByTestId('search-message');
    await expect(page.getByTestId('run-1-option').or(message).first()).toBeAttached();
    const refusal = (await message.count()) > 0 ? await message.textContent() : '';
    expect(await page.getByTestId('run-1-option').count(), `-logfile ${name}: the press is refused: ${refusal}`).toBe(1);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    const warning = `Warning: [${id}] Examining 5 or more matches is recommended\n`;
    const cliExtra = conffile === undefined ? ['-max_target_seqs', '1'] : ['-max_target_seqs', '1', '-conffile', conffile];
    const native = nativeNamedLog([id, ...cliExtra], name, QUERY, SUBJECT, conffile === undefined ? {} : { [conffile]: settings });
    await page.getByTestId('results-view-outputs').click();
    if (saved === undefined || shown === undefined) {
      // Missing folder, folder name, or /dev/stderr: no file of the run, and the warning is among Warnings.
      await expect(page.getByTestId('format-run-files')).toHaveCount(0);
      await page.getByTestId('results-view-details').click();
      await expect(page.getByTestId('run-diagnostics')).toHaveText(warning.trimEnd());
      await expect(page.getByTestId('run-diagnostics-place')).toHaveCount(0);
      if (native !== undefined) {
        // The page is the command line on Linux. On macOS the file system of /dev reports no free space, where NCBI
        // BLAST+ writes no message (LOSAT/src/blastinput/ncbi_environment.rs, diag_target).
        const said = name.startsWith('/dev/') && process.platform === 'darwin' ? '' : warning;
        expect(native.stderr.toString('utf8'), `${id} -logfile ${name}: the CLI's standard error`).toBe(said);
        expect(native.file, `${id} -logfile ${name}: no file`).toBeUndefined();
      }
      continue;
    }
    const text = id === 'tblastx' ? warning : '';
    const tab = page.getByTestId('format-run-files');
    await expect(tab).toHaveText(`-logfile ${shown}`);
    await tab.click();
    const file = page.getByTestId('run-file-0');
    await expect(file.getByTestId('run-file-name')).toHaveText(shown);
    if (text === '') await expect(file.getByTestId('run-file-empty')).toHaveText('The file is empty.');
    else await expect(file.getByTestId('run-file-text')).toHaveText(text);
    await shoot(page.getByTestId('results-outputs'), `08-outputs-logfile-${id}-${shown.replace(/[^a-z]+/g, '-')}`, browserName);
    const download = await downloaded(page, () => page.getByTestId('run-file-download-0').click());
    expect(download.name).toMatch(new RegExp(`^losat-run1-${id}-.*Z\\.logfile\\.${saved}$`));
    expect(download.bytes.toString('utf8')).toBe(text);
    await page.getByTestId('results-download-all').click();
    await expect(page.getByTestId('results-download-menu').getByTestId('results-download-run-file-0')).toHaveText(`${shown} (-logfile)`);
    await page.keyboard.press('Escape');
    if (native !== undefined) {
      expect(native.file?.equals(download.bytes), `${id} -logfile ${name}: the CLI's file`).toBe(true);
      expect(native.stderr.toString('utf8'), `${id} -logfile ${name}: the CLI's standard error`).toBe(id === 'tblastx' ? '' : warning);
    }
  }
  // A -logfile naming a file of the run's directory (`sub/settings.ini`) is refused at validation.
  await openSearch(page);
  await program(page, 'tblastx');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-conffile sub/settings.ini -logfile sub/settings.ini');
  await page.getByTestId('param-conffile-file').setInputFiles({ name: 'settings.ini', mimeType: 'text/plain', buffer: Buffer.from(settings) });
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'invalid');
  await expect(page.getByTestId('argv-validation')).toContainText("a -logfile file 'sub/settings.ini' that is a file of the run's directory");
});

// TBLASTX writes the error that ends its run into the file of -logfile (ABI v2 §5: stream 8 comes also
// when the run fails). The failed run's status keeps its sentence, says that the file is kept, and
// shows the file.
test('a failed TBLASTX run keeps the file of its -logfile, with NCBI\'s error, under its status', async ({ page, browserName }) => {
  await program(page, 'tblastx');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', EMPTY_SUBJECT);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-logfile run.log');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'failed');
  await pickRun(page, 1);
  const status = page.getByTestId('results-status');
  await expect(status).toHaveAttribute('data-run-status', 'failed');
  await expect(status).toContainText('Run 1 failed: ');
  await expect(status).toContainText(AVERAGE_TOO_SHORT);
  await expect(status).toContainText('It keeps the outputs written before the error. It keeps the file of its -logfile, run.log.');
  const file = page.getByTestId('run-files').getByTestId('run-file-0');
  await expect(file.getByTestId('run-file-name')).toHaveText('run.log');
  await expect(file.getByTestId('run-file-text')).toContainText(AVERAGE_TOO_SHORT);
  await shoot(page.getByTestId('results-panel'), '04-failed-tblastx-logfile', browserName);
  const shown = (await file.getByTestId('run-file-text').textContent()) ?? '';
  const saved = await downloaded(page, () => file.getByTestId('run-file-download-0').click());
  expect(saved.name).toMatch(/^losat-run1-tblastx-.*Z\.logfile\.run\.log$/);
  expect(saved.bytes.toString('utf8')).toBe(shown);
  const native = nativeLogFile(['tblastx'], QUERY, EMPTY_SUBJECT);
  if (native !== undefined) expect(saved.bytes.equals(native), 'tblastx -logfile run.log, failed').toBe(true);
});

// The file of -logfile holds what the CLI's file holds for the run's own command line (line WQA's
// sweep, D3 review r2, 2026-11-19). TBLASTX with -num_alignments 0 makes two searches (ABI §7): the
// tabular formats' fails alone with NCBI's `No hits are being saved`, and the run completes as the
// CLI's run of outfmt 0, whose file is empty. The other search's warning and error, which the file
// had, are the run's warnings (ABI §5, stream 3).
test('the file of -logfile of TBLASTX holds what the CLI writes for the run\'s own command line', async ({ page, browserName }) => {
  await program(page, 'tblastx');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  await page.getByTestId('param-num_alignments').fill('0');
  await page.getByTestId('param-extra').fill('-logfile run.log');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('format-run-files').click();
  const file = page.getByTestId('run-file-0');
  await expect(file.getByTestId('run-file-name')).toHaveText('run.log');
  await expect(file.getByTestId('run-file-empty')).toHaveText('The file is empty.');
  await shoot(page.getByTestId('results-outputs'), '05-outputs-logfile-two-searches', browserName);
  const saved = await downloaded(page, () => file.getByTestId('run-file-download-0').click());
  expect(saved.bytes.length).toBe(0);
  const native = nativeLogFile(['tblastx', '-num_alignments', '0'], QUERY, SUBJECT);
  if (native !== undefined) expect(saved.bytes.equals(native), 'tblastx -num_alignments 0 -logfile run.log').toBe(true);
  // The tabular formats' warning and error are the run's warnings.
  await page.getByTestId('results-view-details').click();
  const warnings = page.getByTestId('run-diagnostics');
  await expect(warnings).toBeVisible();
  expect(await warnings.evaluate((element) => element.textContent ?? '')).toBe(
    'Warning: [tblastx] Examining 5 or more matches is recommended\nLOSAT query/options error: No hits are being saved\nPlease refer to the LOSAT user manual.\n',
  );
});

// Where TBLASTX's run messages go nowhere (-logfile /dev/null; ABI §4), the run shows no warning: the
// CLI writes none for any format, and the lines that the run's other formats add go nowhere too
// (line WQA's sweep, D3 review r3, 2026-11-19: the tabular formats' warning and error showed). Run
// details says that the run's warnings are not kept (ABI §5, stream 10; D7, 2026-11-20).
test('TBLASTX with -logfile /dev/null shows no warning, as the CLI writes none', async ({ page }) => {
  await program(page, 'tblastx');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  await page.getByTestId('param-num_alignments').fill('0');
  await page.getByTestId('param-extra').fill('-logfile /dev/null');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-diagnostics-place')).toHaveText("The run's warnings are not kept, as the run's -logfile writes its messages nowhere.");
  await expect(page.getByTestId('run-diagnostics')).toHaveCount(0);
  await expect(page.getByTestId('run-diagnostics-none')).toHaveCount(0);
  if (NATIVE === undefined) return;
  for (const outfmt of ['0', '6']) {
    const cli = spawnSync(NATIVE, ['tblastx', '-query', 'query.fa', '-subject', 'subject.fa', '-num_alignments', '0', '-outfmt', outfmt, '-logfile', '/dev/null', '-num_threads', '1'], { cwd: nativeDirectory(QUERY, SUBJECT) });
    expect(String(cli.stderr), `-outfmt ${outfmt}`).toBe('');
  }
});

// Each output that a run could not write points to where its error is, as the engine says (ABI v2 §5, stream 9: the
// place where it wrote the error; line WQA's sweep, D7, 2026-11-20), and the notice, the Outputs and Run details say
// so. TBLASTX with -logfile run.log: -num_alignments 0, whose hit list of 0 fails the tabular formats, writes BLAST+'s
// error to the Warnings with the rest of what the tabular formats add, and the file of -logfile holds what the CLI's
// file of the argv's outfmt 0 holds, nothing (line WQA's sweep, D3 review r2, 2026-11-19); a subject title that NCBI
// cannot decode stops them with LOSAT's own refusal, which goes to the Warnings, as the CLI writes it to its standard
// error whatever -logfile is (the file stays empty, as the CLI's). With -logfile /dev/null BLAST+'s error is written
// nowhere, and LOSAT's still to the Warnings.
test("TBLASTX with -logfile: the outputs that could not be written point to where the run wrote their error", async ({ page }, testInfo) => {
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the CLI's file: ${NO_NATIVE_REASON}` });
  const notice = (kind: string) => page.locator(`[data-testid="results-notice"][data-kind="${kind}"]`);
  const bad = Buffer.concat([Buffer.from('>Subject_9 bad x'), Buffer.from([0x81]), Buffer.from(`y title\n${dna(7, 300)}\n`)]);
  const refusal = 'subject record 1 (Subject_9) has a title whose non-UTF-8 bytes';
  const nowhere = "not kept, as the run's -logfile writes its messages nowhere";
  const warnings = 'under Warnings in Run details';
  const cases = [
    {
      subject: SUBJECT,
      alignments: '0',
      extra: '-logfile run.log',
      kind: 'no-tabular-hits',
      text: `-num_alignments 0 leaves the hit list of outfmt 6 and 7 empty (the "No hits are being saved" error, ${warnings}), so this run has no HSP records; outfmt 0 is still written.`,
      place: warnings,
      file: '',
      diagnostics: 'No hits are being saved',
      details: undefined,
    },
    {
      subject: bad,
      alignments: undefined,
      extra: '-logfile run.log',
      kind: 'no-tabular-output',
      text: `outfmt 6 and 7 could not be written, so this run has no HSP records. Their error is ${warnings}.`,
      place: warnings,
      file: '',
      diagnostics: refusal,
      details: undefined,
    },
    {
      subject: SUBJECT,
      alignments: '0',
      extra: '-logfile /dev/null',
      kind: 'no-tabular-hits',
      text: `-num_alignments 0 leaves the hit list of outfmt 6 and 7 empty (the "No hits are being saved" error, ${nowhere}), so this run has no HSP records; outfmt 0 is still written.`,
      place: nowhere,
      file: undefined,
      diagnostics: undefined,
      details: `The run's warnings are ${nowhere}.`,
    },
    {
      subject: bad,
      alignments: undefined,
      extra: '-logfile /dev/null',
      kind: 'no-tabular-output',
      text: `outfmt 6 and 7 could not be written, so this run has no HSP records. Their error is ${warnings}.`,
      place: warnings,
      file: undefined,
      diagnostics: refusal,
      details: `The run's other warnings are ${nowhere}.`,
    },
  ] as const;
  for (const [index, { subject, alignments, extra, kind, text, place, file, diagnostics, details }] of cases.entries()) {
    // Each case on a page of its own: its run is run 1.
    if (index > 0) await openSearch(page);
    const run = 1;
    await program(page, 'tblastx');
    await paste(page, 'query', QUERY);
    if (typeof subject === 'string') await paste(page, 'subject', subject);
    else await openFiles(page, 'subject', [{ name: 'subject.fa', text: subject }]);
    await openParameters(page);
    // -num_alignments is a field of the form.
    if (alignments !== undefined) await page.getByTestId('param-num_alignments').fill(alignments);
    await page.getByTestId('param-extra').fill(extra);
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
    await chooseRun(page, run);
    await expect(notice(kind)).toHaveText(text);
    await page.getByTestId('results-view-outputs').click();
    await page.getByTestId('output-format').selectOption('6');
    await expect(page.getByTestId('outputs-not-written')).toHaveText(`outfmt 6 could not be written: its error is ${place}.`);
    await page.getByTestId('output-format').selectOption('0');
    await expect(page.getByTestId('outputs-not-written')).toHaveCount(0);
    if (file === undefined) {
      await expect(page.getByTestId('format-run-files')).toHaveCount(0);
    } else {
      await page.getByTestId('format-run-files').click();
      const shown = page.getByTestId('run-file-0');
      if (file === '') {
        await expect(shown.getByTestId('run-file-empty')).toHaveText('The file is empty.');
        // The CLI's file of the same argv (outfmt 0, which writes the alignments) is empty too.
        const words = alignments === undefined ? ['tblastx'] : ['tblastx', '-num_alignments', alignments];
        const native = nativeLogFile(words, QUERY, subject);
        if (native !== undefined) expect(native.length, `${words.join(' ')} -logfile run.log: the file`).toBe(0);
        // The CLI's run of outfmt 6 writes LOSAT's refusal to its standard error, none to the file.
        const six = typeof subject === 'string' ? undefined : nativeLogRun(['tblastx', '-outfmt', '6'], QUERY, subject);
        if (six !== undefined) {
          expect(six.stderr.toString('utf8'), 'tblastx -outfmt 6 -logfile run.log: standard error').toContain(refusal);
          expect(six.file.length, 'tblastx -outfmt 6 -logfile run.log: the file').toBe(0);
        }
      } else {
        await expect(shown.getByTestId('run-file-text')).toContainText(file);
      }
    }
    // Run details: the Warnings (stream 3) and where the run's other messages are.
    await page.getByTestId('results-view-details').click();
    if (diagnostics === undefined) await expect(page.getByTestId('run-diagnostics')).toHaveCount(0);
    else await expect(page.getByTestId('run-diagnostics')).toContainText(diagnostics);
    if (details === undefined) await expect(page.getByTestId('run-diagnostics-place')).toHaveCount(0);
    else await expect(page.getByTestId('run-diagnostics-place')).toHaveText(details);
    await expect(page.getByTestId('run-diagnostics-none')).toHaveCount(0);
  }
});

// Run details says where the run's warnings are, as the engine says (ABI v2 §5, stream 10; line WQA's sweep, D7,
// 2026-11-20): TBLASTX writes the messages of its run into the file of -logfile (the warning of -max_target_seqs 1
// here, as the CLI's file holds it), or nowhere with -logfile /dev/null, and with -logfile /dev/fd/2, which the CLI
// opens on a file system without free space, where NCBI writes no message (D11 round 2; before, they were its
// Warnings); with -logfile -, and in BLASTN whatever the
// -logfile, they are its Warnings. "The engine wrote no warnings" is said where the warnings go and none came: a
// TBLASTX search without warnings leaves the file of -logfile empty, as the CLI's.
test("Run details says where the run's warnings are: the file of -logfile, nowhere, or its Warnings", async ({ page, browserName }) => {
  const cases = [
    { id: 'tblastx', extra: '-logfile run.log', warned: true, place: "The run's warnings are in the file of the run's -logfile, run.log, under Outputs.", file: 'Examining 5' },
    { id: 'tblastx', extra: '-logfile /dev/null', warned: true, place: "The run's warnings are not kept, as the run's -logfile writes its messages nowhere.", file: undefined },
    { id: 'tblastx', extra: '-logfile /dev/fd/2', warned: true, place: "The run's warnings are not kept, as the run's -logfile writes its messages nowhere.", file: undefined },
    { id: 'tblastx', extra: '-logfile -', warned: true, place: undefined, file: undefined },
    { id: 'blastn', extra: '-logfile run.log', warned: true, place: undefined, file: '' },
    { id: 'tblastx', extra: '-logfile run.log', warned: false, place: undefined, file: '' },
  ] as const;
  for (const [index, { id, extra, warned, place, file }] of cases.entries()) {
    // Each case on a page of its own: its run is run 1.
    if (index > 0) await openSearch(page);
    const run = 1;
    await program(page, id);
    await paste(page, 'query', QUERY);
    await paste(page, 'subject', SUBJECT);
    await openParameters(page);
    // "Max target sequences" is a field of the form.
    if (warned) {
      await page.getByTestId('param-max_target_seqs').selectOption('other');
      await page.getByTestId('param-max_target_seqs-other').fill('1');
    }
    await page.getByTestId('param-extra').fill(extra);
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
    await chooseRun(page, run);
    await page.getByTestId('results-view-details').click();
    const warning = `Warning: [${id}] Examining 5 or more matches is recommended`;
    if (!warned) {
      await expect(page.getByTestId('run-details').getByRole('heading', { name: 'Warnings' })).toHaveCount(0);
      await expect(page.getByTestId('run-diagnostics')).toHaveCount(0);
      await expect(page.getByTestId('run-diagnostics-place')).toHaveCount(0);
    } else if (place === undefined) {
      await expect(page.getByTestId('run-diagnostics')).toContainText(warning);
      await expect(page.getByTestId('run-diagnostics-place')).toHaveCount(0);
    } else {
      await expect(page.getByTestId('run-diagnostics-place')).toHaveText(place);
      await expect(page.getByTestId('run-diagnostics')).toHaveCount(0);
    }
    await shoot(page.getByTestId('run-details'), `07-run-details-${id}-${extra.replace(/[^a-z]+/g, '-')}${warned ? '' : '-no-warning'}`, browserName);
    await page.getByTestId('results-view-outputs').click();
    if (file === undefined) await expect(page.getByTestId('format-run-files')).toHaveCount(0);
    else {
      await page.getByTestId('format-run-files').click();
      const shown = page.getByTestId('run-file-0');
      if (file === '') await expect(shown.getByTestId('run-file-empty')).toHaveText('The file is empty.');
      else await expect(shown.getByTestId('run-file-text')).toContainText(warning);
    }
  }
});

// -conffile: the engine's start names the file, the form asks for it, and without it the engine's error
// (the CLI's) keeps the search from starting. A file of any name is read under the argv's name; a file
// that NCBI cannot read is refused with NCBI's report.
test('the file that -conffile names is chosen in the form and read under that name', async ({ page, browserName }, testInfo) => {
  const validation = page.getByTestId('argv-validation');
  const row = page.getByTestId('param-conffile');
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  await expect(row).toHaveCount(0);
  await page.getByTestId('param-extra').fill('-conffile settings.ini');
  await expect(row).toBeVisible();
  await expect(page.getByTestId('param-conffile-argv')).toHaveText('settings.ini');
  await expect(page.getByTestId('param-conffile-missing')).toHaveText('Choose the file that the search reads as settings.ini.');
  const missing = 'Critical: (106.23) Registry file "settings.ini" not found, aborting.';
  await expect(validation).toHaveAttribute('data-state', 'invalid');
  await expect(validation).toHaveText(missing);
  await shoot(page.getByTestId('parameter-form'), '01-conffile-missing', browserName);
  await submit(page);
  await expect(page.getByTestId('search-message')).toContainText(missing);
  await expect(page.getByTestId('run-1-option')).toHaveCount(0);

  // A file that NCBI's registry reader refuses: NCBI's report.
  await page.getByTestId('param-conffile-file').setInputFiles({ name: 'broken.ini', mimeType: 'text/plain', buffer: Buffer.from('[x\n') });
  await expect(page.getByTestId('param-conffile-name')).toHaveText('broken.ini (3 bytes)');
  await expect(validation).toHaveAttribute('data-state', 'invalid');
  await expect(validation).toContainText("Error: Invalid registry section (']' is missing)");

  // A good file of another name: the search reads it as settings.ini.
  const settings = '[BLAST]\n';
  await page.getByTestId('param-conffile-file').setInputFiles({ name: 'my settings.ini', mimeType: 'text/plain', buffer: Buffer.from(settings) });
  await expect(page.getByTestId('param-conffile-name')).toHaveText('my settings.ini (8 bytes)');
  await expect(row).toHaveClass(/changed/);
  await expect(validation).toHaveAttribute('data-state', 'ok');
  await shoot(page.getByTestId('parameter-form'), '02-conffile-chosen', browserName);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-conffile')).toHaveText('settings.ini: my settings.ini, 8 bytes');
  await expect(page.getByTestId('run-conffile-sha256')).toHaveCount(0);
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the outputs: ${NO_NATIVE_REASON}` });
  else {
    const { outputs } = await storedOutputs(page, 1);
    const directory = nativeDirectory(QUERY, SUBJECT);
    writeFileSync(join(directory, 'settings.ini'), settings);
    const cli = spawnSync(NATIVE, ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-conffile', 'settings.ini', '-outfmt', '6', '-num_threads', '1'], { cwd: directory });
    expect(cli.status, String(cli.stderr)).toBe(0);
    expect(outputs[6].equals(cli.stdout)).toBe(true);
  }

  // Removed, the file is asked for again.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('param-conffile-remove').click();
  await expect(page.getByTestId('param-conffile-missing')).toBeVisible();
  await expect(validation).toHaveText(missing);
  // Without -conffile the row goes.
  await page.getByTestId('param-extra').fill('');
  await expect(row).toHaveCount(0);
  await expect(validation).toHaveAttribute('data-state', 'ok');
  // "Restore default search parameters" lets the chosen file go with Additional options.
  await page.getByTestId('param-extra').fill('-conffile settings.ini');
  await page.getByTestId('param-conffile-file').setInputFiles({ name: 'my settings.ini', mimeType: 'text/plain', buffer: Buffer.from(settings) });
  await expect(validation).toHaveAttribute('data-state', 'ok');
  await page.getByTestId('restore-defaults').click();
  await expect(page.getByTestId('param-extra')).toHaveValue('');
  await expect(row).toHaveCount(0);
  await page.getByTestId('param-extra').fill('-conffile settings.ini');
  await expect(page.getByTestId('param-conffile-missing')).toBeVisible();
  await expect(validation).toHaveText(missing);
  // `-conffile=` names no file: no row asks for one, and the engine's message stands.
  await page.getByTestId('param-extra').fill('-conffile=');
  await expect(validation).toHaveText('Critical: (106.23) Registry file "" not found, aborting.');
  await expect(row).toHaveCount(0);
});

// -import_search_strategy: chosen in the form as the file of -conffile is, and read under the argv's name. The file gives the
// search its program and its options; the query and the subject are the form's, and the warnings say what was not used.
const STRATEGIES = join(REPOSITORY, 'LOSAT/tests/fixtures/strategy/import/ss');

/** The files of a database of LOSAT/tests/db_search/multidb and its name: what -db searches in place of a -subject. */
interface DatabaseFiles {
  readonly db: string;
  readonly files: ReadonlyArray<{ readonly name: string; readonly mimeType: string; readonly buffer: Buffer }>;
}

/** Outfmt 0, 6 and 7 of run `run` and its warnings are the native CLI's for `words` (program first), read in one directory with `strategy` as saved.ss. */
async function sameAsNative(page: Page, run: number, words: readonly string[], query: string, subject: string | DatabaseFiles, strategy: Buffer): Promise<void> {
  if (NATIVE === undefined) {
    test.info().annotations.push({ type: 'skip', description: `The bytes of the outputs: ${NO_NATIVE_REASON}` });
    return;
  }
  const { outputs, warnings } = await storedOutputs(page, run);
  const names = await runInputNames(page, run);
  const directory = nativeDirectory(query, typeof subject === 'string' ? subject : '');
  writeFileSync(join(directory, names.query), query);
  if (typeof subject === 'string') writeFileSync(join(directory, names.subject), subject);
  else for (const { name, buffer } of subject.files) writeFileSync(join(directory, name), buffer);
  const searched = typeof subject === 'string' ? ['-subject', names.subject] : ['-db', subject.db];
  writeFileSync(join(directory, 'saved.ss'), strategy);
  for (const format of [0, 6, 7] as const) {
    const cli = spawnSync(NATIVE, [words[0]!, '-query', names.query, ...searched, ...words.slice(1), '-outfmt', String(format), '-num_threads', '1'], { cwd: directory });
    expect(cli.status, String(cli.stderr)).toBe(0);
    expect(outputs[format].toString(), `outfmt ${format}`).toBe(cli.stdout.toString());
    // The warnings name each option of the command, -outfmt and -num_threads among them; the run gives the ones of the form's command.
    for (const line of warnings.split('\n').filter(Boolean)) expect(String(cli.stderr), `outfmt ${format}`).toContain(line);
  }
}

test('the file that -import_search_strategy names is chosen in the form and the search takes its options', async ({ page, browserName }) => {
  const validation = page.getByTestId('argv-validation');
  const row = page.getByTestId('param-strategy');
  const strategy = readFileSync(join(STRATEGIES, 'blastn.evalue.ss'));
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  await expect(row).toHaveCount(0);
  await page.getByTestId('param-extra').fill('-import_search_strategy saved.ss');
  await expect(page.getByTestId('param-strategy-argv')).toHaveText('saved.ss');
  await expect(page.getByTestId('param-strategy-missing')).toHaveText('Choose the file that the search reads as saved.ss.');
  await expect(page.getByTestId('param-strategy-note')).toHaveCount(0);
  await expect(validation).toHaveAttribute('data-state', 'invalid');
  await expect(validation).toContainText('Argument "import_search_strategy". File is not accessible:  `saved.ss\'');
  await look(page, page.getByTestId('parameter-form'), '09-strategy-missing', browserName);

  // A file that is no search strategy: the CLI's error.
  await page.getByTestId('param-strategy-file').setInputFiles({ name: 'broken.ss', mimeType: 'text/plain', buffer: Buffer.from('not a strategy') });
  await expect(page.getByTestId('param-strategy-name')).toHaveText('broken.ss (14 bytes)');
  await expect(validation).toHaveAttribute('data-state', 'invalid');

  // A strategy file of any name is read as saved.ss.
  await page.getByTestId('param-strategy-file').setInputFiles({ name: 'my search.ss', mimeType: 'text/plain', buffer: strategy });
  await expect(page.getByTestId('param-strategy-name')).toContainText('my search.ss (');
  await expect(page.getByTestId('param-strategy-note')).toBeVisible();
  await expect(validation).toHaveAttribute('data-state', 'ok');
  await look(page, page.getByTestId('parameter-form'), '10-strategy-chosen', browserName);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-program')).toHaveText('BLASTN (search strategy my search.ss)');
  await expect(page.getByTestId('run-1-option')).toContainText('BLASTN (search strategy my search.ss)');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  await expect(page.getByTestId('detail-section')).toContainText('Identities = 245/247 (99%)');
  await showDotPlot(page);
  await expect(page.getByTestId('dotplot-canvas')).toHaveAttribute('data-segments', '1');
  await look(page, page.getByTestId('results-panel'), '11-strategy-results', browserName, 3600, async () => {
    for (const id of ['graphic-canvas', 'dotplot-canvas']) {
      await expect.poll(() => page.getByTestId(id).evaluate((c: HTMLCanvasElement) => Math.abs(c.width - c.clientWidth * devicePixelRatio)), id).toBeLessThanOrEqual(1);
    }
  });
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-program')).toHaveText('BLASTN (search strategy my search.ss)');
  await expect(page.getByTestId('run-strategy')).toContainText('saved.ss: my search.ss, ');
  const warnings = page.getByTestId('run-diagnostics');
  await expect(warnings).toContainText('Overriding query in saved strategy');
  await expect(warnings).toContainText('Overriding database/subject in saved strategy');
  await expect(warnings).toContainText('cannot be overridden when using a search strategy');
  await sameAsNative(page, 1, ['blastn', '-import_search_strategy', 'saved.ss'], QUERY, SUBJECT, strategy);

  // Removed, the file is asked for again; without the option the row goes.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('param-strategy-remove').click();
  await expect(page.getByTestId('param-strategy-missing')).toBeVisible();
  await expect(validation).toHaveAttribute('data-state', 'invalid');
  await page.getByTestId('param-extra').fill('');
  await expect(row).toHaveCount(0);
  await expect(validation).toHaveAttribute('data-state', 'ok');
});

// With -db the search reads the database of the form, not the one that the file names (tests/db_search/arch_sprot), with the file's
// options: BLOSUM45 gives a second HSP that the form's BLOSUM62 does not.
test('a search strategy searches the database of the form with the options of its file', async ({ page, browserName }) => {
  const query = '>q1 first query\nLSCSNIGNSPWFGYNKCLVRRYRLLSVAVRWLTQRTLYGWIVTRAERKGYWQGEEVVMQQ\n';
  const strategy = readFileSync(join(STRATEGIES, 'blastp.matrix.ss'));
  const database: DatabaseFiles = {
    db: 'cpXg',
    files: ['phr', 'pin', 'psq', 'pdb', 'pog', 'pos', 'pot', 'ptf', 'pto'].map((extension) => ({
      name: `cpXg.${extension}`,
      mimeType: 'application/octet-stream',
      buffer: readFileSync(join(REPOSITORY, 'LOSAT/tests/db_search/multidb', `cpXg.${extension}`)),
    })),
  };
  await program(page, 'blastp');
  await paste(page, 'query', query);
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles(database.files);
  await expect(page.getByTestId('subject-db-selected')).toContainText('cpXg');
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-import_search_strategy saved.ss');
  await page.getByTestId('param-strategy-file').setInputFiles({ name: 'my search.ss', mimeType: 'text/plain', buffer: strategy });
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-program')).toHaveText('BLASTP (search strategy my search.ss)');
  const output = (await result(page, 1, 0)).output;
  expect(output).toContain('Database: cpXg');
  expect(output).toContain('Matrix: BLOSUM45');
  expect((await result(page, 1, 6)).output.trimEnd().split('\n')).toHaveLength(2);
  await chooseRun(page, 1);
  await look(page, page.getByTestId('results-panel'), '13-strategy-database', browserName, 3600);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-database')).toContainText('cpXg');
  await expect(page.getByTestId('run-strategy')).toContainText('saved.ss: my search.ss, ');
  await expect(page.getByTestId('run-diagnostics')).toContainText('Overriding database/subject in saved strategy');
  await sameAsNative(page, 1, ['blastp', '-import_search_strategy', 'saved.ss'], query, database, strategy);
});

// The file's program searches, not the form's: the results name it, and count the sequences as it reads them.
const CODING =
  'ATGTTTCCTTGTGATGTTGAAAATTGGTGTACTCATTGTGATCAACAAGATATTGATGTTCAATGTTGGGAAATTTGGTGTTGGTGGCCTTGTATTTGTGTTTTTCTGCAATTTGTTGAATGGCTGGTTGGTGAATGGTGGCATAATGAAGTTGATTGGTGTTATCATTCTGTTCAAATG';
const CODED = 'MFPCDVENWCTHCDQQDIDVQCWEIWCWWPCICVFLQFVEWLVGEWWHNEVDWCYHSVQM';
for (const { form, searched, file, subject, length, difference } of [
  { form: 'blastx', searched: 'TBLASTX', file: 'tblastx.sub.ss', subject: `>n1\n${CODING}\n`, length: '180 nt', difference: undefined },
  // The form counts the letters of the protein that are nucleotide codes; BLASTX reads all of them.
  { form: 'tblastx', searched: 'BLASTX', file: 'blastx.sub.ss', subject: `>p1\n${CODED}\n`, length: '60 aa', difference: 'Read by BLASTX (search strategy other.ss), 1 record differs from the record table (record 1 (p1): length 60 instead of 40).' },
]) {
  test(`a ${form.toUpperCase()} search with a search strategy of ${searched} shows the results of ${searched}`, async ({ page, browserName }) => {
    const query = `>q1\n${CODING}\n`;
    const strategy = readFileSync(join(STRATEGIES, file));
    await program(page, form);
    await paste(page, 'query', query);
    await paste(page, 'subject', subject);
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-import_search_strategy saved.ss');
    await page.getByTestId('param-strategy-file').setInputFiles({ name: 'other.ss', mimeType: 'text/plain', buffer: strategy });
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    await expect(page.getByTestId('results-program')).toHaveText(`${searched} (search strategy other.ss)`);
    const readDifference = page.getByTestId('results-subject-read-diff');
    if (difference === undefined) await expect(readDifference).toHaveCount(0);
    else await expect(readDifference).toHaveText(difference);
    await expect(page.getByTestId('results-subject-length')).toHaveText(length);
    await shoot(page, `12-strategy-${form}-${searched.toLowerCase()}`, browserName);
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-program')).toHaveText(`${searched} (search strategy other.ss)`);
    await expect(page.getByTestId('run-diagnostics')).toContainText('in saved strategy');
    await sameAsNative(page, 1, [form, '-import_search_strategy', 'saved.ss'], query, subject, strategy);
  });
}

// -dryrun: the run reads the arguments and the settings and searches nothing (NCBI BLAST+ 2.17.0); the
// results say so in place of "no hits", and a -logfile file of the run is made, empty.
test('a dry run says that it searched nothing', async ({ page, browserName }) => {
  const dryRun = 'This run was a dry run (-dryrun): LOSAT read the arguments and the settings and ran no search.';
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-dryrun -logfile run.log');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  const notice = page.getByTestId('results-notice');
  await expect(notice).toHaveCount(1);
  await expect(notice).toHaveAttribute('data-kind', 'dry-run');
  await expect(notice).toHaveText(dryRun);
  await expect(page.getByTestId('section-graphic')).toHaveCount(0);
  await expect(page.getByTestId('results-dotplot')).toHaveCount(0);
  await shoot(page.getByTestId('results-panel'), '05-dry-run', browserName);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-dry-run')).toHaveText('a dry run: no search');
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('format-run-files').click();
  await expect(page.getByTestId('run-file-0').getByTestId('run-file-empty')).toHaveText('The file is empty.');
});

// The search strategy file of -export_search_strategy (line RG item F1w; ABI v2 §5 stream 8) is a file of the run as the
// file of -logfile is: shown under its option after the formats, named as the CLI's file (line RG item F1w-r2: `s.asn`
// for `./s.asn`) and saved as the CLI writes it. A name that the CLI cannot open is NCBI's error before the run, as on the
// command line: also a name in a folder that the run's files do not have (line RG item F1w-r2: `out/s.asn`, as the CLI
// run in a folder of the query and the subject only).
test('the file of -export_search_strategy is a file of the run, saved as the CLI writes it', async ({ page, browserName }, testInfo) => {
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the file: ${NO_NATIVE_REASON}` });
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  const extra = page.getByTestId('param-extra');
  const validation = page.getByTestId('argv-validation');
  for (const name of ['/etc/s.asn', 'out/s.asn']) {
    await extra.fill(`-export_search_strategy ${name}`);
    await expect(validation).toHaveAttribute('data-state', 'invalid');
    await expect(validation).toContainText(`Argument "export_search_strategy". File is not accessible:  \`${name}'`);
  }
  await extra.fill('-export_search_strategy ./s.asn -logfile run.log');
  await expect(validation).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  const tab = page.getByTestId('format-run-files');
  await expect(tab).toHaveText('-export_search_strategy s.asn, -logfile run.log');
  await tab.click();
  const file = page.getByTestId('run-file-0');
  await expect(file.getByTestId('run-file-name')).toHaveText('s.asn');
  await expect(file.getByTestId('run-file-text')).toContainText('Blast4-request ::= {');
  await shoot(page.getByTestId('results-outputs'), '09-outputs-strategy', browserName);
  const saved = await downloaded(page, () => page.getByTestId('run-file-download-0').click());
  expect(saved.name).toMatch(/^losat-run1-blastn-.*Z\.export_search_strategy\.s\.asn$/);
  await page.getByTestId('results-download-all').click();
  const item = page.getByTestId('results-download-menu').getByTestId('results-download-run-file-0');
  await expect(item).toHaveText('s.asn (-export_search_strategy)');
  expect(await downloaded(page, () => item.click())).toEqual(saved);
  if (NATIVE !== undefined) {
    const directory = nativeDirectory(QUERY, SUBJECT);
    const words = ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-num_threads', '1', '-export_search_strategy'];
    const missing = spawnSync(NATIVE, [...words, 'out/s.asn'], { cwd: directory });
    expect(missing.status, 'blastn -export_search_strategy out/s.asn without a folder out').toBe(1);
    expect(missing.stderr.toString('utf8')).toContain('Argument "export_search_strategy". File is not accessible:  `out/s.asn\'');
    const cli = spawnSync(NATIVE, [...words, './s.asn'], { cwd: directory });
    expect(cli.status, cli.stderr.toString('utf8')).toBe(0);
    expect(saved.bytes.equals(readFileSync(join(directory, 's.asn'))), "blastn -export_search_strategy ./s.asn: the CLI's file s.asn").toBe(true);
  }
});

// One path is one file of the run, as on the command line (line RG item F1w-r3): psiblast `-logfile L -out_pssm L` gives
// the CLI's file `L`, the PSSM (NCBI 2.17.0 opens the log first; the PSSM file removes the file of its name and makes
// another), shown and saved once under -out_pssm. Before, the run gave `L` twice and the Outputs showed the empty log.
test('a file that -logfile and -out_pssm both name is the PSSM file, saved as the CLI writes it', async ({ page }, testInfo) => {
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the file: ${NO_NATIVE_REASON}` });
  const query = readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta/psiblast/q1b_gi.faa'), 'utf8');
  const subject = readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta/psiblast/q1_subj_ids.faa'), 'utf8');
  await program(page, 'psiblast');
  await paste(page, 'query', query);
  await paste(page, 'subject', subject);
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill('2');
  await page.getByTestId('param-out_pssm').fill('L');
  await page.getByTestId('param-save_pssm_after_last_round').check();
  await page.getByTestId('param-extra').fill('-logfile L');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  const tab = page.getByTestId('format-run-files');
  await expect(tab).toHaveText('-out_pssm L');
  await tab.click();
  await expect(page.getByTestId('run-file-download-1')).toHaveCount(0);
  await expect(page.getByTestId('run-file-0').getByTestId('run-file-name')).toHaveText('L');
  const saved = await downloaded(page, () => page.getByTestId('run-file-download-0').click());
  expect(saved.name).toMatch(/^losat-run1-.*Z\.out_pssm\.L$/);
  if (NATIVE !== undefined) {
    const directory = nativeDirectory(query, subject);
    const words = ['psiblast', '-query', 'query.fa', '-subject', 'subject.fa', '-num_iterations', '2', '-out_pssm', 'L'];
    const cli = spawnSync(NATIVE, [...words, '-save_pssm_after_last_round', '-logfile', 'L', '-num_threads', '1'], { cwd: directory });
    expect(cli.status, cli.stderr.toString('utf8')).toBe(0);
    expect(saved.bytes.equals(readFileSync(join(directory, 'L'))), "psiblast -logfile L -out_pssm L: the CLI's file L").toBe(true);
  }
});

// A search strategy file of the name of another file that the run writes is that one file of the run too, as on the
// command line (line WQA D37): blastp `-logfile L -export_search_strategy L` gives the CLI's strategy file `L` (NCBI
// 2.17.0 opens the log first; the strategy file empties it and writes its requests), and psiblast
// `-export_search_strategy S -out_pssm S` the CLI's PSSM file `S` (the PSSM file removes the strategy's file and makes
// another). Each is shown and saved once, under the option whose bytes it holds. Before, the run was refused as the file
// of the other option.
test('a file that -export_search_strategy and -logfile or -out_pssm both name is the CLI\'s file of the run', async ({ page, browserName }, testInfo) => {
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the files: ${NO_NATIVE_REASON}` });
  const query = readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta/psiblast/q1b_gi.faa'), 'utf8');
  const subject = readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta/psiblast/q1_subj_ids.faa'), 'utf8');
  await program(page, 'blastp');
  await paste(page, 'query', query);
  await paste(page, 'subject', subject);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-logfile L -export_search_strategy L');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  const tab = page.getByTestId('format-run-files');
  await expect(tab).toHaveText('-export_search_strategy L');
  await tab.click();
  await expect(page.getByTestId('run-file-download-1')).toHaveCount(0);
  const file = page.getByTestId('run-file-0');
  await expect(file.getByTestId('run-file-name')).toHaveText('L');
  await expect(file.getByTestId('run-file-text')).toContainText('Blast4-request ::= {');
  await shoot(page.getByTestId('results-outputs'), '10-outputs-log-strategy', browserName);
  const strategy = await downloaded(page, () => page.getByTestId('run-file-download-0').click());
  expect(strategy.name).toMatch(/^losat-run1-blastp-.*Z\.export_search_strategy\.L$/);

  // On a page of its own: its run is run 1.
  await openSearch(page);
  await program(page, 'psiblast');
  await paste(page, 'query', query);
  await paste(page, 'subject', subject);
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill('2');
  await page.getByTestId('param-out_pssm').fill('S');
  await page.getByTestId('param-save_pssm_after_last_round').check();
  await page.getByTestId('param-extra').fill('-export_search_strategy S');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await expect(tab).toHaveText('-out_pssm S');
  await tab.click();
  await expect(page.getByTestId('run-file-download-1')).toHaveCount(0);
  await expect(page.getByTestId('run-file-0').getByTestId('run-file-name')).toHaveText('S');
  const pssm = await downloaded(page, () => page.getByTestId('run-file-download-0').click());
  expect(pssm.name).toMatch(/^losat-run1-.*Z\.out_pssm\.S$/);

  // TBLASTX writes the messages of its run to the file of -logfile, here the strategy's file `L`: Run details names
  // that file as Outputs shows it and says nothing of which messages it still holds (DECISIONS 66: the strategy's
  // first write is over the -max_target_seqs 1 warning, as on the command line). Before, it said that the messages
  // were in a file of -logfile under Outputs, which showed none.
  await openSearch(page);
  await program(page, 'tblastx');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await openParameters(page);
  // "Max target sequences" is a field of the form (the extra words may not repeat it).
  await page.getByTestId('param-max_target_seqs').selectOption('other');
  await page.getByTestId('param-max_target_seqs-other').fill('1');
  await page.getByTestId('param-extra').fill('-logfile L -export_search_strategy L');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await expect(tab).toHaveText('-export_search_strategy L');
  await tab.click();
  const tblastx = await downloaded(page, () => page.getByTestId('run-file-download-0').click());
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-diagnostics-place')).toHaveText(
    "The run's warnings are sent to the file of the run's -logfile, the same file as its -export_search_strategy, shown under Outputs as -export_search_strategy L.",
  );
  await expect(page.getByTestId('run-diagnostics')).toHaveCount(0);
  await shoot(page.getByTestId('run-details'), '10-details-log-strategy', browserName);
  if (NATIVE !== undefined) {
    const nucleotides = nativeDirectory(QUERY, SUBJECT);
    const words = ['tblastx', '-query', 'query.fa', '-subject', 'subject.fa', '-max_target_seqs', '1', '-logfile', 'L', '-export_search_strategy', 'L', '-num_threads', '1'];
    const cli = spawnSync(NATIVE, words, { cwd: nucleotides });
    expect(cli.status, cli.stderr.toString('utf8')).toBe(0);
    expect(cli.stderr.toString('utf8'), 'tblastx -logfile L -export_search_strategy L: standard error').toBe('');
    expect(tblastx.bytes.equals(readFileSync(join(nucleotides, 'L'))), "tblastx -logfile L -export_search_strategy L: the CLI's file L").toBe(true);
  }
  if (NATIVE !== undefined) {
    const directory = nativeDirectory(query, subject);
    const blastp = spawnSync(NATIVE, ['blastp', '-query', 'query.fa', '-subject', 'subject.fa', '-logfile', 'L', '-export_search_strategy', 'L', '-num_threads', '1'], { cwd: directory });
    expect(blastp.status, blastp.stderr.toString('utf8')).toBe(0);
    expect(strategy.bytes.equals(readFileSync(join(directory, 'L'))), "blastp -logfile L -export_search_strategy L: the CLI's file L").toBe(true);
    const words = ['psiblast', '-query', 'query.fa', '-subject', 'subject.fa', '-num_iterations', '2', '-out_pssm', 'S'];
    const psiblast = spawnSync(NATIVE, [...words, '-save_pssm_after_last_round', '-export_search_strategy', 'S', '-num_threads', '1'], { cwd: directory });
    expect(psiblast.status, psiblast.stderr.toString('utf8')).toBe(0);
    expect(pssm.bytes.equals(readFileSync(join(directory, 'S'))), "psiblast -export_search_strategy S -out_pssm S: the CLI's file S").toBe(true);
  }
});
