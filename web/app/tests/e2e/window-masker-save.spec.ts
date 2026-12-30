// End-to-end tests for saving browser-made WindowMasker counts under a taxonomy ID,
// ReplaceCountsDialog, CountsLine "Made in this browser", cross-tab BroadcastChannel sync and
// Web Lock busy refusal, -ustat/-in saved counts pickers, the marks of tool
// runs, Download output/warnings button labels, inflated .gz session-file ref-counting
// when removed while queued or running, and the 64 MiB save page JS heap limit in Chromium.
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { closeSync, copyFileSync, mkdirSync, openSync, readFileSync, writeFileSync, writeSync } from 'node:fs';
import { join } from 'node:path';
import { gzipSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE, ORIGIN, storageStarted } from './support/browser';
import { lineSettled, madeCopySaved, savedCountsRead } from './support/download-line';
import { REPOSITORY } from './support/harness-server';
import { reachByKeys, tabForward } from './support/keyboard';
import { focused, focusedOnceRendered, ringed } from './support/live';
import { expectRunMarks } from './support/marks';
import { NATIVE, nativeExpectation, NO_NATIVE_REASON } from './support/native';
import { reload } from './support/navigate';
import { E2E_ORIGIN } from './support/origin';
import {
  checked,
  chooseRun,
  described,
  openFiles,
  openParameters,
  openSearch,
  openToolTab,
  pickRun,
  program,
  storedOutputs,
  submit,
  task,
  waitStatus,
} from './support/search';

const COUNTS_FIXTURE = 'LOSAT/tests/winmask/counts/mg1655_u9.obinary';
const BLASTN_REG_DIR = join(REPOSITORY, 'LOSAT/tests/fixtures/blastn_regression/inputs');
const FLAG = 'window_masker_db';
const TAXID = 562;
const COUNTS_URL = `https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/${TAXID}/wmasker.obinary`;
const LAST_MODIFIED = 'Thu, 01 Oct 2026 08:00:00 GMT';
const MIB = 1024 * 1024;

test.setTimeout(600_000);

const sha256 = (bytes: Uint8Array | string): string => createHash('sha256').update(bytes).digest('hex');

interface StubSite {
  gate: Promise<void> | undefined;
  readonly away: string[];
}

/** Stubs NCBI FTP for taxonomy ID 562 using the repository fixture (never contacts NCBI). */
async function stubCountsSite(page: Page): Promise<StubSite> {
  const fixtureBytes = readFileSync(join(REPOSITORY, COUNTS_FIXTURE));
  const site: StubSite = { gate: undefined, away: [] };
  page.on('request', (request) => {
    const url = request.url();
    if (/^https?:/.test(url) && !url.startsWith(E2E_ORIGIN)) site.away.push(url);
  });
  await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, async (route) => {
    const cors = {
      'Access-Control-Allow-Origin': '*',
      'Access-Control-Expose-Headers': 'Content-Range, Content-Length, Last-Modified',
    };
    if (route.request().url() !== COUNTS_URL) {
      await route.fulfill({ status: 404, headers: cors, body: 'Not Found' });
      return;
    }
    const gate = site.gate;
    site.gate = undefined;
    await gate;
    await route.fulfill({
      status: 200,
      headers: {
        ...cors,
        'Content-Type': 'application/octet-stream',
        'Content-Length': String(fixtureBytes.length),
        'Last-Modified': LAST_MODIFIED,
      },
      body: fixtureBytes,
    });
  });
  return site;
}

function trackExternalNet(page: Page): string[] {
  const external: string[] = [];
  page.on('request', (req) => {
    const url = req.url();
    if (!url.startsWith(ORIGIN) && !url.startsWith('blob:') && !url.startsWith('data:')) external.push(url);
  });
  return external;
}

async function openWindowMasker(page: Page): Promise<void> {
  await openSearch(page);
  await openToolTab(page, 'tab-windowmasker');
  await described(page, 'wm-panel', 'ready');
}

async function showWmTab(page: Page): Promise<void> {
  await openToolTab(page, 'tab-windowmasker');
  await described(page, 'wm-panel', 'ready');
}

async function openWmOptions(page: Page): Promise<void> {
  const toggle = page.getByTestId('wm-options-toggle');
  if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
  await expect(page.getByTestId('wm-parameter-form')).toBeVisible();
}

async function submitWm(page: Page): Promise<void> {
  await checked(page, 'wm-panel');
  await page.getByTestId('wm-run-losat').click();
}

async function clearWmFasta(page: Page): Promise<void> {
  const clearBtn = page.getByTestId('wm-fasta-clear');
  if ((await clearBtn.count()) > 0) await clearBtn.click();
  const list = page.locator('[data-testid="wm-fasta-list"] > li');
  while ((await list.count()) > 0) await page.getByTestId('wm-fasta-remove-0').click();
}

async function addWmFastaFile(page: Page, name: string, buffer: Buffer): Promise<void> {
  const before = await page.locator('[data-testid="wm-fasta-list"] > li').count();
  await page.getByTestId('wm-fasta-files').setInputFiles([{ name, mimeType: 'application/octet-stream', buffer }]);
  await expect(page.locator('[data-testid="wm-fasta-list"] > li').nth(before)).toHaveAttribute('data-status', 'ready', {
    timeout: 60_000,
  });
}

async function downloadToolActiveTab(page: Page): Promise<Buffer> {
  const [download] = await Promise.all([
    page.waitForEvent('download'),
    page.getByTestId('tool-output-download').click(),
  ]);
  return readFileSync((await download.path())!);
}

/** Deterministic nucleotide genome with repeated motifs so WindowMasker masks real intervals. */
function makeSyntheticGenome(targetBytes: number): Buffer {
  const alphabet = 'ACGT';
  const motif = 'ACGTTGCAAAGCTTAGGCTA'.repeat(4);
  const lines: string[] = ['>synth_chr1'];
  let written = lines[0]!.length + 1;
  let state = 0x13579bdf;
  let lineIndex = 0;
  while (written < targetBytes) {
    let line: string;
    if (lineIndex % 8 === 0) {
      line = motif;
    } else {
      line = '';
      for (let i = 0; i < 80; i++) {
        state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
        line += alphabet[(state >>> 30) & 3]!;
      }
    }
    lines.push(line);
    written += line.length + 1;
    lineIndex++;
  }
  return Buffer.from(`${lines.join('\n')}\n`);
}

function runNativeWindowMasker(
  args: readonly string[],
  cwd: string,
  outFile?: string,
): { readonly status: number; readonly stdout: Buffer; readonly stderr: Buffer; readonly file?: Buffer } {
  if (NATIVE === undefined) throw new Error(NO_NATIVE_REASON);
  const res = spawnSync(NATIVE, ['windowmasker', ...args], { cwd, maxBuffer: 1 << 30 });
  if (res.error) throw res.error;
  return {
    status: res.status ?? -1,
    stdout: res.stdout,
    stderr: res.stderr,
    ...(outFile === undefined ? {} : { file: readFileSync(join(cwd, outFile)) }),
  };
}

test('Save, Replace (over download and made copy, Escape cancels to Save), Use in BLASTN, and Delete', async ({
  page,
}) => {
  const site = await stubCountsSite(page);
  await openSearch(page);

  // 1) Download taxid 562 from stubbed FTP first so Replace over a download is tested.
  await program(page, 'blastn');
  await openParameters(page);
  await page.getByTestId(`param-${FLAG}`).check();
  await page.getByTestId(`param-${FLAG}-taxid`).fill(String(TAXID));
  await page.getByTestId('counts-download').click();
  await lineSettled(page.getByTestId('counts-note'));
  await expect(page.getByTestId('counts-note')).toHaveText(/^(?:Saved in this browser|Kept in this tab only) \(2026-10-01, 568\.6[\s\u00a0]kB\)$/);
  expect(site.away).toEqual([COUNTS_URL]);

  // 2) Make counts in WindowMasker tab (run 1).
  await showWmTab(page);
  await page.getByTestId('wm-fasta-input').fill('>g1\nACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTA\n');
  await submitWm(page);
  await waitStatus(page, 1, 'completed', 120_000);
  await pickRun(page, 1);
  await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', '1');

  // Check §4.6 Download warnings button label when stderr tab is present.
  if ((await page.getByTestId('tool-tab-stderr').count()) > 0) {
    await page.getByTestId('tool-tab-stderr').click();
    await expect(page.getByTestId('tool-output-download')).toContainText('Download warnings (');
  }

  // Open -out file tab and trigger Replace dialog over the downloaded copy.
  await page.getByTestId('tool-tab-file-0').click();
  await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
  await page.getByTestId('tool-save-taxid-button').click();
  await madeCopySaved(page);
  const dialog = page.getByTestId('replace-counts-dialog');
  await expect(dialog).toBeVisible();
  await expect(page.getByTestId('replace-counts-message')).toHaveText(
    /^Counts for 562 are saved \(ftp\.ncbi\.nlm\.nih\.gov, 2026-10-01, 568\.6[\s\u00a0]kB\)\. Replace them with wmasker\.ascii of run 1\?$/,
  );

  // Escape cancels and returns focus to Save.
  await page.keyboard.press('Escape');
  await expect(dialog).not.toBeVisible();
  await expect(page.getByTestId('tool-save-taxid-button')).toBeFocused();

  // The dialog opens on Cancel, the choice that keeps the saved counts: Enter cancels too.
  await page.getByTestId('tool-save-taxid-button').click();
  await madeCopySaved(page);
  await expect(dialog).toBeVisible();
  await expect(page.getByTestId('replace-counts-cancel')).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(dialog).not.toBeVisible();
  await expect(page.getByTestId('tool-save-taxid-button')).toBeFocused();

  // Save again and confirm Replace.
  await page.getByTestId('tool-save-taxid-button').click();
  await madeCopySaved(page);
  await expect(dialog).toBeVisible();
  await page.getByTestId('replace-counts-confirm').click();
  await madeCopySaved(page);
  await expect(dialog).not.toBeVisible();
  await expect(page.getByTestId('tool-save-status')).toHaveText(
    /^(?:Saved for taxonomy ID 562\.|Kept in this tab only for taxonomy ID 562\.)$/,
  );

  // 3) Make a second counts run (run 2) and Replace over the made copy.
  await showWmTab(page);
  await submitWm(page);
  await waitStatus(page, 2, 'completed', 120_000);
  await pickRun(page, 2);
  await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', '2');
  await page.getByTestId('tool-tab-file-0').click();
  await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
  await page.getByTestId('tool-save-taxid-button').click();
  await madeCopySaved(page);
  await expect(dialog).toBeVisible();
  await expect(page.getByTestId('replace-counts-message')).toHaveText(
    /^Counts for 562 are saved \(made in this browser by run 1, \d{4}-\d{2}-\d{2}, .+\)\. Replace them with wmasker\.ascii of run 2\?$/,
  );
  await page.getByTestId('replace-counts-confirm').click();
  await madeCopySaved(page);
  await expect(page.getByTestId('tool-save-status')).toHaveText(
    /^(?:Saved for taxonomy ID 562\.|Kept in this tab only for taxonomy ID 562\.)$/,
  );

  // 4) "Use in BLASTN" switches to -window_masker_taxid 562 and shows Made in this browser.
  await page.getByTestId('tool-use-in-blastn').click();
  await expect(page.getByTestId('tab-search')).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId(`param-${FLAG}`)).toBeChecked();
  await expect(page.getByTestId(`param-${FLAG}-by`)).toHaveValue('taxid');
  await expect(page.getByTestId(`param-${FLAG}-taxid`)).toHaveValue(String(TAXID));
  await lineSettled(page.getByTestId('counts-note'));
  await expect(page.getByTestId('counts-note')).toHaveText(
    /^(?:Made in this browser|Made in this tab only) \(\d{4}-\d{2}-\d{2}, .+\)$/,
  );
  await expect(page.getByTestId('counts-download')).toHaveCount(0);
  await expect(page.getByTestId('counts-delete')).toBeVisible();

  // 6) Delete removes the made copy and brings Download back.
  await page.getByTestId('counts-delete').click();
  await lineSettled(page.getByTestId('counts-note'));
  await expect(page.getByTestId('counts-note')).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
  await expect(page.getByTestId('counts-download')).toBeVisible();
  expect(site.away).toEqual([COUNTS_URL]);
});

test('a made copy saved for 562 is read after a reload: CountsLine says Made in this browser, and the -ustat and -in selects list it', async ({
  page,
}) => {
  const site = await stubCountsSite(page);
  await openSearch(page);
  const backend = await storageStarted(page);
  test.skip(backend !== 'opfs', 'a copy kept across a reload needs OPFS');

  await showWmTab(page);
  await page.getByTestId('wm-fasta-input').fill('>g1\nACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTA\n');
  await submitWm(page);
  await waitStatus(page, 1, 'completed', 120_000);
  await pickRun(page, 1);
  await page.getByTestId('tool-tab-file-0').click();
  await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
  await page.getByTestId('tool-save-taxid-button').click();
  await madeCopySaved(page);
  await expect(page.getByTestId('tool-save-status')).toHaveText('Saved for taxonomy ID 562.');

  await reload(page);
  await described(page);
  await program(page, 'blastn');
  await openParameters(page);
  await page.getByTestId(`param-${FLAG}`).check();
  await page.getByTestId(`param-${FLAG}-taxid`).fill(String(TAXID));
  await lineSettled(page.getByTestId('counts-note'));
  await expect(page.getByTestId('counts-note')).toHaveText(/^Made in this browser \(\d{4}-\d{2}-\d{2}, .+\)$/);
  await expect(page.getByTestId('counts-download')).toHaveCount(0);

  await showWmTab(page);
  await page.getByTestId('wm-stage-mask').check();
  await savedCountsRead(page, 'ustat');
  // Once read, the row's note on the read goes.
  await expect(page.getByTestId('wm-ustat-saved-note')).toHaveCount(0);
  const ustatOption = page.locator('[data-testid="wm-ustat-select"] option[value="saved:562"]');
  await expect(ustatOption).toHaveCount(1);
  await expect(ustatOption).toContainText('windowmasker/562/wmasker.obinary (made in this browser,');

  await page.getByTestId('wm-stage-convert').check();
  await savedCountsRead(page, 'convert');
  const convertOption = page.locator('[data-testid="wm-convert-select"] option[value="saved:562"]');
  await expect(convertOption).toHaveCount(1);
  await expect(convertOption).toContainText('windowmasker/562/wmasker.obinary (made in this browser,');
  // With counts to pick, "Counts file" names the select.
  await expect(page.getByTestId('wm-convert-select')).toHaveAccessibleName(/^Counts file\s*-in$/);
  expect(site.away).toEqual([]);
});

/** The BroadcastChannel whose message ends the Data worker's held first read of the saved counts' list (failFirstListRead). */
const LIST_GATE = 'losat-e2e-list-gate';
const LIST_REFUSAL = 'the test refused to read the directory';

/**
 * Holds the Data worker's first read of the saved WindowMasker counts until a message on LIST_GATE, then fails it: the
 * first iteration of the `windowmasker` directory (OpfsCountsStore.listCounts, its one reader) waits, then rejects with a
 * NotReadableError; every later one is the browser's. The worker is served with that in front of it, as
 * window-masker-taxid.spec.ts serves a held storage (holdStorage).
 */
async function failFirstListRead(page: Page): Promise<void> {
  await page.context().route('**/assets/data-worker-*.js', async (route) => {
    const response = await route.fetch();
    const wrapper =
      "{ if (typeof FileSystemDirectoryHandle === 'function') { " +
      `const gate = new Promise((resolve) => { const channel = new BroadcastChannel('${LIST_GATE}'); ` +
      'channel.onmessage = () => { channel.close(); resolve(); }; }); ' +
      'const D = FileSystemDirectoryHandle.prototype; const tagged = new WeakSet(); const dir = D.getDirectoryHandle; ' +
      'const entries = D.entries; let first = true; ' +
      'D.getDirectoryHandle = function (name, ...rest) { const got = dir.call(this, name, ...rest); ' +
      "return name === 'windowmasker' ? got.then((handle) => { tagged.add(handle); return handle; }) : got; }; " +
      'D.entries = function (...args) { if (!first || !tagged.has(this)) return entries.apply(this, args); first = false; ' +
      `const it = { next: () => gate.then(() => Promise.reject(new DOMException('${LIST_REFUSAL}', 'NotReadableError'))), ` +
      '[Symbol.asyncIterator]() { return it; } }; return it; }; } }\n';
    await route.fulfill({ response, body: wrapper + (await response.text()) });
  });
}

// Review r1 M1, L5 and L6 of #2236 (line WUX, 2026-12-23): a failed read of the saved counts showed its reason in the row
// but told a screen reader nothing, and nothing but leaving the tab and coming back read them again.
test('a read of the saved counts that fails: the row looks, says why with Try again, tells it as an alert, and Try again reads them again', async ({
  page,
}) => {
  await failFirstListRead(page);
  await openSearch(page);
  const backend = await storageStarted(page);
  test.skip(backend !== 'opfs', "the read held and failed is the OPFS store's");

  await showWmTab(page);
  await page.getByTestId('wm-stage-mask').check();
  const pick = page.getByTestId('wm-ustat-pick');
  const note = page.getByTestId('wm-ustat-saved-note');
  await expect(pick).toHaveAttribute('data-saved-counts', 'reading');
  await expect(note).toHaveText('Looking for saved counts…');

  await page.evaluate((name) => {
    const channel = new BroadcastChannel(name);
    channel.postMessage('fail');
    channel.close();
  }, LIST_GATE);
  await savedCountsRead(page, 'ustat');
  const failure = `The saved counts could not be read: ${LIST_REFUSAL}`;
  await expect(pick).toHaveAttribute('data-saved-counts', 'failed');
  await expect(note).toHaveText(`${failure} Try again`);
  await expect(page.getByTestId('announce-alert')).toHaveText(failure);

  // Pressed from the keyboard, the button goes as the read starts: the focus goes to the row's Choose file….
  await page.getByTestId('wm-ustat-saved-retry').focus();
  await page.keyboard.press('Enter');
  await savedCountsRead(page, 'ustat');
  await expect(pick).toHaveAttribute('data-saved-counts', 'ready');
  await expect(note).toHaveCount(0);
  await expect(page.getByTestId('wm-ustat-choose')).toBeFocused();
});

// Review FOCUSDEV finding 1 (line WPUB-COLTITLE, 2026-12-24): Try again also goes without a press, as the list is read
// again when another tab saves, deletes or downloads counts (or this tab does): the focus on it fell to the page's body.
test('Try again that goes as another tab downloads counts gives its focus to the row, not to the page (WA2-AX-04)', async ({
  page,
}) => {
  await failFirstListRead(page);
  await openSearch(page);
  const backend = await storageStarted(page);
  test.skip(backend !== 'opfs', "the read held and failed is the OPFS store's");

  await showWmTab(page);
  await page.getByTestId('wm-stage-mask').check();
  const pick = page.getByTestId('wm-ustat-pick');
  await expect(pick).toHaveAttribute('data-saved-counts', 'reading');
  await page.evaluate((name) => {
    const channel = new BroadcastChannel(name);
    channel.postMessage('fail');
    channel.close();
  }, LIST_GATE);
  await savedCountsRead(page, 'ustat');
  await expect(pick).toHaveAttribute('data-saved-counts', 'failed');
  await page.getByTestId('wm-ustat-saved-retry').focus();

  // Another tab's download ends and tells the site's other tabs on the counts' channel (counts-changes.ts): this page reads
  // the list again. The word goes out here from a channel of the page's own (every other channel of the name hears it, the
  // page's included), so the page stays the one in front, where the user sees its focus. Firefox driven by Playwright
  // refused focus() in a page behind a second page that took clicks.
  await page.evaluate((taxid) => {
    const channel = new BroadcastChannel('losat-web:windowmasker');
    channel.postMessage({ deleted: taxid });
    channel.close();
  }, TAXID);

  // Try again goes with no press, and the focus is on the row's control.
  await expect(pick).toHaveAttribute('data-saved-counts', 'ready');
  await expect(page.getByTestId('wm-ustat-saved-retry')).toHaveCount(0);
  expect(await focused(page)).toBe('wm-ustat-choose');
});

// Review FOCUSDEV finding 2 (line WPUB-COLTITLE, 2026-12-24): the row's Clear goes as it is pressed, and the focus on it
// fell to the page's body; the row keeps it as it keeps Try again's.
test("the Counts file row's Clear gives its focus to the row's Choose file… (WA2-AX-04)", async ({ page }) => {
  await openWindowMasker(page);
  await page.getByTestId('wm-stage-mask').check();
  await savedCountsRead(page, 'ustat');
  for (const key of ['Enter', 'Space']) {
    await page.getByTestId('wm-ustat-file').setInputFiles({ name: 'c.obinary', mimeType: 'application/octet-stream', buffer: Buffer.from('counts') });
    await expect(page.getByTestId('wm-ustat-chosen')).toContainText('c.obinary');
    await page.getByTestId('wm-ustat-clear').focus();
    await page.keyboard.press(key);
    await expect(page.getByTestId('wm-ustat-chosen')).toHaveCount(0);
    expect(await focused(page), key).toBe('wm-ustat-choose');
  }
});

/**
 * Holds every message that the page sends to its workers (the Data worker keeps the run's files and the saved counts)
 * until `releaseMessages`, then sends them in their order: a save that a press starts waits for the run's file, its Save
 * saying "Saving…". The same in every browser, whether the counts are saved in this browser or kept in this tab only.
 */
async function holdMessages(page: Page): Promise<void> {
  await page.evaluate(() => {
    const send = Worker.prototype.postMessage;
    const held: Array<{ readonly worker: Worker; readonly args: unknown[] }> = [];
    (window as unknown as { releaseMessages: () => void }).releaseMessages = () => {
      Worker.prototype.postMessage = send;
      for (const { worker, args } of held.splice(0)) Reflect.apply(send, worker, args);
    };
    Worker.prototype.postMessage = function (this: Worker, ...args: unknown[]): void {
      held.push({ worker: this, args });
    };
  });
}

async function releaseMessages(page: Page): Promise<void> {
  await page.evaluate(() => (window as unknown as { releaseMessages: () => void }).releaseMessages());
}

// Step CLEAR4B (line WPUB-COLTITLE, 2026-12-25): "Save for taxonomy ID"'s Save was disabled while it saved, and the
// browser took the focus from it to the page's body a moment after the press (Chromium, Firefox and WebKit, by 100 ms);
// it did not get it back as the save ended (WA2-AX-04). It is aria-disabled now, as Run LOSAT is while a search starts:
// the focus stays on it, with the keyboard's ring, a press does nothing until the save ends, and the next Tab goes on
// from it. Save is reached by keys and pressed with Enter and with Space.
test('Save keeps the focus while it saves and after, and a press while it saves does nothing (WA2-AX-04)', async ({ page }) => {
  await stubCountsSite(page);
  await openSearch(page);
  await showWmTab(page);
  await page.getByTestId('wm-fasta-input').fill('>g1\nACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTA\n');
  await submitWm(page);
  await waitStatus(page, 1, 'completed', 120_000);
  await pickRun(page, 1);
  await page.getByTestId('tool-tab-file-0').click();
  const save = page.getByTestId('tool-save-taxid-button');
  await save.focus();
  await tabForward(page);
  const next = await focused(page);
  for (const [taxid, key] of [
    [TAXID, 'Enter'],
    [TAXID + 1, 'Space'],
  ] as const) {
    await page.getByTestId('tool-save-taxid-input').fill(String(taxid));
    await holdMessages(page);
    await reachByKeys(page, save);
    await page.keyboard.press(key);
    // While it saves, it has the focus once the page has rendered (a disabled Save lost it to the page's body by then);
    // it is unavailable, as a screen reader is told (aria-disabled, not disabled), and pressed then it starts nothing.
    await expect(save, key).toHaveText('Saving…');
    expect(await focusedOnceRendered(page), `${key}, while it saves`).toBe('tool-save-taxid-button');
    await expect(page.getByRole('button', { name: 'Saving…', disabled: true }), key).toBeVisible();
    await expect(save, key).toHaveAttribute('aria-disabled', 'true');
    await expect(save, key).not.toHaveAttribute('disabled');
    await page.keyboard.press(key);
    await releaseMessages(page);
    await madeCopySaved(page);
    await expect(page.getByTestId('tool-save-status'), key).toHaveText(new RegExp(`^(?:Saved|Kept in this tab only) for taxonomy ID ${taxid}\\.$`));
    await expect(page.getByTestId('tool-save-error'), key).toHaveCount(0);
    await expect(page.getByTestId('replace-counts-dialog'), key).not.toBeVisible();
    await expect(save, key).toHaveText('Save');
    expect(await focused(page), `${key}, after the save`).toBe('tool-save-taxid-button');
    expect(await ringed(page), `${key}, the ring after the save`).toBe(true);
    await tabForward(page);
    expect(await focused(page), key).toBe(next);
  }
});

test('save is refused while another tab downloads the same ID, and cross-tab changes sync across pages', async ({
  context,
  page,
}) => {
  // Pause the streamed response body after the first 100 KB on page 1 so BrowserCountsDownloader
  // acquires the real OPFS Web Lock (`beginCounts`) and stays mid-download until released.
  await page.addInitScript((targetUrl: string) => {
    const origFetch = window.fetch.bind(window);
    const win = window as Window & { __releaseCountsBody?: () => void };
    window.fetch = async (input: RequestInfo | URL, init?: RequestInit) => {
      const res = await origFetch(input, init);
      const url = typeof input === 'string' ? input : input instanceof URL ? input.href : input.url;
      if (url !== targetUrl || res.body === null) return res;
      const bytes = new Uint8Array(await res.arrayBuffer());
      const gate = new Promise<void>((resolve) => {
        win.__releaseCountsBody = resolve;
      });
      const split = Math.min(100_000, bytes.byteLength);
      const stream = new ReadableStream<Uint8Array>({
        async start(controller) {
          controller.enqueue(bytes.subarray(0, split));
          await gate;
          if (split < bytes.byteLength) controller.enqueue(bytes.subarray(split));
          controller.close();
        },
      });
      return new Response(stream, { status: res.status, statusText: res.statusText, headers: res.headers });
    };
  }, COUNTS_URL);

  await stubCountsSite(page);
  await openSearch(page);
  const backend = await storageStarted(page);
  test.skip(backend !== 'opfs', 'cross-tab Web Locks and OPFS persistence require OPFS');

  // Page 1 starts downloading taxid 562, receives headers + first 100 KB, and holds the Web Lock open. The line shows the
  // held progress once the storage has begun the download, which is the line's own work.
  await program(page, 'blastn');
  await openParameters(page);
  await page.getByTestId(`param-${FLAG}`).check();
  await page.getByTestId(`param-${FLAG}-taxid`).fill(String(TAXID));
  await page.getByTestId('counts-download').click();
  const held = /^Downloading 100\.0[\s\u00a0]kB of 568\.6[\s\u00a0]kB from ftp\.ncbi\.nlm\.nih\.gov…$/;
  await lineSettled(page.getByTestId('counts-note'), held);
  await expect(page.getByTestId('counts-note')).toHaveText(held);

  const page2 = await context.newPage();
  try {
    await openWindowMasker(page2);
    await page2.getByTestId('wm-fasta-input').fill('>g1\nACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTA\n');
    await submitWm(page2);
    await waitStatus(page2, 1, 'completed', 120_000);
    await pickRun(page2, 1);
    await page2.getByTestId('tool-tab-file-0').click();
    await page2.getByTestId('tool-save-taxid-input').fill(String(TAXID));
    await page2.getByTestId('tool-save-taxid-button').click();
    await madeCopySaved(page2);

    // Refused in place while page 1 holds the download lock.
    await expect(page2.getByTestId('tool-save-error')).toHaveText(
      `Not saved: another tab is saving or downloading the counts for ${TAXID}. Save again when it has ended.`,
    );
    await expect(page2.getByTestId('replace-counts-dialog')).not.toBeVisible();

    // Release page 1's download body -> page 1 finishes.
    await page.evaluate(() => (window as Window & { __releaseCountsBody?: () => void }).__releaseCountsBody?.());
    await lineSettled(page.getByTestId('counts-note'));
    await expect(page.getByTestId('counts-note')).toHaveText(/^Saved in this browser \(2026-10-01, 568\.6[\s\u00a0]kB\)$/);

    // Page 2 saves and replaces the download -> page 1 updates via BroadcastChannel "changed".
    await page2.getByTestId('tool-save-taxid-button').click();
    await madeCopySaved(page2);
    await expect(page2.getByTestId('replace-counts-dialog')).toBeVisible();
    await page2.getByTestId('replace-counts-confirm').click();
    await madeCopySaved(page2);
    await expect(page2.getByTestId('tool-save-status')).toHaveText('Saved for taxonomy ID 562.');
    await expect(page.getByTestId('counts-note')).toHaveText(/^Made in this browser \(\d{4}-\d{2}-\d{2}, .+\)$/, {
      timeout: 30_000,
    });

    // Page 1 deletes -> page 2's Mask saved-counts select drops saved:562. Page 2's list holds saved:562 already: its
    // Replace read the list before the status above was set, and the read that showing the tab starts keeps the list
    // `ready`, so savedCountsRead would wait for nothing here.
    await showWmTab(page2);
    await page2.getByTestId('wm-stage-mask').check();
    await expect(page2.locator('[data-testid="wm-ustat-select"] option[value="saved:562"]')).toHaveCount(1);
    await page.getByTestId('counts-delete').click();
    await lineSettled(page.getByTestId('counts-note'));
    await expect(page.getByTestId('counts-download')).toBeVisible();
    await expect(page2.locator('[data-testid="wm-ustat-select"] option[value="saved:562"]')).toHaveCount(0, {
      timeout: 30_000,
    });
  } finally {
    await page2.close();
  }
});

test.describe('real reactors and native CLI parity', () => {
  test.skip(!BUILD_HAS_ENGINE, 'needs the engine build (LOSAT_WEB_REACTORS)');
  test.skip(NATIVE === undefined, NO_NATIVE_REASON);

  test('made counts (ascii, binary, obinary) saved for 562 match native BLASTN -window_masker_taxid', async ({
    page,
  }, testInfo) => {
    const away = trackExternalNet(page);
    const nativeDir = testInfo.outputPath('native-taxid');
    const wmDir = join(nativeDir, 'wm', String(TAXID));
    mkdirSync(wmDir, { recursive: true });

    const genomeBytes = makeSyntheticGenome(40 * 1024);
    // Derive query & subject from the generated genome so hits exist and repeats get masked.
    const genomeText = genomeBytes.toString('utf8');
    const seqLines = genomeText.split('\n').slice(1).filter((l) => l.length > 0);
    const queryBytes = Buffer.from(`>q1\n${seqLines.slice(0, 12).join('\n')}\n`);
    const subjectBytes = Buffer.from(`>s1\n${seqLines.slice(0, 60).join('\n')}\n`);
    writeFileSync(join(nativeDir, 'genome.fa'), genomeBytes);
    writeFileSync(join(nativeDir, 'query.fa'), queryBytes);
    writeFileSync(join(nativeDir, 'subject.fa'), subjectBytes);

    await openWindowMasker(page);
    await addWmFastaFile(page, 'genome.fa', genomeBytes);

    let runNo = 0;

    for (const fmt of ['ascii', 'binary', 'obinary'] as const) {
      await showWmTab(page);
      await page.getByTestId('wm-stage-mk_counts').check();
      await page.getByTestId('wm-param-sformat').selectOption(fmt);
      await expect(page.getByTestId('wm-out')).toHaveValue(`wmasker.${fmt}`);
      await submitWm(page);
      runNo++;
      const mkRun = runNo;
      await waitStatus(page, mkRun, 'completed', 180_000);
      await pickRun(page, mkRun);
      await page.getByTestId('tool-tab-file-0').click();
      const countsBytes = await downloadToolActiveTab(page);

      // Check counts bytes match native windowmasker -mk_counts -sformat <fmt>.
      const nativeMk = runNativeWindowMasker(
        ['-mk_counts', '-sformat', fmt, '-in', 'genome.fa', '-out', `wmasker.${fmt}`],
        nativeDir,
        `wmasker.${fmt}`,
      );
      expect(nativeMk.status).toBe(0);
      expect(sha256(countsBytes), `${fmt} counts sha256`).toBe(sha256(nativeMk.file!));

      // Save for taxonomy ID 562 (confirm Replace after first format).
      await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
      await page.getByTestId('tool-save-taxid-button').click();
      await madeCopySaved(page);
      if (fmt !== 'ascii') {
        await expect(page.getByTestId('replace-counts-dialog')).toBeVisible();
        await page.getByTestId('replace-counts-confirm').click();
        await madeCopySaved(page);
      }
      await expect(page.getByTestId('tool-save-status')).toHaveText(
        /^(?:Saved for taxonomy ID 562\.|Kept in this tab only for taxonomy ID 562\.)$/,
      );

      // Copy the same counts file into native WINDOW_MASKER_PATH/<taxid>/wmasker.obinary and run native BLASTN.
      writeFileSync(join(wmDir, 'wmasker.obinary'), countsBytes);
      const nativeBn = nativeExpectation(
        ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-task', 'blastn', '-window_masker_taxid', String(TAXID)],
        nativeDir,
        { WINDOW_MASKER_PATH: join(nativeDir, 'wm') },
      );

      // Use in BLASTN -> switches to -window_masker_taxid 562 -> run BLASTN -> compare outfmt 0, 6, 7 & stderr.
      await page.getByTestId('tool-use-in-blastn').click();
      await expect(page.getByTestId(`param-${FLAG}-by`)).toHaveValue('taxid');
      await expect(page.getByTestId(`param-${FLAG}-taxid`)).toHaveValue(String(TAXID));
      await lineSettled(page.getByTestId('counts-note'));
      await expect(page.getByTestId('counts-note')).toHaveText(
        /^(?:Made in this browser|Made in this tab only) \(\d{4}-\d{2}-\d{2}, .+\)$/,
      );
      if (fmt === 'ascii') {
        await openFiles(page, 'query', [{ name: 'query.fa', text: queryBytes }]);
        await openFiles(page, 'subject', [{ name: 'subject.fa', text: subjectBytes }]);
        await task(page, 'blastn');
        await page.getByTestId('threads').selectOption('1');
      }
      await submit(page);
      runNo++;
      const bnRun = runNo;
      await waitStatus(page, bnRun, 'completed', 180_000);
      const { outputs, warnings } = await storedOutputs(page, bnRun);
      expect({ fmt, 0: sha256(outputs[0]), 6: sha256(outputs[6]), 7: sha256(outputs[7]) }).toEqual({
        fmt,
        0: nativeBn.sha256[0],
        6: nativeBn.sha256[6],
        7: nativeBn.sha256[7],
      });
      expect(sha256(warnings), `${fmt} BLASTN warnings`).toBe(nativeBn.stderrSha256);

      // Check Run details show made origin without a URL line.
      await chooseRun(page, bnRun);
      await page.getByTestId('results-view-details').click();
      await expect(page.getByTestId('run-window-masker')).toContainText(
        `${TAXID}: wmasker.obinary made in this browser by run ${mkRun}`,
      );
      await expect(page.getByTestId('run-window-masker')).toHaveAttribute('data-sha256', sha256(countsBytes));
      await expect(page.getByTestId('run-window-masker-url')).toHaveCount(0);
    }

    expect(away, 'zero external network requests').toEqual([]);
  });

  test('after a reload, the copy saved for 562 reads as Made in this browser, BLASTN gives native bytes with no request, and -ustat from it equals native', async ({
    page,
  }, testInfo) => {
    const away = trackExternalNet(page);
    const nativeDir = testInfo.outputPath('native-reload');
    const wmDir = join(nativeDir, 'wm', String(TAXID));
    mkdirSync(wmDir, { recursive: true });
    const genomeBytes = makeSyntheticGenome(40 * 1024);
    const seqLines = genomeBytes.toString('utf8').split('\n').slice(1).filter((l) => l.length > 0);
    const queryBytes = Buffer.from(`>q1\n${seqLines.slice(0, 12).join('\n')}\n`);
    const subjectBytes = Buffer.from(`>s1\n${seqLines.slice(0, 60).join('\n')}\n`);
    writeFileSync(join(nativeDir, 'query.fa'), queryBytes);
    writeFileSync(join(nativeDir, 'subject.fa'), subjectBytes);

    await openWindowMasker(page);
    const backend = await storageStarted(page);
    test.skip(backend !== 'opfs', 'a copy kept across a reload needs OPFS');

    // Make obinary counts and save them for 562.
    await addWmFastaFile(page, 'genome.fa', genomeBytes);
    await page.getByTestId('wm-param-sformat').selectOption('obinary');
    await submitWm(page);
    await waitStatus(page, 1, 'completed', 180_000);
    await pickRun(page, 1);
    await page.getByTestId('tool-tab-file-0').click();
    const countsBytes = await downloadToolActiveTab(page);
    await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
    await page.getByTestId('tool-save-taxid-button').click();
    await madeCopySaved(page);
    await expect(page.getByTestId('tool-save-status')).toHaveText(`Saved for taxonomy ID ${TAXID}.`);
    writeFileSync(join(wmDir, 'wmasker.obinary'), countsBytes);
    const nativeBn = nativeExpectation(
      ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-task', 'blastn', '-window_masker_taxid', String(TAXID)],
      nativeDir,
      { WINDOW_MASKER_PATH: join(nativeDir, 'wm') },
    );

    // After a reload, with no request.
    await reload(page);
    await described(page);
    await program(page, 'blastn');
    await openParameters(page);
    await page.getByTestId(`param-${FLAG}`).check();
    await page.getByTestId(`param-${FLAG}-taxid`).fill(String(TAXID));
    await lineSettled(page.getByTestId('counts-note'));
    await expect(page.getByTestId('counts-note')).toHaveText(/^Made in this browser \(\d{4}-\d{2}-\d{2}, .+\)$/);
    await openFiles(page, 'query', [{ name: 'query.fa', text: queryBytes }]);
    await openFiles(page, 'subject', [{ name: 'subject.fa', text: subjectBytes }]);
    await task(page, 'blastn');
    await page.getByTestId('threads').selectOption('1');
    await submit(page);
    await waitStatus(page, 1, 'completed', 180_000);
    const afterReload = await storedOutputs(page, 1);
    expect({ 0: sha256(afterReload.outputs[0]), 6: sha256(afterReload.outputs[6]), 7: sha256(afterReload.outputs[7]) }).toEqual(
      nativeBn.sha256,
    );
    expect(sha256(afterReload.warnings)).toBe(nativeBn.stderrSha256);

    // Mask using saved taxonomy-ID copy in WindowMasker -ustat picker.
    await showWmTab(page);
    await page.getByTestId('wm-stage-mask').check();
    await savedCountsRead(page, 'ustat');
    await page.getByTestId('wm-ustat-select').selectOption(`saved:${TAXID}`);
    await expect(page.getByTestId('wm-ustat-chosen')).toContainText(`windowmasker/${TAXID}/wmasker.obinary`);
    await addWmFastaFile(page, 'query.fa', queryBytes);
    await submitWm(page);
    await waitStatus(page, 2, 'completed', 180_000);
    await pickRun(page, 2);
    await page.getByTestId('results-view-outputs').click();
    await page.getByTestId('tool-tab-stdout').click();
    await expect(page.getByTestId('tool-output-download')).toContainText('Download output (');
    const maskStdout = await downloadToolActiveTab(page);

    const ustatDir = join(nativeDir, 'ustat-check');
    mkdirSync(join(ustatDir, 'windowmasker', String(TAXID)), { recursive: true });
    writeFileSync(join(ustatDir, 'windowmasker', String(TAXID), 'wmasker.obinary'), countsBytes);
    writeFileSync(join(ustatDir, 'query.fa'), queryBytes);
    const nativeMask = runNativeWindowMasker(
      ['-ustat', `windowmasker/${TAXID}/wmasker.obinary`, '-in', 'query.fa'],
      ustatDir,
    );
    expect(nativeMask.status).toBe(0);
    expect(sha256(maskStdout), '-ustat from saved copy stdout').toBe(sha256(nativeMask.stdout));

    expect(away, 'zero external network requests').toEqual([]);
  });

  test('no mark on tool runs of the engine whatever their options, and .gz input removed while queued or running completes identically to native', async ({
    page,
  }, testInfo) => {
    const away = trackExternalNet(page);
    await openWindowMasker(page);

    // 1) The default -mk_counts.
    await page.getByTestId('wm-fasta-input').fill('>t\nACGTACGTACGTACGTACGT\n');
    await submitWm(page);
    await waitStatus(page, 1, 'completed', 120_000);
    await pickRun(page, 1);
    await expectRunMarks(page, 'windowmasker -mk_counts');

    // 2) An option that no test record of the repository has (-unit 11).
    await showWmTab(page);
    await openWmOptions(page);
    await page.getByTestId('wm-param-unit').fill('11');
    await submitWm(page);
    await waitStatus(page, 2, 'completed', 120_000);
    await pickRun(page, 2);
    await expectRunMarks(page, 'windowmasker -unit 11');

    // 3) §4.7 ①: .gz input removed from form while its run is queued behind a running run.
    const nativeDir = testInfo.outputPath('native-gz');
    mkdirSync(nativeDir, { recursive: true });
    const s60kPath = join(BLASTN_REG_DIR, 's60k.fa');
    copyFileSync(s60kPath, join(nativeDir, 's60k.fa'));
    const nativeS60k = runNativeWindowMasker(
      ['-mk_counts', '-in', 's60k.fa', '-out', 'wmasker.ascii'],
      nativeDir,
      'wmasker.ascii',
    );
    expect(nativeS60k.status).toBe(0);

    const longPath = testInfo.outputPath('long-blocker.fa');
    writeFileSync(longPath, makeSyntheticGenome(4 * MIB));
    await showWmTab(page);
    await clearWmFasta(page);
    await page.getByTestId('wm-restore-defaults').click();
    await openWmOptions(page);
    await page.getByTestId('wm-param-unit').fill('14');
    await page.getByTestId('wm-param-mem').fill('1');
    await page.getByTestId('wm-fasta-files').setInputFiles(longPath);
    await expect(page.locator('[data-testid="wm-fasta-list"] > li').first()).toHaveAttribute('data-status', 'ready', {
      timeout: 60_000,
    });
    await submitWm(page);
    await expect(page.getByTestId('run-3-option')).toHaveAttribute('data-status', 'running', { timeout: 60_000 });

    // Queue run 4 with s60k.fa.gz while run 3 occupies the Engine worker (submit directly without
    // waiting on background validateTool), then remove it from the form while queued.
    await showWmTab(page);
    await clearWmFasta(page);
    await page.getByTestId('wm-restore-defaults').click();
    const s60kGz = gzipSync(readFileSync(s60kPath));
    await addWmFastaFile(page, 's60k.fa.gz', s60kGz);
    await page.getByTestId('wm-run-losat').click();
    await expect(page.getByTestId('run-4-option')).toHaveAttribute('data-status', 'queued');

    await showWmTab(page);
    await page.getByTestId('wm-fasta-remove-0').click();
    await expect(page.locator('[data-testid="wm-fasta-list"] > li')).toHaveCount(0);

    // Cancel run 3; run 4 completes and matches native byte-for-byte.
    await pickRun(page, 3);
    await page.getByTestId('run-status-cancel').click();
    await waitStatus(page, 3, 'cancelled', 60_000);
    await waitStatus(page, 4, 'completed', 180_000);
    await pickRun(page, 4);
    await page.getByTestId('tool-tab-file-0').click();
    const queuedOut = await downloadToolActiveTab(page);
    expect(sha256(queuedOut), 'queued removed .gz output sha256').toBe(sha256(nativeS60k.file!));

    // 4) §4.7 ①: .gz input removed from form while its own run is running.
    // Multi-pass (-unit 12 -mem 1 on 512 KiB) runs ~3-5 s in Wasm so Remove executes mid-run while
    // windowmasker still makes additional passes over the OPFS session file.
    const medGenome = makeSyntheticGenome(512 * 1024);
    writeFileSync(join(nativeDir, 'med.fa'), medGenome);
    const nativeMed = runNativeWindowMasker(
      ['-mk_counts', '-unit', '12', '-mem', '1', '-in', 'med.fa', '-out', 'med.ascii'],
      nativeDir,
      'med.ascii',
    );
    expect(nativeMed.status).toBe(0);

    await showWmTab(page);
    await clearWmFasta(page);
    await openWmOptions(page);
    await page.getByTestId('wm-param-unit').fill('12');
    await page.getByTestId('wm-param-mem').fill('1');
    await page.getByTestId('wm-out').fill('med.ascii');
    await addWmFastaFile(page, 'med.fa.gz', gzipSync(medGenome));
    await submitWm(page);
    await expect(page.getByTestId('run-5-option')).toHaveAttribute('data-status', 'running', { timeout: 60_000 });
    // Remove the inflated .gz entry from the form while run 5 is actively running, then return to Results.
    await showWmTab(page);
    await page.getByTestId('wm-fasta-remove-0').click();
    await expect(page.locator('[data-testid="wm-fasta-list"] > li')).toHaveCount(0);
    await page.getByTestId('tab-results').click();

    await waitStatus(page, 5, 'completed', 240_000);
    await pickRun(page, 5);
    await page.getByTestId('tool-tab-file-0').click();
    const runningOut = await downloadToolActiveTab(page);
    expect(sha256(runningOut), 'running removed .gz output sha256').toBe(sha256(nativeMed.file!));

    expect(away, 'zero external network requests').toEqual([]);
  });

  test('Replace and Delete are refused while a -window_masker_taxid search is queued or running, and the search completes with native bytes', async ({
    page,
  }, testInfo) => {
    const away = trackExternalNet(page);
    const nativeDir = testInfo.outputPath('native-lock');
    const wmDir = join(nativeDir, 'wm', String(TAXID));
    mkdirSync(wmDir, { recursive: true });

    const genomeBytes = makeSyntheticGenome(40 * 1024);
    const genomeText = genomeBytes.toString('utf8');
    const seqLines = genomeText.split('\n').slice(1).filter((l) => l.length > 0);
    const queryBytes = Buffer.from(`>q1\n${seqLines.slice(0, 12).join('\n')}\n`);
    const subjectBytes = Buffer.from(`>s1\n${seqLines.slice(0, 60).join('\n')}\n`);
    writeFileSync(join(nativeDir, 'genome.fa'), genomeBytes);
    writeFileSync(join(nativeDir, 'query.fa'), queryBytes);
    writeFileSync(join(nativeDir, 'subject.fa'), subjectBytes);

    await openWindowMasker(page);
    const backend = await storageStarted(page);
    test.skip(backend !== 'opfs', 'Web Lock protection of OPFS saved counts requires OPFS');

    // Run 1: build obinary counts for genome.fa and save for taxonomy ID 562.
    await addWmFastaFile(page, 'genome.fa', genomeBytes);
    await page.getByTestId('wm-param-sformat').selectOption('obinary');
    await submitWm(page);
    await waitStatus(page, 1, 'completed', 180_000);
    await pickRun(page, 1);
    await page.getByTestId('tool-tab-file-0').click();
    const countsBytes = await downloadToolActiveTab(page);
    await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
    await page.getByTestId('tool-save-taxid-button').click();
    await madeCopySaved(page);
    await expect(page.getByTestId('tool-save-status')).toHaveText(`Saved for taxonomy ID ${TAXID}.`);

    // Native expectation for BLASTN -window_masker_taxid 562 using run 1's counts.
    writeFileSync(join(wmDir, 'wmasker.obinary'), countsBytes);
    const nativeBn = nativeExpectation(
      ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-task', 'blastn', '-window_masker_taxid', String(TAXID)],
      nativeDir,
      { WINDOW_MASKER_PATH: join(nativeDir, 'wm') },
    );

    // Run 2: make a second counts file so we can attempt Replace on 562.
    await showWmTab(page);
    await clearWmFasta(page);
    await page.getByTestId('wm-param-sformat').selectOption('ascii');
    await page.getByTestId('wm-fasta-input').fill('>other\nACGTACGTACGTACGTACGT\n');
    await submitWm(page);
    await waitStatus(page, 2, 'completed', 180_000);

    // Run 3: start a long WindowMasker run to keep the Engine worker busy.
    const longPath = testInfo.outputPath('long-lock-blocker.fa');
    writeFileSync(longPath, makeSyntheticGenome(4 * MIB));
    await showWmTab(page);
    await clearWmFasta(page);
    await openWmOptions(page);
    await page.getByTestId('wm-param-unit').fill('14');
    await page.getByTestId('wm-param-mem').fill('1');
    await page.getByTestId('wm-fasta-files').setInputFiles(longPath);
    await expect(page.locator('[data-testid="wm-fasta-list"] > li').first()).toHaveAttribute('data-status', 'ready', {
      timeout: 60_000,
    });
    await submitWm(page);
    await expect(page.getByTestId('run-3-option')).toHaveAttribute('data-status', 'running', { timeout: 60_000 });

    // Run 4: queue a BLASTN -window_masker_taxid 562 search behind Run 3.
    await page.getByTestId('tab-search').click();
    await program(page, 'blastn');
    await openParameters(page);
    await page.getByTestId(`param-${FLAG}`).check();
    await page.getByTestId(`param-${FLAG}-taxid`).fill(String(TAXID));
    await lineSettled(page.getByTestId('counts-note'));
    await expect(page.getByTestId('counts-note')).toHaveText(/^Made in this browser \(\d{4}-\d{2}-\d{2}, .+\)$/);
    await openFiles(page, 'query', [{ name: 'query.fa', text: queryBytes }]);
    await openFiles(page, 'subject', [{ name: 'subject.fa', text: subjectBytes }]);
    await task(page, 'blastn');
    await page.getByTestId('threads').selectOption('1');
    await submit(page);
    await expect(page.getByTestId('run-4-option')).toHaveAttribute('data-status', 'queued', { timeout: 60_000 });

    // Attempt Replace from Run 2 while Run 4 is queued: must be refused in place without touching the stored copy.
    await pickRun(page, 2);
    await page.getByTestId('tool-tab-file-0').click();
    await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
    await page.getByTestId('tool-save-taxid-button').click();
    await madeCopySaved(page);
    const expectedReplaceRefusal = `Not replaced: a run that reads the counts for ${TAXID} was queued or running. Save again when it has ended.`;
    const expectedDeleteRefusal = `Not removed: a run that reads the counts for ${TAXID} was queued or running. Press Delete again when it has ended.`;
    await expect(page.getByTestId('tool-save-error')).toHaveText(expectedReplaceRefusal);
    await expect(page.getByTestId('replace-counts-dialog')).not.toBeVisible();

    // Attempt Delete on Search tab while Run 4 is queued: must be refused in place.
    await page.getByTestId('tab-search').click();
    await page.getByTestId('counts-delete').click();
    await lineSettled(page.getByTestId('counts-note'));
    await expect(page.getByTestId('counts-error')).toHaveText(expectedDeleteRefusal);
    await expect(page.getByTestId('counts-note')).toHaveText(/^Made in this browser \(\d{4}-\d{2}-\d{2}, .+\)$/);
    await expect(page.getByTestId('counts-delete')).toBeVisible();

    // Cancel Run 3 so Run 4 runs; Run 4 must complete with native's exact bytes.
    await page.getByTestId('tab-results').click();
    await pickRun(page, 3);
    await page.getByTestId('run-status-cancel').click();
    await waitStatus(page, 3, 'cancelled', 60_000);
    await waitStatus(page, 4, 'completed', 180_000);
    const { outputs, warnings } = await storedOutputs(page, 4);
    expect({ 0: sha256(outputs[0]), 6: sha256(outputs[6]), 7: sha256(outputs[7]) }).toEqual(nativeBn.sha256);
    expect(sha256(warnings)).toBe(nativeBn.stderrSha256);

    // Once Run 4 ends, the shared lock is released: Replace and Delete both succeed.
    await pickRun(page, 2);
    await page.getByTestId('tool-tab-file-0').click();
    await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
    await page.getByTestId('tool-save-taxid-button').click();
    await madeCopySaved(page);
    await expect(page.getByTestId('replace-counts-dialog')).toBeVisible();
    await page.getByTestId('replace-counts-confirm').click();
    await madeCopySaved(page);
    await expect(page.getByTestId('tool-save-status')).toHaveText(`Saved for taxonomy ID ${TAXID}.`);

    await page.getByTestId('tab-search').click();
    await page.getByTestId('counts-delete').click();
    await lineSettled(page.getByTestId('counts-note'));
    await expect(page.getByTestId('counts-note')).toHaveText('Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov');
    await expect(page.getByTestId('counts-download')).toBeVisible();

    expect(away, 'zero external network requests').toEqual([]);
  });

  test('saving a generated 64 MiB counts file grows page JS heap by < 32 MiB (Chromium)', async ({
    page,
    browserName,
  }, testInfo) => {
    test.skip(browserName !== 'chromium', 'performance.memory.usedJSHeapSize is Chromium-only');
    test.setTimeout(360_000);

    // Generate a valid 13-mer ASCII counts file (~28 MiB) that `-convert -sformat obinary` turns into ~69 MiB (> 64 MiB).
    const asciiPath = testInfo.outputPath('counts64.ascii');
    const fd = openSync(asciiPath, 'w');
    try {
      writeSync(fd, '13\n');
      const chunkLines: string[] = [];
      for (let i = 0; i < 2_900_000; i++) {
        chunkLines.push(`${i.toString(16)} ${25 + (i & 1)}\n`);
        if (chunkLines.length === 100_000) {
          writeSync(fd, chunkLines.join(''));
          chunkLines.length = 0;
        }
      }
      if (chunkLines.length > 0) writeSync(fd, chunkLines.join(''));
      writeSync(fd, '>t_low 10\n>t_extend 10\n>t_threshold 50\n>t_high 100\n');
    } finally {
      closeSync(fd);
    }

    await openWindowMasker(page);
    await page.getByTestId('wm-stage-convert').check();
    await page.getByTestId('wm-param-sformat').selectOption('obinary');
    await expect(page.getByTestId('wm-out')).toHaveValue('wmasker.obinary');
    await page.getByTestId('wm-convert-file').setInputFiles(asciiPath);
    await expect(page.getByTestId('wm-convert-chosen')).toContainText('counts64.ascii');
    await submitWm(page);
    await waitStatus(page, 1, 'completed', 240_000);
    await pickRun(page, 1);
    await page.getByTestId('tool-tab-file-0').click();
    await expect(page.getByTestId('tool-output-binary')).toContainText('MB');

    const readHeap = async (): Promise<number> => {
      const value = await page.evaluate(
        () => (performance as Performance & { memory?: { usedJSHeapSize: number } }).memory?.usedJSHeapSize ?? -1,
      );
      expect(value).toBeGreaterThan(0);
      return value;
    };

    const heapBefore = await readHeap();
    await page.evaluate(() => {
      const win = window as Window & { __savePeak?: number; __saveTimer?: number };
      const perf = performance as Performance & { memory?: { usedJSHeapSize: number } };
      win.__savePeak = perf.memory?.usedJSHeapSize ?? 0;
      win.__saveTimer = window.setInterval(() => {
        const cur = perf.memory?.usedJSHeapSize ?? 0;
        if (cur > (win.__savePeak ?? 0)) win.__savePeak = cur;
      }, 100);
    });

    await page.getByTestId('tool-save-taxid-input').fill(String(TAXID));
    await page.getByTestId('tool-save-taxid-button').click();
    await expect(page.getByTestId('tool-save-status')).toHaveText('Saved for taxonomy ID 562.', { timeout: 120_000 });

    const peakHeap = await page.evaluate(() => {
      const win = window as Window & { __savePeak?: number; __saveTimer?: number };
      if (win.__saveTimer !== undefined) window.clearInterval(win.__saveTimer);
      const perf = performance as Performance & { memory?: { usedJSHeapSize: number } };
      return Math.max(win.__savePeak ?? 0, perf.memory?.usedJSHeapSize ?? 0);
    });
    const heapAfter = await readHeap();
    const peakDelta = peakHeap - heapBefore;
    const endDelta = heapAfter - heapBefore;
    const toMiB = (b: number) => `${(b / MIB).toFixed(2)} MiB`;
    const binaryLabel = ((await page.getByTestId('tool-output-binary').textContent()) ?? '').trim();
    console.log(
      `[64 MiB save heap] output="${binaryLabel}" before=${toMiB(heapBefore)} peak=${toMiB(peakHeap)} after=${toMiB(heapAfter)} ` +
        `peakDelta=${toMiB(peakDelta)} endDelta=${toMiB(endDelta)}`,
    );

    expect(peakDelta, `peak JS heap growth ${toMiB(peakDelta)}`).toBeLessThan(32 * MIB);
    expect(endDelta, `end JS heap growth ${toMiB(endDelta)}`).toBeLessThan(32 * MIB);
  });
});
