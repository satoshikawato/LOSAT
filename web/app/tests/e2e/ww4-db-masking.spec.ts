// LOSAT Web WW4: database masking (-db_soft_mask / -db_hard_mask) and BLASTN WindowMasker + -db
// (-window_masker_taxid / -window_masker_db / -no_taxid_expansion) form controls, responsive
// narrow-width checks, and real-engine byte parity against native CLI `losat`.
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { copyFileSync, mkdirSync, readdirSync, readFileSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { basename, dirname, join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { ENGINE, NO_ENGINE_REASON } from './support/engine';
import { REPOSITORY } from './support/harness-server';
import { GI_MASK_INPUTS, GI_MASK_MAKEBLASTDB, giMaskQuery, treeOf } from './support/makeblastdb-native';
import { NATIVE, nativeFolder, NO_NATIVE_REASON } from './support/native';
import { chooseRun, openParameters, openSearch, paste, program, result, submit, task, waitStatus } from './support/search';
import { test } from './support/test';

const LOSAT = join(REPOSITORY, 'LOSAT');
const WM_COUNTS_PATH = join(LOSAT, 'tests/winmask/counts/mg1655_u9.obinary');
const WM_QUERY_PATH = join(LOSAT, 'tests/fixtures/blastn_regression/inputs/wm_query.fa');
const WM_TAXID = 562;
const WM_URL = `https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/${WM_TAXID}/wmasker.obinary`;
const LAST_MODIFIED = 'Thu, 01 Oct 2026 08:00:00 GMT';

const chooseDatabaseSource = (page: Page) => page.getByTestId('subject-source-database').check();
const chooseFastaSource = (page: Page) => page.getByTestId('subject-source-fasta').check();
const expectFilterCount = (page: Page, count: number) =>
  expect(page.getByTestId('subject-db-filters-count')).toHaveText(`(${count} set)`);
const checkNoTaxidExpansion = (page: Page) => page.getByTestId('db-filter-no_taxid_expansion').check();
const selectDbMaskMode = (page: Page, mode: 'none' | 'soft' | 'hard') => page.getByTestId('db-mask-mode').selectOption(mode);
const expectValidationState = (page: Page, state: 'ok' | 'invalid') =>
  expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', state);
async function withTempWorkDir(prefix: string, fn: (work: string) => Promise<void>): Promise<void> {
  const work = nativeFolder(prefix);
  try {
    await fn(work);
  } finally {
    rmSync(work, { recursive: true, force: true });
  }
}
async function submitReadyRun(page: Page, runNumber: number): Promise<void> {
  await expectValidationState(page, 'ok');
  await submit(page);
  await waitStatus(page, runNumber, 'completed');
}
async function enableWmTaxid(page: Page, id: number): Promise<void> {
  await page.getByTestId('param-window_masker_db').check();
  await page.getByTestId('param-window_masker_db-taxid').fill(String(id));
}
const expectWmConflict = (page: Page, visible: boolean) =>
  visible
    ? expect(page.getByTestId('param-window_masker_db-no-taxid-conflict')).toBeVisible()
    : expect(page.getByTestId('param-window_masker_db-no-taxid-conflict')).toHaveCount(0);

const toggleDbFilters = (page: Page) => page.getByTestId('subject-db-filters-toggle').click();

async function openDbFilters(page: Page): Promise<void> {
  const details = page.getByTestId('subject-db-filters');
  if ((await details.getAttribute('open')) === null) {
    await toggleDbFilters(page);
  }
}

const setSubjectDbFiles = (page: Page, files: Parameters<ReturnType<Page['getByTestId']>['setInputFiles']>[0]) =>
  page.getByTestId('subject-db-files-input').setInputFiles(files);
const sha256 = (bytes: Uint8Array | string): string => createHash('sha256').update(bytes).digest('hex');

function copyMatching(srcDir: string, dstDir: string, predicate: (name: string) => boolean): string[] {
  mkdirSync(dstDir, { recursive: true });
  const copied: string[] = [];
  for (const name of readdirSync(srcDir)) {
    const full = join(srcDir, name);
    if (!statSync(full).isFile() || !predicate(name)) continue;
    const target = join(dstDir, name);
    copyFileSync(full, target);
    copied.push(target);
  }
  return copied;
}

function runNative(
  args: readonly string[],
  cwd: string,
  format: 0 | 6 | 7,
  env: Readonly<Record<string, string>> = {},
): string {
  const full = [...args, '-outfmt', String(format), '-num_threads', '1'];
  const proc = spawnSync(NATIVE!, full, { cwd, maxBuffer: 1 << 28, env: { ...process.env, ...env } });
  if (proc.status !== 0) {
    throw new Error(`native losat ${full.join(' ')} exited ${proc.status}: ${proc.stderr.toString()}`);
  }
  return proc.stdout.toString('utf8');
}

/**
 * A nucleotide database with -parse_seqids and the GI-indexed dust mask of the GI mask fixtures' `nucl.fa`
 * (`makeblastdb -gi_mask -gi_mask_name gm1 -out <out>`), made by the native losat in `folder`: the paths of the files it
 * wrote (the inputs taken away). The GI mask's files are written under their name from the current directory, `folder`,
 * wherever `-out` puts the database.
 */
function giMaskedDatabase(folder: string, out: string): string[] {
  return nativeMakeblastdb(folder, GI_MASK_INPUTS, [...GI_MASK_MAKEBLASTDB, '-out', out]);
}

/** Runs the native `losat makeblastdb <args>` in `folder` on copies of `inputs` (name -> path): the paths of the files it wrote. */
function nativeMakeblastdb(folder: string, inputs: ReadonlyMap<string, string>, args: readonly string[]): string[] {
  mkdirSync(folder, { recursive: true });
  for (const [name, path] of inputs) copyFileSync(path, join(folder, name));
  const argv = ['makeblastdb', ...args];
  const proc = spawnSync(NATIVE!, argv, { cwd: folder, maxBuffer: 1 << 28 });
  if (proc.status !== 0) throw new Error(`native losat ${argv.join(' ')} exited ${proc.status}: ${proc.stderr.toString()}`);
  for (const [name] of inputs) rmSync(join(folder, name));
  return [...treeOf(folder).keys()].map((name) => join(folder, name));
}

/** Verifies byte-identical outfmt 0/6/7 output vs native `losat` and returns the outfmt 6 bytes. */
async function expectRunParity(
  page: Page,
  runNumber: number,
  formats: readonly (0 | 6 | 7)[],
  opts: {
    readonly nativeArgs: readonly string[];
    readonly cwd: string;
    readonly env?: Readonly<Record<string, string>>;
    readonly mustContain?: readonly string[];
    readonly mustOmit?: readonly string[];
    readonly label: string;
  },
): Promise<string> {
  let out6 = '';
  for (const fmt of formats) {
    const res = await result(page, runNumber, fmt);
    for (const token of opts.mustContain ?? []) expect(res.command).toContain(token);
    for (const token of opts.mustOmit ?? []) expect(res.command).not.toContain(token);
    const expected = runNative(opts.nativeArgs, opts.cwd, fmt, opts.env ?? {});
    expect(res.output, `${opts.label} outfmt ${fmt}`).toBe(expected);
    if (fmt === 6) out6 = res.output;
  }
  return out6;
}

/** Verifies zero horizontal overflow and that no visible "?" HelpTip starts a line alone. */
async function expectNoOrphanHelpTips(page: Page, context: string): Promise<void> {
  const measured = await page.evaluate(() => {
    const isVisibleElement = (el: Element): boolean => {
      if (el.classList.contains('visually-hidden')) return false;
      const r = el.getBoundingClientRect();
      return r.width > 0.5 && r.height > 0.5;
    };
    const lastRangeRect = (start: Node, endBefore?: Node): DOMRect | undefined => {
      const range = document.createRange();
      if (endBefore !== undefined) {
        range.setStartBefore(start);
        range.setEndBefore(endBefore);
      } else {
        range.selectNodeContents(start);
      }
      return [...range.getClientRects()].filter((r) => r.width > 0.5 && r.height > 0.5).at(-1);
    };
    const findPrev = (node: Element): Element | null => {
      let cur: Element | null = node.previousElementSibling;
      while (cur !== null && !isVisibleElement(cur)) cur = cur.previousElementSibling;
      if (cur !== null) return cur;
      const parent = node.parentElement;
      if (parent !== null && parent.classList.contains('control-tip')) return findPrev(parent);
      return null;
    };
    const tips: Array<{ id: string; hasPrev: boolean; overlapsY: boolean; followsX: boolean }> = [];
    for (const btn of document.querySelectorAll('.help-toggle')) {
      const br = btn.getBoundingClientRect();
      if (br.width < 0.5 || br.height < 0.5) continue;
      const tip = btn.closest('.help-tip') ?? btn;
      const wrapper = tip.closest('.hint-line, .param-hint-line');
      let prevRect: DOMRect | undefined;
      if (wrapper !== null && wrapper.firstChild !== null && wrapper.firstChild !== tip) {
        prevRect = lastRangeRect(wrapper.firstChild, tip);
      } else {
        const prev = findPrev(tip);
        if (prev !== null) {
          prevRect = prev.matches('.param-hint, .hint, .file-missing, .file-name')
            ? lastRangeRect(prev)
            : prev.getBoundingClientRect();
        }
      }
      const id = btn.getAttribute('data-testid') ?? btn.getAttribute('aria-label') ?? 'help-tip';
      if (prevRect === undefined) {
        tips.push({ id, hasPrev: false, overlapsY: false, followsX: false });
      } else {
        tips.push({
          id,
          hasPrev: true,
          overlapsY: Math.min(br.bottom, prevRect.bottom) > Math.max(br.top, prevRect.top),
          followsX: br.left >= prevRect.right - 1,
        });
      }
    }
    return {
      scrollWidth: document.documentElement.scrollWidth,
      clientWidth: document.documentElement.clientWidth,
      tips,
    };
  });

  expect(measured.scrollWidth, `${context}: horizontal overflow`).toBeLessThanOrEqual(measured.clientWidth);
  expect(measured.tips.length, `${context}: expected visible HelpTips`).toBeGreaterThan(0);
  for (const tip of measured.tips) {
    expect(tip.hasPrev, `${context}: ${tip.id} has preceding content`).toBe(true);
    expect(tip.overlapsY, `${context}: ${tip.id} shares a line vertically`).toBe(true);
    expect(tip.followsX, `${context}: ${tip.id} sits after preceding content`).toBe(true);
  }
}

test.describe('WW4 database masking & WindowMasker -db form controls', () => {
  test('enforces exclusive -db_soft_mask/-db_hard_mask controls, -no_taxid_expansion interactions, responsive layout, and axe a11y', async ({
    page,
  }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
    await chooseDatabaseSource(page);
    await setSubjectDbFiles(page, [
      { name: 'a5.nin', mimeType: 'application/octet-stream', buffer: Buffer.from('0') },
      { name: 'a5.nhr', mimeType: 'application/octet-stream', buffer: Buffer.from('1') },
      { name: 'a5.nsq', mimeType: 'application/octet-stream', buffer: Buffer.from('2') },
      { name: 'ps5.pin', mimeType: 'application/octet-stream', buffer: Buffer.from('p') },
    ]);
    await openDbFilters(page);

    // 1. Database masking select: None -> Soft -> Hard -> None, preserving algorithm across Soft/Hard.
    const maskMode = page.getByTestId('db-mask-mode');
    await expect(maskMode).toHaveValue('none');
    await expect(page.getByTestId('db-mask-algorithm')).toHaveCount(0);

    await selectDbMaskMode(page, 'soft');
    const maskAlg = page.getByTestId('db-mask-algorithm');
    const maskMissing = page.getByTestId('db-mask-missing');
    const expectSoftMissing = () => expect(maskMissing).toHaveText('Enter a database soft mask algorithm ID or name.');
    await expect(maskAlg).toBeVisible();
    await expect(maskAlg).toHaveAttribute('placeholder', '11 or dust');
    await expectSoftMissing();
    // Closing Database masking and filters and clicking Run auto-opens it to reveal the missing field.
    await toggleDbFilters(page);
    await expect(maskAlg).toBeHidden();
    await submit(page);
    await expect(page.getByTestId('search-message')).toHaveText('Enter a database soft mask algorithm ID or name.');
    await expect(page.getByTestId('subject-db-filters')).toHaveAttribute('open', '');
    await expect(maskAlg).toBeVisible();

    // Typing a leading space does not vanish while editing; blank text still prompts until a value is entered.
    await maskAlg.fill(' ');
    await expect(maskAlg).toHaveValue(' ');
    await expectSoftMissing();

    await maskAlg.fill('30');
    await expect(maskMissing).toHaveCount(0);
    await expectFilterCount(page, 1);

    // Switching Soft -> Hard keeps the algorithm value and enforces mutual exclusion.
    await selectDbMaskMode(page, 'hard');
    await expect(maskAlg).toHaveValue('30');
    await expectFilterCount(page, 1);

    // 2. -no_taxid_expansion checked -> enabling WindowMasker defaults to Counts file (-window_masker_db).
    await checkNoTaxidExpansion(page);
    await expectFilterCount(page, 2);

    await openParameters(page);
    const wmCheck = page.getByTestId('param-window_masker_db');
    await wmCheck.check();
    const wmBy = page.getByTestId('param-window_masker_db-by');
    await expect(wmBy).toHaveValue('file');
    await expect(wmBy.locator('option[value="taxid"]')).toBeDisabled();
    await expect(page.getByTestId('param-window_masker_db-taxid-disabled-note')).toContainText('-no_taxid_expansion');

    // 3. Responsive widths (320, 390, 768, 1280): zero overflow, zero orphaned "?" HelpTips, zero axe issues.
    for (const width of [320, 390, 768, 1280]) {
      await page.setViewportSize({ width, height: 844 });
      await expectNoOrphanHelpTips(page, `WW4 blastn -db at ${width}px`);
      if (width === 390 || width === 1280) {
        const violations = await axeViolations(page, ['main']);
        expect(violations, `axe violations at ${width}px`).toEqual([]);
      }
    }
    await page.setViewportSize({ width: 1280, height: 900 });

    // 4. Conflict state via FASTA -> Database switch when both -no_taxid_expansion and -window_masker_taxid are set.
    await chooseFastaSource(page);
    await wmBy.selectOption('taxid');
    await page.getByTestId('param-window_masker_db-taxid').fill('562');
    await chooseDatabaseSource(page);

    // Conflict banner appears in WindowMasker and Database masking & filters shows the conflict note.
    await expectWmConflict(page, true);
    await expect(page.getByTestId('db-filter-no_taxid_expansion-conflict')).toContainText('-window_masker_taxid');

    // One-click "Clear -no_taxid_expansion" resolves the conflict cleanly.
    await page.getByTestId('param-window_masker_db-clear-noexp').click();
    await expectWmConflict(page, false);
    await expect(page.getByTestId('db-filter-no_taxid_expansion')).not.toBeChecked();
    await expect(page.getByTestId('db-filter-no_taxid_expansion')).toBeDisabled();

    // 5. A taxonomy list reads -no_taxid_expansion, so -window_masker_taxid cannot stand beside it either: the form says
    // so before the run and offers the Counts file only.
    const wmConflict = page.getByTestId('param-window_masker_db-no-taxid-conflict');
    const taxids = page.getByTestId('db-filter-taxids');
    await selectDbMaskMode(page, 'none');
    await taxids.fill('9606');
    await expect(wmConflict).toContainText('Incompatible with -taxids in Database masking and filters.');
    await expect(wmConflict.getByRole('button')).toHaveText(['Use Counts file']);
    await expect(page.getByTestId('param-window_masker_db-taxid')).toHaveAttribute('aria-invalid', 'true');
    await expect(page.getByTestId('db-filter-taxids-conflict')).toHaveText('Incompatible with -window_masker_taxid.');
    await expect(taxids).toHaveAccessibleDescription('Incompatible with -window_masker_taxid.');
    await expect(taxids).toHaveAttribute('aria-invalid', 'true');
    await submit(page);
    await expect(page.getByTestId('search-message')).toHaveText(
      '-window_masker_taxid is incompatible with -taxids. Switch WindowMasker to Counts file (-window_masker_db).',
    );
    for (const width of [320, 390, 768, 1280]) {
      await page.setViewportSize({ width, height: 844 });
      await expectNoOrphanHelpTips(page, `WW4 blastn -taxids -window_masker_taxid at ${width}px`);
      if (width === 390 || width === 1280) expect(await axeViolations(page, ['main']), `axe violations at ${width}px`).toEqual([]);
    }
    await page.setViewportSize({ width: 1280, height: 900 });
    // Without the list the taxonomy ID stays; a list file meets it in the same way.
    await taxids.fill('');
    await expectWmConflict(page, false);
    await expect(page.getByTestId('db-filter-taxids-conflict')).toHaveCount(0);
    await page.getByTestId('db-filter-negative_taxidlist-input').setInputFiles({ name: 'tax.txt', mimeType: 'text/plain', buffer: Buffer.from('9606\n') });
    await expect(wmConflict).toContainText('Incompatible with -negative_taxidlist in');
    await expect(page.getByTestId('db-filter-negative_taxidlist-conflict')).toBeVisible();
    // -no_taxid_expansion beside the list (checked while a FASTA subject lets the ID go): clearing it would not help.
    await chooseFastaSource(page);
    await wmBy.selectOption('file');
    await chooseDatabaseSource(page);
    await expect(wmBy.locator('option[value="taxid"]')).toBeDisabled();
    await expect(page.getByTestId('param-window_masker_db-taxid-disabled-note')).toContainText('while -negative_taxidlist is set');
    await checkNoTaxidExpansion(page);
    await chooseFastaSource(page);
    await wmBy.selectOption('taxid');
    await page.getByTestId('param-window_masker_db-taxid').fill('562');
    await chooseDatabaseSource(page);
    await expect(wmConflict).toContainText('Incompatible with -negative_taxidlist, -no_taxid_expansion in');
    await expect(wmConflict.getByRole('button')).toHaveText(['Use Counts file']);
    // The download of the taxonomy ID's counts waits while the ID cannot be used.
    await expect(page.getByTestId('counts-download')).toHaveCount(0);
    await page.getByTestId('param-window_masker_db-use-file').click();
    await expect(wmBy).toHaveValue('file');
    await expectWmConflict(page, false);
    // The pressed button is gone: the focus goes to the one that chooses the counts file; two options are named with "are".
    await expect(page.getByTestId('param-window_masker_db-choose')).toBeFocused();
    await expect(page.getByTestId('param-window_masker_db-taxid-disabled-note')).toContainText(
      'while -negative_taxidlist, -no_taxid_expansion are set',
    );
    await expect(page.getByTestId('db-filter-negative_taxidlist-conflict')).toHaveCount(0);

    // 6. Switching to BLASTP updates the database mask placeholder to protein ("21 or seg").
    await program(page, 'blastp');
    await openDbFilters(page);
    await selectDbMaskMode(page, 'soft');
    await expect(page.getByTestId('db-mask-algorithm')).toHaveAttribute('placeholder', '21 or seg');
  });
});

test.describe('WW4l GI masks of a database in a folder', () => {
  test('puts the folder of the GI masks on BLASTDB in the command, also for a GI mask named with ".." from it, and runs both', async ({
    page,
    browserName,
  }) => {
    test.skip(browserName !== 'chromium', 'Only Chromium lets the test choose a folder (webkitdirectory).');
    test.skip(ENGINE !== undefined, 'stub database files: the real engine searches a made one in "finds the GI masks of a database in a folder …"');
    await withTempWorkDir('losat-ww4l-fake-', async (work) => {
      const write = (name: string, text: string) => {
        mkdirSync(dirname(join(work, name)), { recursive: true });
        writeFileSync(join(work, name), text);
      };
      // makeblastdb -gi_mask writes an alias whose MASKLIST names the GI masks, and their files beside the database.
      write('gidb/nt.nal', 'TITLE t\nDBLIST nt\nMASKLIST gm1 \n');
      for (const extension of ['nin', 'nhr', 'nsq', 'nog']) write(`gidb/nt.${extension}`, extension);
      for (const extension of ['gni', 'gno', 'gnd']) write(`gidb/gm1.${extension}`, extension);

      await openSearch(page);
      await program(page, 'blastn');
      await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
      await chooseDatabaseSource(page);
      await page.getByTestId('subject-db-folder-input').setInputFiles(join(work, 'gidb'));
      await expect(page.getByTestId('subject-db-selected')).toContainText('gidb/nt');
      await openDbFilters(page);
      await selectDbMaskMode(page, 'soft');
      await page.getByTestId('db-mask-algorithm').fill('0');
      await submitReadyRun(page, 1);
      const shown = await result(page, 1, 6);
      expect(shown.command.startsWith('BLASTDB=gidb losat blastn '), shown.command).toBe(true);
      expect(shown.command).toContain('-db gidb/nt -db_soft_mask 0');
      await chooseRun(page, 1);
      await page.getByTestId('results-view-details').click();
      await expect(page.getByTestId('run-command-0')).toContainText('BLASTDB=gidb losat blastn ');
      await expect(page.getByTestId('run-database-blastdb')).toHaveText('Run it in the folder that holds gidb/.');

      // `../gm2` from the folder on BLASTDB (`proj/dbs`, where gm1 is) is `proj/gm2.gni`: the command finds it, and so
      // does the run, whose engine has the same BLASTDB (line NP WW4l R2, B1 of the review of R1: R1 refused every run).
      write('proj/dbs/mydb.nal', 'DBLIST mydb\nMASKLIST gm1 ../gm2\n');
      write('proj/dbs/mydb.nin', 'nin');
      write('proj/dbs/gm1.gni', 'gm1');
      write('proj/gm2.gni', 'gm2');
      await page.getByTestId('tab-search').click();
      await page.getByTestId('subject-db-folder-input').setInputFiles(join(work, 'proj'));
      await expect(page.getByTestId('subject-db-selected')).toContainText('proj/dbs/mydb');
      await submitReadyRun(page, 2);
      const escaping = await result(page, 2, 6);
      expect(escaping.command.startsWith('BLASTDB=proj/dbs losat blastn '), escaping.command).toBe(true);
      expect(escaping.command).toContain('-db proj/dbs/mydb -db_soft_mask 0');
      await chooseRun(page, 2);
      await page.getByTestId('results-view-details').click();
      // The details name the folder to run the command in: the one that holds the chosen folder (N6).
      await expect(page.getByTestId('run-command-0')).toContainText('BLASTDB=proj/dbs losat blastn ');
      await expect(page.getByTestId('run-database-blastdb')).toHaveText('Run it in the folder that holds proj/.');
    });
  });
});

test.describe('WW4 real engine byte parity vs native losat', () => {
  test.skip(ENGINE === undefined, NO_ENGINE_REASON);
  test.skip(NATIVE === undefined, NO_NATIVE_REASON);
  test.setTimeout(300_000);

  test('matches native losat bytes for -db_soft_mask and -db_hard_mask on nucleotide (blastn) and protein (blastp) databases', async ({
    page,
  }) => {
    await withTempWorkDir('losat-ww4-dbmask-', async (work) => {
      // 1. Nucleotide DB (`a5`) with `-task blastn`: soft mask 30, hard mask 30, and soft mask by name `windowmasker`.
      const nucDir = join(work, 'nucdb');
      const nucFiles = copyMatching(join(LOSAT, 'tests/db_search/dbmask'), nucDir, (name) => name.startsWith('a5.'));
      const nucQueryPath = join(LOSAT, 'tests/db_search/dbmask/q.fna');
      const nucQueryText = readFileSync(nucQueryPath, 'utf8');
      const nucBase = ['blastn', '-query', nucQueryPath, '-db', 'a5', '-task', 'blastn'];

      await openSearch(page);
      await program(page, 'blastn');
      await paste(page, 'query', nucQueryText);
      await chooseDatabaseSource(page);
      await setSubjectDbFiles(page, nucFiles);
      await expect(page.getByTestId('subject-db-selected')).toContainText('a5');
      await openParameters(page);
      await task(page, 'blastn');

      // Run 1: -db_soft_mask 30
      await openDbFilters(page);
      await selectDbMaskMode(page, 'soft');
      await page.getByTestId('db-mask-algorithm').fill('30');
      await submit(page);
      await waitStatus(page, 1, 'completed');

      const unmaskedNuc6 = runNative(nucBase, nucDir, 6);
      const softNuc6 = await expectRunParity(page, 1, [0, 6, 7], {
        nativeArgs: [...nucBase, '-db_soft_mask', '30'],
        cwd: nucDir,
        mustContain: ['-db_soft_mask 30'],
        mustOmit: ['-db_hard_mask'],
        label: 'blastn -db_soft_mask 30',
      });
      expect(softNuc6).not.toBe(unmaskedNuc6);

      // Run 2: switch to -db_hard_mask 30 (value preserved)
      await selectDbMaskMode(page, 'hard');
      await expect(page.getByTestId('db-mask-algorithm')).toHaveValue('30');
      await submit(page);
      await waitStatus(page, 2, 'completed');

      const hardNuc6 = await expectRunParity(page, 2, [0, 6, 7], {
        nativeArgs: [...nucBase, '-db_hard_mask', '30'],
        cwd: nucDir,
        mustContain: ['-db_hard_mask 30'],
        mustOmit: ['-db_soft_mask'],
        label: 'blastn -db_hard_mask 30',
      });
      expect(hardNuc6).not.toBe(softNuc6);
      expect(hardNuc6).not.toBe(unmaskedNuc6);

      // Run 3: -db_soft_mask by algorithm name (`windowmasker`)
      await selectDbMaskMode(page, 'soft');
      await page.getByTestId('db-mask-algorithm').fill('windowmasker');
      await submit(page);
      await waitStatus(page, 3, 'completed');
      await expectRunParity(page, 3, [6], {
        nativeArgs: [...nucBase, '-db_soft_mask', 'windowmasker'],
        cwd: nucDir,
        mustContain: ['-db_soft_mask windowmasker'],
        label: 'blastn -db_soft_mask windowmasker',
      });

      // 2. Protein DB (`ps5`): -db_soft_mask 21 and -db_hard_mask 21 (outfmt 0, 6, 7)
      const protDir = join(work, 'protdb');
      const protFiles = copyMatching(join(LOSAT, 'tests/db_search/dbmaskp'), protDir, (name) => name.startsWith('ps5.'));
      const protQueryPath = join(LOSAT, 'tests/db_search/dbmaskp/qp.faa');
      const protQueryText = readFileSync(protQueryPath, 'utf8');
      const protBase = ['blastp', '-query', protQueryPath, '-db', 'ps5'];

      await program(page, 'blastp');
      await paste(page, 'query', protQueryText);
      await setSubjectDbFiles(page, protFiles);
      await expect(page.getByTestId('subject-db-selected')).toContainText('ps5');
      await openDbFilters(page);
      await selectDbMaskMode(page, 'soft');
      await page.getByTestId('db-mask-algorithm').fill('21');
      await submit(page);
      await waitStatus(page, 4, 'completed');

      const unmaskedProt6 = runNative(protBase, protDir, 6);
      const softProt6 = await expectRunParity(page, 4, [0, 6, 7], {
        nativeArgs: [...protBase, '-db_soft_mask', '21'],
        cwd: protDir,
        mustContain: ['-db_soft_mask 21'],
        mustOmit: ['-db_hard_mask'],
        label: 'blastp -db_soft_mask 21',
      });
      expect(softProt6).not.toBe(unmaskedProt6);

      await selectDbMaskMode(page, 'hard');
      await expect(page.getByTestId('db-mask-algorithm')).toHaveValue('21');
      await submit(page);
      await waitStatus(page, 5, 'completed');

      const hardProt6 = await expectRunParity(page, 5, [0, 6, 7], {
        nativeArgs: [...protBase, '-db_hard_mask', '21'],
        cwd: protDir,
        mustContain: ['-db_hard_mask 21'],
        mustOmit: ['-db_soft_mask'],
        label: 'blastp -db_hard_mask 21',
      });
      expect(hardProt6).not.toBe(softProt6);
      expect(hardProt6).not.toBe(unmaskedProt6);
    });
  });

  test('finds the GI masks of a database in a folder as its command (BLASTDB=<folder>) does, and of files at the root as the current directory does (WW4l)', async ({
    page,
    browserName,
  }) => {
    await withTempWorkDir('losat-ww4l-gimask-', async (work) => {
      // A database made with -gi_mask in its own folder (`-out mydb -gi_mask_name gm1`: the GI mask files beside the
      // database), and one made from the folder above (`-out dbs/mydb -gi_mask_name gm1`: the GI mask files at the
      // folder's top, the database in its subfolder `dbs`; the command line's current-directory case).
      const beside = giMaskedDatabase(join(work, 'dbs'), 'mydb');
      giMaskedDatabase(join(work, 'proj'), 'dbs/mydb');
      const queryPath = join(work, 'q.fa');
      const queryText = giMaskQuery();
      writeFileSync(queryPath, queryText);
      // The shown command, run natively from the folder that the run directory's root stands for (`cwd`).
      const nativeOf = (command: string, cwd: string, db: string, mask: string[]) => {
        const env = /^BLASTDB=(\S+) losat /.exec(command)?.[1];
        return (format: 0 | 6) =>
          runNative(['blastn', '-query', queryPath, '-db', db, ...mask], cwd, format, env === undefined ? {} : { BLASTDB: env });
      };

      await openSearch(page);
      await program(page, 'blastn');
      await paste(page, 'query', queryText);
      await chooseDatabaseSource(page);
      await openDbFilters(page);
      // Only Chromium lets the test choose a folder (webkitdirectory); the other browsers open the files, at the root.
      const folders = browserName === 'chromium';
      const cases = folders
        ? [
            { dir: join(work, 'dbs'), cwd: work, db: 'dbs/mydb', blastdb: 'dbs' },
            { dir: join(work, 'proj'), cwd: work, db: 'proj/dbs/mydb', blastdb: 'proj' },
          ]
        : [{ files: beside, cwd: join(work, 'dbs'), db: 'mydb', blastdb: undefined }];
      let run = 0;
      for (const c of cases) {
        if ('dir' in c) await page.getByTestId('subject-db-folder-input').setInputFiles(c.dir!);
        else await setSubjectDbFiles(page, c.files!);
        await expect(page.getByTestId('subject-db-selected')).toContainText(c.db);
        const prefix = c.blastdb === undefined ? 'losat blastn ' : `BLASTDB=${c.blastdb} losat blastn `;
        let unmasked: string | undefined;
        for (const [mode, flag] of [
          ['soft', '-db_soft_mask'],
          ['hard', '-db_hard_mask'],
        ] as const) {
          await selectDbMaskMode(page, mode);
          await page.getByTestId('db-mask-algorithm').fill('0');
          run += 1;
          await submitReadyRun(page, run);
          for (const format of [0, 6] as const) {
            const shown = await result(page, run, format);
            expect(shown.command.startsWith(prefix), `${c.db} ${flag} command: ${shown.command}`).toBe(true);
            expect(shown.command).toContain(`-db ${c.db} `);
            expect(shown.command).toContain(`${flag} 0`);
            expect(shown.output, `${c.db} ${flag} 0 outfmt ${format}`).toBe(nativeOf(shown.command, c.cwd, c.db, [flag, '0'])(format));
            if (format === 6 && mode === 'hard') {
              unmasked ??= nativeOf(shown.command, c.cwd, c.db, [])(6);
              expect(shown.output, 'the hard mask changed the hits').not.toBe(unmasked);
            }
          }
        }
        // The run's details say which folder the command puts on BLASTDB.
        await chooseRun(page, run);
        await page.getByTestId('results-view-details').click();
        if (c.blastdb === undefined) await expect(page.getByTestId('run-database-blastdb')).toHaveCount(0);
        else {
          await expect(page.getByTestId('run-command-0')).toContainText(`BLASTDB=${c.blastdb} `);
          await expect(page.getByTestId('run-database-blastdb')).toContainText('Run it in the folder that holds ');
        }
        await page.getByTestId('tab-search').click();
        await openDbFilters(page);
      }
    });
  });

  test('searches a database whose alias names a GI mask with ".." (gm1 ../gm2), and an alias whose DBLIST member only BLASTDB holds, as their commands do (WW4l R2)', async ({
    page,
    browserName,
  }) => {
    test.skip(browserName !== 'chromium', 'Only Chromium lets the test choose a folder (webkitdirectory).');
    await withTempWorkDir('losat-ww4l-r2-', async (work) => {
      const queryPath = join(work, 'q.fa');
      const queryText = giMaskQuery();
      writeFileSync(queryPath, queryText);
      const nucl = GI_MASK_INPUTS.get('nucl.fa')!;
      // B1 of the review of R1: `proj/dbs/mydb` with the GI mask gm1 beside it, and a GI mask gm2 (another dust level)
      // in the folder above, which the alias names `../gm2` from its own folder. BLASTDB=proj/dbs finds both; the run's
      // engine has that BLASTDB too.
      giMaskedDatabase(join(work, 'proj/dbs'), 'mydb');
      const gm2Inputs = new Map([
        ['nucl.fa', nucl],
        ['dust10_nucl.asnb', join(LOSAT, 'tests/seqdb/gi_mask/in/dust10_nucl.asnb')],
      ]);
      const gm2Args = ['-in', 'nucl.fa', '-dbtype', 'nucl', '-parse_seqids', '-mask_data', 'dust10_nucl.asnb', '-gi_mask', '-gi_mask_name', 'gm2', '-out', 'x'];
      for (const path of nativeMakeblastdb(join(work, 'gm2made'), gm2Inputs, gm2Args)) {
        const name = basename(path);
        if (name.startsWith('gm2.')) copyFileSync(path, join(work, 'proj', name));
      }
      const alias = join(work, 'proj/dbs/mydb.nal');
      const aliasText = readFileSync(alias, 'utf8');
      expect(aliasText).toMatch(/^MASKLIST gm1 $/m);
      writeFileSync(alias, aliasText.replace(/^MASKLIST gm1 $/m, 'MASKLIST gm1 ../gm2'));
      // B2 of that review, NCBI's layout: `nt` and the taxonomy files in the BLASTDB folder `blast`, an alias `custom/my`
      // below it whose member `nt` is in neither the alias's folder nor the current directory: only BLASTDB=blast finds it.
      nativeMakeblastdb(join(work, 'blast'), new Map([['nucl.fa', nucl]]), ['-in', 'nucl.fa', '-dbtype', 'nucl', '-parse_seqids', '-taxid', '9606', '-out', 'nt']);
      for (const name of ['taxdb.bti', 'taxdb.btd']) copyFileSync(join(LOSAT, 'tests/seqdb/taxdb/good', name), join(work, 'blast', name));
      mkdirSync(join(work, 'blast/custom'));
      writeFileSync(join(work, 'blast/custom/my.nal'), 'TITLE my\nDBLIST nt\n');

      await openSearch(page);
      await program(page, 'blastn');
      await paste(page, 'query', queryText);
      await chooseDatabaseSource(page);
      let run = 0;
      for (const c of [
        { dir: 'proj', db: 'proj/dbs/mydb', blastdb: 'proj/dbs', masks: [[], ['-db_hard_mask', '0'], ['-db_hard_mask', '1']] },
        { dir: 'blast', db: 'blast/custom/my', blastdb: 'blast', masks: [[]] },
      ]) {
        await page.getByTestId('subject-db-folder-input').setInputFiles(join(work, c.dir));
        if (c.dir === 'blast') {
          await page.getByTestId('subject-db-select').selectOption(c.db);
          await expect(page.getByTestId('subject-db-select')).toHaveValue(c.db);
        } else await expect(page.getByTestId('subject-db-selected')).toContainText(c.db);
        await openDbFilters(page);
        const outputs = new Set<string>();
        for (const mask of c.masks) {
          await selectDbMaskMode(page, mask.length === 0 ? 'none' : 'hard');
          if (mask.length > 0) await page.getByTestId('db-mask-algorithm').fill(mask[1]!);
          run += 1;
          await submitReadyRun(page, run);
          for (const format of [0, 6] as const) {
            const shown = await result(page, run, format);
            expect(shown.command.startsWith(`BLASTDB=${c.blastdb} losat blastn `), `${c.db} ${mask.join(' ')}: ${shown.command}`).toBe(true);
            expect(shown.command).toContain(`-db ${c.db}`);
            const native = runNative(['blastn', '-query', queryPath, '-db', c.db, ...mask], work, format, { BLASTDB: c.blastdb });
            expect(shown.output, `${c.db} ${mask.join(' ')} outfmt ${format}`).toBe(native);
            if (format === 6) outputs.add(shown.output);
          }
        }
        // No mask, gm1 and gm2 each give their own hits: the run read the mask that its id names.
        expect(outputs.size, `${c.db}: one output per mask`).toBe(c.masks.length);
        await openDbFilters(page);
      }
    });
  });

  test('matches native losat bytes for BLASTN -db with -window_masker_taxid, -window_masker_db + -no_taxid_expansion, and real refusal on conflict', async ({
    page,
  }) => {
    await withTempWorkDir('losat-ww4-wmdb-', async (work) => {
      const countsBytes = readFileSync(WM_COUNTS_PATH);
      const wmPath = join(work, 'wm_path');
      mkdirSync(join(wmPath, String(WM_TAXID)), { recursive: true });
      copyFileSync(WM_COUNTS_PATH, join(wmPath, String(WM_TAXID), 'wmasker.obinary'));

      const dbDir = join(work, 'wmdb');
      const dbFiles = copyMatching(join(LOSAT, 'tests/db_search'), dbDir, (name) => name.startsWith('wm_s60k.'));
      const queryText = readFileSync(WM_QUERY_PATH, 'utf8');
      const wmBase = ['blastn', '-query', WM_QUERY_PATH, '-db', 'wm_s60k', '-task', 'blastn'];

      // Stub NCBI FTP for taxid 562 (zero live network requests).
      await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, async (route) => {
        const cors = { 'Access-Control-Allow-Origin': '*', 'Access-Control-Expose-Headers': 'Content-Range, Content-Length, Last-Modified' };
        if (route.request().url() !== WM_URL) {
          await route.fulfill({ status: 404, headers: cors, body: 'Not Found' });
          return;
        }
        await route.fulfill({
          status: 200,
          headers: {
            ...cors,
            'Content-Type': 'application/octet-stream',
            'Content-Length': String(countsBytes.length),
            'Last-Modified': LAST_MODIFIED,
          },
          body: countsBytes,
        });
      });

      await openSearch(page);
      await program(page, 'blastn');
      await paste(page, 'query', queryText);
      await chooseDatabaseSource(page);
      await setSubjectDbFiles(page, dbFiles);
      await expect(page.getByTestId('subject-db-selected')).toContainText('wm_s60k');
      await openParameters(page);
      await task(page, 'blastn');

      // 1. BLASTN -db + -window_masker_taxid 562 (OPFS download + search)
      await enableWmTaxid(page, WM_TAXID);
      await page.getByTestId('counts-download').click();
      await expect(page.getByTestId('counts-delete')).toBeVisible();
      await submitReadyRun(page, 1);
      const unmasked6 = runNative(wmBase, dbDir, 6);
      const taxid6 = await expectRunParity(page, 1, [0, 6, 7], {
        nativeArgs: [...wmBase, '-window_masker_taxid', String(WM_TAXID)],
        cwd: dbDir,
        env: { WINDOW_MASKER_PATH: wmPath },
        mustContain: ['-db wm_s60k', `-window_masker_taxid ${WM_TAXID}`],
        label: 'blastn -db -window_masker_taxid 562',
      });
      expect(taxid6).not.toBe(unmasked6);

      // Run details records the OPFS/downloaded WindowMasker provenance even for -db runs.
      await chooseRun(page, 1);
      await page.getByTestId('results-view-details').click();
      await expect(page.getByTestId('run-window-masker')).toHaveAttribute('data-sha256', sha256(countsBytes));
      await expect(page.getByTestId('run-window-masker-url')).toHaveText(WM_URL);
      await page.getByTestId('tab-search').click();

      // 2. Real engine refusal when -window_masker_taxid and -no_taxid_expansion are both active.
      await page.getByTestId('param-window_masker_db').uncheck();
      await openDbFilters(page);
      await checkNoTaxidExpansion(page);
      await chooseFastaSource(page);
      await enableWmTaxid(page, WM_TAXID);
      await chooseDatabaseSource(page);

      await expectValidationState(page, 'invalid');
      await expect(page.getByTestId('argv-validation')).toContainText("Incompatible with argument:  `no_taxid_expansion'");
      await expect(page.getByTestId('param-window_masker_db-taxid')).toHaveAttribute('aria-invalid', 'true');
      await expect(page.getByTestId('db-filter-no_taxid_expansion')).toHaveAttribute('aria-invalid', 'true');
      await expectWmConflict(page, true);

      // 3. One-click "Use Counts file" switches to -window_masker_db while keeping -no_taxid_expansion -> valid and byte-identical!
      await page.getByTestId('param-window_masker_db-use-file').click();
      await expect(page.getByTestId('param-window_masker_db-by')).toHaveValue('file');
      await page.getByTestId('param-window_masker_db-file').setInputFiles(WM_COUNTS_PATH);
      await submitReadyRun(page, 2);
      await expectRunParity(page, 2, [0, 6, 7], {
        nativeArgs: [...wmBase, '-window_masker_db', WM_COUNTS_PATH, '-no_taxid_expansion'],
        cwd: dbDir,
        mustContain: ['-db wm_s60k', '-window_masker_db mg1655_u9.obinary', '-no_taxid_expansion'],
        mustOmit: ['-window_masker_taxid'],
        label: 'blastn -db -window_masker_db -no_taxid_expansion',
      });
    });
  });

  test('BLASTN -db with -taxids beside -window_masker_taxid does not run, and with the Counts file gives the native losat bytes', async ({
    page,
  }) => {
    await withTempWorkDir('losat-ww4-taxids-', async (work) => {
      const dbDir = join(work, 'taxdb');
      const taxfilter = join(LOSAT, 'tests/db_search/taxfilter');
      const files = copyMatching(taxfilter, dbDir, (name) => name === 'taxonomy4blast.sqlite3' || /^tfn\..*(?<!fna|map)$/.test(name));
      const queryPath = join(taxfilter, 'q.fna');
      await openSearch(page);
      await program(page, 'blastn');
      await paste(page, 'query', readFileSync(queryPath, 'utf8'));
      await chooseDatabaseSource(page);
      await setSubjectDbFiles(page, files);
      await expect(page.getByTestId('subject-db-selected')).toContainText('tfn');
      await openParameters(page);
      await enableWmTaxid(page, WM_TAXID);
      await openDbFilters(page);
      await page.getByTestId('db-filter-taxids').fill('9606');

      // The engine takes the command line and refuses it only as the run reads the list: the form says it before that.
      await expectValidationState(page, 'ok');
      await expectWmConflict(page, true);
      await expect(page.getByTestId('param-window_masker_db-clear-noexp')).toHaveCount(0);
      await submit(page);
      await expect(page.getByTestId('search-message')).toHaveText(
        '-window_masker_taxid is incompatible with -taxids. Switch WindowMasker to Counts file (-window_masker_db).',
      );

      await page.getByTestId('param-window_masker_db-use-file').click();
      await page.getByTestId('param-window_masker_db-file').setInputFiles(WM_COUNTS_PATH);
      await submitReadyRun(page, 1);
      const base = ['blastn', '-query', queryPath, '-db', 'tfn'];
      const found = await expectRunParity(page, 1, [0, 6, 7], {
        nativeArgs: [...base, '-window_masker_db', WM_COUNTS_PATH, '-taxids', '9606'],
        cwd: dbDir,
        mustContain: ['-db tfn', '-window_masker_db mg1655_u9.obinary', '-taxids 9606'],
        mustOmit: ['-window_masker_taxid'],
        label: 'blastn -db -window_masker_db -taxids 9606',
      });
      expect(found).not.toBe(runNative([...base, '-window_masker_db', WM_COUNTS_PATH], dbDir, 6));
    });
  });
});
