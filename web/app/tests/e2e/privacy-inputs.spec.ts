// V-PRIV, everything that the app takes from the user (the head of privacy.spec.ts): each text box and each file picker of
// each tab and mode, and the files that go with a run beside its sequences: a database's, the lists of its filters, the
// repeats, the file of -conffile, and those of a tool's run directory.
import { mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Locator, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { reload } from './support/navigate';
import { downloaded, jobTitle, MARKER, markedFile, NUCLEOTIDES, runTool, saveAll, test } from './support/privacy';
import {
  chooseRun,
  described,
  openParameters,
  openSearch,
  openToolTab,
  paste,
  program,
  submit,
  waitStatus,
  type DescribedPanel,
} from './support/search';

// The engine is slower in Firefox and WebKit than in Chromium.
test.setTimeout(300_000);
test.use({ actionTimeout: 30_000 });

/** A folder on the disk whose name and file have the marker, for the pickers that take a folder. */
function markedFolder(): string {
  const folder = test.info().outputPath(`${MARKER.word}-folder`);
  mkdirSync(folder, { recursive: true });
  writeFileSync(join(folder, `${MARKER.word}.fna`), NUCLEOTIDES);
  return folder;
}

/** What a text box gets: a marker. The taxonomy ID of the counts keeps only the digits of what is typed. */
const typed = (id: string): string => (id === 'param-window_masker_db-taxid' ? MARKER.digits : MARKER.word);

// What changes which text boxes and file pickers a form shows, beside its modes (`.program-tabs`):
/** the parts that start closed: the options, and the filters of a database; */
const CLOSED =
  'button:is([data-testid$="-options-toggle"], [data-testid="algorithm-parameters-toggle"])[aria-expanded="false"], details[data-testid="subject-db-filters"]:not([open]) > summary';
/** the boxes of BLASTN's counts and repeats; */
const OPENERS = ':is([data-testid="param-window_masker_db"], [data-testid="param-filtering_db"]):not(:checked)';
/** the lists whose "Other" shows a text box; */
const OTHER = 'select:has(option[value="other"])';
/** the kinds of a query, a subject and an archive, and PSI-BLAST; */
const SOURCES = 'input[type="radio"]:enabled:is([data-testid*="-source-"], [data-testid="param-task-psiblast"])';
/** and the values of these lists. */
const LISTS = ['mk-param-input_type', 'param-window_masker_db-by'];
/** Where a file can be dropped. */
const DROP = ['query-panel', 'subject-panel', 'wm-input-block', 'ms-input-block', 'mk-input-block', 'bf-archive-dropzone'];

/** Drops a file on each of the DROP that `panel` shows and that `given` does not name, and adds them to `given`. */
async function dropAll(panel: Locator, given: Set<string>): Promise<void> {
  for (const name of DROP) {
    const zone = panel.getByTestId(name);
    if (given.has(name) || (await zone.count()) === 0) continue;
    given.add(name);
    const dataTransfer = await panel.page().evaluateHandle(
      ([name, text]) => {
        const transfer = new DataTransfer();
        transfer.items.add(new File([text], name));
        return transfer;
      },
      [`${MARKER.word}-dropped.fna`, NUCLEOTIDES] as const,
    );
    await zone.dispatchEvent('drop', { dataTransfer });
  }
}

/**
 * Gives the marker to every text box and every file picker that `panel` shows and that `given` does not name, those that
 * appear on the way included, drops a file on it, and adds their test ids to `given`.
 */
async function giveAll(panel: Locator, given: Set<string>): Promise<void> {
  for (;;) {
    for (const closed = panel.locator(CLOSED); (await closed.count()) > 0; ) await closed.first().click();
    for (const boxes = panel.locator(OPENERS); (await boxes.count()) > 0; ) await boxes.first().check();
    for (const list of await panel.locator(OTHER).all()) await list.selectOption('other');
    const fields = await panel.locator('textarea, input').evaluateAll((all) =>
      (all as Array<HTMLInputElement | HTMLTextAreaElement>)
        .filter((field) => !field.disabled && !['checkbox', 'radio'].includes(field.type) && (field.type === 'file' || field.checkVisibility()))
        .map((field) => ({ id: field.dataset.testid ?? '', type: field.type, folder: 'webkitdirectory' in field && field.webkitdirectory })),
    );
    expect(fields.map(({ id }) => id), 'fields without a test id').not.toContain('');
    const rest = fields.filter(({ id }) => !given.has(id));
    if (rest.length === 0) return dropAll(panel, given);
    // A text, such as the format of the input, can take the boxes and pickers of sequences away: these come first.
    for (const { id, type, folder } of [...rest.filter((field) => field.type !== 'text'), ...rest.filter((field) => field.type === 'text')]) {
      const field = panel.getByTestId(id);
      if ((await field.count()) === 0) continue;
      given.add(id);
      if (type === 'file') await field.setInputFiles(folder ? markedFolder() : markedFile('fna', NUCLEOTIDES));
      else {
        await field.fill(typed(id));
        await expect(field, id).toHaveValue(typed(id));
      }
    }
  }
}

/** `giveAll` in each mode of the panel shown and for each of its sources. Returns the test ids. */
async function giveModes(page: Page): Promise<Set<string>> {
  const panel = page.locator('[data-describe]:visible');
  const id = (await panel.getAttribute('data-testid')) as DescribedPanel;
  await described(page, id);
  const all = new Set<string>();
  const modes = await panel.locator('.program-tabs').getByRole('radio').all();
  for (const mode of modes.length > 0 ? modes : [undefined]) {
    await mode?.check();
    await described(page, id);
    const given = new Set<string>();
    await giveAll(panel, given);
    for (const list of LISTS.map((name) => panel.getByTestId(name))) {
      if ((await list.count()) === 0) continue;
      for (const value of await list.locator('option').evaluateAll((options) => options.map((option) => (option as HTMLOptionElement).value))) {
        await list.selectOption(value);
        await giveAll(panel, given);
      }
    }
    const chosen = new Set<string>();
    for (;;) {
      const sources = await panel.locator(SOURCES).evaluateAll((radios) => radios.map((radio) => (radio as HTMLElement).dataset.testid!));
      const next = sources.find((source) => !chosen.has(source));
      if (next === undefined) break;
      chosen.add(next);
      await panel.getByTestId(next).check();
      await described(page, id);
      await giveAll(panel, given);
    }
    // The next mode keeps the sequences: without them its cards do not add up.
    for (const remove of [/^(?:query|subject)-source-0-remove$/, /^(?:wm|ms)-fasta-remove-0$/]) {
      while ((await panel.getByTestId(remove).count()) > 0) await panel.getByTestId(remove).first().click();
    }
    for (const name of given) all.add(name);
  }
  return all;
}

test('every text box and file picker of the Search tab', async ({ page, net }) => {
  await openSearch(page);
  const given = await giveModes(page);
  // Those that show only with a choice before them.
  for (const id of [
    'query-panel',
    'subject-panel',
    'query-file-input',
    'query-msa-master-idx',
    'subject-db-files-input',
    'db-filter-seqidlist-input',
    'param-window_masker_db-file',
    'param-window_masker_db-taxid',
    'param-filtering_db-files-input',
    'settings-file',
    'param-max_target_seqs-other',
    'param-out_pssm',
  ]) {
    expect(given).toContain(id);
  }
  expect(net.take()).toEqual([]);
});

test('every text box and file picker of the tools', async ({ page, net }) => {
  await openSearch(page);
  await page.getByTestId('tab-tools').click();
  const given = new Set<string>();
  for (const tool of await page.getByRole('tablist', { name: 'Tools' }).getByRole('tab').all()) {
    await tool.click();
    for (const id of await giveModes(page)) given.add(id);
  }
  for (const id of [...DROP.slice(2), 'wm-ustat-file', 'wm-convert-file', 'ms-in-files', 'mk-db-files', 'mk-param-taxid_map-file', 'bf-archive-file-input', 'bf-archive-paste']) {
    expect(given).toContain(id);
  }
  for (const prefix of ['wm', 'ms', 'mk', 'bf']) expect(given).toContain(`${prefix}-run-files-input`);
  expect(net.take()).toEqual([]);
});

/** The files that the makeblastdb run shown has made, as files to open again. */
async function madeFiles(page: Page): Promise<Array<ReturnType<typeof markedFile>>> {
  const names = await page.getByTestId('tool-made-files-list').locator('[data-testid^="tool-made-file-name-"]').allTextContents();
  const files = [];
  for (const [index, name] of names.entries()) {
    const text = await downloaded(page, page.getByTestId(`tool-made-file-download-${index}`));
    files.push({ ...markedFile('', text), name: name.trim() });
  }
  return files;
}

const SETTINGS = markedFile('ini', `[BLAST]\nBLASTDB=${MARKER.word}-folder\n`);

test("a database's files, a list of its filters, the file of -conffile, a reload, and the repeats", async ({ page, net }) => {
  page.on('dialog', (dialog) => void dialog.accept());
  await openSearch(page);
  await openToolTab(page, 'makeblastdb');
  await described(page, 'mk-panel', 'ready');
  await page.getByTestId('mk-fasta-input').fill(NUCLEOTIDES);
  await page.getByTestId('mk-param-dbtype-nucl').check();
  await page.getByTestId('mk-param-out').fill(MARKER.word);
  const more = page.getByTestId('mk-options-toggle');
  if ((await more.getAttribute('aria-expanded')) !== 'true') await more.click();
  await page.getByTestId('mk-param-parse_seqids').check();
  await page.getByTestId('mk-param-taxid_map-file').setInputFiles(markedFile('map', `${MARKER.word}_n1 562\n${MARKER.word}_n2 562\n`));
  await runTool(page, 'mk-panel', 1);
  const database = await madeFiles(page);
  expect(database.length).toBeGreaterThan(2);

  await page.getByTestId('tab-search').click();
  await program(page, 'blastn');
  await paste(page, 'query', NUCLEOTIDES);
  await jobTitle(page);
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles(database);
  await expect(page.getByTestId('subject-db-selected')).toContainText(MARKER.word, { timeout: 60_000 });
  await page.getByTestId('subject-db-filters-toggle').click();
  await page.getByTestId('db-filter-seqidlist-input').setInputFiles(markedFile('ids', `${MARKER.word}_n1\n`));
  await expect(page.getByTestId('db-filter-seqidlist-name')).toContainText(MARKER.word);
  await openParameters(page);
  if (BUILD_HAS_ENGINE) {
    // Only the engine reads -conffile.
    await page.getByTestId('param-extra').fill(`-conffile ${SETTINGS.name}`);
    await page.getByTestId('param-conffile-file').setInputFiles(SETTINGS);
  }
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 2, 'completed');
  await chooseRun(page, 2);
  if (BUILD_HAS_ENGINE) {
    await expect(page.getByTestId('subject-table')).toContainText(`${MARKER.word}_n1`);
    await expect(page.getByTestId('subject-table')).not.toContainText(`${MARKER.word}_n2`);
  }
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-database-filters')).toContainText(`-seqidlist ${MARKER.word}.ids`);
  if (BUILD_HAS_ENGINE) await expect(page.getByTestId('run-conffile')).toContainText(SETTINGS.name);
  expect(net.take()).toEqual([]);

  // The browser keeps the name of the database: the form asks for its files again.
  await reload(page);
  await described(page);
  await page.getByTestId('subject-source-database').check();
  await expect(page.getByTestId('subject-db-reload')).toContainText(MARKER.word);
  expect(net.take()).toEqual([]);

  await page.getByTestId('subject-source-fasta').check();
  await paste(page, 'query', NUCLEOTIDES);
  await paste(page, 'subject', NUCLEOTIDES);
  await openParameters(page);
  await page.getByTestId('param-filtering_db').check();
  await page.getByTestId('param-filtering_db-files-input').setInputFiles(database);
  await expect(page.getByTestId('param-filtering_db-selected')).toContainText(MARKER.word, { timeout: 60_000 });
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-run-options')).toContainText(`-filtering_db ${MARKER.word}`);
  expect(net.take()).toEqual([]);
});

test("the files of a tool's run directory", async ({ page, net }) => {
  await openSearch(page);
  // WindowMasker: the names of the FASTA files in a list, and the file of -conffile.
  await openToolTab(page, 'windowmasker');
  await described(page, 'wm-panel', 'ready');
  await page.getByTestId('wm-stage-mk_counts').check();
  const more = page.getByTestId('wm-options-toggle');
  if ((await more.getAttribute('aria-expanded')) !== 'true') await more.click();
  await page.getByTestId('wm-param-fa_list').selectOption('true');
  await page.getByTestId('wm-in-files').setInputFiles([markedFile('list', `${MARKER.word}.fna\n`), markedFile('fna', NUCLEOTIDES)]);
  await page.getByTestId('wm-in-name').fill(`${MARKER.word}.list`);
  await page.getByTestId('wm-run-files-input').setInputFiles(SETTINGS);
  if (BUILD_HAS_ENGINE) await page.getByTestId('wm-param-extra').fill(`-conffile ${SETTINGS.name}`);
  await page.getByTestId('wm-out').fill(`${MARKER.word}.counts`);
  await runTool(page, 'wm-panel', 1);
  await saveAll(page);
  expect(net.take()).toEqual([]);

  // makeblastdb: a database made again from the files of another one.
  await openToolTab(page, 'makeblastdb');
  await described(page, 'mk-panel', 'ready');
  await page.getByTestId('mk-fasta-input').fill(NUCLEOTIDES);
  await page.getByTestId('mk-param-dbtype-nucl').check();
  await page.getByTestId('mk-param-out').fill(MARKER.word);
  await runTool(page, 'mk-panel', 2);
  const database = await madeFiles(page);
  await openToolTab(page, 'makeblastdb');
  await page.getByTestId('mk-param-input_type').selectOption('blastdb');
  await page.getByTestId('mk-db-files').setInputFiles(database);
  await page.getByTestId('mk-db-in').fill(MARKER.word);
  await page.getByTestId('mk-param-out').fill(`${MARKER.word}-2`);
  await runTool(page, 'mk-panel', 3);
  await saveAll(page);
  expect(net.take()).toEqual([]);
});
