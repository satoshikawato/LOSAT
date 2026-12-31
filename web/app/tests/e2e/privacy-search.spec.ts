// V-PRIV, the routes of a search (the head of privacy.spec.ts): completed with its views, filters and downloads, its settings
// saved to a file and loaded from one, its inputs back in the form with "Edit Search", a search strategy exported and used,
// cancelled, failed, input and options that are refused, and a reload that leaves the page. The markers are in all that the user gives:
// file names, FASTA IDs, titles, sequences, the job title, options and filters.
import { expect, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { reload } from './support/navigate';
import { downloaded, jobTitle, MARKER, markedFile, nucleotides, record, test } from './support/privacy';
import {
  chooseRun,
  described,
  fasta,
  openFiles,
  openParameters,
  openSearch,
  paste,
  program,
  runMessage,
  settled,
  showDotPlot,
  showOutput,
  showRecords,
  submit,
  waitStatus,
} from './support/search';

// Engine searches are slower in Firefox and WebKit than in Chromium.
test.setTimeout(300_000);

const QUERY = record('q1', nucleotides(0)) + record('q2', nucleotides(1000));
const SUBJECTS = [
  { name: `${MARKER.word}-subject-1.fa`, text: record('s1', nucleotides(0) + nucleotides(1000)) },
  { name: `${MARKER.word}-subject-2.fa`, text: record('s2', nucleotides(0)) },
];

/**
 * A byte order mark before the first defline: the reader takes that line as residues, and stops at its digits. As a query it
 * starts a run that fails, as the command line does; as a subject the form refuses it.
 */
const UNREADABLE = `\uFEFF>${MARKER.word}_0123456789\n${MARKER.nucleotide}\n${QUERY}`;

/** Sets options: Percent identity to the marker number, and `extra` as Additional options. */
async function options(page: Page, extra = ''): Promise<void> {
  await openParameters(page);
  await page.getByTestId('param-perc_identity').fill(MARKER.number);
  await page.getByTestId('param-extra').fill(extra);
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
}

test('a completed search: its views, filters and downloads', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', SUBJECTS);
  await showRecords(page, 'subject');
  await page.getByTestId('subject-source-0-filter').fill(MARKER.word);
  await expect(page.getByTestId('subject-source-0-record-0')).toHaveAccessibleName(`Include record 1, ${MARKER.word}_s1`);
  await jobTitle(page);
  // Only the engine takes -logfile.
  await options(page, `-outfmt "7 qacc sacc ${MARKER.word}"${BUILD_HAS_ENGINE ? ` -logfile ${MARKER.word}.log` : ''}`);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
  await expect(page.getByTestId('results-run-options')).toContainText(`-perc_identity ${MARKER.number}`);
  expect(net.take()).toEqual([]);

  // The views, and the filters of the queries and of the results.
  await expect(page.getByTestId('graphic-canvas')).toHaveAttribute('data-drawn', /^[1-9]/);
  const subjects = page.getByTestId('subject-table');
  await expect(subjects).toContainText(`${MARKER.word}_s1`);
  await page.getByTestId('alignments').scrollIntoViewIfNeeded();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  await page.getByTestId('alignments-next-subject').click();
  await showDotPlot(page);
  await page.getByTestId('dotplot-zoom-in').click();
  await page.getByTestId('query-filter').fill(`${MARKER.word}_q2`);
  await expect(page.getByTestId('query-count')).toHaveText('1 of 2 queries');
  await page.getByTestId('query-row-1').click();
  await page.getByTestId('filter-bits').fill(MARKER.number);
  await page.getByTestId('filter-subject').fill(`${MARKER.word}_s1`);
  await page.getByTestId('filter-apply').click();
  await expect(subjects).toContainText(`${MARKER.word}_s1`);
  await expect(subjects).not.toContainText(`${MARKER.word}_s2`);
  await page.getByTestId('filter-evalue').fill(MARKER.word);
  await page.getByTestId('filter-apply').click();
  await expect(page.getByTestId('filter-problem')).toBeVisible();
  await page.getByTestId('filter-clear').click();

  // The Download of the hit sequences, in both of its places; the flanks as the user types them, and those that a record's end cut.
  await page.getByTestId('subject-mark-all').check();
  for (const place of ['subject-download', 'alignments-download']) {
    for (const item of ['complete', 'aligned', 'flanking']) {
      await page.getByTestId(place).click();
      if (item === 'flanking') {
        const right = page.getByTestId(`${place}-flank-right`);
        await right.fill(MARKER.word);
        await expect(page.getByTestId(`${place}-flank-error`)).toBeVisible();
        await right.fill(MARKER.digits);
      }
      const text = await downloaded(page, page.getByTestId(`${place}-${item}`));
      expect(text, `${place}-${item}`).toContain(`>${MARKER.word}_s`);
      if (item === 'flanking') {
        expect(text.replace(/^>.*$/gm, '>').replaceAll('\n', '')).toContain(MARKER.nucleotide);
        await expect(page.getByTestId('fasta-clipped').first()).toContainText(`${MARKER.word}_s`);
      }
    }
  }
  expect(net.take()).toEqual([]);

  // A file is written in some milliseconds: the page itself presses its Cancel, as soon as it is there.
  const cancelled = page.evaluate(
    () =>
      new Promise<void>((resolve) => {
        const observer = new MutationObserver(() => {
          const cancel = document.querySelector<HTMLButtonElement>('[data-testid="fasta-progress-cancel"]');
          if (cancel === null) return;
          observer.disconnect();
          cancel.click();
          resolve();
        });
        observer.observe(document.body, { subtree: true, childList: true });
      }),
  );
  await page.getByTestId('subject-download').click();
  await page.getByTestId('subject-download-complete').click();
  await cancelled;
  await expect(page.getByTestId('fasta-progress')).toHaveCount(0);
  await expect(page.getByTestId('fasta-summary')).toHaveCount(0);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-argv')).toContainText(MARKER.word);
  expect(net.take()).toEqual([]);

  // Each Download of the Outputs: every format, the input files that LOSAT made, and the file of -logfile.
  await showOutput(page, 1, 6, false);
  await expect(page.getByTestId('result-command')).toContainText(MARKER.number);
  await expect(page.getByTestId('outputs-subject-file')).toContainText(SUBJECTS[0]!.name);
  await expect(page.getByTestId('result-output')).toContainText(`${MARKER.word}_q1`);
  const format = page.getByTestId('output-format');
  const formats = await format.locator('option').evaluateAll((all) => all.map((option) => (option as HTMLOptionElement).value));
  expect(formats).toEqual(expect.arrayContaining(['own', '0', '6', '7', '11']));
  for (const value of formats) {
    await format.selectOption(value);
    const text = await downloaded(page, page.getByTestId('export-output'));
    if (['own', '0', '6', '7', '11'].includes(value)) expect(text, `the output of ${value}`).toContain(MARKER.word);
  }
  await format.selectOption('6');
  const delimiter = page.getByTestId('output-delimiter');
  await delimiter.fill(MARKER.word);
  await delimiter.press('Tab');
  await expect(page.getByTestId('result-command')).toContainText(`delim=${MARKER.word}`);
  await downloaded(page, page.getByTestId('export-output'));
  for (const role of ['query', 'subject']) expect(await downloaded(page, page.getByTestId(`outputs-${role}-download`))).toContain(MARKER.nucleotide);
  if (BUILD_HAS_ENGINE) {
    await page.getByTestId('format-run-files').click();
    await expect(page.getByTestId('run-file-name')).toHaveText(`${MARKER.word}.log`);
    await downloaded(page, page.getByTestId('run-file-download-0'));
  }
  expect(net.take()).toEqual([]);

  // "Download All": the same files from its menu, which closes after each.
  const menu = page.getByTestId('results-download-menu');
  await page.getByTestId('results-download-all').click();
  const items = await menu.getByRole('button').count();
  expect(items).toBe(formats.length + (BUILD_HAS_ENGINE ? 3 : 2));
  await page.getByTestId('results-download-all').click();
  for (let item = 0; item < items; item++) {
    await page.getByTestId('results-download-all').click();
    await downloaded(page, menu.getByRole('button').nth(item));
  }
  expect(net.take()).toEqual([]);
});

test('"Save settings", "Load settings" and "Edit Search"', async ({ page, net }) => {
  const message = page.getByTestId('settings-message');
  const load = page.getByTestId('settings-file');
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', SUBJECTS);
  await jobTitle(page);
  await options(page, `-outfmt "7 qacc sacc ${MARKER.word}"`);
  const saved = await downloaded(page, page.getByTestId('settings-save'));
  // The file has the options, and nothing of the inputs.
  expect(saved).toContain(`7 qacc sacc ${MARKER.word}`);
  expect(saved).toContain(MARKER.number);
  for (const input of [MARKER.nucleotide, `${MARKER.word}_`, `${MARKER.word}-subject`, `${MARKER.word} job`]) expect(saved).not.toContain(input);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  expect(net.take()).toEqual([]);

  // The form has a query that was not searched: "Edit Search" asks before it puts the run's in its place.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('query-source-0-remove').click();
  await paste(page, 'query', record('other', nucleotides(2000)));
  await chooseRun(page, 1);
  await page.getByTestId('results-edit-search').click();
  await page.getByTestId('replace-input-confirm').click();
  await expect(page.getByTestId('tab-search')).toHaveAttribute('aria-selected', 'true');
  await settled(page, 'query');
  await showRecords(page, 'query');
  await expect(page.getByTestId('query-source-0-record-0')).toHaveAccessibleName(`Include record 1, ${MARKER.word}_q1`);
  await expect(page.getByTestId('param-perc_identity')).toHaveValue(MARKER.number);
  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect(net.take()).toEqual([]);

  // A file with an option that is not one, and a file that is no settings file: the page names what it does not take.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('param-perc_identity').fill('');
  const settings = JSON.parse(saved) as { options: string[] };
  settings.options.push(`-${MARKER.word}`, MARKER.number);
  await load.setInputFiles(markedFile('json', JSON.stringify(settings)));
  await expect(message).toContainText(`Loaded ${MARKER.word}.json.`);
  await expect(message).toContainText(`-${MARKER.word} ${MARKER.number}`);
  await expect(page.getByTestId('param-perc_identity')).toHaveValue(MARKER.number);
  await load.setInputFiles(markedFile('fna', QUERY));
  await expect(message).toContainText(`${MARKER.word}.fna was not loaded.`);
  expect(net.take()).toEqual([]);
});

test('a search strategy: written by a search, chosen for another one, and "Edit Search" of that', async ({ page, net }) => {
  test.skip(!BUILD_HAS_ENGINE, 'only the engine writes and reads a search strategy (engine build)');
  const file = `${MARKER.word}.ss`;
  const extra = page.getByTestId('param-extra');
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', SUBJECTS);
  await jobTitle(page);
  await options(page, `-export_search_strategy ${file}`);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('format-run-files').click();
  // The titles of the user's sequences are in the file.
  const strategy = await downloaded(page, page.getByTestId('run-file-download-0'));
  expect(strategy).toContain(`${MARKER.word}_q1`);
  expect(net.take()).toEqual([]);

  await page.getByTestId('tab-search').click();
  await page.getByTestId('restore-defaults').click();
  await extra.fill(`-import_search_strategy ${file}`);
  await expect(page.getByTestId('param-strategy-missing')).toContainText(file);
  await page.getByTestId('param-strategy-file').setInputFiles(markedFile('asn', strategy));
  await expect(page.getByTestId('param-strategy-name')).toContainText(`${MARKER.word}.asn`);
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 2, 'completed');
  await chooseRun(page, 2);
  await expect(page.getByTestId('results-program')).toContainText(`${MARKER.word}.asn`);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-strategy')).toContainText(`${file}: ${MARKER.word}.asn`);
  expect(net.take()).toEqual([]);

  await page.getByTestId('tab-search').click();
  await page.getByTestId('param-strategy-remove').click();
  await chooseRun(page, 2);
  await page.getByTestId('results-edit-search').click();
  await expect(extra).toHaveValue(`-import_search_strategy ${file}`);
  // The page has a copy of the file, which comes back.
  await expect(page.getByTestId('param-strategy-name')).toContainText(`${MARKER.word}.asn`);
  await expect(page.getByTestId('param-strategy-missing')).toHaveCount(0);
  expect(net.take()).toEqual([]);
});

test('a region of each sequence, and a database made from the subject, with the sequences of its hits', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', record('q1', nucleotides(0)));
  await openFiles(page, 'subject', [{ name: `${MARKER.word}-subject.fa`, text: record('s1', nucleotides(0)) }]);
  await jobTitle(page);
  for (const role of ['query', 'subject'] as const) {
    for (const end of ['start', 'stop']) await page.getByTestId(`${role}-region-${end}`).fill(MARKER.word);
    await expect(page.getByTestId(`${role}-region-problem`)).toBeVisible();
    await page.getByTestId(`${role}-region-start`).fill('2');
    await page.getByTestId(`${role}-region-stop`).fill('400');
    await expect(page.getByTestId(`${role}-region-problem`)).toHaveCount(0);
  }
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
  await expect(page.getByTestId('results-run-options')).toContainText('-subject_loc 2-400');
  expect(net.take()).toEqual([]);

  await page.getByTestId('tab-search').click();
  await page.getByTestId('subject-region-clear').click();
  await page.getByTestId('subject-source-0-make-db-button').click();
  await expect(page.getByTestId('subject-db-selected')).toContainText(`run2/${MARKER.word}-subject.fa`, { timeout: 60_000 });
  await submit(page);
  await waitStatus(page, 3, 'completed');
  expect(net.take()).toEqual([]);

  await chooseRun(page, 3);
  await page.getByTestId('subject-mark-all').check();
  for (const item of ['complete', 'aligned', 'flanking']) {
    await page.getByTestId('subject-download').click();
    const text = await downloaded(page, page.getByTestId(`subject-download-${item}`));
    // The FakeEngine's database has sequences of its own.
    if (BUILD_HAS_ENGINE) expect(text, item).toContain(`>${MARKER.word}_`);
  }
  expect(net.take()).toEqual([]);
});

test('a cancelled search, and the next one', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastp');
  // A proteome against itself: many seconds with the engine. The FakeEngine's run takes 0.15 s, so the page itself presses
  // Cancel, as soon as it says that the search is running.
  const proteome = { name: `${MARKER.word}-proteome.faa`, text: record('p1', MARKER.protein) + fasta('NZ_CP006932.faa').toString('latin1') };
  await openFiles(page, 'query', [proteome]);
  await openFiles(page, 'subject', [proteome]);
  await jobTitle(page);
  await page.evaluate(() => {
    const observer = new MutationObserver(() => {
      const cancel = document.querySelector<HTMLButtonElement>('[data-testid="run-status-cancel"]');
      if (cancel === null || document.querySelector('[data-testid="run-1-option"][data-status="running"]') === null) return;
      observer.disconnect();
      cancel.click();
    });
    observer.observe(document.body, { subtree: true, childList: true, attributes: true });
  });
  await submit(page);
  await waitStatus(page, 1, 'cancelled');
  await runMessage(page, 1);
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
  expect(net.take()).toEqual([]);

  // The engine starts again after a cancel.
  await page.getByTestId('tab-search').click();
  for (const role of ['query', 'subject'] as const) {
    await page.getByTestId(`${role}-source-0-remove`).click();
    await paste(page, role, record('p2', MARKER.protein.repeat(3)));
  }
  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect(net.take()).toEqual([]);
});

test('a failed search', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: `${MARKER.word}-query.fa`, text: UNREADABLE }]);
  await openFiles(page, 'subject', SUBJECTS);
  await jobTitle(page);
  await options(page);
  await submit(page);
  await waitStatus(page, 1, 'failed');
  expect(await runMessage(page, 1)).toContain('Run 1 failed: ');
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
  await expect(page.getByTestId('results-run-options')).toContainText(`-perc_identity ${MARKER.number}`);
  expect(net.take()).toEqual([]);
});

test('a failed search that keeps its outputs and the file of -logfile', async ({ page, net }) => {
  test.skip(!BUILD_HAS_ENGINE, 'only the engine takes -logfile and writes its file (engine build)');
  await openSearch(page);
  await program(page, 'tblastx');
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', [{ name: `${MARKER.word}-subject.fa`, text: record('empty', '') }]);
  await jobTitle(page);
  await openParameters(page);
  await page.getByTestId('param-extra').fill(`-logfile ${MARKER.word}.log`);
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'failed');
  expect(await runMessage(page, 1)).toContain(`${MARKER.word}.log`);
  await expect(page.getByTestId('results-failed-outputs').getByTestId('result-command')).toContainText(MARKER.word);
  await downloaded(page, page.getByTestId('export-output'));
  await downloaded(page, page.getByTestId('run-file-download-0'));
  expect(net.take()).toEqual([]);
});

test('input and options that are refused', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', [{ name: `${MARKER.word}-subject.fa`, text: UNREADABLE }]);
  await expect(page.getByTestId('subject-source-0-check')).toHaveAttribute('data-check', 'refused');
  await jobTitle(page);
  await submit(page);
  await expect(page.getByTestId('search-message')).toContainText(`${MARKER.word}-subject.fa`);
  expect(net.take()).toEqual([]);

  await page.getByTestId('subject-source-0-remove').click();
  await openFiles(page, 'subject', SUBJECTS);
  await openParameters(page);
  const refusal = page.getByTestId('argv-validation');
  await page.getByTestId('param-extra').fill(`-${MARKER.word} ${MARKER.number}`);
  await expect(refusal).toHaveAttribute('data-state', 'invalid');
  await expect(refusal).toContainText(MARKER.word);
  await submit(page);
  await expect(page.getByTestId('search-message')).toBeVisible();
  if (BUILD_HAS_ENGINE) {
    // NCBI's -remote sends the search to NCBI's servers. Only the engine knows that LOSAT refuses it.
    await page.getByTestId('param-extra').fill('-remote');
    await expect(refusal).toHaveAttribute('data-state', 'invalid');
    await expect(refusal).toContainText('-remote');
    await submit(page);
    await expect(page.getByTestId('search-message')).toBeVisible();
    // Only the engine reads an option's value.
    await page.getByTestId('param-extra').fill('');
    await expect(refusal).toHaveAttribute('data-state', 'ok');
    await page.getByTestId('param-perc_identity').fill(MARKER.word);
    await expect(refusal).toHaveAttribute('data-state', 'invalid');
    await submit(page);
    await expect(page.getByTestId('search-message')).toBeVisible();
  }
  // No run was made.
  await expect(page.getByTestId('run-1-option')).toHaveCount(0);
  expect(net.take()).toEqual([]);
});

test('a reload after a search, with the question whether to leave accepted', async ({ page, net }) => {
  const asked: string[] = [];
  page.on('dialog', (dialog) => {
    asked.push(dialog.type());
    void dialog.accept();
  });
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', SUBJECTS);
  await jobTitle(page);
  await options(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
  await reload(page);
  expect(asked).toEqual(['beforeunload']);
  await described(page);
  await expect(page.getByTestId('query-input')).toHaveValue('');
  await expect(page.getByTestId('run-1-option')).toHaveCount(0);
  expect(net.take()).toEqual([]);
});
