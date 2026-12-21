// V-PRIV, the tools (the head of privacy.spec.ts): the masking tools, makeblastdb and a search of its database, WindowMasker
// and its counts, an archive formatted again, PSI-BLAST's PSSM files, the help that a run prints, and a tool run that fails.
// The markers are in all that the user gives, and every file that the page offers is saved.
import { expect } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { downloaded, jobTitle, MARKER, markedFile, NUCLEOTIDES, PROTEINS, runTool, saveAll, test } from './support/privacy';
import {
  checked,
  chooseRun,
  described,
  openParameters,
  openSearch,
  openToolFasta,
  openToolTab,
  paste,
  pickRun,
  program,
  submit,
  waitStatus,
} from './support/search';

// The engine is slower in Firefox and WebKit than in Chromium.
test.setTimeout(180_000);

test('the masking tools, makeblastdb, and a search of its database', async ({ page, net }) => {
  await openSearch(page);
  const tool = async (name: 'dustmasker' | 'segmasker' | 'convert2blastmask'): Promise<void> => {
    await openToolTab(page, 'masking');
    await page.getByTestId(`ms-tool-${name}`).check();
    await expect(page.getByTestId('ms-panel')).toHaveAttribute('data-tool', name);
    await described(page, 'ms-panel', 'ready');
  };
  await tool('dustmasker');
  await openToolFasta(page, 'ms', markedFile('fna', NUCLEOTIDES));
  await page.getByTestId('ms-out').fill(`${MARKER.word}.interval`);
  await runTool(page, 'ms-panel', 1);
  await saveAll(page);
  await tool('segmasker');
  await page.getByTestId('ms-fasta-remove-0').click();
  await openToolFasta(page, 'ms', markedFile('faa', PROTEINS));
  await runTool(page, 'ms-panel', 2);
  await saveAll(page);
  await tool('convert2blastmask');
  await page.getByTestId('ms-fasta-remove-0').click();
  await openToolFasta(page, 'ms', markedFile('fna', NUCLEOTIDES));
  await page.getByTestId('ms-param-masking_algorithm').fill(MARKER.word);
  await page.getByTestId('ms-param-masking_options').fill(MARKER.number);
  await page.getByTestId('ms-options-toggle').click();
  await page.getByTestId('ms-param-parse_seqids').check();
  await page.getByTestId('ms-out').fill(`${MARKER.word}.asnt`);
  await runTool(page, 'ms-panel', 3);
  await saveAll(page);
  expect(net.take()).toEqual([]);

  await page.getByTestId('tool-tab-file-0').click();
  await page.getByTestId('tool-use-as-mask-data').click();
  await expect(page.getByTestId('mk-param-mask_data')).toHaveValue(`${MARKER.word}.asnt`);
  await page.getByTestId('mk-fasta-input').fill(NUCLEOTIDES);
  await page.getByTestId('mk-param-dbtype-nucl').check();
  await page.getByTestId('mk-param-parse_seqids').check();
  await page.getByTestId('mk-param-title').fill(`${MARKER.word} title`);
  await page.getByTestId('mk-param-out').fill(`${MARKER.word}/${MARKER.word}`);
  await runTool(page, 'mk-panel', 4);
  // The files of a database, and their archive.
  expect((await saveAll(page)).length).toBeGreaterThan(3);
  expect(net.take()).toEqual([]);

  await page.getByTestId('tool-use-as-database').click();
  await expect(page.getByTestId('subject-db-selected')).toContainText(MARKER.word, { timeout: 60_000 });
  await paste(page, 'query', NUCLEOTIDES);
  await jobTitle(page);
  await submit(page);
  await waitStatus(page, 5, 'completed');
  await chooseRun(page, 5);
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
  // The fake engine names a database's sequences itself.
  await expect(page.getByTestId('subject-table')).toContainText(BUILD_HAS_ENGINE ? MARKER.word : 'db_seq_1');
  expect(net.take()).toEqual([]);
});

test('WindowMasker: counts made, converted, saved for a taxonomy ID and used', async ({ page, net }) => {
  await openSearch(page);
  const stage = async (name: 'mk_counts' | 'convert' | 'mask'): Promise<void> => {
    await openToolTab(page, 'windowmasker');
    await described(page, 'wm-panel', 'ready');
    await page.getByTestId(`wm-stage-${name}`).check();
  };
  await stage('mk_counts');
  await openToolFasta(page, 'wm', markedFile('fna', NUCLEOTIDES));
  await page.getByTestId('wm-out').fill(`${MARKER.word}.counts`);
  await runTool(page, 'wm-panel', 1);
  await saveAll(page);
  await page.getByTestId('tool-tab-file-0').click();
  const counts = await downloaded(page, page.getByTestId('tool-output-download'));

  // The file that came from the page, opened again under a marked name.
  await stage('convert');
  await page.getByTestId('wm-convert-file').setInputFiles(markedFile('ascii', counts));
  await page.getByTestId('wm-out').fill(`${MARKER.word}.converted`);
  await runTool(page, 'wm-panel', 2);
  await saveAll(page);
  await stage('mask');
  await page.getByTestId('wm-ustat-file').setInputFiles(markedFile('ascii', counts));
  await page.getByTestId('wm-out').fill(`${MARKER.word}.interval`);
  await runTool(page, 'wm-panel', 3);
  expect((await saveAll(page)).join('')).toContain(MARKER.word);
  expect(net.take()).toEqual([]);

  // The counts of run 1, saved for a taxonomy ID: nothing is asked of NCBI's site, neither then nor by the search.
  await pickRun(page, 1);
  await page.getByTestId('tool-tab-file-0').click();
  await page.getByTestId('tool-save-taxid-input').fill('562');
  await page.getByTestId('tool-save-taxid-button').click();
  await expect(page.getByTestId('tool-save-status')).toContainText('taxonomy ID 562');
  await page.getByTestId('tool-use-in-blastn').click();
  await expect(page.getByTestId('param-window_masker_db-taxid')).toHaveValue('562');
  await expect(page.getByTestId('counts-note')).toContainText(/^Made in this (?:browser|tab)/);
  await paste(page, 'query', NUCLEOTIDES);
  await paste(page, 'subject', NUCLEOTIDES);
  await submit(page);
  await waitStatus(page, 4, 'completed');
  expect(net.take()).toEqual([]);
});

test('an archive formatted again, from a run, a file and a pasted text', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', NUCLEOTIDES);
  await paste(page, 'subject', NUCLEOTIDES);
  await jobTitle(page);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-outfmt 11');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await expect(page.getByTestId('output-format')).toHaveValue('own');
  const archive = await downloaded(page, page.getByTestId('export-output'));
  await page.getByTestId('format-archive-action').click();
  await expect(page.getByTestId('bf-source-session')).toBeChecked();
  const format = async (run: number): Promise<void> => {
    await page.getByTestId('bf-outfmt-select').selectOption('other');
    await page.getByTestId('bf-outfmt-custom').fill(`7 qacc sacc ${MARKER.word}`);
    await page.getByTestId('bf-out').fill(`${MARKER.word}.txt`);
    await runTool(page, 'bf-panel', run);
    await saveAll(page);
  };
  await format(2);
  await openToolTab(page, 'blast-formatter');
  await page.getByTestId('bf-source-file').check();
  await page.getByTestId('bf-archive-file-input').setInputFiles(markedFile('asn', archive));
  await expect(page.getByTestId('bf-archive-chosen')).toContainText(MARKER.word);
  await format(3);
  await openToolTab(page, 'blast-formatter');
  await page.getByTestId('bf-source-paste').check();
  await page.getByTestId('bf-archive-paste').fill(archive);
  await format(4);
  expect(net.take()).toEqual([]);

  // -rid names the results of a search on NCBI's servers: LOSAT refuses it.
  await openToolTab(page, 'blast-formatter');
  await page.getByTestId('bf-archive-paste').fill('');
  await page.getByTestId('bf-options-toggle').click();
  await page.getByTestId('bf-param-extra').fill(`-rid ${MARKER.word}`);
  await checked(page, 'bf-panel', 'invalid');
  await page.getByTestId('bf-run-losat').click();
  await expect(page.getByTestId('bf-message')).toBeVisible();
  await expect(page.getByTestId('run-5-option')).toHaveCount(0);
  expect(net.take()).toEqual([]);
});

test('PSI-BLAST: an alignment as the query, the PSSM files, and a search with a PSSM', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'psiblast');
  await page.getByTestId('query-source-msa').check();
  await page.getByTestId('query-file-input').setInputFiles(markedFile('aln', PROTEINS));
  await expect(page.getByTestId('query-file-name')).toContainText(MARKER.word);
  await paste(page, 'subject', PROTEINS);
  await jobTitle(page);
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill('2');
  await page.getByTestId('param-out_pssm').fill(`${MARKER.word}.asn`);
  await page.getByTestId('param-out_ascii_pssm').fill(`${MARKER.word}.ascii`);
  await page.getByTestId('param-save_pssm_after_last_round').check();
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-query-file')).toContainText(MARKER.word);
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('format-run-files').click();
  const pssm = await downloaded(page, page.getByTestId('run-file-download-0'));
  await downloaded(page, page.getByTestId('run-file-download-1'));

  await page.getByTestId('tab-search').click();
  await page.getByTestId('query-source-pssm').check();
  await page.getByTestId('query-file-input').setInputFiles(markedFile('pssm', pssm));
  await expect(page.getByTestId('query-file-name')).toContainText(`${MARKER.word}.pssm`);
  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect(net.take()).toEqual([]);
});

test('a help or a version that a run prints', async ({ page, net }) => {
  test.skip(!BUILD_HAS_ENGINE, 'only the engine prints a help or a version (engine build)');
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', NUCLEOTIDES);
  await paste(page, 'subject', NUCLEOTIDES);
  await jobTitle(page);
  await openParameters(page);
  for (const [index, word] of ['-help', '-version'].entries()) {
    const run = index + 1;
    if (run > 1) await page.getByTestId('tab-search').click();
    await page.getByTestId('param-extra').fill(word);
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
    await chooseRun(page, run);
    await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
    await page.getByTestId('results-view-outputs').click();
    await downloaded(page, page.getByTestId('export-printed'));
    await page.getByTestId('results-download-all').click();
    await downloaded(page, page.getByTestId('results-download-printed'));
  }
  expect(net.take()).toEqual([]);
});

test('a tool run that fails', async ({ page, net }) => {
  test.skip(!BUILD_HAS_ENGINE, 'only the engine reads the file (engine build)');
  await openSearch(page);
  await openToolTab(page, 'makeblastdb');
  await described(page, 'mk-panel', 'ready');
  // The three bytes of a byte order mark make the reader take the defline as residues.
  await page.getByTestId('mk-input-files').setInputFiles(markedFile('fna', `\u00EF\u00BB\u00BF>${MARKER.word}_0123456789\n${NUCLEOTIDES}`));
  await page.getByTestId('mk-param-dbtype-nucl').check();
  await page.getByTestId('mk-param-out').fill(MARKER.word);
  await runTool(page, 'mk-panel', 1, 'failed');
  await expect(page.getByTestId('tool-exit-status')).toBeVisible();
  await saveAll(page);
  expect(net.take()).toEqual([]);
});
