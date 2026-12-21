// V-PRIV, the fetches (the head of privacy.spec.ts): an accession, an Example and the counts of a taxonomy ID. The page
// holds the markers when the user asks for each, and the requests that leave the site are exactly those named here, in
// their order: the accession, the ID or the file, and nothing else of the page. Stand-ins answer them.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { gzipSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { EXAMPLE_SETS, type DownloadExample } from '../../src/domain/examples';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { reload } from './support/navigate';
import { downloaded, MARKER, nucleotides, record, test } from './support/privacy';
import { chooseRun, openFiles, openParameters, openSearch, paste, program, settled, submit, waitStatus } from './support/search';

// The engine is slower in Firefox and WebKit than in Chromium.
test.setTimeout(180_000);

const NUCLEOTIDES = record('n1', nucleotides(0));
const PROTEINS = record('p1', MARKER.protein.repeat(3));

const NCBI = (database: 'nuccore' | 'protein', accession: string): string =>
  `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=${database}&id=${accession}&rettype=fasta&retmode=text`;
const ENA = (accession: string): string => `https://www.ebi.ac.uk/ena/browser/api/fasta/${accession}`;
const UNIPROT = (accession: string): string => `https://rest.uniprot.org/uniprotkb/${accession}.fasta`;
const CNCB = (accession: string): string => `https://ngdc.cncb.ac.cn/genbase/api/file/fasta?acc=${accession}`;
/** The public record that "Fastest" asks the three sites for. */
const PROBE = 'MH011443.1';

const fastaOf = (accession: string, residues: string) => ({ headers: { 'Content-Type': 'text/plain' }, body: `>${accession} a public record\n${residues}\n` });
const RESIDUES = nucleotides(0).slice(0, 200);

/** Gives the page the markers: the job title, options, and a subject file. */
async function give(page: Page, subject: string): Promise<void> {
  await page.getByTestId('job-title').fill(`${MARKER.word} job`);
  await openFiles(page, 'subject', [{ name: `${MARKER.word}.fa`, text: subject }]);
  await openParameters(page);
  await page.getByTestId('param-evalue').fill(MARKER.number);
}

test('accessions: Fastest, each site by hand, and a group of them per site', async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await give(page, NUCLEOTIDES);
  const fetched = async (accession: string): Promise<void> => {
    await page.getByTestId('query-fetch').click();
    await expect(page.getByTestId('query-input')).toHaveValue(new RegExp(`^>${accession} a public record\n`));
    await settled(page, 'query');
  };

  // A text that is no accession has no Fetch.
  const box = page.getByTestId('query-input');
  await box.fill(MARKER.word);
  await expect(page.getByTestId('query-fetch-row')).toHaveCount(0);
  await box.fill(`AB000001.1\n${NUCLEOTIDES}`);
  await expect(page.getByTestId('query-fetch-row')).toHaveCount(0);

  // Fastest: the three sites are asked for a public record, and the one that has it gets the accession.
  net.standIn(NCBI('nuccore', PROBE), { status: 500, body: '' });
  net.standIn(CNCB(PROBE), { status: 500, body: '' });
  net.standIn(ENA(PROBE), fastaOf(PROBE, RESIDUES));
  net.standIn(ENA('AB000001.1'), fastaOf('AB000001.1', RESIDUES));
  await box.fill('AB000001.1');
  await expect(page.getByTestId('query-fetch-source')).toHaveValue('fastest');
  expect(net.away).toEqual([]);
  await fetched('AB000001.1');
  expect(net.away.slice(0, 3).sort()).toEqual([NCBI('nuccore', PROBE), CNCB(PROBE), ENA(PROBE)].sort());
  expect(net.away.slice(3)).toEqual([ENA('AB000001.1')]);

  net.away.length = 0;
  for (const [source, url] of [['ncbi', NCBI('nuccore', 'NR_074540.1')], ['cncb', CNCB('NR_074540.1')]] as const) {
    net.standIn(url, fastaOf('NR_074540.1', RESIDUES));
    await box.fill('NR_074540.1');
    await page.getByTestId('query-fetch-source').selectOption(source);
    await fetched('NR_074540.1');
  }
  expect(net.away).toEqual([NCBI('nuccore', 'NR_074540.1'), CNCB('NR_074540.1')]);
  // The search that reads the record sends nothing.
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
  expect(net.take()).toEqual([]);

  // Proteins: a box that no one site serves has a Fetch per group. An accession that the site does not have changes nothing.
  net.away.length = 0;
  await page.getByTestId('tab-search').click();
  await program(page, 'blastp');
  await box.fill('C_AA004835.1\nP12345\nP99999');
  net.standIn(CNCB('C_AA004835.1'), fastaOf('C_AA004835.1', MARKER.protein));
  net.standIn(UNIPROT('P12345'), fastaOf('P12345', 'MALLHSARVLSGVASAFHPG'));
  net.standIn(UNIPROT('P99999'), { status: 404, body: '' });
  await page.getByTestId('query-fetch-group-1-source').selectOption('ebi');
  await page.getByTestId('query-fetch-group-1-button').click();
  await expect(page.getByTestId('query-fetch-error')).toContainText('P99999');
  await page.getByTestId('query-fetch-group-0-button').click();
  await expect(page.getByTestId('query-fetch-group-0-button')).toBeDisabled();
  expect(net.away).toEqual([UNIPROT('P12345'), UNIPROT('P99999'), CNCB('C_AA004835.1')]);
  expect(net.take()).toEqual([]);
});

test('Examples: each set, its copy saved, loaded again and deleted', async ({ page, net }) => {
  // Where the browser has a folder picker, which a test cannot drive, it picks a folder of the page's own storage.
  await page.addInitScript(() => {
    const target = window as { showDirectoryPicker?: unknown };
    if (typeof target.showDirectoryPicker === 'function') {
      target.showDirectoryPicker = async () => (await navigator.storage.getDirectory()).getDirectoryHandle('picked', { create: true });
    }
  });
  // The small examples are part of the site: the page reads them from a file of the build, which the allow-list names by the
  // build's own list of files (`net.take()` fails any other path), and no request leaves the site.
  const siteRequests: string[] = [];
  page.on('request', (request) => {
    const url = new URL(request.url());
    if (url.origin === new URL(page.url()).origin) siteRequests.push(url.pathname);
  });
  await openSearch(page);
  const keeps = (await page.getByTestId('storage-status').getAttribute('data-backend')) === 'opfs';
  const downloads = EXAMPLE_SETS.filter((set): set is DownloadExample => set.kind === 'download');
  for (const set of EXAMPLE_SETS) {
    const mode = set.programs[0]!;
    const residues = mode === 'blastp' ? 'MALLHSARVLSGVASAFHPG' : RESIDUES;
    const text = Buffer.from(`>public ${set.id}\n${residues}\n`);
    const query = mode === 'tblastn' || mode === 'blastp' ? PROTEINS : NUCLEOTIDES;
    // A build without the engine cannot decode gzip: it gets the file decoded.
    if (set.kind === 'download') net.standIn(set.url, { body: BUILD_HAS_ENGINE ? gzipSync(text) : text });
    await program(page, mode);
    await paste(page, 'query', query);
    // The page holds a subject file of the user and an option with text, which the Example replaces or leaves: neither goes away.
    await give(page, mode === 'blastp' ? PROTEINS : NUCLEOTIDES);
    const button = page.getByTestId(`example-${set.id}`);
    const before = net.away.length;
    await button.click();
    await expect(page.getByTestId('subject-source-0')).toContainText(set.fileName, { timeout: 60_000 });
    await settled(page, 'subject');
    if (set.kind === 'bundled') {
      // The small example sends nothing away, with the markers in the title, and in the query that the page holds again.
      await paste(page, 'query', query);
      expect(net.away.slice(before)).toEqual([]);
      continue;
    }
    expect(net.away.slice(before)).toEqual([set.url]);
    if (!keeps) continue;
    const save = page.getByTestId(`example-${set.id}-save`);
    if ((await save.textContent())?.trim() === 'Download') expect(await downloaded(page, save)).toBe(text.toString());
    else {
      await save.click();
      await expect(page.getByTestId('example-note')).toHaveText(`Saved ${set.fileName} in picked.`, { timeout: 60_000 });
    }
  }
  expect(net.away).toHaveLength(downloads.length);
  // The page did read the small examples' file; `net.take()` below fails any request away from the build's own paths.
  const read = siteRequests.filter((path) => /small-examples/.test(path));
  expect(read.length, 'the page read the small examples from the site').toBeGreaterThan(0);
  if (keeps) {
    const [set] = downloads;
    await reload(page);
    await paste(page, 'query', NUCLEOTIDES);
    await page.getByTestId(`example-${set!.id}`).click();
    await expect(page.getByTestId('subject-source-0')).toContainText(set!.fileName, { timeout: 60_000 });
    await page.getByTestId(`example-${set!.id}-delete`).click();
    await expect(page.getByTestId(`example-${set!.id}-delete`)).toHaveCount(0, { timeout: 60_000 });
    expect(net.away).toHaveLength(downloads.length);
  }
  expect(net.take()).toEqual([]);
});

const TAXID = 562;
const COUNTS_URL = `https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/${TAXID}/wmasker.obinary`;
const COUNTS = readFileSync(join(REPOSITORY, 'LOSAT/tests/winmask/counts/mg1655_u9.obinary'));

test('the WindowMasker counts of a taxonomy ID: a download that stops, the rest of it, and a search', async ({ page, net }) => {
  /** The answer that has the file from its byte `from`, and ends before the byte `to`. */
  const part = (from: number, to: number) => ({
    ...(from === 0 ? {} : { status: 206, asks: { range: `bytes=${from}-` } }),
    headers: {
      'Access-Control-Expose-Headers': 'Content-Range, Content-Length, Last-Modified',
      'Content-Type': 'application/octet-stream',
      'Content-Length': String(COUNTS.length - from),
      'Last-Modified': 'Thu, 01 Oct 2026 08:00:00 GMT',
      ...(from === 0 ? {} : { 'Content-Range': `bytes ${from}-${COUNTS.length - 1}/${COUNTS.length}` }),
    },
    body: COUNTS.subarray(from, to),
  });
  await openSearch(page);
  const keeps = (await page.getByTestId('storage-status').getAttribute('data-backend')) === 'opfs';
  await program(page, 'blastn');
  await paste(page, 'query', NUCLEOTIDES);
  await give(page, NUCLEOTIDES);
  await page.getByTestId('param-window_masker_db').check();
  await page.getByTestId('param-window_masker_db-taxid').fill(String(TAXID));
  const download = page.getByTestId('counts-download');
  await expect(download).toBeVisible();
  expect(net.away).toEqual([]);

  net.standIn(COUNTS_URL, part(0, 200_000));
  await download.click();
  if (keeps) {
    // What came is kept, and Continue asks for the rest: how much of a public file the browser has is all that it says.
    const rest = page.getByTestId('counts-continue');
    await expect(rest).toBeVisible({ timeout: 60_000 });
    net.standIn(COUNTS_URL, part(200_000, COUNTS.length));
    await rest.click();
  } else {
    await expect(page.getByTestId('counts-error')).toBeVisible({ timeout: 60_000 });
    net.standIn(COUNTS_URL, part(0, COUNTS.length));
    await download.click();
  }
  await expect(page.getByTestId('counts-delete')).toBeVisible({ timeout: 60_000 });
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expect(page.getByTestId('results-run-options')).toContainText(`-window_masker_taxid ${TAXID}`);
  expect(net.away).toEqual([COUNTS_URL, COUNTS_URL]);
  expect(net.take()).toEqual([]);
});
