// A large FASTA input of many records with long deflines is read, checked by the engine and accepted, and its card shows
// how much of it has been read while it is read (line WUX, 2026-12-01). NCBI's pdbaa (100.9 MB, 156,894 records, deflines up
// to 168,784 characters with ^A between the titles) as BLASTX's subject stayed on "Reading the records…" with no change for
// 11-19 s, long enough to look stuck. The input here has the same shape at the size of a CI run: 30,000 protein records whose
// deflines run to 600 characters, one of them of more than 150,000 characters with ^A separators, and 7 nucleotide records
// among them, which the card counts as records that look like nucleotide sequences. Its 13.5 MiB take two of the Data worker's
// 8 MiB ranges, so the card shows two shares read before the records. The same input as a .gz shows the share of the .gz from its
// first MiB on (line WPUB, 2026-12-21): before, the card showed none until the whole file was inflated.
// An input of more text than one may hold (MAX_FASTA_BYTES) is refused with what to do.
import { closeSync, ftruncateSync, mkdirSync, openSync, rmSync, writeSync } from 'node:fs';
import { join } from 'node:path';
import { gzipSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { MAX_FASTA_BYTES } from '../../src/domain/dataset';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { forget, listen, told } from './support/live';
import { test } from './support/test';
import { openSearch, program, settled } from './support/search';

test.setTimeout(120_000);

const RECORDS = 30_000;
/** The records whose letters are nucleotides, among the protein records. */
const NUCLEOTIDE_RECORDS = new Set([5, 4_000, 9_999, 15_000, 21_212, 27_000, 29_999]);
/** The record with the long defline. */
const LONG = 1_234;
const PROTEIN = 'ACDEFGHIKLMNPQRSTVWY';

/** Pseudo-random letters of `alphabet` (a linear congruential generator): the same letters in every run. */
function letters(alphabet: string, seed: number, length: number): string {
  let state = seed;
  let out = '';
  for (let i = 0; i < length; i++) {
    state = (state * 1_103_515_245 + 12_345) % 2_147_483_648;
    out += alphabet[(state >>> 16) % alphabet.length]!;
  }
  return out;
}

/** A defline of pdbaa's form: titles joined by ^A, more than 150,000 characters. */
function longDefline(): string {
  const titles: string[] = [];
  let length = 0;
  for (let i = 0; length < 150_000; i++) {
    const title = `pdb|${(46_656 + i).toString(36).toUpperCase()}|A Chain A, Hemoglobin subunit ${i}`;
    titles.push(title);
    length += title.length + 1;
  }
  return titles.join('\x01');
}

function largeFasta(): Buffer {
  const lines: string[] = [];
  for (let i = 0; i < RECORDS; i++) {
    const defline = i === LONG ? longDefline() : `pdb|R${i}|A Chain A, protein ${i} ${letters('abcdefghij ', i, 20 + ((i * 37) % 580))}`;
    const sequence = NUCLEOTIDE_RECORDS.has(i) ? letters('ACGT', i, 120) : letters(PROTEIN, i, 60 + (i % 120));
    lines.push(`>${defline}\n${sequence}\n`);
  }
  return Buffer.from(lines.join(''));
}

/** Collects each text that the "Reading the records…" line of the first subject shows, as the page draws it. */
async function watchReading(page: Page): Promise<void> {
  await page.evaluate(() => {
    const shown: string[] = [];
    (window as unknown as { readingTexts: string[] }).readingTexts = shown;
    new MutationObserver(() => {
      const text = document.querySelector('[data-testid="subject-source-0-reading"]')?.textContent?.trim();
      if (text !== undefined && shown.at(-1) !== text) shown.push(text);
    }).observe(document.body, { subtree: true, childList: true, characterData: true });
  });
}

/** The shares that the line showed since `watchReading`, in percent. */
async function sharesShown(page: Page): Promise<{ readonly shares: readonly number[]; readonly texts: string }> {
  const texts = await page.evaluate(() => (window as unknown as { readingTexts: string[] }).readingTexts);
  const shares = texts.flatMap((text) => {
    const share = /^Reading the records… (\d+)%$/.exec(text);
    return share === null ? [] : [Number(share[1])];
  });
  return { shares, texts: texts.join(' | ') };
}

/** The shares of a file of `size` bytes read in ranges of `range`, each rounded down and at most 99 until the records are on the page. */
function sharesOf(size: number, range: number): readonly number[] {
  const shares: number[] = [];
  for (let end = range; end < size + range; end += range) {
    const share = Math.min(99, Math.floor((Math.min(end, size) * 100) / size));
    if (shares.at(-1) !== share) shares.push(share);
  }
  return shares;
}

const MIB = 1024 * 1024;

/** The input as the user has it, and the size of the ranges in which it is read. */
const FORMS = [
  { form: 'plain', name: 'pdb-like.fa', range: 8 * MIB, bytes: (fasta: Buffer) => fasta },
  { form: '.gz', name: 'pdb-like.fa.gz', range: MIB, bytes: (fasta: Buffer) => gzipSync(fasta) },
];

for (const { form, name, range, bytes } of FORMS) {
  test(`a FASTA input of many records with long deflines (${form}) is read, shows how much has been read, and is accepted`, async ({ page }) => {
    test.skip(form !== 'plain' && !BUILD_HAS_ENGINE, 'the FakeEngine inflates no file: the engine build runs this test');
    const file = bytes(largeFasta());
    expect(file.length).toBeGreaterThan(range);
    await openSearch(page);
    await program(page, 'blastx');
    await watchReading(page);
    await page.getByTestId('subject-files').setInputFiles({ name, mimeType: 'application/octet-stream', buffer: file });
    await settled(page, 'subject');
    const card = page.getByTestId('subject-source-0');
    await expect(card).toHaveAttribute('data-status', 'ready');
    await expect(page.getByTestId('subject-source-0-summary')).toContainText('30,000 records');
    await expect(page.getByTestId('subject-source-0-check')).toContainText('Accepted by the BLASTX engine: 30,000 records');
    await expect(page.getByTestId('subject-source-0-kind-warning')).toContainText('7 records look like nucleotide sequences');
    await expect(page.getByTestId('subject-source-0-reading')).toHaveCount(0);
    const { shares, texts } = await sharesShown(page);
    expect(shares, texts).toEqual(sharesOf(file.length, range));
  });
}

test('two inputs that the check reads in more than one piece, given together, are both accepted, and a query given with them too', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine checks no text of this size in time: the engine build runs this test');
  // The check reads 64 MiB at once (data-service.ts CHECK_PIECE_BYTES): each file holds a little more, in 65 records of 1 MiB.
  const directory = test.info().outputPath();
  mkdirSync(directory, { recursive: true });
  const paths = ['one.fna', 'two.fna'].map((name) => join(directory, name));
  try {
    for (const [i, path] of paths.entries()) {
      const line = `${letters('ACGT', i + 1, 1023)}\n`;
      const file = openSync(path, 'w');
      for (let record = 0; record < 65; record++) writeSync(file, `>f${i}r${record}\n${line.repeat(1024)}`);
      closeSync(file);
    }
    await openSearch(page);
    await program(page, 'blastn');
    await page.getByTestId('subject-files').setInputFiles(paths);
    await page.getByTestId('query-files').setInputFiles({ name: 'q.fna', mimeType: 'text/plain', buffer: Buffer.from('>q\nACGTACGTTGCAACGTAGCTAGCT\n') });
    await settled(page, 'query');
    for (const i of [0, 1]) {
      await settled(page, 'subject', i);
      await expect(page.getByTestId(`subject-source-${i}`)).toHaveAttribute('data-status', 'ready');
      await expect(page.getByTestId(`subject-source-${i}-check`)).toContainText('Accepted by the BLASTN engine: 65 records');
    }
    await expect(page.getByTestId('query-source-0-check')).toContainText('Accepted by the BLASTN engine: 1 record');
  } finally {
    for (const path of paths) rmSync(path, { force: true });
  }
});

test('an input of more FASTA text than the browser can search says so and what to do', async ({ page }) => {
  // One byte over the limit, all but the first record a hole of the file: refused by its size, before any byte is read.
  const directory = test.info().outputPath();
  mkdirSync(directory, { recursive: true });
  const path = join(directory, 'genome.fna');
  const file = openSync(path, 'w');
  writeSync(file, '>chr1\nACGT\n');
  ftruncateSync(file, MAX_FASTA_BYTES + 1);
  closeSync(file);
  const holds = 'This input holds more than 2.1 GB of text, the most that the browser can search as FASTA.';
  const makeIn = 'Make it in Tools > makeblastdb, then choose Use as Database (-db).';
  try {
    await listen(page);
    await openSearch(page);
    await program(page, 'tblastn');
    await page.getByTestId('subject-files').setInputFiles(path);
    await settled(page, 'subject');
    await expect(page.getByTestId('subject-source-0-error')).toHaveText(`${holds} Make a BLAST database of it to search it.`);
    await expect.poll(() => told(page)).toContain(`genome.fna: ${holds} Make a BLAST database of it to search it.`);
    await forget(page);
    await expect(page.getByTestId('subject-source-0-make-db-button')).toBeEnabled();
    for (const width of [1280, 390]) {
      await page.setViewportSize({ width, height: 844 });
      expect(await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth), `overflow at ${width}px`).toBe(false);
      expect(await axeViolations(page, ['main']), `axe violations at ${width}px`).toEqual([]);
    }
    // Several inputs make no one database while one of them cannot be read: the card says where to make it.
    await page.getByTestId('subject-files').setInputFiles({ name: 'more.fna', mimeType: 'text/plain', buffer: Buffer.from('>s2\nACGTACGTACGT\n') });
    await settled(page, 'subject', 1);
    await expect(page.getByTestId('subject-source-0-make-db-button')).toHaveCount(0);
    await expect(page.getByTestId('subject-source-0-large-hint')).toHaveText(makeIn);
    await expect.poll(() => told(page)).toContain(`genome.fna: ${holds} Make a BLAST database of it to search it. ${makeIn}`);

    await program(page, 'blastn');
    await page.getByTestId('query-files').setInputFiles(path);
    await settled(page, 'query');
    await expect(page.getByTestId('query-source-0-error')).toHaveText(`${holds} Split it into smaller files.`);
    await expect(page.getByTestId('query-source-0-make-db-button')).toHaveCount(0);
  } finally {
    rmSync(path, { force: true });
  }
});
