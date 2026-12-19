// A large FASTA input of many records with long deflines is read, checked by the engine and accepted, and its card shows
// how much of it has been read while it is read (line WUX, 2026-12-01). NCBI's pdbaa (100.9 MB, 156,894 records, deflines up
// to 168,784 characters with ^A between the titles) as BLASTX's subject stayed on "Reading the records…" with no change for
// 11-19 s, long enough to look stuck. The input here has the same shape at the size of a CI run: 30,000 protein records whose
// deflines run to 600 characters, one of them of more than 150,000 characters with ^A separators, and 7 nucleotide records
// among them, which the card counts as records that look like nucleotide sequences. Its 13.5 MiB take two of the Data worker's
// 8 MiB ranges, so the card shows two shares read before the records.
import { expect } from '@playwright/test';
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

test('a FASTA input of many records with long deflines is read, shows how much has been read, and is accepted', async ({ page }) => {
  const fasta = largeFasta();
  expect(fasta.length).toBeGreaterThan(8 * 1024 * 1024);
  await openSearch(page);
  await program(page, 'blastx');
  // Each text that the card's "Reading the records…" line shows, as the page draws it.
  await page.evaluate(() => {
    const shown: string[] = [];
    (window as unknown as { readingTexts: string[] }).readingTexts = shown;
    new MutationObserver(() => {
      const text = document.querySelector('[data-testid="subject-source-0-reading"]')?.textContent?.trim();
      if (text !== undefined && shown.at(-1) !== text) shown.push(text);
    }).observe(document.body, { subtree: true, childList: true, characterData: true });
  });
  await page.getByTestId('subject-files').setInputFiles({ name: 'pdb-like.fa', mimeType: 'text/plain', buffer: fasta });
  await settled(page, 'subject');
  const card = page.getByTestId('subject-source-0');
  await expect(card).toHaveAttribute('data-status', 'ready');
  await expect(page.getByTestId('subject-source-0-summary')).toContainText('30,000 records');
  await expect(page.getByTestId('subject-source-0-check')).toContainText('Accepted by the BLASTX engine: 30,000 records');
  await expect(page.getByTestId('subject-source-0-kind-warning')).toContainText('7 records look like nucleotide sequences');
  await expect(page.getByTestId('subject-source-0-reading')).toHaveCount(0);
  const texts = await page.evaluate(() => (window as unknown as { readingTexts: string[] }).readingTexts);
  const shares = texts.flatMap((text) => {
    const share = /^Reading the records… (\d+)%$/.exec(text);
    return share === null ? [] : [Number(share[1])];
  });
  // The share of each 8 MiB range, rounded down; at most 99 until the records are on the page.
  expect(shares, texts.join(' | ')).toEqual([Math.floor((8 * 1024 * 1024 * 100) / fasta.length), 99]);
});
