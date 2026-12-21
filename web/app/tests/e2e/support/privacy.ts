// The `test` of V-PRIV's spec files (the head of privacy.spec.ts names them): every request of the test's context goes
// into `net` (network-log.ts). A test reads what is wrong with them with `net.take()`; what it has not read when it ends,
// and what comes until its context has closed, fails it.
import { readFileSync } from 'node:fs';
import { expect, type Locator, type Page } from '@playwright/test';
import { Markers, NetworkLog } from './network-log';
import { fasta } from './search';
import { test as base } from './test';

/** The strings that the tests plant in all that a user can give the app, and that no request may hold in any form. */
export const MARKER = {
  /** For titles, IDs, file names, options and invalid input. */
  word: 'zqxjkv',
  /** For sequences: `net` looks for the reverse complement of the nucleotides too. */
  nucleotide: 'GATTCGCACCATGTTCGAAGCTTAGGCATCCA',
  protein: 'MWHKCYFWDEQNRTHWPYGKVCIL',
  /** For options that take a number. */
  number: '17.391739',
} as const;

export const test = base.extend<{ net: NetworkLog }>({
  net: async ({}, use) => {
    const net = await NetworkLog.start(new Markers(Object.values(MARKER)));
    await use(net);
    await net.stop();
    expect(net.take(), 'requests that V-PRIV does not allow').toEqual([]);
  },
  proxy: async ({ net }, use) => use(net.proxy),
  context: async ({ context, net }, use) => {
    await net.watch(context);
    await use(context);
  },
});

const GENOME = fasta('LC738868.fasta').toString('latin1').split('\n').slice(1).join('');

/** 432 nt of a genome from its base `from` (0: the first), with MARKER.nucleotide in their middle. */
export const nucleotides = (from: number): string => GENOME.slice(from, from + 200) + MARKER.nucleotide + GENOME.slice(from + 200, from + 400);

/** A FASTA record with the marker in its ID and its title. */
export const record = (name: string, residues: string): string => `>${MARKER.word}_${name} ${MARKER.word} title\n${residues}\n`;

/** When each download of the tests came. */
const downloads: number[] = [];

/** The text (latin1) of the file that a click on `button` downloads. */
export async function downloaded(page: Page, button: Locator): Promise<string> {
  // Chromium drops, without a word, what a page downloads after ten files within a second: the eleventh waits for its turn.
  await expect.poll(() => Date.now() - (downloads.at(-10) ?? 0), { intervals: [50] }).toBeGreaterThan(1000);
  const [file] = await Promise.all([page.waitForEvent('download', { timeout: 60_000 }), button.click()]);
  downloads.push(Date.now());
  return readFileSync((await file.path())!, 'latin1');
}
