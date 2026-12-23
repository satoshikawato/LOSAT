// The `test` of V-PRIV's spec files (the head of privacy.spec.ts names them): every request of the test's context goes
// into `net` (network-log.ts). A test reads what is wrong with them with `net.take()`; what it has not read when it ends,
// and what comes until its context has closed, fails it.
import { readFileSync } from 'node:fs';
import { expect, type Locator, type Page } from '@playwright/test';
import { Markers, NetworkLog } from './network-log';
import { checked, fasta, waitStatus, type CheckedPanel } from './search';
import { test as base, withStepTime } from './test';

/** The strings that the tests plant in all that a user can give the app, and that no request may hold in any form. */
export const MARKER = {
  /** For titles, IDs, file names, options and invalid input. */
  word: 'zqxjkv',
  /** For sequences: `net` looks for the reverse complement of the nucleotides too. */
  nucleotide: 'GATTCGCACCATGTTCGAAGCTTAGGCATCCA',
  protein: 'MWHKCYFWDEQNRTHWPYGKVCIL',
  /** For options that take a number. */
  number: '17.391739',
  /** For a box that keeps only digits: a taxonomy ID. */
  digits: '17391739',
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

export const NUCLEOTIDES = record('n1', nucleotides(0)) + record('n2', nucleotides(1000));
/** Two proteins of one length, so that they are an alignment too. */
export const PROTEINS = record('p1', MARKER.protein.repeat(3)) + record('p2', MARKER.protein.repeat(3).replace('DEQNRT', 'DEQSRT'));

/** A file whose name has the marker, for a file input. `text` is its bytes (latin1), as `downloaded` gives them. */
export const markedFile = (extension: string, text: string) => ({
  name: `${MARKER.word}.${extension}`,
  mimeType: 'application/octet-stream',
  buffer: Buffer.from(text, 'latin1'),
});

export const jobTitle = (page: Page) => page.getByTestId('job-title').fill(`${MARKER.word} job`);

/** When each download of the tests came. */
const downloads: number[] = [];

/**
 * How long a test waits for the download that a click starts (`downloaded`), which it adds to the test's time limit while
 * it waits (withStepTime), as the waits of support/search.ts do theirs.
 */
export const DOWNLOAD_TIMEOUT = 60_000;

/** The text (latin1) of the file that a click on `button` downloads. */
export async function downloaded(page: Page, button: Locator): Promise<string> {
  // Chromium drops, without a word, what a page downloads after ten files within a second: the eleventh waits for its turn.
  await expect.poll(() => Date.now() - (downloads.at(-10) ?? 0), { intervals: [50] }).toBeGreaterThan(1000);
  const [file] = await withStepTime(DOWNLOAD_TIMEOUT, () =>
    Promise.all([page.waitForEvent('download', { timeout: DOWNLOAD_TIMEOUT }), button.click()]),
  );
  downloads.push(Date.now());
  return readFileSync((await file.path())!, 'latin1');
}

/** Runs the form of a tool tab as run `run` of the session, and shows its results. */
export async function runTool(page: Page, panel: CheckedPanel, run: number, status: 'completed' | 'failed' = 'completed'): Promise<void> {
  await checked(page, panel, 'ok');
  await page.getByTestId(`${panel.slice(0, -'-panel'.length)}-run-losat`).click();
  await waitStatus(page, run, status);
  await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', String(run));
}

/** Saves every file that the results of the tool run shown offer: each output, each file made and the archive of these. */
export async function saveAll(page: Page): Promise<string[]> {
  await expect(page.getByTestId('result-command')).toContainText(MARKER.word);
  const saved: string[] = [];
  for (const output of await page.getByRole('tablist', { name: 'Tool outputs' }).getByRole('tab').all()) {
    await output.click();
    await expect(output).toHaveAttribute('aria-selected', 'true');
    saved.push(await downloaded(page, page.getByTestId('tool-output-download')));
  }
  const made = page.getByTestId('tool-made-files');
  for (const button of await made.getByRole('button', { name: /^Download/ }).all()) saved.push(await downloaded(page, button));
  expect(saved.length).toBeGreaterThan(0);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-details')).toContainText(MARKER.word);
  await page.getByTestId('results-view-outputs').click();
  return saved;
}
