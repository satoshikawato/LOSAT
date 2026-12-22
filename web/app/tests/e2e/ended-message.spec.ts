// What a press of Run LOSAT leaves on a form goes when the thing it names ends by itself, with nothing changed on the
// form (src/application/press-message.ts). Before, "Wait until the opened files finish reading." stayed on the
// WindowMasker and Masking tabs after the files had been read, and Search still asked for a fetch that had started, or
// said that accessions were "still being fetched" after the fetch had failed. The tests hold the read (the page's
// request to its Data worker) or the answer of the source until the message is there. A file not read because LOSAT
// could not download its engine file is in unavailable.spec.ts.
import { gzipSync } from 'node:zlib';
import { expect, type Page, type Route } from '@playwright/test';
import { test } from './support/test';
import { described, openSearch, openToolTab, paste, submit, waitStatus } from './support/search';

const SEQUENCE = 'ACGTACGTACGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGACTAGCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n';

/** Keeps the page's requests to read an opened file from its Data worker, until `releaseReads`. */
async function holdReads(page: Page): Promise<void> {
  await page.addInitScript(() => {
    const held: Array<() => void> = [];
    let released = false;
    const post = Worker.prototype.postMessage as (...args: unknown[]) => void;
    Worker.prototype.postMessage = function (this: Worker, ...args: unknown[]) {
      const read = (args[0] as { readonly method?: unknown } | null)?.method === 'inflateToSessionFile';
      if (read && !released) held.push(() => post.apply(this, args));
      else post.apply(this, args);
    };
    Object.assign(window, {
      releaseReads: () => {
        released = true;
        for (const send of held.splice(0)) send();
      },
    });
  });
}

async function releaseReads(page: Page): Promise<void> {
  await page.evaluate(() => (window as unknown as { releaseReads(): void }).releaseReads());
}

for (const [tab, prefix] of [
  ['windowmasker', 'wm'],
  ['masking', 'ms'],
] as const) {
  test(`${tab}: the message to wait until the opened files are read goes once they are, and the next press runs`, async ({ page }) => {
    test.setTimeout(120_000);
    await holdReads(page);
    await openSearch(page);
    await openToolTab(page, tab);
    await described(page, `${prefix}-panel`, 'ready');
    await page.getByTestId(`${prefix}-fasta-files`).setInputFiles([
      { name: 'a.fa', mimeType: 'text/plain', buffer: Buffer.from(`>a\n${SEQUENCE}`) },
      { name: 'b.fa.gz', mimeType: 'application/gzip', buffer: gzipSync(`>b\n${SEQUENCE}`) },
    ]);
    const list = page.getByTestId(`${prefix}-fasta-list`);
    await expect(list.locator('[data-status="inflating"]')).toHaveCount(2);
    await page.getByTestId(`${prefix}-run-losat`).click();
    const message = page.getByTestId(`${prefix}-message`);
    await expect(message).toHaveText('Wait until the opened files finish reading.');

    await releaseReads(page);
    await expect(list.locator('[data-status="ready"]')).toHaveCount(2);
    await expect(message).toHaveCount(0);
    await page.getByTestId(`${prefix}-run-losat`).click();
    await waitStatus(page, 1, 'completed');
  });
}

test('Search: the messages about accessions to fetch go when the fetch starts and when it fails', async ({ page }) => {
  const held: Route[] = [];
  await page.route('https://eutils.ncbi.nlm.nih.gov/**', (route) => {
    held.push(route);
  });
  await openSearch(page);
  await page.getByTestId('query-input').fill('AB000001.1');
  await page.getByTestId('query-fetch-source').selectOption('ncbi');
  await paste(page, 'subject', `>s\n${SEQUENCE}`);
  const message = page.getByTestId('search-message');
  await submit(page);
  await expect(message).toHaveText('Fetch the query accession first.');

  await page.getByTestId('query-fetch').click();
  await expect.poll(() => held.length).toBe(1);
  await expect(message).toHaveCount(0);
  await submit(page);
  await expect(message).toHaveText('The query accession is still being fetched.');

  await held[0]!.fulfill({ status: 404, contentType: 'text/plain', headers: { 'Access-Control-Allow-Origin': '*' }, body: 'not found' });
  await expect(page.getByTestId('query-fetch-error')).toBeVisible();
  await expect(message).toHaveCount(0);
});
