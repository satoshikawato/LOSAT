// Pictures of S15F10 (deleted after use): Run details of two -outfmt 13 searches whose inputs get names of their own.
import { gzipSync } from 'node:zlib';
import { expect } from '@playwright/test';
import { test } from './support/test';
import { chooseRun, fasta, openFiles, openParameters, openSearch, program, submit, waitStatus } from './support/search';

const OUT = process.env['SHOT_DIR']!;
test.setTimeout(240_000);

const CASES = [
  { id: 'results13', query: { name: 'results', text: fasta('outfmt0/multi_query.fasta') }, subject: { name: 's.fa', text: fasta('outfmt0/multi_subject.fasta') } },
  {
    id: 'oneline',
    query: { name: 'results.gz', text: gzipSync(fasta('outfmt0/multi_query.fasta')) },
    subject: { name: 'results', text: fasta('outfmt0/multi_subject.fasta') },
  },
] as const;

for (const shot of CASES) {
  test(shot.id, async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await openFiles(page, 'query', [shot.query]);
    await openFiles(page, 'subject', [shot.subject]);
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-outfmt 13');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-command-inputs')).toBeVisible();
    for (const width of [1280, 390]) {
      await page.setViewportSize({ width, height: 900 });
      await page.getByTestId('run-details').screenshot({ path: `${OUT}/${shot.id}-${width}.png` });
    }
  });
}
