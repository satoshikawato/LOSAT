// REQ-19 (docs/web/fetch_design.md §9): "Small example", the first set of each mode's Example line, is part of the site. It
// puts the mode's query and its subject set in the inputs without a request to another site, and offers nothing to save or
// delete. In a build with the engine, the -outfmt 6 bytes that LOSAT stores for it with no option set are those of NCBI
// BLAST+ (domain/small-example-digests.ts, which scripts/small-example-digests.mjs writes from NCBI BLAST+'s own output).
import { createHash } from 'node:crypto';
import { expect, type Page } from '@playwright/test';
import { programById, PROGRAMS } from '../../src/domain/programs';
import { exampleQuery, examplesFor, type BundledExample } from '../../src/domain/examples';
import { SMALL_EXAMPLE_DIGESTS } from '../../src/domain/small-example-digests';
import { SMALL_EXAMPLES } from '../../src/domain/small-examples';
import type { ProgramId } from 'losat/domain';
import { BUILD_HAS_ENGINE } from './support/browser';
import { E2E_ORIGIN } from './support/origin';
import { inputNames, openSearch, paste, program, settled, showOutput, storedOutputs, submit, waitStatus } from './support/search';
import { test } from './support/test';

function smallExample(mode: ProgramId): BundledExample {
  const [first] = examplesFor(mode);
  if (first?.kind !== 'bundled') throw new Error(`the first example of ${mode} is not part of the site`);
  return first;
}

/** What the boxes hold before the example. */
const OLD = '>old\nATGCGTACCTGATTCGAACGGTCATTGCCAAGTTCGGATCACGTTAGCTA\n';

/** Every request that leaves the site. */
function requestsAway(page: Page): string[] {
  const away: string[] = [];
  page.on('request', (request) => {
    const url = request.url();
    if (/^https?:/.test(url) && !url.startsWith(E2E_ORIGIN)) away.push(url);
  });
  return away;
}

test('the small example is the first set of every mode and loads without a request to another site', async ({ page }) => {
  const away = requestsAway(page);
  await openSearch(page);
  for (const { id: mode } of PROGRAMS) {
    const set = smallExample(mode);
    await program(page, mode);
    const row = page.getByTestId('example-line').getByRole('listitem').first();
    await expect(row.getByRole('button')).toHaveText(['Small example']);
    await expect(page.getByTestId(`example-${set.id}-note`)).toHaveText(`${set.sequences} sequences, no download`);
    await row.getByRole('button').click();
    await expect(page.getByTestId('query-input')).toHaveValue(exampleQuery(set, mode));
    await expect(page.getByTestId('subject-source-0')).toContainText(set.fileName);
    await settled(page, 'subject');
    await expect(page.getByTestId('subject-source-0-summary')).toContainText(`${set.sequences} records`);
    await expect(page.getByTestId('subject-source-1')).toHaveCount(0);
    // Nothing is kept, so nothing is offered to save or delete.
    await expect(row.getByRole('button')).toHaveText(['Small example']);
  }
  expect(away).toEqual([]);
});

test('a small example that cannot be loaded says what to do, leaves the boxes as they were, and loads when pressed again', async ({ page }) => {
  await page.route('**/assets/small-examples-*.js', (route) => route.abort('failed'));
  await openSearch(page);
  await paste(page, 'query', OLD);
  await paste(page, 'subject', OLD);
  await page.getByTestId('example-small-16s').click();
  const says = 'The small example could not be loaded. Press Small example again. If that does not help, reload the page';
  const error = page.getByTestId('example-error');
  await expect(error).toHaveText(`${says}.`);
  await expect(page.getByTestId('query-input')).toHaveValue(OLD);
  await expect(page.getByTestId('subject-input')).toHaveValue(OLD);
  // The pasted text is the only subject.
  await expect(page.getByTestId('subject-source-0')).not.toContainText('16S_rRNA.fasta');
  await expect(page.getByTestId('subject-source-1')).toHaveCount(0);
  // A search that has results now: a reload would lose them.
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await page.getByTestId('tab-search').click();
  await expect(error).toHaveText(`${says}; the results of this session are then lost.`);
  // The network is back.
  await page.unroute('**/assets/small-examples-*.js');
  await page.getByTestId('example-small-16s').click();
  await expect(page.getByTestId('subject-source-0')).toContainText('16S_rRNA.fasta');
  await expect(error).toHaveCount(0);
});

for (const { id: mode } of PROGRAMS) {
  test(`${programById(mode).label}: the small example gives the -outfmt 6 bytes of NCBI BLAST+`, async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine searches nothing: the engine build runs this test');
    test.setTimeout(240_000);
    const set = smallExample(mode);
    await openSearch(page);
    await program(page, mode);
    await page.getByTestId(`example-${set.id}`).click();
    await expect(page.getByTestId('subject-source-0')).toContainText(set.fileName);
    await settled(page, 'subject');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    // The command is the table's: no option but the format.
    await showOutput(page, 1, 6);
    const command = ((await page.getByTestId('result-command').textContent()) ?? '').trim();
    const { query } = inputNames(command);
    expect(command).toBe(`losat ${mode} -query ${query} -subject ${set.fileName} -outfmt 6`);
    const { outputs, warnings } = await storedOutputs(page, 1);
    const output = outputs[6].toString('latin1');
    const { lines, sha256 } = SMALL_EXAMPLE_DIGESTS[mode];
    expect(createHash('sha256').update(outputs[6]).digest('hex'), `the output differs from NCBI BLAST+'s:\n${output}`).toBe(sha256[6]);
    expect(output.split('\n').length - 1).toBe(lines);
    expect(warnings).toBe('');
    // At least one subject has no hit.
    const hit = new Set(output.trimEnd().split('\n').map((line) => line.split('\t')[1]));
    const subjects = SMALL_EXAMPLES[set.id].match(/^>/gm)!.length;
    expect(hit.size).toBeGreaterThan(1);
    expect(hit.size).toBeLessThan(subjects);
  });
}
