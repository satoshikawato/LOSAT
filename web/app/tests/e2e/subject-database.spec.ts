// `Make database` on the Subject FASTA card (line WUX, WUX-1b): builds a BLAST database of an accepted
// Subject FASTA input through the engine Tools > makeblastdb uses, puts it into the Database (-db) field,
// keeps the FASTA in the draft ("FASTA sequences" brings the card back), and names the build run in the
// search's Run details ("made by run N"). Also covers Combined (one button under the cards) vs Separate
// (no button), the "?" tip wording, and layout/axe checks at 1280px and 390px.
import { expect, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { ENGINE } from './support/engine';
import { chooseRun, openFiles, openSearch, paste, pickRun, program, result, submit, waitStatus } from './support/search';
import { test } from './support/test';

async function expectMadeDatabaseSelected(page: Page, dbName: string): Promise<void> {
  await expect(page.getByTestId('subject-source-database')).toBeChecked({ timeout: 60_000 });
  await expect(page.getByTestId('subject-db-selected')).toContainText(dbName);
}

const PROTEIN_3 = [
  '>p1 first protein',
  'MKVLAAGIVGLLLAAACSSQMSTNPKPQRKTKRNTNRRPQMADEEKLPPGWEKRMSRSSG',
  '>p2 second protein',
  'MSTNPKPQRKTKRNTNRRPQMADEEKLPPGWEKRMSRSSGMKVLAAGIVGLLLAAACSSQ',
  '>p3 third protein',
  'MADEEKLPPGWEKRMSRSSGMKVLAAGIVGLLLAAACSSQMSTNPKPQRKTKRNTNRRPQ',
  '',
].join('\n');

// Standard-code nucleotide sequence encoding p1 in frame +1 (180 nt -> 60 aa exact match).
const DNA_QUERY = [
  '>q1 coding for p1',
  'ATGAAAGTGCTGGCGGCTGGCATTGTGGGTCTGTTACTTGCCGCAGCGTGCAGCTCTCAG',
  'ATGAGCACCAACCCGAAACCACAGCGTAAGACTAAACGCAATACGAACCGGAGACCTCAA',
  'ATGGCAGATGAAGAGAAGCTGCCGCCAGGTTGGGAAAAGCGTATGAGCCGCTCTAGCGGC',
  '',
].join('\n');

const EXPECTED_TIP = 'Searches a BLAST database of these sequences (-db).';

test('BLASTX: Make database on Subject FASTA builds a DB, searches with -db, names the run, and FASTA brings the card back', async ({
  page,
}) => {
  await openSearch(page);
  await program(page, 'blastx');

  await openFiles(page, 'subject', [{ name: 'prots.faa', text: PROTEIN_3 }]);
  const makeBtn = page.getByTestId('subject-source-0-make-db-button');
  await expect(makeBtn).toHaveText('Make database');

  // "?" tip shows the exact note and closes on Escape.
  await page.getByTestId('subject-source-0-make-db-help-toggle').click();
  await expect(page.getByTestId('subject-source-0-make-db-help')).toHaveText(EXPECTED_TIP);
  await page.keyboard.press('Escape');
  await expect(page.getByTestId('subject-source-0-make-db-help')).toHaveCount(0);

  // Desktop 1280px & mobile 390px: no horizontal overflow and no axe violations with the button visible.
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    const overflow = await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth);
    expect(overflow, `horizontal overflow at ${width}px`).toBe(false);
    const violations = await axeViolations(page, ['main']);
    expect(violations, `axe violations at ${width}px`).toEqual([]);
  }
  await page.setViewportSize({ width: 1280, height: 900 });

  // Press Make database -> builds run 1 and switches Subject to Database (-db) with run1/prots.faa selected.
  await makeBtn.click();
  await expectMadeDatabaseSelected(page, 'run1/prots.faa');
  await expect(page.getByTestId('program-blastx')).toBeChecked();

  // Run BLASTX with a nucleotide query against the made database (run 2).
  await paste(page, 'query', DNA_QUERY);
  await submit(page);
  await waitStatus(page, 2, 'completed');

  const { output, command } = await result(page, 2, 6);
  expect(command).toContain('-db run1/prots.faa');
  expect(command).not.toContain('-subject');
  if (ENGINE !== undefined) expect(output).toContain('p1');

  // Run details name the run that made the database.
  await chooseRun(page, 2);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-argv')).toContainText('-db run1/prots.faa');
  await expect(page.getByTestId('run-argv')).not.toContainText('-subject');
  await expect(page.getByTestId('run-database')).toContainText('made by run 1');

  // Run 1 is the makeblastdb run in Results with the CLI command line.
  await pickRun(page, 1);
  await expect(page.getByTestId('result-command')).toHaveText('losat makeblastdb -in prots.faa -dbtype prot');

  // Returning to Search and choosing "FASTA sequences" brings the card back unchanged with Make database.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('subject-source-fasta').check();
  await expect(page.getByTestId('subject-source-0-summary')).toContainText('3 records');
  await expect(page.getByTestId('subject-source-0-make-db-button')).toBeVisible();
});

test('Several Subject FASTA inputs: one button under the cards in Combined, none in Separate', async ({ page }) => {
  await openSearch(page);
  await program(page, 'blastp');

  await openFiles(page, 'subject', [
    { name: 'a.faa', text: '>a1\nMKVLAAGIVGLLLAAACSSQ\n' },
    { name: 'b.faa', text: '>b1\nMSTNPKPQRKTKRNTNRRPQ\n' },
  ]);

  // Default mode is Combined: one Make database button under the cards, none on the individual cards.
  await expect(page.getByTestId('subject-make-db-button')).toHaveText('Make database');
  await expect(page.getByTestId('subject-source-0-make-db')).toHaveCount(0);
  await expect(page.getByTestId('subject-source-1-make-db')).toHaveCount(0);

  // Separate mode hides the button.
  await page.getByTestId('subject-mode-separate').check();
  await expect(page.getByTestId('subject-make-db')).toHaveCount(0);

  // Choosing Combined shows it again, and pressing it makes one DB (run1/subject.fa) of both files.
  await page.getByTestId('subject-mode-combined').check();
  await page.getByTestId('subject-make-db-button').click();
  await expectMadeDatabaseSelected(page, 'run1/subject.fa');
});

/** The help that a "?" opens, measured against the row that holds the "?". */
async function helpUnderRow(page: Page, id: string, row: string): Promise<{ top: number; left: number; inWindow: boolean }> {
  await page.getByTestId(`${id}-help-toggle`).click();
  const help = page.getByTestId(`${id}-help`);
  await expect(help).toBeVisible();
  const place = await help.evaluate((element, rowSelector) => {
    const box = element.getBoundingClientRect();
    const line = element.closest(rowSelector)!.getBoundingClientRect();
    return { top: box.top - line.bottom, left: box.left - line.left, inWindow: box.left >= 0 && box.right <= document.documentElement.clientWidth };
  }, row);
  await page.keyboard.press('Escape');
  await expect(help).toHaveCount(0);
  return place;
}

// The "?" of "Make database" and of the PSI-BLAST query file opened its help at the top left of the
// panel, far from the "?": their rows now hold the help, which opens 4 px under the row.
test('the help of the "?" of Make database and of the PSI-BLAST query file opens under its row', async ({ page }) => {
  await openSearch(page);
  await program(page, 'blastx');
  await openFiles(page, 'subject', [{ name: 'prots.faa', text: PROTEIN_3 }]);
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    const place = await helpUnderRow(page, 'subject-source-0-make-db', '.make-db-line');
    expect(place.top, `Make database at ${width} px`).toBeCloseTo(4, 0);
    expect(place.inWindow, `Make database at ${width} px`).toBe(true);
    // Where the row leaves room for it, the help starts at the row's left (HelpTip moves it left so
    // that it stays in a narrow window).
    if (width === 1280) expect(place.left, `Make database at ${width} px`).toBeCloseTo(0, 0);
  }
  await page.setViewportSize({ width: 1280, height: 844 });
  await program(page, 'psiblast');
  await page.getByTestId('query-source-msa').check();
  const place = await helpUnderRow(page, 'query-file-msa', '.entry-label');
  expect(place.top).toBeCloseTo(4, 0);
  expect(place.left).toBeCloseTo(0, 0);
});
