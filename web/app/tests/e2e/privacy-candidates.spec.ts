// V-PRIV, the candidates and the FASTA files that the page writes of the results (the head of privacy.spec.ts): the notes that
// the user writes, the IDs, titles and letters of the sequences in the files, a file that is cancelled or cannot be written, a
// database's sequences, and a reload that loses the notes.
import { expect, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { reload } from './support/navigate';
import { downloaded, jobTitle, MARKER, nucleotides, record, test } from './support/privacy';
import { chooseRun, described, openFiles, openSearch, paste, program, submit, waitStatus } from './support/search';
import { removeStored } from './support/stored-results';

// Engine searches are slower in Firefox and WebKit than in Chromium.
test.setTimeout(300_000);

/** A note with a word and with letters, as a user may write them. */
const NOTE = `${MARKER.word} note: ${MARKER.nucleotide}`;
const SUBJECTS = { name: `${MARKER.word}-subject.fa`, text: record('s1', nucleotides(0)) + record('s2', nucleotides(0) + nucleotides(1000)) };

const candidates = (page: Page) => page.getByTestId('candidate-list').locator('[data-key]');

/** Adds the HSPs of every subject that the Descriptions list to the candidates, and shows these. */
async function addAll(page: Page): Promise<void> {
  await page.getByTestId('subject-mark-all').check();
  await page.getByTestId('subject-add').click();
  await expect(page.getByTestId('subject-add')).toHaveText('In candidates');
  await page.getByTestId('tab-candidates').click();
  await expect(candidates(page).first()).toBeVisible();
}

/** Run 1, a BLASTN search of two subjects, its results shown. */
async function searched(page: Page): Promise<void> {
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', record('q1', nucleotides(0)));
  await openFiles(page, 'subject', [SUBJECTS]);
  await jobTitle(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
}

test('notes of candidates: written, moved and sorted, removed, and lost by a reload', async ({ page, net }) => {
  const asked: string[] = [];
  page.on('dialog', (dialog) => {
    asked.push(dialog.type());
    void dialog.accept();
  });
  await searched(page);
  await addAll(page);
  const count = await candidates(page).count();
  expect(count).toBeGreaterThan(1);
  await expect(candidates(page).first()).toContainText(`${MARKER.word}_s`);
  await expect(page.getByTestId('candidate-origin-1')).toContainText(SUBJECTS.name);
  expect(net.take()).toEqual([]);

  // As a user writes one: letter by letter, then the focus leaves its box.
  const note = page.getByTestId('candidate-note-1');
  await note.pressSequentially(NOTE);
  await note.press('Tab');
  await expect(note).toHaveValue(NOTE);
  for (let n = 2; n <= count; n++) await page.getByTestId(`candidate-note-${n}`).fill(NOTE);
  expect(net.take()).toEqual([]);

  await page.getByTestId('candidate-down-1').click();
  await page.getByTestId('candidates-sort').selectOption('subject');
  await page.getByTestId('candidate-reveal-1').click();
  await expect(page.getByTestId('results-panel')).toBeVisible();
  await page.getByTestId('tab-candidates').click();
  await expect(note).toHaveValue(NOTE);
  await page.getByTestId('candidate-remove-1').click();
  await page.getByTestId('remove-candidates-confirm').click();
  await expect(candidates(page)).toHaveCount(count - 1);
  await expect(note).toHaveValue(NOTE);
  expect(net.take()).toEqual([]);

  await reload(page);
  expect(asked).toEqual(['beforeunload']);
  await described(page);
  await page.getByTestId('tab-candidates').click();
  await expect(page.getByTestId('candidates-empty')).toBeVisible();
  expect(net.take()).toEqual([]);
});

test('the FASTA files of the Descriptions and of the candidates: saved, cancelled, and one that cannot be written', async ({ page, net }) => {
  await searched(page);
  const saved = async (testid: string): Promise<string> => {
    const text = await downloaded(page, page.getByTestId(testid));
    await expect(page.getByTestId('fasta-saved')).toBeVisible();
    expect(text, testid).toContain(`>${MARKER.word}_`);
    return text;
  };
  /** The letters of a file, without its lines' ends. */
  const letters = (text: string): string => text.replace(/^>.*$/gm, '>').replaceAll('\n', '');

  // The Descriptions' Download, of the subjects that are marked.
  await page.getByTestId('subject-mark-all').check();
  for (const testid of ['subject-download-complete', 'subject-download-aligned']) {
    await page.getByTestId('subject-download').click();
    const text = await saved(testid);
    expect(text, testid).toContain(`${MARKER.word} title`);
    if (testid === 'subject-download-complete') expect(letters(text)).toContain(MARKER.nucleotide);
  }
  expect(net.take()).toEqual([]);

  // The candidates': each region of the subjects and of the queries, and the gapped alignments.
  await addAll(page);
  await page.getByTestId('candidate-note-1').fill(NOTE);
  await saved('extract-download');
  const right = page.getByTestId('extract-flank-right');
  await right.fill(MARKER.word);
  await expect(page.getByTestId('extract-flank-error')).toBeVisible();
  await right.fill(MARKER.digits);
  expect(letters(await saved('extract-download'))).toContain(MARKER.nucleotide);
  await expect(page.getByTestId('fasta-clipped').first()).toContainText(`${MARKER.word}_s`);
  await page.getByTestId('extract-join-spanning').check();
  await saved('extract-download');
  await page.getByTestId('extract-region-whole').check();
  for (const role of ['subject', 'query']) {
    await page.getByTestId(`extract-role-${role}`).check();
    const text = await saved('extract-download');
    expect(text).toContain(`${MARKER.word} title`);
    expect(letters(text)).toContain(MARKER.nucleotide);
  }
  await saved('extract-aligned');
  expect(net.take()).toEqual([]);

  // Such a file is written in some milliseconds: the page itself presses Cancel, as soon as it is there.
  const cancelled = page.evaluate(
    () =>
      new Promise<void>((resolve) => {
        const observer = new MutationObserver(() => {
          const cancel = document.querySelector<HTMLButtonElement>('[data-testid="fasta-progress-cancel"]');
          if (cancel === null) return;
          observer.disconnect();
          cancel.click();
          resolve();
        });
        observer.observe(document.body, { subtree: true, childList: true });
      }),
  );
  await page.getByTestId('extract-download').click();
  await cancelled;
  await expect(page.getByTestId('fasta-progress')).toHaveCount(0);
  await expect(page.getByTestId('fasta-summary')).toHaveCount(0);
  expect(net.take()).toEqual([]);

  // The gapped alignments are in the stored results, which the browser can remove. In a browser that keeps them in memory
  // no file of the candidates fails.
  if ((await page.getByTestId('storage-status').getAttribute('data-backend')) !== 'opfs') return;
  await removeStored(page, 'all');
  await page.getByTestId('extract-aligned').click();
  await expect(page.getByTestId('fasta-problem')).toContainText('The alignments could not be written: ');
  expect(net.take()).toEqual([]);
});

test("the candidates of a search of a database: its sequences are read from the database's files", async ({ page, net }) => {
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', record('q1', nucleotides(0)));
  await openFiles(page, 'subject', [SUBJECTS]);
  await jobTitle(page);
  await page.getByTestId('subject-source-0-make-db-button').click();
  await expect(page.getByTestId('subject-db-selected')).toContainText(`run1/${SUBJECTS.name}`, { timeout: 60_000 });
  await submit(page);
  await waitStatus(page, 2, 'completed');
  await chooseRun(page, 2);
  await addAll(page);
  await expect(page.getByTestId('candidate-origin-2')).toContainText(SUBJECTS.name);
  await page.getByTestId('candidate-note-1').fill(NOTE);
  for (const region of ['hit', 'whole']) {
    await page.getByTestId(`extract-region-${region}`).check();
    const text = await downloaded(page, page.getByTestId('extract-download'));
    // The FakeEngine's database has sequences of its own.
    if (BUILD_HAS_ENGINE) expect(text).toContain(`>${MARKER.word}_s1`);
  }
  expect(net.take()).toEqual([]);
});
