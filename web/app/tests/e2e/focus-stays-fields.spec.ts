// Review FOCUSDEV finding 2 (line WPUB-COLTITLE, 2026-12-24): buttons of the Search form's fields and of the Outputs'
// Columns go as they are pressed ("Whole record", a database's "Clear", "Clear -no_taxid_expansion", "Exclude record
// #n", a column's ↑ ↓ ×, and "std", which turns disabled), and the focus on them fell to the page's body (WA2-AX-04),
// where no control had it: no ring showed, and Enter did nothing. Each now leaves it, with the keyboard's ring, on what
// takes its place (a control, or the input's card or a note); the next Tab goes on from there. Each is reached by keys
// and pressed with Enter and with Space.
import { expect, type Locator, type Page } from '@playwright/test';
import { fakeEngineOnly } from './support/fake-engine';
import { reachByKeys, tabBack, tabForward } from './support/keyboard';
import { ringed } from './support/live';
import { chooseRun, openParameters, openSearch, paste, program, submit, waitStatus } from './support/search';
import { test } from './support/test';

test.setTimeout(180_000);

const KEYS = ['Enter', 'Space'] as const;

/** The element with the focus: its test ID, else its accessible name of aria-label, else its tag name. */
const focusedName = (page: Page): Promise<string> =>
  page.evaluate(() => {
    const element = document.activeElement as HTMLElement | null;
    return element?.dataset['testid'] ?? element?.getAttribute('aria-label') ?? element?.tagName ?? '';
  });

/** Presses `key` on `control`, reached by keys, and expects the focus, with the keyboard's ring, on `target`. */
async function press(page: Page, control: Locator, key: string, target: string): Promise<void> {
  await reachByKeys(page, control);
  await page.keyboard.press(key);
  await expect.poll(() => focusedName(page), key).toBe(target);
  expect(await ringed(page), `${key}: the ring on ${target}`).toBe(true);
}

/** The files of a nucleotide BLAST database `name`, enough for the picker to find it. */
const database = (name: string) =>
  ['nin', 'nhr', 'nsq'].map((extension) => ({ name: `${name}.${extension}`, mimeType: 'application/octet-stream', buffer: Buffer.from(extension) }));

/** A nucleotide record of `length` letters of no low complexity (a fixed pseudo-random sequence). */
function nucleotides(length: number): string {
  let state = 12345;
  let text = '';
  for (let i = 0; i < length; i++) {
    state = (state * 1103515245 + 12345) % 2147483648;
    text += 'ACGT'[(state >> 16) & 3];
  }
  return text;
}

test.describe('RegionPicker', () => {
  test('"Whole record" gives its focus to From', async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q1\nACGTACGTACGTAAACCCGGGTTT\n');
    await paste(page, 'subject', `>s1\n${'ACGTACGTAC'.repeat(10)}\n`);
    const whole = page.getByTestId('subject-region-clear');
    for (const key of KEYS) {
      await page.getByTestId('subject-region-start').fill('5');
      await press(page, whole, key, 'subject-region-start');
      await expect(whole, key).toHaveCount(0);
      await tabForward(page);
      expect(await focusedName(page), key).toBe('subject-region-stop');
    }
  });
});

test.describe('SearchPanel', () => {
  /**
   * The focus, with the keyboard's ring, is on the Algorithm radio `id`, which is checked; the program is psiblast (its
   * Task Selection has Iterations) or blastp.
   */
  async function onRadio(page: Page, id: string, psiblast: boolean, label: string): Promise<void> {
    await expect.poll(() => focusedName(page), label).toBe(id);
    await expect(page.getByTestId(id), label).toBeChecked();
    expect(await ringed(page), `${label}: the ring on ${id}`).toBe(true);
    await expect(page.getByTestId('param-num_iterations-field'), label).toHaveCount(psiblast ? 1 : 0);
  }

  // Review REVIEW_CLEAR finding 1 (2026-12-25): the Algorithm radio that switches between BLASTP and PSI-BLAST goes as it
  // is chosen (Task Selection draws the other program's row), and the focus on it fell to the page's body (WA2-AX-04).
  test("the Algorithm radio that switches between BLASTP and PSI-BLAST gives its focus to the radio chosen in the other program's row", async ({
    page,
  }) => {
    await openSearch(page);
    await program(page, 'blastp');
    // Tab reaches the checked radio, BLASTP; the arrow keys check the next ones in its row (WebKit shows no ring on a radio
    // that they move to there, before any switch).
    await reachByKeys(page, page.getByTestId('param-task-blastp'));
    await page.keyboard.press('ArrowDown');
    await page.keyboard.press('ArrowDown');
    await expect.poll(() => focusedName(page), 'ArrowDown to BLASTP-short').toBe('param-task-blastp-short');
    await expect(page.getByTestId('param-task-blastp-short')).toBeChecked();
    // PSI-BLAST, the last radio of blastp's row: the program turns to psiblast.
    await page.keyboard.press('ArrowDown');
    await onRadio(page, 'param-task-psiblast', true, 'ArrowDown to PSI-BLAST');
    await tabForward(page);
    expect(await focusedName(page), 'Tab after PSI-BLAST').toBe('param-num_iterations');
    await tabBack(page);
    expect(await focusedName(page), 'Shift+Tab').toBe('param-task-psiblast');
    // BLASTP-short in psiblast's row: blastp again.
    await page.keyboard.press('ArrowUp');
    await onRadio(page, 'param-task-blastp-short', false, 'ArrowUp to BLASTP-short');
    await tabForward(page);
    expect(await focusedName(page), 'Tab after BLASTP-short').toBe('param-task-help-toggle');
    // Space checks a radio that has the focus and is not checked (Tab reaches only the checked radio of a group: the
    // script focuses it): PSI-BLAST in blastp's row, then BLASTP in psiblast's.
    for (const [id, psiblast, next] of [
      ['param-task-psiblast', true, 'param-num_iterations'],
      ['param-task-blastp', false, 'param-task-help-toggle'],
    ] as const) {
      await page.getByTestId(id).focus();
      await page.keyboard.press('Space');
      await onRadio(page, id, psiblast, `Space on ${id}`);
      await tabForward(page);
      expect(await focusedName(page), `Tab after ${id}`).toBe(next);
    }
  });
});

test.describe('DatabasePicker', () => {
  test('the Subject database\'s "Clear" gives its focus to "Choose folder…" (-db)', async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
    await page.getByTestId('subject-source-database').check();
    for (const key of KEYS) {
      await page.getByTestId('subject-db-files-input').setInputFiles(database('a5'));
      const clear = page.getByTestId('subject-db-clear');
      await press(page, clear, key, 'subject-db-choose-folder');
      await expect(clear, key).toHaveCount(0);
      await tabForward(page);
      expect(await focusedName(page), key).toBe('subject-db-choose-files');
    }
  });

  test('the Repeats database\'s "Clear" gives its focus to "Choose folder…" (-filtering_db)', async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
    await paste(page, 'subject', '>s1\nACGTACGTACGTACGTACGTACGTACGTACGT\n');
    await openParameters(page);
    await page.getByTestId('param-filtering_db').check();
    for (const key of KEYS) {
      await page.getByTestId('param-filtering_db-files-input').setInputFiles(database('rep'));
      const clear = page.getByTestId('param-filtering_db-clear');
      await press(page, clear, key, 'param-filtering_db-choose-folder');
      await expect(clear, key).toHaveCount(0);
      await tabForward(page);
      expect(await focusedName(page), key).toBe('param-filtering_db-choose-files');
    }
  });
});

test.describe('ParameterField', () => {
  /** WindowMasker's Taxonomy ID beside -no_taxid_expansion in Database mode: the row's conflict line (WW4). */
  async function taxidConflict(page: Page): Promise<void> {
    const wm = page.getByTestId('param-window_masker_db');
    const by = page.getByTestId('param-window_masker_db-by');
    await page.getByTestId('subject-source-database').check();
    await openParameters(page);
    // -no_taxid_expansion cannot be checked while the row names its counts by a taxonomy ID.
    if (await wm.isChecked()) await by.selectOption('file');
    const filters = page.getByTestId('subject-db-filters');
    if ((await filters.getAttribute('open')) === null) await page.getByTestId('subject-db-filters-toggle').click();
    await page.getByTestId('db-filter-no_taxid_expansion').check();
    await page.getByTestId('subject-source-fasta').check();
    if (!(await wm.isChecked())) await wm.check();
    await by.selectOption('taxid');
    await page.getByTestId('param-window_masker_db-taxid').fill('562');
    await page.getByTestId('subject-source-database').check();
    await expect(page.getByTestId('param-window_masker_db-no-taxid-conflict')).toBeVisible();
  }

  test('"Clear -no_taxid_expansion" gives its focus to the row\'s Taxonomy ID box', async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
    await page.getByTestId('subject-source-database').check();
    await page.getByTestId('subject-db-files-input').setInputFiles(database('a5'));
    for (const key of KEYS) {
      await taxidConflict(page);
      const clear = page.getByTestId('param-window_masker_db-clear-noexp');
      await press(page, clear, key, 'param-window_masker_db-taxid');
      await expect(page.getByTestId('param-window_masker_db-no-taxid-conflict'), key).toHaveCount(0);
      await tabForward(page);
      expect(await focusedName(page), key).toBe('param-window_masker_db-help-toggle');
    }
  });

  // Steps MAINCLEAR1 and CLEARFIX1 (line WPUB-COLTITLE, 2026-12-25): "Use Counts file", which goes with the conflict's
  // line as it is pressed, gives its focus to the row's Choose file… (ParameterField's useCountsFile: on dev since #2151,
  // which this test checks by keys; on main since the port of #2362, before which the focus fell to the page's body).
  test('"Use Counts file" gives its focus to the row\'s Choose file…', async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
    await page.getByTestId('subject-source-database').check();
    await page.getByTestId('subject-db-files-input').setInputFiles(database('a5'));
    for (const key of KEYS) {
      await taxidConflict(page);
      await press(page, page.getByTestId('param-window_masker_db-use-file'), key, 'param-window_masker_db-choose');
      await expect(page.getByTestId('param-window_masker_db-no-taxid-conflict'), key).toHaveCount(0);
      await expect(page.getByTestId('param-window_masker_db-by'), key).toHaveValue('file');
      await tabForward(page);
      expect(await focusedName(page), key).toBe('param-window_masker_db-make-counts');
    }
  });

  test('-no_taxid_expansion, unchecked while the Taxonomy ID is set, gives its focus to the note that says it is unavailable', async ({
    page,
  }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', '>q\nACGTACGTACGTACGTACGTACGTACGT\n');
    await page.getByTestId('subject-source-database').check();
    await page.getByTestId('subject-db-files-input').setInputFiles(database('a5'));
    await taxidConflict(page);
    const box = page.getByTestId('db-filter-no_taxid_expansion');
    // A check box: Space presses it.
    await press(page, box, 'Space', 'db-filter-no_taxid_expansion-disabled-note');
    await expect(box).not.toBeChecked();
    await expect(box).toBeDisabled();
    // Tab goes on from the note, to the next filter's Choose file….
    await tabForward(page);
    expect(await focusedName(page)).toBe('db-filter-seqidlist-choose');
  });
});

test.describe('SourceCard', fakeEngineOnly("the FakeEngine's check refuses the record"), () => {
  // Only the FakeEngine refuses a record of the query (search.spec.ts's REFUSED_RECORD); the engine accepts it.

  test('"Exclude record #n" gives its focus to the card', async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    const check = page.getByTestId('query-source-0-check');
    for (const key of KEYS) {
      await paste(page, 'query', `>ok ${key}\nACGTACGTACGTAAACCCGGGTTT\n>bad\nACGT!ACGT\n`);
      await expect(check, key).toHaveAttribute('data-check', 'refused');
      await press(page, page.getByTestId('query-source-0-exclude-refused'), key, 'query-source-0');
      await expect(check, key).toHaveAttribute('data-check', 'ok');
      await tabForward(page);
      expect(await focusedName(page), key).toBe('query-source-0-remove');
    }
  });
});

test.describe('ColumnPicker', () => {
  /** The columns of the list, in order. */
  const shown = (page: Page): Promise<string[]> =>
    page
      .getByTestId('column-list')
      .locator('li')
      .evaluateAll((rows) => rows.map((row) => row.querySelector('code')?.textContent ?? ''));
  const button = (page: Page, name: string) => page.getByRole('button', { name, exact: true });

  /** Runs a BLASTN search, and shows its outfmt 6 in Outputs with the columns std, qcovs and evalue. */
  async function columns(page: Page): Promise<void> {
    const sequence = nucleotides(600);
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', `>q1\n${sequence.slice(100, 400)}\n`);
    await paste(page, 'subject', `>s1\n${sequence}\n`);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    await page.getByTestId('results-view-outputs').click();
    await page.getByTestId('output-format').selectOption('6');
    await page.getByTestId('column-add').selectOption('qcovs');
    await page.getByTestId('column-add').selectOption('evalue');
    await expect.poll(() => shown(page)).toEqual(['std', 'qcovs', 'evalue']);
  }

  /** Presses `name` with `key`: the list becomes `after`, the focus is on `target`, and Tab goes on to `next`. */
  async function step(page: Page, name: string, key: string, after: readonly string[], target: string, next: string): Promise<void> {
    const label = `${name}, ${key}`;
    await press(page, button(page, name), key, target);
    await expect.poll(() => shown(page), label).toEqual(after);
    await tabForward(page);
    expect(await focusedName(page), label).toBe(next);
  }

  test('a column\'s ↑ gives its focus to the moved column\'s ↑, else (at the top) its ↓', async ({ page }) => {
    await columns(page);
    await step(page, 'Move evalue up', 'Enter', ['std', 'evalue', 'qcovs'], 'Move evalue up', 'Move evalue down');
    await step(page, 'Move evalue up', 'Space', ['evalue', 'std', 'qcovs'], 'Move evalue down', 'Remove evalue');
  });

  test('a column\'s ↓ gives its focus to the moved column\'s ↓, else (at the end) its ↑', async ({ page }) => {
    await columns(page);
    await step(page, 'Move std down', 'Enter', ['qcovs', 'std', 'evalue'], 'Move std down', 'Remove std');
    await step(page, 'Move std down', 'Space', ['qcovs', 'evalue', 'std'], 'Move std up', 'Remove std');
  });

  test('a column\'s × gives its focus to the × of the row now in its place, else the last row, else "Add…"', async ({ page }) => {
    await columns(page);
    await step(page, 'Remove std', 'Enter', ['qcovs', 'evalue'], 'Remove qcovs', 'Move evalue up');
    await step(page, 'Remove evalue', 'Space', ['qcovs'], 'column-add', 'column-std');
    await page.getByTestId('column-add').selectOption('evalue');
    await page.getByTestId('column-add').selectOption('sseqid');
    await expect.poll(() => shown(page)).toEqual(['qcovs', 'evalue', 'sseqid']);
    await step(page, 'Remove sseqid', 'Enter', ['qcovs', 'evalue'], 'Remove evalue', 'column-add');
  });

  test('"Add…" gives its focus to "std" as the last column that it offers is added, and it turns disabled', async ({ page }) => {
    await columns(page);
    const add = page.getByTestId('column-add');
    const offered = await add.locator('option').evaluateAll((options) => options.map((option) => (option as HTMLOptionElement).value).filter((value) => value !== ''));
    for (const name of offered.slice(0, -1)) await add.selectOption(name);
    await add.focus();
    await add.selectOption(offered.at(-1)!);
    await expect(add).toBeDisabled();
    await expect.poll(() => focusedName(page)).toBe('column-std');
    await tabForward(page);
    expect(await focusedName(page)).toBe('output-delimiter');
  });

  // "std" turns disabled as it is pressed, and stays: the browser takes the focus from it to the page's body only after
  // the update (by a timer), and useKeepFocus counts the focus on a control that its update disabled as one that left.
  test('"std" gives its focus to "Add…"', async ({ page }) => {
    await columns(page);
    await step(page, 'std', 'Enter', ['std'], 'column-add', 'output-delimiter');
    await page.getByTestId('column-add').selectOption('qcovs');
    await expect.poll(() => shown(page)).toEqual(['std', 'qcovs']);
    await step(page, 'std', 'Space', ['std'], 'column-add', 'output-delimiter');
  });

  // The red privacy-search.spec.ts in WebKit (a pull request's run of 2026-12-23, dev's of 2026-12-27): the text was gone
  // as the page was drawn again before the box was left.
  test('the Delimiter box keeps what is typed as the page is drawn again, and takes it as it is left', async ({ page }) => {
    await columns(page);
    const delimiter = page.getByTestId('output-delimiter');
    const command = page.getByTestId('result-command');
    await delimiter.click();
    await page.keyboard.type(',');
    // Download without its focus: the output is made, and the page drawn again, as the box is typed in.
    const download = page.waitForEvent('download');
    await page.getByTestId('export-output').dispatchEvent('click');
    await download;
    await expect(page.getByTestId('format-progress')).toHaveCount(0);
    await expect(delimiter).toBeFocused();
    await expect(delimiter).toHaveValue(',');
    await expect(command).not.toContainText('delim=');
    await tabForward(page);
    await expect(delimiter).toHaveValue(',');
    await expect(command).toContainText('delim=,');
    // Spaces around the delimiter are not part of it: the box shows it without them once it is left.
    await delimiter.fill('  ;  ');
    await tabForward(page);
    await expect(delimiter).toHaveValue(';');
    await expect(command).toContainText('delim=;');
    // A delimiter cannot hold a space (`6 delim=, foo` is the delimiter `,` and a column foo): the box said `,` and the command
    // had foo. It is said beside the box, which shows the command's delimiter, until the box is typed in again.
    const problem = page.getByTestId('output-delimiter-problem');
    for (const typed of [', qseqid', ' ']) {
      await delimiter.fill(typed);
      await expect(problem).toHaveCount(0);
      await tabForward(page);
      await expect.poll(() => problem.textContent()).toBe(`"${typed}" is not used: a delimiter cannot be a space or have one in it.`);
      await expect(delimiter).toHaveValue(';');
      await expect(command).toContainText("-outfmt '6 delim=; std qcovs evalue'");
    }
    // A tab is no space around it: `,` and a tab are the delimiter, and the command shows the tab (`innerText`).
    await delimiter.fill(' ,\t ');
    await tabForward(page);
    await expect(delimiter).toHaveValue(',\t');
    await expect(problem).toHaveCount(0);
    expect(await command.evaluate((element) => (element as HTMLElement).innerText)).toContain("-outfmt '6 delim=,\t std qcovs evalue'");
    // Another format has its own.
    await page.getByTestId('output-format').selectOption('7');
    await expect(problem).toHaveCount(0);
    await expect(delimiter).toHaveValue('');
  });
});
