// The line of a file that the page downloads and keeps in this browser: the counts line under a taxonomy ID
// (CountsLine.vue) and an Example set's row (ExampleLine.vue), the controls that write such a file (the WindowMasker
// tab's Save of a made copy, an Example set's Save to folder), and the WindowMasker tab's pickers of the saved counts
// (ToolCountsPicker.vue). A step that reads what the line, the control or the picker answers waits first for its own
// work, which goes through the browser's storage.
import type { Locator, Page } from '@playwright/test';

/**
 * Waits, with no limit of its own (the test's), until `idle` is shown: the line or the control in the state that it
 * leaves its work in. Then the next expect reads the answer with its own 5 s: a wrong answer still fails at once, and work
 * that never ends fails at the test's timeout. Each state that `idle` excludes is set by the press, before the app's
 * first wait, and kept until the change that draws the answer.
 * The browser's storage can take longer than an expect's 5 s on a loaded machine: Firefox at load 110-140 took up to
 * 5.3 s for one OPFS operation and 12-14 s to begin a download (line WUX, 2026-12-13), and 7 of 70 runs failed at a step
 * that read the counts line 5 s after a download or a cut.
 */
export async function workEnded(idle: Locator): Promise<void> {
  await idle.waitFor({ timeout: 0 });
}

/**
 * Waits while the line whose sentence is `sentence` works. The line works while its loader stands before the words: from
 * the press through a look-up, a download and the read-back of what it saved, or a Delete, until the change that draws
 * the answer (`busy || !answered` in both lines). With `held`, it waits until the line shows those words instead, the
 * state that a step holds the line in (a download whose answer the site holds): what comes before it (a look-up of the
 * saved part, the storage opening the file) is the line's work too.
 */
export async function lineSettled(sentence: Locator, held?: RegExp): Promise<void> {
  const answered = sentence.filter({ hasNot: sentence.page().getByTestId('losat-loader') });
  await workEnded(held === undefined ? answered : answered.or(sentence.filter({ hasText: held })));
}

/**
 * Waits until the WindowMasker tab's counts picker (Mask's -ustat or Convert's -in) has read the copies saved in this
 * browser, or says why it could not (its data-saved-counts, the app's CountsListRead). The tab reads them at each visit
 * of it, after each download that ends with the whole file, after each save and Delete (this tab's or another's) and at
 * Try again; the row says "Looking for saved counts…" during the first read and during a read after a failed one, while
 * a read of a list known keeps it `ready`: this waits only for a list not known yet. Then the next expect reads the
 * picker's options with its own 5 s: a copy missing or a read that failed still fails at once, and a read that never
 * ends fails at the test's timeout. Before, a step read the select 5 s after the tab was shown, and a read of a slow
 * storage (6 s per operation, #2176's probe) failed it.
 */
export async function savedCountsRead(page: Page, picker: 'ustat' | 'convert'): Promise<void> {
  await workEnded(page.getByTestId(`wm-${picker}-pick`).and(page.locator('[data-saved-counts="ready"], [data-saved-counts="failed"]')));
}

/**
 * Waits while the WindowMasker tab saves a made copy for a taxonomy ID: its Save button is aria-disabled and says
 * "Saving…" from the press (or the Replace dialog's Replace) until the change that draws the answer: the status, the
 * refusal, or the Replace dialog.
 */
export async function madeCopySaved(page: Page): Promise<void> {
  await workEnded(page.getByTestId('tool-save-taxid-button').and(page.locator(':not([aria-disabled])')));
}
