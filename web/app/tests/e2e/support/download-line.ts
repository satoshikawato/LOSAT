// The line of a file that the page downloads and keeps in this browser: the counts line under a taxonomy ID
// (CountsLine.vue) and an Example set's row (ExampleLine.vue). A step that reads what the line answers waits first for
// the line's own work, which goes through the browser's storage.
import type { Locator } from '@playwright/test';

/**
 * Waits, with no limit of its own (the test's), while the line whose sentence is `sentence` works, and then lets the next
 * expect read the line's answer with its own 5 s: a wrong answer still fails at once, and a line that never ends fails at
 * the test's timeout. The line works while its loader stands before the words: from the press, which shows it before the
 * line's first wait, through a look-up, a download and the read-back of what it saved, or a Delete, until the change that
 * draws the answer (`busy || !answered` in both lines). With `held`, it waits until the line shows those words instead,
 * the state that a step holds the line in (a download whose answer the site holds): what comes before it (a look-up of
 * the saved part, the storage opening the file) is the line's work too.
 * The browser's storage can take longer than an expect's 5 s on a loaded machine: Firefox at load 110-140 took up to
 * 5.3 s for one OPFS operation and 12-14 s to begin a download (line WUX, 2026-12-13), and 7 of 70 runs failed at a step
 * that read the counts line 5 s after a download, a cut or a Delete.
 */
export async function lineSettled(sentence: Locator, held?: RegExp): Promise<void> {
  const answered = sentence.filter({ hasNot: sentence.page().getByTestId('losat-loader') });
  await (held === undefined ? answered : answered.or(sentence.filter({ hasText: held }))).waitFor({ timeout: 0 });
}
