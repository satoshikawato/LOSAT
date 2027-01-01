// W7 (line WA, stage 2): what a screen reader is told and where the keyboard's focus goes.
// WA2-AX-03: a run's status, its end (completed, failed, cancelled), an Example that loads and
// the check of an input are told by live regions that were in the page before (support/live.ts).
// WA2-AX-04: a button that leaves the page, or that cannot be pressed for a moment, does not drop
// the focus to the page's body. WA2-AX-06: n and p on the Dot Plot are told. WA2-AX-08: the
// output texts that scroll are Tab stops, also in WebKit. WA2-AX-13: the hidden file input is not
// a second button.
import { readFileSync } from 'node:fs';
import { expect, type Locator, type Page } from '@playwright/test';
import { tabBack, tabForward } from './support/keyboard';
import { test } from './support/test';
import { exampleById } from '../../src/domain/examples';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE, storageStarted } from './support/browser';
import { fakeEngineOnly } from './support/fake-engine';
import { focused, forget, listen, madeTextTold, told } from './support/live';
import { chooseRun, fasta, openFiles, openParameters, openSearch, paste, pickRun, program, settled, showDotPlot, submit, waitStatus } from './support/search';

test.setTimeout(180_000);

/** Pseudo-random letters (a linear congruential generator): the same in every run. */
function letters(alphabet: string, seed: number, length: number): string {
  let state = seed;
  let out = '';
  for (let i = 0; i < length; i++) {
    state = (Math.imul(state, 1103515245) + 12345) >>> 0;
    out += alphabet[(state >>> 16) % alphabet.length];
  }
  return out;
}
const dna = (seed: number, length: number) => letters('ACGT', seed, length);
const PROTEIN = letters('ACDEFGHIKLMNPQRSTVWY', 7, 90);
/** Three subjects that hold the query: three subjects with HSPs, for the engine and the FakeEngine. */
const THREE_SUBJECTS = [1, 2, 3].map((n) => `>s${n} subject ${n}\n${letters('ACDEFGHIKLMNPQRSTVWY', 100 + n, 20)}${PROTEIN}\n`).join('');

async function start(page: Page): Promise<void> {
  await listen(page);
  await openSearch(page);
}

/** Presses Tab until the element with test ID `testid` has the focus; false if it never does. */
async function tabTo(page: Page, testid: string, most = 60): Promise<boolean> {
  for (let i = 0; i < most; i++) {
    await tabForward(page);
    if ((await focused(page)) === testid) return true;
  }
  return false;
}

/**
 * Presses `key` until the focused `box` has scrolled, as a person presses again when the text did not move.
 * In CI's Chromium (#904), an ArrowRight 17 ms after the Tab that focused the box, before the
 * focus was drawn, left it unscrolled; the machines here scroll on the first press.
 */
async function pressUntilScrolled(page: Page, key: string, box: Locator, side: 'scrollTop' | 'scrollLeft'): Promise<void> {
  await expect(async () => {
    await page.keyboard.press(key);
    expect(await box.evaluate((element, s) => element[s], side)).toBeGreaterThan(0);
  }).toPass({ timeout: 10_000 });
}

test('a run is told as it goes and when it completes, without the elapsed time; the focus stays on Results', async ({ page }) => {
  await start(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', THREE_SUBJECTS);
  await forget(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '1');
  await expect.poll(() => told(page, 'status')).toContainEqual(expect.stringMatching(/^Run 1 completed: \d+ HSPs? on 3 subjects\.$/));
  const texts = await told(page);
  expect(texts).toContainEqual(expect.stringMatching(/^Status: (Preparing|Searching|Organizing results)$/));
  expect(texts.filter((text) => /\d:\d\d/.test(text))).toEqual([]);
  expect(await focused(page)).toBe('results-heading');
  // The tellings of the third subject's made text belong to this first showing, so they end before it is left.
  await madeTextTold(page);
  // A run that the page only shows again (another tab, then back) is not told again.
  await forget(page);
  await page.getByTestId('tab-search').click();
  await page.getByTestId('tab-results').click();
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '1');
  expect(await told(page)).toEqual([]);
});

test('a failed run is told as an alert, with its reason', async ({ page }) => {
  await start(page);
  if (BUILD_HAS_ENGINE) {
    // NCBI's "The average subject length is too short" (results.spec.ts has the same input).
    await program(page, 'tblastx');
    await paste(page, 'query', `>q1\n${dna(7, 300)}\n`);
    await paste(page, 'subject', '>s1 alpha\n');
  } else {
    // The FakeEngine fails a run of an empty query.
    await program(page, 'blastp');
    await openFiles(page, 'query', [{ name: 'empty.fa', text: '' }]);
    await paste(page, 'subject', THREE_SUBJECTS);
  }
  await forget(page);
  await submit(page);
  await waitStatus(page, 1, 'failed');
  // Both runs write a warning before their error, which the run keeps (line WQA's sweep, D3, 2026-11-19), and the
  // output of the command line (outfmt 0: its prolog, or the FakeEngine's marked line; D15, 2026-11-20).
  await expect
    .poll(() => told(page, 'alert'))
    .toContainEqual(expect.stringMatching(/^Run 1 failed: .+ It keeps the outputs written before the error\. It keeps the warnings written before the error\.$/));
});

test('a cancelled run is told; Cancel leaves the focus on the Results heading, and Tab goes on from there', async ({ page }) => {
  await listen(page);
  if (!BUILD_HAS_ENGINE) await page.clock.install();
  await openSearch(page);
  await program(page, 'blastp');
  if (BUILD_HAS_ENGINE) {
    // A proteome against itself: many seconds (search.spec.ts).
    await openFiles(page, 'query', [{ name: 'NZ_CP006932.faa', text: fasta('NZ_CP006932.faa') }]);
    await openFiles(page, 'subject', [{ name: 'NZ_CP006932.faa', text: fasta('NZ_CP006932.faa') }]);
  } else {
    await paste(page, 'query', `>q1\n${PROTEIN}\n`);
    await paste(page, 'subject', THREE_SUBJECTS);
    // The FakeEngine's phases wait on timers: the run stays in progress until the clock goes on.
    await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
  }
  await forget(page);
  await submit(page);
  const cancel = page.getByTestId('run-status-cancel');
  await expect(cancel).toBeVisible();
  await cancel.focus();
  await page.keyboard.press('Enter');
  if (!BUILD_HAS_ENGINE) await page.clock.resume();
  await waitStatus(page, 1, 'cancelled');
  await expect(page.getByTestId('results-status')).toHaveAttribute('data-run-status', 'cancelled');
  await expect.poll(() => told(page, 'status')).toContainEqual('Run 1 was cancelled. A cancelled run keeps no results.');
  expect((await told(page)).filter((text) => /\d:\d\d/.test(text))).toEqual([]);
  expect(await focused(page)).toBe('results-heading');
  // In the order of the page: the button on the heading's line (no run can be saved), then the choice of the run.
  await tabForward(page);
  expect(await focused(page)).toBe('session-open');
  await tabForward(page);
  expect(await focused(page)).toBe('results-run');
  // The heading can take the focus only while it holds it: once the focus moves on, a click on its text focuses nothing,
  // and Shift+Tab after the click goes to the control before it (Firefox went to the page's body from a heading that a
  // click focused).
  const heading = page.getByTestId('results-heading');
  await expect.soft(heading, 'the heading once the focus moved on').not.toHaveAttribute('tabindex');
  const box = (await heading.boundingBox())!;
  await page.mouse.click(box.x + 10, box.y + box.height / 2);
  expect.soft(await focused(page), 'the heading clicked').toBe('BODY');
  await tabBack(page);
  expect.soft(await focused(page), 'Shift+Tab after the heading clicked').toBe('tab-results');
});

test('a run that waits for another run says so when its page opens', fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({ page }) => {
  await listen(page);
  await page.clock.install();
  await openSearch(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', THREE_SUBJECTS);
  // Run 1 stays in progress until the clock goes on; run 2 waits for it.
  await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
  await submit(page);
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-run', '1');
  await page.getByTestId('tab-search').click();
  await forget(page);
  await submit(page);
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-run', '2');
  await expect(page.getByTestId('run-status-phase')).toHaveText('Waiting for run 1');
  await expect.poll(() => told(page, 'status')).toContainEqual('Status: Waiting for run 1');
  await page.clock.resume();
  await waitStatus(page, 1, 'completed');
  await waitStatus(page, 2, 'completed');
});

/** The notice of the text made from the run's archive: the FakeEngine's outfmt 0 holds the alignments of 2 of the 3 subjects. */
const madeNotice = (page: Page) => page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');

/**
 * Runs the query against THREE_SUBJECTS with the page's clock held, and moves the clock on 5 ms at a time until the job
 * that makes the third subject's text from the run's archive is in the queue. The FakeEngine's blast_formatter waits
 * 50 ms on the page's timers (composition.ts) before it writes, so the job is seen before it can end, and it stays
 * until the clock goes on.
 */
async function holdMadeJob(page: Page): Promise<void> {
  await page.clock.install();
  await openSearch(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', THREE_SUBJECTS);
  await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
  await submit(page);
  const made = () =>
    page.evaluate(() => document.querySelector('[data-testid="results-notice"][data-kind="outfmt0-partial"]')?.getAttribute('data-made'));
  for (let step = 0; (await made()) !== 'making'; step++) {
    expect(step, "the job that makes the text from the run's archive is queued within 20 s of the page's clock").toBeLessThan(4000);
    await page.clock.runFor(5);
  }
}

// The Cancel and the Try again of the text made from the run's archive come and go with its job, in the notice and in
// the Alignments of the subject whose text it is. The one that has the focus as it goes (pressed, or Cancel as the job
// ends) leaves the focus on what stays and holds the words of the job (WA2-AX-04): the notice, as a source card keeps
// it when its buttons go (search.spec.ts), or in the Alignments the place of the subject's made text, which the notice
// of why it is not shown, the line of its making, or its outfmt 0 heading fill. Tab goes on from there to the button
// that came in place of the one pressed. The clock holds the job; each check is soft, so that every case is seen.
for (const place of ['notice', 'alignments'] as const) {
  test(`the made text's Cancel and Try again in the ${place} leave the focus on it as they go, pressed or as the job ends (WA2-AX-04)`, fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({
    page,
  }) => {
    await holdMadeJob(page);
    const notice = madeNotice(page);
    // The holder, pinned by its kind among the notices; after it, Tab goes to the first control of the Hits view, or of
    // the subject's Alignments after their place of the made text. Cancel and Try again are pressed with Space in one place
    // each, Enter in the other.
    const ids =
      place === 'notice'
        ? { cancel: 'made-cancel', retry: 'made-retry', next: 'results-view-hits', cancelKey: 'Space', retryKey: 'Enter' }
        : { cancel: 'alignments-cancel', retry: 'alignments-retry', next: 'hsp-sort-rank', cancelKey: 'Enter', retryKey: 'Space' };
    const holder = place === 'notice' ? notice : page.getByTestId('alignments-made');
    const within = place === 'notice' ? notice : page.getByTestId('alignments');
    const cancel = within.getByTestId(ids.cancel);
    const retry = within.getByTestId(ids.retry);
    // The lines that carry the buttons, whose words and the button's are apart on the screen: "… Cancel", "… Try again".
    const making = place === 'notice' ? notice : page.getByTestId('alignments-making');
    const notShown = place === 'notice' ? notice : page.getByTestId('alignments-not-shown');
    if (place === 'alignments') {
      // The third subject in the Alignments: its text is the job's.
      const next = page.getByTestId('alignments-next-subject');
      await next.click();
      await next.click();
      await expect(page.getByTestId('alignments-making')).toBeVisible();
    }

    // Cancel pressed: the job ends as cancelled, and Try again comes in its place.
    await expect(cancel).toBeVisible();
    await expect.soft(making, 'the making line and its Cancel').toContainText(`(blast_formatter)${place === 'notice' ? '.' : '…'} Cancel`);
    // Reached with the keyboard, as a keyboard's user reaches it: Firefox shows the keyboard's ring (:focus-visible) on
    // the place that the button leaves the focus to only after the focus moved by a key, not after a focus by script.
    await cancel.focus();
    await tabBack(page);
    await tabForward(page);
    await expect(cancel).toBeFocused();
    await page.keyboard.press(ids.cancelKey);
    await expect(notice).toHaveAttribute('data-made', 'failed');
    await expect(retry).toBeVisible();
    await expect(cancel).toHaveCount(0);
    await expect.soft(notShown, 'the cancelled line and its Try again').toContainText("from the run's archive was cancelled. Try again");
    await expect.soft(holder, `Cancel pressed (${ids.cancelKey})`).toBeFocused();
    // Its keyboard ring is the browser's own, 2 px off its letters.
    const ring = await holder.evaluate((held) => `${getComputedStyle(held).outlineStyle} ${getComputedStyle(held).outlineOffset}`);
    expect.soft(ring, `the ring of the ${place} that holds the focus`).toBe('auto 2px');
    await tabForward(page);
    expect.soft(await focused(page), 'Tab after Cancel pressed').toBe(ids.retry);

    // Try again pressed: the job is queued again, and its Cancel comes in its place.
    await retry.focus();
    await page.keyboard.press(ids.retryKey);
    await expect(notice).toHaveAttribute('data-made', 'making');
    await expect(cancel).toBeVisible();
    await expect(retry).toHaveCount(0);
    await expect.soft(holder, `Try again pressed (${ids.retryKey})`).toBeFocused();
    await tabForward(page);
    expect.soft(await focused(page), 'Tab after Try again pressed').toBe(ids.cancel);

    // The job ends by itself with the focus on its Cancel. The job is a run in the queue of the runs: it is given the time
    // of a run (waitStatus), as in the first test; under load it took more than the 5 s of a check.
    await cancel.focus();
    await page.clock.resume();
    await expect(notice).toHaveAttribute('data-made', 'ready', { timeout: 120_000 });
    await expect(cancel).toHaveCount(0);
    await expect.soft(holder, 'the job ended').toBeFocused();
    await tabForward(page);
    expect.soft(await focused(page), 'Tab after the job ended').toBe(ids.next);
  });
}

// The notice and the Alignments' place of the made text can take the focus only while they hold the one that their
// button left (WA2-AX-04); otherwise they are text as any other. A mouse click on their text focuses nothing, also while
// they hold the focus, and Shift+Tab after it goes to the control before it (Firefox went to the page's body while a
// click focused them); from the focus that they hold after a button pressed, Shift+Tab goes there too. Each check is
// soft, so that every case is seen.
test('a click on the made text, in the notice or in the Alignments, focuses nothing, and Shift+Tab goes to the control before it (WA2-AX-04)', fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({
  page,
}) => {
  await holdMadeJob(page);
  // The third subject in the Alignments: its text is the job's.
  const next = page.getByTestId('alignments-next-subject');
  await next.click();
  await next.click();
  await expect(page.getByTestId('alignments-making')).toBeVisible();
  const notice = madeNotice(page);
  const inNotice = { name: 'notice', holder: notice, holderId: 'results-notice', before: 'filter-clear' };
  const inAlignments = { name: 'Alignments', holder: page.getByTestId('alignments-made'), holderId: 'alignments-made', before: 'alignments-download' };
  const clickText = async (text: Locator) => {
    await text.scrollIntoViewIfNeeded();
    const box = (await text.boundingBox())!;
    await page.mouse.click(box.x + 30, box.y + box.height / 2);
  };

  for (const [{ name, before }, text] of [
    [inNotice, notice],
    [inAlignments, page.getByTestId('alignments-making')],
  ] as const) {
    await clickText(text);
    expect.soft(await focused(page), `${name}: its text clicked`).toBe('BODY');
    await tabBack(page);
    expect.soft(await focused(page), `${name}: Shift+Tab after its text clicked`).toBe(before);
  }

  // The keyboard presses Cancel or Try again, which leaves the focus on its holder; then Shift+Tab, or a click on the
  // holder's text and Shift+Tab. The holder is text again after either.
  const steps: { name: string; holder: Locator; holderId: string; before: string; button: Locator; text?: Locator }[] = [
    { ...inNotice, button: notice.getByTestId('made-cancel') },
    { ...inAlignments, button: page.getByTestId('alignments-retry') },
    { ...inAlignments, button: page.getByTestId('alignments-cancel'), text: page.getByTestId('alignments-not-shown') },
    { ...inNotice, button: notice.getByTestId('made-retry'), text: notice },
  ];
  for (const { name, holder, holderId, before, button, text } of steps) {
    const how = text === undefined ? 'Shift+Tab' : 'its text clicked, then Shift+Tab';
    await button.focus();
    await page.keyboard.press('Enter');
    await expect(button).toHaveCount(0);
    expect.soft(await focused(page), `${name}: its button pressed (${how})`).toBe(holderId);
    if (text !== undefined) {
      await clickText(text);
      expect.soft(await focused(page), `${name}: its text clicked while it held the focus`).toBe('BODY');
    }
    await tabBack(page);
    expect.soft(await focused(page), `${name}: ${how} from the focus that it held`).toBe(before);
    await expect.soft(holder, `${name}: text again (${how})`).not.toHaveAttribute('tabindex');
  }
});

test('"Clear the filters" leaves with its notice: the focus goes to the tab shown, the next control (WA2-AX-04)', async ({ page }) => {
  await start(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', THREE_SUBJECTS);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await page.getByTestId('filter-subject').fill('no-such-subject');
  await page.getByTestId('filter-apply').click();
  const filteredOut = page.locator('[data-testid="results-notice"][data-kind="filtered-out"]');
  await expect(filteredOut).toBeVisible();
  await filteredOut.getByTestId('results-notice-clear').focus();
  await page.keyboard.press('Enter');
  await expect(filteredOut).toHaveCount(0);
  await expect(page.getByTestId('results-hits')).toBeVisible();
  expect(await focused(page)).toBe('results-view-hits');
  await tabForward(page);
  expect(await focused(page)).toBe('graphic-canvas');
});

// An output made from the run's archive has a line with its Cancel while it is made: under "Download All", or above the
// Outputs view's Download. The line leaves as Cancel is pressed or as the output is made, and the focus on its Cancel
// goes to the button that made the output, "Download All" or Download, and not to the page's body (WA2-AX-04), as the
// line of a FASTA file being made gives it to its Download. Tab goes on from "Download All" to the control after it; the
// Outputs' Download is the page's last control, so Shift+Tab goes to the one before it. The clock holds the job.
for (const place of ['Download All', 'Outputs'] as const) {
  test(`the Cancel of an output being made, ${place === 'Download All' ? 'under "Download All"' : "in the Outputs view"}, leaves the focus on the button that made it, pressed or as the output is made (WA2-AX-04)`, fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({
    page,
  }) => {
    await page.clock.install();
    await openSearch(page);
    await program(page, 'blastp');
    await paste(page, 'query', `>q1\n${PROTEIN}\n`);
    await paste(page, 'subject', THREE_SUBJECTS);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    // The text made from the run's archive is a job in the queue of the runs: it is given the time of a run.
    await expect(madeNotice(page)).toHaveAttribute('data-made', /^(ready|failed)$/, { timeout: 120_000 });
    const ids =
      place === 'Download All'
        ? { button: 'results-download-all', key: 'Enter', step: tabForward, way: 'Tab', next: 'development-build' }
        : { button: 'export-output', key: 'Space', step: tabBack, way: 'Shift+Tab', next: 'outputs-subject-download' };
    const button = page.getByTestId(ids.button);
    // outfmt 5, which the run did not store: made from its archive.
    const make = async () => {
      if (place === 'Download All') {
        await button.click();
        await page.getByTestId('results-download-5').click();
      } else await button.click();
    };
    if (place === 'Outputs') {
      await page.getByTestId('results-view-outputs').click();
      await page.getByTestId('output-format').selectOption('5');
      await expect(page.getByTestId('outputs-not-made')).toBeVisible();
    }
    await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
    const progress = page.getByTestId('format-progress');
    const cancel = page.getByTestId('format-progress-cancel');

    // Cancel pressed.
    await make();
    await expect(progress).toBeVisible();
    await cancel.focus();
    await page.keyboard.press(ids.key);
    await expect(progress).toHaveCount(0);
    expect.soft(await focused(page), `Cancel pressed (${ids.key})`).toBe(ids.button);
    await ids.step(page);
    expect.soft(await focused(page), `${ids.way} after Cancel pressed`).toBe(ids.next);

    // The output is made with the focus on its Cancel: it is saved, and the line leaves.
    await make();
    await expect(progress).toBeVisible();
    await cancel.focus();
    const saved = page.waitForEvent('download');
    await page.clock.resume();
    await saved;
    await expect(progress).toHaveCount(0);
    expect.soft(await focused(page), 'the output made').toBe(ids.button);
    await ids.step(page);
    expect.soft(await focused(page), `${ids.way} after the output made`).toBe(ids.next);
  });
}

// A FASTA file of the Download above the Descriptions (the subjects checked) or of the Alignments' band (the subject
// shown) has a line with its Cancel while it is written, in both places (FastaFileStatus.vue). The line leaves as the
// Cancel is pressed or as the file is saved, and the focus on the Cancel of the place where the file was asked goes to
// that place's Download, with the keyboard's ring, and not to the page's body (WA2-AX-04). The subjects of a search of a
// database (-db) are read by the FakeEngine's blastdbcmd, which waits on the page's timers: the clock holds the file.
for (const place of ['Descriptions', 'Alignments'] as const) {
  test(`the Cancel of a FASTA file being written, ${place === 'Descriptions' ? 'above the Descriptions' : "in the Alignments' band"}, leaves the focus on its Download, pressed or as the file is saved (WA2-AX-04)`, fakeEngineOnly("the FakeEngine's blastdbcmd waits on the page's timers, which the test holds"), async ({
    page,
  }) => {
    await page.clock.install();
    await openSearch(page);
    await program(page, 'blastp');
    await paste(page, 'query', `>q1\n${PROTEIN}\n`);
    await page.getByTestId('subject-source-database').check();
    const files = ['fake.pin', 'fake.phr', 'fake.psq'].map((name) => ({ name, mimeType: 'application/octet-stream', buffer: Buffer.from('p') }));
    await page.getByTestId('subject-db-files-input').setInputFiles(files);
    await expect(page.getByTestId('search-summary-line')).toContainText('database fake');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    // Cancel is pressed with Enter in one place, Space in the other.
    const ids =
      place === 'Descriptions'
        ? { download: 'subject-download', section: 'section-descriptions', key: 'Enter' }
        : { download: 'alignments-download', section: 'section-alignments', key: 'Space' };
    if (place === 'Descriptions') await page.getByTestId('subject-mark-all').check();
    const download = page.getByTestId(ids.download);
    const section = page.getByTestId(ids.section);
    const progress = section.getByTestId('fasta-progress');
    await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
    /** The Download reached with the keyboard, its first item pressed, and Tab to the Cancel of the file's line there. */
    const ask = async () => {
      await download.focus();
      await tabBack(page);
      await tabForward(page);
      await expect(download).toBeFocused();
      await page.keyboard.press('Enter');
      await expect(page.getByTestId(`${ids.download}-menu`)).toBeVisible();
      await tabForward(page);
      await expect(page.getByTestId(`${ids.download}-complete`)).toBeFocused();
      await page.keyboard.press('Enter');
      await expect(progress).toBeVisible();
      await tabForward(page);
      await expect(progress.getByTestId('fasta-progress-cancel')).toBeFocused();
    };
    /** The focus is on the Download of the place, with the keyboard's ring. */
    const onDownload = async (label: string) => {
      expect.soft(await focused(page), label).toBe(ids.download);
      expect.soft(await download.evaluate((button) => button.matches(':focus-visible')), `${label}: the ring`).toBe(true);
    };

    // Cancel pressed: the line leaves, nothing is saved.
    await ask();
    await page.keyboard.press(ids.key);
    await expect(progress).toHaveCount(0);
    await expect(section.getByTestId('fasta-summary')).toHaveCount(0);
    await onDownload(`Cancel pressed (${ids.key})`);

    // The file is saved with the focus on its Cancel: the line leaves.
    await ask();
    const saved = page.waitForEvent('download');
    await page.clock.resume();
    expect((await saved).suggestedFilename()).toMatch(/\.sequences\.fa$/);
    await expect(section.getByTestId('fasta-saved')).toContainText('Saved ');
    await expect(progress).toHaveCount(0);
    await onDownload('the file saved');
  });
}

test("the CSV file of the Descriptions waits for a description that is made from the run's archive, and says so; Cancel ends the file alone, saves nothing, and leaves the focus on its Download", fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({
  page,
}) => {
  await listen(page);
  await holdMadeJob(page);
  const names: string[] = [];
  page.on('download', (download) => names.push(download.suggestedFilename()));
  const section = page.getByTestId('section-descriptions');
  const download = page.getByTestId('subject-download');
  await page.getByTestId('subject-mark-all').check();
  const ask = async () => {
    await download.click();
    await page.getByTestId('subject-download-descriptions').click();
    await expect(section.getByTestId('fasta-progress-phase')).toHaveText('Waiting for the alignments of run 1');
    await expect(section.getByTestId('fasta-progress-far')).toHaveText(/^[12] of 3 records$/);
  };
  await ask();
  await expect(page.getByTestId('section-alignments').getByTestId('fasta-progress')).toBeVisible();
  await forget(page);
  await section.getByTestId('fasta-progress-cancel').focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('fasta-progress')).toHaveCount(0);
  await expect(page.getByTestId('fasta-summary')).toHaveCount(0);
  await expect(page.getByTestId('fasta-problem')).toHaveCount(0);
  await expect(download).toBeFocused();
  // The page still makes the text, which it shows too.
  await expect(madeNotice(page)).toHaveAttribute('data-made', 'making');

  await ask();
  const saved = page.waitForEvent('download');
  await page.clock.resume();
  const file = await saved;
  await expect(section.getByTestId('fasta-saved')).toContainText(`Saved ${file.suggestedFilename()}: 3\u00a0sequences`);
  expect(names).toEqual([file.suggestedFilename()]);
  await expect.poll(() => told(page)).toContainEqual(expect.stringContaining('Cancelled'));
  expect(readFileSync((await file.path())!, 'utf8').split('\r\n').slice(1).map((line) => line.split(',').at(-1))).toEqual(['s1', 's2', 's3', '']);
});

test('"Run LOSAT" that cannot start says why in an alert, and keeps the focus', async ({ page }) => {
  await start(page);
  await program(page, 'blastn');
  await forget(page);
  await page.getByTestId('run-losat').focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('search-message')).toHaveText('Add the query sequences: paste them or open FASTA files.');
  await expect.poll(() => told(page, 'alert')).toContainEqual('Add the query sequences: paste them or open FASTA files.');
  expect(await focused(page)).toBe('run-losat');
});

test("the engine's check of an input, its warnings and a refusal to read it are told", async ({ page }) => {
  await start(page);
  await program(page, 'blastn');
  await forget(page);
  await paste(page, 'query', `>q1\n${dna(3, 60)}\n`);
  await expect.poll(() => told(page, 'status')).toContainEqual(expect.stringContaining('Accepted by the BLASTN engine: 1 record'));
  // Another check that finds the same (the text edited, then another nucleotide mode) is not told again.
  await page.getByTestId('query-input').fill(`>q1\n${dna(3, 90)}\n`);
  await expect(page.getByTestId('query-source-0-summary')).toContainText('90 nt');
  await settled(page, 'query');
  await program(page, 'tblastx');
  await expect(page.getByTestId('query-source-0-check')).toContainText('Accepted by the TBLASTX engine: 1 record');
  expect((await told(page, 'status')).filter((text) => text.includes('Accepted by the'))).toHaveLength(1);
  await program(page, 'blastn');
  await paste(page, 'query', `>p1\n${PROTEIN}\n`);
  await expect
    .poll(() => told(page, 'status'))
    .toContainEqual(expect.stringContaining('1 record looks like protein sequences, but BLASTN reads the query as nucleotide.'));
  // The reader's error before the first record: a run fails with it, as the command line does, so the
  // card warns (line WQA's D10, 2026-11-19; review M-a, 2026-11-20; D28, 2026-11-27).
  await page.getByTestId('query-input').fill(`\uFEFF>q1\n${dna(3, 60)}\n`);
  await expect(page.getByTestId('query-source-0-check')).toHaveAttribute('data-reader-error', '');
  await expect
    .poll(() => told(page, 'status'))
    .toContainEqual(expect.stringContaining('A run that reaches this error fails there, as the command line does: '));
  // A subject that the engine refuses for that error: its card's hint of the byte order mark is told too
  // (review L1, 2026-11-20).
  await paste(page, 'subject', `\uFEFF>s1\n${dna(5, 60)}\n`);
  await expect(page.getByTestId('subject-source-0-check')).toHaveAttribute('data-check', 'refused');
  await expect(page.getByTestId('subject-source-0-mark')).toBeVisible();
  await expect
    .poll(() => told(page, 'status'))
    .toContainEqual(expect.stringMatching(/refuses this input: .*The text starts with a byte order mark \(U\+FEFF\)\./));
});

const SIXTEEN_S = exampleById('refseq-16s-bacteria');

/**
 * The 16S set's host, stubbed at its real address (examples.spec.ts). The body is the set's text,
 * as a proxy that decoded the gzip would give it: the downloader keeps such a body as it is, in a
 * build without the engine too, whose Data worker inflates nothing. Inflating the gzip body of a
 * set is examples.spec.ts's, with the engine's decoders.
 */
const SIXTEEN_S_TEXT = '>NR_102783.2 Bacillus subtilis 16S\nACGTACGTACGTACGTACGT\n>NR_114042.1 Escherichia coli 16S\nACGTTCGTACGTACGTTCGT\n';

async function stubSixteenS(page: Page): Promise<void> {
  await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, (route) =>
    route.fulfill({
      status: 200,
      contentType: 'text/plain',
      headers: {
        'Access-Control-Allow-Origin': '*',
        'Content-Length': String(Buffer.byteLength(SIXTEEN_S_TEXT)),
        'Last-Modified': 'Tue, 27 Oct 2026 12:04:14 GMT',
      },
      body: SIXTEEN_S_TEXT,
    }),
  );
}

test('an Example that loads is told, and its button keeps the focus', async ({ page }) => {
  await stubSixteenS(page);
  await start(page);
  await forget(page);
  const button = page.getByTestId(`example-${SIXTEEN_S.id}`);
  await button.focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('subject-source-0')).toContainText(SIXTEEN_S.fileName);
  await settled(page, 'subject');
  await expect.poll(() => told(page, 'status')).toContainEqual(expect.stringContaining(`Example ${SIXTEEN_S.label} loaded.`));
  expect(await focused(page)).toBe(`example-${SIXTEEN_S.id}`);
});

test('the small example that loads is told by its name, and its button keeps the focus', async ({ page }) => {
  await start(page);
  await forget(page);
  await page.getByTestId('example-small-16s').focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('subject-source-0')).toContainText('16S_rRNA.fasta');
  await settled(page, 'subject');
  const words = async () => (await told(page, 'status')).filter((text) => text.includes('xample'));
  await expect.poll(words).toContainEqual(expect.stringMatching(/^Small example loaded\./));
  expect(await focused(page)).toBe('example-small-16s');
});

test("Delete of an Example's saved copy leaves with the copy; the focus goes to the set's button", async ({ page }) => {
  await stubSixteenS(page);
  await start(page);
  const backend = await storageStarted(page);
  test.skip(backend !== 'opfs', `Delete is offered for a copy saved in this browser (OPFS); this browser keeps the files in ${backend}`);
  await page.getByTestId(`example-${SIXTEEN_S.id}`).click();
  await settled(page, 'subject');
  const remove = page.getByTestId(`example-${SIXTEEN_S.id}-delete`);
  await remove.focus();
  await page.keyboard.press('Enter');
  await expect(remove).toHaveCount(0);
  expect(await focused(page)).toBe(`example-${SIXTEEN_S.id}`);
});

test("an Example's Cancel that leaves as the load ends gives the focus back to the set's button", async ({ page }) => {
  let release: () => void = () => undefined;
  const held = new Promise<void>((resolve) => (release = resolve));
  await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, async (route) => {
    await held;
    await route.fulfill({ status: 200, contentType: 'text/plain', headers: { 'Access-Control-Allow-Origin': '*' }, body: SIXTEEN_S_TEXT });
  });
  await start(page);
  await page.getByTestId(`example-${SIXTEEN_S.id}`).click();
  const cancel = page.getByTestId(`example-${SIXTEEN_S.id}-cancel`);
  await cancel.focus();
  release();
  await expect(cancel).toHaveCount(0);
  await expect(page.getByTestId('subject-source-0')).toContainText(SIXTEEN_S.fileName);
  expect(await focused(page)).toBe(`example-${SIXTEEN_S.id}`);
});

test('"Run a search" of the empty Results tab moves the focus to the Search tab', async ({ page }) => {
  await start(page);
  await page.getByTestId('tab-results').click();
  await page.getByTestId('results-run-a-search').focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('search-panel')).toBeVisible();
  expect(await focused(page)).toBe('tab-search');
});

test('Remove moves the focus to the next input, then to "Open FASTA files…"', async ({ page }) => {
  await start(page);
  await openFiles(page, 'subject', [
    { name: 'a.fa', text: `>a\n${dna(4, 40)}\n` },
    { name: 'b.fa', text: `>b\n${dna(5, 40)}\n` },
  ]);
  await page.getByTestId('subject-source-0-remove').focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('subject-source-1')).toHaveCount(0);
  expect(await focused(page)).toBe('subject-source-0-remove');
  await expect(page.getByTestId('subject-source-0')).toContainText('b.fa');
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('subject-source-0')).toHaveCount(0);
  expect(await focused(page)).toBe('subject-open');
});

test('Dismiss of the notice after the tab was hidden moves the focus to the tab shown', async ({ page }) => {
  await start(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', THREE_SUBJECTS);
  // Hidden as soon as a run is in progress (search.spec.ts), shown again after the report's 1 s.
  await page.evaluate(() => {
    const busy = ['queued', 'preparing', 'running', 'finalizing'].map((status) => `[data-testid^="run-"][data-status="${status}"]`).join(', ');
    const observer = new MutationObserver(() => {
      if (document.querySelector(busy) === null) return;
      observer.disconnect();
      Object.defineProperty(document, 'visibilityState', { get: () => 'hidden', configurable: true });
      document.dispatchEvent(new Event('visibilitychange'));
    });
    observer.observe(document.body, { subtree: true, childList: true, attributes: true, attributeFilter: ['data-status'] });
  });
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await expect.poll(() => page.evaluate(() => document.visibilityState)).toBe('hidden');
  await page.waitForTimeout(1100);
  await page.evaluate(() => {
    Object.defineProperty(document, 'visibilityState', { get: () => 'visible', configurable: true });
    document.dispatchEvent(new Event('visibilitychange'));
  });
  const dismiss = page.getByTestId('resume-dismiss');
  await dismiss.focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('resume-notice')).toHaveCount(0);
  expect(await focused(page)).toBe('tab-results');
});

test('Next on the last subject of the Alignments keeps the focus', async ({ page }) => {
  await start(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', THREE_SUBJECTS);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  const next = page.getByTestId('alignments-next-subject');
  await next.focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('alignments-subject')).toContainText('Subject 2 of 3');
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('alignments-subject')).toContainText('Subject 3 of 3');
  await expect(next).toBeDisabled();
  expect(await focused(page)).toBe('alignments-next-subject');
  // A press of a button that cannot be pressed does nothing.
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('alignments-subject')).toContainText('Subject 3 of 3');
});

test('n and p on the Dot Plot, with its popup closed, tell the HSP selected', async ({ page }) => {
  await start(page);
  // q2 is A, which the subject holds twice: two HSPs (the FakeEngine also writes two HSPs for its second query).
  const a = dna(11, 60);
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${dna(21, 20)}\n>q2\n${a}\n`);
  await paste(page, 'subject', `>s1\n${a}${dna(12, 60)}${a}\n`);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('query-row-1').click();
  await showDotPlot(page);
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-segments', '2');
  await canvas.focus();
  await forget(page);
  const selectedText = async () => ((await page.getByTestId('dotplot-selected').textContent()) ?? '').replace(/\s+/g, ' ').trim();
  for (const key of ['n', 'p']) {
    const before = (await canvas.getAttribute('data-selected')) ?? '';
    await page.keyboard.press(key);
    await expect(canvas).not.toHaveAttribute('data-selected', before);
    await expect(page.getByTestId('dotplot-popup')).toHaveCount(0);
    const selected = await selectedText();
    expect(selected).toMatch(/^Selected: HSP \d+, query /);
    await expect.poll(async () => (await told(page, 'status')).at(-1)).toBe(selected);
  }
});

test('the output text of the Outputs view is a Tab stop and scrolls with the keyboard', async ({ page }) => {
  await start(page);
  await program(page, 'blastp');
  const queries = Array.from({ length: 60 }, (_, i) => `>q${i + 1}\n${letters('ACDEFGHIKLMNPQRSTVWY', 300 + i, 40)}${PROTEIN}\n`).join('');
  await paste(page, 'query', queries);
  await paste(page, 'subject', THREE_SUBJECTS);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('output-format').selectOption('0');
  const output = page.getByTestId('result-output');
  await expect(output).toHaveAttribute('data-shown', '1:0');
  await expect(page.getByRole('region', { name: 'outfmt 0 output' })).toBeVisible();
  await expect(output).toHaveAttribute('tabindex', '0');
  // Between the format select and the text, the run's made inputs (here the pasted query and subject) each have their
  // Download button (line WQA's D22): the text is the Tab stop after them.
  await expect(page.getByTestId('outputs-query-download')).toBeVisible();
  await expect(page.getByTestId('outputs-subject-download')).toBeVisible();
  await page.getByTestId('output-format').focus();
  expect(await tabTo(page, 'result-output', 3)).toBe(true);
  await pressUntilScrolled(page, 'PageDown', output, 'scrollTop');
  expect(await focused(page)).toBe('result-output');
});

test.describe('on a phone', () => {
  test.use({ viewport: { width: 390, height: 844 } });

  test("an HSP's alignment text that scrolls sideways is a Tab stop and scrolls with the keyboard", async ({ page }) => {
    await start(page);
    await program(page, 'blastp');
    await paste(page, 'query', `>q1\n${PROTEIN}\n`);
    await paste(page, 'subject', THREE_SUBJECTS);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    const section = page.getByTestId('detail-section');
    await expect(section).toBeVisible();
    expect(await section.evaluate((element) => element.scrollWidth > element.clientWidth)).toBe(true);
    await expect(section).toHaveAttribute('tabindex', '0');
    await page.getByTestId('results-heading').focus();
    expect(await tabTo(page, 'detail-section')).toBe(true);
    await pressUntilScrolled(page, 'ArrowRight', section, 'scrollLeft');
    expect(await focused(page)).toBe('detail-section');
  });
});

test.describe("at a phone's narrowest width", () => {
  test.use({ viewport: { width: 320, height: 400 } });

  // The box keeps its size when the browser lays out its lines (#2177's full walk, axe's scrollable-region-focusable):
  // it is a Tab stop by the size of its blocks of lines, not only by its own. A box mounted in view is laid out before
  // its first look, so the box has to be mounted far below the view: run 2 writes -outfmt 6 as its own value, on which
  // its Outputs open (each run's Outputs open on the run's own value), and the run picker at the top shows it.
  test('an output that scrolls only sideways, shown away from the view, is a Tab stop once it comes into view', async ({ page, browserName }) => {
    await start(page);
    await program(page, 'blastp');
    await paste(page, 'query', `>q1\n${PROTEIN}\n`);
    await paste(page, 'subject', THREE_SUBJECTS);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await page.getByTestId('tab-search').click();
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-outfmt 6');
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, 2, 'completed');
    await chooseRun(page, 1);
    await page.getByTestId('results-view-outputs').click();
    const output = page.getByTestId('result-output');
    await expect(output).toHaveAttribute('data-shown', '1:0');
    // The run picker, at the top of the page, puts run 2's outfmt 6 in the box far below the view, where the browser
    // does not lay out its lines yet (a block of lines has the width of the box there).
    await page.evaluate(() => window.scrollTo(0, 0));
    await pickRun(page, 2);
    await expect(output).toHaveAttribute('data-shown', '2:6');
    if (browserName === 'chromium') {
      const away = await output.evaluate((box) => ({
        top: Math.round(box.getBoundingClientRect().top),
        view: window.innerHeight,
        scrollWidth: box.scrollWidth,
        clientWidth: box.clientWidth,
      }));
      expect(away.scrollWidth, `its lines are not laid out away from the view: ${JSON.stringify(away)}`).toBeLessThanOrEqual(away.clientWidth + 1);
    }
    await output.scrollIntoViewIfNeeded();
    // Its rows are wider than the box and fewer than the box holds: it scrolls only sideways.
    await expect
      .poll(() => output.evaluate((box) => box.scrollWidth > box.clientWidth + 1 && box.scrollHeight <= box.clientHeight + 1))
      .toBe(true);
    await expect(output).toHaveAttribute('tabindex', '0');
    await expect(page.getByRole('region', { name: 'outfmt 6 output' })).toBeVisible();
    expect(await violations(page)).toEqual([]);
    // The last control before the text: the Download of the pasted subject (the Columns and the Delimiter of outfmt 6
    // come between the format select and the text).
    await page.getByTestId('outputs-subject-download').focus();
    expect(await tabTo(page, 'result-output', 1)).toBe(true);
    await pressUntilScrolled(page, 'ArrowRight', output, 'scrollLeft');
    expect(await focused(page)).toBe('result-output');
  });
});

test('the hidden file input is not a second button beside "Open FASTA files…"; a file still opens', async ({ page }) => {
  await start(page);
  await expect(page.getByRole('button', { name: 'Open query FASTA files' })).toHaveCount(0);
  const tree = await page.getByTestId('query-dropzone').ariaSnapshot();
  expect(tree.split('\n').filter((line) => line.includes('button'))).toEqual(['- button "Open FASTA files…"']);
  await openFiles(page, 'query', [{ name: 'q.fa', text: `>q\n${dna(6, 40)}\n` }]);
  await expect(page.getByTestId('query-source-0')).toContainText('q.fa');
});

test('"Show all" of the Graphic Summary moves the focus to the first subject that it adds', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes HSPs on at most three subjects; "Show all" needs more than 100');
  await start(page);
  const a = dna(11, 60);
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${a}\n`);
  await paste(page, 'subject', Array.from({ length: 120 }, (_, i) => `>s${i + 1}\n${dna(500 + i, 40)}${a}${dna(900 + i, 40)}\n`).join(''));
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  const canvas = page.getByTestId('graphic-canvas');
  await expect(canvas).toHaveAttribute('data-rows', '100');
  // The keyboard reaches the button, as a keyboard user's does. Firefox gives the plot :focus-visible
  // (and so tells its subject) only when the button's focus came from a key, not from focus().
  await canvas.focus();
  await tabForward(page);
  expect(await focused(page)).toBe('graphic-show-all');
  await forget(page);
  await page.keyboard.press('Enter');
  await expect(canvas).toHaveAttribute('data-rows', '120');
  expect(await focused(page)).toBe('graphic-canvas');
  await expect.poll(() => told(page, 'status')).toContainEqual(expect.stringMatching(/^Subject 101 of 120: /));
});

/** The development build's banner (the FakeEngine) is outside the page's landmarks; the engine build has none. */
const NOT_THE_APP = ['[data-testid="fake-engine-banner"]'];

/** axe's violations in the page, once the colours of a tab just chosen have ended their short transition. */
async function violations(page: Page) {
  await page.evaluate(() =>
    Promise.all(document.getAnimations().filter((animation) => animation instanceof CSSTransition).map((animation) => animation.finished)),
  );
  return axeViolations(page, ['body'], NOT_THE_APP);
}

test('axe finds nothing on the pages that these changes touch', async ({ page }) => {
  await start(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await openFiles(page, 'subject', [
    { name: 'a.fa', text: THREE_SUBJECTS },
    { name: 'b.fa', text: `>b\n${dna(5, 40)}\n` },
  ]);
  expect(await violations(page)).toEqual([]);
  const queries = Array.from({ length: 60 }, (_, i) => `>q${i + 1}\n${letters('ACDEFGHIKLMNPQRSTVWY', 300 + i, 40)}${PROTEIN}\n`).join('');
  await paste(page, 'query', queries);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  expect(await violations(page)).toEqual([]);
  await showDotPlot(page);
  expect(await violations(page), 'results-dotplot').toEqual([]);
  for (const [tab, shown] of [
    ['results-view-details', 'run-record'],
    ['results-view-outputs', 'result-output'],
  ] as const) {
    await page.getByTestId(tab).click();
    await expect(page.getByTestId(shown)).toBeVisible();
    if (tab === 'results-view-outputs') {
      await page.getByTestId('output-format').selectOption('0');
      await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', '1:0');
    }
    expect(await violations(page), tab).toEqual([]);
  }
  // A phone's width: the alignment texts scroll sideways.
  await page.setViewportSize({ width: 390, height: 844 });
  await page.getByTestId('results-view-hits').click();
  await expect(page.getByTestId('detail-section')).toBeVisible();
  expect(await violations(page)).toEqual([]);
});
