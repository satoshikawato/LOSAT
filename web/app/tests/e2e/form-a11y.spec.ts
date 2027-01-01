// W8 (line WA, stage 2): the marks of the form and of what shows on hover and focus.
// WA2-AX-05: a field that a refusal of the options names is marked as refused and points to the
// message. WA2-AX-07: the "?" help and the Graphic Summary's popover close with Escape, and the
// help stays while the pointer moves onto it. WA2-AX-09: text boxes, and selects focused with
// the keyboard, have the 2 px outline of the other controls. WA2-AX-14: in forced colours (Windows'
// high contrast), the selected mode, tab and row are marked in a system colour.
import { expect, type Locator, type Page } from '@playwright/test';
import { tabBack, tabForward } from './support/keyboard';
import { test } from './support/test';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { SCORE_BINS } from '../../src/domain/plot-scale';
import { accent, expectAccent, rgba } from './support/colour';
import { focused } from './support/live';
import { chooseRun, openParameters, openSearch, paste, program, submit, waitStatus } from './support/search';

test.setTimeout(120_000);

const REFUSAL = 'argv-validation-message';

/** Expects a control marked as refused, pointing to the refusal's message. */
async function expectRefused(control: Locator, message: string | RegExp): Promise<void> {
  await expect(control).toHaveAttribute('aria-invalid', 'true');
  await expect(control).toHaveAttribute('aria-describedby', REFUSAL);
  await expect(control).toHaveAccessibleDescription(message);
}

/** Expects a control with no mark of a refusal. */
async function expectAccepted(control: Locator): Promise<void> {
  await expect(control).not.toHaveAttribute('aria-invalid');
  await expect(control).not.toHaveAttribute('aria-describedby');
}

// Line WQA's random walk (2026-11-19): the error colour was 4.3:1 on the page's ground under these two
// messages, in the three engines (tests/unit/colour-contrast.test.ts checks the colours themselves).
test('axe finds nothing in a refused Run\'s message and in a refusal of "Additional options"', async ({ page }) => {
  await openSearch(page);
  await submit(page);
  await expect(page.getByTestId('search-message')).toHaveText('Add the query sequences: paste them or open FASTA files.');
  expect(await axeViolations(page, ['[data-testid="search-message"]'])).toEqual([]);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-evalue abc');
  await expect(page.getByTestId('argv-validation')).toHaveText('-evalue is set in the form: Expect threshold');
  expect(await axeViolations(page, ['[data-testid="argv-validation"]'])).toEqual([]);
});

test('a refusal of "Additional options" marks its text box, which points to the message, until it is fixed', async ({ page }) => {
  await openSearch(page);
  await openParameters(page);
  const extra = page.getByTestId('param-extra');
  const validation = page.getByTestId('argv-validation');
  await expectAccepted(extra);
  // The Web's own message about a word typed there: the form's field of the same option is not marked.
  await extra.fill('-evalue abc');
  await expect(validation).toHaveText('-evalue is set in the form: Expect threshold');
  await expectRefused(extra, '-evalue is set in the form: Expect threshold');
  await expectAccepted(page.getByTestId('param-evalue'));
  await expect(page.locator(`#${REFUSAL}`)).toHaveText('-evalue is set in the form: Expect threshold');
  // The engine's refusal of an option typed there.
  await extra.fill('-qcov_hsp_perc 50 -foo');
  // The fake engine and the engine both end with NCBI's two posts (`Unknown argument: "foo"`), after a usage.
  await expect(validation).toContainText('Error: Unknown argument: "foo"');
  await expectRefused(extra, /Error:\s+Unknown argument: "foo"\s*$/);
  // A message about its text.
  await extra.fill("-strand 'plus");
  await expect(validation).toHaveText("Additional options: a quote (') is not closed");
  await expectRefused(extra, "Additional options: a quote (') is not closed");
  // Fixed: no mark.
  await extra.fill('-qcov_hsp_perc 50');
  await expect(validation).toHaveAttribute('data-state', 'ok');
  await expectAccepted(extra);
  await expect(page.locator(`#${REFUSAL}`)).toHaveCount(0);
});

test("a subrange's problem marks the fields that it is about, which point to it", async ({ page }) => {
  await openSearch(page);
  await paste(page, 'subject', `>s1\n${'ACGTACGTAC'.repeat(10)}\n`);
  const start = page.getByTestId('subject-region-start');
  const stop = page.getByTestId('subject-region-stop');
  const problem = page.getByTestId('subject-region-problem');
  const marked = async (field: Locator, text: string) => {
    await expect(field).toHaveAttribute('aria-invalid', 'true');
    await expect(field).toHaveAttribute('aria-describedby', 'subject-region-problem');
    await expect(field).toHaveAccessibleDescription(text);
  };
  await start.fill('5');
  await stop.fill('101');
  await expect(problem).toHaveText('The stop must be between 1 and 100, the length of the record.');
  await marked(stop, 'The stop must be between 1 and 100, the length of the record.');
  await expectAccepted(start);
  await start.fill('x');
  await expect(problem).toHaveText('The start and the stop are whole numbers.');
  await marked(start, 'The start and the stop are whole numbers.');
  await marked(stop, 'The start and the stop are whole numbers.');
  await stop.fill('60');
  await expectAccepted(stop);
  // A start after the stop: both.
  await start.fill('70');
  await expect(problem).toHaveText('The start cannot be larger than the stop.');
  await marked(start, 'The start cannot be larger than the stop.');
  await marked(stop, 'The start cannot be larger than the stop.');
  await start.fill('5');
  await expect(problem).toHaveCount(0);
  await expectAccepted(start);
  await expectAccepted(stop);
});

test("the engine's refusal of a form's value marks the field that holds it, until it is fixed", async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, "the engine's refusals of values need the engine build");
  await openSearch(page);
  await program(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-word_size').selectOption('other');
  const other = page.getByTestId('param-word_size-other');
  await other.fill('3');
  // The engine's argument error: the usage, a line of 72 "=", and NCBI's two posts; the text ends with the second
  // (`Error:  Argument ...`, two spaces).
  const message = /Error:\s+Argument "word_size"\. Illegal value, expected >=4:\s+`3'\s*$/;
  await expect(page.getByTestId('argv-validation')).toHaveText(message);
  await expectRefused(other, message);
  // The text box after "Other" holds the value; the select beside it and the other fields are not marked.
  await expectAccepted(page.getByTestId('param-word_size'));
  await expectAccepted(page.getByTestId('param-evalue'));
  await expectAccepted(page.getByTestId('param-extra'));
  await other.fill('');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await expectAccepted(other);
});

/** The middle of an element, in the viewport's coordinates (those of page.mouse). */
async function middle(locator: Locator): Promise<{ x: number; y: number }> {
  const box = (await locator.boundingBox())!;
  return { x: box.x + box.width / 2, y: box.y + box.height / 2 };
}

/** Expects a point inside the viewport: page.mouse and elementFromPoint reach it only there. */
function expectInViewport(page: Page, point: { x: number; y: number }): void {
  const { width, height } = page.viewportSize()!;
  expect(point.x).toBeGreaterThan(0);
  expect(point.x).toBeLessThan(width);
  expect(point.y).toBeGreaterThan(0);
  expect(point.y).toBeLessThan(height);
}

test('the "?" help closes with Escape wherever the focus is, which stays there', async ({ page }) => {
  await openSearch(page);
  const toggle = page.getByTestId('param-task-help-toggle');
  const help = page.getByTestId('param-task-help');
  // Pointed at while the focus is in the query box: Escape closes it, and the focus stays. (Nothing
  // is pasted: the input's card would move the "?" from under the pointer.)
  await page.getByTestId('query-input').focus();
  await toggle.hover();
  await expect(help).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(help).toHaveCount(0);
  await expect(toggle).toHaveAttribute('aria-expanded', 'false');
  expect(await focused(page)).toBe('query-input');
  // Pointed at again, it opens.
  await page.mouse.move(0, 0);
  await toggle.hover();
  await expect(help).toBeVisible();
  // Pinned by a click, then the focus moves on: Escape closes it, and the focus stays.
  await toggle.click();
  await expect(help).toHaveAttribute('data-pinned', 'true');
  await page.mouse.move(0, 0);
  await tabForward(page);
  const after = await focused(page);
  expect(after).not.toBe('param-task-help-toggle');
  await page.keyboard.press('Escape');
  await expect(help).toHaveCount(0);
  expect(await focused(page)).toBe(after);
  // Reached with the keyboard: Escape closes it, the focus stays on the "?".
  await tabBack(page);
  await expect(toggle).toBeFocused();
  await expect(help).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(help).toHaveCount(0);
  await expect(toggle).toBeFocused();
});

test('the "?" help stays while the pointer moves from the "?" onto it, and goes when the pointer leaves both', async ({ page }) => {
  await openSearch(page);
  const toggle = page.getByTestId('param-task-help-toggle');
  const help = page.getByTestId('param-task-help');
  await toggle.hover();
  await expect(help).toBeVisible();
  // Across the space between them, a few pixels at a time.
  const from = await middle(toggle);
  const to = await middle(help);
  await page.mouse.move(from.x, from.y);
  await page.mouse.move(to.x, to.y, { steps: 12 });
  await expect(help).toBeVisible();
  await expect(help).toHaveAttribute('data-pinned', 'false');
  // Back onto the "?" and onto the help again, then away from both: gone.
  await page.mouse.move(from.x, from.y, { steps: 12 });
  await expect(help).toBeVisible();
  await page.mouse.move(to.x, to.y, { steps: 12 });
  await expect(help).toBeVisible();
  await page.mouse.move(0, 0, { steps: 4 });
  await expect(help).toHaveCount(0);
  await expect(toggle).toHaveAttribute('aria-expanded', 'false');
});

test('two "?" helps are not open by the pointer at once, where one "?" is inside the box around another', async ({ page }) => {
  // The page as it is, with NCBI's helps (line RG item K4i-3a): 960 pixels wide, the "?" of BLASTP's -lcase_masking, in
  // the row under -soft_masking, is inside the box around -soft_masking's "?" and its help, in the three browsers (the
  // other modes alike; at 1280 pixels no "?" is inside another's box).
  await page.setViewportSize({ width: 960, height: 900 });
  await openSearch(page);
  await program(page, 'blastp');
  await openParameters(page);
  const first = page.getByTestId('param-soft_masking-help-toggle');
  const second = page.getByTestId('param-lcase_masking-help-toggle');
  const firstHelp = page.getByTestId('param-soft_masking-help');
  const secondHelp = page.getByTestId('param-lcase_masking-help');
  const helps = page.locator('[role="tooltip"].help');
  // The pointer moves by coordinates, which hold only inside the viewport (elementFromPoint finds
  // nothing outside it): the second "?" is brought into view first, then the pointer goes onto the
  // first with page.mouse, not hover(). In WebKit, a scroll under the resting pointer (here on the
  // "Algorithm parameters" bar) is followed about 0.1 s later by a mousemove of WebKit's own at that
  // place; hover()'s hit-target check took it for its own move, and hover() retried with the first
  // "?" scrolled to the bottom edge, the second below the viewport (Web runs 45391577563, 45397305733).
  await second.scrollIntoViewIfNeeded();
  const from = await middle(first);
  expectInViewport(page, from);
  await page.mouse.move(from.x, from.y);
  await expect(helps).toHaveCount(1);
  await expect(firstHelp).toBeVisible();
  // Across the box of the first help, onto the second "?": a pointer move at a time, so that the
  // two helps are never open together.
  const to = await middle(second);
  expectInViewport(page, to);
  // The premise: the second "?" is inside the box around the first "?" and its help, and the
  // pointer reaches it there (the help does not cover it).
  const boxes = [(await first.boundingBox())!, (await firstHelp.boundingBox())!];
  expect(to.x).toBeGreaterThanOrEqual(Math.min(...boxes.map((b) => b.x)));
  expect(to.x).toBeLessThanOrEqual(Math.max(...boxes.map((b) => b.x + b.width)));
  expect(to.y).toBeGreaterThanOrEqual(Math.min(...boxes.map((b) => b.y)));
  expect(to.y).toBeLessThanOrEqual(Math.max(...boxes.map((b) => b.y + b.height)));
  const reached = await page.evaluate(
    ([x, y]) => document.elementFromPoint(x, y)?.closest('[data-testid]')?.getAttribute('data-testid'),
    [to.x, to.y] as const,
  );
  expect(reached).toBe('param-lcase_masking-help-toggle');
  const steps = 24;
  for (let i = 1; i <= steps; i++) {
    await page.mouse.move(from.x + ((to.x - from.x) * i) / steps, from.y + ((to.y - from.y) * i) / steps);
    expect(await helps.count()).toBeLessThanOrEqual(1);
  }
  await expect(secondHelp).toBeVisible();
  await expect(firstHelp).toHaveCount(0);
  await expect(helps).toHaveCount(1);
  // Back onto the first: the second goes.
  await page.mouse.move(from.x, from.y, { steps });
  await expect(firstHelp).toBeVisible();
  await expect(secondHelp).toHaveCount(0);
  // Away from both: gone.
  await page.mouse.move(0, 0, { steps: 4 });
  await expect(helps).toHaveCount(0);
});

/** A run of the FakeEngine (or the engine) with HSPs on three subjects, shown on the results page. */
async function threeSubjects(page: Page): Promise<void> {
  // Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
  const protein = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWEAVTLGEQ';
  await openSearch(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${protein}\n`);
  await paste(page, 'subject', [1, 2, 3].map((n) => `>s${n} subject ${n}\n${protein.slice(n * 10)}\n`).join(''));
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
}

test("the Graphic Summary's popover closes with Escape, from the pointer and from the keyboard; the focus stays", async ({ page }) => {
  await threeSubjects(page);
  const canvas = page.getByTestId('graphic-canvas');
  const popover = page.getByTestId('graphic-popover');
  await expect(canvas).toHaveAttribute('data-targets', /"hsp"/);
  const targets = JSON.parse((await canvas.getAttribute('data-targets'))!) as { hsp: string; x: number; y: number }[];
  const rows = [...new Set(targets.map((target) => target.y))];
  expect(rows.length).toBeGreaterThan(1);
  const first = targets.find((target) => target.y === rows[0])!;
  const second = targets.find((target) => target.y === rows[1])!;
  // Pointed at, with the focus elsewhere: Escape closes it; the focus stays.
  // (Bars of a row can overlap: the popover shows the HSP that the pointer picks.)
  const before = await focused(page);
  await canvas.hover({ position: { x: first.x, y: first.y } });
  await expect(popover).toBeVisible();
  const pointed = await popover.getAttribute('data-hsp');
  await page.keyboard.press('Escape');
  await expect(popover).toHaveCount(0);
  expect(await focused(page)).toBe(before);
  // A move on the same bar leaves it closed; another HSP opens it.
  await canvas.hover({ position: { x: first.x + 1, y: first.y } });
  await expect(popover).toHaveCount(0);
  await canvas.hover({ position: { x: second.x, y: second.y } });
  await expect(popover).toBeVisible();
  await expect(popover).not.toHaveAttribute('data-hsp', pointed!);
  // From the keyboard, the pointer away: Escape closes it, the focus and the keyboard's HSP stay.
  await page.mouse.move(0, 0);
  await expect(popover).toHaveCount(0);
  await canvas.focus();
  await page.keyboard.press('Home');
  await expect(popover).toBeVisible();
  const hsp = await popover.getAttribute('data-hsp');
  await page.keyboard.press('Escape');
  await expect(popover).toHaveCount(0);
  await expect(canvas).toBeFocused();
  // The summary is drawn again in a narrow window, with no popover to place (it threw: a page error).
  const drawn = Number(await canvas.getAttribute('data-drawn'));
  const size = page.viewportSize()!;
  await page.setViewportSize({ width: 500, height: size.height });
  await canvas.scrollIntoViewIfNeeded();
  await expect.poll(async () => Number(await canvas.getAttribute('data-drawn'))).toBeGreaterThan(drawn);
  await page.setViewportSize(size);
  await expect(popover).toHaveCount(0);
  // The next key that moves to another HSP shows it again.
  await page.keyboard.press('ArrowDown');
  await expect(popover).toBeVisible();
  await expect(popover).not.toHaveAttribute('data-hsp', hsp!);
});

/** Waits until the colour transitions (0.15 s) of the page have ended. */
async function transitionsEnded(page: Page): Promise<void> {
  await page.evaluate(() =>
    Promise.all(document.getAnimations().filter((animation) => animation instanceof CSSTransition).map((animation) => animation.finished.catch(() => {}))),
  );
}

/**
 * The focus mark of the focused element: the best contrast, against the colour behind the element,
 * of its outline or of an opaque ring of its box-shadow at least 2 px wide (0 when it has neither).
 */
async function focusMarkContrast(page: Page): Promise<number> {
  await transitionsEnded(page);
  return page.evaluate(() => {
    const element = document.activeElement as HTMLElement;
    const rgba = (text: string): number[] => (text.match(/[\d.]+/g) ?? []).map(Number);
    const luminance = ([r, g, b]: number[]) =>
      [r!, g!, b!].map((v) => (v / 255 <= 0.03928 ? v / 255 / 12.92 : ((v / 255 + 0.055) / 1.055) ** 2.4)).reduce((sum, v, i) => sum + v * [0.2126, 0.7152, 0.0722][i]!, 0);
    const contrast = (a: number[], b: number[]) => {
      const [x, y] = [luminance(a), luminance(b)].sort((p, q) => q - p);
      return (x! + 0.05) / (y! + 0.05);
    };
    let behind = [255, 255, 255];
    for (let node = element.parentElement; node !== null; node = node.parentElement) {
      const colour = rgba(getComputedStyle(node).backgroundColor);
      if (colour.length === 3 || (colour.length === 4 && colour[3] === 1)) {
        behind = colour.slice(0, 3);
        break;
      }
    }
    const style = getComputedStyle(element);
    const marks: number[][] = [];
    if (style.outlineStyle !== 'none' && parseFloat(style.outlineWidth) >= 2) marks.push(rgba(style.outlineColor));
    for (const shadow of style.boxShadow.split(/,(?![^(]*\))/)) {
      const colour = shadow.match(/rgba?\([^)]*\)/)?.[0];
      const lengths = shadow.replace(/rgba?\([^)]*\)/, '').match(/-?[\d.]+px/g)?.map(parseFloat) ?? [];
      if (colour !== undefined && !shadow.includes('inset') && lengths.length === 4 && lengths[3]! >= 2) marks.push(rgba(colour));
    }
    return Math.max(0, ...marks.filter((m) => m.length === 3 || m[3] === 1).map((m) => contrast(m.slice(0, 3), behind)));
  });
}

test('a text box and a select focused with the keyboard have a mark of 3:1 or more', async ({ page }) => {
  await openSearch(page);
  // Reached with Tab, as a keyboard user reaches them.
  await page.getByTestId('run-losat').focus();
  await tabForward(page);
  expect(await focused(page)).toBe('threads');
  expect(await focusMarkContrast(page)).toBeGreaterThanOrEqual(3);
  await page.getByTestId('query-clear').focus();
  await tabForward(page);
  expect(await focused(page)).toBe('query-input');
  expect(await focusMarkContrast(page)).toBeGreaterThanOrEqual(3);
  await page.getByTestId('job-title').focus();
  await tabBack(page);
  await tabForward(page);
  expect(await focused(page)).toBe('job-title');
  expect(await focusMarkContrast(page)).toBeGreaterThanOrEqual(3);
  // Forced colours (Windows' high contrast) draw no shadows: the mark is an outline there.
  await page.emulateMedia({ forcedColors: 'active' });
  const outline = await page.getByTestId('job-title').evaluate((element) => {
    const style = getComputedStyle(element);
    return `${style.outlineStyle} ${style.outlineWidth}`;
  });
  expect(outline).toBe('solid 2px');
});

/** The computed colour of a system colour (`Highlight`) in the page's colours now. */
async function systemColour(page: Page, name: string): Promise<string> {
  return page.evaluate((colour) => {
    const probe = document.createElement('span');
    probe.style.color = colour;
    document.body.append(probe);
    const value = getComputedStyle(probe).color;
    probe.remove();
    return value;
  }, name);
}

/** The colours and widths that mark a selection: the fill, the top border and the left border. */
async function marks(locator: Locator): Promise<{ fill: string; top: string; left: string }> {
  return locator.evaluate((element) => {
    const style = getComputedStyle(element);
    return { fill: style.backgroundColor, top: style.borderTopColor, left: `${style.borderLeftColor} ${style.borderLeftWidth}` };
  });
}

test('in forced colours, the selected mode, tabs and rows are marked in the system colour of a selection', async ({ page }) => {
  await page.emulateMedia({ forcedColors: 'active', colorScheme: 'dark' });
  await threeSubjects(page);
  const highlight = await systemColour(page, 'Highlight');
  // The tabs: the selected one filled and framed in Highlight, the others not.
  for (const [selected, other] of [
    ['tab-results', 'tab-search'],
    ['results-view-hits', 'results-view-outputs'],
  ] as const) {
    await expect(page.getByTestId(selected)).toHaveAttribute('aria-selected', 'true');
    await transitionsEnded(page);
    expect(await marks(page.getByTestId(selected))).toMatchObject({ fill: highlight, top: highlight });
    const unselected = await marks(page.getByTestId(other));
    expect(unselected.fill).not.toBe(highlight);
    expect(unselected.top).not.toBe(highlight);
  }
  // The Descriptions' and the HSPs' selected rows: a bar of Highlight at the left, the others none.
  for (const table of [page.getByTestId('subject-table'), page.getByTestId('section-alignments').getByTestId('hsp-table')]) {
    await expect(table.locator('.table-row.selected')).toHaveCount(1);
    await transitionsEnded(page);
    const rows = await table
      .locator('.table-row')
      .evaluateAll((elements) =>
        elements.map((row) => ({ selected: row.classList.contains('selected'), left: `${getComputedStyle(row).borderLeftColor} ${getComputedStyle(row).borderLeftWidth}` })),
      );
    expect(rows.filter((row) => row.selected).map((row) => row.left)).toEqual([`${highlight} 4px`]);
    for (const row of rows.filter((row) => !row.selected)) expect(row.left).not.toContain(highlight);
  }
  expect(await page.getByTestId('subject-table').locator('.table-row').count()).toBeGreaterThan(1);
  // The mode on the search page.
  await page.getByTestId('tab-search').click();
  await transitionsEnded(page);
  const mode = (id: string) => page.getByTestId(`program-${id}`).locator('xpath=..');
  expect(await marks(mode('blastp'))).toMatchObject({ fill: highlight, top: highlight });
  const blastn = await marks(mode('blastn'));
  expect(blastn.fill).not.toBe(highlight);
  expect(blastn.top).not.toBe(highlight);
  // The "?" keeps a frame of the text colour (forced colours take its accent fill away).
  const text = await systemColour(page, 'CanvasText');
  const frames = await page
    .locator('.help-toggle')
    .evaluateAll((elements) => elements.filter((element) => element.getClientRects().length > 0).map((element) => `${getComputedStyle(element).borderTopStyle} ${getComputedStyle(element).borderTopColor}`));
  expect(frames.length).toBeGreaterThan(0);
  expect(new Set(frames)).toEqual(new Set([`solid ${text}`]));
});

// Forced colours would paint the keys' swatches in the page's colour; they keep the colours of the bars
// and lines that they name (in every engine: WebKit has no forced colours, so its swatches keep them anyway).
test("in forced colours, the score key of the Graphic Summary and the key of the Dot Plot keep the colours of their marks", async ({ page }) => {
  await page.emulateMedia({ forcedColors: 'active' });
  await threeSubjects(page);
  const bins = await page
    .getByTestId('graphic-legend')
    .locator('.graphic-legend-item')
    .evaluateAll((items) => items.map((item) => ({ bin: Number(item.getAttribute('data-bin')), fill: getComputedStyle(item.querySelector('.graphic-swatch')!).backgroundColor })));
  expect(bins.map(({ bin }) => bin)).toEqual(SCORE_BINS.map((_, bin) => bin));
  for (const { bin, fill } of bins) expect(await rgba(page, fill), SCORE_BINS[bin]!.label).toEqual(await rgba(page, SCORE_BINS[bin]!.color));
  // The Dot Plot is drawn once its section comes near the screen.
  await page.getByTestId('results-dotplot').scrollIntoViewIfNeeded();
  const dotPlot = page.getByTestId('dotplot');
  await expect(dotPlot).toBeVisible();
  const lines = await dotPlot
    .locator('.plot-legend .plot-swatch:not(.plot-swatch-selected)')
    .evaluateAll((swatches) => swatches.map((swatch) => ({ fill: getComputedStyle(swatch).backgroundColor, given: (swatch as HTMLElement).style.backgroundColor })));
  expect(lines.length).toBeGreaterThan(2);
  for (const { fill, given } of lines) expect(await rgba(page, fill)).toEqual(await rgba(page, given));
});

/** The transition durations of the visible elements that `selector` matches. */
async function transitionDurations(page: Page, selector: string): Promise<string[]> {
  return page
    .locator(selector)
    .evaluateAll((elements) => elements.filter((element) => element.getClientRects().length > 0).map((element) => getComputedStyle(element).transitionDuration));
}

// Reduced motion (WCAG 2.3.3): no control or row fades or moves. The rule is the last of styles.css, so
// it also wins over the rules of the same weight that give the drop zones and the rows their own
// transitions.
test('with reduced motion, the controls, the drop zones and the rows have no transitions', async ({ page }) => {
  await page.emulateMedia({ reducedMotion: 'reduce' });
  await threeSubjects(page);
  const still = /^0s(, 0s)*$/;
  for (const selector of ['.table-row', 'button']) {
    const durations = await transitionDurations(page, selector);
    expect(durations.length, selector).toBeGreaterThan(0);
    for (const duration of durations) expect(duration, selector).toMatch(still);
  }
  await page.getByTestId('tab-search').click();
  for (const selector of ['.dropzone', 'textarea', 'select', "input[type='text']", 'button']) {
    const durations = await transitionDurations(page, selector);
    expect(durations.length, selector).toBeGreaterThan(0);
    for (const duration of durations) expect(duration, selector).toMatch(still);
  }
  // Without the preference, the same controls keep their transitions.
  await page.emulateMedia({ reducedMotion: 'no-preference' });
  for (const selector of ['.dropzone', 'textarea']) for (const duration of await transitionDurations(page, selector)) expect(duration, selector).not.toMatch(still);
});

test('the page declares its light colours (color-scheme), also when the system asks for dark ones', async ({ page }) => {
  await page.emulateMedia({ colorScheme: 'dark' });
  await openSearch(page);
  expect(await page.evaluate(() => getComputedStyle(document.documentElement).colorScheme)).toBe('light');
});

// The focus ring of a text box and the Run button's shadow are mixed from the accent, so they follow it.
test('the focus ring of a text box and the shadow of Run are drawn in the accent colour', async ({ page }) => {
  await openSearch(page);
  const accentColour = await accent(page);
  await page.getByTestId('job-title').focus();
  await transitionsEnded(page);
  const shadowColour = (testid: string) =>
    page.getByTestId(testid).evaluate((element) => getComputedStyle(element).boxShadow.match(/(rgba?|color)\([^)]*\)/)![0]);
  expectAccent(await rgba(page, await shadowColour('job-title')), accentColour, 0.25, 'focus ring');
  expectAccent(await rgba(page, await shadowColour('run-losat')), accentColour, 0.3, 'Run');
});
