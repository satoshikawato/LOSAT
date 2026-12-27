// The search page at the widths of phones, tablets and desktops (WCAG 2.1 SC 1.4.10 Reflow: 320 CSS
// px with no sideways scrolling). Line WQA's random walk found the page 2 px wider than a 320 px
// window in Firefox and WebKit: the mode tabs' fieldset was as wide as its content's longest line
// (a fieldset's min-inline-size is min-content), 16 px wider than the search panel, and the names
// "TBLASTN" and "TBLASTX" passed their tabs' borders in the three engines (2026-11-19).
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { checked, described, openFiles, openParameters, openSearch, openToolTab, paste, pickRun, program, waitStatus } from './support/search';
import { test } from './support/test';

const WIDTHS = [320, 330, 340, 350, 359, 360, 390, 768, 1280] as const;

for (const width of WIDTHS) {
  test(`at ${width} px the search page is no wider than the window, and each mode's name fits its tab`, async ({ page }) => {
    await page.setViewportSize({ width, height: 800 });
    await openSearch(page);
    await page.evaluate(() => document.fonts.ready);
    const layout = await page.evaluate(() => {
      const box = (element: Element) => element.getBoundingClientRect();
      const panel = box(document.querySelector('[data-testid="search-panel"]')!);
      const row = box(document.querySelector('[data-testid="program-tabs"]')!);
      const tabs = [...document.querySelectorAll('[data-testid="program-tabs"] label')].map((label) => {
        const text = [...label.childNodes].find((node) => node.nodeType === Node.TEXT_NODE && (node.textContent ?? '').trim() !== '')!;
        const range = document.createRange();
        range.selectNodeContents(text);
        const words = range.getBoundingClientRect();
        const tab = box(label);
        return { name: (text.textContent ?? '').trim(), left: words.left - tab.left, right: tab.right - words.right, size: parseFloat(getComputedStyle(label).fontSize) };
      });
      return {
        page: document.documentElement.scrollWidth,
        window: document.documentElement.clientWidth,
        rowInPanel: row.left >= panel.left - 0.5 && row.right <= panel.right + 0.5,
        tabs,
      };
    });
    expect(layout.page).toBeLessThanOrEqual(layout.window);
    expect(layout.rowInPanel).toBe(true);
    // Each name lies inside its tab's 1 px border.
    for (const tab of layout.tabs) {
      expect(tab.left, `${tab.name} at ${width} px`).toBeGreaterThanOrEqual(0.5);
      expect(tab.right, `${tab.name} at ${width} px`).toBeGreaterThanOrEqual(0.5);
    }
    // From 360 px the tabs keep the type of the narrow layout (0.9em of the panel's 14 px; Firefox keeps
    // sizes in 1/64 px) or the wide one.
    if (width >= 360) for (const tab of layout.tabs) expect(tab.size).toBeCloseTo(width > 800 ? 14 : 12.6, 1);
  });
}

const NARROW_WIDTHS = [320, 390, 768] as const;
const TIP_WIDTHS = [320, 390, 768, 850, 900] as const;
const COUNTS_FIXTURE = 'LOSAT/tests/winmask/counts/mg1655_u9.obinary';

interface HelpTipMeasurement {
  readonly id: string;
  readonly hasPrev: boolean;
  readonly btnLeft: number;
  readonly btnTop: number;
  readonly btnBottom: number;
  readonly prevRight: number;
  readonly prevTop: number;
  readonly prevBottom: number;
  readonly overlapsY: boolean;
  readonly followsX: boolean;
}

/** A control group (`.control-tip`: a control and its "?"; `.radios`) alone in its `.param-control`. */
interface ControlGroupMeasurement {
  readonly id: string;
  readonly width: number;
  readonly wants: number;
  readonly room: number;
}

interface ViewMeasurement {
  readonly scrollWidth: number;
  readonly clientWidth: number;
  readonly tips: readonly HelpTipMeasurement[];
  readonly groups: readonly ControlGroupMeasurement[];
}

/**
 * Checks every visible "?" (`.help-toggle`) on the current view: it shares a line with the content
 * right before it (for a sentence, the last rect of `Range.getClientRects()` over its text; for a
 * control, the control's bounding rect), so no "?" ever starts a line alone. Also measures each
 * control group alone in its `.param-control`: its width, the width of its content on one line
 * (`max-content`), and the row's content width.
 */
async function measureAllHelpTips(page: Page): Promise<ViewMeasurement> {
  return page.evaluate(() => {
    const isVisibleElement = (el: Element): boolean => {
      if (el.classList.contains('visually-hidden')) return false;
      const r = el.getBoundingClientRect();
      return r.width > 0.5 && r.height > 0.5;
    };

    const lastRangeRect = (start: Node, endBefore?: Node): DOMRect | undefined => {
      const range = document.createRange();
      if (endBefore !== undefined) {
        range.setStartBefore(start);
        range.setEndBefore(endBefore);
      } else {
        range.selectNodeContents(start);
      }
      return [...range.getClientRects()].filter((r) => r.width > 0.5 && r.height > 0.5).at(-1);
    };

    const findPrecedingElement = (node: Element): Element | null => {
      let cur: Element | null = node.previousElementSibling;
      while (cur !== null && !isVisibleElement(cur)) cur = cur.previousElementSibling;
      if (cur !== null) return cur;
      const parent = node.parentElement;
      if (parent !== null && parent.classList.contains('control-tip')) {
        return findPrecedingElement(parent);
      }
      return null;
    };

    const tips: HelpTipMeasurement[] = [];
    for (const btn of document.querySelectorAll('.help-toggle')) {
      const br = btn.getBoundingClientRect();
      if (br.width < 0.5 || br.height < 0.5) continue;
      const tip = btn.closest('.help-tip') ?? btn;
      const wrapper = tip.closest('.hint-line, .param-hint-line');

      let prevRect: DOMRect | undefined;
      if (wrapper !== null && wrapper.firstChild !== null && wrapper.firstChild !== tip) {
        prevRect = lastRangeRect(wrapper.firstChild, tip);
      } else {
        const prev = findPrecedingElement(tip);
        if (prev !== null) {
          if (prev.matches('.param-hint, .hint, .file-missing, .file-name')) {
            prevRect = lastRangeRect(prev);
          } else if (prev.matches('.file-pick')) {
            const children = [...prev.children].filter(isVisibleElement);
            const lastChild = children.at(-1);
            if (lastChild !== undefined) {
              prevRect = lastChild.matches('.file-missing, .file-name, .hint')
                ? lastRangeRect(lastChild)
                : lastChild.getBoundingClientRect();
            }
          } else {
            prevRect = prev.getBoundingClientRect();
          }
        }
      }

      const id = btn.getAttribute('data-testid') ?? btn.getAttribute('aria-label') ?? 'help-tip';
      if (prevRect === undefined) {
        tips.push({
          id,
          hasPrev: false,
          btnLeft: br.left,
          btnTop: br.top,
          btnBottom: br.bottom,
          prevRight: 0,
          prevTop: 0,
          prevBottom: 0,
          overlapsY: false,
          followsX: false,
        });
        continue;
      }

      tips.push({
        id,
        hasPrev: true,
        btnLeft: br.left,
        btnTop: br.top,
        btnBottom: br.bottom,
        prevRight: prevRect.right,
        prevTop: prevRect.top,
        prevBottom: prevRect.bottom,
        overlapsY: Math.min(br.bottom, prevRect.bottom) > Math.max(br.top, prevRect.top),
        followsX: br.left >= prevRect.right - 1,
      });
    }

    const groups: ControlGroupMeasurement[] = [];
    for (const row of document.querySelectorAll('.param-control')) {
      const shown = [...row.children].filter(isVisibleElement);
      const group = shown[0];
      if (shown.length !== 1 || !(group instanceof HTMLElement) || !group.matches('.control-tip, .radios')) continue;
      const style = getComputedStyle(row);
      const room =
        row.getBoundingClientRect().width -
        parseFloat(style.paddingLeft) -
        parseFloat(style.paddingRight) -
        parseFloat(style.borderLeftWidth) -
        parseFloat(style.borderRightWidth);
      const width = group.getBoundingClientRect().width;
      const saved = [group.style.width, group.style.maxWidth] as const;
      group.style.width = 'max-content';
      group.style.maxWidth = 'none';
      const wants = group.getBoundingClientRect().width;
      [group.style.width, group.style.maxWidth] = saved;
      groups.push({ id: row.closest('[data-testid]')?.getAttribute('data-testid') ?? 'param-control', width, wants, room });
    }
    return {
      scrollWidth: document.documentElement.scrollWidth,
      clientWidth: document.documentElement.clientWidth,
      tips,
      groups,
    };
  });
}

function expectAllHelpTipsShareLine(measured: ViewMeasurement, context: string, requireAtLeastOne = true): void {
  expect(measured.scrollWidth, `${context}: page should not overflow horizontally`).toBeLessThanOrEqual(measured.clientWidth);
  if (requireAtLeastOne) {
    expect(measured.tips.length, `${context}: expected at least one visible HelpTip`).toBeGreaterThan(0);
  }
  for (const tip of measured.tips) {
    expect(tip.hasPrev, `${context}: no content before ${tip.id}`).toBe(true);
    expect(
      tip.overlapsY,
      `${context}: ${tip.id} should overlap its preceding content vertically (btn ${tip.btnTop.toFixed(1)}..${tip.btnBottom.toFixed(1)} vs prev ${tip.prevTop.toFixed(1)}..${tip.prevBottom.toFixed(1)})`,
    ).toBe(true);
    expect(
      tip.followsX,
      `${context}: ${tip.id} should sit after its preceding content (btnLeft ${tip.btnLeft.toFixed(1)} vs prevRight ${tip.prevRight.toFixed(1)})`,
    ).toBe(true);
  }
  // A control and its "?" wrap only when the whole row is too narrow for them.
  for (const group of measured.groups) {
    expect(
      group.width,
      `${context}: ${group.id} should use the row's width before wrapping (wants ${group.wants.toFixed(1)}, row ${group.room.toFixed(1)})`,
    ).toBeGreaterThanOrEqual(Math.min(group.wants, group.room) - 0.5);
  }
}

/** Checks that the WindowMasker checkbox shares a line with the first line of its label. */
async function expectWmCheckboxSharesLine(page: Page, context: string): Promise<void> {
  const m = await page.evaluate(() => {
    const box = document.getElementById('param-window_masker_db')!.getBoundingClientRect();
    const label = document.getElementById('param-window_masker_db-label')!;
    const range = document.createRange();
    range.selectNodeContents(label);
    const first = [...range.getClientRects()].find((r) => r.width > 0.5 && r.height > 0.5)!;
    return {
      boxTop: box.top,
      boxBottom: box.bottom,
      boxRight: box.right,
      firstLeft: first.left,
      firstTop: first.top,
      firstBottom: first.bottom,
      overlapsY: Math.min(box.bottom, first.bottom) > Math.max(box.top, first.top),
      followsX: first.left >= box.right - 1,
    };
  });
  expect(m.overlapsY, `${context}: WindowMasker checkbox (${m.boxTop.toFixed(1)}..${m.boxBottom.toFixed(1)}) should share a line with its label (${m.firstTop.toFixed(1)}..${m.firstBottom.toFixed(1)})`).toBe(true);
  expect(m.followsX, `${context}: WindowMasker label (${m.firstLeft.toFixed(1)}) should start to the right of its checkbox (${m.boxRight.toFixed(1)})`).toBe(true);
}

async function openWmTab(page: Page): Promise<void> {
  await openToolTab(page, 'windowmasker');
  await described(page, 'wm-panel', 'ready');
}

async function openWmOptions(page: Page): Promise<void> {
  const wmToggle = page.getByTestId('wm-options-toggle');
  if ((await wmToggle.getAttribute('aria-expanded')) !== 'true') await wmToggle.click();
}

async function saveMadeCounts562(page: Page, runNumber: number): Promise<void> {
  await openWmTab(page);
  if (runNumber === 1) {
    await page.getByTestId('wm-fasta-input').fill('>g1\nACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTAACGTTGCAAAGCTTAGGCTA\n');
  }
  await checked(page, 'wm-panel', 'ok');
  await page.getByTestId('wm-run-losat').click();
  await waitStatus(page, runNumber, 'completed', 120_000);
  await pickRun(page, runNumber);
  await page.getByTestId('tool-tab-file-0').click();
  await page.getByTestId('tool-save-taxid-input').fill('562');
  await page.getByTestId('tool-save-taxid-button').click();
}

async function startWithSavedCounts562(page: Page): Promise<void> {
  await page.setViewportSize({ width: 1280, height: 900 });
  await openSearch(page);
  await saveMadeCounts562(page, 1);
  await expect(page.getByTestId('tool-save-status')).toBeVisible({ timeout: 30_000 });
}

async function forWidths(page: Page, widths: readonly number[], check: (width: number) => Promise<void>): Promise<void> {
  for (const width of widths) {
    await page.setViewportSize({ width, height: 844 });
    await page.evaluate(() => document.fonts.ready);
    await check(width);
  }
}

async function attachCountsFixture(page: Page): Promise<void> {
  await page.getByTestId('param-window_masker_db-by').selectOption('file');
  await page.getByTestId('param-window_masker_db-file').setInputFiles({
    name: 'mg1655_u9.obinary',
    mimeType: 'application/octet-stream',
    buffer: readFileSync(join(REPOSITORY, COUNTS_FIXTURE)),
  });
  await expect(page.getByTestId('param-window_masker_db-name')).toBeVisible();
}

async function openBlastnParameters(page: Page): Promise<void> {
  await page.getByTestId('tab-search').click();
  await program(page, 'blastn');
  await openParameters(page);
}

async function fillTaxidMade562(page: Page): Promise<void> {
  await page.getByTestId('param-window_masker_db-taxid').fill('562');
  await expect(page.getByTestId('counts-note')).toContainText(/Made in this (?:browser|tab only)/);
}

async function selectTaxidMade562(page: Page): Promise<void> {
  await page.getByTestId('param-window_masker_db').check();
  await fillTaxidMade562(page);
}

const checkAllTipsAtWidths = (page: Page, label: string, requireAtLeastOne = true): Promise<void> =>
  forWidths(page, TIP_WIDTHS, async (width) =>
    expectAllHelpTipsShareLine(await measureAllHelpTips(page), `${label} at ${width} px`, requireAtLeastOne),
  );

const checkWmCheckboxAtNarrowWidths = (page: Page, label: string): Promise<void> =>
  forWidths(page, NARROW_WIDTHS, (width) => expectWmCheckboxSharesLine(page, `${label} at ${width} px`));

test('at 320, 390 and 768 px the Replace dialog leaves at least 12 px on each side', async ({ page }) => {
  test.setTimeout(180_000);
  await startWithSavedCounts562(page);
  await saveMadeCounts562(page, 2);
  await expect(page.getByTestId('replace-counts-dialog')).toBeVisible();

  await forWidths(page, NARROW_WIDTHS, async (width) => {
    const gaps = await page.evaluate(() => {
      const r = document.querySelector('[data-testid="replace-counts-dialog"]')!.getBoundingClientRect();
      return {
        left: r.left,
        rightInner: window.innerWidth - r.right,
        rightClient: document.documentElement.clientWidth - r.right,
      };
    });
    expect(gaps.left, `Replace dialog left gap at ${width} px`).toBeGreaterThanOrEqual(11.5);
    expect(gaps.rightInner, `Replace dialog right gap (innerWidth) at ${width} px`).toBeGreaterThanOrEqual(11.5);
    expect(gaps.rightClient, `Replace dialog right gap (clientWidth) at ${width} px`).toBeGreaterThanOrEqual(11.5);
  });
  await page.getByTestId('replace-counts-cancel').click();
  await expect(page.getByTestId('replace-counts-dialog')).not.toBeVisible();
});

test('at 320, 390, 768, 850 and 900 px every visible "?" shares a line with its preceding content', async ({ page }) => {
  test.setTimeout(240_000);
  await startWithSavedCounts562(page);
  await checkAllTipsAtWidths(page, 'WindowMasker -mk_counts run page', false);

  await openWmTab(page);
  await page.getByTestId('wm-stage-mk_counts').check();
  await openWmOptions(page);
  await checkAllTipsAtWidths(page, 'WindowMasker Make counts');

  await page.getByTestId('wm-stage-mask').check();
  await openWmOptions(page);
  await checkAllTipsAtWidths(page, 'WindowMasker Mask');

  await page.getByTestId('wm-stage-convert').check();
  await openWmOptions(page);
  await checkAllTipsAtWidths(page, 'WindowMasker Convert counts');

  await openBlastnParameters(page);
  await page.getByTestId('query-input').fill('NM_000001.1');
  await expect(page.getByTestId('query-fetch-row')).toBeVisible();
  if (BUILD_HAS_ENGINE) {
    await page.getByTestId('param-extra').fill('-conffile test.ini');
    await expect(page.getByTestId('param-conffile')).toBeVisible();
  }
  await checkAllTipsAtWidths(page, 'BLASTN WindowMasker unchecked');

  await page.getByTestId('param-window_masker_db').setChecked(true);
  await expect(page.getByTestId('param-window_masker_db-missing')).toBeVisible();
  await checkAllTipsAtWidths(page, 'BLASTN Taxonomy ID empty');

  await fillTaxidMade562(page);
  await checkAllTipsAtWidths(page, 'BLASTN Taxonomy ID made');

  await page.getByTestId('param-window_masker_db-taxid').fill('9606');
  await expect(page.getByTestId('counts-note')).toContainText('Downloads wmasker.obinary for 9606');
  await checkAllTipsAtWidths(page, 'BLASTN Taxonomy ID unsaved');

  await attachCountsFixture(page);
  await checkAllTipsAtWidths(page, 'BLASTN Counts file');
});

// The task's radios and the genetic code selects sit outside "Algorithm parameters"; at 390 px an empty
// second column of `.param-control` took 8 px from them, so BLASTN's last task name wrapped.
test('at 320, 390, 768, 850 and 900 px each mode\'s "?" shares a line and its controls use the row\'s width', async ({ page }) => {
  test.setTimeout(180_000);
  await page.setViewportSize({ width: 1280, height: 844 });
  await openSearch(page);
  for (const id of ['blastn', 'blastp', 'blastx', 'tblastn', 'tblastx', 'psiblast']) {
    await program(page, id);
    await openParameters(page);
    await checkAllTipsAtWidths(page, `${id} search page`);
  }
});

// Review r4 L1 of #2242 (line WUX, 2026-12-23): checked, the PHI pattern's row in Task Selection has the file chosen
// beside the box and, below it, the hint sentence with its "?" on a line of its own, as the WindowMasker counts' row
// has in Algorithm parameters; at 1280 px the sentence had run on after the file.
test('the PHI pattern\'s row, checked: its hint and "?" take a line below the file at every width', async ({ page }) => {
  test.setTimeout(120_000);
  await page.setViewportSize({ width: 1280, height: 844 });
  await openSearch(page);
  await program(page, 'psiblast');
  await page.getByTestId('param-phi_pattern').check();
  await expect(page.getByTestId('param-phi_pattern-missing')).toBeVisible();
  await checkAllTipsAtWidths(page, 'psiblast search page, PHI pattern checked');
  await forWidths(page, [...TIP_WIDTHS, 1280], async (width) => {
    const m = await page.getByTestId('param-phi_pattern-field').evaluate((row) => {
      const control = row.querySelector('.param-control')!;
      const pick = control.querySelector('.file-pick')!.getBoundingClientRect();
      const hint = control.querySelector(':scope > span:has(> .param-hint)')!.getBoundingClientRect();
      return { pickBottom: pick.bottom, hintTop: hint.top, hintLeft: hint.left, rowLeft: control.getBoundingClientRect().left };
    });
    expect(m.hintTop, `PHI hint below the file at ${width} px`).toBeGreaterThanOrEqual(m.pickBottom - 0.5);
    expect(m.hintLeft, `PHI hint starts its own line at ${width} px`).toBeLessThanOrEqual(m.rowLeft + 0.5);
  });
});

test('at 320, 390 and 768 px the WindowMasker row checkbox shares a line with its name', async ({ page }) => {
  test.setTimeout(180_000);
  await startWithSavedCounts562(page);
  await openBlastnParameters(page);
  await checkWmCheckboxAtNarrowWidths(page, 'BLASTN WindowMasker unchecked');

  await selectTaxidMade562(page);
  await checkWmCheckboxAtNarrowWidths(page, 'BLASTN Taxonomy ID made');

  await attachCountsFixture(page);
  await checkWmCheckboxAtNarrowWidths(page, 'BLASTN Counts file');
});

/** The boxes of the visible elements that `selector` matches. */
async function targets(page: Page, selector: string): Promise<{ name: string; width: number; height: number }[]> {
  return page.locator(selector).evaluateAll((elements) =>
    elements
      .map((element) => ({ element, box: element.getBoundingClientRect() }))
      .filter(({ box }) => box.width > 0 && box.height > 0)
      .map(({ element, box }) => ({ name: (element.textContent ?? '').trim().slice(0, 40), width: box.width, height: box.height })),
  );
}

// WCAG 2.2 SC 2.5.8 (Target Size, Minimum): the "?" is a 24 px circle and the small text controls are
// 24 px high at every width. Above 800 px the "?" was 20 px, and the source cards' "First lines" and
// "Records" were as high as their text.
for (const width of [390, 1280] as const) {
  test(`at ${width} px each "?" is a 24 px circle and the small text controls are at least 24 px high`, async ({ page }) => {
    await page.setViewportSize({ width, height: 900 });
    await openSearch(page);
    // Two files: their cards' "First lines" and "Records", and the "Several query inputs" choice.
    await openFiles(page, 'query', [
      { name: 'q1.fa', text: '>q1\nACGTACGTACGTAAACCCGGGTTT\n' },
      { name: 'q2.fa', text: '>q2\nACGTACGTACGTAAACCCGGGTTA\n' },
    ]);
    await openParameters(page);
    const help = await targets(page, '.help-toggle');
    expect(help.length).toBeGreaterThan(5);
    for (const toggle of help) expect([toggle.width, toggle.height], toggle.name).toEqual([24, 24]);
    const small = {
      'button.link': await targets(page, 'button.link'),
      '.mode label': await targets(page, '.mode label'),
      '.subject-source-option': await targets(page, '.subject-source-option'),
      'details > summary': await targets(page, 'details > summary'),
    };
    for (const [selector, found] of Object.entries(small)) {
      expect(found.length, selector).toBeGreaterThan(0);
      for (const target of found) expect(target.height, `${selector} ${target.name}`).toBeGreaterThanOrEqual(24);
    }
    // A choice of "Several query inputs" grows to 24 px only when its line is lower (at 1280 px: 21.3 px
    // to 24); a line of 24 px or more keeps its height (at 390 px: 28.3 px).
    const choices = await page.locator('.mode label').evaluateAll((labels) =>
      labels.map((label) => {
        const element = label as HTMLElement;
        const height = element.getBoundingClientRect().height;
        element.style.minHeight = '0px';
        element.style.paddingBlock = '0px';
        const line = element.getBoundingClientRect().height;
        element.style.minHeight = '';
        element.style.paddingBlock = '';
        return { name: (element.textContent ?? '').trim().slice(0, 40), height, line };
      }),
    );
    for (const choice of choices) expect(choice.height, choice.name).toBeCloseTo(Math.max(24, choice.line), 1);
    await openToolTab(page, 'blast-formatter');
    const formatArchive = await targets(page, '[data-testid="bf-panel"] .bf-radio-option');
    expect(formatArchive.length).toBe(3);
    for (const option of formatArchive) expect(option.height, option.name).toBeGreaterThanOrEqual(24);
    for (const toggle of await targets(page, '[data-testid="bf-panel"] .help-toggle')) expect([toggle.width, toggle.height], toggle.name).toEqual([24, 24]);
  });
}

/** The paragraph that holds `testid`: its height, the height with its links laid out as words of the line, its line
 * height and its links' boxes. */
async function paragraphLines(
  page: Page,
  testid: string,
): Promise<{ height: number; words: number; line: number; links: { top: number; bottom: number; left: number; right: number }[] }> {
  return page.getByTestId(testid).evaluate((anchor) => {
    const paragraph = anchor.closest('p')!;
    const links = [...paragraph.querySelectorAll<HTMLElement>(':scope > button.link')];
    const height = paragraph.getBoundingClientRect().height;
    const styles = links.map((link) => link.getAttribute('style'));
    for (const link of links) link.style.cssText = 'display: inline; min-height: 0; min-width: 0; margin: 0';
    const words = paragraph.getBoundingClientRect().height;
    // cssText, not setAttribute: an attribute set to the value it has does not clear the declarations set above.
    links.forEach((link, index) => {
      link.style.cssText = styles[index] ?? '';
      if (styles[index] === null) link.removeAttribute('style');
    });
    return {
      height,
      words,
      line: parseFloat(getComputedStyle(paragraph).lineHeight),
      links: links.map((link) => {
        const { top, bottom, left, right } = link.getBoundingClientRect();
        return { top, bottom, left, right };
      }),
    };
  });
}

/** Expects the paragraph that holds `testid` to be as high as its text: at least `lines` lines, each one line height
 * high; each of its links as high as its words (whole lines), and no two of its links overlapping. */
async function expectTextLines(page: Page, testid: string, lines: number): Promise<void> {
  const measured = await paragraphLines(page, testid);
  const context = `${testid} ${JSON.stringify(measured)}`;
  expect(measured.links.length, context).toBeGreaterThan(0);
  expect(measured.height, context).toBeCloseTo(measured.words, 1);
  // A line of a 24 px link box was 3.7 to 5.7 px higher; the engines round a line's height to their layout unit.
  const count = Math.round(measured.height / measured.line);
  expect(count, context).toBeGreaterThanOrEqual(lines);
  expect(measured.height, context).toBeCloseTo(count * measured.line, 0);
  for (const link of measured.links) {
    const height = (link.bottom - link.top) / measured.line;
    expect(height, context).toBeCloseTo(Math.max(1, Math.round(height)), 1);
  }
  // Links on consecutive lines may touch (an engine's layout unit apart); a box reaching into the next line's link
  // overlaps it by several pixels.
  measured.links.forEach((one, index) => {
    for (const other of measured.links.slice(index + 1)) {
      const across = Math.min(one.right, other.right) - Math.max(one.left, other.left);
      const down = Math.min(one.bottom, other.bottom) - Math.max(one.top, other.top);
      expect(across > 0.1 && down > 0.1, context).toBe(false);
    }
  });
}

// A link in a sentence is as high as its words (styles.css: the boxes whose lines are lines of text). With a 24 px box
// in the line, the text under "Swap to" moved down 3.7 px when the link came, the lines of the -no_taxid_expansion note
// at 390 px were 18.3, 24 and 24 px high, and with 24 px boxes kept in 18.3 px lines its two links overlapped at 320 px.
test('at 390 and 320 px a link in a sentence is as high as its words: lines keep the text height, links do not overlap', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', '>q1\nACGTACGTACGTAAACCCGGGTTT\n');
  await paste(page, 'subject', `>s1\n${'ACGTACGTAC'.repeat(10)}\n`);
  await page.getByTestId('subject-region-start').fill('60');
  await page.getByTestId('subject-region-stop').fill('5');
  await expect(page.getByTestId('subject-region-swap')).toBeVisible();
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 844 });
    await expectTextLines(page, 'subject-region-swap', 1);
  }

  await page.setViewportSize({ width: 390, height: 844 });
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles([
    { name: 'a5.nin', mimeType: 'application/octet-stream', buffer: Buffer.from('0') },
    { name: 'a5.nhr', mimeType: 'application/octet-stream', buffer: Buffer.from('1') },
    { name: 'a5.nsq', mimeType: 'application/octet-stream', buffer: Buffer.from('2') },
  ]);
  if ((await page.getByTestId('subject-db-filters').getAttribute('open')) === null) await page.getByTestId('subject-db-filters-toggle').click();
  await page.getByTestId('db-filter-no_taxid_expansion').check();
  await openParameters(page);
  await page.getByTestId('param-window_masker_db').check();
  // The taxonomy ID is typed in FASTA mode; back in Database mode it meets -no_taxid_expansion.
  await page.getByTestId('subject-source-fasta').check();
  await page.getByTestId('param-window_masker_db-by').selectOption('taxid');
  await page.getByTestId('param-window_masker_db-taxid').fill('562');
  await page.getByTestId('subject-source-database').check();
  await expect(page.getByTestId('param-window_masker_db-no-taxid-conflict')).toBeVisible();
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 844 });
    await expectTextLines(page, 'param-window_masker_db-use-file', 2);
  }
});
