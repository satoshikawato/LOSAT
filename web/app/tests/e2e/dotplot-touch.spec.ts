// The Dot Plot and the Graphic Summary under a finger (W9: WA2-AX-10, WA2-AX-11), the HSP table's
// Identity and Orientation columns (WA2-OP-01) and the numbers on the axes of a short span
// (WA2-OP-02).
//
// The touch screen is a phone's: hasTouch and a phone's width. A tap is Playwright's touchscreen
// tap, which gives pointer events of type "touch" in all three browsers. A finger that moves is
// Chromium's DevTools Protocol touch events, which also scroll the page as a phone does; Firefox
// and WebKit have no such events here, so there the finger is pointer events of type "touch" sent
// to the plot, which check the plot's own handling (the browser's scrolling is Chromium's test).
// A pinch of two fingers cannot be made here (CDP's pinch gesture did not zoom the page even over
// text, W5): the plot leaves it to the page with touch-action, which the tests read.
import { expect, type CDPSession, type Locator, type Page } from '@playwright/test';
import { test, withStepTime } from './support/test';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { fakeEngineOnly } from './support/fake-engine';
import { RUN_END_TIMEOUT, chooseRun, openParameters, openSearch, paste, program, showDotPlot, submit, task, waitStatus } from './support/search';

test.setTimeout(180_000);

test.beforeEach(async ({ page }) => {
  await openSearch(page);
});

/** Pseudo-random nucleotides (a linear congruential generator, as results.spec.ts's): the same letters in every run. */
function dna(seed: number, length: number): string {
  let state = seed;
  let out = '';
  for (let i = 0; i < length; i++) {
    state = (Math.imul(state, 1103515245) + 12345) >>> 0;
    out += 'ACGT'[(state >>> 16) % 4];
  }
  return out;
}

/** Runs the search set in the form and opens its results. */
async function runAndOpen(page: Page): Promise<void> {
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
}

async function openDotPlot(page: Page): Promise<void> {
  await showDotPlot(page);
}

/** Puts an element in the middle of the window. */
async function centre(locator: Locator): Promise<void> {
  await locator.evaluate((element) => element.scrollIntoView({ block: 'center' }));
  await locator.page().evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
}

/**
 * Puts a plot's canvas, or a table's rows, in the middle of the window and the pointer on it, as a reader's is before they
 * aim, and returns its place: the page keeps it from then on, whatever changes above it (keep-in-place.ts).
 */
async function aimAt(canvas: Locator): Promise<{ x: number; y: number; width: number; height: number }> {
  await centre(canvas);
  const box = (await canvas.boundingBox())!;
  await canvas.page().mouse.move(box.x + box.width / 2, box.y + box.height / 2);
  return (await canvas.boundingBox())!;
}

const view = async (canvas: Locator): Promise<number[]> => (await canvas.getAttribute('data-view'))!.split(',').map(Number);
const scrollY = (page: Page): Promise<number> => page.evaluate(() => window.scrollY);

/** The query and subject of the dot plot tests: one long diagonal HSP that a zoomed-in view can move along. */
const LONG = dna(51, 600);

/** A BLASTN plot of LONG against itself, zoomed in twice, in the middle of the window. */
async function zoomedPlot(page: Page): Promise<Locator> {
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${LONG}\n`);
  await paste(page, 'subject', `>s\n${LONG}\n`);
  await runAndOpen(page);
  await openDotPlot(page);
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-segments', /^[1-9]/);
  const full = (await canvas.getAttribute('data-view'))!;
  await page.getByTestId('dotplot-zoom-in').click();
  await page.getByTestId('dotplot-zoom-in').click();
  await expect(canvas).not.toHaveAttribute('data-view', full);
  await centre(canvas);
  return canvas;
}

// --- WA2-AX-10: a finger moving up or down scrolls the page, not the plot ------------------------------

test.describe('a phone', () => {
  test.use({ hasTouch: true, viewport: { width: 412, height: 839 } });

  test('a finger moving up or down over the dot plot scrolls the page and leaves the plot; one moving sideways moves the plot (touch events)', async ({
    page,
    browserName,
  }) => {
    test.skip(browserName !== 'chromium', "touch events that scroll the page are Chromium's DevTools Protocol's");
    const canvas = await zoomedPlot(page);
    // The plot is the page's last section: room under the page's end, so that a finger moving up over the plot centred
    // in the window has page to scroll.
    await page.evaluate(() => (document.body.style.paddingBottom = '100vh'));
    const cdp = await page.context().newCDPSession(page);

    // Up, in steps of 10 px and of 3 px (W5: both moved the plot by 7 to 10 % of its view), and down.
    for (const [dy, steps] of [
      [-150, 10],
      [-150, 50],
      [150, 50],
    ] as const) {
      await centre(canvas);
      const [before, top] = [await view(canvas), await scrollY(page)];
      const box = (await canvas.boundingBox())!;
      await touchDrag(page, cdp, box.x + box.width / 2, box.y + box.height / 2, 0, dy, steps);
      // The page scrolled; the plot did not move.
      await expect.poll(() => scrollY(page)).not.toBe(top);
      expect(Math.sign((await scrollY(page)) - top), `${dy} px in ${steps} steps`).toBe(-Math.sign(dy));
      expect(await view(canvas), `${dy} px in ${steps} steps`).toEqual(before);
      await expect(page.getByTestId('dotplot-popup')).toHaveCount(0);
    }

    // Sideways: the plot moves along the query, and the page stays.
    await centre(canvas);
    const [before, top] = [await view(canvas), await scrollY(page)];
    const box = (await canvas.boundingBox())!;
    await touchDrag(page, cdp, box.x + box.width / 2, box.y + box.height / 2, -100, 0, 10);
    await expect.poll(async () => (await view(canvas))[0]).toBeGreaterThan(before[0]!);
    const after = await view(canvas);
    expect(after.slice(2)).toEqual(before.slice(2));
    expect(await scrollY(page)).toBe(top);
    // The browser takes a finger moving up or down, and two fingers are left to the page.
    await expect(canvas).toHaveCSS('touch-action', 'pan-y pinch-zoom');
  });

  test('a finger moving up or down over the dot plot leaves the plot; one moving sideways moves it (pointer events of a finger)', async ({
    page,
  }) => {
    const canvas = await zoomedPlot(page);
    const id = await activePointer(page, canvas);
    const start = async () => {
      const box = (await canvas.boundingBox())!;
      return { x: box.width / 2, y: box.height / 2 };
    };
    // Up and down, straight and slanted (a finger is never straight): the browser scrolls the page
    // (touch-action pan-y); the plot does not move, before the browser takes the finger or after.
    for (const [dx, dy] of [
      [0, -3],
      [0, 3],
      [1, -3],
      [-2, 3],
    ] as const) {
      const before = await view(canvas);
      const { x, y } = await start();
      await finger(canvas, id, Array.from({ length: 31 }, (_, i) => [x + i * dx, y + i * dy]));
      await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
      expect(await view(canvas), `${dx}, ${dy} px a step`).toEqual(before);
      await expect(page.getByTestId('dotplot-popup')).toHaveCount(0);
    }
    // Sideways, also slanted: the plot moves with the finger.
    for (const [dx, dy] of [
      [-3, 0],
      [-3, 1],
    ] as const) {
      const before = await view(canvas);
      const { x, y } = await start();
      await finger(canvas, id, Array.from({ length: 31 }, (_, i) => [x + i * dx, y + i * dy]));
      await expect.poll(async () => (await view(canvas))[0], `${dx}, ${dy} px a step`).toBeGreaterThan(before[0]!);
    }
  });

  // --- WA2-AX-11: touch targets ----------------------------------------------------------------------

  test('a tap 12 px from a dot plot line selects it; a mouse click there does not', async ({ page }) => {
    // Two HSPs far apart: A is twice in the subject (as results.spec.ts's dot plot test).
    const a = dna(11, 60);
    await program(page, 'blastn');
    await paste(page, 'query', `>q1\n${dna(21, 20)}\n>q2\n${a}\n`);
    await paste(page, 'subject', `>s1\n${a}${dna(12, 60)}${a}\n`);
    await runAndOpen(page);
    await page.getByTestId('query-row-1').click();
    await openDotPlot(page);
    const canvas = page.getByTestId('dotplot-canvas');
    await expect(canvas).toHaveAttribute('data-segments', '2');
    const selected = (await canvas.getAttribute('data-selected'))!;
    const targets = JSON.parse((await canvas.getAttribute('data-targets'))!) as { hsp: string; ends: number[] }[];
    const target = targets.find((t) => t.hsp !== selected)!;
    // A point 12 px from the line, across it, in the plot (the frame inside the axes' 50 px bands,
    // DotPlot's MARGIN), 30 px or more from every other line (the FakeEngine's two lines cross).
    const [left, top] = [50, 50];
    const [width, height] = (await canvas.getAttribute('data-plot'))!.split('x').map(Number) as [number, number];
    const [ax, ay, bx, by] = target.ends as [number, number, number, number];
    const length = Math.hypot(bx - ax, by - ay);
    const at = [0.5, 0.4, 0.6, 0.3, 0.7, 0.2, 0.8]
      .flatMap((t) => [1, -1].map((side) => ({ x: ax + t * (bx - ax) + (side * 12 * -(by - ay)) / length, y: ay + t * (by - ay) + (side * 12 * (bx - ax)) / length })))
      .find(
        (point) =>
          point.x > left + 2 &&
          point.x < left + width - 2 &&
          point.y > top + 2 &&
          point.y < top + height - 2 &&
          targets.every((other) => other === target || distance(point, other.ends) >= 30),
      )!;
    expect(at, 'a point 12 px from the line and 30 px from the others').toBeDefined();
    expect(distance(at, target.ends)).toBeCloseTo(12, 0);
    await centre(canvas);
    let box = (await canvas.boundingBox())!;

    // The mouse: as before, 8 px.
    await page.mouse.click(box.x + at.x, box.y + at.y);
    await page.waitForTimeout(200);
    await expect(canvas).toHaveAttribute('data-selected', selected);
    await expect(page.getByTestId('dotplot-popup')).toHaveCount(0);

    // A finger: the line is chosen, and its popup opens.
    await page.touchscreen.tap(box.x + at.x, box.y + at.y);
    await expect(canvas).toHaveAttribute('data-selected', target.hsp);
    await expect(page.getByTestId('dotplot-popup')).toHaveAttribute('data-hsp', target.hsp);

    // A tap far from every line closes the popup and keeps the selection.
    await centre(canvas);
    box = (await canvas.boundingBox())!;
    const far = farPoint(box, targets);
    expect(far, 'a point of the canvas 40 px from every line').toBeDefined();
    await page.touchscreen.tap(box.x + far!.x, box.y + far!.y);
    await expect(page.getByTestId('dotplot-popup')).toHaveCount(0);
    await expect(canvas).toHaveAttribute('data-selected', target.hsp);
  });

  test("a tap between two rows of the Graphic Summary chooses the nearer row's HSP; the mouse keeps its row and 4 px", async ({ page }) => {
    // The query's thirds in three subjects, shorter and shorter, so that the rows come in this
    // order: in the engine build each row's bar starts where the one above it ends (the
    // FakeEngine's bars all start at the query's start).
    const [p, q, r] = [dna(61, 80), dna(62, 80), dna(63, 80)];
    await program(page, 'blastn');
    await paste(page, 'query', `>q\n${p}${q}${r}\n`);
    await paste(page, 'subject', `>s1\n${dna(64, 30)}${p}\n>s2\n${q.slice(0, 70)}${dna(65, 30)}\n>s3\n${dna(66, 30)}${r.slice(0, 60)}${dna(67, 30)}\n`);
    await runAndOpen(page);
    const canvas = page.getByTestId('graphic-canvas');
    await expect(canvas).toHaveAttribute('data-rows', '3');
    const bars = JSON.parse((await canvas.getAttribute('data-targets'))!) as Bar[];
    const rowYs = [...new Set(bars.map((bar) => bar.y))].sort((m, n) => m - n);
    expect(rowYs).toHaveLength(3);
    const first = bars.filter((bar) => bar.y === rowYs[0]).sort((m, n) => n.x1 - m.x1)[0]!;
    // Points in the gap between the first and the second row, on both sides of the line between
    // their bands: 6 and 9 px past the right end of the first row's bar, and under its middle.
    const points = [
      { x: first.x1 + 6, y: first.y + 4 },
      { x: first.x1 + 6, y: first.y + 7 },
      { x: first.x1 + 9, y: first.y + 2 },
      { x: first.x, y: first.y + 7 },
    ];
    /**
     * Selects another HSP than `hsp` (with a click on the middle of the last row's bar, which no
     * other bar overlaps), then presses at `point` by `how`; returns the selection before that press.
     */
    const press = async (point: { x: number; y: number }, how: 'tap' | 'click', hsp: string): Promise<string> => {
      const last = bars.filter((bar) => bar.y === rowYs[2]);
      expect(last).toHaveLength(1);
      const other = last[0]!.hsp === hsp ? first : last[0]!;
      for (const [at, by] of [
        [other, 'click'],
        [point, how],
      ] as const) {
        await page.evaluate(() => window.scrollTo(0, 0));
        const box = await aimAt(canvas);
        if (by === 'tap') await page.touchscreen.tap(box.x + at.x, box.y + at.y);
        else await page.mouse.click(box.x + at.x, box.y + at.y);
        if (at === other) await expect(canvas).toHaveAttribute('data-selected', other.hsp);
      }
      return other.hsp;
    };
    let across = 0;
    for (const point of points) {
      // A finger: the bar nearest to it (12 px at most), in its row or the one above or below.
      const near = nearestBar(bars, point, 12);
      expect(near, `a bar within 12 px of ${JSON.stringify(point)}`).toBeDefined();
      if (near!.y !== bandOf(rowYs, point.y)) across++;
      await press(point, 'tap', near!.hsp);
      await expect(canvas, `a tap at ${JSON.stringify(point)}`).toHaveAttribute('data-selected', near!.hsp);
    }
    // In the engine build, a point in one row's band is nearer to the bar of the row below.
    if (BUILD_HAS_ENGINE) expect(across).toBeGreaterThan(0);
    // The mouse picks in the row under it, 4 px beside a bar at most, as before: a click at the
    // points that are further from the bars of their rows chooses nothing.
    let missed = 0;
    for (const point of points) {
      if (bars.some((bar) => bar.y === bandOf(rowYs, point.y) && Math.max(bar.x0 - point.x, point.x - bar.x1, 0) <= 4)) continue;
      missed++;
      const before = await press(point, 'click', nearestBar(bars, point, 12)!.hsp);
      await page.waitForTimeout(300);
      await expect(canvas, `a click at ${JSON.stringify(point)}`).toHaveAttribute('data-selected', before);
    }
    expect(missed).toBeGreaterThanOrEqual(2);
  });

  /** Where the pointer rests: a row that is not the selected one, and how the page tells that a click chose it. */
  interface Aimed {
    /** What the row is in, which stays put. */
    readonly rows: Locator;
    /** The row's middle, in `rows`. */
    readonly at: { readonly x: number; readonly y: number };
    /** The row is chosen, or not. */
    readonly chosen: (yes: boolean) => Promise<void>;
  }
  /** A row of a table: `rows` is its rows' box. */
  const tableRow = async (rows: Locator, row: Locator): Promise<Aimed> => {
    const [outer, inner] = [(await rows.boundingBox())!, (await row.boundingBox())!];
    return {
      rows,
      at: { x: Math.min(inner.width, outer.width) / 2, y: inner.y - outer.y + inner.height / 2 },
      chosen: (yes) => expect(row).toHaveAttribute('aria-selected', String(yes)),
    };
  };
  const AIMED: Readonly<Record<string, (page: Page) => Promise<Aimed>>> = {
    'the Graphic Summary': async (page) => {
      const rows = page.getByTestId('graphic-canvas');
      const third = (JSON.parse((await rows.getAttribute('data-targets'))!) as Bar[]).sort((m, n) => n.y - m.y)[0]!;
      return {
        rows,
        at: third,
        chosen: (yes) => (yes ? expect(rows) : expect(rows).not).toHaveAttribute('data-selected', third.hsp),
      };
    },
    'the Descriptions': (page) => tableRow(page.getByTestId('subject-list'), page.getByTestId('subject-list').getByRole('row').nth(2)),
    'the table of the HSPs': async (page) => {
      // The third subject of the second query has two HSPs from the FakeEngine. Its blast_formatter writes no outfmt 0: the
      // notice says so, and no heading comes above the table (with the engine it does: results.spec.ts).
      await page.getByTestId('query-row-1').click();
      await page.getByTestId('subject-list').getByRole('row').nth(2).click();
      const rows = page.getByTestId('hsp-list');
      await expect(rows.getByRole('row')).toHaveCount(2);
      return tableRow(rows, rows.getByRole('row').nth(1));
    },
  };
  /** What changes in the notice above them while the third subject's text is made from the run's archive. */
  const CHANGES = ['its Cancel leaves', 'its last words come'] as const;
  /** The page at its top cannot scroll up by the line that goes with the Cancel. */
  const AT_TOP = 'its Cancel leaves, the page at its top';
  for (const [what, change] of [
    ...Object.keys(AIMED).flatMap((name) => CHANGES.map((one) => [name, one] as const)),
    ['the Graphic Summary', AT_TOP] as const,
  ]) {
    test(`a click in ${what} chooses the row that the pointer rests on while the notice above changes (${change})`, fakeEngineOnly("the engine build's outfmt 0 holds every subject of so small a run: no text is made from its archive"), async ({ page }) => {
      // The third subject's text is made from the run's archive (the FakeEngine's outfmt 0 holds two). Its job and the reads
      // of what it made are held: the notice's Cancel leaves as the job ends, and its words say how the making ended once
      // the reads are made. One of the two comes while the pointer rests on the row.
      await page.evaluate(() => {
        const w = window as unknown as { __held: Record<string, (() => void)[] | undefined> };
        w.__held = { openToolRun: [], readToolOutputRange: [] };
        const post = Worker.prototype.postMessage as (this: Worker, message: unknown, transfer: Transferable[]) => void;
        Worker.prototype.postMessage = function (this: Worker, message: unknown, transfer: Transferable[]) {
          const send = () => post.call(this, message, transfer);
          const held = w.__held[String((message as { method?: unknown } | null)?.method)];
          if (held !== undefined) held.push(send);
          else send();
        } as typeof Worker.prototype.postMessage;
      });
      const waits = (method: string) => page.evaluate((m) => (window as unknown as { __held: Record<string, unknown[]> }).__held[m]!.length, method);
      const release = (method: string) =>
        page.evaluate((m) => {
          const w = window as unknown as { __held: Record<string, (() => void)[] | undefined> };
          const held = w.__held[m]!;
          delete w.__held[m];
          for (const send of held) send();
        }, method);
      await program(page, 'blastn');
      await paste(page, 'query', `>q1\n${dna(61, 240)}\n>q2\n${dna(60, 240)}\n`);
      await paste(page, 'subject', [62, 63, 64].map((seed) => `>s${seed}\n${dna(seed, 100)}\n`).join(''));
      await runAndOpen(page);
      await expect(page.getByTestId('graphic-canvas')).toHaveAttribute('data-rows', '3');
      const notice = page.locator('[data-testid="results-notice"][data-made]');
      const cancel = notice.getByTestId('made-cancel');
      await expect(notice).toHaveAttribute('data-made', 'making');
      await expect(cancel).toBeVisible();
      await expect.poll(() => waits('openToolRun')).toBeGreaterThan(0);

      const endJob = async () => {
        await release('openToolRun');
        await withStepTime(RUN_END_TIMEOUT, () => expect(cancel).toHaveCount(0, { timeout: RUN_END_TIMEOUT }));
        await expect(notice).toHaveAttribute('data-made', 'making');
        await expect.poll(() => waits('readToolOutputRange')).toBeGreaterThan(0);
      };
      if (change !== 'its last words come') {
        // The notice as wide as leaves its Cancel alone on its last line, whatever the fonts here.
        const alone = await notice.evaluate((element: HTMLElement) => {
          const button = element.querySelector<HTMLElement>('[data-testid="made-cancel"]')!;
          const height = (display: string) => {
            button.style.display = display;
            return element.getBoundingClientRect().height;
          };
          for (let width = Math.floor(element.getBoundingClientRect().width); width > 200; width--) {
            element.style.width = `${width}px`;
            if (height('') > height('none') + 12) {
              button.style.display = '';
              return true;
            }
          }
          return false;
        });
        expect(alone, 'a width that leaves Cancel alone on the last line').toBe(true);
      } else {
        await endJob();
        // So narrow that the last words, about 45 letters longer, are a line longer at least.
        await notice.evaluate((element: HTMLElement) => (element.style.width = '200px'));
      }

      const { rows, at, chosen } = await AIMED[what]!(page);
      await chosen(false);
      let box: { x: number; y: number };
      if (change === AT_TOP) {
        // A window so tall that the plot is in it with the page at its top.
        await page.setViewportSize({ width: 412, height: 2000 });
        await page.evaluate(() => window.scrollTo(0, 0));
        await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
        box = (await rows.boundingBox())!;
      } else box = await aimAt(rows);
      await page.mouse.move(box.x + at.x, box.y + at.y);
      const noticeHeight = async () => (await notice.boundingBox())!.height;
      const height = await noticeHeight();
      if (change === 'its last words come') {
        await release('readToolOutputRange');
        await expect(notice).toHaveAttribute('data-made', 'ready');
        expect((await noticeHeight()) - height, 'the notice is a line longer').toBeGreaterThan(12);
      } else {
        await endJob();
        expect(await noticeHeight(), 'the notice keeps its height while the pointer is there').toBeCloseTo(height, 1);
        if (change === AT_TOP) expect(await scrollY(page)).toBe(0);
      }
      // Pressed where the pointer rests: no move, and no new reading of the row's place.
      await page.mouse.down();
      await page.mouse.up();
      await chosen(true);
      if (change !== 'its last words come') {
        // The pointer and the focus elsewhere: the notice is as high as its words. A tap elsewhere takes both, with no move
        // (a click in the Descriptions leaves both there; one in the Graphic Summary goes to the alignment).
        if (what === 'the Descriptions') await page.getByRole('tab', { name: 'Results' }).tap();
        else {
          await page.evaluate(() => (document.activeElement as HTMLElement | null)?.blur());
          await page.mouse.move(1, 1);
          await page.mouse.move(2, 2);
        }
        await expect.poll(async () => height - (await noticeHeight()), 'a line of the notice went').toBeGreaterThan(12);
      }
    });
  }

  test('a click in the Descriptions chooses the row that the pointer rests on as a FASTA file asked in the Alignments ends', async ({ page }) => {
    // The reading of the file's letters is held: until it is released, the file's line with its Cancel stands above the rows too.
    await page.evaluate(() => {
      const w = window as unknown as { __reads: (() => void)[] | undefined };
      w.__reads = [];
      const post = Worker.prototype.postMessage as (this: Worker, message: unknown, transfer: Transferable[]) => void;
      Worker.prototype.postMessage = function (this: Worker, message: unknown, transfer: Transferable[]) {
        const send = () => post.call(this, message, transfer);
        if (w.__reads !== undefined && (message as { method?: unknown } | null)?.method === 'openResidues') w.__reads.push(send);
        else send();
      } as typeof Worker.prototype.postMessage;
    });
    await program(page, 'blastn');
    await paste(page, 'query', `>q1\n${dna(61, 240)}\n`);
    await paste(page, 'subject', [62, 63, 64].map((seed) => `>s${seed}\n${dna(61, 240).slice(seed, seed + 100)}\n`).join(''));
    await runAndOpen(page);
    await page.getByTestId('alignments-download').click();
    await page.getByTestId('alignments-download-complete').click();
    const lines = page.getByTestId('fasta-progress');
    await expect(lines).toHaveCount(2);
    const { rows, at, chosen } = await AIMED['the Descriptions']!(page);
    await chosen(false);
    const box = await aimAt(rows);
    await page.mouse.move(box.x + at.x, box.y + at.y);
    await expect.poll(() => page.evaluate(() => (window as unknown as { __reads: unknown[] }).__reads.length)).toBeGreaterThan(0);
    await page.evaluate(() => {
      const w = window as unknown as { __reads: (() => void)[] | undefined };
      const held = w.__reads!;
      w.__reads = undefined;
      for (const send of held) send();
    });
    await expect(page.getByTestId('fasta-saved')).toBeVisible();
    await expect(lines).toHaveCount(0);
    await page.mouse.down();
    await page.mouse.up();
    await chosen(true);
  });

  for (const by of ['a click', 'Enter'] as const) {
    test(`${by} on a bar of the Graphic Summary whose alignment was read before goes to the alignment, and the page stays there`, async ({ page }) => {
      const subjects = [dna(62, 80), dna(63, 80), dna(64, 80)];
      await program(page, 'blastn');
      await paste(page, 'query', `>q\n${subjects.join('')}\n`);
      await paste(page, 'subject', subjects.map((letters, i) => `>s${i}\n${letters}\n`).join(''));
      await runAndOpen(page);
      const canvas = page.getByTestId('graphic-canvas');
      await expect(canvas).toHaveAttribute('data-rows', '3');
      const bars = (JSON.parse((await canvas.getAttribute('data-targets'))!) as Bar[]).sort((m, n) => m.y - n.y);
      const [first, , third] = bars as [Bar, Bar, Bar];
      const label = (bar: Bar) => page.getByTestId(`range-${bar.hsp.replace(':', '-')}`).getByTestId('range-label');
      const detail = page.getByTestId('hsp-detail');
      // The first HSP is read as the results open; the third as it is chosen.
      await expect(detail).toHaveAttribute('data-hsp', first.hsp);
      await expect(detail).toHaveAttribute('data-state', 'ready');
      let box = await aimAt(canvas);
      await page.mouse.click(box.x + third.x, box.y + third.y);
      await expect(label(third)).toBeFocused();
      await expect(label(third)).toBeInViewport();
      await expect(detail).toHaveAttribute('data-hsp', third.hsp);
      await expect(detail).toHaveAttribute('data-state', 'ready');

      box = await aimAt(canvas);
      if (by === 'a click') await page.mouse.click(box.x + first.x, box.y + first.y);
      else {
        await canvas.focus();
        for (const key of ['ArrowUp', 'ArrowUp', 'Enter']) await page.keyboard.press(key);
      }
      await expect(canvas).toHaveAttribute('data-selected', first.hsp);
      await expect(label(first)).toBeFocused();
      await expect(detail).toHaveAttribute('data-state', 'ready');
      await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
      await expect(label(first)).toBeInViewport();
      await expect(label(first)).toBeFocused();
    });
  }

  test('a tap on the last 8 px of the Graphic Summary header chooses the first row; a mouse click there, or a tap higher up, chooses nothing', async ({ page }) => {
    const [p, q, r] = [dna(61, 80), dna(62, 80), dna(63, 80)];
    await program(page, 'blastn');
    await paste(page, 'query', `>q\n${p}${q}${r}\n`);
    await paste(page, 'subject', `>s1\n${dna(64, 30)}${p}\n>s2\n${q.slice(0, 70)}${dna(65, 30)}\n>s3\n${dna(66, 30)}${r.slice(0, 60)}${dna(67, 30)}\n`);
    await runAndOpen(page);
    const canvas = page.getByTestId('graphic-canvas');
    await expect(canvas).toHaveAttribute('data-rows', '3');
    const bars = JSON.parse((await canvas.getAttribute('data-targets'))!) as Bar[];
    const rowYs = [...new Set(bars.map((bar) => bar.y))].sort((m, n) => m - n);
    expect(rowYs).toHaveLength(3);
    const first = bars.filter((bar) => bar.y === rowYs[0]).sort((m, n) => n.x1 - m.x1)[0]!;
    const last = bars.filter((bar) => bar.y === rowYs[2]);
    expect(last).toHaveLength(1);
    // The header ends where the first row's band begins: half a row (12 px) above its middle.
    const header = rowYs[0]! - 6;
    // Selects the last row's bar (a click on its middle), then presses at `y` by `how`.
    const press = async (y: number, how: 'tap' | 'click'): Promise<void> => {
      await page.evaluate(() => window.scrollTo(0, 0));
      let box = await aimAt(canvas);
      await page.mouse.click(box.x + last[0]!.x, box.y + last[0]!.y);
      await expect(canvas).toHaveAttribute('data-selected', last[0]!.hsp);
      box = await aimAt(canvas);
      if (how === 'tap') await page.touchscreen.tap(box.x + first.x, box.y + y);
      else await page.mouse.click(box.x + first.x, box.y + y);
    };
    await press(header - 4, 'tap');
    await expect(canvas).toHaveAttribute('data-selected', first.hsp);
    for (const [y, how] of [
      [header - 4, 'click'],
      [header - 12, 'tap'],
    ] as const) {
      await press(y, how);
      await page.waitForTimeout(300);
      await expect(canvas, `a ${how} ${header - y} px above the first row`).toHaveAttribute('data-selected', last[0]!.hsp);
    }
  });

  test('with the Graphic Summary scrolled, a tap on the last 8 px of the header chooses the first row in view, never the row the header hides', async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine has three subjects; 41 rows need 41 subjects');
    // 50 subjects holding the same 60 letters of the query: every bar has the same ends, so only the row decides.
    const query = dna(81, 200);
    const part = query.slice(60, 120);
    const subjects = Array.from({ length: 50 }, (_, i) => `>s${i + 1}\n${dna(1000 + i, 25)}${part}${dna(3000 + i, 25)}\n`).join('');
    await program(page, 'blastn');
    await paste(page, 'query', `>q\n${query}\n`);
    await paste(page, 'subject', subjects);
    await runAndOpen(page);
    const canvas = page.getByTestId('graphic-canvas');
    await expect(canvas).toHaveAttribute('data-rows', '50');
    const targets = async (): Promise<Bar[]> => JSON.parse((await canvas.getAttribute('data-targets'))!) as Bar[];
    const header = Math.min(...(await targets()).map((bar) => bar.y)) - 6;
    // Scrolled by 10 px: the first row's middle is 4 px above the header, and its bar is hidden.
    await page.locator('.graphic-scroll').evaluate((element) => {
      element.scrollTop = 10;
    });
    await expect.poll(async () => (await targets()).some((bar) => bar.y < header)).toBe(true);
    const bars = await targets();
    const hidden = bars.filter((bar) => bar.y < header);
    const shown = bars.filter((bar) => bar.y >= header).sort((m, n) => m.y - n.y);
    expect(hidden).toHaveLength(1);
    // Another row's bar is chosen first (a click), so that the tap changes the selection.
    const other = shown[4]!;
    await centre(canvas);
    let box = (await canvas.boundingBox())!;
    await page.mouse.click(box.x + other.x, box.y + other.y);
    await expect(canvas).toHaveAttribute('data-selected', other.hsp);
    await centre(canvas);
    box = (await canvas.boundingBox())!;
    await page.touchscreen.tap(box.x + shown[0]!.x, box.y + header - 4);
    await expect(canvas).toHaveAttribute('data-selected', shown[0]!.hsp);
  });

  test('the "First lines" and "Records" of an input are 24 px touch targets', async ({ page }) => {
    await program(page, 'blastn');
    await paste(page, 'query', `>q\n${dna(71, 120)}\n`);
    await paste(page, 'subject', `>s\n${dna(72, 120)}\n`);
    for (const summary of await page.locator('[data-testid$="-source-0"] summary').all()) {
      expect((await summary.boundingBox())!.height, (await summary.textContent()) ?? '').toBeGreaterThanOrEqual(24);
    }
    expect(await page.locator('[data-testid$="-source-0"] summary').count()).toBeGreaterThanOrEqual(2);
    const found = await axeViolations(page, ['[data-testid="query-source-0"]', '[data-testid="subject-source-0"]']);
    expect(found.filter((violation) => violation.id === 'target-size')).toEqual([]);
  });
});

/** A point of the canvas 40 px or more from every line, or undefined. */
function farPoint(box: { width: number; height: number }, targets: readonly { ends: number[] }[]): { x: number; y: number } | undefined {
  for (let y = 10; y < box.height - 10; y += 5) {
    for (let x = 10; x < box.width - 10; x += 5) if (targets.every((t) => distance({ x, y }, t.ends) >= 40)) return { x, y };
  }
  return undefined;
}

/** A bar of the Graphic Summary in CSS pixels of its canvas: its HSP, the middle, the ends and the row's y. */
interface Bar {
  readonly hsp: string;
  readonly x: number;
  readonly y: number;
  readonly x0: number;
  readonly x1: number;
}

/** The y of the row whose band (12 px, its bar in the middle) holds `y`. */
function bandOf(rowYs: readonly number[], y: number): number | undefined {
  return rowYs.find((row) => y >= row - 6 && y < row + 6);
}

/** The bar (6 px high) nearest to a point, `reach` px away at most. */
function nearestBar(bars: readonly Bar[], point: { x: number; y: number }, reach: number): Bar | undefined {
  let best: Bar | undefined;
  let bestDistance = reach;
  for (const bar of bars) {
    const dx = Math.max(bar.x0 - point.x, point.x - bar.x1, 0);
    const dy = Math.max(Math.abs(point.y - bar.y) - 3, 0);
    const d = Math.hypot(dx, dy);
    if (d <= bestDistance) [best, bestDistance] = [bar, d];
  }
  return best;
}

/** The distance from a point to a line from (ax, ay) to (bx, by). */
function distance(point: { x: number; y: number }, [ax, ay, bx, by]: readonly number[]): number {
  const [dx, dy] = [bx! - ax!, by! - ay!];
  const t = dx === 0 && dy === 0 ? 0 : Math.max(0, Math.min(1, ((point.x - ax!) * dx + (point.y - ay!) * dy) / (dx * dx + dy * dy)));
  return Math.hypot(point.x - (ax! + t * dx), point.y - (ay! + t * dy));
}

/** A finger of the DevTools Protocol: down at (x, y) of the window, moved by (dx, dy) in `steps` steps a frame apart, and up. */
async function touchDrag(page: Page, cdp: CDPSession, x: number, y: number, dx: number, dy: number, steps: number): Promise<void> {
  await cdp.send('Input.dispatchTouchEvent', { type: 'touchStart', touchPoints: [{ x, y }] });
  for (let i = 1; i <= steps; i++) {
    await cdp.send('Input.dispatchTouchEvent', { type: 'touchMove', touchPoints: [{ x: x + (dx * i) / steps, y: y + (dy * i) / steps }] });
    await page.waitForTimeout(16);
  }
  await cdp.send('Input.dispatchTouchEvent', { type: 'touchEnd', touchPoints: [] });
  await page.waitForTimeout(400);
}

/**
 * The ID of a pointer that the browser has (its mouse): a pointer event sent by a script for a
 * pointer the browser does not have makes setPointerCapture throw.
 */
async function activePointer(page: Page, canvas: Locator): Promise<number> {
  const seen = canvas.evaluate(
    (element) => new Promise<number>((resolve) => element.addEventListener('pointermove', (event) => resolve((event as PointerEvent).pointerId), { once: true })),
  );
  const box = (await canvas.boundingBox())!;
  await page.mouse.move(box.x + 2, box.y + 2);
  await page.mouse.move(box.x + 4, box.y + 3);
  return seen;
}

/** A finger as pointer events of type "touch" sent to the canvas: down at the first point (in CSS pixels of the canvas), moved through the others, up at the last. */
async function finger(canvas: Locator, pointerId: number, points: readonly (readonly [number, number])[]): Promise<void> {
  await canvas.evaluate(
    (element, [id, path]) => {
      const rect = element.getBoundingClientRect();
      const send = (type: string, [x, y]: readonly [number, number], buttons: number) =>
        element.dispatchEvent(
          new PointerEvent(type, {
            pointerId: id,
            pointerType: 'touch',
            isPrimary: true,
            clientX: rect.left + x,
            clientY: rect.top + y,
            buttons,
            bubbles: true,
            cancelable: true,
          }),
        );
      send('pointerdown', path[0]!, 1);
      for (const point of path.slice(1)) send('pointermove', point, 1);
      send('pointerup', path.at(-1)!, 0);
    },
    [pointerId, points] as const,
  );
}

// --- WA2-OP-01: the HSP table's Identity and Orientation ---------------------------------------------

for (const width of [1280, 375]) {
  test(`at ${width} px, the HSP table shows Identity and Orientation whole: 100.000 (with the engine) and "Not in the record"`, async ({ page }) => {
    await page.setViewportSize({ width, height: 900 });
    // A one-letter BLASTN HSP (results.spec.ts's): its record has no orientation, and its identity is 100.000 with the
    // engine (FAKE with the FakeEngine).
    const qIdx = BUILD_HAS_ENGINE ? 0 : 2;
    await program(page, 'blastn');
    await task(page, 'blastn');
    await openParameters(page);
    await page.getByTestId('param-word_size').selectOption('other');
    await page.getByTestId('param-word_size-other').fill('4');
    await paste(page, 'query', BUILD_HAS_ENGINE ? '>q\nTAGGACGG\n' : '>q1\nACGTACGTACGT\n>q2\nACGTACGTACGT\n>q\nTAGGACGG\n');
    await paste(page, 'subject', '>s\nYCAYAANTNCRGYACT\n');
    await runAndOpen(page);
    if (!BUILD_HAS_ENGINE) await page.getByTestId(`query-row-${qIdx}`).click();
    await page.getByTestId('results-view-hits').click();
    const table = page.getByTestId('section-alignments').getByTestId('hsp-table');
    const single = table.locator('[data-testid^="hsp-row-"][data-orientation="unknown"]');
    await expect(single).toHaveCount(1);
    await expect(single).toBeVisible();
    await expect(single.locator('[data-field="orientation"]')).toHaveText('Not in the record');
    if (BUILD_HAS_ENGINE) await expect(single.locator('[data-field="pident"]')).toHaveText('100.000');
    // The cells of the two columns: no text is cut. Identity is as wide as the widest of the
    // identities listed and of its header's words (useColumnWidths; on a wide screen at least 8ch),
    // so its widest text is checked where it is listed: here with the engine, and with the
    // FakeEngine (which writes FAKE here) by results.spec.ts's test of NCBI's wide outfmt 6 values
    // at 1280 and 390 px.
    const cut = await single.evaluate((row) =>
      [...row.querySelectorAll<HTMLElement>('[data-field="pident"], [data-field="orientation"]')]
        .filter((cell) => cell.scrollWidth > cell.clientWidth)
        .map((cell) => `${cell.dataset['field']} "${cell.textContent}" ${cell.scrollWidth} > ${cell.clientWidth}`),
    );
    expect(cut).toEqual([]);
  });
}

// --- WA2-OP-02: numbers on the axes of a short span -------------------------------------------------

/** The tick labels that the dot plot drew on its query and subject axes. */
async function tickLabels(canvas: Locator): Promise<[string[], string[]]> {
  return JSON.parse((await canvas.getAttribute('data-ticks')) ?? '[[],[]]') as [string[], string[]];
}

test('the dot plot numbers both axes of a view shorter than 100 letters: a short pair', async ({ page }) => {
  // Two short sequences (8 against 16 letters, results.spec.ts's HSP of one letter), whole.
  const qIdx = BUILD_HAS_ENGINE ? 0 : 2;
  await program(page, 'blastn');
  await task(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-word_size').selectOption('other');
  await page.getByTestId('param-word_size-other').fill('4');
  await paste(page, 'query', BUILD_HAS_ENGINE ? '>q\nTAGGACGG\n' : '>q1\nACGTACGTACGT\n>q2\nACGTACGTACGT\n>q\nTAGGACGG\n');
  await paste(page, 'subject', '>s\nYCAYAANTNCRGYACT\n');
  await runAndOpen(page);
  if (!BUILD_HAS_ENGINE) await page.getByTestId(`query-row-${qIdx}`).click();
  await openDotPlot(page);
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-view', '0,8,0,16');
  // Steps of 2 letters on the query's 8, of 5 on the subject's 16 (blast2dotplot.py's 100 gave each axis its 0 only).
  await expect.poll(() => tickLabels(canvas)).toEqual([
    ['0', '2', '4', '6', '8'],
    ['0', '5', '10', '15'],
  ]);
});

test('Zoom to a short HSP of a 600-letter pair gives a view of 100 letters or fewer, with numbers on both axes', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, "the FakeEngine's HSPs do not follow the sequences");
  // 30 letters of the query inside a subject of 430: one HSP of 30 letters.
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${LONG}\n`);
  await paste(page, 'subject', `>s\n${dna(91, 200)}${LONG.slice(300, 330)}${dna(92, 200)}\n`);
  await runAndOpen(page);
  await openDotPlot(page);
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-view', '0,600,0,430');
  const rows = page.getByTestId('section-alignments').getByTestId('hsp-list').locator('[data-testid^="hsp-row-"]');
  await expect(rows).toHaveCount(1);
  await rows.click();
  await page.getByTestId('dotplot-zoom-hsp').click();
  await expect(canvas).not.toHaveAttribute('data-view', '0,600,0,430');
  const [x0, x1, y0, y1] = await view(canvas);
  expect(x1! - x0!, 'the query axis').toBeLessThanOrEqual(100);
  expect(y1! - y0!, 'the subject axis').toBeLessThanOrEqual(100);
  await expect.poll(async () => (await tickLabels(canvas)).map((labels) => labels.length >= 2)).toEqual([true, true]);
});

test('the dot plot numbers both axes of a view zoomed to under 100 letters, and keeps blast2dotplot.py\'s ticks above 100', async ({ page }) => {
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${LONG}\n`);
  await paste(page, 'subject', `>s\n${LONG}\n`);
  await runAndOpen(page);
  await openDotPlot(page);
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-view', '0,600,0,600');
  // The whole 600 letters: blast2dotplot.py's 100 a major tick.
  await expect.poll(async () => (await tickLabels(canvas))[0]).toEqual(['0', '100', '200', '300', '400', '500', '600']);
  // Zoomed in to 600 / 1.5^n letters: under 100 from n = 5 (79 letters) on, under 20 at n = 9 (16)
  // and 10 (10.4). Above 100 letters, the steps stay blast2dotplot.py's (100 a major tick up to 1000).
  for (let n = 1; n <= 10; n++) {
    const before = (await canvas.getAttribute('data-view'))!;
    await page.getByTestId('dotplot-zoom-in').click();
    await expect(canvas).not.toHaveAttribute('data-view', before);
    const [x0, x1, y0, y1] = await view(canvas);
    const labels = await tickLabels(canvas);
    const span = x1! - x0!;
    const says = (axis: number) => `${n}: ${axis === 0 ? `query ${x0}–${x1}` : `subject ${y0}–${y1}`}: ${labels[axis]!.join(' ')}`;
    for (const axis of [0, 1]) {
      if (span <= 100) expect(labels[axis]!.length, says(axis)).toBeGreaterThanOrEqual(2);
      else expect(labels[axis]!.map((label) => Number(label.replace(/,/g, '')) % 100), says(axis)).toEqual(labels[axis]!.map(() => 0));
    }
  }
});

// main.ts loads plots.css before styles.css, which wins their ties of equal specificity: the tool band keeps styles.css's
// 8 px under it (.tool-band over .plot-tools) and the popup's heading the Hits view's (.hits-view h4 over .plot-popup h4),
// also now that the Results tab's code loads after the page's first paint.
test("the dot plot's tool band and its popup's heading keep the page's styles", async ({ page }) => {
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${LONG}\n`);
  await paste(page, 'subject', `>s\n${LONG}\n`);
  await runAndOpen(page);
  await openDotPlot(page);
  await expect(page.getByTestId('results-dotplot').locator('.plot-tools')).toHaveCSS('margin-bottom', '8px');
  const canvas = page.getByTestId('dotplot-canvas');
  const targets = JSON.parse((await canvas.getAttribute('data-targets'))!) as { x: number; y: number }[];
  await canvas.click({ position: { x: targets[0]!.x, y: targets[0]!.y } });
  const heading = page.getByTestId('dotplot-popup').locator('h4');
  await expect(heading).toHaveCSS('margin-top', '10px');
  const ratio = () => heading.evaluate((element) => parseFloat(getComputedStyle(element).fontSize) / parseFloat(getComputedStyle(element.parentElement!).fontSize));
  // 0.95 em (styles.css), not plots.css's 1 em; Firefox rounds the size a little.
  await expect.poll(ratio).toBeCloseTo(0.95, 2);
});
