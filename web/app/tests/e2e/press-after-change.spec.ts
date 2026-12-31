// A press that comes right after a change above the control is a click on the control (line WPUB, 2026-12-31). WebKit 27
// has scroll anchoring, and it turned the press into a place in the page before it laid the page out: that layout's
// anchoring then scrolled the page, and the press went to what was above Run LOSAT. The run did not start, and the page
// said nothing (seen twice in CI, as the query card grew when its records had been read). ui/press-hold.ts lays the page
// out with the change. Here the press waits behind the task that ends with the change, so that no frame comes between.
// A file of its own, as `trace` is set per file: with tracing, the press first waits for a snapshot of the busy page.
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { openSearch, paste, program } from './support/search';

test.use({ trace: 'off' });
test.setTimeout(120_000);

const PROTEIN = 'MKLVVLAAGGHHKLMKLVVLAAGGHHKLMSTNPKPQRKTKRNTNRRPQDVKFPGG';

/** Puts a line of `px` px above all of the search form, or takes it away (0). */
async function lineAbove(page: Page, px: number): Promise<void> {
  await page.evaluate((px) => {
    document.getElementById('line-above')?.remove();
    if (px === 0) return;
    const line = document.createElement('div');
    line.id = 'line-above';
    line.style.height = `${px}px`;
    document.querySelector('[data-testid="search-panel"]')!.prepend(line);
  }, px);
}

for (const change of ['comes', 'goes'] as const) {
  test(`a press on Run LOSAT is a click when a line above it ${change} just before`, async ({ page }) => {
    await page.setViewportSize({ width: 1280, height: 720 });
    const button = page.getByTestId('run-losat');
    const top = () => button.evaluate((element) => Math.round(element.getBoundingClientRect().top));
    // A page in which the browser keeps the button in its place as the page above it changes. In about one page of ten
    // WebKit 27 stops doing so after a scroll (with and without press-hold.ts): the button then moves for all to see.
    await expect(async () => {
      await openSearch(page);
      await program(page, 'blastp');
      await paste(page, 'query', `>q1\n${PROTEIN}\n`);
      await paste(page, 'subject', `>s1\n${PROTEIN}\n`);
      await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
      await button.evaluate((element) => element.scrollIntoView({ block: 'center' }));
      const before = await top();
      await lineAbove(page, 100);
      expect(await top()).toBe(before);
      if (change === 'comes') await lineAbove(page, 0);
      expect(await top()).toBe(before);
    }).toPass();
    const box = (await button.boundingBox())!;
    await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
    // A frame that comes between the change and the press lays the page out first, and WebKit draws frames for a while
    // after the last one that was needed: the page says nothing of their end.
    await page.waitForTimeout(500);
    const busy = page.waitForEvent('console', (message) => message.text() === 'busy');
    await page.evaluate(() => {
      addEventListener('pointerdown', (event) => (document.body.dataset['pressed'] = (event.target as Element).closest('button')?.dataset['testid'] ?? 'other'), {
        capture: true,
        once: true,
      });
      setTimeout(() => {
        console.log('busy');
        const end = performance.now() + 1000;
        while (performance.now() < end);
        const old = document.getElementById('line-above');
        if (old !== null) return old.remove();
        const line = document.createElement('div');
        line.style.height = '100px';
        document.querySelector('[data-testid="search-panel"]')!.prepend(line);
      }, 0);
    });
    await busy;
    await page.mouse.down();
    await page.mouse.up();
    await expect(page.locator('body')).toHaveAttribute('data-pressed', 'run-losat');
    await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
    await expect(page.getByTestId('run-1-option')).toHaveCount(1);
  });
}
