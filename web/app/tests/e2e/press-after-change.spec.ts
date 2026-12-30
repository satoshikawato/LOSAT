// A press that comes right after a change above the control is a click on the control (line WPUB, 2026-12-31). WebKit 27
// has scroll anchoring, and it turned the press into a place in the page before it laid the page out: that layout's
// anchoring then scrolled the page, and the press went to what was above Run LOSAT. The run did not start, and the page
// said nothing (seen twice in CI, as the query card grew when its records had been read). ui/press-hold.ts lays the page
// out with the change. Here the press waits behind the task that ends with the change, so that no frame comes between.
// A file of its own, as `trace` is set per file: with tracing, the press first waits for a snapshot of the busy page.
import { expect } from '@playwright/test';
import { test } from './support/test';
import { openSearch, paste, program } from './support/search';

test.use({ trace: 'off' });

const PROTEIN = 'MKLVVLAAGGHHKLMKLVVLAAGGHHKLMSTNPKPQRKTKRNTNRRPQDVKFPGG';

for (const change of ['comes', 'goes'] as const) {
  test(`a press on Run LOSAT is a click when a line above it ${change} just before`, async ({ page }) => {
    await page.setViewportSize({ width: 1280, height: 720 });
    await openSearch(page);
    await program(page, 'blastp');
    await paste(page, 'query', `>q1\n${PROTEIN}\n`);
    await paste(page, 'subject', `>s1\n${PROTEIN}\n`);
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await page.evaluate((comes) => {
      const line = document.createElement('div');
      line.id = 'line-above';
      line.style.height = '100px';
      if (!comes) document.querySelector('[data-testid="search-panel"]')!.prepend(line);
    }, change === 'comes');
    const button = page.getByTestId('run-losat');
    await button.evaluate((element) => element.scrollIntoView({ block: 'center' }));
    // The browser keeps the button in its place as the page above it changes: WebKit leaves out one change after a scroll
    // whose event met a layout (WebCore's ScrollAnchoringController), and the button then moves for all to see.
    const top = () => button.evaluate((element) => Math.round(element.getBoundingClientRect().top));
    await expect(async () => {
      const before = await top();
      await page.evaluate(() => {
        const line = document.createElement('div');
        line.id = 'line-first';
        line.style.height = '20px';
        document.querySelector('[data-testid="search-panel"]')!.prepend(line);
      });
      const after = await top();
      await page.evaluate(() => document.getElementById('line-first')?.remove());
      expect(after).toBe(before);
      expect(await top()).toBe(before);
    }).toPass();
    const box = (await button.boundingBox())!;
    await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
    // No frame is due any more as the press comes: a frame that comes after the change would lay the page out first.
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
