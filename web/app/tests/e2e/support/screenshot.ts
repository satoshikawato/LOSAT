// The full-page image of a page whose long output is a list of blocks of lines (screen records of
// the search screen, the tool tabs and the database names; the specs that take them run only with
// LOSAT_E2E_SCREENSHOT_DIR or LOSAT_WEB_SCREENS set).
import type { Page } from '@playwright/test';

/** The options of Playwright's `page.screenshot()`. */
type ScreenshotOptions = NonNullable<Parameters<Page['screenshot']>[0]>;

/**
 * A full-page image with each block of lines painted. The browser paints a block of lines
 * (.output-chunk, `content-visibility: auto`) only near the view, where a reader who scrolls to it
 * sees it; a full-page image would show the blocks far from the view empty. For such an image each
 * block is painted, through its own style, and let go after: the page's Content-Security-Policy
 * refuses a <style> element, which Playwright's `style` option adds (the images with and without
 * it were the same bytes in Chromium, Firefox and WebKit).
 */
export async function fullPageScreenshot(page: Page, options: Omit<ScreenshotOptions, 'fullPage'>): Promise<void> {
  await paintBlocks(page, true);
  try {
    await page.screenshot({ ...options, fullPage: true });
  } finally {
    await paintBlocks(page, false);
  }
}

async function paintBlocks(page: Page, paint: boolean): Promise<void> {
  await page.evaluate((paint) => {
    for (const block of document.querySelectorAll<HTMLElement>('.output-chunk')) {
      if (paint) block.style.setProperty('content-visibility', 'visible');
      else block.style.removeProperty('content-visibility');
    }
  }, paint);
}
