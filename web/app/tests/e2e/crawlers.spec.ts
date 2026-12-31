// What the page holds for search engines, AI assistants and visitors without JavaScript (index.html), under the site's own
// headers. tests/unit/crawlers.test.ts reads the texts.
import { expect } from '@playwright/test';
import { navigate } from './support/navigate';
import { openSearch } from './support/search';
import { test } from './support/test';

test('with JavaScript the page shows nothing of the introduction, and the CSP refuses nothing of it', async ({ page }) => {
  await page.addInitScript(() => {
    const refused: string[] = [];
    Object.assign(globalThis, { __refused: refused });
    document.addEventListener('securitypolicyviolation', (event) => refused.push(`${event.effectiveDirective} ${event.blockedURI}`));
  });
  await openSearch(page);
  await expect(page.locator('script[type="application/ld+json"]')).toHaveCount(1);
  expect(await page.evaluate(() => (globalThis as unknown as { __refused: string[] }).__refused)).toEqual([]);
  // The browser reads what is in <noscript> as text, not as elements.
  await expect(page.locator('noscript *')).toHaveCount(0);
  await expect(page.locator('noscript')).toBeHidden();
  await expect(page.locator('h1')).toHaveCount(1);
});

test.describe('without JavaScript', () => {
  test.use({ javaScriptEnabled: false });

  test('the introduction can be read, in the site\'s look', async ({ page }) => {
    await navigate(page, '/');
    await expect(page.getByRole('heading', { level: 1 })).toContainText('LOSAT');
    const intro = page.getByRole('main');
    await expect(intro).toBeVisible();
    await expect(intro.getByRole('link', { name: 'GitHub' })).toBeVisible();
    // The style sheet applies: the white group on the grey-blue page.
    await expect(intro).toHaveCSS('background-color', 'rgb(255, 255, 255)');
  });
});
