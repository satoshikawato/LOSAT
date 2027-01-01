// The diagnostic of support/page-errors.ts: what it reads of a page's console, in each browser.
import { expect } from '@playwright/test';
import { watchPageErrors } from './support/page-errors';
import { test } from './support/test';

test('an exception that the page writes to its console is said with its words, and no other message is', async ({ browser }) => {
  const context = await browser.newContext();
  try {
    const pageErrors = watchPageErrors(context);
    const page = await context.newPage();
    await page.evaluate(() => {
      console.error('words alone');
      console.warn(new Error('a warning'));
    });
    expect(await pageErrors()).toBeUndefined();
    await page.evaluate(() => {
      for (const error of [new TypeError('el is null'), new Error('a later one')]) console.error(error);
    });
    await expect.poll(pageErrors).toContain('threw 2 exceptions');
    expect(await pageErrors()).toContain('TypeError: el is null');
    // Its page closed, the words stay.
    await page.close();
    expect(await pageErrors()).toContain('TypeError: el is null');
  } finally {
    await context.close();
  }
});
