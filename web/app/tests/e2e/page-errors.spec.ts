// The diagnostic of support/page-errors.ts: what it reads of a page's exceptions, in each browser, and that the tests have it.
import { readdirSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { watchPageErrors } from './support/page-errors';
import { test as profileTest } from './support/profile';
import { DIST } from './support/site';
import { test } from './support/test';

test('an exception that the page writes to its console is said with its words and its place in the build, and no other message is', async ({ browser }) => {
  const context = await browser.newContext();
  try {
    const pageErrors = watchPageErrors(context);
    const page = await context.newPage();
    const last = page.waitForEvent('console', (message) => message.text() === 'said');
    await page.evaluate(() => {
      console.error('words alone');
      console.warn(new Error('a warning'));
      console.log('said');
    });
    await last;
    expect(await pageErrors()).toBeUndefined();
    const script = `entry/${readdirSync(join(DIST, 'entry')).find((name) => name.endsWith('.js'))!}`;
    await page.evaluate((path) => {
      const error = new TypeError('el is null');
      error.stack = `patch@https://losat.test/${path}:1:5`;
      for (const each of [error, new Error('a later one')]) console.error(each);
    }, script);
    await expect.poll(pageErrors).toContain('threw 2 exceptions');
    // Its page closed, the words stay.
    await page.close();
    const text = await pageErrors();
    expect(text).toContain(`TypeError: el is null\npatch@https://losat.test/${script}:1:5\n${script}:1:5: `);
    expect(text).toMatch(/: .{4}<<here>>.{80}$/);
  } finally {
    await context.close();
  }
});

test('an exception that nothing caught is said with its words', async ({ browser }) => {
  const context = await browser.newContext();
  try {
    const pageErrors = watchPageErrors(context);
    const page = await context.newPage();
    await page.evaluate(() => void Promise.reject(new TypeError('no layout')));
    await expect.poll(pageErrors).toContain('TypeError: no layout');
  } finally {
    await context.close();
  }
});

/** An exception of the page that the test does not look at. The test's own failure is not said, so that only the fixture can fail it. */
async function throwUnseen(page: Page): Promise<void> {
  const said = page.waitForEvent('console');
  await Promise.all([said, page.evaluate(() => console.error(new TypeError('unseen')))]).catch(() => undefined);
}

test.fail('a test of support/test.ts fails where its page threw', ({ page }) => throwUnseen(page));

profileTest.fail('a test of support/profile.ts fails where its page threw', async ({ profile }) => throwUnseen(await profile.context.newPage()));
