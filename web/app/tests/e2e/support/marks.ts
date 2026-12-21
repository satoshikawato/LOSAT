// What the page must not say of a run: the application's own words, apart from what the engine wrote.
import { expect, type Page } from '@playwright/test';
import { BUILD_HAS_ENGINE } from './browser';

/**
 * The application's own words on the page (its text, titles and ARIA labels), without what the engine wrote (every
 * `pre.output`: the outputs, the Alignments' outfmt 0 text and the warnings keep NCBI's words, "Please verify the
 * query ...", and the inputs' titles). None of them says "verified" or "certified" (the maintainer, 2026-11-04), or
 * whether the run's options are supported (the maintainer, 2026-12-21).
 */
export async function expectNoMarkWords(page: Page, state: string): Promise<void> {
  const words = await page.evaluate(() => {
    const body = document.body.cloneNode(true) as HTMLElement;
    for (const engine of body.querySelectorAll('pre.output')) engine.remove();
    const names = ['title', 'aria-label', 'placeholder', 'alt'];
    const attributes = [...body.querySelectorAll('*')].flatMap((element) => names.map((name) => element.getAttribute(name) ?? ''));
    return [body.textContent ?? '', ...attributes].join('\n');
  });
  expect(words.match(/[^\n]{0,40}(verif|certif|support status|not yet supported)[^\n]{0,40}/gi) ?? [], state).toEqual([]);
}

/**
 * The marks of the run open in Results, whose Run details this opens: "Development build" in the header block and in
 * Run details in a build without the engine modules, none in the engine build.
 */
export async function expectRunMarks(page: Page, state: string): Promise<void> {
  await expect(page.getByTestId('results-summary')).toBeVisible();
  await expectNoMarkWords(page, `${state}: the first view`);
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('run-record')).toBeVisible();
  await expectNoMarkWords(page, `${state}: Run details`);
  for (const mark of ['development-build', 'development-build-note']) {
    const shown = page.getByTestId(mark);
    if (BUILD_HAS_ENGINE) await expect(shown, `${state}: ${mark}`).toHaveCount(0);
    else await expect(shown, `${state}: ${mark}`).toContainText('Development build');
  }
}
