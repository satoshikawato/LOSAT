// An exception in the page's own rendering. Vue catches it and writes it to the console (`console.error(error)`), and the
// part that was being updated stays as it was for good: the page looks alive and shows no more changes. A test then fails
// at whatever it waits for next, and Playwright's trace keeps of the exception only "JSHandle@object" in Firefox. LOSAT
// Web writes no errors to the console itself, so each one is a defect: the `context` fixture (test.ts) and the `profile`
// fixture (profile.ts) fail the test with its words and its place in the built script.
import type { BrowserContext } from '@playwright/test';

/** Reads the exceptions in the consoles of the pages of `context` from now on; the function given back says them, if there were any. */
export function watchPageErrors(context: BrowserContext): () => Promise<string | undefined> {
  const reads: Array<Promise<string | undefined>> = [];
  context.on('console', (message) => {
    const [first] = message.type() === 'error' ? message.args() : [];
    if (first === undefined) return;
    // Read as it comes: a page that closes takes its values along.
    reads.push(
      first
        .evaluate((value: unknown) => (value instanceof Error ? `${value.name}: ${value.message}\n${value.stack ?? ''}` : undefined))
        .catch(() => undefined),
    );
  });
  return async () => {
    const errors = (await Promise.all(reads)).filter((error) => error !== undefined);
    if (errors.length === 0) return undefined;
    // The first one is the cause; those after it come from what it left half updated.
    return `the page's rendering threw ${errors.length} exception${errors.length === 1 ? '' : 's'}; what it was updating shows no more changes. The first:\n${errors[0]}`;
  };
}

/** Fails the test that used `context` in `use` where its pages' rendering threw. */
export async function withoutPageErrors(context: BrowserContext, use: () => Promise<void>): Promise<void> {
  const pageErrors = watchPageErrors(context);
  await use();
  const text = await pageErrors();
  if (text !== undefined) throw new Error(text);
}
