// The stored results of runs that the browser removes under an open tab, and the tab hidden and shown again, which makes
// the page look for them.
import { expect, type Page } from '@playwright/test';
import { TMP_DIRECTORY } from '../../../src/infra/data/session';
import { sessionDirectories, sessionFiles } from './browser';

/**
 * Hides the page (visibilityState and its event, as the browsers do for a tab in the background) as soon as a run is in
 * progress: a FakeEngine run lasts a fraction of a second. The check on return is made only for a page that was hidden
 * with runs in progress.
 */
export async function hideWhenARunStarts(page: Page): Promise<void> {
  await page.evaluate(() => {
    const busy = ['queued', 'preparing', 'running', 'finalizing'].map((status) => `[data-testid^="run-"][data-status="${status}"]`).join(', ');
    const observer = new MutationObserver(() => {
      if (document.querySelector(busy) === null) return;
      observer.disconnect();
      Object.defineProperty(document, 'visibilityState', { get: () => 'hidden', configurable: true });
      document.dispatchEvent(new Event('visibilitychange'));
    });
    observer.observe(document.body, { subtree: true, childList: true, attributes: true, attributeFilter: ['data-status'] });
  });
}

export async function showPage(page: Page): Promise<void> {
  await expect.poll(() => page.evaluate(() => document.visibilityState)).toBe('hidden');
  // Shorter hides (a quick switch of tabs) make no report (application/attention.ts).
  await page.waitForTimeout(1100);
  await page.evaluate(() => {
    Object.defineProperty(document, 'visibilityState', { get: () => 'visible', configurable: true });
    document.dispatchEvent(new Event('visibilitychange'));
  });
}

/** The tokens of the runs stored in OPFS under tmp/<session>/runs/, sorted. */
export async function storedRuns(page: Page): Promise<string[]> {
  const tokens = new Set<string>();
  for (const session of await sessionDirectories(page)) {
    for (const path of await sessionFiles(page, session)) if (path.startsWith('runs/')) tokens.add(path.split('/')[1]!);
  }
  return [...tokens].sort();
}

/** Removes the stored blocks of runs (by token) from OPFS, or all of tmp/, as the browser can under an open tab. */
export async function removeStored(page: Page, tokens: readonly string[] | 'all'): Promise<void> {
  // A synchronous access handle holds its file for a moment after it is closed: the removal is tried again.
  await expect
    .poll(
      () =>
        page.evaluate(
          async ({ tmpName, tokens }) => {
            try {
              const root = await navigator.storage.getDirectory();
              if (tokens === 'all') {
                await root.removeEntry(tmpName, { recursive: true });
                return 'removed';
              }
              const tmp = await root.getDirectoryHandle(tmpName);
              const sessions = (tmp as unknown as { entries(): AsyncIterable<[string, FileSystemHandle]> }).entries();
              for await (const [, session] of sessions) {
                if (session.kind !== 'directory') continue;
                const runs = await (session as FileSystemDirectoryHandle).getDirectoryHandle('runs').catch(() => undefined);
                for (const token of tokens) {
                  await runs?.removeEntry(token, { recursive: true }).catch((error: Error) => {
                    if (error.name !== 'NotFoundError') throw error;
                  });
                }
              }
              return 'removed';
            } catch (error) {
              return (error as Error).name;
            }
          },
          { tmpName: TMP_DIRECTORY, tokens },
        ),
      { timeout: 10_000 },
    )
    .toBe('removed');
}
