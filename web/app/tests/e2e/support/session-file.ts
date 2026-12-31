// "Save session" and "Open session…" as a user presses them (docs/web/session_file.md).
import { readFileSync } from 'node:fs';
import { expect, type Page } from '@playwright/test';
import { withStepTime } from './test';

/** The time that the page has to save or open a session, or to put a run of one into the form. */
export const SESSION_TIMEOUT = 60_000;

export const message = (page: Page) => page.getByTestId('session-message');

export async function save(page: Page): Promise<{ name: string; bytes: Buffer }> {
  await page.getByTestId('tab-results').click();
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('session-save').click()]);
  return { name: download.suggestedFilename(), bytes: readFileSync((await download.path())!) };
}

export async function open(page: Page, name: string, bytes: Buffer): Promise<void> {
  await page.getByTestId('tab-results').click();
  const [chooser] = await Promise.all([page.waitForEvent('filechooser'), page.getByTestId('session-open').click()]);
  await chooser.setFiles({ name, mimeType: 'application/gzip', buffer: bytes });
}

/** Waits until the page says what came of a saving or an opening: Firefox took over 5 s for one on a busy machine. */
export async function said(page: Page, text: string | RegExp): Promise<void> {
  await withStepTime(SESSION_TIMEOUT, () => expect(page.getByTestId('session-progress')).toBeHidden({ timeout: SESSION_TIMEOUT }));
  await expect(message(page)).toContainText(text);
}
