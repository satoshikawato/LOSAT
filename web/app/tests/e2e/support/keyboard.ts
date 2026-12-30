// The Tab key of a person who moves through the page with the keyboard.
import { expect, type Locator, type Page } from '@playwright/test';
import { test } from './test';

/**
 * WebKit on macOS moves the focus with Tab to text boxes and lists only, as Safari does until its setting "Press Tab to
 * highlight each item on a webpage" is on; with Option held it moves it to every control, as Tab does in the other browsers.
 */
const everyControl = (): string => (process.platform === 'darwin' && test.info().project.name === 'webkit' ? 'Alt+' : '');

/** Moves the focus to the next control of the page with the keyboard. */
export const tabForward = (page: Page): Promise<void> => page.keyboard.press(`${everyControl()}Tab`);

/** Moves the focus to the control before with the keyboard. */
export const tabBack = (page: Page): Promise<void> => page.keyboard.press(`${everyControl()}Shift+Tab`);

/**
 * Moves the focus to `control` as the keyboard does: focuses it, then Shift+Tab and Tab, and expects it on `control`.
 * Firefox shows the keyboard's ring (`:focus-visible`) only where the keys moved the focus: after a script's focus that
 * follows mouse clicks it rings neither the control nor the place its press gives the focus to (line WPUB-SEQDL's RING1,
 * 2026-12-25).
 */
export async function reachByKeys(page: Page, control: Locator): Promise<void> {
  await control.focus();
  await tabBack(page);
  await tabForward(page);
  await expect(control, 'reached by Shift+Tab, Tab').toBeFocused();
}
