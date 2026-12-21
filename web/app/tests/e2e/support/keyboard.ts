// The Tab key of a person who moves through the page with the keyboard.
import type { Page } from '@playwright/test';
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
