// The e2e tests' axe (tests/e2e/support/axe.ts) reads the page once a frame has shown the last change. A text box that
// scrolls becomes a Tab stop in the frame that lays it out (src/ui/scroll-focus.ts); read before that frame, as macOS's
// Chromium in CI did after a new window size (run 52735280205), axe names it (scrollable-region-focusable) in a page that
// is never shown so.
import type { Page } from '@playwright/test';
import { afterEach, expect, it, vi } from 'vitest';
import { axeViolations } from '../e2e/support/axe';

afterEach(() => vi.unstubAllGlobals());

it('axe reads the page after the frame that follows the last change', async () => {
  let marked = false;
  const violation = { id: 'scrollable-region-focusable', impact: 'serious', nodes: [{ target: ['.range-text'] }] };
  vi.stubGlobal('window', { axe: { run: () => Promise.resolve({ violations: marked ? [] : [violation] }) } });
  // A frame: its animation frame callbacks and what they resolve, then its layout and the observers of sizes, which mark
  // the box: a task of its own, so that a reading in the first frame's callbacks comes too early, as in a browser.
  vi.stubGlobal('requestAnimationFrame', (callback: () => void) => {
    setTimeout(callback);
    setTimeout(() => (marked = true));
  });
  const page = { evaluate: (run: (arg: unknown) => unknown, arg: unknown) => Promise.resolve(run(arg)) } as unknown as Page;
  expect(await axeViolations(page, ['main'])).toEqual([]);
});
