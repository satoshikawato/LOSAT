// The line of "Edit Search" while it reads the files of the form or "Load settings…" a settings file (ui/FileWait.vue): it comes after a moment, a screen reader is
// told once, and it goes with the wait. tests/e2e/dead-share.spec.ts shows it on the page.
import { nextTick, shallowReactive } from 'vue';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { told } from '../../src/ui/announcer';
import FileWait from '../../src/ui/FileWait.vue';
import { runSetup } from './support/component-setup';

beforeEach(() => {
  vi.useFakeTimers();
  // No element has the focus.
  vi.stubGlobal('document', { activeElement: null });
  told.status.value = { key: 0, text: '' };
});
afterEach(() => {
  vi.useRealTimers();
  vi.unstubAllGlobals();
});

it('shows and tells nothing of a wait under 0.4 s, and a longer one once until it ends', async () => {
  const now = shallowReactive({ reading: true });
  const { state, stop } = runSetup<{ readonly waited: boolean }>(FileWait, () => ({ reading: now.reading, says: 'Reading the files…', testid: 'results-edit' }));
  vi.advanceTimersByTime(399);
  now.reading = false;
  await nextTick();
  vi.advanceTimersByTime(1000);
  await nextTick();
  expect([state.waited, told.status.value.key]).toEqual([false, 0]);
  now.reading = true;
  await nextTick();
  vi.advanceTimersByTime(400);
  await nextTick();
  await nextTick();
  expect([state.waited, told.status.value]).toEqual([true, { key: 1, text: 'Reading the files…' }]);
  vi.advanceTimersByTime(5000);
  await nextTick();
  expect(told.status.value.key).toBe(1);
  now.reading = false;
  await nextTick();
  expect(state.waited).toBe(false);
  stop();
});
