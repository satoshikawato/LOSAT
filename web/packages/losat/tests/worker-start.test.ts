// The limit of a worker's start (infra/worker-start.ts).
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { DOWNLOAD_STALL_MS } from '../src/infra/reactor/download.ts';
import { limitStart } from '../src/infra/worker-start.ts';

beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] }));
afterEach(() => void vi.useRealTimers());

it('calls once at the limit, and not after the start', () => {
  const late = vi.fn();
  limitStart(late);
  const inTime = limitStart(() => expect.fail('the worker had started'));
  vi.advanceTimersByTime(DOWNLOAD_STALL_MS - 1);
  expect(late).not.toHaveBeenCalled();
  inTime();
  vi.advanceTimersByTime(10 * DOWNLOAD_STALL_MS);
  expect(late).toHaveBeenCalledTimes(1);
  expect(vi.getTimerCount()).toBe(0);
});

it('counts again from the start after the page stood still, until the worker starts', () => {
  const now = vi.spyOn(performance, 'now');
  const late = vi.fn();
  const begun = performance.now();
  const inTime = limitStart(late);
  // The timer is there at once when the page goes on, long after its time.
  now.mockReturnValue(begun + DOWNLOAD_STALL_MS + 10_000);
  vi.advanceTimersByTime(DOWNLOAD_STALL_MS);
  expect(late).not.toHaveBeenCalled();
  expect(vi.getTimerCount()).toBe(1);
  now.mockReturnValue(begun + 2 * DOWNLOAD_STALL_MS + 10_000);
  vi.advanceTimersByTime(DOWNLOAD_STALL_MS);
  expect(late).toHaveBeenCalledTimes(1);
  inTime();
  now.mockRestore();
});
