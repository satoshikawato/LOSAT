// What is read keeps its place in the window (ui/keep-in-place.ts): the page scrolls by as much as the change moved it,
// once per update, and not while a press keeps the pressed control in its place.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { nextTick } from 'vue';
import { keepInPlace, topOf } from '../../src/ui/keep-in-place';

// vi.mock and vi.hoisted run before the imports.
const press = vi.hoisted(() => ({ held: false }));
vi.mock('../../src/ui/press-hold', () => ({ pressHeld: () => press.held }));

const scrollBy = vi.fn();

beforeEach(() => {
  press.held = false;
  scrollBy.mockClear();
  vi.stubGlobal('window', { scrollBy });
});
afterEach(() => {
  vi.unstubAllGlobals();
});

/** A place in the window that `move` changes. */
function placeAt(y: number) {
  let at: number | undefined = y;
  return {
    place: () => at,
    move: (to: number | undefined) => () => {
      at = to;
    },
  };
}

describe('keepInPlace', () => {
  it('scrolls the page by as much as the change moved the place, after the update', async () => {
    const p = placeAt(226);
    const kept = keepInPlace(p.place, p.move(697.75));
    expect(scrollBy).not.toHaveBeenCalled();
    await kept;
    expect(scrollBy).toHaveBeenCalledTimes(1);
    expect(scrollBy).toHaveBeenCalledWith(0, 471.75);
  });

  it('keeps a place that moved up too', async () => {
    const p = placeAt(500);
    await keepInPlace(p.place, p.move(380));
    expect(scrollBy).toHaveBeenCalledWith(0, -120);
  });

  it('does not scroll for less than a pixel', async () => {
    const p = placeAt(100);
    await keepInPlace(p.place, p.move(100.6));
    expect(scrollBy).not.toHaveBeenCalled();
  });

  it('applies the change and leaves the page when there is nothing to measure, before or after', async () => {
    const change = vi.fn();
    await keepInPlace(() => undefined, change);
    expect(change).toHaveBeenCalledTimes(1);
    const p = placeAt(100);
    await keepInPlace(p.place, p.move(undefined));
    expect(scrollBy).not.toHaveBeenCalled();
  });

  it('keeps two changes of one update with one scroll, measured from the first place', async () => {
    const first = placeAt(100);
    const second = placeAt(300);
    const one = keepInPlace(first.place, first.move(160));
    const two = keepInPlace(second.place, second.move(900));
    expect(two).toBe(one);
    await two;
    expect(scrollBy).toHaveBeenCalledTimes(1);
    expect(scrollBy).toHaveBeenCalledWith(0, 60);
    // The next update is kept again.
    await keepInPlace(first.place, first.move(200));
    expect(scrollBy).toHaveBeenCalledTimes(2);
    expect(scrollBy).toHaveBeenLastCalledWith(0, 40);
  });

  it('leaves the page to a press that keeps the pressed control in its place', async () => {
    const p = placeAt(100);
    press.held = true;
    await keepInPlace(p.place, p.move(400));
    expect(scrollBy).not.toHaveBeenCalled();
  });

  it('measures after the page update, not before', async () => {
    let at = 50;
    const kept = keepInPlace(
      () => at,
      () => undefined,
    );
    // Changed by the update itself (Vue's render), after the change ran.
    at = 80;
    await nextTick();
    await kept;
    expect(scrollBy).toHaveBeenCalledWith(0, 30);
  });
});

describe('topOf', () => {
  it('is the top of an element in the page, and nothing for one that is not', () => {
    const element = (isConnected: boolean) => ({ isConnected, getBoundingClientRect: () => ({ top: 42 }) }) as unknown as Element;
    expect(topOf(element(true))).toBe(42);
    expect(topOf(element(false))).toBeUndefined();
    expect(topOf(undefined)).toBeUndefined();
  });
});
