// A text box that scrolls is a Tab stop (ui/scroll-focus.ts, WA2-AX-08): its observer looks at the box and at the
// elements in it, since a block of lines of OutputText takes the width of its longest line when the browser lays it
// out near the view, and the box then scrolls sideways without a change of its own size (line WQA, #2177's full walk:
// axe's scrollable-region-focusable at 320 px). The browser's ResizeObserver is a stand-in that delivers the entries
// of the elements it observes.
import { beforeAll, describe, expect, it, vi } from 'vitest';
import type { DirectiveBinding, ObjectDirective } from 'vue';
import { vScrollFocus } from '../../src/ui/scroll-focus';

/** The one observer of the directive: what it observes, and its callback. */
const observed = new Set<unknown>();
let callback: ((entries: { target: unknown }[]) => void) | undefined;

class StandInObserver {
  constructor(look: (entries: { target: unknown }[]) => void) {
    callback = look;
  }
  observe(target: unknown): void {
    observed.add(target);
  }
  unobserve(target: unknown): void {
    observed.delete(target);
  }
  disconnect(): void {
    observed.clear();
  }
}

/** An element with the sizes that the directive reads and the attributes that it writes. */
class Box {
  scrollWidth = 280;
  clientWidth = 280;
  scrollHeight = 100;
  clientHeight = 100;
  parentElement: Box | null = null;
  children: Box[] = [];
  private readonly attributes = new Map<string, string>();
  getAttribute(name: string): string | null {
    return this.attributes.get(name) ?? null;
  }
  setAttribute(name: string, value: string): void {
    this.attributes.set(name, value);
  }
  removeAttribute(name: string): void {
    this.attributes.delete(name);
  }
  hold(...children: Box[]): void {
    for (const child of this.children) child.parentElement = null;
    this.children = children;
    for (const child of children) child.parentElement = this;
  }
}

/** The observer's look after a layout in which `targets` changed size: an entry for each that it observes. */
function resized(...targets: Box[]): void {
  callback!(targets.filter((target) => observed.has(target)).map((target) => ({ target })));
}

const hooks = vScrollFocus as ObjectDirective<HTMLElement, string>;
const binding = (value: string) => ({ value }) as DirectiveBinding<string>;
/** The node of a box whose text is drawn by elements (OutputText's blocks). */
const blocks = () => ({ children: [] }) as unknown as Parameters<NonNullable<typeof hooks.updated>>[2];
const element = (box: Box) => box as unknown as HTMLElement;

function marks(box: Box): (string | null)[] {
  return [box.getAttribute('tabindex'), box.getAttribute('role'), box.getAttribute('aria-label')];
}

beforeAll(() => {
  vi.stubGlobal('ResizeObserver', StandInObserver);
});

describe('vScrollFocus', () => {
  it('makes a box a Tab stop when a block in it widens past the box, which keeps its size', () => {
    const box = new Box();
    const block = new Box();
    box.hold(block);
    hooks.mounted!(element(box), binding('outfmt 6 output'), blocks(), null);
    expect(observed.has(box)).toBe(true);
    expect(observed.has(block)).toBe(true);
    // The first layout: the block is not laid out (out of view), it has the width of the box.
    resized(box, block);
    expect(marks(box)).toEqual([null, null, null]);
    // The block comes near the view and takes the width of its longest line: only the block changed size.
    block.clientWidth = block.scrollWidth = 640;
    box.scrollWidth = 660;
    resized(block);
    expect(marks(box)).toEqual(['0', 'region', 'outfmt 6 output']);
    expect(marks(block)).toEqual([null, null, null]);
    // The marks follow the sizes both ways (a stand-in case): a block that narrows back to the box's width leaves a box
    // that no longer scrolls.
    block.clientWidth = block.scrollWidth = 280;
    box.scrollWidth = 280;
    resized(block);
    expect(marks(box)).toEqual([null, null, null]);
    // The box's own size still counts: made lower than its text, it scrolls down.
    box.clientHeight = 50;
    resized(box);
    expect(marks(box)).toEqual(['0', 'region', 'outfmt 6 output']);
    hooks.unmounted!(element(box), binding('outfmt 6 output'), blocks(), null);
  });

  it('observes the blocks of a new text after an update, and no longer those it replaced', () => {
    const box = new Box();
    const old = new Box();
    box.hold(old);
    hooks.mounted!(element(box), binding('outfmt 0 output'), blocks(), null);
    const fresh = [new Box(), new Box()];
    box.hold(...fresh);
    hooks.updated!(element(box), binding('outfmt 0 output'), blocks(), blocks());
    expect(observed.has(old)).toBe(false);
    expect(fresh.every((block) => observed.has(block))).toBe(true);
    expect(observed.has(box)).toBe(true);
    box.scrollWidth = 900;
    resized(fresh[1]!);
    expect(marks(box)).toEqual(['0', 'region', 'outfmt 0 output']);
    hooks.unmounted!(element(box), binding('outfmt 0 output'), blocks(), null);
    expect([box, ...fresh].some((target) => observed.has(target))).toBe(false);
  });

  it('marks a box once for all the blocks that changed in one layout, and leaves an element it does not hold alone', () => {
    const box = new Box();
    const blocksOfBox = [new Box(), new Box(), new Box()];
    box.hold(...blocksOfBox);
    hooks.mounted!(element(box), binding('Warnings'), blocks(), null);
    box.scrollHeight = 400;
    // A look at a box that scrolls reads its three marks.
    const looks = vi.spyOn(box, 'getAttribute');
    resized(...blocksOfBox);
    expect(looks).toHaveBeenCalledTimes(3);
    expect(marks(box)).toEqual(['0', 'region', 'Warnings']);
    // An element moved out of the box (before the update that follows) is not the box's, nor is the element that holds
    // it now (which scrolls, so that a look at it would mark it) a box: its entry marks nothing.
    const stray = blocksOfBox[0]!;
    box.hold(blocksOfBox[1]!, blocksOfBox[2]!);
    const other = new Box();
    other.scrollHeight = 400;
    other.hold(stray);
    const otherLooks = vi.spyOn(other, 'getAttribute');
    callback!([{ target: stray }]);
    expect(otherLooks).not.toHaveBeenCalled();
    expect(marks(other)).toEqual([null, null, null]);
    hooks.unmounted!(element(box), binding('Warnings'), blocks(), null);
  });
});
