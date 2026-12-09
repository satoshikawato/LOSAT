// What is read keeps its place in the window (ui/keep-in-place.ts): the page scrolls by as much as the change moved it,
// once per update, to the nearest place it scrolls to, and not while a press keeps the pressed control in its place. A
// place kept again, still where the last keeping left it, is kept where it was to be. The reader's place (the Dot Plot
// under the pointer or with the focus, its canvas on the screen) is kept before the caller's.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRenderer, defineComponent, h, nextTick } from 'vue';
import { Store } from '../../src/application/store';
import { keepInPlace, NOWHERE, preferPlace, readerPlace, topOf, type Anchor } from '../../src/ui/keep-in-place';
import { useStore } from '../../src/ui/useStore';

// vi.mock and vi.hoisted run before the imports.
const press = vi.hoisted(() => ({ held: false }));
vi.mock('../../src/ui/press-hold', async (importOriginal) => ({
  ...(await importOriginal<typeof import('../../src/ui/press-hold')>()),
  pressHeld: () => press.held,
}));

/** Where the page goes for a scroll to `top`: Chromium to the nearest whole px; WebKit drops the fraction; Firefox to `top`. */
const CHROMIUM = (top: number) => Math.round(top);
const WEBKIT = (top: number) => Math.trunc(top);
const FIREFOX = (top: number) => top;
/** Chromium at a zoom of 80 %: to the nearest device px, 1.25 px. */
const CHROMIUM_80 = (top: number) => Math.round(top / 1.25) * 1.25;
/** The window: scrolled 1000 px down at first, and where `lands` takes a scroll. */
const win = {
  scrollY: 0,
  innerHeight: 800,
  devicePixelRatio: 1,
  lands: CHROMIUM,
  scrollTo: vi.fn((options: ScrollToOptions) => {
    win.scrollY = win.lands(options.top!);
  }),
};
/** The page's listeners (the reader's acts), by event type. */
const listeners = new Map<string, (event: unknown) => void>();
const page = { activeElement: null as unknown };
/** What ends the places preferred in a test. */
const stops: (() => void)[] = [];

beforeEach(() => {
  press.held = false;
  win.scrollY = 1000;
  win.devicePixelRatio = 1;
  win.lands = CHROMIUM;
  win.scrollTo.mockClear();
  listeners.clear();
  page.activeElement = null;
  vi.stubGlobal('window', win);
  vi.stubGlobal('document', {
    get activeElement() {
      return page.activeElement;
    },
    addEventListener: (type: string, listener: (event: unknown) => void) => listeners.set(type, listener),
    removeEventListener: (type: string) => listeners.delete(type),
  });
});
afterEach(() => {
  for (const stop of stops.splice(0)) stop();
  vi.unstubAllGlobals();
});

/** The scrolls asked, as their tops. */
const scrolls = () => win.scrollTo.mock.calls.map(([options]) => options.top);

/**
 * A place in the page: an element whose top is `y` in the window, which a scroll moves; `move` takes it to `to` in the
 * window at the scroll it is then (nothing: it leaves the page), `at` is where it is.
 */
function placeAt(y: number) {
  let laid: number | undefined = y + win.scrollY;
  const element = {
    get isConnected() {
      return laid !== undefined;
    },
    getBoundingClientRect: () => ({ top: laid! - win.scrollY, bottom: laid! - win.scrollY + 20 }),
  } as unknown as Element;
  const anchor: Anchor = { element };
  return {
    place: () => anchor,
    move: (to: number | undefined) => () => {
      laid = to === undefined ? undefined : to + win.scrollY;
    },
    at: () => laid! - win.scrollY,
  };
}

describe('keepInPlace', () => {
  it('scrolls the page by as much as the change moved the place, after the update, to the nearest whole px', async () => {
    const p = placeAt(226);
    const kept = keepInPlace(p.place, p.move(697.75));
    expect(win.scrollTo).not.toHaveBeenCalled();
    await kept;
    expect(win.scrollTo).toHaveBeenCalledTimes(1);
    expect(win.scrollTo).toHaveBeenCalledWith({ top: 1471.75, behavior: 'instant' });
    expect(win.scrollY).toBe(1472);
    expect(p.at()).toBe(225.75);
  });

  it('keeps a place that moved up too', async () => {
    const p = placeAt(500);
    await keepInPlace(p.place, p.move(380));
    expect(scrolls()).toEqual([880]);
    expect(p.at()).toBe(500);
  });

  it('leaves a place no more than half a px from where it was, as a whole px would not take it closer', async () => {
    const p = placeAt(100);
    await keepInPlace(p.place, p.move(100.5));
    expect(win.scrollTo).not.toHaveBeenCalled();
    await keepInPlace(p.place, p.move(99.25));
    expect(win.scrollTo).toHaveBeenCalledTimes(1);
    expect(p.at()).toBe(100.25);
  });

  it('goes to the nearest whole px where the page drops the fraction of a scroll (WebKit)', async () => {
    win.lands = WEBKIT;
    const p = placeAt(226);
    await keepInPlace(p.place, p.move(697.75));
    expect(scrolls()).toEqual([1471.75, 1472]);
    expect(p.at()).toBe(225.75);
    // A fraction of half a px or less is the nearest already: one scroll.
    await keepInPlace(p.place, p.move(326.25));
    expect(scrolls()).toEqual([1471.75, 1472, 1572.25]);
    expect(p.at()).toBe(226.25);
  });

  it('goes no further than the nearest device px where that is longer than a px (Chromium at a zoom of 80 %)', async () => {
    win.devicePixelRatio = 0.8;
    win.lands = CHROMIUM_80;
    const p = placeAt(100);
    // Within half a device px (0.625 px): no scroll takes it closer.
    await keepInPlace(p.place, p.move(100.546875));
    expect(win.scrollTo).not.toHaveBeenCalled();
    // The device px nearest the scroll asked for (1019.40625) leaves it 0.59375 px from its place; the whole px nearest that
    // scroll (1019) would take the page to the device px 1018.75, 0.65625 px from it.
    await keepInPlace(p.place, p.move(119.40625));
    expect(scrolls()).toEqual([1019.40625]);
    expect(p.at()).toBe(99.40625);
  });

  it('keeps a place kept again, still where the last keeping left it, where it was to be: the fractions do not add up', async () => {
    // A subject chosen in the plot brings its heading, then its alignment, above it (WebKit, dev run 48221752632).
    win.lands = WEBKIT;
    const p = placeAt(300.03125);
    await keepInPlace(p.place, p.move(300.03125 + 1378.5));
    expect(p.at()).toBe(300.53125);
    await keepInPlace(p.place, p.move(300.53125 + 471.75));
    // Not 301.28125 (0.5 + 0.75 px down): within half a px of 300.03125.
    expect(p.at()).toBe(300.28125);
    // Firefox goes where it is asked: to the place itself.
    win.lands = FIREFOX;
    await keepInPlace(p.place, p.move(300.28125 + 10.5));
    expect(p.at()).toBe(300.03125);
  });

  it('keeps where it is another element where the last place was left, and a place the reader scrolled since', async () => {
    win.lands = WEBKIT;
    const p = placeAt(300.03125);
    await keepInPlace(p.place, p.move(300.03125 + 1378.5));
    expect(p.at()).toBe(300.53125);
    // Another element where the kept one was left: kept where it is (with p's place, 299.78125).
    const q = placeAt(300.53125);
    await keepInPlace(q.place, q.move(300.53125 + 100.25));
    expect(q.at()).toBe(300.78125);
    // The reader scrolls 40 px: q is kept where the scroll took it (with its last place, 301.03125).
    win.scrollY += 40;
    await keepInPlace(q.place, q.move(260.78125 + 100.25));
    expect(q.at()).toBe(261.03125);
  });

  it('applies the change and leaves the page when there is nothing to measure, before or after', async () => {
    const change = vi.fn();
    await keepInPlace(NOWHERE, change);
    expect(change).toHaveBeenCalledTimes(1);
    const p = placeAt(100);
    await keepInPlace(p.place, p.move(undefined));
    expect(win.scrollTo).not.toHaveBeenCalled();
  });

  it('keeps two changes of one update with one scroll, measured from the first place', async () => {
    const first = placeAt(100);
    const second = placeAt(300);
    const one = keepInPlace(first.place, first.move(160));
    const two = keepInPlace(second.place, second.move(900));
    expect(two).toBe(one);
    await two;
    expect(scrolls()).toEqual([1060]);
    expect(first.at()).toBe(100);
    // The next update is kept again.
    await keepInPlace(first.place, first.move(140));
    expect(scrolls()).toEqual([1060, 1100]);
    expect(first.at()).toBe(100);
  });

  it('leaves the page to a press that keeps the pressed control in its place', async () => {
    const p = placeAt(100);
    press.held = true;
    await keepInPlace(p.place, p.move(400));
    expect(win.scrollTo).not.toHaveBeenCalled();
  });

  it('measures after the page update, not before', async () => {
    const p = placeAt(50);
    const kept = keepInPlace(p.place, () => undefined);
    // Changed by the update itself (Vue's render), after the change ran.
    p.move(80)();
    await nextTick();
    await kept;
    expect(scrolls()).toEqual([1030]);
  });
});

// A test renderer of Vue's own (the tests run in Node, with no document): its elements keep their props, so a view's
// `top` is where it would be drawn, and it changes only as Vue renders.
interface Node {
  props: Record<string, unknown>;
  children: Node[];
  parent: Node | null;
}
const node = (): Node => ({ props: {}, children: [], parent: null });
function detach(child: Node): void {
  const siblings = child.parent?.children;
  if (siblings !== undefined) siblings.splice(siblings.indexOf(child), 1);
  child.parent = null;
}
const renderer = createRenderer<Node, Node>({
  createElement: node,
  createText: node,
  createComment: node,
  setText: () => undefined,
  setElementText: (element) => {
    element.children = [];
  },
  insert: (child, parent, anchor) => {
    detach(child);
    const at = anchor === null || anchor === undefined ? -1 : parent.children.indexOf(anchor);
    parent.children.splice(at < 0 ? parent.children.length : at, 0, child);
    child.parent = parent;
  },
  remove: detach,
  parentNode: (child) => child.parent,
  nextSibling: (child) => child.parent?.children[child.parent.children.indexOf(child) + 1] ?? null,
  patchProp: (element, key, _previous, next) => {
    element.props[key] = next;
  },
});

describe('keepInPlace with a view of the store', () => {
  it('measures the place before the view renders the change and after it has, when the store notifies', async () => {
    const store = new Store({ top: 100 });
    // A view of the store (as the results screen is), mounted before the keeping listens to the store.
    const View = defineComponent({
      setup() {
        const state = useStore(store);
        return () => h('div', { top: state.value.top });
      },
    });
    const root = node();
    const app = renderer.createApp(View);
    app.mount(root);
    const view = root.children[0]!;
    expect(view.props.top).toBe(100);
    let kept: Promise<void> | undefined;
    // Its element is where the view says, less the scroll.
    const element = {
      isConnected: true,
      getBoundingClientRect: () => ({ top: (view.props.top as number) - (win.scrollY - 1000), bottom: 0 }),
    } as unknown as Element;
    store.subscribe(() => {
      kept = keepInPlace(
        () => ({ element }),
        () => undefined,
      );
    });
    store.set({ top: 571 });
    // The store notified the keeping before Vue rendered the change.
    expect(view.props.top).toBe(100);
    await kept;
    expect(view.props.top).toBe(571);
    expect(scrolls()).toEqual([1471]);
    app.unmount();
  });
});

/** An element of the page whose box `box` gives, and that holds `inside`. */
function element(box: () => { top: number; bottom: number; left?: number; right?: number }, inside: unknown[] = []) {
  const self = {
    isConnected: true,
    getBoundingClientRect: () => ({ left: 0, right: 1000, ...box() }),
    contains: (other: unknown) => other === self || inside.includes(other),
  };
  return self as typeof self & Element;
}
/** The plot's part of the page (from y = `top`, 600 px high) with its canvas 100 px below its top. */
function plot(top: { at: number }) {
  const focusable = { name: 'canvas' };
  const region = element(() => ({ top: top.at, bottom: top.at + 600 }), [focusable]);
  const canvas = element(() => ({ top: top.at + 100, bottom: top.at + 500 }));
  stops.push(preferPlace({ region: () => region, anchor: () => canvas }));
  return { region, canvas, focusable };
}
const act = (type: string, event: unknown = {}) => listeners.get(type)!(event);

describe('the reader’s place', () => {
  it('is the canvas while the pointer is over the plot, kept before the caller’s place, which is not measured', async () => {
    const top = { at: 200 };
    plot(top);
    act('pointermove', { clientX: 300, clientY: 400 });
    const place = vi.fn(() => undefined);
    // A Range above the plot is read: the plot moves down by 471 px.
    await keepInPlace(place, () => (top.at += 471));
    expect(place).not.toHaveBeenCalled();
    expect(scrolls()).toEqual([1471]);
  });

  it('measures the canvas after the change wherever it went, off the screen too', async () => {
    const top = { at: 600 };
    plot(top);
    act('wheel', { clientX: 300, clientY: 750 });
    await keepInPlace(NOWHERE, () => (top.at += 900));
    expect(scrolls()).toEqual([1900]);
  });

  it('is not the plot once a scroll took it from under the pointer, nor before the pointer comes over it', () => {
    const top = { at: 200 };
    plot(top);
    act('pointermove', { clientX: 300, clientY: 100 });
    expect(readerPlace()).toBeUndefined();
    act('pointermove', { clientX: 300, clientY: 250 });
    expect(readerPlace()).toBeDefined();
    top.at = -700;
    expect(readerPlace()).toBeUndefined();
  });

  it('is not the plot that a change brought under a pointer left over something else', () => {
    const top = { at: 200 };
    const { region } = plot(top);
    const elsewhere = element(() => ({ top: 0, bottom: 100 }));
    act('pointermove', { clientX: 300, clientY: 250, target: elsewhere });
    expect(readerPlace()).toBeUndefined();
    act('pointermove', { clientX: 310, clientY: 250, target: region });
    expect(readerPlace()).toBeDefined();
    // What the pointer was over left the page: the plot's box decides.
    Object.assign(elsewhere, { isConnected: false });
    act('pointermove', { clientX: 320, clientY: 250, target: elsewhere });
    expect(readerPlace()).toBeDefined();
  });

  it('is not the plot that a scroll brought under a still pointer, until the pointer moves', () => {
    const top = { at: 200 };
    const { region, focusable } = plot(top);
    page.activeElement = focusable;
    act('pointerup', { clientX: 300, clientY: 400, target: region });
    // A key on the plot's popup jumps to a Range: the focus goes to its label, the pointer stays.
    page.activeElement = { name: 'button' };
    act('keydown');
    page.activeElement = { name: 'label' };
    expect(readerPlace()).toBeUndefined();
    // The scroll brought the plot under the still pointer, and the browser sent a move where the pointer was.
    act('pointermove', { clientX: 300, clientY: 400, target: region });
    expect(readerPlace()).toBeUndefined();
    // The reader moves the pointer over the plot.
    act('pointermove', { clientX: 300, clientY: 401, target: region });
    expect(readerPlace()).toBeDefined();
  });

  it('is not the plot that a scroll brought under a still pointer at the first move the page hears', () => {
    const top = { at: 200 };
    const { region } = plot(top);
    // Keys only since the plot came: a jump to a Range focused its label, and its scroll brought the plot under the
    // pointer, which has not moved. The browser's move there is the first: no place of the pointer's to compare with,
    // but no movement either.
    page.activeElement = { name: 'label' };
    act('pointermove', { clientX: 300, clientY: 400, movementX: 0, movementY: 0, target: region });
    expect(readerPlace()).toBeUndefined();
    // The reader moves the pointer over the plot.
    act('pointermove', { clientX: 300, clientY: 401, movementX: 0, movementY: 1, target: region });
    expect(readerPlace()).toBeDefined();
  });

  it('is the plot that the wheel brought under the pointer, though the wheel was over something else before its scroll', () => {
    const top = { at: 900 };
    plot(top);
    const range = element(() => ({ top: 0, bottom: 800 }));
    act('pointermove', { clientX: 300, clientY: 400, movementX: 4, movementY: 2, target: range });
    expect(readerPlace()).toBeUndefined();
    // The wheel over a Range scrolls the page by 600 px: the plot comes under the still pointer.
    act('wheel', { clientX: 300, clientY: 400, target: range });
    top.at = 300;
    expect(readerPlace()).toBeDefined();
  });

  it('goes with the focus once the focus moved from where the pointer left it (a jump to a Range)', () => {
    const top = { at: 200 };
    const { focusable } = plot(top);
    page.activeElement = focusable;
    act('pointerup', { clientX: 300, clientY: 400 });
    expect(readerPlace()).toBeDefined();
    // The jump focuses the Range's label, above the plot; the pointer is still over the plot.
    page.activeElement = { name: 'label' };
    expect(readerPlace()).toBeUndefined();
  });

  it('goes with the focus after a key, wherever the pointer is', () => {
    const top = { at: 200 };
    const { focusable } = plot(top);
    act('pointermove', { clientX: 300, clientY: 50 });
    page.activeElement = focusable;
    act('keydown');
    expect(readerPlace()).toBeDefined();
    page.activeElement = { name: 'a field elsewhere' };
    act('keydown');
    expect(readerPlace()).toBeUndefined();
  });

  it('is not a canvas off the screen, nor one out of the page', () => {
    const top = { at: 200 };
    const { canvas, focusable } = plot(top);
    page.activeElement = focusable;
    act('keydown');
    top.at = 700; // the canvas starts at 800, the window's end
    expect(readerPlace()).toBeUndefined();
    top.at = -500; // it ends at 0
    expect(readerPlace()).toBeUndefined();
    top.at = 200;
    Object.assign(canvas, { isConnected: false });
    expect(readerPlace()).toBeUndefined();
  });

  it('ends with the last place preferred: the page stops listening and forgets the last act', () => {
    const top = { at: 200 };
    plot(top);
    act('pointermove', { clientX: 300, clientY: 400 });
    expect([...listeners.keys()].sort()).toEqual(['keydown', 'pointerdown', 'pointermove', 'pointerup', 'wheel']);
    for (const stop of stops.splice(0)) stop();
    expect(listeners.size).toBe(0);
    expect(readerPlace()).toBeUndefined();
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
