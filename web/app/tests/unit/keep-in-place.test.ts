// What is read keeps its place in the window (ui/keep-in-place.ts): the page scrolls by as much as the change moved it,
// once per update, to where it is drawn where it was (press-hold.ts's scrollToDraw), and not while a press keeps the
// pressed control in its place. The reader's place (the list of queries, a plot or a table under the pointer or with the
// focus, with the list, its canvas or its rows on the screen; else the control that the last key was pressed on, while it
// has the focus and is on the screen; a row of buttons under the pointer) is kept before the caller's.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRenderer, defineComponent, h, nextTick } from 'vue';
import { Store } from '../../src/application/store';
import { holdHeight, jumpTo, keepInPlace, listenToReader, NOWHERE, placeKept, pointedPlace, preferPlace, readerAnchor, topOf } from '../../src/ui/keep-in-place';
import { useStore } from '../../src/ui/useStore';

// vi.mock and vi.hoisted run before the imports.
const press = vi.hoisted(() => ({ held: false, ended: undefined as (() => void) | undefined }));
vi.mock('../../src/ui/press-hold', async (importOriginal) => ({
  ...(await importOriginal<typeof import('../../src/ui/press-hold')>()),
  pressHeld: () => press.held,
  onPressEnd: (listener: () => void) => {
    press.ended = listener;
    return () => (press.ended = undefined);
  },
}));

/** Where the page goes for a scroll to `top`: Chromium to the nearest whole px; WebKit drops the fraction; Firefox to `top`. */
const CHROMIUM = (top: number) => Math.round(top);
const WEBKIT = (top: number) => Math.trunc(top);
const FIREFOX = (top: number) => top;
/** Chromium at a zoom of 80 % and at a display scale of 125 %: to the nearest device px, 1.25 px and 0.8 px. */
const CHROMIUM_80 = (top: number) => Math.round(top / 1.25) * 1.25;
const CHROMIUM_125 = (top: number) => Math.round(top * 1.25) / 1.25;
/** Chromium at a display scale of 200 %: to the nearest device px, half a px. */
const CHROMIUM_200 = (top: number) => Math.round(top * 2) / 2;
/**
 * The window: scrolled 1000 px down at first, where `lands` takes a scroll, never above the page's top nor past its end
 * (`end`, its last scroll). Its page is drawn at device px: a box at the device px nearest its top in the layout (drawn()).
 */
const win = {
  scrollY: 0,
  innerHeight: 800,
  devicePixelRatio: 1,
  end: Infinity,
  lands: CHROMIUM,
  scrollTo: vi.fn((options: ScrollToOptions) => {
    win.scrollY = Math.min(win.end, Math.max(0, win.lands(options.top!)));
  }),
  innerWidth: 1000,
  resized: undefined as (() => void) | undefined,
  addEventListener: (_type: string, listener: () => void) => (win.resized = listener),
  removeEventListener: () => (win.resized = undefined),
};
/** Where a box whose top is `top` in the window is drawn: the device px nearest it. */
const drawn = (top: number) => Math.round(top * win.devicePixelRatio) / win.devicePixelRatio;
/** The page's listeners (the reader's acts), by event type. */
const listeners = new Map<string, (event: unknown) => void>();
const page = { activeElement: null as unknown };
/**
 * The page's body: where the focus is when no control has it. As a browser's, it is in the page and on the screen: it
 * holds the whole page, from its top to its end (20,000 px).
 */
const body = {
  name: 'body',
  isConnected: true,
  getBoundingClientRect: () => ({ top: -win.scrollY, bottom: 20000 - win.scrollY, left: 0, right: 1000 }),
};
/** What ends the places preferred in a test. */
const stops: (() => void)[] = [];

beforeEach(() => {
  press.held = false;
  press.ended = undefined;
  win.scrollY = 1000;
  win.innerWidth = 1000;
  win.devicePixelRatio = 1;
  win.end = Infinity;
  win.lands = CHROMIUM;
  win.scrollTo.mockClear();
  listeners.clear();
  page.activeElement = null;
  vi.stubGlobal('window', win);
  vi.stubGlobal('document', {
    get activeElement() {
      return page.activeElement;
    },
    body,
    // The page's scrolling element: the window's scroll, and its length as far as its end.
    scrollingElement: {
      get scrollTop() {
        return win.scrollY;
      },
      get clientHeight() {
        return win.innerHeight;
      },
      get scrollHeight() {
        return win.end + win.innerHeight;
      },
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
 * A place in the page whose top is `y` in the window, which a scroll moves; `move` takes it to `to` in the window at the
 * scroll it is then (nothing: it leaves the page), `at` is where it is.
 */
function placeAt(y: number) {
  let laid: number | undefined = y + win.scrollY;
  return {
    place: () => (laid === undefined ? undefined : laid - win.scrollY),
    move: (to: number | undefined) => () => {
      laid = to === undefined ? undefined : to + win.scrollY;
    },
    at: () => laid! - win.scrollY,
  };
}

describe('keepInPlace', () => {
  it('scrolls the page by as much as the change moved the place, after the update, to the whole px that draws it where it was', async () => {
    const p = placeAt(226);
    const kept = keepInPlace(p.place, p.move(697.75));
    expect(win.scrollTo).not.toHaveBeenCalled();
    await kept;
    expect(win.scrollTo).toHaveBeenCalledTimes(1);
    expect(win.scrollTo).toHaveBeenCalledWith({ top: 1472, behavior: 'instant' });
    expect(p.at()).toBe(225.75);
    expect(drawn(p.at())).toBe(226);
  });

  it('keeps a place that moved up too', async () => {
    const p = placeAt(500);
    await keepInPlace(p.place, p.move(380));
    expect(scrolls()).toEqual([880]);
    expect(p.at()).toBe(500);
  });

  // Review r1 of #2013, M1 (2026-12-09): a place left within half a px was drawn a px off where the fraction took it past
  // the middle of a px (100.375, drawn at 100, to 100.625, drawn at 101).
  it('scrolls for a fraction of a px that draws the place at another px, and for none that does not', async () => {
    const p = placeAt(100.375);
    await keepInPlace(p.place, p.move(100.4375));
    expect(win.scrollTo).not.toHaveBeenCalled();
    await keepInPlace(p.place, p.move(100.625));
    expect(scrolls()).toEqual([1001]);
    expect(p.at()).toBe(99.625);
    expect(drawn(p.at())).toBe(100);
  });

  // A subject chosen in the plot brings its heading, then its alignment, above it (WebKit, dev run 48221752632): the plot
  // went 0.5 px, then 0.75 px down (301.28125). The scroll nearest the place, 2378.5, drew it a px lower in each browser
  // (WebKit took it down to 2378, Firefox went there; review r1 of #2013, M1).
  for (const [browser, lands] of [
    ['Chromium', CHROMIUM],
    ['WebKit', WEBKIT],
    ['Firefox', FIREFOX],
  ] as const) {
    it(`draws a place moved by fractions of a px where it was, each time: nothing adds up (a page that scrolls as ${browser}'s)`, async () => {
      win.lands = lands;
      const p = placeAt(300.03125);
      await keepInPlace(p.place, p.move(300.03125 + 1378.5));
      expect(p.at()).toBe(299.53125);
      await keepInPlace(p.place, p.move(299.53125 + 471.75));
      expect(p.at()).toBe(300.28125);
      expect(scrolls()).toEqual([2379, 2850]);
      expect(drawn(p.at())).toBe(300);
    });
  }

  // Review r1 of #2013, H1 (2026-12-09): the place that the page could not keep at its top was taken back to where it
  // had been at the next change, 200 px down under the pointer.
  it('leaves a place that the page could not keep, at its top, where the page left it', async () => {
    win.scrollY = 100;
    const p = placeAt(500);
    // What is above shrinks by 300 px: the page goes to its top, the place to 300.
    await keepInPlace(p.place, p.move(200));
    expect(p.at()).toBe(300);
    // It grows back by 300 px: the place stays at 300.
    await keepInPlace(p.place, p.move(600));
    expect(p.at()).toBe(300);
    expect(scrolls()).toEqual([0, 300]);
  });

  // Review r3 of #2013, L5 (2026-12-10): a place that the page's top moved up by less than a step was carried, so the
  // next change aimed it back at its old row: drawn at 300 after the page went to its top, then at 301 again.
  it('leaves a place that the page could not keep by less than a step, at its top, where the page left it', async () => {
    for (const [dpr, lands, start] of [
      [1, CHROMIUM, 300.59375],
      [1, WEBKIT, 300.59375],
      [2, WEBKIT, 300.28125],
    ] as const) {
      win.devicePixelRatio = dpr;
      win.lands = lands;
      win.scrollY = 0;
      const p = placeAt(start);
      await keepInPlace(p.place, p.move(p.at() - 0.75));
      const clamped = drawn(p.at());
      expect(clamped).toBe(drawn(start) - 1);
      await keepInPlace(p.place, p.move(p.at() + 5));
      expect([dpr, drawn(p.at())]).toEqual([dpr, clamped]);
    }
  });

  // Likewise at the page's end: Chromium at a display scale of 200 % goes to the device px 1000.5, which the end (1000)
  // stops; the place is drawn half a px down, and stays there when the page can keep it again.
  it('leaves a place that the page could not keep by less than a step, at its end, where the page left it', async () => {
    win.devicePixelRatio = 2;
    win.lands = CHROMIUM_200;
    win.end = 1000;
    const p = placeAt(300.75);
    await keepInPlace(p.place, p.move(p.at() + 0.625));
    expect([scrolls(), win.scrollY, drawn(p.at())]).toEqual([[1000.5], 1000, 301.5]);
    // What is below grows: the page can keep the place again.
    win.end = Infinity;
    await keepInPlace(p.place, p.move(p.at() + 5));
    expect([win.scrollY, drawn(p.at())]).toEqual([1005, 301.5]);
  });

  it('goes to a whole px from a page that Firefox left at a fraction of one, and nowhere for no move', async () => {
    win.lands = FIREFOX;
    win.scrollY = 1000.4;
    const p = placeAt(300);
    await keepInPlace(p.place, () => undefined);
    expect(win.scrollTo).not.toHaveBeenCalled();
    await keepInPlace(p.place, p.move(310.5));
    expect(scrolls()).toEqual([1011]);
    expect(p.at()).toBeCloseTo(299.9, 9);
    expect(drawn(p.at())).toBe(300);
  });

  it('goes to the device px that draws the place where it was, where that is longer than a px (Chromium at a zoom of 80 %)', async () => {
    win.devicePixelRatio = 0.8;
    win.lands = CHROMIUM_80;
    const p = placeAt(100);
    // Drawn at the same device px (80): no scroll.
    await keepInPlace(p.place, p.move(100.546875));
    expect(win.scrollTo).not.toHaveBeenCalled();
    await keepInPlace(p.place, p.move(119.40625));
    expect(scrolls()).toEqual([1020]);
    expect(p.at()).toBe(99.40625);
    expect(drawn(p.at())).toBe(drawn(100));
  });

  it('goes to the device px where the page lands there, and else to the whole px (DPR 2 in WebKit, 125 % in Chromium)', async () => {
    win.devicePixelRatio = 2;
    win.lands = WEBKIT;
    const p = placeAt(300.03125);
    await keepInPlace(p.place, p.move(300.03125 + 1378.5));
    // The device px 2378.5 went down to 2378: the whole px, which draws it at the device px nearest its top, 300.
    expect(scrolls()).toEqual([2378.5, 2379]);
    expect(Math.round(p.at())).toBe(300);
    win.devicePixelRatio = 1.25;
    win.lands = CHROMIUM_125;
    win.scrollTo.mockClear();
    const q = placeAt(300.03125);
    await keepInPlace(q.place, q.move(300.03125 + 1378.5));
    expect(scrolls()).toHaveLength(1);
    expect(drawn(q.at())).toBe(drawn(300.03125));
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
    store.subscribe(() => {
      kept = keepInPlace(
        // Where the view says, less the scroll.
        () => (view.props.top as number) - (win.scrollY - 1000),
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
  const canvas = Object.assign(element(() => ({ top: top.at + 100, bottom: top.at + 500 })), { localName: 'canvas' });
  stops.push(preferPlace({ region: () => region, anchor: () => canvas }));
  return { region, canvas, focusable };
}
const act = (type: string, event: unknown = {}) => listeners.get(type)!(event);

describe('the reader’s place', () => {
  it('is the canvas while the pointer is over the plot, kept before the caller’s place, which is not measured', async () => {
    const top = { at: 200 };
    plot(top);
    act('pointermove', { clientX: 300, clientY: 400 });
    const place = vi.fn(() => 50);
    // A Range above the plot is read: the plot moves down by 471 px.
    await keepInPlace(place, () => (top.at += 471));
    expect(place).not.toHaveBeenCalled();
    expect(scrolls()).toEqual([1471]);
  });

  // WebKit draws a canvas at the whole px nearest its top, at DPR 2 too, and scrolls by whole px; Chromium at a display
  // scale scrolls by device px and draws it at the device px nearest its top, and Firefox scrolls to a fraction and draws
  // the page as scrolled to the whole px below (dpflake/f2d-probe, 2026-12-09). The canvas at 299.53125 px, 471.75 px
  // grown above it: the device px 1472 draws it at 299 in WebKit, the whole px 1471 at 300 (review of #2013, F2d).
  for (const [browser, lands, asked, top] of [
    ['WebKit', WEBKIT, [1471.5], 300.28125],
    ['Chromium at a display scale of 200 %', CHROMIUM_200, [1471.5, 1472], 299.28125],
    ['Firefox', FIREFOX, [1471.5, 1472], 299.28125],
  ] as const) {
    it(`draws the plot's canvas where it was at DPR 2, at the px of the steps the page scrolls by (${browser})`, async () => {
      win.devicePixelRatio = 2;
      win.lands = lands;
      // The plot's top in the window, which a scroll moves.
      const at = {
        laid: 199.53125 + win.scrollY,
        get at() {
          return this.laid - win.scrollY;
        },
        set at(y: number) {
          this.laid = y + win.scrollY;
        },
      };
      const { canvas } = plot(at);
      act('pointermove', { clientX: 300, clientY: 400 });
      const before = canvas.getBoundingClientRect().top;
      await keepInPlace(NOWHERE, () => (at.at += 471.75));
      expect(scrolls()).toEqual(asked);
      expect(canvas.getBoundingClientRect().top).toBe(top);
      // Where it is drawn: WebKit at the whole px nearest its top; Chromium at the device px nearest it; Firefox at the
      // device px nearest its place in the page, less the whole px below the scroll.
      const drawnAt = (y: number) =>
        browser === 'WebKit' ? Math.round(y) : browser === 'Firefox' ? drawn(y + win.scrollY) - Math.floor(win.scrollY) : drawn(y);
      expect(drawnAt(canvas.getBoundingClientRect().top)).toBe(browser === 'Firefox' ? drawn(before + 1000) - 1000 : drawnAt(before));
    });
  }

  // Review r3 of #2013, L5: WebKit at DPR 2 draws the canvas at the whole px nearest its top, which at the page's top went
  // from 300 to 299, though the device px nearest it stayed; aimed back at its old place, it went to 300 again.
  it('leaves the canvas that the page could not keep at its top where the page left it, at the whole px of WebKit', async () => {
    win.devicePixelRatio = 2;
    win.lands = WEBKIT;
    win.scrollY = 0;
    const at = {
      laid: 199.609375,
      get at() {
        return this.laid - win.scrollY;
      },
      set at(y: number) {
        this.laid = y + win.scrollY;
      },
    };
    const { canvas } = plot(at);
    act('pointermove', { clientX: 300, clientY: 400 });
    const drawnAt = () => Math.round(canvas.getBoundingClientRect().top);
    await keepInPlace(NOWHERE, () => (at.at -= 0.21875));
    expect([win.scrollY, drawnAt()]).toEqual([0, 299]);
    await keepInPlace(NOWHERE, () => (at.at += 5));
    expect([win.scrollY, drawnAt()]).toEqual([5, 299]);
  });

  // Review r4 of #2013, L6: the same for the canvas at the page's end, which stopped the scroll half a px short.
  it('leaves the canvas that the page could not keep at its end where the page left it (Chromium at 200 %)', async () => {
    win.devicePixelRatio = 2;
    win.lands = CHROMIUM_200;
    win.end = 1471;
    const at = {
      laid: 199.53125 + win.scrollY,
      get at() {
        return this.laid - win.scrollY;
      },
      set at(y: number) {
        this.laid = y + win.scrollY;
      },
    };
    const { canvas } = plot(at);
    act('pointermove', { clientX: 300, clientY: 400 });
    await keepInPlace(NOWHERE, () => (at.at += 471.75));
    const left = drawn(canvas.getBoundingClientRect().top);
    expect([scrolls(), win.scrollY, left]).toEqual([[1471.5], 1471, 300.5]);
    win.end = Infinity;
    await keepInPlace(NOWHERE, () => (at.at += 5));
    expect([win.scrollY, drawn(canvas.getBoundingClientRect().top)]).toEqual([1476, left]);
  });

  it('goes to the device px for what is no canvas, which WebKit draws at the device px nearest its top at DPR 2', async () => {
    win.devicePixelRatio = 2;
    win.lands = WEBKIT;
    const p = placeAt(299.53125);
    await keepInPlace(p.place, p.move(299.53125 + 471.75));
    expect(scrolls()).toEqual([1472]);
    expect(drawn(p.at())).toBe(drawn(299.53125));
  });

  // Review r2 of #2013, M3 (2026-12-09): WebKit at DPR 2 scrolls by whole px and draws a box at the device px nearest its
  // top, so at some changes no scroll draws the Range block where it was, and it is drawn half a px off. Measured afresh
  // at each keeping, those half px added up: 2.5 px off after 60 changes, 9 px after 300 (dpflake/rv2-probe). Kept where
  // the first keeping kept it, it stays within a device px of where it was drawn, and goes from one row to the next by no
  // more than that, at changes that the page can keep (here no top or end stops it; a place that they move stays where
  // they left it: the cases above).
  it('keeps a box within a device px of where it was drawn at first, change after change, in WebKit at DPR 2', async () => {
    win.devicePixelRatio = 2;
    win.lands = WEBKIT;
    win.scrollY = 50000;
    let seed = 2;
    const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
    for (const start of [300.03125, 300.28125]) {
      const p = placeAt(start);
      const first = drawn(p.at());
      const rows: number[] = [];
      for (let change = 0; change < 60; change += 1) {
        const was = drawn(p.at());
        // A line or two, or a section read, above it: whole px and 64ths.
        const grow = (random() < 0.5 ? Math.floor(random() * 7) - 3 : Math.floor(random() * 1200) - 300) + Math.floor(random() * 64) / 64;
        await keepInPlace(p.place, p.move(p.at() + grow));
        rows.push(drawn(p.at()) - first);
        expect(Math.abs(drawn(p.at()) - was)).toBeLessThanOrEqual(0.5);
      }
      expect(Math.max(...rows.map(Math.abs))).toBe(0.5);
    }
  });

  it('measures afresh a place that a scroll moved since the last keeping, and one that something else moved', async () => {
    win.devicePixelRatio = 2;
    win.lands = WEBKIT;
    const p = placeAt(400.28125);
    await keepInPlace(p.place, p.move(p.at() + 35.5));
    expect(p.at()).toBe(399.78125);
    // A scroll of half a px (Chromium at a display scale) takes it to 399.28125, drawn at 399.5: kept there, not taken
    // back to 400.5 where the first keeping kept it.
    win.scrollY += 0.5;
    await keepInPlace(p.place, p.move(p.at() + 35.5));
    expect(p.at()).toBe(399.28125);
    // A change that no keeping kept takes it 62/64 px down, drawn at 400.5: kept there, not taken back to 399.5.
    p.move(p.at() + 62 / 64)();
    await keepInPlace(p.place, p.move(p.at() + 36));
    expect(p.at()).toBe(400.25);
    expect(drawn(p.at())).toBe(400.5);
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
    expect(readerAnchor()).toBeUndefined();
    act('pointermove', { clientX: 300, clientY: 250 });
    expect(readerAnchor()).toBeDefined();
    top.at = -700;
    expect(readerAnchor()).toBeUndefined();
  });

  it('is not the plot that a change brought under a pointer left over something else', () => {
    const top = { at: 200 };
    const { region } = plot(top);
    const elsewhere = element(() => ({ top: 0, bottom: 100 }));
    act('pointermove', { clientX: 300, clientY: 250, target: elsewhere });
    expect(readerAnchor()).toBeUndefined();
    act('pointermove', { clientX: 310, clientY: 250, target: region });
    expect(readerAnchor()).toBeDefined();
    // What the pointer was over left the page: the plot's box decides.
    Object.assign(elsewhere, { isConnected: false });
    act('pointermove', { clientX: 320, clientY: 250, target: elsewhere });
    expect(readerAnchor()).toBeDefined();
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
    expect(readerAnchor()).toBeUndefined();
    // The scroll brought the plot under the still pointer, and the browser sent a move where the pointer was.
    act('pointermove', { clientX: 300, clientY: 400, target: region });
    expect(readerAnchor()).toBeUndefined();
    // The reader moves the pointer over the plot.
    act('pointermove', { clientX: 300, clientY: 401, target: region });
    expect(readerAnchor()).toBeDefined();
  });

  it('is not the plot that a scroll brought under a still pointer at the first move the page hears', () => {
    const top = { at: 200 };
    const { region } = plot(top);
    // Keys only since the plot came: a jump to a Range focused its label, and its scroll brought the plot under the
    // pointer, which has not moved. The browser's move there is the first: no place of the pointer's to compare with,
    // but no movement either.
    page.activeElement = { name: 'label' };
    act('pointermove', { clientX: 300, clientY: 400, movementX: 0, movementY: 0, target: region });
    expect(readerAnchor()).toBeUndefined();
    // The reader moves the pointer over the plot.
    act('pointermove', { clientX: 300, clientY: 401, movementX: 0, movementY: 1, target: region });
    expect(readerAnchor()).toBeDefined();
  });

  it('is the plot that the wheel brought under the pointer, though the wheel was over something else before its scroll', () => {
    const top = { at: 900 };
    plot(top);
    const range = element(() => ({ top: 0, bottom: 800 }));
    act('pointermove', { clientX: 300, clientY: 400, movementX: 4, movementY: 2, target: range });
    expect(readerAnchor()).toBeUndefined();
    // The wheel over a Range scrolls the page by 600 px: the plot comes under the still pointer.
    act('wheel', { clientX: 300, clientY: 400, target: range });
    top.at = 300;
    expect(readerAnchor()).toBeDefined();
  });

  it('goes with the focus once the focus moved from where the pointer left it (a jump to a Range)', () => {
    const top = { at: 200 };
    const { focusable } = plot(top);
    page.activeElement = focusable;
    act('pointerup', { clientX: 300, clientY: 400 });
    expect(readerAnchor()).toBeDefined();
    // The jump focuses the Range's label, above the plot; the pointer is still over the plot.
    page.activeElement = { name: 'label' };
    expect(readerAnchor()).toBeUndefined();
  });

  it('goes with the focus after a key, wherever the pointer is', () => {
    const top = { at: 200 };
    const { canvas, focusable } = plot(top);
    act('pointermove', { clientX: 300, clientY: 50 });
    page.activeElement = focusable;
    act('keydown');
    expect(readerAnchor()).toBe(canvas);
    // A key in a field elsewhere, in the page and on the screen: the reader is at that field, not at the plot, and the
    // field is what keeps its place.
    const field = element(() => ({ top: 20, bottom: 50 }));
    page.activeElement = field;
    act('keydown');
    expect(readerAnchor()).toBe(field);
  });

  it('is not a canvas off the screen, nor one out of the page', () => {
    const top = { at: 200 };
    const { canvas, focusable } = plot(top);
    page.activeElement = focusable;
    act('keydown');
    top.at = 700; // the canvas starts at 800, the window's end
    expect(readerAnchor()).toBeUndefined();
    top.at = -500; // it ends at 0
    expect(readerAnchor()).toBeUndefined();
    top.at = 200;
    Object.assign(canvas, { isConnected: false });
    expect(readerAnchor()).toBeUndefined();
  });

  it('ends with the last place preferred: the page stops listening and forgets the last act', () => {
    const top = { at: 200 };
    plot(top);
    act('pointermove', { clientX: 300, clientY: 400 });
    expect([...listeners.keys()].sort()).toEqual(['focusin', 'keydown', 'pointerdown', 'pointermove', 'pointerup', 'scroll', 'wheel']);
    for (const stop of stops.splice(0)) stop();
    expect(listeners.size).toBe(0);
    expect(readerAnchor()).toBeUndefined();
  });
});

describe('jumpTo', () => {
  /** What the page jumps to, `laid` px from the page's top: the jump scrolls the page to it. */
  function target(at: { laid: number }) {
    const self = element(() => ({ top: at.laid - win.scrollY, bottom: at.laid - win.scrollY + 20 }));
    return Object.assign(self, { scrollIntoView: () => void (win.scrollY = at.laid) });
  }
  /** The plot `laid` px from the page's top, which a scroll moves. */
  const plotAt = (at: { laid: number }) =>
    plot({
      get at() {
        return at.laid - win.scrollY;
      },
      set at(_y: number) {
        throw new Error('laid out by the page');
      },
    });

  for (const [when, before] of [['after', true], ['before', false]] as const) {
    it(`wins over a keeping that waits, where the page is updated ${when} it: the page stays at what it jumped to`, async () => {
      plotAt({ laid: 1200 });
      act('pointermove', { clientX: 300, clientY: 400 });
      const range = { laid: 2700 };
      const label = target(range);
      const kept = keepInPlace(NOWHERE, () => undefined);
      // The notice above both is a line longer.
      if (!before) range.laid += 22;
      jumpTo(label);
      if (before) range.laid += 22;
      await kept;
      expect(topOf(label)).toBe(0);
      expect(win.scrollY).toBe(2722);
    });
  }

  it('takes the reader from where they were, also where the focus stays there, until their next act', async () => {
    const at = { laid: 1200 };
    const { canvas, focusable } = plotAt(at);
    page.activeElement = focusable;
    act('keydown');
    expect(readerAnchor()).toBe(canvas);
    const range = { laid: 1500 };
    jumpTo(target(range));
    // The end of the page kept the plot on the screen: it is not the reader's place.
    win.scrollY = 1300;
    expect(readerAnchor()).toBeUndefined();
    act('keydown');
    expect(readerAnchor()).toBe(canvas);
  });
});

describe('holdHeight', () => {
  /** A notice at the page's top whose words are `words` px high, and the plot under it. */
  function noticeAndPlot() {
    win.scrollY = 0;
    const text = { words: 60, heading: 0, style: { minHeight: '' } };
    const height = () => Math.max(text.words, parseFloat(text.style.minHeight) || 0);
    const notice = Object.assign(
      element(() => ({ top: 100 - win.scrollY, bottom: 100 - win.scrollY + height(), height: height() })),
      { style: text.style },
    ) as unknown as HTMLElement;
    const { canvas, focusable } = plot({
      get at() {
        return 100 - win.scrollY + height() + text.heading;
      },
      set at(_y: number) {
        throw new Error('laid out by the page');
      },
    });
    stops.push(holdHeight(() => notice));
    return { text, height, canvas, focusable };
  }

  it('keeps the plot where it is at the page’s top as the notice above it gets shorter, until the pointer leaves it', async () => {
    const { text, height, canvas } = noticeAndPlot();
    act('pointermove', { clientX: 300, clientY: 400 });
    const before = topOf(canvas);
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect([height(), topOf(canvas), win.scrollY]).toEqual([60, before, 0]);
    act('pointermove', { clientX: 310, clientY: 400 });
    expect(height()).toBe(60);
    // A press on what is above the plot waits for its click.
    press.held = true;
    act('pointermove', { clientX: 310, clientY: 20 });
    expect(height()).toBe(60);
    press.held = false;
    act('pointermove', { clientX: 311, clientY: 20 });
    expect(height()).toBe(38);
  });

  it('lets a longer notice grow, and holds it at that height; a window of another width ends the hold, one of another height does not', async () => {
    const { text, height, canvas } = noticeAndPlot();
    act('pointermove', { clientX: 300, clientY: 400 });
    const before = topOf(canvas);
    await keepInPlace(NOWHERE, () => (text.words = 82));
    expect([height(), topOf(canvas), win.scrollY]).toEqual([82, before, 22]);
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect([height(), topOf(canvas)]).toEqual([82, before]);
    win.resized!();
    expect(height()).toBe(82);
    win.innerWidth = 600;
    win.resized!();
    expect(height()).toBe(38);
  });

  it('holds while the focus is in the plot, and ends as it leaves; what is below stays where the page scrolls that far', async () => {
    const { text, height, canvas, focusable } = noticeAndPlot();
    win.scrollY = 50;
    page.activeElement = focusable;
    act('keydown');
    const before = topOf(canvas);
    await keepInPlace(NOWHERE, () => (text.words = 38));
    act('pointermove', { clientX: 311, clientY: 20 });
    expect(height()).toBe(60);
    page.activeElement = body;
    act('focusin');
    expect([height(), topOf(canvas), win.scrollY]).toEqual([38, before, 28]);
  });

  it('ends as the press of a tap elsewhere ends, with no move of a pointer, and not before', async () => {
    const { text, height, focusable } = noticeAndPlot();
    act('pointerdown', { clientX: 300, clientY: 400 });
    page.activeElement = focusable;
    act('pointerup', { clientX: 300, clientY: 400 });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    // The press that chose a row in the plot ends: the reader is still there.
    press.ended!();
    expect(height()).toBe(60);
    const other = element(() => ({ top: 20, bottom: 40 }));
    press.held = true;
    act('pointerdown', { clientX: 310, clientY: 30, target: other });
    act('pointerup', { clientX: 310, clientY: 30, target: other });
    // A finger's focus moves after its release.
    page.activeElement = other;
    act('focusin');
    expect(height()).toBe(60);
    press.held = false;
    press.ended!();
    expect(height()).toBe(38);
  });

  it('ends as the last place leaves the page, and stays as another one leaves', async () => {
    const { text, height, focusable } = noticeAndPlot();
    const stopOther = preferPlace({ region: () => undefined, anchor: () => undefined });
    page.activeElement = focusable;
    act('keydown');
    await keepInPlace(NOWHERE, () => (text.words = 38));
    stopOther();
    expect(height()).toBe(60);
    // The filters hide every subject.
    stops.shift()!();
    expect([height(), listeners.size]).toEqual([38, 0]);
  });

  it('waits for a press that holds as the last place leaves the page', async () => {
    const { text, height, focusable } = noticeAndPlot();
    page.activeElement = focusable;
    act('keydown');
    await keepInPlace(NOWHERE, () => (text.words = 38));
    press.held = true;
    stops.shift()!();
    expect(height()).toBe(60);
    press.held = false;
    press.ended!();
    expect(height()).toBe(38);
  });

  it('stays as another place leaves in an update that moved the plot, which the page has not scrolled back yet', async () => {
    const { text, height } = noticeAndPlot();
    const stopOther = preferPlace({ region: () => undefined, anchor: () => undefined });
    act('pointermove', { clientX: 300, clientY: 170 });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect(height()).toBe(60);
    // A heading comes between the notice and the plot: until the page scrolls by as much, the pointer is above the plot.
    const kept = keepInPlace(NOWHERE, () => (text.heading = 30));
    stopOther();
    await kept;
    expect([height(), win.scrollY]).toEqual([60, 30]);
  });

  it('ends once a scroll has taken the plot from under the pointer (a finger), as the scroll stops', async () => {
    vi.useFakeTimers();
    try {
      const { text, height } = noticeAndPlot();
      act('pointerdown', { clientX: 300, clientY: 400 });
      await keepInPlace(NOWHERE, () => (text.words = 38));
      win.scrollY = 100;
      act('scroll');
      vi.advanceTimersByTime(1000);
      expect(height()).toBe(60);
      win.scrollY = 600;
      act('scroll');
      expect(height()).toBe(60);
      vi.advanceTimersByTime(1000);
      expect([height(), win.scrollY]).toEqual([38, 578]);
    } finally {
      vi.useRealTimers();
    }
  });

  it('stays at a key pressed with the focus elsewhere while the pointer rests on the plot, and ends as the pointer leaves', async () => {
    const { text, height, canvas } = noticeAndPlot();
    page.activeElement = body;
    act('pointermove', { clientX: 300, clientY: 400 });
    const before = topOf(canvas);
    await keepInPlace(NOWHERE, () => (text.words = 38));
    // Shift alone too.
    act('keydown');
    expect([height(), topOf(canvas)]).toEqual([60, before]);
    // Nor does the check after the next keeping end it.
    await keepInPlace(() => 0, () => undefined);
    expect([height(), topOf(canvas)]).toEqual([60, before]);
    act('pointermove', { clientX: 300, clientY: 20 });
    expect(height()).toBe(38);
  });

  it('starts after such a key too', async () => {
    const { text, height, canvas } = noticeAndPlot();
    page.activeElement = body;
    act('pointermove', { clientX: 300, clientY: 400 });
    act('keydown');
    const before = topOf(canvas);
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect([height(), topOf(canvas)]).toEqual([60, before]);
  });

  for (const [last, acts] of [
    ['the pointer', ['keydown', 'pointermove']],
    ['Tab', ['pointermove', 'keydown']],
  ] as const) {
    it(`stays as the notice’s Cancel leaves with the focus, while the pointer rests on the plot (the last act: ${last})`, async () => {
      const { text, height, canvas } = noticeAndPlot();
      const cancel = element(() => ({ top: 110, bottom: 130 }));
      page.activeElement = cancel;
      for (const type of acts) act(type, { clientX: 300, clientY: 400 });
      const before = topOf(canvas);
      const kept = keepInPlace(NOWHERE, () => {
        text.words = 38;
        cancel.isConnected = false;
      });
      // The focus goes to the notice.
      page.activeElement = element(() => ({ top: 100, bottom: 160 }));
      act('focusin');
      await kept;
      expect([height(), topOf(canvas), win.scrollY]).toEqual([60, before, 0]);
    });
  }

  it('ends at a key once a scroll has taken the plot from under the resting pointer', async () => {
    const { text, height } = noticeAndPlot();
    page.activeElement = body;
    act('pointermove', { clientX: 300, clientY: 400 });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    win.scrollY = 600;
    act('keydown');
    expect(height()).toBe(38);
  });

  it('ends at a key pressed with the focus elsewhere after a tap on the plot: a finger leaves no pointer there', async () => {
    const { text, height } = noticeAndPlot();
    page.activeElement = body;
    act('pointerdown', { clientX: 300, clientY: 400, pointerType: 'touch' });
    act('pointerup', { clientX: 300, clientY: 400, pointerType: 'touch' });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect(height()).toBe(60);
    act('keydown');
    expect(height()).toBe(38);
  });

  it('does not start after such a key while the pointer rests on a place above the notice', async () => {
    const { text, height } = noticeAndPlot();
    // The list of queries.
    const list = element(() => ({ top: 10 - win.scrollY, bottom: 90 - win.scrollY }));
    stops.push(preferPlace({ region: () => list, anchor: () => list }));
    page.activeElement = body;
    act('pointermove', { clientX: 300, clientY: 50 });
    act('keydown');
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect(height()).toBe(38);
  });

  it('does not start after such a key while the canvas of the plot under the pointer is off the screen', async () => {
    const { text, height, canvas } = noticeAndPlot();
    // The canvas ends 660 px from the page's top; the plot, 100 px below it.
    win.scrollY = 670;
    expect(canvas.getBoundingClientRect().bottom).toBeLessThan(0);
    page.activeElement = body;
    act('pointermove', { clientX: 300, clientY: 50 });
    act('keydown');
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect(height()).toBe(38);
  });

  it('does not hold while the reader is at no place', async () => {
    const { text, height } = noticeAndPlot();
    act('pointermove', { clientX: 300, clientY: 20 });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect(height()).toBe(38);
  });
});

describe('pointedPlace: a row of buttons', () => {
  /** A notice at `y` in the page whose words are 60 px high, the row of buttons under it (30 px high), and a place read further down. */
  function noticeAndRow(y: number) {
    const text = { words: 60, style: { minHeight: '' } };
    const height = () => Math.max(text.words, parseFloat(text.style.minHeight) || 0);
    const notice = Object.assign(
      element(() => ({ top: y - win.scrollY, bottom: y - win.scrollY + height(), height: height() })),
      { style: text.style },
    ) as unknown as HTMLElement;
    const button = { name: 'button' };
    const inside: unknown[] = [button];
    const row = element(() => ({ top: y - win.scrollY + height(), bottom: y - win.scrollY + height() + 30 }), inside);
    stops.push(holdHeight(() => notice), preferPlace(pointedPlace(() => row)));
    return { text, height, row, button, inside, read: () => y - win.scrollY + height() + 200 };
  }

  it('stays under the pointer as the notice above it grows, before the caller’s place, which is not measured', async () => {
    const { text, row } = noticeAndRow(1100);
    act('pointermove', { clientX: 300, clientY: 170 });
    expect(readerAnchor()).toBe(row);
    const place = vi.fn(() => 50);
    await keepInPlace(place, () => (text.words = 82));
    expect(place).not.toHaveBeenCalled();
    expect([topOf(row), scrolls()]).toEqual([160, [1022]]);
  });

  it('stays under the pointer at the page’s top as the notice gets shorter; the notice does so once the pointer leaves, with the focus still in the row', async () => {
    win.scrollY = 0;
    const { text, height, row, button } = noticeAndRow(100);
    act('pointermove', { clientX: 300, clientY: 170 });
    page.activeElement = button;
    act('pointerdown', { clientX: 300, clientY: 170 });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    expect([height(), topOf(row)]).toEqual([60, 160]);
    act('pointermove', { clientX: 310, clientY: 175 });
    expect(height()).toBe(60);
    act('pointermove', { clientX: 310, clientY: 400 });
    expect([height(), topOf(row)]).toEqual([38, 138]);
  });

  it('leaves the caller’s place kept with the focus in the row and the pointer elsewhere, once a key scrolled the page', async () => {
    const { text, row, button, read } = noticeAndRow(1100);
    act('pointermove', { clientX: 300, clientY: 700 });
    page.activeElement = button;
    act('keydown', { key: 'PageDown' });
    win.scrollY += 40;
    expect(readerAnchor()).toBeUndefined();
    const place = vi.fn(read);
    await keepInPlace(place, () => (text.words = 82));
    expect(place).toHaveBeenCalled();
    expect([topOf(row), win.scrollY]).toEqual([120, 1062]);
  });

  it('is not the reader’s place where a change brought it under the pointer, with the focus in it (a file of Download chosen)', async () => {
    const { text, row, button, inside } = noticeAndRow(1100);
    // The open list is in the row's band, its item under the pointer.
    const item = element(() => ({ top: 195, bottom: 215 }));
    inside.push(item);
    act('pointermove', { clientX: 300, clientY: 200, target: item });
    act('pointerdown', { clientX: 300, clientY: 200, target: item });
    act('pointerup', { clientX: 300, clientY: 200, target: item });
    // The choice closes the list and takes the focus to the button.
    inside.pop();
    item.isConnected = false;
    page.activeElement = button;
    await keepInPlace(NOWHERE, () => (text.words = 93));
    expect(topOf(row)).toBe(193);
    // A move of the still pointer, which the page's change sends, is not one to the row.
    act('pointermove', { clientX: 300, clientY: 200, movementX: 0, movementY: 0, target: button });
    expect(readerAnchor()).toBeUndefined();
    await keepInPlace(NOWHERE, () => (text.words = 60));
    expect([topOf(row), scrolls()]).toEqual([160, []]);
    // The wheel scrolls the page: what it brings under the pointer is where the reader is.
    win.scrollY -= 30;
    act('wheel', { clientX: 300, clientY: 200 });
    expect(readerAnchor()).toBe(row);
  });

  it('stays at a key pressed in it with the pointer over it, as the notice gets shorter at the page’s top', async () => {
    win.scrollY = 0;
    const { text, height, button } = noticeAndRow(100);
    act('pointermove', { clientX: 300, clientY: 170, target: button });
    page.activeElement = button;
    act('keydown', { key: 'Enter' });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    act('keydown', { key: 'Enter' });
    expect(height()).toBe(60);
    act('pointermove', { clientX: 310, clientY: 20, target: null });
    expect(height()).toBe(38);
  });

  /** The plot below the row, `at` px from the window's top, which has the focus. */
  function focusedPlotBelow(at = 400) {
    const { canvas, focusable } = plot({ at });
    page.activeElement = focusable;
    return { canvas, focusable };
  }

  it('the notice held for it gets shorter once the pointer leaves, with the focus in a place below (a subject’s row)', async () => {
    win.scrollY = 0;
    const { text, height, button } = noticeAndRow(100);
    focusedPlotBelow();
    act('pointermove', { clientX: 300, clientY: 170, target: button });
    await keepInPlace(NOWHERE, () => (text.words = 38));
    await keepInPlace(NOWHERE, () => undefined);
    act('pointermove', { clientX: 310, clientY: 175, target: button });
    expect(height()).toBe(60);
    act('pointermove', { clientX: 310, clientY: 20, target: null });
    expect(height()).toBe(38);
  });

  for (const [where, at, left] of [
    ['on the screen, where the key was pressed: it stays held', 400, 60],
    ['off the screen: it gets shorter', 4000, 38],
  ] as const) {
    it(`the notice held as the pointer rests on the row, after a key with the focus in a place below ${where} once the pointer leaves`, async () => {
      win.scrollY = 0;
      const { text, height, button } = noticeAndRow(100);
      act('pointermove', { clientX: 300, clientY: 170, target: button });
      const { canvas } = focusedPlotBelow(at);
      act('keydown', { key: 'ArrowDown' });
      expect(readerAnchor()).toBe(at === 400 ? canvas : undefined);
      await keepInPlace(NOWHERE, () => (text.words = 38));
      expect(height()).toBe(60);
      act('pointermove', { clientX: 310, clientY: 20, target: null });
      expect(height()).toBe(left);
    });
  }

  for (const [what, changes, left] of [
    ['with no change meanwhile: it stays held', false, 60],
    ['which a change met there: it gets shorter', true, 38],
  ] as const) {
    it(`the notice held for a place below that was clicked and has the focus, as the pointer comes to the row and leaves it, ${what}`, async () => {
      win.scrollY = 0;
      const { text, height, button } = noticeAndRow(100);
      const { canvas, focusable } = focusedPlotBelow();
      act('pointerdown', { clientX: 300, clientY: 550, target: canvas });
      page.activeElement = focusable;
      act('pointerup', { clientX: 300, clientY: 550, target: canvas });
      await keepInPlace(NOWHERE, () => (text.words = 38));
      act('pointermove', { clientX: 300, clientY: 170, target: button });
      if (changes) await keepInPlace(NOWHERE, () => undefined);
      act('pointermove', { clientX: 310, clientY: 20, target: null });
      expect(height()).toBe(left);
      page.activeElement = body;
      act('focusin');
      expect(height()).toBe(38);
    });
  }
});

describe('a key that does nothing by itself, after the pointer’s last act', () => {
  /** The plot `laid` px from the page's top, with the pointer moved onto it (`move`: the rest of its event). */
  function plotUnderPointer(laid: number, scrollY: number, move: object = {}) {
    win.scrollY = scrollY;
    const at = { laid };
    const { canvas, focusable } = plot({
      get at() {
        return at.laid - win.scrollY;
      },
      set at(_y: number) {
        throw new Error('laid out by the page');
      },
    });
    act('pointermove', { clientX: 300, clientY: 400, pointerType: 'mouse', ...move });
    return { at, canvas, focusable };
  }
  /** Something `top` px from the page's top, 30 px high. */
  const laidAt = (top: number) => element(() => ({ top: top - win.scrollY, bottom: top + 30 - win.scrollY }));
  const key = (name: string) => act('keydown', { key: name });
  /** A line of 22 px that comes above the plot; how far the page scrolled for it. */
  async function lineComes(at: { laid: number }): Promise<number> {
    const before = win.scrollY;
    await keepInPlace(NOWHERE, () => (at.laid += 22));
    return win.scrollY - before;
  }

  for (const [where, focus, keys] of [
    ['with the focus on nothing', () => body, ['Shift']],
    ['with the focus on nothing, a key that is no modifier', () => body, ['Control', 'c']],
    ['with the focus on a control off the screen', () => laidAt(5000), ['Shift']],
    ['with the focus on a control on the screen', () => laidAt(120), ['Shift']],
  ] as const) {
    for (const [what, by, scrollY] of [
      ['comes, at the page’s top', 22, 0],
      ['comes, scrolled', 22, 90],
      ['goes, scrolled', -22, 90],
    ] as const) {
      it(`leaves the plot under the pointer kept, ${where}, as a line above it ${what}, and at the next one`, async () => {
        page.activeElement = focus();
        const { at, canvas } = plotUnderPointer(160, scrollY);
        keys.forEach(key);
        const before = topOf(canvas);
        for (const lines of [1, 2]) {
          await keepInPlace(NOWHERE, () => (at.laid += by));
          expect([topOf(canvas), win.scrollY]).toEqual([before, scrollY + lines * by]);
        }
      });
    }
  }

  for (const [where, focus, keys] of [
    ['a modifier with the focus on a control', () => laidAt(5000), ['Shift']],
    ['a modifier with the focus on nothing', () => body, ['Shift']],
    ['a key that is no modifier with the focus on nothing', () => body, ['Control', 'c']],
  ] as const) {
    it(`leaves the plot kept also after a line for which the browser itself scrolled the page (its scroll anchoring): ${where}`, async () => {
      page.activeElement = focus();
      const { at, canvas } = plotUnderPointer(160, 90);
      keys.forEach(key);
      // As Vue updates the page, after the store's change.
      await keepInPlace(NOWHERE, () => void Promise.resolve().then(() => ((at.laid += 22), (win.scrollY += 22))));
      expect([topOf(canvas), win.scrollY]).toEqual([170, 112]);
      expect(await lineComes(at)).toBe(22);
    });
  }

  for (const [where, focused] of [
    ['with the focus in it', true],
    ['with the focus on nothing', false],
  ] as const) {
    it(`leaves the plot kept, ${where}, after a modifier and a line that no keeping covers, for which the browser scrolled the page`, async () => {
      const { at, focusable } = plotUnderPointer(160, 90);
      page.activeElement = focused ? focusable : body;
      act('pointermove', { clientX: 300, clientY: 401, pointerType: 'mouse' });
      key('Shift');
      at.laid += 22;
      win.scrollY += 22;
      expect(await lineComes(at)).toBe(22);
    });
  }

  it('leaves the plot kept before the caller’s place, which is not measured, as without the key', async () => {
    page.activeElement = body;
    const { at } = plotUnderPointer(160, 90);
    key('Shift');
    const place = vi.fn(() => 50);
    await keepInPlace(place, () => (at.laid += 22));
    expect(place).not.toHaveBeenCalled();
    expect(win.scrollY).toBe(112);
  });

  it('keeps no plot that a key’s scroll brought under the pointer, whatever keys come after it', async () => {
    page.activeElement = body;
    const { at } = plotUnderPointer(1200, 1000);
    key('PageDown');
    win.scrollY = 1100;
    expect(await lineComes(at)).toBe(0);
    for (const next of ['Shift', 'Control', 'c', 'End']) {
      key(next);
      expect(await lineComes(at), next).toBe(0);
    }
    // The pointer's next act.
    act('pointermove', { clientX: 300, clientY: 401 });
    key('Shift');
    expect(await lineComes(at)).toBe(22);
  });

  it('keeps no plot that the page’s own jump brought under the pointer, whatever keys come after it', async () => {
    page.activeElement = body;
    const { at, canvas } = plotUnderPointer(1200, 1000);
    const label = laidAt(1100);
    jumpTo(Object.assign(label, { scrollIntoView: () => void (win.scrollY = 1100) }));
    const states: [string, () => void][] = [
      ['the jump', () => undefined],
      // WebKit sends a move of the still pointer after a scroll, over what came under it.
      ['a still pointer’s move', () => act('pointermove', { clientX: 300, clientY: 400, movementX: 0, movementY: 0, target: canvas })],
      ['Shift', () => key('Shift')],
      ['the focus on the alignment', () => (page.activeElement = label)],
      ['Tab to "Next Match"', () => (key('Tab'), (page.activeElement = laidAt(1100)))],
      ['ArrowDown', () => (key('ArrowDown'), (win.scrollY += 40))],
      ['the control with the focus left the page', () => (page.activeElement = body)],
      ['Shift after it', () => key('Shift')],
    ];
    for (const [state, enter] of states) {
      enter();
      expect(await lineComes(at), state).toBe(0);
    }
    act('pointermove', { clientX: 300, clientY: 401 });
    key('Shift');
    expect(await lineComes(at)).toBe(22);
  });

  for (const last of ['a move', 'the wheel'] as const) {
    it(`is not Enter on "Next" off the screen, ${last} before it: the plot that comes up as the alignment under the pointer goes is not kept`, async () => {
      page.activeElement = laidAt(5000);
      const text = Object.assign(element(() => ({ top: 1020 - win.scrollY, bottom: 1500 - win.scrollY })), { isConnected: true });
      const { at } = plotUnderPointer(1550, 1000, { target: text });
      if (last === 'the wheel') act('wheel', { clientX: 300, clientY: 400, target: text });
      key('Enter');
      // The next subject: its alignment is being read, then comes.
      await keepInPlace(NOWHERE, () => {
        text.isConnected = false;
        at.laid -= 300;
      });
      expect(win.scrollY).toBe(1000);
      await keepInPlace(NOWHERE, () => (at.laid += 300));
      expect(win.scrollY).toBe(1000);
    });
  }

  it('is not a Tab: the focus is on a control since, and the plot is not kept', async () => {
    page.activeElement = body;
    const { at } = plotUnderPointer(160, 90);
    key('Tab');
    page.activeElement = laidAt(120);
    expect(await lineComes(at)).toBe(0);
  });

  it('leaves the control kept that the key before it was pressed on', async () => {
    const control = laidAt(5000);
    page.activeElement = control;
    const { at } = plotUnderPointer(160, 4500);
    key('Enter');
    key('Shift');
    expect(readerAnchor()).toBe(control);
    expect(await lineComes(at)).toBe(0);
    // Also after a key on it that scrolled the page.
    key('ArrowDown');
    win.scrollY += 40;
    expect(readerAnchor()).toBeUndefined();
    key('Shift');
    expect(readerAnchor()).toBe(control);
  });

  it('is an act after a finger’s tap, which leaves no pointer behind', async () => {
    page.activeElement = body;
    const { at } = plotUnderPointer(160, 90, { pointerType: 'touch' });
    key('Shift');
    expect(await lineComes(at)).toBe(0);
  });
});

describe('the control that the last key was pressed on', () => {
  /** A button 30 px high at `top.at` in the window ("Show earlier matches", "Show later matches"). */
  const button = (top: { at: number }) => element(() => ({ top: top.at, bottom: top.at + 30 }));
  /** The Dot Plot in the page, far below the window: the page listens, and the reader is not at the plot. */
  const plotBelow = () => plot({ at: 5000 });

  it('keeps its place while it has the focus and is on the screen, before the caller’s place, which is not measured', async () => {
    plotBelow();
    const top = { at: 342 };
    const pressed = button(top);
    page.activeElement = pressed;
    act('keydown');
    expect(readerAnchor()).toBe(pressed);
    const place = vi.fn(() => 386);
    // "Show later matches" from the keyboard: the 25 Ranges it brings come above it, 900 px.
    await keepInPlace(place, () => (top.at += 900));
    expect(place).not.toHaveBeenCalled();
    expect(scrolls()).toEqual([1900]);
  });

  it('is heard with no place preferred: the page listens while a view that keeps places asks it', async () => {
    stops.push(listenToReader());
    expect([...listeners.keys()].sort()).toEqual(['focusin', 'keydown', 'pointerdown', 'pointermove', 'pointerup', 'scroll', 'wheel']);
    const top = { at: 342 };
    const pressed = button(top);
    page.activeElement = pressed;
    act('keydown');
    expect(readerAnchor()).toBe(pressed);
    // "Show earlier matches" from the keyboard: the Ranges it brings come under it, and push the Range read down; the
    // button stays, and so does the page.
    const range = placeAt(386);
    await keepInPlace(range.place, range.move(386 + 5400));
    expect(scrolls()).toEqual([]);
  });

  it('is not the control once the focus moved since the key (Tab), nor the page’s body', () => {
    plotBelow();
    const pressed = button({ at: 342 });
    page.activeElement = pressed;
    act('keydown');
    page.activeElement = button({ at: 380 });
    expect(readerAnchor()).toBeUndefined();
    // A key with the focus on no control (a click on text took it to the body): the body is in the page and on the
    // screen, but it is no control that a key was pressed on.
    page.activeElement = body;
    act('keydown');
    expect(readerAnchor()).toBeUndefined();
    page.activeElement = null;
    act('keydown');
    expect(readerAnchor()).toBeUndefined();
  });

  it('is not a control off the screen, nor one out of the page', () => {
    plotBelow();
    const top = { at: 342 };
    const pressed = button(top);
    page.activeElement = pressed;
    act('keydown');
    top.at = 800; // it starts at the window's end
    expect(readerAnchor()).toBeUndefined();
    top.at = -30; // it ends at 0
    expect(readerAnchor()).toBeUndefined();
    top.at = 799;
    expect(readerAnchor()).toBe(pressed);
    Object.assign(pressed, { isConnected: false });
    expect(readerAnchor()).toBeUndefined();
  });

  it('is not the control after a pointer act or a wheel, but is after a still pointer’s move', () => {
    plotBelow();
    const pressed = button({ at: 342 });
    page.activeElement = pressed;
    for (const [type, event] of [
      ['pointerdown', { clientX: 300, clientY: 350, target: pressed }],
      ['pointerup', { clientX: 300, clientY: 350, target: pressed }],
      ['pointermove', { clientX: 310, clientY: 352, movementX: 10, movementY: 2, target: pressed }],
      ['wheel', { clientX: 310, clientY: 352, target: pressed }],
    ] as const) {
      act('keydown');
      expect(readerAnchor(), `the key before the ${type}`).toBe(pressed);
      act(type, event);
      expect(readerAnchor(), `after the ${type}`).toBeUndefined();
    }
    act('keydown');
    // The page moved under the still pointer (a scroll): no act of the reader's.
    act('pointermove', { clientX: 310, clientY: 352, movementX: 0, movementY: 0, target: pressed });
    expect(readerAnchor()).toBe(pressed);
  });

  it('stays the control after the page’s own keeping scrolled the page, change after change', async () => {
    plotBelow();
    // A button laid in the page, which a scroll moves.
    let laid = 342 + win.scrollY;
    const pressed = element(() => ({ top: laid - win.scrollY, bottom: laid - win.scrollY + 30 }));
    page.activeElement = pressed;
    act('keydown');
    // "Show later matches": the Ranges come above it; then their sections are read, above it too.
    await keepInPlace(NOWHERE, () => (laid += 900));
    expect(readerAnchor()).toBe(pressed);
    await keepInPlace(NOWHERE, () => (laid += 450));
    expect(scrolls()).toEqual([1900, 2350]);
    expect(laid - win.scrollY).toBe(342);
  });

  it('is not the control once a key scrolled the page (an arrow, Page Down), nor after the page’s keeping since: the caller’s place is kept', async () => {
    plotBelow();
    // The button, laid in the page below the Range read, which a scroll moves.
    const at = placeAt(600);
    const pressed = element(() => ({ top: at.at(), bottom: at.at() + 30 }));
    page.activeElement = pressed;
    act('keydown');
    // The arrow's own scroll, 40 px.
    win.scrollY += 40;
    expect(readerAnchor()).toBeUndefined();
    // A section above the Range read comes, 300 px: the Range read keeps its place, and the button below it with it.
    const read = placeAt(10);
    await keepInPlace(read.place, () => {
      read.move(310)();
      at.move(at.at() + 300)();
    });
    expect(scrolls()).toEqual([1340]);
    expect(at.at()).toBe(560);
    // The page's own scroll is no act of the reader's: the key still scrolled the page since it was pressed. A section of
    // the Range read comes under its top and takes the button 100 px down: the Range read is kept, and the page stays.
    expect(readerAnchor()).toBeUndefined();
    await keepInPlace(read.place, at.move(660));
    expect(scrolls()).toEqual([1340]);
    expect(read.at()).toBe(10);
  });

  it('comes after the Dot Plot’s place: a key with the focus in the plot keeps its canvas', () => {
    const { canvas, focusable } = plot({ at: 200 });
    Object.assign(focusable, { isConnected: true, getBoundingClientRect: () => ({ top: 650, bottom: 680, left: 0, right: 100 }) });
    page.activeElement = focusable;
    act('keydown');
    expect(readerAnchor()).toBe(canvas);
  });

  it('ends with the last listening: the page stops listening and forgets the key; a stop ends only its own', () => {
    const first = listenToReader();
    const second = listenToReader();
    const pressed = button({ at: 342 });
    page.activeElement = pressed;
    act('keydown');
    first();
    first();
    expect(listeners.size).toBe(7);
    expect(readerAnchor()).toBe(pressed);
    second();
    expect(listeners.size).toBe(0);
    expect(readerAnchor()).toBeUndefined();
  });
});

describe('the place that the last keeping kept (placeKept)', () => {
  it('is the caller’s place that the last keeping kept, while the page and the place are where it left them', async () => {
    // "Show earlier matches" clicked: the Ranges that it brings come above the Range being read, which keeps its place.
    const read = placeAt(386.1875);
    await keepInPlace(read.place, read.move(386.1875 + 3750));
    expect(read.at()).toBe(386.1875);
    expect(placeKept()?.()).toBe(386.1875);
    // Their sections are read, above it too: kept as the place read, it keeps its place again.
    await keepInPlace(placeKept()!, read.move(386.1875 + 942));
    expect(read.at()).toBe(386.1875);
    // A change that keeps no place (nothing of the caller's, no reader's place) leaves it the place kept.
    await keepInPlace(NOWHERE, () => undefined);
    expect(placeKept()?.()).toBe(386.1875);
    expect(scrolls()).toEqual([4750, 5692]);
  });

  it('is nothing once a scroll moved the page since, a change that no keeping kept moved the place, or it left the page', async () => {
    const read = placeAt(386);
    await keepInPlace(read.place, read.move(800));
    win.scrollY += 40;
    expect(placeKept()).toBeUndefined();
    await keepInPlace(read.place, read.move(read.at() + 100));
    expect(placeKept()?.()).toBe(346);
    read.move(read.at() + 62)();
    expect(placeKept()).toBeUndefined();
    await keepInPlace(read.place, read.move(read.at() + 100));
    expect(placeKept()?.()).toBe(408);
    read.move(undefined)();
    expect(placeKept()).toBeUndefined();
  });

  it('is nothing after a scroll, though what came above the place as the page scrolled left it where it was', async () => {
    const read = placeAt(386);
    await keepInPlace(read.place, read.move(800));
    expect(placeKept()?.()).toBe(386);
    // The reader scrolls the page 40 px down as a section of 40 px comes above the place: it is where it was, the page
    // is not.
    win.scrollY += 40;
    read.move(read.at() + 40)();
    expect(read.at()).toBe(386);
    expect(placeKept()).toBeUndefined();
  });

  it('is nothing after a keeping that the page’s top stopped, or that kept the reader’s place', async () => {
    win.scrollY = 100;
    const read = placeAt(500);
    // What is above shrinks by 300 px: the page goes to its top, the place to 300.
    await keepInPlace(read.place, read.move(200));
    expect(read.at()).toBe(300);
    expect(placeKept()).toBeUndefined();
    await keepInPlace(read.place, read.move(400));
    expect(placeKept()?.()).toBe(300);
    // A key pressed on a control on the screen: the control is kept, not a place of the caller's.
    stops.push(listenToReader());
    const top = { at: 342 };
    page.activeElement = element(() => ({ top: top.at, bottom: top.at + 30 }));
    act('keydown');
    await keepInPlace(read.place, () => (top.at += 900));
    expect(placeKept()).toBeUndefined();
  });

  it('is nothing once the last listening ended: the views that keep places left the page, and what they kept is let go', async () => {
    const stop = listenToReader();
    const read = placeAt(386);
    await keepInPlace(read.place, read.move(800));
    expect(placeKept()?.()).toBe(386);
    stop();
    expect(placeKept()).toBeUndefined();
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
