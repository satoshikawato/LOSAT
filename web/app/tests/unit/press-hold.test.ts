// The hold of a press (ui/press-hold.ts; line WQA, W-2 and W-3, and review r2 of W-2, M1): it starts with a press of
// the main button and ends with its click, and every way that a press ends without one ends it too.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { holdWhilePressed, pressHeld } from '../../src/ui/press-hold';

/** A page with one held element of 900 px: its document and window as event targets, what the hold did to both. */
function page() {
  const view = new EventTarget();
  const document = Object.assign(new EventTarget(), { defaultView: view }) as unknown as Document;
  const styles = new Map<string, string>();
  const element = {
    style: {
      set minHeight(value: string) {
        styles.set('min-height', value);
      },
      removeProperty: (name: string) => styles.delete(name),
    },
    getBoundingClientRect: () => ({ height: 900 }),
  } as unknown as HTMLElement;
  const said: boolean[] = [];
  const stop = holdWhilePressed(
    () => element,
    (now) => said.push(now),
    document,
  );
  const fire = (target: EventTarget, type: string, fields: object = {}) => target.dispatchEvent(Object.assign(new Event(type), fields));
  const mouse = { pointerId: 1, isPrimary: true, pointerType: 'mouse' };
  return {
    view,
    document,
    stop,
    fire,
    said,
    held: () => styles.get('min-height'),
    press: (fields: object = {}) => fire(document, 'pointerdown', { ...mouse, button: 0, buttons: 1, ...fields }),
    release: (fields: object = {}) => fire(document, 'pointerup', { ...mouse, button: 0, buttons: 0, ...fields }),
    move: (buttons: number) => fire(document, 'pointermove', { ...mouse, button: -1, buttons }),
    click: () => fire(view, 'click'),
  };
}

beforeEach(() => {
  vi.useFakeTimers();
  vi.stubGlobal('getComputedStyle', () => ({ boxSizing: 'border-box' }));
});
afterEach(() => {
  vi.useRealTimers();
  vi.unstubAllGlobals();
});

describe('a press holds until its click', () => {
  it('keeps the height that the element had at the press, and says when the press starts and ends', () => {
    const p = page();
    p.press();
    expect(p.held()).toBe('900px');
    expect(p.said).toEqual([true]);
    p.release();
    expect(p.held()).toBe('900px');
    p.click();
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
  });

  it('holds while the pointer moves with its button down', () => {
    const p = page();
    p.press();
    p.move(1);
    expect(p.held()).toBe('900px');
  });

  it('holds nothing for a press of another button: a right press makes no click', () => {
    const p = page();
    p.press({ button: 2, buttons: 2 });
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([]);
  });

  it('ends when the page stops the hold', () => {
    const p = page();
    p.press();
    p.stop();
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
  });
});

describe('a press that ends without a click ends the hold', () => {
  it('when the browser cancels it', () => {
    const p = page();
    p.press();
    p.fire(p.document, 'pointercancel', { pointerId: 1 });
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
  });

  it('when a key is pressed after the release', () => {
    const p = page();
    p.press();
    p.release();
    p.fire(p.document, 'keydown', { key: 'Tab' });
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
  });

  it('when the pointer moves with no button down after the release', () => {
    const p = page();
    p.press();
    p.release();
    p.move(0);
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
  });

  it('a second after the release, when no click came', () => {
    const p = page();
    p.press();
    p.release();
    vi.advanceTimersByTime(999);
    expect(p.held()).toBe('900px');
    vi.advanceTimersByTime(1);
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
  });

  it('when the pointer moves with no button down after a release that the page did not see', () => {
    const p = page();
    p.press();
    p.move(0);
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
  });

  it('when the window loses the focus during the press', () => {
    const p = page();
    p.press();
    p.fire(p.view, 'blur');
    expect(p.held()).toBeUndefined();
    expect(p.said).toEqual([true, false]);
    // The release that comes back later ends nothing more.
    p.release();
    p.click();
    expect(p.said).toEqual([true, false]);
  });
});

/**
 * A page with a held element (the main area) and a button in it, laid out at `top` px from the page's top (below the
 * space that the hold may put above what the main area shows): the window's scroll, its height and the page's, a
 * MutationObserver and frames that the test runs, what the hold set on the styles, and a pointer.
 */
function laidOut(options: {
  top: number;
  scroll: number;
  window: number;
  height: number;
  position?: string;
  resize?: string;
  control?: boolean;
  /** The button's style gives the size of its content, without its padding (6 px and 12 px) and border, as the page's buttons. */
  contentBox?: boolean;
  /**
   * How the page takes a scroll to a fraction of a px: down to a whole px (WebKit's), or to the nearest (Chromium's); where
   * it is not given, as asked (Firefox's, to its unit of 1/60 px).
   */
  landing?: 'floor' | 'round';
}) {
  const style = () => {
    const values = new Map<string, string>();
    return {
      values,
      style: {
        setProperty: (name: string, value: string) => values.set(name, value),
        getPropertyValue: (name: string) => values.get(name) ?? '',
        removeProperty: (name: string) => values.delete(name),
        set minHeight(value: string) {
          values.set('min-height', value);
        },
      },
    };
  };
  /** The page: what it holds (`options.height`), and its scroll height, at least the window's. */
  const page = {
    ...style(),
    scrollTop: options.scroll,
    scrollHeight: Math.max(options.height, options.window),
    clientHeight: options.window,
    parentElement: null,
    getBoundingClientRect: () => ({ top: -page.scrollTop, height: options.height }),
  };
  const body = { ...style(), scrollTop: 0, parentElement: page };
  const main = {
    ...style(),
    scrollTop: 0,
    parentElement: body,
    getBoundingClientRect: () => ({ top: -page.scrollTop, height: options.height }),
    contains: (other: unknown) => other === button,
  };
  /**
   * The button's box in the layout (its top in the page, under the main area's space), the scale that it is shown at, and
   * the scale that its style's transform says.
   */
  const at = { top: options.top, height: 40, scale: 1, said: 1 };
  const space = () => parseFloat(main.values.get('padding-top') ?? '0') || 0;
  const button = {
    ...style(),
    offsetParent: main,
    isConnected: true,
    /** What the page's selector of controls finds around the pressed element: the button, or nothing for a container. */
    closest: () => (options.control === false ? null : button),
    scrollTop: 0,
    parentElement: main,
    parentNode: main,
    getClientRects: () => [{}],
    getBoundingClientRect: () => {
      const height = at.height * at.scale;
      const width = 120 * at.scale;
      const top = at.top + space() - page.scrollTop + (at.height - height) / 2;
      const left = 10 + (120 - width) / 2;
      return { top, height, bottom: top + height, left, width, right: left + width };
    },
  };
  /** What the button's padding and border take of its box across its width and its height, where its style leaves them out. */
  const edges = options.contentBox ? { width: 26, height: 14 } : { width: 0, height: 0 };
  /** The button's style: its width and height are those of its box in the layout, as a browser resolves them. */
  const buttonStyle = {
    position: options.position ?? 'static',
    resize: options.resize ?? 'none',
    boxSizing: options.contentBox ? 'content-box' : 'border-box',
    paddingTop: '6px',
    paddingBottom: '6px',
    paddingLeft: '12px',
    paddingRight: '12px',
    borderTopWidth: '1px',
    borderBottomWidth: '1px',
    borderLeftWidth: '1px',
    borderRightWidth: '1px',
    get width() {
      return `${120 - edges.width}px`;
    },
    get height() {
      return `${at.height - edges.height}px`;
    },
    get transform() {
      return at.said === 1 ? 'none' : `matrix(${at.said}, 0, 0, ${at.said}, 0, 0)`;
    },
  };
  const styles = new Map<unknown, object>([
    [button, buttonStyle],
    [main, { position: 'static', boxSizing: 'border-box', paddingTop: '0px' }],
    [body, { position: 'static' }],
  ]);
  vi.stubGlobal('getComputedStyle', (element: unknown) => styles.get(element) ?? { boxSizing: 'border-box' });
  const observers: Array<{ callback: () => void; observing: boolean }> = [];
  const frames = new Map<number, () => void>();
  let frameId = 0;
  const scrolls: number[] = [];
  /** Where the page was asked to scroll to, at each scroll of the window (from where it was, for `scrollBy`). */
  const asked: number[] = [];
  /** The window scrolls the page to `top`, as far as the page reaches, as the browser takes a fraction of a px. */
  const scrollPage = (top: number) => {
    asked.push(top);
    const before = page.scrollTop;
    const landed = options.landing === 'floor' ? Math.floor(top) : options.landing === 'round' ? Math.round(top) : top;
    page.scrollTop = Math.max(0, Math.min(page.scrollHeight - page.clientHeight, landed));
    if (page.scrollTop !== before) scrolls.push(page.scrollTop - before);
  };
  const view = Object.assign(new EventTarget(), {
    MutationObserver: class {
      entry: { callback: () => void; observing: boolean };
      constructor(callback: () => void) {
        this.entry = { callback, observing: false };
        observers.push(this.entry);
      }
      observe() {
        this.entry.observing = true;
      }
      disconnect() {
        this.entry.observing = false;
      }
      takeRecords() {
        return [];
      }
    },
    requestAnimationFrame: (callback: () => void) => {
      frames.set(++frameId, callback);
      return frameId;
    },
    cancelAnimationFrame: (id: number) => frames.delete(id),
    scrollBy: ({ top }: { top: number }) => scrollPage(page.scrollTop + top),
    scrollTo: ({ top }: { top: number }) => scrollPage(top),
  });
  const document = Object.assign(new EventTarget(), { defaultView: view, documentElement: page, scrollingElement: page, body });
  const stop = holdWhilePressed(() => main as unknown as HTMLElement, () => undefined, document as unknown as Document);
  const fire = (target: EventTarget, type: string, fields: object = {}) => target.dispatchEvent(Object.assign(new Event(type), fields));
  const mouse = { pointerId: 1, isPrimary: true, pointerType: 'mouse' };
  /** Where the pointer is in the window: on the button's middle at the press. */
  const pointer = { x: 0, y: 0 };
  return {
    page,
    body,
    main,
    button,
    scrolls,
    asked,
    stop,
    document,
    /** Where the button's top is in the window. */
    shown: () => button.getBoundingClientRect().top,
    /** The layout moves the button's top to `top` (its height to `height`), and the document says that it changed. */
    move: (top: number, height = at.height) => {
      at.top = top;
      at.height = height;
      for (const observer of observers) if (observer.observing) observer.callback();
    },
    /** The layout moves the button's top to `top` with no change of the document; the next frame comes. */
    moveInFrame: (top: number) => {
      at.top = top;
      const now = [...frames.values()];
      frames.clear();
      for (const frame of now) frame();
    },
    /**
     * The button is shown at `scale` about its middle (its pressed look), and its style's transform says `said` (WebKit
     * gave the two from two instants of the look's transition); the next frame comes.
     */
    scale: (scale: number, said = scale) => {
      at.scale = scale;
      at.said = said;
      const now = [...frames.values()];
      frames.clear();
      for (const frame of now) frame();
    },
    frames: () => frames.size,
    held: () => pressHeld(document as unknown as Document),
    /** A press on the button's middle (the event's target is the button, as the browser's would be). */
    press: () => {
      const box = button.getBoundingClientRect();
      Object.assign(pointer, { x: box.left + box.width / 2, y: box.top + box.height / 2 });
      const event = Object.assign(new Event('pointerdown'), { ...mouse, button: 0, buttons: 1, clientX: pointer.x, clientY: pointer.y });
      Object.defineProperty(event, 'target', { value: button });
      document.dispatchEvent(event);
    },
    /** The pointer moves by `x` and `y` px with its button down. */
    drag: (x: number, y: number) => {
      Object.assign(pointer, { x: pointer.x + x, y: pointer.y + y });
      fire(document, 'pointermove', { ...mouse, button: -1, buttons: 1, clientX: pointer.x, clientY: pointer.y });
    },
    /** The window is scrolled to `top`, and the page says so. */
    scrollTo: (top: number) => {
      page.scrollTop = top;
      fire(document, 'scroll');
    },
    pressKey: () => fire(document, 'keydown', { key: ' ' }),
    /** The release, where the pointer is, or `x` and `y` px from there with no move before. */
    release: (x = 0, y = 0) => {
      Object.assign(pointer, { x: pointer.x + x, y: pointer.y + y });
      fire(document, 'pointerup', { ...mouse, button: 0, buttons: 0, clientX: pointer.x, clientY: pointer.y });
    },
    click: () => fire(view, 'click'),
  };
}

describe('the pressed control stays under the pointer until its click (line WQA, D25 and D27)', () => {
  it('scrolls the page by as much as the layout moves the pressed element, and only until its click', () => {
    const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000 });
    p.press();
    p.move(1534);
    expect(p.scrolls).toEqual([34]);
    p.move(1400);
    expect(p.scrolls).toEqual([34, -134]);
    p.release();
    p.click();
    p.move(1450);
    p.moveInFrame(1480);
    expect(p.scrolls).toEqual([34, -134]);
    expect(p.frames()).toBe(0);
  });

  it('looks again at each frame, for a layout that changes with no change of the document', () => {
    const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000 });
    p.press();
    p.moveInFrame(1520);
    expect(p.scrolls).toEqual([20]);
    expect(p.frames()).toBe(1);
  });

  // Review r1 of D27, M1: the middle of a pressed box that grew at its end moved by half the growth, and the page
  // scrolled by as much: what the pointer was on moved up from under it.
  it('keeps the top of the pressed element: one that grows or shrinks at its end does not move the page', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000 });
    const before = p.shown();
    p.press();
    p.move(1300, 74);
    p.move(1300, 474);
    p.move(1300, 60);
    expect(p.scrolls).toEqual([]);
    expect(p.shown()).toBe(before);
  });

  it('keeps the top of the box that a pressed control has in the layout, which its pressed look (a scale) does not move', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000 });
    p.press();
    p.scale(0.97);
    p.move(1300, 74);
    expect(p.scrolls).toEqual([]);
    p.move(1334, 74);
    expect(p.scrolls).toEqual([34]);
  });

  // 2026-12-02 and 2026-12-03 (tabs.spec.ts in app (webkit) on CI): WebKit gave the shown box of the pressed tab and its
  // style's transform from two instants of the pressed look's transition, and the box in the layout that the transform's
  // scale took back out of the shown one was up to 0.02 px higher than it was. The page scrolled by as much, which WebKit
  // takes as a whole px, and the page moved under the press.
  for (const contentBox of [false, true]) {
    it(`keeps that box when the shown box and the style's transform are from two instants of the pressed look (${contentBox ? 'a style that leaves out the padding and border' : 'a style that includes them'})`, () => {
      const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, contentBox });
      p.press();
      p.scale(0.99, 0.98);
      p.scale(0.98, 0.99);
      p.scale(0.975, 0.97);
      p.move(1300, 74);
      p.scale(0.97);
      expect(p.scrolls).toEqual([]);
      p.move(1334, 74);
      p.scale(0.98, 0.97);
      expect(p.scrolls).toEqual([34]);
    });
  }

  // Review of #1891, finding 1 (2026-12-04): a line of a warning is 35.75 px high. When one came above the pressed control,
  // the page asked for a scroll to 1035.75: WebKit took it down to 1035, and the control stayed 0.75 px lower than at the
  // press (a px on the screen in three phases of four); Chromium took it to the nearest px; and both were asked again at
  // each frame for what was left. The page now asks for whole px only, once for each move.
  for (const [landing, browser] of [
    ['floor', 'WebKit'],
    ['round', 'Chromium'],
    [undefined, 'Firefox'],
  ] as const) {
    it(`keeps the pressed control within half a px of its place when a line with a fraction of a px in its height comes or goes above it, with one scroll to a whole px (a page that scrolls as ${browser}'s)`, () => {
      const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing });
      const before = p.shown();
      p.press();
      p.move(1335.75);
      p.moveInFrame(1335.75);
      p.moveInFrame(1335.75);
      expect(Math.abs(p.shown() - before)).toBeLessThanOrEqual(0.5);
      expect(p.asked).toEqual([1036]);
      p.move(1300);
      p.moveInFrame(1300);
      p.moveInFrame(1300);
      expect(p.shown()).toBe(before);
      expect(p.asked).toEqual([1036, 1000]);
    });
  }

  it('keeps the pressed control within half a px of its place as such lines come one after another above it: what is left below a px adds up', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'floor' });
    const before = p.shown();
    p.press();
    const off: number[] = [];
    for (let lines = 1; lines <= 5; lines += 1) {
      p.move(1300 + 35.75 * lines);
      off.push(Math.abs(p.shown() - before));
    }
    expect(Math.max(...off)).toBeLessThanOrEqual(0.5);
    expect(p.asked).toEqual([1036, 1072, 1107, 1143, 1179]);
  });

  // Review of #1891, finding 3: Firefox gives the shown box of a scaled control to its unit (1/60 px), and two readings of
  // its middle differ by up to 1/60 px (a press during the release transition of the one before): the page scrolled by
  // 1/60 px with no move of the layout.
  it('scrolls for no difference of less than half a px between two readings of the pressed control', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000 });
    p.press();
    p.moveInFrame(1300 + 1 / 60);
    p.moveInFrame(1300 - 1 / 60);
    p.moveInFrame(1300.4);
    expect(p.asked).toEqual([]);
    expect(p.main.values.has('padding-top')).toBe(false);
  });

  it('follows a scroll during the press: the element moves with it, and the page does not undo it', () => {
    const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000 });
    p.press();
    p.page.scrollTop = 1010;
    p.move(1500);
    p.moveInFrame(1500);
    expect(p.scrolls).toEqual([]);
    expect(p.held()).toBe(true);
  });

  it('makes the held element longer where the page cannot scroll so far down, until the click', () => {
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 710 });
    p.press();
    expect(p.main.values.get('min-height')).toBe('710px');
    p.move(534);
    expect(p.main.values.get('min-height')).toBe('734px');
    p.page.scrollHeight = 734;
    // The scroll that the room makes possible comes at the next look.
    p.moveInFrame(534);
    expect(p.scrolls).toEqual([10, 24]);
    p.release();
    p.click();
    expect(p.main.values.has('min-height')).toBe(false);
  });

  it('makes the held element long enough for the whole px that the page scrolls to', () => {
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 710, landing: 'floor' });
    const before = p.shown();
    p.press();
    // The button went 34.75 px down: the page scrolls 35 px, 25 of them past its end.
    p.move(534.75);
    expect(p.main.values.get('min-height')).toBe('735px');
    p.page.scrollHeight = 735;
    p.moveInFrame(534.75);
    p.moveInFrame(534.75);
    expect(p.asked).toEqual([35, 35]);
    expect(p.scrolls).toEqual([10, 25]);
    expect(Math.abs(p.shown() - before)).toBeLessThanOrEqual(0.5);
  });

  it('makes the held element as long as needed at once where the whole page fits the window', () => {
    // The page holds 600 px in a window of 700: the 34 px that the button went down need 134 px more.
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 600 });
    p.press();
    p.move(534);
    expect(p.main.values.get('min-height')).toBe('734px');
  });

  it('puts space above what the held element shows where the page cannot scroll so far up, until the click', () => {
    const p = laidOut({ top: 500, scroll: 10, window: 700, height: 3000 });
    p.press();
    // Above the button, 34 px went: the page scrolls up 10 px, to its top, and 24 px of space take the button down.
    p.move(466);
    expect(p.scrolls).toEqual([-10]);
    expect(p.main.values.get('padding-top')).toBe('24px');
    p.release();
    p.click();
    expect(p.main.values.has('padding-top')).toBe(false);
  });

  // Review r1 of D27, M2: the space stayed when what went above came back; the page scrolled instead, and at the click
  // the space went and the control moved up by as much.
  it('takes the space above back first when what went above the pressed element comes back, and nothing moves at the click', () => {
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 3000 });
    const before = p.shown();
    p.press();
    p.move(360);
    expect(p.main.values.get('padding-top')).toBe('140px');
    expect(p.shown()).toBe(before);
    p.move(450);
    expect(p.main.values.get('padding-top')).toBe('50px');
    p.move(520);
    expect(p.main.values.get('padding-top')).toBe('0px');
    expect(p.scrolls).toEqual([20]);
    expect(p.shown()).toBe(before);
    p.release();
    p.click();
    expect(p.main.values.has('padding-top')).toBe(false);
    expect(p.shown()).toBe(before);
  });

  it('keeps the size of the pressed element and turns the browsers’ scroll anchoring off, until the click', () => {
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 3000 });
    p.button.values.set('min-width', '2em');
    p.press();
    expect(p.button.values.get('min-width')).toBe('120px');
    expect(p.button.values.get('min-height')).toBe('40px');
    expect(p.body.values.get('overflow-anchor')).toBe('none');
    p.release();
    p.click();
    expect(p.button.values.get('min-width')).toBe('2em');
    expect(p.button.values.has('min-height')).toBe(false);
    expect(p.body.values.has('overflow-anchor')).toBe(false);
  });

  it('says that a press keeps the pressed control from the press until its click', () => {
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 3000 });
    expect(p.held()).toBe(false);
    p.press();
    expect(p.held()).toBe(true);
    p.release();
    expect(p.held()).toBe(true);
    p.click();
    expect(p.held()).toBe(false);
  });

  // Review r2 of D27, L1: the element that was pressed left the page (a placeholder that its content took the place of):
  // nothing is kept any more, and AlignmentsView keeps the Range being read in place again.
  it('stops keeping the pressed control when it leaves the page, at the next look', () => {
    const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000 });
    p.press();
    expect(p.held()).toBe(true);
    p.button.isConnected = false;
    p.moveInFrame(1500);
    expect(p.held()).toBe(false);
    expect(p.button.values.has('min-width')).toBe(false);
    expect(p.body.values.has('overflow-anchor')).toBe(false);
    expect(p.frames()).toBe(0);
    expect(p.scrolls).toEqual([]);
  });

  it('stops keeping the pressed control that leaves the page when the document changes', () => {
    const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000 });
    p.press();
    p.button.isConnected = false;
    p.move(1500);
    expect(p.held()).toBe(false);
  });

  // Review r2 of D27, L2: a press on the space between things keeps that container, whose top does not move, and the
  // page's own scrolls (AlignmentsView's) were left waiting for as long as the pointer stayed over it.
  it('says that nothing is held for a press on something that is no control, though it keeps its place', () => {
    const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000, control: false });
    p.press();
    expect(p.held()).toBe(false);
    p.move(1534);
    expect(p.scrolls).toEqual([34]);
    expect(p.held()).toBe(false);
  });

  // Review r1 of D27, M3: a press kept nothing, or kept a control that the pointer had left, and AlignmentsView still
  // did not keep the Range being read in place.
  for (const [how, leave] of [
    ['the pointer moves off it', (p: ReturnType<typeof laidOut>) => p.drag(200, 0)],
    ['a scroll takes it from under the pointer', (p: ReturnType<typeof laidOut>) => p.scrollTo(1100)],
    ['the release is elsewhere', (p: ReturnType<typeof laidOut>) => p.release(0, -60)],
  ] as const) {
    it(`stops keeping the pressed control when ${how}: a release there does not click it`, () => {
      const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000 });
      p.press();
      p.drag(30, 10);
      expect(p.held()).toBe(true);
      leave(p);
      expect(p.held()).toBe(false);
      expect(p.button.values.has('min-width')).toBe(false);
      expect(p.body.values.has('overflow-anchor')).toBe(false);
      expect(p.frames()).toBe(0);
      p.move(1534);
      expect(p.scrolls).toEqual([]);
    });
  }

  it('does not move the page for a press with the keys', () => {
    const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000 });
    p.pressKey();
    p.move(1534);
    expect(p.scrolls).toEqual([]);
    expect(p.held()).toBe(false);
  });

  for (const [what, options] of [
    ['fixed to the window', { position: 'fixed' }],
    ['fixed to a box that scrolls', { position: 'sticky' }],
    ['that the press may resize', { resize: 'both' }],
  ] as const) {
    it(`keeps nothing of an element ${what}, and says that the press keeps nothing`, () => {
      const p = laidOut({ top: 1500, scroll: 1000, window: 700, height: 3000, ...options });
      p.press();
      p.move(1534);
      expect(p.scrolls).toEqual([]);
      expect(p.button.values.has('min-width')).toBe(false);
      expect(p.frames()).toBe(0);
      expect(p.held()).toBe(false);
    });
  }
});
