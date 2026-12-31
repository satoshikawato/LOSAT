// The hold of a press (ui/press-hold.ts; line WQA, W-2 and W-3, and review r2 of W-2, M1): it starts with a press of
// the main button and ends with its click, and every way that a press ends without one ends it too.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { holdWhilePressed, onPressEnd, pressHeld } from '../../src/ui/press-hold';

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

describe('onPressEnd', () => {
  const ENDS: Record<string, (p: ReturnType<typeof page>) => void> = {
    'its click': (p) => p.click(),
    'a cancel by the browser (a finger or a pen that scrolls the page)': (p) => p.fire(p.document, 'pointercancel', { pointerId: 1 }),
    'the window losing the focus': (p) => p.fire(p.view, 'blur'),
    'no click a second after the release (a long touch)': () => vi.advanceTimersByTime(1000),
    'the page stopping the hold': (p) => p.stop(),
  };
  for (const [how, end] of Object.entries(ENDS))
    it(`tells the end of a press once, when nothing of it holds any more: ${how}`, () => {
      const p = page();
      const heard: unknown[] = [];
      const stop = onPressEnd(() => heard.push([p.held(), pressHeld(p.document)]));
      p.press();
      if (how !== 'the window losing the focus') p.release();
      if (how.startsWith('a cancel')) p.press();
      expect(heard).toEqual([]);
      end(p);
      expect(heard).toEqual([[undefined, false]]);
      stop();
      p.press();
      p.release();
      p.click();
      expect(heard).toHaveLength(1);
      p.stop();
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
   * How the page takes a scroll to a fraction of a px: down to a whole px (WebKit's), to the nearest (Chromium's, and
   * Chromium's under Playwright's emulation of a display scale), or to the nearest device px (Chromium's at a display scale
   * that is no whole number); where it is not given, as asked (Firefox's, to its unit of 1/60 px). The button's top and the
   * main area's padding are laid out as that browser's (`laid`).
   */
  landing?: 'floor' | 'round' | 'device';
  /** The window's `devicePixelRatio`: a device px is 1/`scale` px. 1 where it is not given. */
  scale?: number;
  /** The main area's padding at its top, in its style. None where it is not given. */
  padding?: string;
  /** The button is outside the main area, as the tabs are: no space above what the main area shows takes it down. */
  outside?: boolean;
  /** Whether the page has a held element at a press: none where it is false (`element()` gives none). */
  held?: boolean;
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
  /**
   * The page: its length, what it holds (`options.height`) or the main area's min-height where that is more; its scroll
   * height, that length up to a whole px and at least the window's; and how far it scrolls: to the end of that length
   * where it is not given how the page takes a fraction of a px (Firefox's), else to the end of its scroll height.
   */
  const length = (): number => Math.max(options.height, parseFloat(main.values.get('min-height') ?? '') || 0);
  const page = {
    ...style(),
    scrollTop: options.scroll,
    get scrollHeight(): number {
      return Math.max(Math.ceil(length()), options.window);
    },
    clientHeight: options.window,
    parentElement: null,
    getBoundingClientRect: () => ({ top: -page.scrollTop, height: length() }),
  };
  const reach = (): number => (options.landing === undefined ? Math.max(length(), options.window) : page.scrollHeight) - page.clientHeight;
  const body = { ...style(), scrollTop: 0, parentElement: page };
  const main = {
    ...style(),
    scrollTop: 0,
    parentElement: body,
    getBoundingClientRect: () => ({ top: -page.scrollTop, height: length() }),
    contains: (other: unknown) => other === button && options.outside !== true,
  };
  /**
   * The button's box in the layout (its top in the page, under the main area's space), the scale that it is shown at, and
   * the scale that its style's transform says.
   */
  const at = { top: options.top, height: 40, scale: 1, said: 1 };
  /** The space that the hold put above what the main area shows: what its padding has past that of its style. */
  const base = parseFloat(options.padding ?? '0');
  const space = () => (parseFloat(main.values.get('padding-top') ?? '') || base) - base;
  /**
   * A length as the page lays it out: down to a 64th of a px in Chromium and WebKit (a page that takes a scroll to a whole
   * px or to a device px), to the nearest 60th of a px in Firefox.
   */
  const laid = (px: number) => (options.landing === undefined ? Math.round(px * 60) / 60 : Math.floor(px * 64) / 64);
  /** The space above what the main area shows as the page lays it out. */
  const laidSpace = () => laid(base + space()) - laid(base);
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
      const top = at.top + laidSpace() - page.scrollTop + (at.height - height) / 2;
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
    [main, { position: 'static', boxSizing: 'border-box', paddingTop: options.padding ?? '0px' }],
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
    const scale = options.scale ?? 1;
    const landed =
      options.landing === 'floor'
        ? Math.floor(top)
        : options.landing === 'round'
          ? Math.round(top)
          : options.landing === 'device'
            ? Math.round(top * scale) / scale
            : top;
    page.scrollTop = Math.max(0, Math.min(reach(), landed));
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
    devicePixelRatio: options.scale ?? 1,
  });
  const document = Object.assign(new EventTarget(), { defaultView: view, documentElement: page, scrollingElement: page, body });
  const stop = holdWhilePressed(
    () => (options.held === false ? undefined : (main as unknown as HTMLElement)),
    () => undefined,
    document as unknown as Document,
  );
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
    /** The space that the hold put above what the main area shows. */
    space,
    /** The layout moves the button's top to `top`, as laid out (its height to `height`), and the document says that it changed. */
    move: (top: number, height = at.height) => {
      at.top = laid(top);
      at.height = height;
      for (const observer of observers) if (observer.observing) observer.callback();
    },
    /** The layout moves the button's top to `top`, as laid out, with no change of the document; the next frame comes. */
    moveInFrame: (top: number) => {
      at.top = laid(top);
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
  // each frame for what was left. The page now asks for whole px only, once for each move. Review r1 of its fix (M2,
  // 2026-12-05): the nearest whole px left the control up to half a px from its place, which WebKit still showed as a px
  // in half of the phases; the space above what the main area shows now takes the rest.
  for (const [how, browser] of [
    [{ landing: 'floor' }, 'WebKit'],
    [{ landing: 'round' }, 'Chromium'],
    [{}, 'Firefox'],
  ] as const) {
    it(`keeps the pressed control in its place when a line with a fraction of a px in its height comes or goes above it, with one scroll to a whole px and the rest as space above (a page that scrolls as ${browser}'s)`, () => {
      const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, ...how });
      const before = p.shown();
      p.press();
      p.move(1335.75);
      p.moveInFrame(1335.75);
      p.moveInFrame(1335.75);
      expect(p.shown()).toBe(before);
      expect(p.asked).toEqual([1036]);
      expect(p.main.values.get('padding-top')).toBe('0.25px');
      p.move(1300);
      p.moveInFrame(1300);
      p.moveInFrame(1300);
      expect(p.shown()).toBe(before);
      expect(p.asked).toEqual([1036, 1000]);
      expect(p.main.values.get('padding-top')).toBe('0px');
    });
  }

  // Review r2 of #1891's fix, H1 and M1 (2026-12-05): Chromium at a display scale that is no whole number (a display at
  // 125 % or 150 %, a zoom of 90 %) scrolls to the nearest device px only: a scroll to 1019 went to 1019.2 at 125 % and to
  // 1018.86 at 175 %. The space above was counted for the whole px, and the control stayed off its place by as much, more
  // after a second press; below 100 %, where a device px is longer than a px, the page was asked to scroll at each frame.
  // A device px is no 64th of a px there, and the space above is to the nearest 64th: the control is within a 128th of a
  // px of its place. A change of 0.6 px is followed as well, below a device px where that is longer than a px.
  for (const scale of [0.67, 0.8, 0.9, 1.1, 1.25, 1.5, 1.75]) {
    it(`keeps the pressed control in its place where the page scrolls to the nearest device px only, with at most two scrolls for a line that comes or goes (a display scale of ${Math.round(scale * 100)} %)`, () => {
      const unit = Math.max(1, 1 / scale);
      for (const line of [0.6, 18.1, 18.4, 25, 35.75]) {
        const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'device', scale });
        const before = p.shown();
        p.press();
        p.move(1300 + line);
        p.moveInFrame(1300 + line);
        p.moveInFrame(1300 + line);
        expect(Math.abs(p.shown() - before)).toBeLessThanOrEqual(1 / 128 + 1e-9);
        expect(p.asked.length).toBeLessThanOrEqual(2);
        expect(p.space()).toBeLessThan(unit);
        p.release();
        p.click();
        expect(Math.abs(p.shown() - before)).toBeLessThanOrEqual(1 / 128 + 1e-9);
        // A second press, in which the line goes.
        const asked = p.asked.length;
        p.press();
        p.move(1300);
        p.moveInFrame(1300);
        p.moveInFrame(1300);
        expect(Math.abs(p.shown() - before)).toBeLessThanOrEqual(1 / 128 + 1e-9);
        expect(p.asked.length - asked).toBeLessThanOrEqual(2);
        p.release();
        p.click();
        expect(Math.abs(p.shown() - before)).toBeLessThanOrEqual(1 / 128 + 1e-9);
      }
    });
  }

  // Review r2 of #1891's fix, M1: a control outside the held element (the tabs) went to the nearest whole px, which the
  // page took to the device px nearest to it, more than half a px from the place: the page was asked again at each frame.
  // Review r3, M1 (2026-12-05): the page then went to the device px nearest that whole px, at 150 % and 200 % up to 0.4 px
  // from the place where the device px nearest the place was closer. The page was then asked for the place itself, once.
  // Review r1 of #2013, M1 (2026-12-09): it is asked, once, for the device px that draws the control where it was drawn
  // (scrollToDraw), less than a device px from its place.
  for (const scale of [0.67, 0.9, 1.5, 2]) {
    it(`draws a pressed control outside the held element at the device px it was drawn at where the page scrolls to the nearest device px only, with one scroll for each line (a display scale of ${Math.round(scale * 100)} %)`, () => {
      const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'device', scale, outside: true });
      const before = p.shown();
      p.press();
      for (let lines = 1; lines <= 5; lines += 1) {
        const asked = p.asked.length;
        p.move(1300 + 24.6 * lines);
        p.moveInFrame(1300 + 24.6 * lines);
        p.moveInFrame(1300 + 24.6 * lines);
        expect(Math.round(p.shown() * scale)).toBe(Math.round(before * scale));
        expect(Math.abs(p.shown() - before)).toBeLessThan(1 / scale);
        expect(p.asked.length - asked).toBe(1);
      }
      expect(p.space()).toBe(0);
    });
  }

  // Where the page lands on the whole px that it is asked for at a display scale (Playwright's emulation of one: Chromium
  // takes a scroll to the nearest whole px, WebKit down to one, Firefox as asked), the page is asked for that whole px
  // once, and the space above takes the rest: a device px that is no whole px (1018.4 at 125 %, 1018.67 at 150 %) would
  // leave Chromium and WebKit off their place, and Firefox showed the page a device px off at such a scroll.
  // Review r3 of #1891's fix, L1 (2026-12-05): at 200 % too, where a device px is shorter than a px: the space above
  // stays below a px (not a device px), and the page is not asked again for a device px.
  for (const [how, browser] of [
    [{ landing: 'round', scale: 1.25 }, 'Chromium'],
    [{ landing: 'round', scale: 2 }, 'Chromium'],
    [{ landing: 'floor', scale: 1.5 }, 'WebKit'],
    [{ landing: 'floor', scale: 2 }, 'WebKit'],
    [{ scale: 1.5 }, 'Firefox'],
  ] as const) {
    it(`asks for a whole px, once, at a display scale where the page lands there (a page that scrolls as ${browser}'s, at ${Math.round(how.scale * 100)} %)`, () => {
      const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, ...how });
      const before = p.shown();
      p.press();
      p.move(1318.4);
      p.moveInFrame(1318.4);
      p.moveInFrame(1318.4);
      expect(p.asked).toEqual([1019]);
      expect(p.shown() - before).toBeCloseTo(0, 9);
      // 0.6 px to a 64th of a px (Firefox takes it to its 60th, 0.6), or 0.609375 below a line laid out as 18.390625 px.
      expect(Math.abs(p.space() - 0.6)).toBeLessThan(1 / 64);
    });
  }

  // Fix round 2 of #1891 (2026-12-05): at the click the space below a px went, and in WebKit and Chromium what the main
  // area shows moved up by as much (0.25 px after a line of 35.75 px, 0.6 px after one of 18.4 px): no scroll to a whole px
  // takes that back.
  it('leaves the space below a px above what the main area shows at the click: nothing moves, and the next press counts it as its own', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'floor' });
    const before = p.shown();
    p.press();
    p.move(1335.75);
    p.release();
    p.click();
    expect(p.main.values.get('padding-top')).toBe('0.25px');
    expect(p.shown()).toBe(before);
    // A key pressed between presses (which ends a press without a click) changes nothing.
    p.pressKey();
    expect(p.main.values.get('padding-top')).toBe('0.25px');
    // A second line: the space is what both lines in one press leave (below), not more.
    p.press();
    p.move(1371.5);
    expect(p.asked).toEqual([1036, 1072]);
    expect(p.main.values.get('padding-top')).toBe('0.5px');
    expect(p.shown()).toBe(before);
    p.release();
    p.click();
    expect(p.main.values.get('padding-top')).toBe('0.5px');
    expect(p.shown()).toBe(before);
    // Both lines go: the space goes first, and nothing is left after the click.
    p.press();
    p.move(1300);
    expect(p.asked).toEqual([1036, 1072, 1000]);
    p.release();
    p.click();
    expect(p.main.values.has('padding-top')).toBe(false);
    expect(p.shown()).toBe(before);
  });

  it('counts no space that a click left above what the main area shows for a pressed control outside it', () => {
    const how = { top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'floor' as const, outside: false };
    const p = laidOut(how);
    p.press();
    p.move(1335.25);
    p.release();
    p.click();
    expect(p.main.values.get('padding-top')).toBe('0.75px');
    how.outside = true;
    const before = p.shown();
    p.press();
    p.move(1371.25);
    expect(p.asked).toEqual([1036, 1072]);
    expect(p.shown()).toBe(before);
    p.release();
    p.click();
    expect(p.main.values.get('padding-top')).toBe('0.75px');
  });

  it('puts the space that a click left away when the hold stops, or at a press with no held element', () => {
    for (const end of ['stop', 'unheld'] as const) {
      const how = { top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'round' as const, held: true };
      const p = laidOut(how);
      p.press();
      p.move(1318.4);
      p.release();
      p.click();
      expect(parseFloat(p.main.values.get('padding-top') ?? '')).toBeCloseTo(0.609375, 9);
      if (end === 'stop') p.stop();
      else {
        how.held = false;
        p.press();
      }
      expect(p.main.values.has('padding-top')).toBe(false);
      if (end === 'stop') continue;
      // The press after it, with the held element again: the space put away is not counted, and a line puts its own.
      p.release();
      p.click();
      how.held = true;
      const before = p.shown();
      p.press();
      p.move(1354.15);
      expect(p.shown() - before).toBeCloseTo(0, 9);
      expect(p.space()).toBeCloseTo(0.25, 9);
    }
  });

  it('puts the space above what the main area shows past the padding that its style gives it there', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'floor', padding: '8px' });
    const before = p.shown();
    p.press();
    p.move(1335.75);
    expect(p.main.values.get('padding-top')).toBe('8.25px');
    p.release();
    p.click();
    expect(p.main.values.get('padding-top')).toBe('8.25px');
    expect(p.shown()).toBe(before);
    // A line of a whole px at a display scale of 125 %: the page is asked for that px (1019), which it takes to a device
    // px past it (1019.2), and the space comes only then.
    const q = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'device', scale: 1.25, padding: '8px' });
    const at = q.shown();
    q.press();
    q.move(1319);
    expect(q.asked).toEqual([1019]);
    expect(parseFloat(q.main.values.get('padding-top') ?? '')).toBeCloseTo(8.203125, 9);
    expect(Math.abs(q.shown() - at)).toBeLessThanOrEqual(1 / 128);
  });

  it('keeps the pressed control in its place as such lines come one after another above it: the space above stays below a px', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'floor' });
    const before = p.shown();
    p.press();
    const off: number[] = [];
    const space: string[] = [];
    for (let lines = 1; lines <= 5; lines += 1) {
      p.move(1300 + 35.75 * lines);
      off.push(p.shown() - before);
      space.push(p.main.values.get('padding-top') ?? '');
    }
    expect(off).toEqual([0, 0, 0, 0, 0]);
    expect(p.asked).toEqual([1036, 1072, 1108, 1143, 1179]);
    expect(space).toEqual(['0.25px', '0.5px', '0.75px', '0px', '0.25px']);
  });

  // Two readings of a scaled control in Firefox differ by up to 1/60 px: a line of a whole px with such a difference does
  // not scroll the page a px further, with a space of nearly a px above that would stay after the click.
  it('scrolls by a line of a whole px, and puts no space above, when the reading differs from it by a fraction of a 16th of a px', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000 });
    const before = p.shown();
    p.press();
    p.move(1336 + 1 / 60);
    expect(p.asked).toEqual([1036]);
    expect(p.main.values.has('padding-top')).toBe(false);
    expect(p.shown() - before).toBeCloseTo(1 / 60, 9);
    p.move(1336 - 1 / 60);
    p.move(1300 + 1 / 60);
    expect(p.asked).toEqual([1036, 1000]);
    expect(p.main.values.has('padding-top')).toBe(false);
  });

  // Review r4 of #1891's fix, L1 (2026-12-05): Firefox at 125 % lands on the whole px it is asked for (1019), which is no
  // device px. A line of 19 px read a 64th of a px longer is scrolled by once, to 1019, with no space above: the page is
  // not taken on to the device px past it (1019.2), which would leave a space of 0.19 px that the click removes.
  it('scrolls once, to the whole px, and puts no space above, at 125 % where the page lands on the whole px it is asked for', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, scale: 1.25 });
    const before = p.shown();
    p.press();
    p.move(1319 + 1 / 64);
    p.moveInFrame(1319 + 1 / 64);
    expect(p.asked).toEqual([1019]);
    expect(p.space()).toBe(0);
    expect(Math.abs(p.shown() - before)).toBeLessThan(1 / 16);
  });

  // Review r3 of #1891's fix, L2 (2026-12-05): the scroll once more at a display scale goes to the device px at or past a
  // 16th of a px below `want`, as the first one goes to the whole px at or past it. At 125 %, a line of 20 px read a 64th
  // of a px longer is scrolled by once, to 1020, with no space above. At 175 %, a line of 21.15625 px puts the place a
  // 64th of a px past a device px (1021.142857); the page, asked for 1022, lands a px past the place (1022.285714), and is
  // taken back to that device px, not to the one after it (1021.714286, with a space of 0.56 px that the click leaves).
  it('scrolls once more to the device px within a 16th of a px below the place, where the page landed a px past it, and puts no space above', () => {
    const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'device', scale: 1.25 });
    const before = p.shown();
    p.press();
    p.move(1320 + 1 / 64);
    p.moveInFrame(1320 + 1 / 64);
    expect(p.asked).toEqual([1020]);
    expect(p.main.values.has('padding-top')).toBe(false);
    expect(p.shown() - before).toBeCloseTo(1 / 64, 9);
    const q = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'device', scale: 1.75 });
    const at = q.shown();
    q.press();
    q.move(1321.15625);
    q.moveInFrame(1321.15625);
    expect(q.asked).toEqual([1022, 1787 / 1.75]);
    expect(q.space()).toBe(0);
    expect(q.shown() - at).toBeCloseTo(21.15625 - 1787 / 1.75 + 1000, 9);
  });

  // A control outside the main area (the tabs) has no space above it that the hold makes: the page scrolls to the whole px
  // that draws it where it was drawn (scrollToDraw), which every browser lands on; less than a px from its place in the
  // layout. What is left stays counted, and a later move adds to it: lines that come one after another do not take the
  // control further and further from its place. At a display scale where the page lands on whole px only (WebKit at 200 %;
  // the device px asked first, 1071.5, is taken down to 1071), a box is drawn at the device px nearest its top: of the
  // whole px either side, the page goes to the one that draws it nearest where it was at the press, and of two as near,
  // half a px either side of it, to the one that draws it where it was before the line came.
  // Review r1 of #2013, M1 and L2 (2026-12-09): the page went to the place itself, and to the nearest whole px where it
  // landed more than half a px from it; the control was left up to half a px from its place, drawn a px off where that
  // took it past the middle of a px (0.5 px down at the second line here: 300.5, drawn at 301). Review r2 of #2013, M3:
  // at 200 % it went from 299.5 to 300.5 at the third line, a px, where a scroll kept it at 299.5.
  // Where it is drawn, in device px from where it was at the press: at 150 % and 200 %, one device px at some lines, where
  // no whole px draws it closer (1371.5 px at 150 %: 1071 and 1072 draw it 2/3 px either side of 300).
  for (const [scale, rows] of [
    [1, [0, 0, 0, 0, 0]],
    [1.5, [0, -1, 0, 0, 0]],
    [2, [0, -1, -1, 0, 0]],
  ] as const) {
    it(`draws a pressed control outside the held element where it was drawn as lines come above it, with a scroll to the whole px that does for each (a page that scrolls as WebKit's, at ${scale * 100} %)`, () => {
      const p = laidOut({ top: 1300, scroll: 1000, window: 700, height: 3000, landing: 'floor', scale, outside: true });
      /** Where a box at `top` in the window is drawn: the device px nearest it. */
      const row = (top: number) => Math.round(top * scale) / scale;
      const before = p.shown();
      p.press();
      const off: number[] = [];
      const drawn: number[] = [];
      for (let lines = 1; lines <= 5; lines += 1) {
        const asked = p.asked.length;
        p.move(1300 + 35.75 * lines);
        p.moveInFrame(1300 + 35.75 * lines);
        p.moveInFrame(1300 + 35.75 * lines);
        off.push(p.shown() - before);
        drawn.push(Math.round((row(p.shown()) - row(before)) * scale));
        expect(Math.abs(p.shown() - before)).toBeLessThan(1);
        expect(p.asked.length - asked).toBeLessThanOrEqual(scale === 1 ? 1 : 2);
      }
      expect(drawn).toEqual(rows);
      expect(off).toEqual(scale === 2 ? [-0.25, -0.5, -0.75, 0, -0.25] : [-0.25, -0.5, 0.25, 0, -0.25]);
      if (scale === 1) expect(p.asked).toEqual([1036, 1072, 1107, 1143, 1179]);
      expect(p.main.values.has('padding-top')).toBe(false);
    });
  }

  // Review r1 of #1891's fix, N1: at the page's top, the page was asked at each frame to scroll above it, for a control
  // that no space above takes down.
  it('asks no scroll above the page\'s top for a pressed control outside the held element', () => {
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 3000, outside: true });
    p.press();
    p.move(466);
    p.moveInFrame(466);
    p.moveInFrame(466);
    expect(p.asked).toEqual([]);
    // From 20 px down, once to the top.
    const q = laidOut({ top: 500, scroll: 20, window: 700, height: 3000, outside: true });
    q.press();
    q.move(466);
    q.moveInFrame(466);
    expect(q.asked).toEqual([0]);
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

  // Review r1 of #1891's fix, L1: Firefox leaves the page scrolled to a fraction of a px (a scroll of the page's own by a
  // fraction, a wheel). From there, such a difference would scroll the page to the next whole px, with no move of the layout.
  for (const outside of [false, true]) {
    it(`scrolls for no such difference from a page scrolled to a fraction of a px (a control ${outside ? 'outside' : 'in'} the held element)`, () => {
      const p = laidOut({ top: 1300, scroll: 1000.5, window: 700, height: 3000, outside });
      p.press();
      p.moveInFrame(1300 + 1 / 60);
      p.moveInFrame(1300 - 1 / 60);
      p.moveInFrame(1300 + 1 / 30);
      if (!outside) {
        p.moveInFrame(1300.5);
        p.moveInFrame(1299.5);
      }
      expect(p.asked).toEqual([]);
      expect(p.main.values.has('padding-top')).toBe(false);
    });
  }

  // Review r2 of #2013, L4: a control outside the held element (the tabs) was not kept for a move of up to half a px, and
  // was drawn a px off where that took it past the middle of a px. Firefox, from 1000.5 px, draws it at the px nearest its
  // place in the page less the whole px below the scroll: 300 at the press; 1300.5 would draw it at 301 from there, and at
  // 300 from 1001; 1299.5, at 300 from 1000.
  it('keeps a control outside the held element for a move of less than half a px, from a page scrolled to a fraction of a px', () => {
    const p = laidOut({ top: 1300, scroll: 1000.5, window: 700, height: 3000, outside: true });
    p.press();
    p.moveInFrame(1300.5);
    expect(p.asked).toEqual([1001]);
    p.moveInFrame(1300.5 + 1 / 60);
    p.moveInFrame(1300.5 - 1 / 60);
    expect(p.asked).toEqual([1001]);
    p.moveInFrame(1299.5);
    expect(p.asked).toEqual([1001, 1000]);
  });

  // At DPR 1 a control at 300.4 px, drawn at 300, moved 0.3 px down by a change above: 300.7, drawn at 301 where no scroll
  // follows (review r2 of #2013, L4).
  for (const landing of ['round', 'floor'] as const) {
    it(`keeps a control outside the held element drawn where it was for a move of a fraction of a px (a page that scrolls as ${landing === 'floor' ? 'WebKit' : 'Chromium'}'s)`, () => {
      const p = laidOut({ top: 1300.4, scroll: 1000, window: 700, height: 3000, landing, outside: true });
      p.press();
      p.moveInFrame(1300.7);
      expect(p.asked).toEqual([1001]);
      expect(Math.round(p.shown())).toBe(300);
    });
  }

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
    p.moveInFrame(534);
    expect(p.scrolls).toEqual([34]);
    p.release();
    p.click();
    expect(p.main.values.has('min-height')).toBe(false);
  });

  it('makes the held element long enough for the whole px that the page scrolls to', () => {
    const p = laidOut({ top: 500, scroll: 0, window: 700, height: 710, landing: 'floor' });
    const before = p.shown();
    p.press();
    // The button went 34.75 px down: the page scrolls 35 px, 25 of them past its end, and 0.25 px of space above take
    // the button down.
    p.move(534.75);
    expect(p.main.values.get('min-height')).toBe('735px');
    p.moveInFrame(534.75);
    p.moveInFrame(534.75);
    expect(p.asked).toEqual([35]);
    expect(p.scrolls).toEqual([35]);
    expect(p.shown()).toBe(before);
  });

  // Review r1 of #1891's fix, M1: Firefox gives the page's scroll height as a whole px, up from a length with a fraction of
  // a px (710.75 px: 711), and its scroll stops at that fraction. The page was asked at each frame for the same whole px,
  // and the control stayed 0.6 px from its place.
  it('makes the held element long enough where the page ends at a fraction of a px that its scroll height does not show', () => {
    const p = laidOut({ top: 500, scroll: 10.75, window: 700, height: 710.75 });
    const before = p.shown();
    p.press();
    p.move(518.6);
    p.moveInFrame(518.6);
    p.moveInFrame(518.6);
    // To 30: 19 px longer by the scroll height, 0.25 px more where the scroll stopped.
    expect(p.asked).toEqual([30, 30]);
    expect(p.main.values.get('min-height')).toBe('730px');
    expect(p.page.scrollTop).toBe(30);
    expect(p.shown() - before).toBeCloseTo(0, 9);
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
    expect(p.asked).toEqual([0]);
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

describe('a change before the press', () => {
  /** A page whose observers the test runs, and how often it was laid out. */
  function changing() {
    const observing = new Set<() => void>();
    let layouts = 0;
    const view = Object.assign(new EventTarget(), {
      MutationObserver: class {
        constructor(private readonly callback: () => void) {}
        observe() {
          observing.add(this.callback);
        }
        disconnect() {
          observing.delete(this.callback);
        }
      },
    });
    const documentElement = { getBoundingClientRect: () => ((layouts += 1), { height: 900 }) };
    const document = Object.assign(new EventTarget(), { defaultView: view, documentElement }) as unknown as Document;
    const stop = holdWhilePressed(() => undefined, undefined, document);
    return {
      stop,
      over: (control: boolean) => {
        const event = new Event('pointerover');
        Object.defineProperty(event, 'target', { value: { closest: () => (control ? {} : null) } });
        document.dispatchEvent(event);
      },
      /** The pointer goes from an element to `to`, or out of the page. */
      out: (to: object | null) => document.dispatchEvent(Object.assign(new Event('pointerout'), { relatedTarget: to })),
      down: () =>
        document.dispatchEvent(Object.assign(new Event('pointerdown'), { button: 0, isPrimary: true, pointerId: 1, clientX: 5, clientY: 5 })),
      up: () => document.dispatchEvent(Object.assign(new Event('pointerup'), { pointerId: 1, clientX: 5, clientY: 5 })),
      /** The click of the press: what its own handler changes comes in the same task. */
      click: () => view.dispatchEvent(new Event('click')),
      layouts: () => layouts,
      /** The layouts that a change of the document brought. */
      change: () => {
        const before = layouts;
        for (const callback of observing) callback();
        return layouts - before;
      },
    };
  }

  // WebKit 27 took a press's place in the page before the layout whose scroll anchoring scrolled it (2026-12-31).
  it('is laid out at once while the pointer is on a control, and only then', () => {
    const p = changing();
    expect(p.change()).toBe(0);
    p.over(true);
    expect(p.change()).toBe(1);
    expect(p.change()).toBe(1);
    p.over(false);
    expect(p.change()).toBe(0);
    p.over(true);
    p.stop();
    expect(p.change()).toBe(0);
  });

  // No pointerover tells that the pointer left the page, or that the finger of a tap is lifted.
  it('is not laid out once the pointer has left the page', () => {
    const p = changing();
    p.over(true);
    p.out({});
    expect(p.change()).toBe(1);
    p.out(null);
    expect(p.change()).toBe(0);
    p.stop();
  });

  // The Search tab pressed as a run ended moved down 61 px: the page was laid out short, before the click brought the form.
  // In a press it is: a dialog's button is not kept by the hold, and its release went to another element.
  it('is not laid out from the end of a press until its click has been handled, and then once', () => {
    vi.useFakeTimers();
    try {
      const p = changing();
      p.over(true);
      p.down();
      expect(p.change()).toBe(1);
      p.up();
      const pressed = p.layouts();
      p.click();
      expect(p.change()).toBe(0);
      expect(p.layouts()).toBe(pressed);
      vi.advanceTimersByTime(0);
      expect(p.layouts()).toBe(pressed + 1);
      expect(p.change()).toBe(1);
      p.down();
      p.up();
      p.click();
      p.out(null);
      vi.advanceTimersByTime(0);
      expect(p.change()).toBe(0);
      p.stop();
    } finally {
      vi.useRealTimers();
    }
  });
});
