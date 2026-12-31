// A press keeps the page's height until its click (line WQA, W-2, 2026-11-20). A click goes where the
// press and the release both were. When the page became shorter between them than where it was
// scrolled to (a run that ends, its results read, a cancelled or failed run's message in place of
// its status, another run shown, a list closed by the press), the browser moved the page up by as
// much, and the release came on another control: the press was no click. So from a press until its
// click, the element (the page's main area) keeps at least the height that the page had at the
// press; a press never makes it shorter.
//
// What the page says above its tabs is not in the main area: when it went (or came) between a press
// and its release, everything below it moved by as much, with the same end (W-3, 2026-11-21: a mode
// pressed as LOSAT was asked again was not chosen). So the page also learns when a press starts and
// ends (`pressed`), and keeps what it says there as it was until then (AppView).
//
// Only a press of the main button (a mouse's left one, a touch, a pen's tip) can be a click, so only
// it holds (a right press's release may go to its context menu). The hold ends on events: as the click's dispatch starts (its target is chosen by then, and
// what the click itself does is not held), or when the page learns that the press ended without one:
// the browser cancels it, or the pointer is released and then moves or a key is pressed. A release
// that the page never sees (another window taken during the press) ends it as well: the page sees the
// pointer move with no button down, or the window lose the focus (review r2 of W-2, M1: until then,
// such a press held until the next one). A timer only ends a hold whose click never came after its
// release (a touch that drags, a long touch): a tap's click may come in a later task than its release.
//
// What came, grew, shrank or went above the pressed control between its press and its release moved the control itself,
// with the same end (line WQA's D25 and D27, 2026-11-27): the inputs read again under -parse_deflines ("Reading the
// records…" for a moment in place of each card, then "Checking…" in place of a card's warning) moved Run LOSAT up by
// 35 to 175 px and back, and so did the warning that the query card's check adds as it ends; the label "Run LOSAT
// (2 runs)" lost its count while the inputs were read, and the button became narrower. The browsers' scroll anchoring
// (WebKit's since 27) does not act at the page's top, nor for a change between what it keeps in place and the control.
// So from a press until its click, while the pointer is over the pressed element, the page keeps that element
// where it was in the window and at least as large: when the page's layout moves its top by more than half a px, the
// page scrolls by as much. For an element in the held element, to a whole px (Chromium at a display scale such as 125 %
// or 90 % lands on a device px near it, and scrolls once more where that is too far), and space above what the held
// element shows takes the element down by what that scroll went past, below a px (a device px where that is longer), so
// that it is back in its place. For an element outside it (the tabs), which no such space takes down, to the device px
// or whole px next to its place that draws it where it was drawn (scrollToDraw), less than a px from its place in the
// layout (a device px where that is longer).
// Its top, as what it shows below its top stays under the pointer when the element itself grows or shrinks at its end (a
// warning, a section that comes in it); the top of its box in the layout, as a pressed button is scaled about its middle.
// Where the page cannot scroll that far (its end, its top), the held element makes the room until the click: it is
// longer, or has space above what it shows; what came back above takes that space back first. At the click the length
// goes, and so does the space above what the held element shows, but for its part below a px (a device px where that is
// longer): its going would move what the held element shows up by as much, which no scroll takes back. That part stays
// until the next press, which counts it as its own, or until the page stops the hold. The page looks at the element
// after each change of the document, before the next event (the release is one), and at each frame (a layout that
// changes with no change of the document). The browsers' own scroll anchoring is off meanwhile, as it would move the page a second time. The keeping
// ends as the pointer leaves the element (a move, a scroll, a release elsewhere), where a release would not click it.
// The page moves for nothing else: not for a press with the keys (the focused
// control takes it wherever it is), nor between presses, nor for what the click does, nor against a scroll during the
// press (a scroll does not change where the element is in the page), nor for an element fixed to the window or to a
// box that scrolls (position fixed or sticky), which the page's scroll does not move, nor for one that the press may
// resize (a text box's corner). A scroll of the page's own (keep-in-place.ts keeping what is read in place) waits
// while a press keeps a control that is in the page (`pressHeld`), and only then. A press on something that is no control (the
// space between things, a heading's text, a list's scroll bar; a drag that selects text) keeps its element in its place too, and
// the page's other scrolls go on: when a section comes in above, the element's place moves, the keeping scrolls back by as much
// first (its observer looks as the document changes), and keep-in-place.ts's keeping then finds what it keeps at its place and has
// nothing to do; when the element does not move (the section comes in below it), keep-in-place.ts keeps it as without a press.
//
// A change just before the press lost it too, in WebKit 27 (line WPUB, 2026-12-31): WebKit turns the pointer into a place in
// the page before it lays the page out for the press, and its scroll anchoring then scrolls the page, so the press went to
// what was above the control and the release to the control. So while the pointer is on a control, each change of the
// document is laid out at once, before a press can come. (A mouse's press where the pointer was not yet comes after a move,
// which lays the page out itself; a tap's click was right without this.) Also during a press, whose release goes to the
// wrong place in the same way where the hold keeps nothing (a button of a dialog, fixed to the window). Not from the hold's
// end until the click has been handled: a layout before the click's own handlers would show, and scroll to, a page that
// those handlers are about to fill again (the Search tab pressed as a run ended moved down 61 px).

/**
 * The padding and border of an element with `style` across its height (`height`) or across its width: what its box has
 * besides the height or width of its style (what min-height and min-width set); none when its box includes them.
 */
function edgesOf(style: CSSStyleDeclaration, height: boolean): number {
  if (style.boxSizing === 'border-box') return 0;
  const edges = height
    ? [style.paddingTop, style.paddingBottom, style.borderTopWidth, style.borderBottomWidth]
    : [style.paddingLeft, style.paddingRight, style.borderLeftWidth, style.borderRightWidth];
  return edges.reduce((sum, value) => sum + (parseFloat(value) || 0), 0);
}

/** The height that `element` has now, without its padding and border unless its box includes them (what min-height sets). */
function contentHeight(element: HTMLElement): number {
  return element.getBoundingClientRect().height - edgesOf(getComputedStyle(element), true);
}

/** How long after its release a press whose click has not come still holds. */
const UNCLICKED_MS = 1000;

/**
 * What a press can click: the elements that take the focus by their kind, and those that say by their role that a press on
 * them acts (a row, a canvas of the plots). Not `[tabindex]`: that also marks boxes that only take the focus from the page's
 * code (a heading, a list's viewport with its scroll bar, a scrolling text), on which no click is at stake.
 */
export const CONTROLS =
  'a[href], button, input, select, textarea, summary, label, canvas[role="application"], [role="button"], [role="tab"], [role="row"], [role="option"], [role="menuitem"], [role="link"]';

/** The pages in which a press keeps the pressed element in its place now. */
const keeping = new WeakSet<Document>();

/**
 * Whether a press keeps a pressed control in its place in `page` now: from the press until its click, while the pointer
 * is over the control and the control is in the page.
 */
export function pressHeld(page: Document = document): boolean {
  return keeping.has(page);
}

/** What is told as a press ends (onPressEnd). */
const pressEnds = new Set<() => void>();

/**
 * Calls `listener` as each press ends, however it ends: as its click is dispatched, before what the click does, or without
 * one (a cancel by the browser, a long touch, the window losing the focus). Nothing of the press holds any more by then.
 * Returns what stops it.
 */
export function onPressEnd(listener: () => void): () => void {
  pressEnds.add(listener);
  return () => pressEnds.delete(listener);
}

/**
 * The least step by which a scroll of `view`'s page moves what it shows: a px, or a device px where that is longer (at a
 * display scale or a zoom below 100 %, a device px is 1/`devicePixelRatio` px). No scroll takes a place closer to where
 * it is to be than half of it.
 */
export function scrollUnit(view: Window | null): number {
  return Math.max(1, 1 / (view?.devicePixelRatio || 1));
}

/**
 * How scrollToDraw scrolls: `scroll` takes the page to a scroll; `canvas`, what is kept is a canvas; `was`, its top in the
 * window before the change (`to` where not given).
 */
export interface DrawScroll {
  readonly scroll?: (top: number) => void;
  readonly canvas?: boolean;
  readonly was?: number;
}

/**
 * Scrolls `view`'s page (`page`: its scrolling element) so that what is at `from` in the window is drawn where what is at
 * `to` was drawn, as near as the page scrolls, never above the page's top; nothing scrolls where they are the same. It
 * returns whether the page is at the scroll it chose: not where the page's top or end stopped it short of it (what it
 * keeps is then drawn elsewhere by what the page lacked, which keepInPlace does not take back at the next change). A
 * browser lays a box out to a fraction of a px, scrolls by device px (Chromium at a display scale, Firefox to a fraction)
 * or by whole px (WebKit; Chromium at 100 %), and draws a box at the device px nearest its top; a canvas at the px of the
 * steps it scrolls by (WebKit at DPR 2 draws a canvas at the whole px nearest its top, and Chromium at a display scale at
 * the device px). Of the scrolls next to the one that would take it to `to`, the page goes to the one that draws it where
 * `to` was drawn. So it does not move on the screen where a scroll keeps it there, and in the layout it stays less than a
 * step from `to`. The scroll nearest `to` drew a canvas a px off (at 300.03 px, kept by 1378.5 px at DPR 1: WebKit took
 * 3078.5 down to 3078, and Firefox went there, each drawing it at 301; review of #2013, 2026-12-09).
 * The page is asked for the device px first. Where it landed elsewhere (WebKit at DPR 2 scrolls by whole px), it goes to
 * the whole px either side that draws a box (at the device px nearest its top) nearest where `to` was drawn; of two as
 * near, half a px either side of it at DPR 2, to the one that draws it where it was before the change (`was`), so that it
 * does not go from one of those rows to the other, a px, from one change to the next. No scroll draws it closer there:
 * WebKit draws such a box half a px off at both (no scroll within 2 px drew it closer at any of 25 such keepings,
 * dpflake/f3-probe). The callers keep `to` from one change to the next (keep-in-place.ts; the press's place), so the half
 * px left at one change does not add up with the next: measured afresh, the Range block went 9 px off in 300 changes.
 * For a canvas the device px that draws it where it was is not always the whole px that does (a
 * canvas at 299.53 px drawn at 300 and grown 471.75 px above: the device px 3551 drew it at 299 in WebKit at DPR 2, the
 * whole px 3550 at 300); where they differ and the device px is a whole px too, the page is asked first for the device
 * px next to it, which is no whole px, and goes to the device px where it landed there (Chromium, Firefox), else to the
 * whole px (WebKit). Where Firefox left the page at a fraction of a px (a scroll of its own), its drawing there is not
 * known from the page: it draws the page as scrolled to the whole px below (1700.25, 1700.5 and 1700.75 draw as 1700),
 * which Chromium, scrolled to a device px, does not. Firefox at DPR 2 draws a box at the device px nearest its place in
 * the page less that whole px, so a place whose device px is a half px is drawn half a px off at every scroll. Also
 * keep-in-place.ts's scroll.
 */
export function scrollToDraw(view: Window, page: Element, from: number, to: number, how: DrawScroll = {}): boolean {
  if (from === to) return true;
  const scroll = how.scroll ?? ((top: number) => view.scrollTo({ top, behavior: 'instant' }));
  const scrolled = page.scrollTop;
  const device = 1 / (view.devicePixelRatio || 1);
  /**
   * The scroll, a whole number of `step`s, that draws it as it was drawn: the device px or whole px nearest each top;
   * below 0 where that is above the page's top.
   */
  const drawing = (step: number): number => (Math.round((scrolled + from) / step) - Math.round(to / step)) * step;
  const near = (a: number, b: number): boolean => Math.abs(a - b) <= 1 / 64;
  /** Scrolls the page to `top` where it is not there. */
  const go = (top: number): void => {
    if (!near(page.scrollTop, top)) scroll(top);
  };
  /** Whether the page's end stopped it before `top`: it is short of it, and at its end (Firefox's to a fraction of a px). */
  const ended = (top: number): boolean => page.scrollTop < top - 1 / 64 && page.scrollTop + page.clientHeight > page.scrollHeight - 1;
  const wanted = drawing(device);
  const wantedWhole = drawing(scrollUnit(view));
  const there = Math.max(0, wanted);
  const whole = Math.max(0, wantedWhole);
  if (how.canvas === true && !near(there, whole)) {
    // The device px next to `there` towards `whole`, where `there` is a whole px: its landing tells the page's steps.
    const asked = near(there, Math.round(there)) ? there + Math.sign(whole - there) * device : there;
    go(asked);
    const landed = near(page.scrollTop, asked);
    const stopped = !landed && ended(asked);
    go(landed ? there : whole);
    return !stopped && near(page.scrollTop, landed ? there : whole);
  }
  go(there);
  // There, unless the page's top stopped it: the device px is above it, or for a canvas the whole px (it may be drawn at
  // that px: at the top, where `there` and `whole` are the same, no landing tells which).
  if (near(page.scrollTop, there)) return wanted >= 0 && (how.canvas !== true || wantedWhole >= 0);
  const stopped = ended(there);
  /** The device px nearest a top in the window: where a box is drawn. */
  const row = (top: number): number => Math.round(top / device) * device;
  /** How far from where a box at `at` is drawn the scroll `top` draws it. */
  const off = (top: number, at: number): number => Math.abs(row(scrolled + from - top) - row(at));
  const was = how.was ?? to;
  let best = whole;
  for (const top of [Math.floor(there), Math.ceil(there)].map((px) => Math.max(0, px))) {
    const nearer = off(top, to) - off(best, to);
    if (nearer < -1 / 64 || (nearer <= 1 / 64 && off(top, was) < off(best, was) - 1 / 64)) best = top;
  }
  go(best);
  return !stopped && near(page.scrollTop, best);
}

/** A point in the window. */
interface Point {
  readonly x: number;
  readonly y: number;
}

/**
 * The box of `element` in the window, as shown (`shown`) and as it is in the layout (`laid`): without the scale of its
 * transform, which a pressed button has about its middle (scale(0.97)). That scale does not move the middle, so the box
 * in the layout is the one around the shown box's middle with the size that the layout gives the element: the width and
 * height of its style, with its padding and border where its box does not include them (the shown size where its style
 * gives none in px). That needs a transform about the element's middle (the default origin; the app sets no other), no
 * transformed box around it, and a style whose width and height are those of its box (not a table cell with room in it,
 * nor an element under `zoom`): what a press can keep in the app. The scale itself is not read: while the pressed look
 * comes (its transition, 0.1 s), WebKit gave the shown box and the style's transform from two instants of it (one read in
 * ten of both in one task), and the size that the transform's scale took back out of the shown box made the box in the
 * layout up to 0.02 px higher than it was: the page scrolled by as much, which WebKit took as a whole px up, and the page
 * moved under the press (tabs.spec.ts in app (webkit) on CI, 2026-12-02 and 2026-12-03). The size of the layout does not
 * change with the transition.
 */
function boxesOf(element: HTMLElement): { shown: DOMRect; laid: { top: number; bottom: number; left: number; right: number } } {
  const shown = element.getBoundingClientRect();
  const style = getComputedStyle(element);
  if (!style.transform || style.transform === 'none') return { shown, laid: shown };
  const size = (value: string, edges: number, otherwise: number): number => (value.endsWith('px') ? parseFloat(value) + edges : otherwise);
  const width = size(style.width, edgesOf(style, false), shown.width);
  const height = size(style.height, edgesOf(style, true), shown.height);
  const x = shown.left + shown.width / 2;
  const y = shown.top + shown.height / 2;
  return { shown, laid: { top: y - height / 2, bottom: y + height / 2, left: x - width / 2, right: x + width / 2 } };
}

/**
 * Where the top of `element` is in the page: the top of its box in the layout, from the page's top, with the scroll of
 * the window and of every box around it added back, so that only a change of the page's layout moves it, not a scroll
 * nor a scale. Undefined when the element is not shown: gone from the page, or hidden.
 */
function placeOf(element: HTMLElement): number | undefined {
  if (!element.isConnected || element.getClientRects().length === 0) return undefined;
  let place = boxesOf(element).laid.top;
  for (let around = element.parentElement; around !== null; around = around.parentElement) place += around.scrollTop;
  return place;
}

/** Whether `at` is on `element`, as it is shown or as it is in the layout. */
function under(element: HTMLElement, at: Point): boolean {
  const { shown, laid } = boxesOf(element);
  const inside = (box: { top: number; bottom: number; left: number; right: number }): boolean =>
    at.x >= box.left && at.x <= box.right && at.y >= box.top && at.y <= box.bottom;
  return inside(shown) || inside(laid);
}

/**
 * The element that a press is on, to keep: the press's target, or the nearest element around it that is laid out as a
 * box (a button's icon is in the button). None for the page itself; for an element that the press may resize (a text
 * box's corner), whose size and place the press changes; or for one fixed to the window or to a box that scrolls, which
 * the page's scroll does not move.
 */
function pressedElement(event: Event, page: Document): HTMLElement | undefined {
  let node = event.target as Node | null;
  while (node && !('offsetParent' in node)) node = node.parentNode;
  const element = node as HTMLElement | null;
  if (!element || element === page.body || element === page.documentElement) return undefined;
  if (getComputedStyle(element).resize !== 'none') return undefined;
  for (let at: HTMLElement | null = element; at !== null; at = at.parentElement) {
    const position = getComputedStyle(at).position;
    if (position === 'fixed' || position === 'sticky') return undefined;
  }
  return element;
}

/**
 * Holds the height of `element()` from each press on `target` until its click, keeps the pressed element where it was in
 * the window and as large, and says to `pressed` when a press starts (true) and ends (false); returns the function that
 * stops.
 */
export function holdWhilePressed(
  element: () => HTMLElement | undefined,
  pressed: (now: boolean) => void = () => undefined,
  target: Document = document,
): () => void {
  const view = target.defaultView;
  /** The pointers down. */
  const down = new Set<number>();
  let held: HTMLElement | undefined;
  let pressing = false;
  let unclicked: ReturnType<typeof setTimeout> | undefined;
  /**
   * The element pressed and kept, where its top is in the page (`placeOf`) when it is in its place in the window,
   * scrolled as now, the pointer that pressed it, and where that pointer is in the window; for an element outside the held
   * element, its top in the page as read when the page last kept it (at the press, at first).
   */
  let kept: { element: HTMLElement; place: number; pointer: number; at: Point; read: number } | undefined;
  /** The styles that the hold set, besides the held element's height, with the values that they had before. */
  const styles = new Map<CSSStyleDeclaration, Map<string, string>>();
  const set = (style: CSSStyleDeclaration, name: string, value: string): void => {
    const before = styles.get(style) ?? new Map<string, string>();
    styles.set(style, before);
    if (!before.has(name)) before.set(name, style.getPropertyValue(name));
    style.setProperty(name, value);
  };
  /** Gives the styles that the hold set back their values from before: those of `style`, or all. */
  const restore = (style?: CSSStyleDeclaration): void => {
    for (const [each, before] of styles) {
      if (style !== undefined && each !== style) continue;
      for (const [name, value] of before) {
        if (value === '') each.removeProperty(name);
        else each.setProperty(name, value);
      }
      styles.delete(each);
    }
  };
  /**
   * The space that the hold put above what the held element shows, and the padding that it had there before; after the
   * click, the part of that space below a `unit`, which stays above what `spaced` shows (release).
   */
  let room = 0;
  let padding = 0;
  let spaced: HTMLElement | undefined;
  let frame: number | undefined;
  /** A px, or a device px where that is longer (scrollUnit). */
  const unit = (): number => scrollUnit(view);
  /**
   * A space to the nearest 64th of a px: Chromium and WebKit lay a length out down to a 64th of a px, and a space that the
   * arithmetic of a scroll left a little short of one (0.24998 px for 0.25) went a 64th lower; Firefox takes a 64th to the
   * nearest of its own unit (1/60 px).
   */
  const sixtyFourths = (px: number): number => Math.round(px * 64) / 64;
  /** Puts `space` px of space, to a 64th of a px, above what `around` shows: above the padding that it had there before. */
  const spaceAbove = (around: HTMLElement, space: number): void => {
    const laid = sixtyFourths(space);
    if (laid === room) return;
    if (room === 0) padding = parseFloat(getComputedStyle(around).paddingTop) || 0;
    room = laid;
    set(around.style, 'padding-top', `${padding + room}px`);
  };
  /**
   * Takes the pressed element back to its place in the window when the page's layout moved it. For an element in the held
   * element, the page scrolls to the whole px at or past the place (or to a device px, where it lands on those only), and
   * space above what the held element shows takes the element down by the rest, below a `unit`; where the page's top is
   * past the place, that space is as large as needed; the part of it below a `unit` that an earlier click left is counted
   * in it. What comes back above the element takes that space back first. For an element outside it, the page scrolls to
   * where it is drawn where it was (scrollToDraw). Where the page cannot scroll so far down, the held element is longer by
   * what is missing.
   */
  const keep = (): boolean => {
    if (kept === undefined || view === null) return false;
    // An element that left the page (a placeholder that its content took the place of) is no longer pressed: its place is
    // gone, and nothing is left to keep.
    if (!kept.element.isConnected) {
      unkeep();
      return false;
    }
    const now = placeOf(kept.element);
    if (now === undefined) return true;
    const moved = now - kept.place;
    const page = target.scrollingElement ?? target.documentElement;
    // The held element when space above what it shows takes the pressed element down: the pressed element is in it.
    const around = held !== undefined && held !== kept.element && held.contains(kept.element) ? held : undefined;
    // A scaled element's arithmetic does not move the page: Firefox gives its shown box to its own unit (1/60 px), so two
    // readings of its middle differ by up to 1/60 px, a press during the release of the one before included; and the
    // page, which Firefox may leave scrolled to a fraction of a px, is not scrolled to the next whole px for such a
    // difference. An element in the held element is in its place when it is no more than half a px from it, and nothing
    // moves for less: what is left stays counted, and a later move adds to it. An element outside it, which no space above
    // takes down, is kept for any move of more than 1/30 px since the page last kept it (two such readings): where a
    // reading's 1/60 px either side of where the px nearest it changes scrolled the page, it went a px down and back at
    // each frame. A move of less than half a px drew the tabs a px off (300.4 px, 0.3 px down: drawn at 301; review r2 of
    // #2013, L4); a move of no more than 1/30 px waits for the next to add to it.
    if (around === undefined ? Math.abs(now - kept.read) <= 1 / 30 : Math.abs(moved) <= 0.5) return true;
    const scrolled = page.scrollTop;
    /** Scrolls the page to `to`, with the held element longer where the page does not reach so far. */
    const scroll = (to: number): void => {
      if (held !== undefined && to > scrolled) {
        // How far the page reaches: its scroll height, or where it fits the window (which that height then is), its own;
        // and what it lacks to reach `to`.
        const length = page.scrollHeight > page.clientHeight ? page.scrollHeight : target.documentElement.getBoundingClientRect().height;
        const missing = to - (length - page.clientHeight);
        if (missing > 0) held.style.minHeight = `${contentHeight(held) + missing}px`;
      }
      view.scrollTo({ top: to, behavior: 'instant' });
      // Firefox gives the page's scroll height as a whole px, up from a page whose length has a fraction of a px (1456.75
      // px: 1457), and its scroll stops at that fraction, the page's end: the held element is longer by what the scroll
      // lacked, and the page scrolls again, once. Not where the page stopped below `to` before its end (Chromium at a
      // display scale, below).
      if (held !== undefined && to > scrolled && page.scrollTop < to && page.scrollTop + page.clientHeight > page.scrollHeight - 1) {
        held.style.minHeight = `${contentHeight(held) + to - page.scrollTop}px`;
        view.scrollTo({ top: to, behavior: 'instant' });
      }
    };
    if (around === undefined) {
      // An element outside the held element is drawn where it was (scrollToDraw): its place in the window is `kept.place`
      // less the page's scroll, with the scrolls of the boxes around it, whole px, which change no px nearest it.
      const was = kept.read - scrolled;
      kept.read = now;
      scrollToDraw(view, page, now - scrolled, kept.place - scrolled, { scroll, canvas: kept.element.localName === 'canvas', was });
    } else {
      // Where the page would be scrolled for the element to be in its place with no space above what the held element shows.
      const want = scrolled + moved - room;
      // The page scrolls first to a whole px, not to a fraction of one: WebKit took a scroll to 1035.75 down to 1035,
      // Chromium took it to the nearest px, and the element stayed up to 0.75 px from its place. To the whole px at or past
      // `want`, and the space above takes the rest; but a `want` no more than a 16th of a px past a whole px scrolls to that
      // px and leaves as much counted, up to a 16th of a px: two readings of one place differ by up to 1/60 px (above), and
      // a line of a whole px would else scroll the page a px further, with a space of nearly a px that stays after the
      // click. Never above the page's top.
      const to = Math.max(0, Math.ceil(want - 1 / 16));
      spaceAbove(around, Math.max(0, to - want));
      if (to !== scrolled) {
        scroll(to);
        // Chromium at a display scale that is no whole number (a display at 125 % or 150 %, a zoom of 90 %) scrolls to the
        // nearest device px only: a scroll to 1019 went to 1019.2 at 125 %, to 1018.86 at 175 % and to 1018.75 at 80 %. The
        // space above takes what the page went past `want`. Where the page is more than a 16th of a px below `want`, or a
        // `unit` or more past it (to a 64th of a px, as the space would be), it scrolls once more, to the device px at or
        // past a 16th of a px below `want` (as above).
        const landed = page.scrollTop;
        const scale = view.devicePixelRatio || 1;
        if (landed < want - 1 / 16 || sixtyFourths(landed - want) >= unit()) {
          const device = Math.max(0, Math.ceil((want - 1 / 16) * scale) / scale);
          if (device !== landed) view.scrollTo({ top: device, behavior: 'instant' });
        }
        spaceAbove(around, Math.max(0, page.scrollTop - want));
      }
    }
    // What the page scrolled is taken back. What is left of `moved` stays counted for the next look: less than a `unit`
    // for an element outside the held element, up to a 16th of a px for one in it, or what the page could not scroll.
    kept.place += page.scrollTop - scrolled;
    // The styles set here changed the document: that is no change to look at again.
    observer?.takeRecords();
    return true;
  };
  const observer = view?.MutationObserver === undefined ? undefined : new view.MutationObserver(keep);
  const layOut = (): void => void target.documentElement.getBoundingClientRect();
  /** Lays the page out after each change while the pointer is on a control: a press then finds it where it is shown. */
  const settle = view?.MutationObserver === undefined ? undefined : new view.MutationObserver(layOut);
  /** Whether the pointer is on a control. */
  let onControl = false;
  /** Set from the end of a press until its click has been handled: `settle` rests until then. */
  let resting: ReturnType<typeof setTimeout> | undefined;
  const settling = (): void => {
    if (!onControl || resting !== undefined) settle?.disconnect();
    else settle?.observe(target.documentElement, { subtree: true, childList: true, attributes: true, characterData: true });
  };
  const onOver = (event: PointerEvent): void => {
    onControl = (event.target as Element | null)?.closest?.(CONTROLS) != null;
    settling();
  };
  /** The pointer left the page, or the finger that was the pointer is lifted: no `pointerover` tells it. */
  const onOut = (event: PointerEvent): void => {
    if (event.relatedTarget !== null) return;
    onControl = false;
    settling();
  };
  const eachFrame = (): void => {
    frame = undefined;
    if (keep()) frame = view?.requestAnimationFrame(eachFrame);
  };
  /** Stops keeping the pressed element in its place: its size and the browsers' scroll anchoring are as before. */
  const unkeep = (): void => {
    if (kept === undefined) return;
    restore(kept.element.style);
    if (target.body) restore(target.body.style);
    kept = undefined;
    keeping.delete(target);
    observer?.disconnect();
    if (frame !== undefined) view?.cancelAnimationFrame(frame);
    frame = undefined;
  };
  /** The pointer that pressed the kept element is at `at`: the element stays in its place while the pointer is on it. */
  const follow = (at?: Point): void => {
    if (kept === undefined) return;
    if (at !== undefined) kept.at = at;
    if (keep() && !under(kept.element, kept.at)) unkeep();
  };
  const release = (): void => {
    clearTimeout(unclicked);
    unclicked = undefined;
    unkeep();
    if (held !== undefined) {
      held.style.removeProperty('min-height');
      restore();
      // The part of the space above what the held element shows that is below a `unit` stays: its going would move what
      // the element shows up by as much, which no scroll of the page takes back. The next press counts it as its own, or
      // puts it away for another held element; it goes when the hold stops.
      room -= Math.floor(room / unit()) * unit();
      if (room > 0) set(held.style, 'padding-top', `${padding + room}px`);
      spaced = held;
      held = undefined;
    }
    if (!pressing) return;
    pressing = false;
    // In the next task the click of this press has been handled, and what it changed is laid out.
    clearTimeout(resting);
    resting = setTimeout(() => {
      resting = undefined;
      if (onControl) layOut();
      settling();
    }, 0);
    settling();
    pressed(false);
    for (const listener of pressEnds) listener();
  };
  const onDown = (event: PointerEvent): void => {
    if (event.button !== 0) return;
    // A primary pointer starts a new press: a pointer whose release never came is forgotten.
    if (event.isPrimary) down.clear();
    down.add(event.pointerId);
    clearTimeout(unclicked);
    unclicked = undefined;
    if (!pressing) {
      pressing = true;
      pressed(true);
    }
    const next = element();
    if (spaced !== undefined && spaced !== next) {
      restore(spaced.style);
      room = 0;
    }
    spaced = undefined;
    if (next !== undefined) {
      if (held !== undefined && held !== next) held.style.removeProperty('min-height');
      // The height that the element has now (a hold of an earlier press included), without its padding and border.
      next.style.minHeight = `${contentHeight(next)}px`;
      held = next;
    }
    // The element pressed (the latest press's, of several pointers) keeps its place and its size from here, while the
    // pointer is on it: the size that its box has in the layout (what min-width and min-height set; its pressed look,
    // scaled, is not in it).
    unkeep();
    const on = pressedElement(event, target);
    const at = { x: event.clientX, y: event.clientY };
    const place = on === undefined || !under(on, at) ? undefined : placeOf(on);
    if (on === undefined || place === undefined || observer === undefined) return;
    kept = { element: on, place, pointer: event.pointerId, at, read: place };
    // Only a press on a control can be a click that the page's moving loses: a press on the space between things
    // (a drag that selects text) keeps its element in its place, and the page's other scrolls go on.
    if (on.closest?.(CONTROLS) != null) keeping.add(target);
    if (on !== held) {
      const size = getComputedStyle(on);
      if (size.width.endsWith('px')) set(on.style, 'min-width', size.width);
      if (size.height.endsWith('px')) set(on.style, 'min-height', size.height);
    }
    if (target.body) set(target.body.style, 'overflow-anchor', 'none');
    observer.observe(target.documentElement, { subtree: true, childList: true, attributes: true, characterData: true });
    frame = view?.requestAnimationFrame(eachFrame);
  };
  const onUp = (event: PointerEvent): void => {
    down.delete(event.pointerId);
    // Released elsewhere than on the kept element, the press does not click it.
    if (event.pointerId === kept?.pointer) follow({ x: event.clientX, y: event.clientY });
    if (down.size === 0 && pressing) unclicked = setTimeout(release, UNCLICKED_MS);
  };
  const onCancel = (event: PointerEvent): void => {
    down.delete(event.pointerId);
    if (down.size === 0) release();
  };
  /** The click of the press is dispatched (the window's listener in the capture phase comes first). */
  const onClick = (): void => {
    if (down.size === 0) release();
  };
  /** A press released without a click (also a release that the page did not see): a move with no button down, or a key. */
  const onMove = (event: PointerEvent): void => {
    if (event.buttons === 0) down.delete(event.pointerId);
    if (pressing && down.size === 0) release();
    else if (event.pointerId === kept?.pointer) follow({ x: event.clientX, y: event.clientY });
  };
  /** The page or a box in it scrolled: the kept element may no longer be under the pointer. */
  const onScroll = (): void => follow();
  const onKey = (): void => {
    if (down.size === 0) release();
  };
  /** The window loses the focus: the page no longer sees the pointer, nor its release. */
  const onBlur = (event: Event): void => {
    if (event.target !== view) return;
    down.clear();
    release();
  };
  const capture = { capture: true, passive: true };
  target.addEventListener('pointerdown', onDown, capture);
  target.addEventListener('pointerup', onUp, capture);
  target.addEventListener('pointercancel', onCancel, capture);
  target.addEventListener('pointermove', onMove, capture);
  target.addEventListener('pointerover', onOver, capture);
  target.addEventListener('pointerout', onOut, capture);
  target.addEventListener('keydown', onKey, capture);
  target.addEventListener('scroll', onScroll, capture);
  view?.addEventListener('click', onClick, capture);
  view?.addEventListener('blur', onBlur, { passive: true });
  return () => {
    target.removeEventListener('pointerdown', onDown, capture);
    target.removeEventListener('pointerup', onUp, capture);
    target.removeEventListener('pointercancel', onCancel, capture);
    target.removeEventListener('pointermove', onMove, capture);
    target.removeEventListener('pointerover', onOver, capture);
    target.removeEventListener('pointerout', onOut, capture);
    target.removeEventListener('keydown', onKey, capture);
    target.removeEventListener('scroll', onScroll, capture);
    view?.removeEventListener('click', onClick, capture);
    view?.removeEventListener('blur', onBlur);
    down.clear();
    release();
    clearTimeout(resting);
    settle?.disconnect();
    restore();
    room = 0;
  };
}
