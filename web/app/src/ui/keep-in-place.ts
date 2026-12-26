// What is being read keeps its place in the window as the page changes above it. The Alignments read their Ranges'
// sections as they come into view, and show the selected HSP's in its Range: each makes its block longer or shorter, and
// moved what is below it, the Dot Plot among it, by as much. The browsers' own scroll anchoring is not in WebKit, and is
// left out for the Alignments (styles.css), so the page keeps the place itself, the same in every browser.
//
// One place is kept for every change: the reader's place when the reader is at a part of the page that keeps one (the
// list of queries, the Graphic Summary, the Descriptions, the table of the HSPs, the Dot Plot: the pointer over it, or
// the focus in it, with the list, its canvas or its rows on the screen), or else at the control that their last key was pressed on (while it has the
// focus and is on the screen); else the place the change's caller gives (the
// Alignments: the Range being read, which is the place the last keeping kept while nothing moved it since); else, where
// neither gives any and the focus is on nothing on the screen (a key such as Shift was pressed there), the part of the
// page that the pointer was moved to and still rests over, as a click without a move goes there, but not what the page's
// own jump, a key's scroll or a change of the page brought under it (restingPlace). So the plot
// does not move from under the pointer as a Range above it is read, nor as a subject chosen in it brings its heading,
// and a jump to the Alignments (the focus leaves the plot) keeps the Range jumped to, not the plot (2026-12-05); and a
// key press of "Show earlier matches" or "Show later matches" leaves the button, its ring and its Tab where they were,
// as the Ranges it brings come under or above it (2026-12-24: the Range being read was kept, and the button went out of
// the view, its top to -5,077 px or 10,880 px in the window); and a mouse press of "Show earlier matches" leaves the
// Range being read where it was as the sections of the Ranges it brought above it are read (each reading kept the first
// of them on the screen, and the Range being read went 942 px down, out of the view). A later keeping of what grows
// above the place by itself (a size change, with no change of the store) would keep the same place.

import { nextTick, onMounted, onUnmounted, watch } from 'vue';
import { onPressEnd, pressHeld, scrollToDraw, scrollUnit, type DrawScroll } from './press-hold';

/** Where something is in the window (the top or the end of an element); nothing while there is nothing to keep. */
export type Place = () => number | undefined;
/** No place of the caller's own: the reader's place only, when there is one. */
export const NOWHERE: Place = () => undefined;

/** A part of the page that the reader may be at, and the element that keeps its place while they are. */
export interface PreferredPlace {
  /** The part of the page: the reader is at it while the pointer is over it, or the focus is in it. */
  region: () => Element | undefined;
  /** What stays put, while it is on the screen. */
  anchor: () => Element | undefined;
}
const preferred = new Set<{ place: PreferredPlace }>();

/**
 * The reader's last act: where the pointer was and what it was over, and which element had the focus then; a key has no
 * pointer, and the page's scroll as it left the page (`scroll`: as it was at the key, or where the page's own keeping took
 * it since). The pointer tells where the reader is only while the focus is still where it was: a jump moves the focus (to
 * the Range's label) and leaves the pointer where it was. A jump that leaves the focus where it was (`jumped`) took the
 * reader from there all the same, until their next act.
 */
let act: { x?: number; y?: number; over?: Element | null; focus: Element | null; scroll?: number; jumped?: true } | undefined;
/**
 * Where the pointer was at its last event, acts or not, whether it rests there since (a finger leaves none behind), and
 * what it was over at its last act (as in `act`).
 */
let pointer: { x: number; y: number; rests: boolean; over: Element | null | undefined } | undefined;
/**
 * Whether the page's own jump (jumpTo) or a key's scroll came since the pointer's last act: it brought what is under the
 * pointer now (or, for a scroll that no key came after yet, keyScrolled).
 */
let brought = false;
function pointerOf(event: Event, over: Element | null | undefined): NonNullable<typeof pointer> {
  const { clientX, clientY, pointerType } = event as PointerEvent;
  return { x: clientX, y: clientY, rests: pointerType !== 'touch', over };
}
/** The pointer's act at `event`, over what it names (nothing: the region's box alone decides). */
function pointerAct(event: Event, over?: Element | null): void {
  const focus = document.activeElement;
  pointer = pointerOf(event, over);
  brought = false;
  const { x, y } = pointer;
  act = over === undefined ? { x, y, focus } : { x, y, over, focus };
}
function onPointer(event: Event): void {
  pointerAct(event, event.target as Element | null);
}
/**
 * A move of a still pointer is not an act: the page moved under it (WebKit sends one after a scroll, over what the scroll
 * brought there), and the reader did nothing. The move says so by its movement, 0 both ways (the first move after the
 * page began to listen too), or by its place, where the pointer already was. Else the move is an act like the others.
 */
function onPointerMove(event: Event): void {
  const { clientX, clientY, movementX, movementY } = event as MouseEvent;
  if (movementX === 0 && movementY === 0) {
    pointer = pointerOf(event, pointer?.over);
    return;
  }
  if (pointer?.x === clientX && pointer.y === clientY) return;
  onPointer(event);
  endHoldOnceLeft();
}
/**
 * The wheel scrolls the page under the pointer: what the pointer was over before that scroll is not what it is over
 * after it, so the act names nothing, and the region's box decides.
 */
function onWheel(event: Event): void {
  pointerAct(event);
  endHoldOnceLeft();
}
/** The page's scrolling element. */
const scrollingElement = () => document.scrollingElement ?? document.documentElement;
/** Whether the page was scrolled since the reader's last act, a key (the page's own keepings take the act along). */
const keyScrolled = (): boolean => act?.scroll !== undefined && act.scroll !== scrollingElement().scrollTop;
function onKey(): void {
  // What an earlier key's scroll brought under the pointer is no place that the pointer went to, after this key either.
  brought ||= keyScrolled();
  act = { focus: document.activeElement, scroll: scrollingElement().scrollTop };
  endHoldOnceLeft();
}
/** How long after its last scroll event a scroll has stopped (WebKit before Safari 26.2 has no `scrollend`). */
const SCROLLED_MS = 150;
let scrolling: ReturnType<typeof setTimeout> | undefined;
/**
 * A scroll may take the place from under the pointer with no act after it (a finger's, whose pointer is cancelled as it
 * begins). It is looked at once it has stopped: the page's own scroll, as a hold ends, would stop it.
 */
function onScroll(): void {
  if (held === undefined) return;
  clearTimeout(scrolling);
  scrolling = setTimeout(endHoldOnceLeft, SCROLLED_MS);
}
const ACTS = [
  ['pointermove', onPointerMove],
  ['pointerdown', onPointer],
  ['pointerup', onPointer],
  ['wheel', onWheel],
  ['keydown', onKey],
  // No acts, but they may take the reader from where they were.
  ['focusin', endHoldOnceLeft],
  ['scroll', onScroll],
] as const;
const LISTENING = { capture: true, passive: true } as const;
function listen(on: boolean): void {
  for (const [type, listener] of ACTS) {
    if (on) document.addEventListener(type, listener, LISTENING);
    else document.removeEventListener(type, listener, LISTENING);
  }
}

/** How many listenings asked (listenToReader) have not ended. */
let listenings = 0;
/**
 * The page listens to the reader's acts (the pointer, the wheel, the keys) from now until the returned stop, and while
 * another listening lasts. Every view whose changes keep a place (keepInPlace) listens from when it comes into the page
 * until it leaves, so that the act before any of its changes was heard: the Alignments, and the list of queries, the plots
 * and the tables by their preferred places. As the last listening ends, the page forgets the last act, and the last keeping (placeKept):
 * its place holds the view that measured it.
 */
export function listenToReader(): () => void {
  if (listenings === 0) listen(true);
  listenings += 1;
  let ended = false;
  return () => {
    if (ended) return;
    ended = true;
    listenings -= 1;
    if (listenings > 0) return;
    listen(false);
    act = undefined;
    pointer = undefined;
    brought = false;
    last = undefined;
  };
}

/**
 * Makes `place` the reader's place while the reader is at its region and its anchor is on the screen; the page listens
 * to the reader meanwhile (listenToReader). Returns what ends it.
 */
export function preferPlace(place: PreferredPlace): () => void {
  const entry = { place };
  preferred.add(entry);
  const stopListening = listenToReader();
  return () => {
    if (!preferred.delete(entry)) return;
    stopListening();
    endHoldOnceLeft();
  };
}

/** `preferPlace` for a component, from when it comes into the page until it leaves. */
export function usePreferredPlace(place: PreferredPlace): void {
  let stop: (() => void) | undefined;
  onMounted(() => (stop = preferPlace(place)));
  onUnmounted(() => stop?.());
}

/**
 * Whether the reader is at `region`: the pointer was over it at its last act and is over it now (its box as it is now:
 * a scroll moves it from under the pointer; a region that a change brought under a pointer left elsewhere is not read),
 * unless the focus moved since that act; else the focus is in it. The box is read only after the checks that need no
 * layout, as this runs at every change of the results' store.
 */
function readerAt(region: Element): boolean {
  const focus = document.activeElement;
  if (act?.x !== undefined && act.y !== undefined && act.focus === focus) return wentTo(region, act.x, act.y, act.over);
  return focus !== null && region.contains(focus);
}
/** Whether the pointer, last moved to the point over `over`, went to `region`, and the point is in its box now. */
function wentTo(region: Element, x: number, y: number, over: Element | null | undefined): boolean {
  // What the pointer was over may have left the page since (a row drawn again): then the box alone decides.
  if (over?.isConnected === true && !region.contains(over)) return false;
  return isIn(region, x, y);
}
/** Whether the point is in the box of `region` as it is now. */
function isIn(region: Element, x: number, y: number): boolean {
  const box = region.getBoundingClientRect();
  return x >= box.left && x < box.right && y >= box.top && y < box.bottom;
}

/**
 * What keeps the reader's place: the first preferred anchor that is in the page and on the screen, at whose region the
 * reader is; else the control that the reader's last act, a key, was pressed on, while it still has the focus (no Tab
 * since: the focus did not move), is on the screen, and the page is where the key left it (a key acts at the focus; a
 * pointer's act or the wheel, at the pointer; a key that scrolled the page, an arrow or Page Down, is the reader reading
 * on, as with the wheel, and the place read is the caller's). Its top is measured again after the change wherever it went
 * (a change may push it off the screen). After a jump of the page's own (jumpTo) it is none of these until the reader acts
 * or the focus moves.
 */
export function readerAnchor(): Element | undefined {
  if (act?.jumped === true && act.focus === document.activeElement) return undefined;
  const preferredAnchor = placeAnchor();
  if (preferredAnchor !== undefined) return preferredAnchor;
  const focus = document.activeElement;
  if (act === undefined || act.x !== undefined || act.focus !== focus || focus === null || focus === document.body) return undefined;
  if (keyScrolled()) return undefined;
  return focus.isConnected && onScreen(focus) ? focus : undefined;
}
/** The first preferred anchor on the screen at whose region the reader is. */
const placeAnchor = (): Element | undefined => anchorAt(readerAt);
/** The first preferred anchor on the screen over whose region the pointer rests now, whatever the last act was. */
function restingAnchor(): Element | undefined {
  if (pointer?.rests !== true) return undefined;
  const { x, y } = pointer;
  return anchorAt((region) => isIn(region, x, y));
}
/**
 * What keeps the place that the pointer rests over, where nothing else on the screen has the reader: the focus is on
 * nothing there, and the reader moved the pointer to that place. Not where the page brought it under the pointer, by its
 * own jump, by a key's scroll or by a change: after a jump to an alignment, or Page Down, the reader reads what came into
 * the window (2026-12-26: after "Show alignment" and a Tab, the Dot Plot under the pointer kept its place as the
 * alignment's text came, and the alignment went 516 px up, out of the window).
 */
function restingPlace(): Element | undefined {
  if (pointer?.rests !== true || brought || keyScrolled()) return undefined;
  const focus = document.activeElement;
  if (focus !== null && focus !== document.body && onScreen(focus)) return undefined;
  const { x, y, over } = pointer;
  return anchorAt((region) => wentTo(region, x, y, over));
}
/** The first preferred anchor in the page and on the screen for whose region `at` holds. */
function anchorAt(at: (region: Element) => boolean): Element | undefined {
  for (const { place } of preferred) {
    const anchor = place.anchor();
    if (anchor?.isConnected !== true) continue;
    const region = place.region();
    if (region === undefined || !at(region)) continue;
    if (onScreen(anchor)) return anchor;
  }
  return undefined;
}
/** Whether some of `element` is in the window. */
function onScreen(element: Element): boolean {
  const box = element.getBoundingClientRect();
  return box.top < window.innerHeight && box.bottom > 0;
}

// --- the text above the places ----------------------------------------------------------------------

/**
 * The text above the places that may become shorter (the notice of the results), and the height that it is held at. A
 * page scrolled by less than what goes cannot keep the place: at its top, the plot went a line up from under the pointer
 * as the notice lost its Cancel. So the text keeps the height it had while the reader is at a place below it, or the
 * pointer rests over one: a key, or a move of the focus, takes the reader elsewhere (readerAnchor), but a click without a
 * move still goes where the pointer is.
 */
let above: (() => HTMLElement | undefined) | undefined;
let held: { element: HTMLElement; width: number } | undefined;
const isBelow = (anchor: Element | undefined, element: Element): boolean => (topOf(anchor) ?? -Infinity) > topOf(element)!;
/** Whether the pointer rests over a place below `element` now. */
const restsBelow = (element: Element): boolean => isBelow(restingAnchor(), element);
/**
 * Before a change: the text does not become shorter than it is now, while the reader is at `anchor` below it, or the
 * pointer rests over a place below it.
 */
function holdAbove(anchor: Element | undefined): void {
  const element = above?.();
  if (element === undefined) return;
  const readerBelow = anchor !== undefined && isBelow(anchor, element) && placeAnchor() === anchor;
  if (!readerBelow && !restsBelow(element)) return;
  element.style.minHeight = `${element.getBoundingClientRect().height}px`;
  held = { element, width: window.innerWidth };
}
/** The text takes the height of its words again; what is below it stays where it is, as far as the page scrolls. */
function endHold(): void {
  if (held === undefined) return;
  const { element } = held;
  held = undefined;
  const bottom = () => element.getBoundingClientRect().bottom;
  const before = bottom();
  element.style.minHeight = '';
  // A keeping that waits measures its place after this.
  if (waiting === undefined && element.isConnected) scrollKeeping(bottom(), before);
}
/**
 * Ends the hold once neither the pointer nor the focus is at a place below the text, whichever was used last. It is
 * looked at whenever that may have come: at the reader's acts, a move of the focus, a scroll, a place that leaves the
 * page. Not while a press keeps its control in its place: then as that press ends, with or without its click (a tap moves
 * no pointer after it); nor while a keeping waits, as what it keeps is not back under the pointer yet: then as it has
 * scrolled the page.
 */
function endHoldOnceLeft(): void {
  if (held === undefined || waiting !== undefined || pressHeld()) return;
  const { element } = held;
  const focused = [...preferred].some(({ place }) => isBelow(place.anchor(), element) && place.region()?.contains(document.activeElement));
  if (!focused && !isBelow(placeAnchor(), element) && !restsBelow(element)) endHold();
}
/**
 * Holds the height of `element`, a text above the places, while the pointer or the focus is at one of them, from now
 * until the returned stop: until the pointer and the focus left them, or the window has another width.
 */
export function holdHeight(element: () => HTMLElement | undefined): () => void {
  const onResize = () => held !== undefined && held.width !== window.innerWidth && endHold();
  above = element;
  window.addEventListener('resize', onResize);
  const stopPressEnd = onPressEnd(endHoldOnceLeft);
  return () => {
    stopPressEnd();
    window.removeEventListener('resize', onResize);
    endHold();
    if (above === element) above = undefined;
  };
}
/** `holdHeight` for a component, from when it comes into the page until it leaves; another `of` (what the text is of) ends the hold. */
export function useHeldHeight(element: () => HTMLElement | undefined, of: () => unknown): void {
  let stop: (() => void) | undefined;
  onMounted(() => (stop = holdHeight(element)));
  onUnmounted(() => stop?.());
  watch(of, endHold);
}

/** Scrolls the page so that what is at `from` in the window is drawn at `to` (scrollToDraw). */
function scrollKeeping(from: number, to: number, how: DrawScroll = {}): boolean {
  const page = scrollingElement();
  const scrolled = page.scrollTop;
  const reached = scrollToDraw(window, page, from, to, how);
  // The page's own scroll is not the reader's: a key's act stays where it was pressed, as the page left it.
  if (act?.scroll === scrolled) act.scroll = page.scrollTop;
  return reached;
}

/** The keeping that waits for the page's update: one at a time, as two would scroll the page twice for one change. */
let keeping: Promise<void> | undefined;
/** What the keeping that waits keeps: the anchor and its place (as `last`), its top before the change, and where it goes. */
let waiting: { anchor: Element | undefined; place: Place; before: number; aim: number } | undefined;
/**
 * What the last keeping kept: the reader's anchor (nothing: the caller's place), the place that measures it, where it
 * kept it in the window (`aim`), where it left it, and the page's scroll then; nothing where the page's top or end
 * stopped it (scrollToDraw).
 */
let last: { anchor: Element | undefined; place: Place; aim: number; left: number; scroll: number } | undefined;

/**
 * The caller's place that the last keeping kept, while nothing moved it since: the page is where that keeping left it,
 * and so is the place (no scroll, no change kept by no keeping); else nothing (no keeping, the reader's place kept, the
 * page's top or end stopped it). The reader did not move: what they read is where they read it, though the change
 * brought something else onto the screen beside it (the Ranges that "Show earlier matches" brings start on the screen
 * above the Range being read; 2026-12-24: a keeping of each of their sections read kept the first of them, and the Range
 * being read went 942 px down, out of the view). A change that keeps no place leaves it the place kept.
 */
export function placeKept(): Place | undefined {
  if (last === undefined || last.anchor !== undefined) return undefined;
  if (last.scroll !== scrollingElement().scrollTop || last.place() !== last.left) return undefined;
  return last.place;
}

/**
 * Applies `change` and keeps the reader's place (readerAnchor), else what `place` measures, else the place that the
 * reader left the pointer over (restingPlace), where it was: once Vue has
 * updated the page, the page scrolls by as much as it moved, to where it is drawn where it was (scrollToDraw). Where it
 * was is where the last keeping kept the same place, while it is where that keeping left it (nothing moved it since: no
 * scroll, no change kept by no keeping) and less than a step (scrollUnit) from there: so a fraction of a px that a
 * keeping left in the layout does not add up with the next (the Dot Plot went down 0.5, then 0.75 px, as a subject chosen
 * in it brought its heading and its alignment: WebKit, dev run 48221752632, 2026-12-09), nor does a device px that no
 * scroll could keep (WebKit at DPR 2 draws a Range block half a px off at some changes: measured afresh, it went 9 px off
 * in 300 changes; review r2 of #2013, M3). Else it is measured afresh, and so is it where that keeping did not take the
 * page to the scroll it chose (the page's top or end stopped it short): a place that the page could not keep stays where
 * the page left it, by less than a step too (aimed back at its old row, it went 1 px down at the next change: review r3
 * of #2013, L5). `place` is measured only when there is no reader's place.
 * Nothing to measure (none of the three gives a place), the page stays. A change made while another keeping waits for the
 * same update is kept by that one. While a press keeps the pressed control in its place (press-hold.ts: from the press until
 * its click, while the pointer is on it), that keeps the page instead: a scroll here would move the control from under
 * the pointer again, and its click would be lost (line WQA's D27, 2026-11-27).
 */
export function keepInPlace(place: Place, change: () => void): Promise<void> {
  if (keeping !== undefined) {
    change();
    return keeping;
  }
  const reader = readerAnchor();
  const given = reader === undefined ? place() : undefined;
  const anchor = reader ?? (given === undefined ? restingPlace() : undefined);
  const kept: Place = anchor === undefined ? place : () => topOf(anchor);
  const before = given ?? topOf(anchor);
  holdAbove(anchor);
  change();
  if (before === undefined) return Promise.resolve();
  const page = scrollingElement();
  const prior = last;
  last = undefined;
  const aim =
    prior !== undefined &&
    prior.anchor === anchor &&
    prior.left === before &&
    prior.scroll === page.scrollTop &&
    Math.abs(prior.left - prior.aim) < scrollUnit(window)
      ? prior.aim
      : before;
  const mine = (waiting = { anchor, place: kept, before, aim });
  /** Once Vue has updated the page. */
  const scroll = (): void => {
    // As they are now: a jump since took their place (jumpTo).
    const { anchor, place: kept, before, aim } = mine;
    const after = kept();
    if (after === undefined || pressHeld()) return;
    // Nothing moved (a change of nothing above it): the page stays where the last keeping left it.
    const reached = after === before || scrollKeeping(after, aim, { canvas: anchor?.localName === 'canvas', was: before });
    const left = kept();
    if (left !== undefined && reached) last = { anchor, place: kept, aim, left, scroll: page.scrollTop };
  };
  const keep = (async () => {
    await nextTick();
    keeping = waiting = undefined;
    scroll();
    endHoldOnceLeft();
  })();
  keeping = keep;
  return keep;
}

/**
 * The page's own jump: brings `element` to the window's top ("Show alignment", a bar of the Graphic Summary, a row of the
 * HSPs: the HSP's Range). It wins over a keeping that waits for the page's update, which keeps `element` where the jump
 * brought it instead of the place the reader left: the page went to the Range and straight back to the plot, where the
 * HSP's alignment had been read before (its state came between the click and the jump; 2026-12-26).
 */
export function jumpTo(element: Element): void {
  if (listenings > 0) {
    act = { focus: document.activeElement, jumped: true };
    brought = true;
  }
  element.scrollIntoView({ block: 'start' });
  const top = topOf(element);
  if (waiting !== undefined && top !== undefined) Object.assign(waiting, { anchor: undefined, place: () => topOf(element), before: top, aim: top });
}

/** The top of `element` in the window, while it is in the page. */
export function topOf(element: Element | undefined): number | undefined {
  return element?.isConnected === true ? element.getBoundingClientRect().top : undefined;
}
