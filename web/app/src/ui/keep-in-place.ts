// What is being read keeps its place in the window as the page changes above it. The Alignments read their Ranges'
// sections as they come into view, and show the selected HSP's in its Range: each makes its block longer or shorter, and
// moved what is below it, the Dot Plot among it, by as much. The browsers' own scroll anchoring is not in WebKit, and is
// left out for the Alignments (styles.css), so the page keeps the place itself, the same in every browser.
//
// One place is kept for every change: the reader's place when the reader is at a part of the page that keeps one (the Dot
// Plot: the pointer over it, or the focus in it, with its canvas on the screen); else the place the change's
// caller gives (the Alignments: the Range being read). So the plot does not move from under the pointer as a Range above
// it is read, nor as a subject chosen in it brings its heading, and a jump to the Alignments (the focus leaves the plot)
// keeps the Range jumped to, not the plot (2026-12-05). A later keeping of what grows above the place by itself (a size
// change, with no change of the store) would keep the same place.

import { nextTick } from 'vue';
import { pressHeld, scrollUnit } from './press-hold';

/** What keeps its place: the top of an element in the window, or its end (`end`). */
export interface Anchor {
  readonly element: Element;
  readonly end?: boolean;
}
/** Finds what keeps its place: asked only when there is no reader's place (it may read the layout). Nothing: the page stays. */
export type Place = () => Anchor | undefined;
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
 * pointer. The pointer tells where the reader is only while the focus is still where it was: a jump moves the focus (to
 * the Range's label) and leaves the pointer where it was.
 */
let act: { x?: number; y?: number; over?: Element | null; focus: Element | null } | undefined;
/** Where the pointer was at its last event, acts or not. */
let pointer: { x: number; y: number } | undefined;
/** The pointer's act at `event`, over what it names (nothing: the region's box alone decides). */
function pointerAct(event: Event, over?: Element | null): void {
  const { clientX, clientY } = event as MouseEvent;
  const focus = document.activeElement;
  pointer = { x: clientX, y: clientY };
  act = over === undefined ? { x: clientX, y: clientY, focus } : { x: clientX, y: clientY, over, focus };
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
    pointer = { x: clientX, y: clientY };
    return;
  }
  if (pointer?.x === clientX && pointer.y === clientY) return;
  onPointer(event);
}
/**
 * The wheel scrolls the page under the pointer: what the pointer was over before that scroll is not what it is over
 * after it, so the act names nothing, and the region's box decides.
 */
function onWheel(event: Event): void {
  pointerAct(event);
}
function onKey(): void {
  act = { focus: document.activeElement };
}
const ACTS = [
  ['pointermove', onPointerMove],
  ['pointerdown', onPointer],
  ['pointerup', onPointer],
  ['wheel', onWheel],
  ['keydown', onKey],
] as const;
const LISTENING = { capture: true, passive: true } as const;
function listen(on: boolean): void {
  for (const [type, listener] of ACTS) {
    if (on) document.addEventListener(type, listener, LISTENING);
    else document.removeEventListener(type, listener, LISTENING);
  }
}

/**
 * Makes `place` the reader's place while the reader is at its region and its anchor is on the screen; the page listens
 * to the pointer and the keys while there is such a place. Returns what ends it.
 */
export function preferPlace(place: PreferredPlace): () => void {
  const entry = { place };
  if (preferred.size === 0) listen(true);
  preferred.add(entry);
  return () => {
    if (!preferred.delete(entry) || preferred.size > 0) return;
    listen(false);
    act = undefined;
    pointer = undefined;
  };
}

/**
 * Whether the reader is at `region`: the pointer was over it at its last act and is over it now (its box as it is now:
 * a scroll moves it from under the pointer; a region that a change brought under a pointer left elsewhere is not read),
 * unless the focus moved since that act; else the focus is in it. The box is read only after the checks that need no
 * layout, as this runs at every change of the results' store.
 */
function readerAt(region: Element): boolean {
  const focus = document.activeElement;
  if (act?.x !== undefined && act.y !== undefined && act.focus === focus) {
    // What the pointer was over may have left the page since (a row drawn again): then its box alone decides.
    if (act.over?.isConnected === true && !region.contains(act.over)) return false;
    const box = region.getBoundingClientRect();
    return act.x >= box.left && act.x < box.right && act.y >= box.top && act.y < box.bottom;
  }
  return focus !== null && region.contains(focus);
}

/**
 * The reader's place: the top of the first preferred anchor that is in the page and on the screen, at whose region the
 * reader is. It is measured again after the change wherever it went (a change may push it off the screen).
 */
export function readerPlace(): Anchor | undefined {
  for (const { place } of preferred) {
    const anchor = place.anchor();
    if (anchor?.isConnected !== true) continue;
    const region = place.region();
    if (region === undefined || !readerAt(region)) continue;
    const box = anchor.getBoundingClientRect();
    if (box.top < window.innerHeight && box.bottom > 0) return { element: anchor };
  }
  return undefined;
}

/** Where `anchor` is in the window, while its element is in the page. */
function measure({ element, end }: Anchor): number | undefined {
  if (end !== true) return topOf(element);
  return element.isConnected ? element.getBoundingClientRect().bottom : undefined;
}

/** The keeping that waits for the page's update: one at a time, as two would scroll the page twice for one change. */
let keeping: Promise<void> | undefined;

/**
 * What the last keeping kept (held weakly: it may leave the page), where it was to be (`aim`), and where the page left it
 * (`left`). Chromium and WebKit scroll the page by whole px only, and lay it out to a 64th of a px: a change above the
 * kept place moves it by a fraction of a px too, and the scroll leaves up to half a px of that (scroll()). The next
 * keeping of the same place, still where this one left it (the reader has not scrolled since), keeps it where it was to
 * be, not where it was left: else each keeping's fraction was added to the last's, and the plot went down 0.5 then
 * 0.75 px, 1.25 px in all, as a subject chosen in it brought its heading and its alignment (WebKit, dev run 48221752632,
 * 2026-12-09).
 */
let last: { element: WeakRef<Element>; end: boolean; aim: number; left: number } | undefined;

/**
 * Scrolls the page so that what is at `from` in the window goes to `to`, or as near as the page scrolls; it stays where
 * it is when that is no more than half a scroll step (scrollUnit: a px, or a device px where that is longer) from `to`,
 * as no scroll would take it closer. Chromium goes to the nearest whole px (the nearest device px at a display scale that
 * is no whole number), Firefox to the scroll asked for, and WebKit to the whole px below it (a scroll to 1378.5 went to
 * 1378): a page more than half a step from the scroll asked for then goes to the nearest whole px. Not where a device px
 * is longer than a px (a zoom of 80 %): there Chromium's nearest device px is as near as the page goes, and the whole px
 * nearest the scroll asked for could take it to a device px further. As press-hold.ts keeps the pressed control
 * (2026-11-27).
 */
function scroll(from: number, to: number): void {
  const half = scrollUnit(window) / 2;
  if (Math.abs(from - to) <= half) return;
  const want = window.scrollY + from - to;
  window.scrollTo({ top: want, behavior: 'instant' });
  const landed = window.scrollY;
  if (Math.abs(landed - want) <= half) return;
  const whole = Math.max(0, Math.round(want));
  if (whole !== landed) window.scrollTo({ top: whole, behavior: 'instant' });
}

/**
 * Applies `change` and keeps the reader's place (readerPlace), else the place `place` finds, where it was: once Vue has
 * updated the page, the page scrolls by as much as it moved (scroll()). `place` is asked only when there is no reader's
 * place. No place (`place` gives nothing, or what it gives is not in the page before or after), the page stays. A
 * change made while another keeping waits for the same update is kept by that one. While a press keeps the pressed
 * control in its place (press-hold.ts: from the press until its click, while the pointer is on it), that keeps the page
 * instead: a scroll here would move the control from under the pointer again, and its click would be lost (line WQA's
 * D27, 2026-11-27).
 */
export function keepInPlace(place: Place, change: () => void): Promise<void> {
  if (keeping !== undefined) {
    change();
    return keeping;
  }
  const anchor = readerPlace() ?? place();
  const before = anchor === undefined ? undefined : measure(anchor);
  change();
  if (anchor === undefined || before === undefined) return Promise.resolve();
  const end = anchor.end === true;
  const kept = last;
  const again = kept !== undefined && kept.element.deref() === anchor.element && kept.end === end && kept.left === before;
  const aim = again ? kept.aim : before;
  const keep = (async () => {
    await nextTick();
    keeping = undefined;
    last = undefined;
    const after = measure(anchor);
    if (after === undefined || pressHeld()) return;
    scroll(after, aim);
    const left = measure(anchor);
    if (left !== undefined) last = { element: new WeakRef(anchor.element), end, aim, left };
  })();
  keeping = keep;
  return keep;
}

/** The top of `element` in the window, while it is in the page. */
export function topOf(element: Element | undefined): number | undefined {
  return element?.isConnected === true ? element.getBoundingClientRect().top : undefined;
}
