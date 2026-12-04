// What is being read keeps its place in the window as the page changes above it. The Alignments read their Ranges'
// sections as they come into view, and show the selected HSP's in its Range: each makes its block longer or shorter, and
// moved what is below it, the Dot Plot among it, by as much. The browsers' own scroll anchoring is not in WebKit, and is
// left out for the Alignments (styles.css), so the page keeps the place itself, the same in every browser.

import { nextTick } from 'vue';
import { pressHeld } from './press-hold';

/** The keeping that waits for the page's update: one at a time, as two would scroll the page twice for one change. */
let keeping: Promise<void> | undefined;

/**
 * Applies `change` and keeps what `place` measures (the top or the end of an element, in the window) where it was: once
 * Vue has updated the page, the page scrolls by as much as it moved. Nothing to measure (`place` gives undefined), the
 * page stays. A change made while another keeping waits for the same update is kept by that one. While a press keeps
 * the pressed control in its place (press-hold.ts: from the press until its click, while the pointer is on it), that
 * keeps the page instead: a scroll here would move the control from under the pointer again, and its click would be
 * lost (line WQA's D27, 2026-11-27).
 */
export function keepInPlace(place: () => number | undefined, change: () => void): Promise<void> {
  if (keeping !== undefined) {
    change();
    return keeping;
  }
  const before = place();
  change();
  if (before === undefined) return Promise.resolve();
  const kept = (async () => {
    await nextTick();
    keeping = undefined;
    const after = place();
    if (after === undefined || pressHeld()) return;
    const moved = after - before;
    if (Math.abs(moved) >= 1) window.scrollBy(0, moved);
  })();
  keeping = kept;
  return kept;
}

/** The top of `element` in the window, while it is in the page. */
export function topOf(element: Element | undefined): number | undefined {
  return element?.isConnected === true ? element.getBoundingClientRect().top : undefined;
}
