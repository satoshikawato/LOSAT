// A text box that scrolls is a Tab stop, so that the keyboard alone can read its text further
// (WA2-AX-08). Chromium and Firefox let the focus reach a scrolling box of their own accord;
// WebKit does not. While its text is larger than the box (it scrolls down or sideways), the box
// has tabindex 0 and is a region named by the directive's value, as "outfmt 0 output"; a box that
// does not scroll is not a stop. How far a box scrolls follows its size and the size of what it
// holds, so one observer (for every box) looks at both: the box, and the elements in it (the blocks
// of lines of OutputText, which take the width of their longest line only when the browser lays
// them out near the view, without a change of the box's size). A change of either size, and the
// start of the observation, has the box looked at. The box is also looked at after the component
// that shows it is updated (its text may have changed): the box and its new elements are observed
// anew, so that the observer looks at them after the next layout. Reading the size in the update
// itself would make the browser lay out the whole page there, in the middle of the update, and
// again for the frame.
import type { Directive } from 'vue';

const names = new WeakMap<HTMLElement, string>();
/** The elements in each box that the observer looks at. */
const held = new WeakMap<HTMLElement, Set<Element>>();

function mark(element: HTMLElement): void {
  const scrolls = element.scrollHeight > element.clientHeight + 1 || element.scrollWidth > element.clientWidth + 1;
  const name = names.get(element) ?? '';
  if (scrolls) {
    if (element.getAttribute('tabindex') !== '0') element.setAttribute('tabindex', '0');
    if (element.getAttribute('role') !== 'region') element.setAttribute('role', 'region');
    if (element.getAttribute('aria-label') !== name) element.setAttribute('aria-label', name);
  } else {
    element.removeAttribute('tabindex');
    element.removeAttribute('role');
    element.removeAttribute('aria-label');
  }
}

/** The box of an observed element: the element itself, or the box that holds it. */
function boxOf(target: Element): HTMLElement | undefined {
  if (held.has(target as HTMLElement)) return target as HTMLElement;
  const parent = target.parentElement;
  return parent !== null && held.get(parent)?.has(target) ? parent : undefined;
}

let observer: ResizeObserver | undefined;
const boxes = () =>
  (observer ??= new ResizeObserver((entries) => {
    // A box once, however many of its elements changed size.
    const looked = new Set<HTMLElement>();
    for (const entry of entries) {
      const box = boxOf(entry.target);
      if (box !== undefined) looked.add(box);
    }
    looked.forEach(mark);
  }));

/** Observes the elements that `box` holds now, and no longer those it held before. */
function holdElements(box: HTMLElement): void {
  const observer = boxes();
  const before = held.get(box) ?? new Set<Element>();
  const now = new Set<Element>(box.children);
  for (const element of before) if (!now.has(element)) observer.unobserve(element);
  for (const element of now) if (!before.has(element)) observer.observe(element);
  held.set(box, now);
}

export const vScrollFocus: Directive<HTMLElement, string> = {
  mounted(element, binding) {
    names.set(element, binding.value);
    holdElements(element);
    boxes().observe(element);
  },
  updated(element, binding, vnode, prevVnode) {
    const renamed = names.get(element) !== binding.value;
    names.set(element, binding.value);
    // A box that shows the same text under the same name is as it was: a change of its size is the
    // observer's. (A box whose text is drawn by elements is looked at again in every update.)
    if (!renamed && typeof vnode.children === 'string' && vnode.children === prevVnode.children) return;
    holdElements(element);
    const observer = boxes();
    observer.unobserve(element);
    observer.observe(element);
  },
  unmounted(element) {
    const observer = boxes();
    held.get(element)?.forEach((child) => observer.unobserve(child));
    held.delete(element);
    observer.unobserve(element);
  },
};
