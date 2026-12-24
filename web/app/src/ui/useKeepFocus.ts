// The focus on a button that leaves in its component's own update (WA2-AX-04): a Cancel that goes as its job ends, a
// button that another comes in place of. The focus was in the component as the update started and is on the page's body
// (or nowhere) after it: the button took it away, and the component's `lost` puts it where the page goes on (a button,
// the parent's `focus-lost`, or `holdFocus` on what stays). A handler that changes the page itself waits for nextTick
// instead (AppView's dismissResume, MakeDatabase's make, SourceCard's rewrite).
import { onBeforeUnmount, onBeforeUpdate, onUpdated, type Ref } from 'vue';

interface KeepOptions {
  /** `lost` is called also when the component leaves the page with the focus in it (RunStatus, whose run is removed). */
  readonly unmount?: boolean;
}

/**
 * Calls `lost` after an update of the component that dropped the focus from `within` (its element, as a template ref)
 * to the page's body. A component whose focus goes back to one of several places says, as the update starts, where the
 * focus is (`within` as a function of the focused element; undefined: not in the component), and `lost` gets that.
 */
export function useKeepFocus(within: Readonly<Ref<HTMLElement | null | undefined>>, lost: () => void, options?: KeepOptions): void;
export function useKeepFocus<Held>(within: (focus: Element) => Held | undefined, lost: (held: Held) => void, options?: KeepOptions): void;
export function useKeepFocus<Held>(
  within: Readonly<Ref<HTMLElement | null | undefined>> | ((focus: Element) => Held | undefined),
  lost: (held: Held | true) => void,
  { unmount = false }: KeepOptions = {},
): void {
  const held = (): Held | true | undefined => {
    const focus = document.activeElement;
    if (focus === null) return undefined;
    if (typeof within === 'function') return within(focus);
    return within.value?.contains(focus) === true ? true : undefined;
  };
  let was: Held | true | undefined;
  onBeforeUpdate(() => (was = held()));
  onUpdated(() => {
    const before = was;
    was = undefined;
    // The page's body, or no element, is in no component: the focus has left it.
    const focus = document.activeElement;
    if (before !== undefined && (focus === null || focus === document.body)) lost(before);
  });
  if (unmount)
    onBeforeUnmount(() => {
      const now = held();
      if (now !== undefined) lost(now);
    });
}

/**
 * Gives the focus to `element`, which stays as its button leaves and is no control (a notice, the place of a subject's
 * text), without scrolling: Tab goes on from it. It can take the focus (tabindex -1) only while it holds this one, until
 * the focus moves on or a press in it, so a mouse click on its text focuses nothing, as on any text, and Shift+Tab after
 * the click goes to the control before it (Firefox went to the page's body from a clicked element of tabindex -1). While
 * it holds the focus it carries `data-held-focus`, by which the style sheet sets its keyboard ring off its letters and
 * border. An element with a tabindex of its own keeps it, and its own ring; so does one that another owner gives a
 * tabindex while it holds the focus (scroll-focus, as a text box turns out to scroll): only holdFocus's own "-1" goes.
 */
export function holdFocus(element: HTMLElement): void {
  if (element.hasAttribute('tabindex')) {
    element.focus({ preventScroll: true });
    return;
  }
  const release = () => {
    element.removeEventListener('blur', moved);
    element.removeEventListener('pointerdown', release);
    if (element.getAttribute('tabindex') === '-1') element.removeAttribute('tabindex');
    element.removeAttribute('data-held-focus');
  };
  function moved(): void {
    // The window lost the focus (another window or tab): the element still has it, and has it again on return.
    if (document.activeElement !== element) release();
  }
  element.setAttribute('tabindex', '-1');
  element.setAttribute('data-held-focus', '');
  element.addEventListener('blur', moved);
  // A press comes before the focus that it gives: the press, not the element, decides where the focus goes.
  element.addEventListener('pointerdown', release);
  element.focus({ preventScroll: true });
  if (document.activeElement !== element) release();
}
