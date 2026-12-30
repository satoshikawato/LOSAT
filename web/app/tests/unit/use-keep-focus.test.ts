// The focus on a button that leaves in its component's update (ui/useKeepFocus.ts): the component puts it where the page
// goes on when it fell to the page's body, and only then; a focus elsewhere is left alone. `holdFocus` gives it to an
// element that can take it only while it holds it.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { defineComponent, getCurrentInstance, nextTick, onBeforeUpdate, shallowRef } from 'vue';
import { holdFocus, useKeepFocus } from '../../src/ui/useKeepFocus';
import { runSetup } from './support/component-setup';

const body = { name: 'body' };
const page = { activeElement: body as unknown, body };
beforeEach(() => {
  page.activeElement = body;
  vi.stubGlobal('document', page);
});
afterEach(() => vi.unstubAllGlobals());

/** An element of the component that holds `inside`. */
const element = (...inside: unknown[]) => ({ contains: (node: unknown) => inside.includes(node) });
/** A control, which an update can make disabled (`:disabled`). */
const control = (name: string) => {
  const self = { name, disabled: false, matches: (selector: string) => selector === ':disabled' && self.disabled };
  return self;
};
const button = control('Cancel');
const other = control('Download');
const elsewhere = control('a control of another component');
beforeEach(() => {
  for (const each of [button, other, elsewhere]) each.disabled = false;
});

/**
 * A component that keeps its focus with `keep` (which calls useKeepFocus). `update(after, patch)` updates it: the focus
 * is where the test put it as the update starts, and `after` (a stand-in of the page's body, or of what the update did
 * not remove) as it ends, as when the update removed the focused button; `patch` is what else the update does to the
 * page (makes a control disabled).
 */
function component(keep: () => void) {
  const Kept = defineComponent({
    setup: () => {
      keep();
      let after: unknown;
      let patching: (() => void) | undefined;
      // Registered after useKeepFocus's: it runs after the composable has seen where the focus was.
      onBeforeUpdate(() => {
        if (after !== undefined) page.activeElement = after;
        patching?.();
      });
      const instance = getCurrentInstance();
      return {
        update: async (to: unknown, patch?: () => void) => {
          after = to;
          patching = patch;
          instance?.proxy?.$forceUpdate();
          await nextTick();
        },
      };
    },
  });
  const { state, stop } = runSetup<{ update: (after: unknown, patch?: () => void) => Promise<void> }>(Kept, () => ({}));
  return { update: state.update, stop };
}

describe('useKeepFocus', () => {
  it('calls `lost` when the focus was in the component as an update started and is on the body or nowhere after it', async () => {
    const lost = vi.fn();
    const { update } = component(() => useKeepFocus(shallowRef(element(button, other) as unknown as HTMLElement), lost));
    page.activeElement = button;
    await update(body);
    expect(lost).toHaveBeenCalledTimes(1);
    page.activeElement = other;
    await update(null);
    expect(lost).toHaveBeenCalledTimes(2);
    // The body stays the body through the next update: nothing was in the component as it started.
    await update(body);
    expect(lost).toHaveBeenCalledTimes(2);
  });

  it('calls `lost` when the update made the control that had the focus disabled: the browser takes it to the body after the update', async () => {
    const lost = vi.fn();
    const { update } = component(() => useKeepFocus(shallowRef(element(button, other) as unknown as HTMLElement), lost));
    page.activeElement = button;
    await update(button, () => (button.disabled = true));
    expect(lost).toHaveBeenCalledTimes(1);
    // Made disabled and pressable again in the same update: the focus stays on it.
    button.disabled = false;
    page.activeElement = other;
    await update(other, () => {
      other.disabled = true;
      other.disabled = false;
    });
    // A control made disabled while the focus was in another component.
    page.activeElement = elsewhere;
    await update(elsewhere, () => (elsewhere.disabled = true));
    expect(lost).toHaveBeenCalledTimes(1);
  });

  it('leaves a focus that was elsewhere, or that stayed on a control, alone', async () => {
    const lost = vi.fn();
    const { update } = component(() => useKeepFocus(shallowRef(element(button, other) as unknown as HTMLElement), lost));
    page.activeElement = elsewhere;
    await update(body);
    page.activeElement = button;
    await update(other);
    page.activeElement = button;
    await update(elsewhere);
    expect(lost).not.toHaveBeenCalled();
  });

  it('gives `lost` where the focus was as the update started, when the component says it', async () => {
    const lost = vi.fn();
    const where = (focus: Element) => (focus === (button as unknown) ? 'made' : focus === (other as unknown) ? 'other' : undefined);
    const { update } = component(() => useKeepFocus(where, lost));
    page.activeElement = button;
    await update(body);
    page.activeElement = other;
    await update(body);
    page.activeElement = elsewhere;
    await update(body);
    expect(lost.mock.calls).toEqual([['made'], ['other']]);
  });

  it('calls `lost` as the component leaves the page with the focus in it, when asked', async () => {
    const asked = vi.fn();
    const notAsked = vi.fn();
    const within = shallowRef(element(button) as unknown as HTMLElement);
    const withUnmount = component(() => useKeepFocus(within, asked, { unmount: true }));
    const without = component(() => useKeepFocus(within, notAsked));
    page.activeElement = button;
    without.stop();
    withUnmount.stop();
    expect(asked).toHaveBeenCalledTimes(1);
    expect(notAsked).not.toHaveBeenCalled();
    const outside = component(() => useKeepFocus(within, asked, { unmount: true }));
    page.activeElement = elsewhere;
    outside.stop();
    expect(asked).toHaveBeenCalledTimes(1);
  });
});

/**
 * An element with attributes and event listeners (`listeners`: their number); `focus` makes it the page's focus unless
 * `focusable` is false and it has no tabindex.
 */
function holder(focusable = true, tabindex?: string) {
  const attributes = new Map<string, string>(tabindex === undefined ? [] : [['tabindex', tabindex]]);
  const listening = new Set<string>();
  const listeners = new Map<string, () => void>();
  const self = {
    hasAttribute: (name: string) => attributes.has(name),
    getAttribute: (name: string) => attributes.get(name) ?? null,
    setAttribute: (name: string, value: string) => attributes.set(name, value),
    removeAttribute: (name: string) => attributes.delete(name),
    addEventListener: (type: string, listener: () => void) => {
      listening.add(type);
      listeners.set(type, listener);
    },
    removeEventListener: (type: string, listener: () => void) => {
      if (listeners.get(type) === listener) listeners.delete(type);
    },
    focus: vi.fn(() => {
      if (focusable || attributes.has('tabindex')) page.activeElement = self;
    }),
    /** The focus leaves it: to `to`, or, with the window, nowhere in the page (it stays the page's focus). */
    blur: (to: unknown) => {
      page.activeElement = to;
      listeners.get('blur')?.();
    },
    /** A mouse button or a finger pressed on it. */
    press: () => listeners.get('pointerdown')?.(),
    get listeners() {
      return listeners.size;
    },
    listening,
  };
  return self;
}
const asElement = (fake: ReturnType<typeof holder>) => fake as unknown as HTMLElement;

describe('holdFocus', () => {
  it('lets the element take the focus while it holds it, without scrolling, marked as held, and makes it text again when the focus moves on', () => {
    const made = holder(false);
    holdFocus(asElement(made));
    expect(made.getAttribute('tabindex')).toBe('-1');
    expect(made.focus).toHaveBeenCalledWith({ preventScroll: true });
    expect(page.activeElement).toBe(made);
    // The mark by which its keyboard ring gets room from its letters (styles.css), only while it holds the focus.
    expect(made.getAttribute('data-held-focus')).toBe('');
    made.blur(other);
    expect(made.hasAttribute('tabindex')).toBe(false);
    expect(made.hasAttribute('data-held-focus')).toBe(false);
    expect(made.listeners).toBe(0);
  });

  it('makes it text again as a press in it comes, before the press gives the focus', () => {
    const made = holder(false);
    holdFocus(asElement(made));
    expect(made.listening).toEqual(new Set(['blur', 'pointerdown']));
    made.press();
    expect(made.hasAttribute('tabindex')).toBe(false);
    expect(made.hasAttribute('data-held-focus')).toBe(false);
    expect(made.listeners).toBe(0);
  });

  it('keeps it while the window has lost the focus: the element has it again on return', () => {
    const made = holder(false);
    holdFocus(asElement(made));
    made.blur(made);
    expect(made.getAttribute('tabindex')).toBe('-1');
    expect(made.hasAttribute('data-held-focus')).toBe(true);
    made.blur(body);
    expect(made.hasAttribute('tabindex')).toBe(false);
    expect(made.hasAttribute('data-held-focus')).toBe(false);
  });

  it('leaves no tabindex when the element could not take the focus', () => {
    const hidden = holder(false);
    hidden.focus.mockImplementation(() => {});
    holdFocus(asElement(hidden));
    expect(hidden.hasAttribute('tabindex')).toBe(false);
    expect(hidden.hasAttribute('data-held-focus')).toBe(false);
    expect(hidden.listeners).toBe(0);
  });

  it('leaves a tabindex that another owner gave the element while it held the focus (a text box that scrolls: tabindex 0)', () => {
    const box = holder(false);
    holdFocus(asElement(box));
    expect(box.getAttribute('tabindex')).toBe('-1');
    // scroll-focus finds that the box scrolls, after the next layout: it is a Tab stop of its own.
    box.setAttribute('tabindex', '0');
    box.blur(other);
    expect(box.getAttribute('tabindex')).toBe('0');
    expect(box.hasAttribute('data-held-focus')).toBe(false);
    expect(box.listeners).toBe(0);
    // The same when a press, not the focus moving on, ends the hold.
    const pressed = holder(false);
    holdFocus(asElement(pressed));
    pressed.setAttribute('tabindex', '0');
    pressed.press();
    expect(pressed.getAttribute('tabindex')).toBe('0');
    expect(pressed.hasAttribute('data-held-focus')).toBe(false);
    expect(pressed.listeners).toBe(0);
  });

  it("leaves an element's own tabindex as it is, and its own ring", () => {
    const region = holder(true, '0');
    holdFocus(asElement(region));
    expect(page.activeElement).toBe(region);
    expect(region.hasAttribute('data-held-focus')).toBe(false);
    region.blur(other);
    expect(region.getAttribute('tabindex')).toBe('0');
    expect(region.listeners).toBe(0);
  });
});
