// The lists that a button opens in the results (ui/useOpenList.ts: "Download" of the Descriptions, of a subject in the
// Alignments, and of the run): Escape closes one and gives the focus back to its button, a press elsewhere closes it and
// keeps the focus where the press put it, and a list that left the page listens no more.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { defineComponent, shallowRef } from 'vue';
import { useOpenList } from '../../src/ui/useOpenList';
import { runSetup } from './support/component-setup';

const listeners = new Map<string, (event: unknown) => void>();
beforeEach(() => {
  listeners.clear();
  vi.stubGlobal('document', {
    addEventListener: (type: string, listener: (event: unknown) => void) => listeners.set(type, listener),
    removeEventListener: (type: string, listener: (event: unknown) => void) => {
      if (listeners.get(type) === listener) listeners.delete(type);
    },
  });
});
afterEach(() => vi.unstubAllGlobals());

/** An element that holds `inside`, and the times it got the focus. */
const element = (...inside: unknown[]) => ({ contains: (node: unknown) => inside.includes(node), focus: vi.fn() });

function openList() {
  const button = element('its button');
  const list = element('an item');
  const List = defineComponent({
    setup: () => ({ open: useOpenList(shallowRef(button as unknown as HTMLElement), shallowRef(list as unknown as HTMLElement)) }),
  });
  const { state, stop } = runSetup<{ open: boolean }>(List, () => ({}));
  return { state, stop, button };
}
/** A key pressed in the page; `handled`: something in the page took it already. */
function key(name: string, handled = false) {
  const event = { key: name, defaultPrevented: handled, preventDefault: vi.fn(() => (event.defaultPrevented = true)) };
  listeners.get('keydown')?.(event);
  return event;
}
const press = (target: string | null) => listeners.get('pointerdown')?.({ target });

describe('useOpenList', () => {
  it('closes with Escape, and the focus goes back to the button', () => {
    const { state, button } = openList();
    expect(state.open).toBe(false);
    state.open = true;
    expect(key('Enter').preventDefault).not.toHaveBeenCalled();
    expect(state.open).toBe(true);
    expect(key('Escape').preventDefault).toHaveBeenCalledTimes(1);
    expect(state.open).toBe(false);
    expect(button.focus).toHaveBeenCalledTimes(1);
  });

  it('leaves Escape to the page while it is closed, and to what took it first', () => {
    const { state, button } = openList();
    expect(key('Escape').preventDefault).not.toHaveBeenCalled();
    state.open = true;
    key('Escape', true);
    expect(state.open).toBe(true);
    expect(button.focus).not.toHaveBeenCalled();
  });

  it('closes with a press outside, which keeps the focus; a press in the list or on its button does not close it', () => {
    const { state, button } = openList();
    state.open = true;
    press('an item');
    expect(state.open).toBe(true);
    // The button's own click closes the list; closed here too, that click would open it again.
    press('its button');
    expect(state.open).toBe(true);
    press('the page');
    expect(state.open).toBe(false);
    expect(button.focus).not.toHaveBeenCalled();
  });

  it('listens no more once its part of the page is gone', () => {
    const { stop } = openList();
    expect([...listeners.keys()].sort()).toEqual(['keydown', 'pointerdown']);
    stop();
    expect(listeners.size).toBe(0);
  });
});
