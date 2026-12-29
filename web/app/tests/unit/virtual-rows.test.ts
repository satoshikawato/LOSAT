// The keys of the lists that draw only the rows in view (ui/VirtualRows.vue), on a row and on the controls in it that
// move with the same keys (`data-row-control`: the check boxes of the Descriptions and of the candidates, the candidates'
// buttons). The rows and the box that scrolls them are made here; a row is there when the component draws its position.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { nextTick } from 'vue';
import VirtualRows from '../../src/ui/VirtualRows.vue';
import { runSetup } from './support/component-setup';

interface State {
  viewport: unknown;
  readonly positions: readonly number[];
  readonly activePosition: number | undefined;
  onFocusin(event: unknown): void;
  onKeydown(event: unknown): void;
  focusRow(position: number, control?: string): Promise<void>;
}

/** What has the focus: a row ("3"), or a control of one ("3 mark"). */
let focus: string | undefined;
let state: State;

class RowPart {
  readonly dataset: Record<string, string> = {};
  readonly parts = new Map<string, RowPart>();
  readonly click = vi.fn();
  readonly scrollIntoView = vi.fn();
  constructor(
    readonly name: string,
    readonly position: number,
  ) {}
  closest() {
    return { dataset: { position: String(this.position) } };
  }
  querySelector(selector: string) {
    return this.parts.get(/^\[data-row-control="(.+)"\]$/.exec(selector)![1]!) ?? null;
  }
  focus() {
    focus = this.name;
    state.onFocusin({ target: this });
  }
}
class ButtonPart extends RowPart {}

let resized = () => {};
beforeEach(() => {
  focus = undefined;
  vi.stubGlobal('Element', RowPart);
  vi.stubGlobal('HTMLElement', RowPart);
  vi.stubGlobal('HTMLButtonElement', ButtonPart);
  vi.stubGlobal('document', { activeElement: null });
  vi.stubGlobal('getComputedStyle', () => ({ borderLeftWidth: '0', borderRightWidth: '0' }));
  vi.stubGlobal(
    'ResizeObserver',
    class {
      constructor(callback: () => void) {
        resized = callback;
      }
      observe() {}
      disconnect() {}
    },
  );
});
let stop = () => {};
afterEach(() => {
  stop();
  vi.unstubAllGlobals();
});

interface Drawn {
  readonly count: number;
  readonly maxRows?: number;
  /** The names of a row's controls that move with the keys. */
  readonly controls?: (position: number) => readonly string[];
  /** The rows are buttons (the lists of queries and records). */
  readonly buttons?: boolean;
}

/** A list of rows of 20 px, shown. */
function listOf({ count, maxRows = 10, controls = () => ['mark'], buttons = false }: Drawn) {
  const rows = new Map<number, RowPart>();
  const row = (position: number): RowPart => {
    let made = rows.get(position);
    if (made === undefined) {
      made = new (buttons ? ButtonPart : RowPart)(String(position), position);
      for (const name of controls(position)) {
        const control = new RowPart(`${position} ${name}`, position);
        control.dataset['rowControl'] = name;
        made.parts.set(name, control);
      }
      rows.set(position, made);
    }
    return made;
  };
  const box = {
    scrollTop: 0,
    clientHeight: maxRows * 20,
    offsetWidth: 0,
    clientWidth: 0,
    contains: () => true,
    querySelector: (selector: string) => {
      const position = Number(/\[data-position="(\d+)"\]$/.exec(selector)![1]);
      return state.positions.includes(position) ? { firstElementChild: row(position) } : null;
    },
  };
  const mounted = runSetup<State>(VirtualRows, () => ({ count, rowPx: 20, maxRows, kind: 'grid', testid: 'rows' }));
  stop = mounted.stop;
  state = mounted.state;
  state.viewport = box;
  resized();
  return { row, box, control: (position: number, name = 'mark') => row(position).parts.get(name)! };
}
/** Presses a key on a part of a row; false when the page keeps the key (nothing was prevented). */
async function press(target: RowPart, key: string, modifiers: Record<string, boolean> = {}): Promise<boolean> {
  const event = { target, key, altKey: false, ctrlKey: false, metaKey: false, shiftKey: false, ...modifiers, preventDefault: vi.fn() };
  state.onKeydown(event);
  await nextTick();
  await nextTick();
  return event.preventDefault.mock.calls.length > 0;
}

describe('the keys of a list of rows', () => {
  it('move from a row to a row, and from a control to the same control of the other row', async () => {
    const { row, control } = listOf({ count: 5, controls: () => ['mark', 'up'] });
    expect(await press(row(0), 'ArrowDown')).toBe(true);
    expect(focus).toBe('1');
    expect(await press(control(1), 'ArrowDown')).toBe(true);
    expect(focus).toBe('2 mark');
    await press(control(2, 'up'), 'End');
    expect(focus).toBe('4 up');
    // Tab leaves the list from the row last focused, and comes back to it.
    expect(state.activePosition).toBe(4);
    await press(control(4, 'up'), 'ArrowUp');
    expect(focus).toBe('3 up');
    await press(control(3), 'Home');
    expect(focus).toBe('0 mark');
  });

  it('stop at the first and the last row, where the page does not scroll instead', async () => {
    const { control } = listOf({ count: 3 });
    expect(await press(control(0), 'ArrowUp')).toBe(true);
    expect(focus).toBe('0 mark');
    expect(await press(control(2), 'PageDown')).toBe(true);
    expect(focus).toBe('2 mark');
  });

  it('draw a row that was not in view, and scroll the list to it', async () => {
    const { control, box, row } = listOf({ count: 1000 });
    expect(state.positions).not.toContain(999);
    await press(control(0), 'End');
    expect(focus).toBe('999 mark');
    expect(box.scrollTop).toBe(1000 * 20 - 10 * 20);
    // Never the table sideways, to a control at its right end.
    expect(row(999).scrollIntoView).toHaveBeenCalledWith({ block: 'nearest', inline: 'nearest' });
    expect(control(999).scrollIntoView).not.toHaveBeenCalled();
  });

  it('go to the row itself where it has no such control', async () => {
    const { control } = listOf({ count: 3, controls: (position) => (position === 1 ? [] : ['mark']) });
    await press(control(0), 'ArrowDown');
    expect(focus).toBe('1');
  });

  it('move by the whole rows in view but one: 9 of 10, 2 of three and a half, 1 of two and a half, and 2 of a list of 3', async () => {
    for (const [count, maxRows, to] of [[100, 10, '9 mark'], [100, 3.5, '2 mark'], [100, 2.5, '1 mark'], [3, 10, '2 mark']] as const) {
      const { control } = listOf({ count, maxRows });
      await press(control(0), 'PageDown');
      expect(focus).toBe(to);
      stop();
    }
  });

  it('Enter and Space click a row; a button and a control click themselves', async () => {
    const plain = listOf({ count: 2 });
    for (const key of ['Enter', ' ']) {
      expect(await press(plain.row(0), key)).toBe(true);
      expect(await press(plain.control(0), key)).toBe(false);
    }
    expect(plain.row(0).click).toHaveBeenCalledTimes(2);
    expect(plain.control(0).click).not.toHaveBeenCalled();
    stop();
    const buttons = listOf({ count: 2, buttons: true });
    expect(await press(buttons.row(0), 'Enter')).toBe(false);
    expect(buttons.row(0).click).not.toHaveBeenCalled();
  });

  it('are left to a part of a row that does not move with them (a note), and to the browser with Alt, Ctrl, Meta or Shift', async () => {
    const { control } = listOf({ count: 3 });
    const note = new RowPart('0 note', 0);
    for (const key of ['ArrowDown', 'Home', 'End', 'Enter', ' ']) expect(await press(note, key), key).toBe(false);
    for (const modifier of ['altKey', 'ctrlKey', 'metaKey', 'shiftKey']) expect(await press(control(0), 'ArrowDown', { [modifier]: true }), modifier).toBe(false);
    expect(await press(control(0), 'a')).toBe(false);
    expect(focus).toBeUndefined();
  });

  it('the list that owns the rows sends the focus with a row that it moved, and on after one that it removed', async () => {
    listOf({ count: 50, controls: () => ['up', 'remove'] });
    await state.focusRow(40, 'up');
    expect(focus).toBe('40 up');
    await state.focusRow(2, 'remove');
    expect(focus).toBe('2 remove');
    await state.focusRow(3);
    expect(focus).toBe('3');
  });
});
