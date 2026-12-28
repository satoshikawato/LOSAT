// The record list of a source (RecordList.vue): what its filter shows, and that a list without a filter reads only the rows in
// view (item WPUB-DBREAD-TABLE, 2026-12-26: an input may have millions of records).
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { Component } from 'vue';
import { recordIds } from 'losat/domain';
import type { DraftSource } from '../../src/application/draft';
import { duplicateMarks, type DatasetRecord, type RecordTable } from '../../src/domain/dataset';
import RecordList from '../../src/ui/RecordList.vue';
import { runSetup } from './support/component-setup';
import { renderHtml } from './support/ssr';

interface State {
  filter: string;
  scrollTop: number;
  readonly shown: { readonly length: number; readonly indices?: Uint32Array };
  readonly rows: readonly DatasetRecord[];
  setShown(included: boolean): void;
}

function tableOf(ids: readonly string[]): RecordTable {
  const column = (step: number) => Float64Array.from(ids, (_, i) => 10 * i + step);
  return {
    ...recordIds(ids),
    lengths: Float64Array.from(ids, () => 4),
    headerOffsets: column(0),
    sequenceOffsets: column(5),
    endOffsets: column(10),
    kinds: new Uint8Array(ids.length).fill(1),
  };
}

/** The list of a source with this table, and the records that it asked the draft to leave out or include. */
function list(table: RecordTable, duplicates = duplicateMarks(table)) {
  const set: Array<readonly [readonly number[], boolean]> = [];
  const draft = { setIncluded: (_role: string, _key: string, indices: readonly number[], included: boolean) => set.push([indices, included]) };
  const source = { key: 'k', excluded: [], base: { records: table } } as unknown as DraftSource;
  return { ...runSetup<State>(RecordList, () => ({ draft, role: 'query', source, kind: 'nucleotide', duplicates, testid: 't' })), set };
}

describe('RecordList', () => {
  beforeEach(() => {
    vi.stubGlobal('window', { matchMedia: () => ({ matches: false, addEventListener: () => undefined, removeEventListener: () => undefined }) });
  });
  afterEach(() => {
    vi.unstubAllGlobals();
  });

  it('shows the records whose own ID holds the text of the filter in any case, and leaves out those', () => {
    const ids = ['ab', 'cd', 'xABCDx', 'ΟΔΟΣ', '', 'İZMİR', 'Abcd2'];
    const { state, set, stop } = list(tableOf(ids));
    for (const typed of ['abcd', ' ABCD ', 'bc', 'ς', 'Σ', 'İ', 'zz', '  ']) {
      const text = typed.trim().toLowerCase();
      const expected = ids.flatMap((id, i) => (id.toLowerCase().includes(text) ? [i] : []));
      state.filter = typed;
      expect(state.rows.map((row) => [row.index, row.id]), typed).toEqual(expected.map((i) => [i, ids[i]]));
      expect(state.shown.length, typed).toBe(expected.length);
    }
    state.filter = 'abcd';
    state.setShown(false);
    state.filter = '';
    state.setShown(true);
    expect(set).toEqual([[[2, 6], false], [[0, 1, 2, 3, 4, 5, 6], true]]);
    stop();
  });

  it('marks the records that share an ID, by the record and not by its row, also when a filter moves the rows', async () => {
    const table = tableOf(['a1', 'b1', 'a2', 'b1', 'a3', 'a2']);
    const source = { key: 'k', excluded: [], base: { records: table } } as unknown as DraftSource;
    /** The numbers of the records drawn under this filter, with those marked "same ID". */
    const drawn = async (filter: string) => {
      const { setup } = RecordList as unknown as { setup(props: unknown, context: unknown): { filter: { value: string } } };
      const filtered = {
        ...(RecordList as object),
        setup: (props: unknown, context: unknown) => {
          const bindings = setup(props, context);
          bindings.filter.value = filter;
          return bindings;
        },
      } as Component;
      const html = await renderHtml(filtered, { draft: {}, role: 'query', source, kind: 'nucleotide', duplicates: duplicateMarks(table), testid: 't' });
      return html
        .split('class="record-row')
        .slice(1)
        .map((row) => `${/#\d+/.exec(row)![0]}${row.includes('same ID') ? ' same ID' : ''}`);
    };
    expect(await drawn('')).toEqual(['#1', '#2 same ID', '#3 same ID', '#4 same ID', '#5', '#6 same ID']);
    expect(await drawn('a')).toEqual(['#1', '#3 same ID', '#5', '#6 same ID']);
    expect(await drawn('b')).toEqual(['#2 same ID', '#4 same ID']);
  });

  it('reads only the rows in view and keeps no list of the records while no filter is typed', () => {
    const count = 100_000;
    const table = tableOf(Array.from({ length: count }, (_, i) => `r${i}`));
    // Counts the values that are read of every column but the bytes of the IDs, which are read between two `idEnds`.
    let read = 0;
    const counted = <T extends Float64Array | Uint8Array>(column: T): T =>
      new Proxy(column, {
        get: (target, name) => {
          if (typeof name === 'string' && /^\d+$/.test(name)) read++;
          const value: unknown = Reflect.get(target, name, target);
          // A method of the whole column reads all of it.
          if (typeof value === 'function') read += target.length;
          return value;
        },
      });
    const watched: RecordTable = {
      ...table,
      idEnds: counted(table.idEnds),
      lengths: counted(table.lengths),
      headerOffsets: counted(table.headerOffsets),
      sequenceOffsets: counted(table.sequenceOffsets),
      endOffsets: counted(table.endOffsets),
      kinds: counted(table.kinds),
    };
    const { state, stop } = list(watched, new Uint8Array(count));
    expect(state.shown).toEqual({ length: count });
    expect(state.rows.map((row) => row.id)).toEqual(Array.from({ length: 22 }, (_, i) => `r${i}`));
    state.scrollTop = 30 * 50_000;
    expect(state.rows.map((row) => row.index)).toEqual(Array.from({ length: 22 }, (_, i) => 49_994 + i));
    state.scrollTop = 30 * (count - 10);
    expect(state.rows.at(-1)!.id).toBe(`r${count - 1}`);
    expect(read).toBeGreaterThan(0);
    expect(read).toBeLessThan(1000);
    stop();
  });
});
