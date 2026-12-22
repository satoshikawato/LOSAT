// The columns of a results table as wide as their texts (the Descriptions, SubjectTable, and the
// HSPs, HspTable): one measurer for both tables.
import { onMounted, onUnmounted, ref, watch, type Ref, type WatchSource } from 'vue';
import { digitShape, headerPieces, widestTexts } from './column-width';
import { SORT_MARKS } from './sort-mark';

/** A measured column: its `data-col`/`data-field`, the text of an item's cell (undefined: empty), and whether it holds numbers (`.num`). */
export interface MeasuredColumn<T> {
  readonly field: string;
  readonly text: (item: T) => string | undefined;
  readonly num: boolean;
}

const MARKS = [SORT_MARKS.ascending, SORT_MARKS.descending];

/**
 * Each column is as wide as the widest of its texts in the list (`items`: the rows the table lists,
 * as the cells show them) and of the pieces of its header that stay whole (its words; for a header
 * that sorts, its last word with either sort mark, so that a sort does not move the columns), plus
 * 1 px: `--w-<field>` in the returned styles, which the table sets on its scroller (`scroller`, the
 * `.table-scroll` whose `.table-head` holds the headers) and its grid template reads (styles.css).
 * The texts are measured in a hidden copy of the header's labels and of a row's cells
 * (`.column-probe`), at their type, from the longest by their count of letters (widestTexts); in a
 * column of numbers (tabular digits) a text stands for every text of its digit shape, which is as
 * wide (measured in Chromium, Firefox and WebKit), so that no shape is left out. A
 * canvas cannot measure them: it has no tabular digits ("1100" is 26 px there and 36 px in the
 * cells, in Chromium).
 * The list is measured when the table is mounted, when one of `keys` changes (the sources of the
 * list's texts, not the array: the list is rebuilt also where its texts stay), when a face of the
 * type arrives, and, if the table was hidden (`v-show`) when it was to be measured, when `band` (an
 * element shown and hidden with the table whose size the columns cannot change) changes size.
 */
export function useColumnWidths<T>(
  scroller: Ref<HTMLElement | undefined>,
  band: Ref<HTMLElement | undefined>,
  items: () => readonly T[],
  columns: readonly MeasuredColumn<T>[],
  keys: WatchSource[],
): Ref<Record<string, string>> {
  const widths = ref<Record<string, string>>({});
  /** The table was hidden (`v-show`) when it was to be measured: it is measured when it is shown. */
  let unmeasured = false;
  function measure(): void {
    const element = scroller.value;
    if (element === undefined) return;
    unmeasured = element.getClientRects().length === 0;
    if (unmeasured) return;
    const probe = document.createElement('div');
    probe.className = 'column-probe';
    probe.setAttribute('aria-hidden', 'true');
    const head = probe.appendChild(document.createElement('div'));
    head.className = 'table-head';
    const row = probe.appendChild(document.createElement('div'));
    row.className = 'table-row';
    const add = (parent: HTMLElement, text: string, num: boolean): HTMLElement => {
      const span = parent.appendChild(document.createElement('span'));
      if (num) span.className = 'num';
      span.textContent = text;
      return span;
    };
    const list = items();
    const spans = columns.map(({ field, text, num }) => {
      const header = element.querySelector<HTMLElement>(`.table-head > [data-col="${field}"]`);
      const label = header === null ? [] : headerPieces(headerLabel(header), header.querySelector('.sort-button') === null ? [] : MARKS);
      const values = widestTexts(list, text, undefined, undefined, num ? digitShape : undefined);
      return [field, [...label.map((piece) => add(head, piece, false)), ...values.map((value) => add(row, value, num))]] as const;
    });
    element.append(probe);
    const measured = Object.fromEntries(
      spans.map(([field, list]) => [`--w-${field}`, `${Math.ceil(Math.max(0, ...list.map((span) => span.getBoundingClientRect().width))) + 1}px`]),
    );
    probe.remove();
    widths.value = measured;
  }
  let observer: ResizeObserver | undefined;
  onMounted(() => {
    measure();
    // The band's size cannot change with the columns' widths (they could change the table's box,
    // which would end the observer's frame with undelivered notifications).
    observer = new ResizeObserver(() => {
      if (unmeasured) measure();
    });
    if (band.value !== undefined) observer.observe(band.value);
    // A face of Inter that arrives later changes the texts' widths.
    document.fonts.addEventListener('loadingdone', measure);
  });
  onUnmounted(() => {
    observer?.disconnect();
    document.fonts.removeEventListener('loadingdone', measure);
  });
  watch(keys, measure, { flush: 'post' });
  return widths;
}

/** A header's label as it reads, without its sort mark (aria-hidden). */
function headerLabel(header: HTMLElement): string {
  const copy = header.cloneNode(true) as HTMLElement;
  for (const hidden of copy.querySelectorAll('[aria-hidden="true"]')) hidden.remove();
  return copy.textContent ?? '';
}
