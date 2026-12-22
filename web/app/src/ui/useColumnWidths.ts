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
 * type arrives, and when `sample` changes size: a text "0" that the table keeps hidden in its
 * scroller (a `.column-probe`: no box on the page, out of the accessibility tree), which inherits
 * the cells' type from the scroller as they do and whose size the columns cannot change. Then the
 * list is measured if the table was hidden (`v-show`) when it was to be measured, or if the sample
 * is shown at a size other than the one of the last measurement: the cells' type was enlarged or
 * reduced while the page is open, and the texts' widths in px with it. That is a text-only zoom
 * (such as Firefox's View > Zoom > Zoom Text Only), a change of the page's base size, or a
 * browser's minimum font size set, changed or removed while the page is open where it is above the
 * cells' type before or after (one set before the page opens is in the first measurement). A page
 * zoom (the browsers' Ctrl + and - by default) scales px with the type, so the widths in px hold;
 * where a browser's text at the zoomed size is a fraction of a px wider or narrower in px, the
 * sample's size moves with it and the list is measured again. The headers' labels are set smaller
 * than the cells (styles.css, `.table-head > *`): a minimum font size between the two enlarges the
 * labels alone, which cuts no number, and a word of a label can then run past its column until the
 * list is measured again.
 */
export function useColumnWidths<T>(
  scroller: Ref<HTMLElement | undefined>,
  sample: Ref<HTMLElement | undefined>,
  items: () => readonly T[],
  columns: readonly MeasuredColumn<T>[],
  keys: WatchSource[],
): Ref<Record<string, string>> {
  const widths = ref<Record<string, string>>({});
  /** The table was hidden (`v-show`) when it was to be measured: it is measured when it is shown. */
  let unmeasured = false;
  /** The sample's size at the last measurement: another one is another size of the cells' type. */
  let measuredType = '';
  // Its laid-out size: its box on the screen (getBoundingClientRect) can differ in the last digits
  // with its place on the page (Firefox).
  const sizeOf = (element: HTMLElement | undefined): string => {
    if (element === undefined) return '';
    const { width, height } = getComputedStyle(element);
    return `${width} ${height}`;
  };
  function measure(): void {
    const element = scroller.value;
    if (element === undefined) return;
    unmeasured = element.getClientRects().length === 0;
    if (unmeasured) return;
    measuredType = sizeOf(sample.value);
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
    // The sample's size cannot change with the columns' widths (they could change the table's box,
    // which would end the observer's frame with undelivered notifications). It is 0 x 0 while the
    // table is hidden: hidden, or shown again at the size of the last measurement, it measures
    // nothing.
    observer = new ResizeObserver(() => {
      const element = sample.value;
      if (unmeasured || (element !== undefined && element.getClientRects().length > 0 && sizeOf(element) !== measuredType)) measure();
    });
    if (sample.value !== undefined) observer.observe(sample.value);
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
