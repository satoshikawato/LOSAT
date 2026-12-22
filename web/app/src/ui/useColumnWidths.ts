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
 * type arrives, and when the band or a sample changes size: at once when the band does, in the
 * next animation frame when only samples do. The band (`band`) is an element beside the scroller,
 * shown and hidden with the table, in the page's type, whose size the columns cannot change (the
 * table's heading). The samples are the texts "0" of a `.column-probe` that the table keeps hidden
 * in its scroller (`samples`: taking no room on the page and not shown, out of the accessibility
 * tree): one inherits the cells' type from the scroller as they do, and one (`.head-sample`) takes
 * the type of the headers' labels, smaller than the cells', from the labels' own rule (styles.css,
 * `.table-head > *`); the columns cannot change their sizes. Then the list is measured if the table
 * was hidden (`v-show`) when it was to be measured, or if the samples are shown at sizes other
 * than those of the last measurement: the cells' or the labels' type was enlarged or reduced while
 * the page is open, and the texts' widths in px with it. A table shown and a text-only zoom (such
 * as Firefox's View > Zoom > Zoom Text Only) or a change of the page's base size change the band's
 * size with the samples', so the table is measured in the frame that shows it at that type; a
 * browser's minimum font size set, changed or removed while the page is open where it is above
 * the labels' type before or after: up to the headings' type (15.75 px) it changes the tables'
 * type alone (not the heading's), so the table is measured one frame later, and that frame is
 * painted with the widths before; a larger one enlarges the heading too and is measured in the
 * frame that shows it (one set before the page opens is in the first measurement). A page zoom (the browsers' Ctrl + and - by
 * default) scales px with the type, so the widths in px hold; where a browser's text at the zoomed
 * size is a fraction of a px wider or narrower in px, the samples' sizes move with it and the list
 * is measured again.
 */
export function useColumnWidths<T>(
  scroller: Ref<HTMLElement | undefined>,
  band: Ref<HTMLElement | undefined>,
  samples: Ref<HTMLElement | undefined>,
  items: () => readonly T[],
  columns: readonly MeasuredColumn<T>[],
  keys: WatchSource[],
): Ref<Record<string, string>> {
  const widths = ref<Record<string, string>>({});
  /** The table was hidden (`v-show`) when it was to be measured: it is measured when it is shown. */
  let unmeasured = false;
  /** The samples' sizes at the last measurement: other ones are another size of the cells' or the labels' type. */
  let measuredType = '';
  // The samples' laid-out sizes ('' while the table is hidden: they are not rendered); their boxes
  // on the screen (getBoundingClientRect) can differ in the last digits with their place on the
  // page (Firefox).
  const typeOf = (): string => {
    const texts = [...(samples.value?.children ?? [])];
    if (texts.some((text) => text.getClientRects().length === 0)) return '';
    return texts
      .map((text) => {
        const { width, height } = getComputedStyle(text);
        return `${width} ${height}`;
      })
      .join(', ');
  };
  function measure(): void {
    const element = scroller.value;
    if (element === undefined) return;
    unmeasured = element.getClientRects().length === 0;
    if (unmeasured) return;
    measuredType = typeOf();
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
  /** Measures the list if the table was unmeasured or its type changed size since the last measurement. */
  function check(): void {
    const type = typeOf();
    if (unmeasured || (type !== '' && type !== measuredType)) measure();
  }
  let observer: ResizeObserver | undefined;
  /** The animation frame that is to look at the samples' new sizes (0: none). */
  let frame = 0;
  onMounted(() => {
    measure();
    // The widths change the table's box and the box of its rows' list (`.virtual-rows`, a child of
    // the scroller), which VirtualRows observes. In a frame, the observers report a new size again
    // only of an element deeper in the page than the shallowest one of their last reports. The band
    // lies at the scroller's depth, above the rows' list, so a change made in a callback that holds
    // the band reaches VirtualRows in the same frame: the observer measures at once. The samples lie
    // deeper than the rows' list: a change made in a callback of samples alone would end the frame
    // with "ResizeObserver loop completed with undelivered notifications." (an uncaught page error
    // in WebKit), so it measures in the next frame's animation callbacks, before that frame's
    // layout, where it reaches the observers as a new size (one frame pending at a time). The
    // scroller itself is not observed: its height changes when a header's label wraps otherwise
    // after a measurement, and its width with the window's. Neither the band's nor the samples'
    // sizes can change with the columns' widths, so a measurement calls for no other. A change of
    // the band's width alone (the window resized) measures nothing, nor does the table hidden (the
    // samples are then 0 x 0) or shown again at the sizes of the last measurement.
    observer = new ResizeObserver((entries) => {
      if (entries.some(({ target }) => target === band.value)) check();
      // The other elements observed are the samples.
      else if (frame === 0)
        frame = requestAnimationFrame(() => {
          frame = 0;
          check();
        });
    });
    if (band.value !== undefined) observer.observe(band.value);
    for (const text of samples.value?.children ?? []) observer.observe(text);
    // A face of Inter that arrives later changes the texts' widths.
    document.fonts.addEventListener('loadingdone', measure);
  });
  onUnmounted(() => {
    observer?.disconnect();
    cancelAnimationFrame(frame);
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
