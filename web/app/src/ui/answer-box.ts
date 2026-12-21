import { ref, type Ref } from 'vue';

/**
 * The height of a line's drawn answer (the counts line, an Example set's row), as the browser lays it out now: from the
 * line's top (it has no padding or border, so this is the content box that min-height sets) to the bottom of its lowest
 * row that is not a message. A message (.error, .muted: a failed download, a refused Delete) belongs to the ID it was for
 * and leaves with it, so its row is not kept (it stood blank until the next ID's answer; round 3 of #2023).
 * getBoundingClientRect lays the page out first: a line read in the same task as its answer was drawn gets that answer's
 * height, which a ResizeObserver, called once a frame, missed when the next keystroke came before the frame (review r3 L1
 * of #2023).
 */
export function answerHeight(line: Element): number {
  const top = line.getBoundingClientRect().top;
  return Math.max(0, ...answerItems(line).map((child) => child.getBoundingClientRect().bottom - top));
}

/**
 * The items of a line's answer: its button, its sentence and what follows it, without the messages. A child that has no
 * box of its own (`display: contents`, an Example set's words and links) stands for the items in it.
 */
function answerItems(line: Element): Element[] {
  return [...line.children]
    .flatMap((child) => (getComputedStyle(child).display === 'contents' ? [...child.children] : [child]))
    .filter((child) => !child.matches('.error, .muted'));
}

/**
 * Whether the line's sentence, its second item, has wrapped to a row under the button, its first. The words of a line
 * that waits are shorter than its answer's: at the widths where they fit beside the button and the answer does not (a
 * counts line whose Delete runs, in Chromium 160: pages of 392 to 465 px), the sentence went up beside the button and came
 * back down at the next answer.
 */
function sentenceWrapped(line: Element): boolean {
  const [button, sentence] = answerItems(line);
  if (button === undefined || sentence === undefined) return false;
  return sentence.getBoundingClientRect().top >= button.getBoundingClientRect().bottom;
}

/**
 * The box of a line's last drawn answer: its height and width, whether its sentence had a row of its own under the button
 * (`ownRow`, the class that keeps it there), and the width of the page it was laid out at. The box holds only at that
 * page width: a line's rows wrap with the page (at 390 px the saved 16S set's row is three rows, 86 px; at 1280 px one,
 * 34 px), so a page that turned or was resized while the line waited kept a blank band under its words until the answer
 * (review r4 L2 of #2023).
 */
export interface AnswerBox {
  readonly height: number;
  readonly width: number;
  readonly ownRow: boolean;
  readonly page: number;
}

/**
 * The line's box now, taken as the line leaves its answer (answerHeight). A line that goes through several states before
 * its next answer passes the box it kept so far, `before`, and gets one that holds both. The page's width is read now
 * too: the kept one follows a resize only when its event comes, after the layout.
 */
export function answerBox(line: Element, before?: AnswerBox): AnswerBox {
  const page = pageWidth();
  page.value = layoutWidth();
  const held = heldBox(before);
  return {
    height: Math.max(answerHeight(line), held?.height ?? 0),
    width: Math.max(line.getBoundingClientRect().width, held?.width ?? 0),
    ownRow: sentenceWrapped(line) || held?.ownRow === true,
    page: page.value,
  };
}

/**
 * The box that a line keeps while it waits for its next answer: `box`, while the page is laid out at the width it was
 * taken at; at any other width, none, so that the line has its own height and rows. Back at that width the box holds
 * again. Read in a render or a computed, it follows the page's width.
 */
export function heldBox(box: AnswerBox | undefined): AnswerBox | undefined {
  return box !== undefined && box.page === pageWidth().value ? box : undefined;
}

/**
 * The width the page is laid out at: the window's, less its scroll bar, which the page always has (html, styles.css). The
 * lines' own widths do not do: an Example set's row is as wide as the widest row's words (`.control-tip` is inline-flex),
 * so it changes with its sentence, at the Delete itself.
 */
function layoutWidth(): number {
  return document.documentElement.clientWidth;
}

/**
 * The page's width, kept by one `resize` listener for every line (a resized window, a turned phone, a zoom), added as the
 * first box is taken. Only the width counts: a phone's keyboard, which opens as an ID is typed, changes the height alone.
 */
let width: Ref<number> | undefined;
function pageWidth(): Ref<number> {
  if (width === undefined) {
    const now = ref(layoutWidth());
    window.addEventListener('resize', () => {
      now.value = layoutWidth();
    });
    width = now;
  }
  return width;
}
