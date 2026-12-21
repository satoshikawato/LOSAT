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
  const rows = [...line.children].filter((child) => !child.matches('.error, .muted'));
  return Math.max(0, ...rows.map((child) => child.getBoundingClientRect().bottom - top));
}

/**
 * Whether a line's sentence (its first child that is not a button) is drawn on a row below the button before it, as the
 * browser lays it out now.
 */
function sentenceBelow(line: Element): boolean {
  const sentence = [...line.children].find((child) => !child.matches('button'));
  const button = sentence?.previousElementSibling;
  return sentence !== undefined && button != null && sentence.getBoundingClientRect().top >= button.getBoundingClientRect().bottom;
}

/**
 * The box of a line's last drawn answer: its height, whether its sentence is on a row below its button (sentenceBelow),
 * and the width of the page it was laid out at. The words of a line that waits are shorter than its answer's: where only
 * they fit beside the button, the sentence rose to the button's row at a Delete and fell back at its answer (Windows and
 * macOS at 390 px, where the page's one font, Inter, is drawn about 2 px narrower, enough for the line). The box holds only at that width: a line's rows wrap with the
 * page (at 390 px the saved 16S set's row is three rows, 86 px; at 1280 px one, 34 px), so a page that turned or was
 * resized while the line waited kept a blank band under its words until the answer (review r4 L2 of #2023).
 */
export interface AnswerBox {
  readonly height: number;
  readonly below: boolean;
  readonly width: number;
}

/**
 * The line's answer box now, taken as the line leaves its answer (answerHeight). The page's width is read now too: the
 * kept one follows a resize only when its event comes, after the layout.
 */
export function answerBox(line: Element): AnswerBox {
  const page = pageWidth();
  page.value = layoutWidth();
  return { height: answerHeight(line), below: sentenceBelow(line), width: page.value };
}

/**
 * The style of a line that waits for its next answer: the kept box's least height, and its sentence's row (styles.css,
 * --sentence-basis), while the page is laid out at the width the box was taken at; at any other width, none, so that the
 * line has its own height and rows. Back at that width the box holds again. Read in a render or a computed, it follows the
 * page's width.
 */
export function boxStyle(box: AnswerBox | undefined): Record<string, string> | undefined {
  if (box === undefined || box.width !== pageWidth().value) return undefined;
  return { minHeight: `${box.height}px`, ...(box.below ? { '--sentence-basis': '100%' } : {}) };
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
