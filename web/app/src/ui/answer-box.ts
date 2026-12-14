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
