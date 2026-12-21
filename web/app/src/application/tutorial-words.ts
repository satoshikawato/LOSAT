// The words of "Getting started" (ui/GettingStarted.vue), in one place for whoever writes them. What stands in [brackets] is a
// button, a tab or a heading of the page, written exactly as the page writes it, and is shown in bold; it is pressed or read
// in this order (tests/e2e/self-test.spec.ts follows the steps). At most five steps.
export const TUTORIAL_TITLE = 'Getting started';

export const TUTORIAL_STEPS: readonly string[] = [
  'Choose a mode, such as [BLASTN].',
  'Press [Small example] to fill in a query and subject sequences, or give your own.',
  'Press [Run LOSAT]. The search runs in your browser.',
  'Read the results: [Graphic Summary], [Descriptions], [Alignments] and [Dot Plot].',
  'Press [Download All] to save the results as a file.',
];

/** A step in pieces: its plain text, and the names of what the page shows. */
export function stepParts(step: string): ReadonlyArray<{ readonly text: string; readonly named: boolean }> {
  return step
    .split(/(\[[^\]]+\])/)
    .filter((text) => text !== '')
    .map((text) => (text.startsWith('[') ? { text: text.slice(1, -1), named: true } : { text, named: false }));
}
