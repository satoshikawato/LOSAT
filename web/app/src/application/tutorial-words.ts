// The words of "Getting started" (ui/GettingStarted.vue), in one place for whoever writes them. What stands in [brackets] is a
// button, a tab or a heading of the page, written exactly as the page writes it, and is shown in bold; it is pressed or read
// in this order (tests/e2e/self-test.spec.ts follows the steps). At most five steps.
export const TUTORIAL_TITLE = 'Getting started';

export const TUTORIAL_STEPS: readonly string[] = [
  'Choose a mode for what you want to search. [BLASTN] searches nucleotide subjects with a nucleotide query; the other modes are named on the page.',
  'Press [Small example] to fill in a query and subject sequences that come with the page. You can paste or open your own FASTA sequences instead.',
  'Press [Run LOSAT] to start the search. It runs in your browser, and your sequences are not sent anywhere.',
  'Use [Graphic Summary] and [Descriptions] to see the subjects found. [Alignments] and [Dot Plot] show one subject at a time: the one selected.',
  'Press [Download All] to open a list of formats, and then choose one to save the results as a file in that format. Save a copy of what you want to keep.',
];

/** A step in pieces: its plain text, and the names of what the page shows. */
export function stepParts(step: string): ReadonlyArray<{ readonly text: string; readonly named: boolean }> {
  return step
    .split(/(\[[^\]]+\])/)
    .filter((text) => text !== '')
    .map((text) => (text.startsWith('[') ? { text: text.slice(1, -1), named: true } : { text, named: false }));
}
