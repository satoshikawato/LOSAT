// The words of the self-test's problems and what to do about them, apart from the page's first code (application/self-test.ts):
// for the screen that shows them. The words say what a reload loses (`held`).
import type { HeldBySession } from './attention';
import { withRemedy } from './availability';
import type { SelfTestProblem } from './self-test';

/** Why a press on Start did not run it. Start again is enough after a break in the network (as for the examples: examples.ts). */
export function problemSentence(problem: SelfTestProblem, held: HeldBySession): string {
  return problem === 'in-use'
    ? 'The self-test did not start, because LOSAT is running or waiting for something else. Start it when that has ended.'
    : withRemedy('The self-test could not be loaded.', held, 'Press Start again.');
}

/** What a self-test with outputs that differ, or else with searches that failed, means for the user's own searches, and what to do first. */
export function adviceSentence(different: boolean, held: HeldBySession): string {
  const meaning = different
    ? 'In this browser, the results of your own searches can differ from those of NCBI BLAST+ too.'
    : 'In this browser, your own searches can fail too.';
  return `${withRemedy(meaning, held)} After that, start the self-test again.`;
}
