// The words of the self-test's problems, apart from the page's first code (application/self-test.ts): for the screen that shows them.
import type { SelfTestProblem } from './self-test';

export const SELF_TEST_PROBLEMS: Readonly<Record<SelfTestProblem, string>> = {
  'in-use': 'The self-test did not start, because a search or a tool is running or waiting. Start it when they have ended.',
  'not-loaded': 'The self-test could not be loaded. Reload the page.',
};
