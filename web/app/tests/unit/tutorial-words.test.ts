// The words of "Getting started" (application/tutorial-words.ts): at most five steps, each of whose [names] is written whole.
// That the page shows what they name is tested in tests/e2e/self-test.spec.ts.
import { describe, expect, it } from 'vitest';
import { stepParts, TUTORIAL_STEPS } from '../../src/application/tutorial-words';

describe('the shortest tutorial', () => {
  it('has at most five steps, and every step names something of the page', () => {
    expect(TUTORIAL_STEPS.length).toBeLessThanOrEqual(5);
    for (const step of TUTORIAL_STEPS) {
      const parts = stepParts(step);
      expect(parts.some((part) => part.named), step).toBe(true);
      expect(parts.map((part) => part.text).join(''), step).not.toMatch(/[[\]]/);
    }
  });
  it('splits a step at its names', () => {
    expect(stepParts('Press [Run LOSAT]. It runs.')).toEqual([
      { text: 'Press ', named: false },
      { text: 'Run LOSAT', named: true },
      { text: '. It runs.', named: false },
    ]);
    expect(stepParts('[BLASTN]')).toEqual([{ text: 'BLASTN', named: true }]);
  });
});
