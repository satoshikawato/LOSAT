// The words of the view filters that "Show in results" cleared (ResultsPanel.vue).
import { describe, expect, it } from 'vitest';
import { filterTexts } from '../../src/ui/filter-text';

describe('filterTexts', () => {
  it('names each filter that hides HSPs, in the order of its boxes', () => {
    expect(filterTexts({ maxEValue: 1e-5, minBitScore: 50, subjectText: 'chr1', queryText: 'q3' })).toEqual([
      'E value ≤ 0.00001',
      'Bit score ≥ 50',
      'Subject ID contains “chr1”',
      'Query ID contains “q3”',
    ]);
  });

  it('names a filter set to 0, and neither an empty box nor "With hits only"', () => {
    expect(filterTexts({ maxEValue: 0, minBitScore: 0 })).toEqual(['E value ≤ 0', 'Bit score ≥ 0']);
    expect(filterTexts({ subjectText: '', queryText: '', queriesWithHitsOnly: true })).toEqual([]);
    expect(filterTexts({})).toEqual([]);
  });
});
