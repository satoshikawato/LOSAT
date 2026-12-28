// The view filters in force, each by the words of its box and what is set in it: for the message that they were cleared.
import type { ViewFilters } from '../domain/result-index';

/** `E value ≤ 0.00001`, `Subject ID contains “chr1”`. "With hits only" hides no HSP and is not among them. */
export function filterTexts({ maxEValue, minBitScore, subjectText = '', queryText = '' }: ViewFilters): readonly string[] {
  return [
    ...(maxEValue === undefined ? [] : [`E value ≤ ${maxEValue}`]),
    ...(minBitScore === undefined ? [] : [`Bit score ≥ ${minBitScore}`]),
    ...(subjectText === '' ? [] : [`Subject ID contains “${subjectText}”`]),
    ...(queryText === '' ? [] : [`Query ID contains “${queryText}”`]),
  ];
}
