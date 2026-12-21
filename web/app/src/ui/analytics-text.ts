// The words of the page about usage statistics (docs/web/analytics.md): what the page would send, to whom, and the answer
// in effect. The maintainer approves them: they are what the user consents to.
import type { AnalyticsState } from '../application/analytics';

export const ANALYTICS_TITLE = 'Usage statistics';
export const ANALYTICS_QUESTION = 'May LOSAT count your visits?';
/** The event of domain/analytics.ts, all of it. */
export const ANALYTICS_SENT =
  'If you allow it, each time you open this page it sends three things through this site to Google Analytics: that the page was opened, its version, and a random number that this browser keeps, so that your visits count as those of one visitor.';
export const ANALYTICS_NEVER_SENT = 'Your inputs, your results and the names of your files are never sent with them.';
export const ANALYTICS_ALLOW = 'Allow';
export const ANALYTICS_DENY = 'Do not allow';
/** In the notice only: this is where the question stands after it. */
export const ANALYTICS_CHANGE = `You can change your answer at any time under "${ANALYTICS_TITLE}" at the bottom of this page.`;

/** The answer in effect, as the footer shows it and a screen reader is told it. */
export function analyticsText({ on, unsaved }: Pick<AnalyticsState, 'on' | 'unsaved'>): string {
  const state = `${ANALYTICS_TITLE}: ${on ? 'on' : 'off'}`;
  return unsaved ? `${state}. This browser could not keep your answer, so LOSAT will ask again at your next visit.` : state;
}
