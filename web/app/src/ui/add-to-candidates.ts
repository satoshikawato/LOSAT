// "Add to candidates" of the results: the same in the Descriptions, at a subject, at a Range and in the Dot Plot's popup.
// Its button says "In candidates" once the candidates have the HSPs, and then does nothing; it is not disabled, so it
// keeps the focus.
import { shallowRef, watch, type WatchSource } from 'vue';
import { candidateKey, type Candidates } from '../application/candidates';
import type { HspId, ResultsBrowser } from '../application/results';
import { announce } from './announcer';
import { formatCounted } from './format';

/** Whether the candidates have every one of the HSPs (`keys`: the keys of theirs). */
export const allInCandidates = (keys: ReadonlySet<string>, ids: readonly HspId[]): boolean =>
  ids.length > 0 && ids.every((id) => keys.has(candidateKey(id)));

/** Adds HSPs of the run shown, and tells it; the reason when the candidates did not take them. */
function addToCandidates(candidates: Candidates, results: ResultsBrowser, ids: readonly HspId[]): string | undefined {
  const result = candidates.add(results.candidateSources(ids));
  if (result.ok) {
    announce(`${formatCounted(result.added, 'HSP')} added to the candidates`);
    return undefined;
  }
  announce(result.message, 'alert');
  return result.message;
}

/**
 * The buttons "Add to candidates" of one view. `refusedAt` is why the candidates did not take the HSPs of the last press,
 * for the button that was pressed (`at` names it where the view has several), until `shown`, what the view shows, changes.
 */
export function useAddToCandidates(props: { readonly candidates: Candidates; readonly results: ResultsBrowser }, shown: WatchSource<unknown>) {
  const refused = shallowRef<{ readonly at: string; readonly reason: string }>();
  watch(shown, () => (refused.value = undefined));
  return {
    add(ids: readonly HspId[], at = ''): void {
      const reason = addToCandidates(props.candidates, props.results, ids);
      refused.value = reason === undefined ? undefined : { at, reason };
    },
    refusedAt: (at = ''): string | undefined => (refused.value?.at === at ? refused.value.reason : undefined),
  };
}
