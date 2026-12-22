// The words of the page about its release (requirement REQ-17): use without a network in the footer (PageFooter.vue), and
// a new version in the System notices (UpdateNotice.vue). A screen reader is told the same words (announcer.ts).
import type { AttentionState } from '../application/attention';
import type { OfflineState, UpdateState } from '../application/release';
import { formatBytes } from './format';

/** Nothing until the page knows more than that it is waiting. */
export function offlineText(offline: OfflineState): string {
  switch (offline.kind) {
    case 'waiting':
      return '';
    case 'preparing':
      return `Saving for offline use… ${Math.floor(offline.share * 100)}%`;
    case 'ready':
      return 'Works offline';
    case 'unavailable':
      return `Not available offline: ${offline.reason}.`;
  }
}

/** What a reload ends or loses of this tab, if anything. */
function reloadText({ busy, selfTest, workOpen }: Pick<AttentionState, 'busy' | 'selfTest' | 'workOpen'>): string {
  if (!workOpen) return '';
  // While the self-test has the engine, what else there is waits for it.
  const ends = selfTest ? (busy ? 'ends the self-test and the waiting search, and ' : 'ends the self-test and ') : busy ? 'ends the running search and ' : '';
  return ` Reloading ${ends}clears the inputs, options and results of this tab.`;
}

function downloadingText(bytes: number, total: number): string {
  if (total === 0) return 'Updating…';
  return `Downloading ${bytes === 0 ? '' : `${formatBytes(bytes)} of `}${formatBytes(total)}…`;
}

/** `work`: what this tab holds now. */
export function updateText(update: UpdateState, work: Pick<AttentionState, 'busy' | 'selfTest' | 'workOpen'>): string {
  switch (update.kind) {
    case 'none':
      return '';
    case 'available':
      return 'A new version of LOSAT is available.';
    case 'downloading':
      return downloadingText(update.progress.bytes, update.progress.total);
    case 'failed':
      return `LOSAT was not updated: ${update.reason}.`;
    case 'downloaded':
      return `The new version is ready.${reloadText(work)}`;
    case 'reloading':
      return 'Reloading…';
  }
}
