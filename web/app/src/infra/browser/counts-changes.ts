// Changes to saved WindowMasker counts between the tabs of the site (ports/counts.ts), over a
// BroadcastChannel. A message carries only the taxonomy ID: under `deleting` once a Delete holds
// the copy, under `deleted` once a file was saved, replaced or deleted (the key kept for older
// tabs, which forget that ID safely and ignore `deleting`). A browser without BroadcastChannel, or
// one that refuses it (site-channel.ts), tells no other tab.
import { countsLockName } from '../../domain/counts';
import { removalLockName } from '../../domain/saved-copy-locks';
import type { CountsChangeMessage, CountsChanges } from '../../ports/counts';
import { lockReleased, siteChannel } from './site-channel';

const CHANNEL = 'losat-web:windowmasker';

export function browserCountsChanges(): CountsChanges {
  const channel = siteChannel(CHANNEL);
  const settled = (taxid: number) => lockReleased(removalLockName(countsLockName(taxid)));
  if (channel === undefined) {
    return { announce: () => undefined, deleting: () => undefined, subscribe: () => () => undefined, settled };
  }
  return {
    announce: (taxid) => channel.postMessage({ deleted: taxid }),
    deleting: (taxid) => channel.postMessage({ deleting: taxid }),
    subscribe(listener) {
      const onMessage = (event: MessageEvent) => {
        const message = messageOf(event.data);
        if (message !== undefined) listener(message);
      };
      channel.addEventListener('message', onMessage);
      return () => channel.removeEventListener('message', onMessage);
    },
    settled,
  };
}

function messageOf(data: unknown): CountsChangeMessage | undefined {
  const { deleting, deleted } = (data ?? {}) as { deleting?: unknown; deleted?: unknown };
  if (isTaxid(deleting)) return { kind: 'deleting', taxid: deleting };
  if (isTaxid(deleted)) return { kind: 'changed', taxid: deleted };
  return undefined;
}

function isTaxid(value: unknown): value is number {
  return typeof value === 'number' && Number.isSafeInteger(value);
}
