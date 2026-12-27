// Deletions of saved Example copies between the tabs of the site (ports/example.ts), over a
// BroadcastChannel. A message carries only the set's id from the table: under `deleting` once a
// Delete holds the copy, under `deleted` once it is removed (older tabs read only `deleted`). A
// browser without BroadcastChannel, or one that refuses it (site-channel.ts), tells no other tab.
import { exampleLockName, type DownloadId } from '../../domain/examples';
import { removalLockName } from '../../domain/saved-copy-locks';
import type { ExampleDeletionMessage, ExampleDeletions } from '../../ports/example';
import { lockReleased, siteChannel } from './site-channel';

const CHANNEL = 'losat-web:examples';

export function browserExampleDeletions(): ExampleDeletions {
  const channel = siteChannel(CHANNEL);
  const settled = (id: DownloadId) => lockReleased(removalLockName(exampleLockName(id)));
  if (channel === undefined) {
    return { announce: () => undefined, deleting: () => undefined, subscribe: () => () => undefined, settled };
  }
  return {
    announce: (id) => channel.postMessage({ deleted: id }),
    deleting: (id) => channel.postMessage({ deleting: id }),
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

function messageOf(data: unknown): ExampleDeletionMessage | undefined {
  const { deleting, deleted } = (data ?? {}) as { deleting?: unknown; deleted?: unknown };
  if (typeof deleting === 'string') return { kind: 'deleting', id: deleting };
  if (typeof deleted === 'string') return { kind: 'deleted', id: deleted };
  return undefined;
}
