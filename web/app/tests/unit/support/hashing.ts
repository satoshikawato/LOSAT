// The SHA-256 beside the OPFS store's writing (infra/data-worker/hashing.ts) for the tests: the hash worker's service
// (hash-service.ts) served over rpc.ts on an in-memory endpoint, whose messages are cloned with their buffers moved and
// come asynchronously, as a worker's do.
import type { StartHashing } from '../../../src/infra/data/counts-store';
import { HASH_METHODS, hashService } from '../../../src/infra/data-worker/hash-service';
import { hashingOver } from '../../../src/infra/data-worker/hashing';
import { serveRpc, type RpcEndpoint } from '../../../src/infra/data-worker/rpc';

/** Two in-memory endpoints wired asynchronously with structuredClone and transfer; `stop` ends both. */
export function endpointPair(): { readonly ends: readonly [RpcEndpoint, RpcEndpoint]; stop(): void } {
  const left = new EventTarget();
  const right = new EventTarget();
  let stopped = false;
  const make = (self: EventTarget, peer: EventTarget): RpcEndpoint => ({
    postMessage: (message, transfer) => {
      const cloned = structuredClone(message, { transfer });
      queueMicrotask(() => {
        if (!stopped) peer.dispatchEvent(new MessageEvent('message', { data: cloned }));
      });
    },
    addEventListener: (type, listener) => self.addEventListener(type, listener),
  });
  return { ends: [make(left, right), make(right, left)], stop: () => void (stopped = true) };
}

/** The hash worker's SHA-256, served in this thread. */
export const servedHashing: StartHashing = (state) => {
  const { ends, stop } = endpointPair();
  serveRpc(ends[1], hashService(), HASH_METHODS);
  return hashingOver(ends[0], state, stop);
};
