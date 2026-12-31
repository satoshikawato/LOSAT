// The SHA-256 of WindowMasker counts that the OPFS store writes (infra/data/counts-store.ts), taken in a worker of its
// own beside the writing (line WPUB DECISIONS 58): the Data worker writes a part to the file while the hash worker hashes
// the part before it, so a download takes the longer of the two, not their sum. The parts' buffers move to the hash
// worker (rpc.ts), in the order of the calls.
import { limitStart } from 'losat';
import type { PartHashing, StartHashing } from '../data/counts-store';
import { HASH_METHODS, type HashService } from './hash-service';
import { rpcClient, type RpcEndpoint } from './rpc';

/** The SHA-256 served behind `endpoint` (hash-service.ts) from `state`; `stop` ends the endpoint. */
export function hashingOver(endpoint: RpcEndpoint, state: string, stop: () => void): PartHashing {
  let close: (error: Error) => void = () => undefined;
  const service = rpcClient<HashService>(endpoint, HASH_METHODS, { ended: new Promise<Error>((resolve) => (close = resolve)), limitStart });
  // A state that is refused fails every part after it.
  service.begin(state).catch(() => undefined);
  return {
    update: (bytes) => service.update(bytes),
    close: () => {
      close(new Error('the SHA-256 ended'));
      stop();
    },
  };
}

/** The SHA-256 in a hash worker of its own, started for one writing and ended with it. */
export const workerHashing: StartHashing = (state) => {
  const worker = new Worker(new URL('./hash-worker.ts', import.meta.url), { type: 'module', name: 'losat-hash' });
  return hashingOver(worker as unknown as RpcEndpoint, state, () => worker.terminate());
};
