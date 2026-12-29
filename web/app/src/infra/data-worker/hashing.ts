// The SHA-256 of bytes that the Data worker writes or reads, taken in a worker of its own beside that work, so that it takes
// the longer of the two, not their sum (line WPUB DECISIONS 58). The buffers move to the hash worker (rpc.ts), in the order of
// the calls:
// - WindowMasker counts that the OPFS store writes (infra/data/counts-store.ts): a part is hashed while the next is written;
// - the blocks of the chosen files (infra/data/source-file.ts): a piece is hashed while the next is read and scanned. Chromium
//   holds the thread that calls `crypto.subtle.digest` for the whole digest (about 17 ms for 8 MiB, 2026-12-29).
import { UnavailableError } from 'losat';
import type { PartHashing, StartHashing } from '../data/counts-store';
import { DIGESTS_AT_ONCE, type BlockDigests } from '../data/source-file';
import { HASH_METHODS, type HashService } from './hash-service';
import { rpcClient, type RpcEndpoint } from './rpc';

/** The SHA-256 served behind `endpoint` (hash-service.ts) from `state`; `stop` ends the endpoint. */
export function hashingOver(endpoint: RpcEndpoint, state: string, stop: () => void): PartHashing {
  let close: (error: Error) => void = () => undefined;
  const service = rpcClient<HashService>(endpoint, HASH_METHODS, { ended: new Promise<Error>((resolve) => (close = resolve)) });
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
  const worker = startHashWorker();
  return hashingOver(worker as unknown as RpcEndpoint, state, () => worker.terminate());
};

/** Why the reading of a chosen file fails when the hash worker's script could not be loaded or did not start: no fault of the file. */
export const HASH_NOT_STARTED = 'LOSAT could not start the part that checks the chosen files';

/** A hash worker, and how many of its digests are not made yet. */
interface Served {
  readonly service: HashService;
  asked: number;
}

/**
 * The digests of blocks served behind the endpoints that `start` gives, at most `most` of them: a call goes to one that has no
 * other to answer, else to a new one, else to the one with the fewest. One that could not start fails the digests asked of it
 * with an UnavailableError, and a later call starts another.
 */
export function blockDigestsOver(start: () => RpcEndpoint, most = 1): BlockDigests {
  const served = new Set<Served>();
  const add = () => {
    const service = rpcClient<HashService>(start(), HASH_METHODS, {
      notStarted: () => new UnavailableError(HASH_NOT_STARTED),
      onEnd: () => served.delete(added),
    });
    const added: Served = { service, asked: 0 };
    served.add(added);
    return added;
  };
  return async (bytes, blockBytes) => {
    let least: Served | undefined;
    for (const each of served) if (least === undefined || each.asked < least.asked) least = each;
    const one = least === undefined || (least.asked > 0 && served.size < most) ? add() : least;
    one.asked++;
    try {
      return await one.service.blockDigests(bytes, blockBytes);
    } finally {
      one.asked--;
    }
  };
}

/** The digests of blocks in hash workers that are kept from the first of them on; a run's file read whole has several at once. */
export const workerBlockDigests: BlockDigests = blockDigestsOver(() => startHashWorker() as unknown as RpcEndpoint, DIGESTS_AT_ONCE);

function startHashWorker(): Worker {
  return new Worker(new URL('./hash-worker.ts', import.meta.url), { type: 'module', name: 'losat-hash' });
}
