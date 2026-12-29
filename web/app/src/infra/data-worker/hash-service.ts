// What the hash worker serves (hash-worker.ts, over rpc.ts):
// - the SHA-256 of one file that the OPFS store writes part by part (infra/data/counts-store.ts). `begin` takes the state of
//   the bytes before the first part (`Sha256.state()`), and each `update` takes the next part, in the order of the calls, and
//   answers with the state after it;
// - the SHA-256 of each block of `blockBytes` of a piece of a chosen file (`blockDigests`; infra/data/source-file.ts).
import { sha256Hex } from 'losat';
import { Sha256 } from '../../domain/sha256';

export interface HashService {
  begin(state: string): Promise<void>;
  update(bytes: Uint8Array<ArrayBuffer>): Promise<string>;
  blockDigests(bytes: Uint8Array<ArrayBuffer>, blockBytes: number): Promise<readonly string[]>;
}

export const HASH_METHODS: readonly (keyof HashService)[] = ['begin', 'update', 'blockDigests'];

/** One file's SHA-256: a state that is not one leaves it without, and every part after it is refused. */
export function hashService(): HashService {
  let hash: Sha256 | undefined;
  return {
    async begin(state) {
      hash = Sha256.from(state);
      if (hash === undefined) throw new Error('not a state of a SHA-256');
    },
    async update(bytes) {
      if (hash === undefined) throw new Error('the SHA-256 has no state');
      return hash.update(bytes).state();
    },
    async blockDigests(bytes, blockBytes) {
      const digests: string[] = [];
      // One after another: the browser holds a copy of a block while it digests it.
      for (let from = 0; from < bytes.length; from += blockBytes) digests.push(await sha256Hex(bytes.subarray(from, from + blockBytes)));
      return digests;
    },
  };
}
