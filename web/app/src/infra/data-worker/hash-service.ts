// What the hash worker serves (hash-worker.ts, over rpc.ts): the SHA-256 of one file that the OPFS store writes part by
// part (infra/data/counts-store.ts). `begin` takes the state of the bytes before the first part (`Sha256.state()`), and
// each `update` takes the next part, in the order of the calls, and answers with the state after it.
import { Sha256 } from '../../domain/sha256';

export interface HashService {
  begin(state: string): Promise<void>;
  update(bytes: Uint8Array<ArrayBuffer>): Promise<string>;
}

export const HASH_METHODS: readonly (keyof HashService)[] = ['begin', 'update'];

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
  };
}
