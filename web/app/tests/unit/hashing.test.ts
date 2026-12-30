// The SHA-256 beside the OPFS store's writing (infra/data-worker/hashing.ts, hash-service.ts): the hash worker's service
// over rpc.ts, here on in-memory endpoints whose messages are cloned with their buffers moved, as a worker's are.
import { createHash } from 'node:crypto';
import { describe, expect, it, vi } from 'vitest';
import { DOWNLOAD_STALL_MS } from '../../../packages/losat/src/infra/reactor/download';
import { Sha256 } from '../../src/domain/sha256';
import { HASH_METHODS } from '../../src/infra/data-worker/hash-service';
import { hashingOver } from '../../src/infra/data-worker/hashing';
import { serveRpc, type RpcEndpoint } from '../../src/infra/data-worker/rpc';
import { endpointPair, servedHashing } from './support/hashing';

const bytesOf = (length: number, seed: number) => {
  const bytes = new Uint8Array(length);
  for (let i = 0; i < length; i++) bytes[i] = (i * 31 + seed) & 0xff;
  return bytes;
};

describe('the SHA-256 beside the writing', () => {
  it('answers each part with the state of the bytes up to its end, in the order of the parts, and takes their buffers', async () => {
    const file = bytesOf(200_003, 7);
    const cuts = [0, 1, 55, 64, 4096, 65_537, 100_000, 200_003];
    const hashing = servedHashing(new Sha256().state());
    const parts = cuts.slice(1).map((end, i) => file.slice(cuts[i], end));
    // Every part handed over before the first state comes back.
    const states = await Promise.all(parts.map((part) => hashing.update(part)));
    expect(parts.every((part) => part.byteLength === 0)).toBe(true);
    states.forEach((state, i) => expect(state).toBe(new Sha256().update(file.subarray(0, cuts[i + 1])).state()));
    expect(Sha256.from(states.at(-1)!)!.digest()).toBe(createHash('sha256').update(file).digest('hex'));
    hashing.close();
  });

  it('goes on from the state of the bytes before (a Continue)', async () => {
    const file = bytesOf(10_000, 3);
    const hashing = servedHashing(new Sha256().update(file.subarray(0, 6000)).state());
    const state = await hashing.update(file.slice(6000));
    expect(Sha256.from(state)!.digest()).toBe(createHash('sha256').update(file).digest('hex'));
    hashing.close();
  });

  it('refuses every part after a state that is not one', async () => {
    const hashing = servedHashing('not a state');
    await expect(hashing.update(bytesOf(10, 1))).rejects.toThrow('the SHA-256 has no state');
    await expect(hashing.update(bytesOf(10, 2))).rejects.toThrow('the SHA-256 has no state');
    hashing.close();
  });

  it('rejects a part still in it once closed, and ends its endpoint', async () => {
    const { ends, stop } = endpointPair();
    let stopped = 0;
    // A service that never answers a part.
    serveRpc(ends[1], { begin: async () => undefined, update: () => new Promise<string>(() => undefined) }, HASH_METHODS);
    const hashing = hashingOver(ends[0], new Sha256().state(), () => {
      stopped++;
      stop();
    });
    const part = hashing.update(bytesOf(10, 1));
    hashing.close();
    await expect(part).rejects.toThrow('the SHA-256 ended');
    await expect(hashing.update(bytesOf(10, 2))).rejects.toThrow('the SHA-256 ended');
    expect(stopped).toBe(1);
  });

  it('rejects every part when its worker could not start', async () => {
    const target = new EventTarget();
    const endpoint: RpcEndpoint = { postMessage: () => undefined, addEventListener: (type, listener) => target.addEventListener(type, listener) };
    const hashing = hashingOver(endpoint, new Sha256().state(), () => undefined);
    const part = hashing.update(bytesOf(10, 1));
    target.dispatchEvent(new Event('error'));
    await expect(part).rejects.toThrow('the worker stopped');
    await expect(hashing.update(bytesOf(10, 2))).rejects.toThrow('the worker stopped');
  });

  // The writing waits for a part's state (counts-store.ts): it went on no more.
  it('rejects every part when its worker does not start in time', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      const target = new EventTarget();
      const endpoint: RpcEndpoint = { postMessage: () => undefined, addEventListener: (type, listener) => target.addEventListener(type, listener) };
      const part = hashingOver(endpoint, new Sha256().state(), () => undefined).update(bytesOf(10, 1)).catch((error: unknown) => error);
      await vi.advanceTimersByTimeAsync(DOWNLOAD_STALL_MS);
      expect(await part).toMatchObject({ message: 'the worker stopped: its script did not run in time' });
    } finally {
      vi.useRealTimers();
    }
  });
});
