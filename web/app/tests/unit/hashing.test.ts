// The SHA-256 beside the OPFS store's writing (infra/data-worker/hashing.ts, hash-service.ts): the hash worker's service
// over rpc.ts, here on in-memory endpoints whose messages are cloned with their buffers moved, as a worker's are.
import { createHash } from 'node:crypto';
import { describe, expect, it } from 'vitest';
import { isUnavailable } from 'losat/ports';
import { Sha256 } from '../../src/domain/sha256';
import { HASH_METHODS, hashService } from '../../src/infra/data-worker/hash-service';
import { blockDigestsOver, HASH_NOT_STARTED, hashingOver } from '../../src/infra/data-worker/hashing';
import { isMemoryFailure } from '../../src/infra/memory-failure';
import { serveRpc, type RpcEndpoint } from '../../src/infra/data-worker/rpc';
import { endpointPair, servedBlockDigests, servedHashing } from './support/hashing';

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
    serveRpc(ends[1], { begin: async () => undefined, update: () => new Promise<string>(() => undefined), blockDigests: async () => [] }, HASH_METHODS);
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
});

describe('the digests of the blocks of a chosen file', () => {
  it('are the SHA-256 of each block, the last one shorter, and take the buffer', async () => {
    const bytes = bytesOf(10_000, 5);
    const blocks = [bytes.slice(0, 4096), bytes.slice(4096, 8192), bytes.slice(8192)];
    expect(await servedBlockDigests(bytes, 4096)).toEqual(blocks.map((block) => createHash('sha256').update(block).digest('hex')));
    expect(bytes).toHaveLength(0);
    expect(await servedBlockDigests(new Uint8Array(0), 4096)).toEqual([]);
  });

  it('fail as for want of memory where the hash worker had none', async () => {
    const digests = blockDigestsOver(() => {
      const { ends } = endpointPair();
      serveRpc(ends[1], { ...hashService(), blockDigests: () => Promise.reject(new RangeError('Array buffer allocation failed')) }, HASH_METHODS);
      return ends[0];
    });
    const error: unknown = await digests(bytesOf(10, 1), 8).catch((reason: unknown) => reason);
    expect(isMemoryFailure(error)).toBe(true);
  });

  it('fail as LOSAT\'s own part where the worker could not start, and the next ones start another, which is kept', async () => {
    let started = 0;
    const target = new EventTarget();
    const digests = blockDigestsOver(() => {
      if (++started === 1) return { postMessage: () => undefined, addEventListener: (type, listener) => target.addEventListener(type, listener) };
      const { ends } = endpointPair();
      serveRpc(ends[1], hashService(), HASH_METHODS);
      return ends[0];
    });
    const failed = digests(bytesOf(10, 1), 8);
    target.dispatchEvent(new Event('error'));
    const error: unknown = await failed.catch((reason: unknown) => reason);
    expect(isUnavailable(error)).toBe(true);
    expect((error as Error).message).toBe(HASH_NOT_STARTED);
    expect(await digests(bytesOf(10, 1), 8)).toHaveLength(2);
    expect(await digests(bytesOf(3, 1), 8)).toHaveLength(1);
    expect(started).toBe(2);
  });

  it('come from as many workers as are asked at once, at most as many as told, and from one while each waits for the last', async () => {
    let started = 0;
    const digests = blockDigestsOver(() => {
      started++;
      const { ends } = endpointPair();
      serveRpc(ends[1], hashService(), HASH_METHODS);
      return ends[0];
    }, 3);
    await digests(bytesOf(10, 1), 8);
    await digests(bytesOf(10, 2), 8);
    expect(started).toBe(1);
    const parts = [1, 2, 3, 4, 5].map((seed) => bytesOf(10, seed));
    const expected = parts.map((part) => createHash('sha256').update(part).digest('hex'));
    expect((await Promise.all(parts.map((part) => digests(part, 16)))).flat()).toEqual(expected);
    expect(started).toBe(3);
  });
});
