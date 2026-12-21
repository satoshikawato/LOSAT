// The stores of saved copies open once the working session has reached the storage, not after the check of its own
// directory (line WUX, 2026-12-09: in Firefox on a busy machine the counts line waited for the whole start, up to 2.8 s
// of it for that check). They give no answer that the session's start could still contradict: a look-up that finds
// nothing answers at once, a look-up that finds a copy and every change wait for the check, and a session that falls
// back answers them from the store that keeps nothing and changes nothing in the storage.
import { describe, expect, it } from 'vitest';
import { savedStore, type SavedStoreSession } from '../../src/infra/data/saved-store';

function deferred<T = void>() {
  let resolve!: (value: T) => void;
  let reject!: (reason: unknown) => void;
  const promise = new Promise<T>((yes, no) => {
    resolve = yes;
    reject = no;
  });
  return { promise, resolve, reject };
}

/** Whether `promise` has settled, read after the continuations that are due have run (`turns`). */
function track<T>(promise: Promise<T>): { settled: boolean; value?: T; error?: string } {
  const state: { settled: boolean; value?: T; error?: string } = { settled: false };
  promise.then(
    (value) => Object.assign(state, { settled: true, value }),
    (error: Error) => Object.assign(state, { settled: true, error: error.message }),
  );
  return state;
}

const turns = () => new Promise((resolve) => setTimeout(resolve, 10));

/** A store of saved copies in the shape of the counts store: two look-ups and a change. */
interface Store {
  read(id: number): Promise<string | undefined>;
  list(): Promise<readonly string[]>;
  write(id: number): Promise<string | undefined>;
}
const METHODS = ['read', 'list', 'write'] as const;
const LOOKUPS = ['read', 'list'] as const;

/** The store that keeps nothing, as data-worker.ts gives it where the session keeps its data in memory. */
const none: Store = {
  read: async () => undefined,
  list: async () => [],
  write: async () => undefined,
};

/** The store of the storage, holding `copies`; it records its calls, and a read of `failing` fails. */
function opened(copies: Record<number, string> = {}, failing?: number) {
  const calls: string[] = [];
  const store: Store = {
    read: async (id) => {
      calls.push(`read ${id}`);
      if (id === failing) throw new Error('the storage could not be read');
      return copies[id];
    },
    list: async () => {
      calls.push('list');
      return Object.values(copies);
    },
    write: async (id) => {
      calls.push(`write ${id}`);
      return `token ${id}`;
    },
  };
  return { store, calls };
}

/** A session's start whose steps settle when the test says: it reaches the storage, then its check ends. */
function start() {
  const reached = deferred<boolean>();
  const session = deferred<{ fallbackReason?: string }>();
  const steps: SavedStoreSession = { reached: reached.promise, session: session.promise };
  return { steps, reached, session };
}

describe('the stores of saved copies while the session starts', () => {
  it('answers a look-up that finds nothing once the session has reached the storage, before the check of its directory', async () => {
    const { steps, reached } = start();
    const { store, calls } = opened();
    let opens = 0;
    const saved = savedStore(steps, async () => (opens++, store), none, METHODS, LOOKUPS);
    const before = track(saved);
    await turns();
    // Nothing is opened before the session holds its lock and has opened tmp/.
    expect([before.settled, opens]).toEqual([false, 0]);

    reached.resolve(true);
    const ready = await saved;
    expect(opens).toBe(1);
    expect(await ready.read(9606)).toBeUndefined();
    expect(await ready.list()).toEqual([]);
    expect(calls).toEqual(['read 9606', 'list']);
  });

  it('keeps a look-up that finds a copy, and every change, until the check has ended, then answers them from the storage', async () => {
    const { steps, reached, session } = start();
    const { store, calls } = opened({ 562: 'partial 562' });
    reached.resolve(true);
    const ready = await savedStore(steps, async () => store, none, METHODS, LOOKUPS);
    const read = track(ready.read(562));
    const list = track(ready.list());
    const write = track(ready.write(9606));
    await turns();
    expect([read.settled, list.settled, write.settled]).toEqual([false, false, false]);
    // The look-ups have read the storage; the change has not reached it.
    expect(calls).toEqual(['read 562', 'list']);

    session.resolve({});
    await turns();
    expect([read.value, list.value, write.value]).toEqual(['partial 562', ['partial 562'], 'token 9606']);
    // Once the session has started, a call goes to the storage at once, and only once.
    calls.length = 0;
    expect(await ready.read(562)).toBe('partial 562');
    expect(calls).toEqual(['read 562']);
  });

  it('answers a look-up that found a copy, and every change, as the store that keeps nothing when the check fails', async () => {
    const { steps, reached, session } = start();
    const { store, calls } = opened({ 562: 'partial 562' });
    reached.resolve(true);
    const ready = await savedStore(steps, async () => store, none, METHODS, LOOKUPS);
    const read = track(ready.read(562));
    const write = track(ready.write(562));
    await turns();
    expect([read.settled, write.settled]).toEqual([false, false]);

    // The session's directory failed its check: the session keeps its data in memory, and so do the stores.
    session.resolve({ fallbackReason: 'the browser storage of this site failed when LOSAT used it' });
    await turns();
    expect(read).toEqual({ settled: true, value: undefined });
    expect(write).toEqual({ settled: true, value: undefined });
    expect(await ready.read(562)).toBeUndefined();
    expect(await ready.list()).toEqual([]);
    // The change never reached the storage; only the look-up before the check read it.
    expect(calls).toEqual(['read 562']);
  });

  it('answers a look-up that fails before the check from the store that the session chose, once it has', async () => {
    const { steps, reached, session } = start();
    const { store, calls } = opened({ 562: 'partial 562' }, 562);
    reached.resolve(true);
    const ready = await savedStore(steps, async () => store, none, METHODS, LOOKUPS);
    const read = track(ready.read(562));
    await turns();
    expect(read.settled).toBe(false);
    session.resolve({});
    await turns();
    // Asked again of the storage once the session kept it: its own failure is the answer.
    expect(read).toEqual({ settled: true, error: 'the storage could not be read' });
    expect(calls).toEqual(['read 562', 'read 562']);
  });

  it('opens nothing where the session does not reach the storage, and answers from the store that keeps nothing', async () => {
    const { steps, reached, session } = start();
    let opens = 0;
    const saved = savedStore(steps, async () => (opens++, opened({ 562: 'partial 562' }).store), none, METHODS, LOOKUPS);
    reached.resolve(false);
    session.resolve({ fallbackReason: "the browser does not let this site store files (a private window, or site data blocked in the browser's settings)" });
    const ready = await saved;
    expect(await ready.read(562)).toBeUndefined();
    expect(await ready.write(562)).toBeUndefined();
    expect(opens).toBe(0);
  });

  it('answers from the store that keeps nothing where the storage of saved copies cannot be opened', async () => {
    const { steps, reached, session } = start();
    reached.resolve(true);
    const saved = track(savedStore(steps, () => Promise.reject(new Error('no windowmasker/')), none, METHODS, LOOKUPS));
    await turns();
    // It follows the session's start, as before: the store is given once the session has started.
    expect(saved.settled).toBe(false);
    session.resolve({});
    await turns();
    expect(saved.settled).toBe(true);
    expect(await saved.value!.read(562)).toBeUndefined();
  });

  it('tells the store it opens when the check has ended, and whether the session keeps its data there', async () => {
    // The counts' look-up deletes an interrupted made copy (counts-store.ts): it waits for this, so that no look-up
    // changes the storage before the check, and none does in a session that falls back to memory.
    for (const [verdict, keeps] of [[{}, true], [{ fallbackReason: 'the browser storage of this site failed when LOSAT used it' }, false]] as const) {
      const { steps, reached, session } = start();
      let kept: Promise<boolean> | undefined;
      reached.resolve(true);
      await savedStore(steps, async (given) => ((kept = given), opened().store), none, METHODS, LOOKUPS);
      const told = track(kept!);
      await turns();
      expect(told.settled).toBe(false);
      session.resolve(verdict);
      await turns();
      expect(told).toEqual({ settled: true, value: keeps });
    }
  });

  it('answers every call with the error of a session that did not start', async () => {
    const before = start();
    before.reached.resolve(false);
    before.session.reject(new Error('the session did not start'));
    await expect(savedStore(before.steps, async () => none, none, METHODS, LOOKUPS)).rejects.toThrow('the session did not start');

    // After it reached the storage: a look-up that finds nothing was answered; the rest get the error.
    const after = start();
    after.reached.resolve(true);
    const ready = await savedStore(after.steps, async () => opened({ 562: 'partial 562' }).store, none, METHODS, LOOKUPS);
    expect(await ready.read(9606)).toBeUndefined();
    const read = track(ready.read(562));
    const write = track(ready.write(562));
    after.session.reject(new Error('the session did not start'));
    await turns();
    expect([read.error, write.error]).toEqual(['the session did not start', 'the session did not start']);
  });
});
