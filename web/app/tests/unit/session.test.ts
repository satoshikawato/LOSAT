import { afterEach, describe, expect, it, vi } from 'vitest';
import { MEMORY_FULL_MESSAGE, StorageFullError } from '../../src/infra/data/block-store';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { opfsAccess } from '../../src/infra/data/opfs-block-store';
import {
  beginDataSession,
  BROKEN_REASON,
  detail,
  LOCK_FAILED_CLEANUP,
  NO_LOCKS_CLEANUP,
  FULL_REASON,
  holdSessionLock,
  reclaimAbandonedSessions,
  REFUSED_REASON,
  SESSION_LOCK_PREFIX,
  startDataSession,
  StorageRefusedError,
  StorageUnsupportedError,
  UNOPENED_REASON,
  UNREADABLE_CLEANUP,
  UNRESERVED_REASON,
  UNSUPPORTED_REASON,
  type OpfsAccess,
  type SessionLocks,
  type SessionSpace,
} from '../../src/infra/data/session';
import { MEMORY_RESULTS_CAPACITY, MEMORY_RESULTS_CAPACITY_BYTES } from '../../src/ports/data';

/** Web Locks for one origin: exclusive locks, no queueing (the tests never wait). */
class FakeLocks implements SessionLocks {
  readonly held = new Set<string>();

  async request(name: string, options: { ifAvailable?: boolean }, callback: (lock: object | null) => Promise<void>) {
    if (this.held.has(name)) {
      if (options.ifAvailable) return callback(null);
      throw new Error('FakeLocks does not queue requests');
    }
    this.held.add(name);
    try {
      return await callback({ name });
    } finally {
      this.held.delete(name);
    }
  }
}

class FakeSpace implements SessionSpace {
  readonly removed: string[] = [];
  constructor(
    readonly tokens: string[],
    private readonly onRemove: (token: string) => void = () => undefined,
  ) {}
  async list() {
    return [...this.tokens];
  }
  async remove(token: string) {
    this.onRemove(token);
    this.tokens.splice(this.tokens.indexOf(token), 1);
    this.removed.push(token);
  }
}

describe('working session ownership', () => {
  it('holds the session lock until the worker ends', async () => {
    const locks = new FakeLocks();
    await holdSessionLock(locks, 'own');
    expect(locks.held.has(`${SESSION_LOCK_PREFIX}own`)).toBe(true);
  });

  it('removes only the sessions whose lock is free, holding their lock while it removes', async () => {
    const locks = new FakeLocks();
    await holdSessionLock(locks, 'own');
    await holdSessionLock(locks, 'running-tab');
    await holdSessionLock(locks, 'frozen-tab');
    const space = new FakeSpace(['own', 'running-tab', 'closed-tab', 'frozen-tab', 'crashed-tab'], (token) => {
      expect(locks.held.has(SESSION_LOCK_PREFIX + token)).toBe(true);
    });
    expect(await reclaimAbandonedSessions(space, locks, 'own')).toBe(2);
    expect(space.removed).toEqual(['closed-tab', 'crashed-tab']);
    expect(space.tokens).toEqual(['own', 'running-tab', 'frozen-tab']);
    expect(locks.held.has(`${SESSION_LOCK_PREFIX}closed-tab`)).toBe(false);
  });

  it('leaves a directory that cannot be removed and goes on', async () => {
    const locks = new FakeLocks();
    const space = new FakeSpace(['busy', 'gone'], (token) => {
      if (token === 'busy') throw new Error('NoModificationAllowedError');
    });
    expect(await reclaimAbandonedSessions(space, locks, 'own')).toBe(1);
    expect(space.tokens).toEqual(['busy']);
  });

  it('takes its lock before it opens its directory, then reclaims in the background', async () => {
    const locks = new FakeLocks();
    const space = new FakeSpace(['dead']);
    const store = new MemoryBlockStore();
    const session = await startDataSession({
      token: 'own',
      locks,
      opfs: {
        space: async () => space,
        open: async (token) => {
          expect(locks.held.has(SESSION_LOCK_PREFIX + token)).toBe(true);
          return store;
        },
      },
    });
    expect(session.store).toBe(store);
    expect(session.fallbackReason).toBeUndefined();
    // The page learns from its release that the worker ended (line WQA's sweep, D2).
    expect(session.lock).toBe(SESSION_LOCK_PREFIX + 'own');
    expect(await session.cleanup).toEqual({ state: 'done', removedSessions: 1 });
  });

  it('reclaims abandoned sessions first when OPFS is too full to open, then opens it', async () => {
    const space = new FakeSpace(['dead']);
    const store = new MemoryBlockStore();
    const session = await startDataSession({
      token: 'own',
      locks: new FakeLocks(),
      opfs: {
        space: async () => space,
        open: async () => {
          if (space.tokens.length > 0) throw new StorageFullError();
          return store;
        },
      },
    });
    expect(session.store).toBe(store);
    expect(await session.cleanup).toEqual({ state: 'done', removedSessions: 1 });
  });

  it('keeps its data in memory when OPFS stays full after the reclaim', async () => {
    const session = await startDataSession({
      token: 'own',
      locks: new FakeLocks(),
      opfs: {
        space: async () => new FakeSpace([]),
        open: async () => {
          throw new StorageFullError();
        },
      },
    });
    expect(session.store.backend).toBe('memory');
    expect(session.fallbackReason).toBe(FULL_REASON);
    expect(session.fallbackError).toBe('StorageFullError: ' + new StorageFullError().message);
    // Held all the same: the worker keeps it until it ends.
    expect(session.lock).toBe(SESSION_LOCK_PREFIX + 'own');
    // Results kept in memory have a budget (S09). The note under the page names it as the
    // storage-full message does (review of WQA D5, M1).
    expect((session.store as MemoryBlockStore).capacityBytes()).toBe(MEMORY_RESULTS_CAPACITY_BYTES);
    expect(MEMORY_RESULTS_CAPACITY).toBe('512\u00a0MB');
    expect(MEMORY_FULL_MESSAGE).toContain(`at most ${MEMORY_RESULTS_CAPACITY} in a tab`);
  });

  it('keeps its data in memory and removes nothing without Web Locks', async () => {
    const space = new FakeSpace(['other']);
    let opened = false;
    const session = await startDataSession({
      token: 'own',
      locks: undefined,
      opfs: {
        space: async () => space,
        open: async () => {
          opened = true;
          return new MemoryBlockStore();
        },
      },
    });
    expect(opened).toBe(false);
    expect(session.store.backend).toBe('memory');
    expect(session.lock).toBeUndefined();
    expect(session.fallbackReason).toBe(UNSUPPORTED_REASON);
    expect(session.fallbackError).toBe('StorageUnsupportedError: this browser has no Web Locks API');
    expect(await session.cleanup).toEqual({
      state: 'unavailable',
      reason: NO_LOCKS_CLEANUP,
      error: 'StorageUnsupportedError: this browser has no Web Locks API',
    });
    expect(space.tokens).toEqual(['other']);
  });

  it('keeps its data in memory when its lock cannot be taken, so no other tab can remove it', async () => {
    let opened = false;
    const session = await startDataSession({
      token: 'own',
      locks: {
        request: async () => {
          throw new DOMException('The request was denied.', 'SecurityError');
        },
      },
      opfs: {
        space: async () => new FakeSpace([]),
        open: async () => {
          opened = true;
          return new MemoryBlockStore();
        },
      },
    });
    expect(opened).toBe(false);
    expect(session.store.backend).toBe('memory');
    // A SecurityError for the tab's lock, the first storage call, is the browser's refusal. No
    // other tab was asked, so there is no note about them (review of WQA D5, M2).
    expect(session.fallbackReason).toBe(REFUSED_REASON);
    expect(session.fallbackError).toBe('SecurityError: The request was denied.');
    expect(session.lock).toBeUndefined();
    expect(await session.cleanup).toEqual({ state: 'done', removedSessions: 0 });
  });

  it('falls back to memory with the reason when OPFS cannot be used', async () => {
    const session = await startDataSession({
      token: 'own',
      locks: new FakeLocks(),
      opfs: {
        space: async () => {
          throw new StorageUnsupportedError('this browser has no Origin Private File System');
        },
        open: async () => new MemoryBlockStore(),
      },
    });
    expect(session.store.backend).toBe('memory');
    expect(session.fallbackReason).toBe(UNSUPPORTED_REASON);
    expect(await session.cleanup).toEqual({ state: 'done', removedSessions: 0 });
  });
});

// The stores of saved copies open once the session has reached the storage (saved-store.ts), not after the check of its
// own directory: in Firefox on a busy machine that check took up to 2.8 s of a 5.4 s start (line WUX, 2026-12-09).
describe('the step at which a session has reached the storage', () => {
  it('is reached once the session holds its lock and has opened tmp/, before the check of its own directory', async () => {
    const locks = new FakeLocks();
    let checked!: () => void;
    const check = new Promise<void>((resolve) => (checked = resolve));
    const store = new MemoryBlockStore();
    const start = beginDataSession({
      token: 'own',
      locks,
      opfs: {
        space: async () => {
          expect(locks.held.has(SESSION_LOCK_PREFIX + 'own')).toBe(true);
          return new FakeSpace([]);
        },
        open: async () => {
          await check;
          return store;
        },
      },
    });
    let started = false;
    void start.session.then(() => (started = true));
    expect(await start.reached).toBe(true);
    expect(started).toBe(false);
    checked();
    expect((await start.session).store).toBe(store);
  });

  it('is reached by a session whose directory then fails its check: the session falls back, and the stores with it', async () => {
    const start = beginDataSession({
      token: 'own',
      locks: new FakeLocks(),
      opfs: {
        space: async () => new FakeSpace([]),
        open: async () => {
          throw new Error('OPFS returned other bytes than were written');
        },
      },
    });
    expect(await start.reached).toBe(true);
    expect((await start.session).fallbackReason).toBe(BROKEN_REASON);
  });

  it('is not reached without Web Locks, with a lock that cannot be taken, or where tmp/ cannot be opened', async () => {
    const refusing: SessionLocks = {
      request: async () => {
        throw new DOMException('The request was denied.', 'SecurityError');
      },
    };
    const unopened: OpfsAccess = {
      space: async () => {
        throw new DOMException('The operation failed for an unknown transient reason (e.g. out of memory).', 'UnknownError');
      },
      open: async () => new MemoryBlockStore(),
    };
    const fine: OpfsAccess = { space: async () => new FakeSpace([]), open: async () => new MemoryBlockStore() };
    for (const [locks, opfs, reason] of [
      [undefined, fine, UNSUPPORTED_REASON],
      [refusing, fine, REFUSED_REASON],
      [new FakeLocks(), unopened, UNOPENED_REASON],
    ] as const) {
      const start = beginDataSession({ token: 'own', locks, opfs });
      expect(await start.reached).toBe(false);
      expect((await start.session).fallbackReason).toBe(reason);
    }
  });
});

// Line WQA's sweep, D5 (2026-11-19): in a private window the note under the page quoted the
// browser's exception ("(The operation failed for an unknown transient reason (e.g. out of
// memory).)" in WebKit). Every reason is LOSAT's own words and true of the step that failed;
// "as in a private window" only for a refusal from the start. The browser's error, name and
// message, is kept apart for developers.
describe('why a session keeps its data in memory', () => {
  afterEach(() => {
    vi.unstubAllGlobals();
  });

  const opfs = (failure: { space?: unknown; open?: unknown; list?: unknown }): OpfsAccess => ({
    space: async () => {
      if (failure.space !== undefined) throw failure.space;
      return {
        list: async () => {
          if (failure.list !== undefined) throw failure.list;
          return [];
        },
        remove: async () => undefined,
      };
    },
    open: async () => {
      if (failure.open !== undefined) throw failure.open;
      return new MemoryBlockStore();
    },
  });

  const WEBKIT = new DOMException('The operation failed for an unknown transient reason (e.g. out of memory).', 'UnknownError');
  const FIREFOX = new DOMException('Security error when calling GetDirectory', 'SecurityError');
  const QUOTA = new DOMException('The quota has been exceeded.', 'QuotaExceededError');
  const at = (error: DOMException) => `${error.name}: ${error.message}`;

  it.each([
    ['the root could not be opened (WebKit: ephemeral, or a failing storage)', { space: WEBKIT }, UNOPENED_REASON, at(WEBKIT)],
    ['refused from the start (Firefox, private window)', { space: new StorageRefusedError(FIREFOX) }, REFUSED_REASON, at(FIREFOX)],
    ['tmp/ could not be made', { space: new DOMException('Disk I/O failed.', 'UnknownError') }, UNOPENED_REASON, 'UnknownError: Disk I/O failed.'],
    ['full at the start', { space: QUOTA }, FULL_REASON, at(QUOTA)],
    ['no OPFS', { space: new StorageUnsupportedError('this browser has no Origin Private File System') }, UNSUPPORTED_REASON, 'StorageUnsupportedError: this browser has no Origin Private File System'],
    ['no writing from a worker', { open: new StorageUnsupportedError('no createSyncAccessHandle') }, UNSUPPORTED_REASON, 'StorageUnsupportedError: no createSyncAccessHandle'],
    ['full after the reclaim, the browser error kept', { open: new StorageFullError(undefined, QUOTA) }, FULL_REASON, at(QUOTA)],
    ['a failure after the storage worked', { open: WEBKIT }, BROKEN_REASON, at(WEBKIT)],
    ['the check of OPFS failed', { open: new Error('OPFS returned other bytes than were written') }, BROKEN_REASON, 'Error: OPFS returned other bytes than were written'],
  ] as const)('%s', async (_case, failure, reason, error) => {
    const session = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfs(failure) });
    expect(session.store.backend).toBe('memory');
    expect(session.fallbackReason).toBe(reason);
    expect(session.fallbackError).toBe(error);
  });

  it('a lock that the browser fails to give leaves the storage untried, and asks no other tab', async () => {
    const session = await startDataSession({
      token: 'own',
      locks: {
        request: async () => {
          throw new DOMException('The lock manager failed.', 'AbortError');
        },
      },
      opfs: opfs({}),
    });
    expect(session.fallbackReason).toBe(UNRESERVED_REASON);
    expect(session.fallbackError).toBe('AbortError: The lock manager failed.');
    // The note under the page says why this tab keeps its data in memory; nothing is said of other tabs.
    expect(await session.cleanup).toEqual({ state: 'done', removedSessions: 0 });
  });

  // Review of WQA D5, M2 (2026-11-19): where a site's data is blocked, Chromium and Firefox refuse
  // the tab's lock with SecurityError before the storage is reached ("The request was denied.",
  // "LockManager.request: request() is not allowed in this context"). The page also said
  // "Temporary data of closed tabs is not removed: the browser could not tell whether other tabs
  // still use it.", but no other tab was asked: the browser refused this site's storage.
  it('a lock refused with SecurityError is the refused storage, as a refused getDirectory() is', async () => {
    const CHROMIUM = new DOMException('The request was denied.', 'SecurityError');
    const FIREFOX_LOCK = new DOMException('LockManager.request: request() is not allowed in this context', 'SecurityError');
    const refusedRoot = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfs({ space: new StorageRefusedError(FIREFOX) }) });
    for (const refusal of [CHROMIUM, FIREFOX_LOCK]) {
      const locks: SessionLocks = {
        request: async () => {
          throw refusal;
        },
      };
      const error = await holdSessionLock(locks, 'own').then(
        () => undefined,
        (rejected: unknown) => rejected,
      );
      expect(error).toBeInstanceOf(StorageRefusedError);
      expect((error as StorageRefusedError).cause).toBe(refusal);
      const refusedLock = await startDataSession({ token: 'own', locks, opfs: opfs({}) });
      expect(refusedLock.fallbackReason).toBe(refusedRoot.fallbackReason);
      expect(refusedLock.fallbackError).toBe(at(refusal));
      expect(await refusedLock.cleanup).toEqual(await refusedRoot.cleanup);
    }
    // Any other failure of the lock is the browser's error as it is.
    const failure = new DOMException('The lock manager failed.', 'AbortError');
    await expect(
      holdSessionLock(
        {
          request: async () => {
            throw failure;
          },
        },
        'own',
      ),
    ).rejects.toBe(failure);
  });

  it('a cleanup tells a listing that failed from a lock that failed', async () => {
    const listed = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfs({ list: WEBKIT }) });
    expect(listed.fallbackReason).toBeUndefined();
    expect(await listed.cleanup).toEqual({ state: 'unavailable', reason: UNREADABLE_CLEANUP, error: at(WEBKIT) });
    const own = new FakeLocks();
    const locks: SessionLocks = {
      request: async (name, options, callback) => {
        if (options.ifAvailable) throw new DOMException('The lock manager failed.', 'AbortError');
        return own.request(name, options, callback);
      },
    };
    const space = new FakeSpace(['other']);
    const locked = await startDataSession({ token: 'own', locks, opfs: { space: async () => space, open: async () => new MemoryBlockStore() } });
    expect(await locked.cleanup).toEqual({ state: 'unavailable', reason: LOCK_FAILED_CLEANUP, error: 'AbortError: The lock manager failed.' });
  });

  /** navigator.storage whose getDirectory() answers in turn: an error to reject with, or a root. */
  function storage(...answers: unknown[]): { calls: () => number } {
    let calls = 0;
    const handle = (): unknown => ({
      kind: 'directory',
      getDirectoryHandle: async () => handle(),
      removeEntry: async () => undefined,
      entries: async function* () {},
    });
    vi.stubGlobal('navigator', {
      storage: {
        getDirectory: async () => {
          const answer = answers[Math.min(calls++, answers.length - 1)];
          if (answer !== undefined) throw answer;
          return handle();
        },
      },
    });
    return { calls: () => calls };
  }

  it('only a SecurityError of the first getDirectory() is a refusal, and it is not asked again', async () => {
    const refused = storage(FIREFOX);
    const error = await opfsAccess.space().then(
      () => undefined,
      (rejected: unknown) => rejected,
    );
    expect(error).toBeInstanceOf(StorageRefusedError);
    expect((error as StorageRefusedError).cause).toBe(FIREFOX);
    expect(refused.calls()).toBe(1);
    const session = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfsAccess });
    expect(session.fallbackReason).toBe(REFUSED_REASON);
    expect(session.fallbackError).toBe(at(FIREFOX));
  });

  // Review storage-r2 of line WQA's sweep, D5, M1 (2026-11-19): in a normal Firefox or WebKit
  // window whose storage folder could not be written, getDirectory() rejected with the same
  // UnknownError every time, and the page said "as in a private window". WebKit answers its
  // ephemeral sessions with the same error and message, so neither can be told from the other.
  it('a lasting UnknownError of the first getDirectory() is storage that could not be opened, not a refusal', async () => {
    const FIREFOX_FAILING = new DOMException('Could not create actor', 'UnknownError');
    // Chromium's answer when its storage folder cannot be made (a probe, 2026-11-19): asked once.
    const CHROMIUM_FAILING = new DOMException(
      'An operation that depends on state cached in an interface object was made but the state had changed since it was read from disk.',
      'InvalidStateError',
    );
    for (const [failure, calls] of [
      [WEBKIT, 2],
      [FIREFOX_FAILING, 2],
      [CHROMIUM_FAILING, 1],
    ] as const) {
      const failing = storage(failure);
      await expect(opfsAccess.space()).rejects.toBe(failure);
      expect(failing.calls()).toBe(calls);
      const session = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfsAccess });
      expect(session.store.backend).toBe('memory');
      expect(session.fallbackReason).toBe(UNOPENED_REASON);
      expect(session.fallbackError).toBe(at(failure));
      expect(await session.cleanup).toEqual({ state: 'done', removedSessions: 0 });
    }
  });

  it('an UnknownError that passes is not a refusal, and a full storage at the root is full', async () => {
    const passing = storage(WEBKIT, undefined);
    await expect(opfsAccess.space()).resolves.toBeDefined();
    expect(passing.calls()).toBe(2);
    storage(QUOTA);
    const session = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfsAccess });
    expect(session.fallbackReason).toBe(FULL_REASON);
    expect(session.fallbackError).toBe(at(QUOTA));
  });

  it('getDirectory() failing after the storage worked is not a private window (open, reopen)', async () => {
    // space() gets the root; open() then meets UnknownError, or QuotaExceededError, from getDirectory().
    for (const [failure, reason] of [
      [WEBKIT, BROKEN_REASON],
      [QUOTA, FULL_REASON],
    ] as const) {
      storage(undefined, failure);
      const session = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfsAccess });
      expect(session.fallbackReason).toBe(reason);
      expect(session.fallbackError).toBe(at(failure));
    }
  });

  it('keeps the error a developer needs: the browser error under the wrappers, its message too', () => {
    expect(detail(new StorageRefusedError(FIREFOX))).toBe(at(FIREFOX));
    expect(detail(new StorageFullError(undefined, QUOTA))).toBe(at(QUOTA));
    expect(detail(new Error('OPFS returned other bytes than were written'))).toBe('Error: OPFS returned other bytes than were written');
    expect(detail('a string')).toBe('a string');
  });

  it('never throws, for a reason that cannot be read (a revoked Proxy, a getter that throws)', () => {
    const { proxy, revoke } = Proxy.revocable({}, {});
    revoke();
    const nameThrows = Object.defineProperty(new Error('x'), 'name', {
      get: () => {
        throw new Error('getter');
      },
    });
    expect(detail(proxy)).toBe('an error without a message');
    // A name that cannot be read gives "Error", and the message is kept (as failureText does).
    expect(detail(nameThrows)).toBe('Error: x');
  });

  it('falls back to memory, and says why, for a reason that cannot be read (a revoked Proxy) at every step', async () => {
    const { proxy, revoke } = Proxy.revocable({}, {});
    revoke();
    // The root cannot be opened: its reason is read without a throw (the class tests too), and is any other failure.
    const unopened = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfs({ space: proxy }) });
    expect(unopened.store.backend).toBe('memory');
    expect(unopened.fallbackReason).toBe(UNOPENED_REASON);
    expect(unopened.fallbackError).toBe('an error without a message');
    // open() fails twice: the same.
    const broken = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfs({ open: proxy }) });
    expect(broken.fallbackReason).toBe(BROKEN_REASON);
    expect(broken.fallbackError).toBe('an error without a message');
    // Listing the sessions fails with it: the cleanup says so, and the session still opens.
    const listed = await startDataSession({ token: 'own', locks: new FakeLocks(), opfs: opfs({ list: proxy }) });
    expect(listed.store.backend).toBe('memory');
    expect(await listed.cleanup).toEqual({ state: 'unavailable', reason: UNREADABLE_CLEANUP, error: 'an error without a message' });
    // A lock request of the cleanup rejects with it: the cleanup is 'unavailable' (its promise does not reject).
    class RefusingLocks extends FakeLocks {
      override async request(name: string, options: { ifAvailable?: boolean }, callback: (lock: object | null) => Promise<void>) {
        if (name === `${SESSION_LOCK_PREFIX}dead`) throw proxy;
        return super.request(name, options, callback);
      }
    }
    const locked = await startDataSession({
      token: 'own',
      locks: new RefusingLocks(),
      opfs: { space: async () => new FakeSpace(['dead']), open: async () => new MemoryBlockStore() },
    });
    expect(await locked.cleanup).toEqual({ state: 'unavailable', reason: LOCK_FAILED_CLEANUP, error: 'an error without a message' });
  });

  it('no reason quotes the browser or names its mechanisms', () => {
    const reasons = [REFUSED_REASON, FULL_REASON, UNSUPPORTED_REASON, UNRESERVED_REASON, UNOPENED_REASON, BROKEN_REASON];
    const cleanups = [NO_LOCKS_CLEANUP, LOCK_FAILED_CLEANUP, UNREADABLE_CLEANUP];
    for (const reason of [...reasons, ...cleanups]) {
      // A lock as a word: "site data blocked" names no lock.
      expect(reason).not.toMatch(/error|exception|transient|GetDirectory|OPFS|\blocks?\b|API/i);
    }
  });
});
