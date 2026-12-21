// The stores of saved copies (the Example sets in examples/, the WindowMasker counts in windowmasker/) keep copies only
// where the working session keeps its data in OPFS (session.ts), and fall back with it to a store that keeps nothing.
// They open once the session has reached the storage (its lock, then tmp/), in parallel with the check of the session's
// own directory, which took up to 2.8 s of a 5.4 s start in Firefox on a busy machine (line WUX, 2026-12-09). Until that
// check has ended, a look-up that finds nothing answers at once, because a store that keeps nothing gives the same
// answer; a look-up that finds a copy, or fails, and every change wait for the check, and a session that falls back
// answers them from the store that keeps nothing. No answer is given that the session's start could still contradict.
// Before the check, the storage changes only as reaching it does: opening a store creates its directory where there is
// none, as reaching the storage creates tmp/. The one change a look-up makes, the counts' deletion of an interrupted
// copy made in the browser (counts-store.ts, readCounts), waits for the check as well (`kept`), and a session that falls
// back deletes nothing.
import type { DataSession } from './session';

/** The steps of the session's start that the stores follow (session.ts, DataSessionStart). */
export interface SavedStoreSession {
  /** Whether the session reached the site's storage: its lock is held and tmp/ opened. */
  readonly reached: Promise<boolean>;
  /** The session, which keeps its data in OPFS unless it has a fallbackReason. */
  readonly session: Promise<Pick<DataSession, 'fallbackReason'>>;
}

type Method = (...args: never[]) => Promise<unknown>;

/**
 * The store of saved copies of a session: `open(kept)` once the session has reached the storage, `none` (a store that
 * keeps nothing) where it has not, where `open` fails, or once the session falls back. `kept` settles when the check has
 * ended: true where the session keeps its data in OPFS (its store answers from then on), false where it falls back.
 * `methods` are the store's methods; `lookups` those of them that are asked before the check: they change nothing
 * before `kept` is true, and their answer where nothing is saved is undefined or no entries.
 */
export function savedStore<S extends { [K in M]: Method }, M extends keyof S & string>(
  start: SavedStoreSession,
  open: (kept: Promise<boolean>) => Promise<S>,
  none: S,
  methods: readonly M[],
  lookups: readonly M[],
): Promise<Pick<S, M>> {
  return start.reached.then(async (reached) => {
    // A session that did not reach the storage has fallen back; it settles at once, and a start that failed is the answer.
    if (!reached) return start.session.then(() => none);
    const kept = start.session.then((session) => session.fallbackReason === undefined);
    // A start that failed is the answer of the calls (`settled`), not an unhandled rejection.
    kept.catch(() => undefined);
    let opened: S;
    try {
      opened = await open(kept);
    } catch {
      return start.session.then(() => none);
    }
    const settled = kept.then((keeps) => (keeps ? opened : none));
    let final: S | undefined;
    settled.then(
      (store) => (final = store),
      () => undefined,
    );
    const answer = async (method: M, args: never[]): Promise<unknown> => {
      if (final !== undefined) return final[method](...args);
      if (lookups.includes(method)) {
        const early = await opened[method](...args).then(
          (found) => ({ found }),
          () => undefined,
        );
        if (early !== undefined && nothing(early.found)) return early.found;
      }
      return (await settled)[method](...args);
    };
    return Object.fromEntries(methods.map((method) => [method, (...args: never[]) => answer(method, args)])) as Pick<S, M>;
  });
}

/** A look-up's answer where nothing is saved, as a store that keeps nothing gives it: undefined, or no entries. */
function nothing(found: unknown): boolean {
  return found === undefined || (Array.isArray(found) && found.length === 0);
}
