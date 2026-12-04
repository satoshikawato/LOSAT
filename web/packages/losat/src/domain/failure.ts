// The words of a failure: the name and message that a page shows, or a worker posts, for whatever a call threw or a
// promise rejected with. One owner (line WQA's D49b, review of PR #1899 and its follow-up reviews, 2026-12-04) for every
// read of a reason in web/ (the engine's faults and file read errors, the threaded engine's reasons, the Data worker's
// answers, the failures of runs, the application's and the pages' messages), so that a failure path that reports a
// reason cannot itself throw. The lint rule `no-restricted-syntax` of web/app and web/packages/losat flags a new
// `x instanceof Error ? x.message : ...`, a new `x instanceof Error ? x : ...` (the identity form: toError) and a new
// read of a name behind `x instanceof Error` (`x instanceof Error && x.name ...`, `x instanceof Error ? x.name : ...`).

/** The message of a failure whose reason cannot be read. */
export const UNREADABLE_FAILURE = 'an error without a message';

/** The name and message of a failure, as plain strings. */
export interface FailureText {
  readonly name: string;
  readonly message: string;
}

/**
 * The name and message of `error`, each read on its own: an Error's own, else "Error" and the reason's string form.
 * Never throws: each field that cannot be read gives its fallback ("Error" for the name, UNREADABLE_FAILURE for the
 * message), so an Error whose name getter throws keeps its message and one whose message getter throws keeps its name;
 * a reason whose `instanceof` or string form throws (a revoked Proxy, an object without a prototype) gives both.
 */
export function failureText(error: unknown): FailureText {
  let isError: boolean;
  try {
    isError = error instanceof Error;
  } catch {
    return { name: 'Error', message: UNREADABLE_FAILURE };
  }
  if (!isError) return { name: 'Error', message: failureString(error) };
  return {
    name: readString(() => (error as Error).name, 'Error'),
    message: readString(() => (error as Error).message, UNREADABLE_FAILURE),
  };
}

/** `String(error)` ("Name: message" for an Error), or UNREADABLE_FAILURE when its string form throws. */
export function failureString(error: unknown): string {
  return readString(() => error, UNREADABLE_FAILURE);
}

/** The `name` of a reason that is an object or a function, else undefined; never throws (a revoked Proxy, a getter that throws). */
export function failureName(error: unknown): unknown {
  try {
    return (typeof error === 'object' && error !== null) || typeof error === 'function'
      ? (error as { name?: unknown }).name
      : undefined;
  } catch {
    return undefined;
  }
}

/** `error instanceof type`, or false when the test throws (a revoked Proxy has no prototype to read). */
export function isInstanceOf<T>(error: unknown, type: abstract new (...args: never[]) => T): error is T {
  try {
    return error instanceof type;
  } catch {
    return false;
  }
}

function readString(read: () => unknown, fallback: string): string {
  try {
    return String(read());
  } catch {
    return fallback;
  }
}

/**
 * `reason` as an Error: itself when it is one, else an Error with `failureText`'s message. Never throws, also for a reason
 * whose `instanceof` throws (a revoked Proxy) or that has no string form (an object without a prototype).
 */
export function toError(reason: unknown): Error {
  try {
    if (reason instanceof Error) return reason;
  } catch {
    // A revoked Proxy: not an Error, and failureText gives its fixed words.
  }
  return new Error(failureText(reason).message);
}
