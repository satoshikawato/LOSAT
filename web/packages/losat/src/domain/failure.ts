// The words of a failure: the name and message that a page shows, or a worker posts, for whatever a call threw or a
// promise rejected with. One owner (line WQA's D49b, reviews r2 and r3, 2026-12-04) for every read of a reason in web/
// (the engine's faults and file read errors, the threaded engine's reasons, the Data worker's answers, the failures of
// runs, the application's and the pages' messages), so that a failure path that reports a reason cannot itself throw.
// The lint rule `no-restricted-syntax` of web/app and web/packages/losat flags a new `x instanceof Error ? x.message : ...`
// and a new `x instanceof Error ? x : ...` (the identity form: toError).

/** The message of a failure whose reason cannot be read. */
export const UNREADABLE_FAILURE = 'an error without a message';

/** The name and message of a failure, as plain strings. */
export interface FailureText {
  readonly name: string;
  readonly message: string;
}

/**
 * The name and message of `error`, read once: an Error's own, else "Error" and the reason's string form. Never throws:
 * a reason whose `instanceof`, `name` or `message` getter or string form throws (a revoked Proxy, a getter that
 * throws, an object without a prototype) gives "Error" and UNREADABLE_FAILURE.
 */
export function failureText(error: unknown): FailureText {
  try {
    return error instanceof Error
      ? { name: String(error.name), message: String(error.message) }
      : { name: 'Error', message: String(error) };
  } catch {
    return { name: 'Error', message: UNREADABLE_FAILURE };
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
