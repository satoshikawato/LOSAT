// The words of a failure: the name and message that a page shows, or a worker posts, for whatever a call threw or a
// promise rejected with. One owner (line WQA's D49b, review r2, 2026-12-04) for the engine's faults and file read
// errors (reactor/abi.ts), the threaded engine's reasons (engine-worker/runtime.ts), the Data worker's answers (web/app
// rpc.ts) and the failures of runs (web/app data-service.ts), so that a failure path that reports a reason cannot
// itself throw.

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
