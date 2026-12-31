// A call that a Cancel ends for its caller. A module of its own: the page's first code and the Data worker use it, residues.ts loads later.

/**
 * What `call` answers, unless `signal` is aborted first: then it rejects at once with the signal's reason, since the call (of
 * the Data worker, of the network) may answer much later, and its answer is ignored.
 */
export async function untilAborted<T>(call: Promise<T>, signal: AbortSignal | undefined): Promise<T> {
  if (signal === undefined) return call;
  let abort!: () => void;
  const aborted = new Promise<never>((_, reject) => {
    abort = () => reject(signal.reason as Error);
    if (signal.aborted) abort();
    else signal.addEventListener('abort', abort, { once: true });
  });
  try {
    return await Promise.race([aborted, call]);
  } finally {
    signal.removeEventListener('abort', abort);
  }
}
