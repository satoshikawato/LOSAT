// How many inflations (inflater.ts) and scans (scanner.ts) run at once: each holds an instance of the engine, and a tab of
// Chromium has address space for about 124.

/** A number of places, taken in the order of asking: who asks when none is free waits for one. */
export class Places {
  private readonly waiting: Array<() => void> = [];

  constructor(private free: number) {}

  /**
   * Settles once a place is taken; the function that it gives leaves the place (once, however often it is called). Rejects with
   * the reason of `signal` when that is given before: one that waits leaves the queue, and a place handed to it in the meantime
   * goes on to the next who waits.
   */
  async take(signal?: AbortSignal): Promise<() => void> {
    signal?.throwIfAborted();
    if (this.free > 0) this.free--;
    else await this.turn(signal);
    let held = true;
    const leave = () => {
      if (!held) return;
      held = false;
      const next = this.waiting.shift();
      if (next === undefined) this.free++;
      else next();
    };
    if (signal?.aborted === true) {
      leave();
      signal.throwIfAborted();
    }
    return leave;
  }

  /** Settles when a place is handed over; rejects, out of the queue, when `signal` is given first. */
  private turn(signal?: AbortSignal): Promise<void> {
    return new Promise<void>((resolve, reject) => {
      const handed = () => {
        signal?.removeEventListener('abort', given);
        resolve();
      };
      // Only while `handed` waits in the queue: handing the place over removes this listener.
      const given = () => {
        this.waiting.splice(this.waiting.indexOf(handed), 1);
        reject(signal?.reason);
      };
      signal?.addEventListener('abort', given, { once: true });
      this.waiting.push(handed);
    });
  }
}
