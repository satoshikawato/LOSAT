// How many inflations (inflater.ts) and scans (scanner.ts) run at once: each holds an instance of the engine, and a tab of
// Chromium has address space for about 124.

/** A number of places, taken in the order of asking: who asks when none is free waits for one. */
export class Places {
  private readonly waiting: Array<() => void> = [];

  constructor(private free: number) {}

  /** Settles once a place is taken; the function that it gives leaves the place (once, however often it is called). */
  async take(): Promise<() => void> {
    if (this.free > 0) this.free--;
    else await new Promise<void>((resolve) => this.waiting.push(resolve));
    let held = true;
    return () => {
      if (!held) return;
      held = false;
      const next = this.waiting.shift();
      if (next === undefined) this.free++;
      else next();
    };
  }
}
