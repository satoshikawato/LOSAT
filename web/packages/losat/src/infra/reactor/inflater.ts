// The inflation of the adapter's serial reactor (ABI v2 `inflate_begin` / `inflate_chunk` /
// `inflate_end`, docs/web/abi_v2.md §4, §5, §9): the FileInflater of the Data worker. The
// engine names the compression and the plain name, inflates with the command line's decoders,
// and a failure is the command line's sentence.
//
// Each inflation runs on an instance of its own, opened for that file and dropped when the
// inflation ends (end, cancel, error or trap): what the decoders grow in the linear memory (a
// zstd window of up to 128 MiB, with the buffers of the file's slices) cannot be given back
// while the instance lives, so it goes with the instance and not into the session's shared one.
// At most MAX_INFLATIONS run at once, and further files wait for their turn: a tab of Chromium has address space for about
// 124 instances, and of more files given together each one after those could not be read (line WPUB, 2026-12-21).
import type { Compression, FileInflater, InflatedSink, Inflation } from '../../ports/inflate.js';
import type { BegunInflation, ReactorAbi } from './abi.js';

/** The most inflations at once. They share one thread, so more would not end sooner, and each may hold a window of 128 MiB. */
export const MAX_INFLATIONS = 8;

export class ReactorInflater implements FileInflater {
  private readonly places = new Places(MAX_INFLATIONS);

  /**
   * `shared` is the session's instance (the scanner's and the checker's too); it only reads the
   * engine's name rule, so that a plain name opens no instance. `instantiate` opens a new
   * instance of the serial module; each inflation takes one, and its place among MAX_INFLATIONS until it ends.
   */
  constructor(
    private readonly shared: () => Promise<ReactorAbi>,
    private readonly instantiate: () => Promise<ReactorAbi>,
  ) {}

  async open(name: string, sink: InflatedSink): Promise<Inflation | undefined> {
    if (!(await this.named(name))) return undefined;
    const leave = await this.places.take();
    try {
      const abi = await this.instantiate();
      const begun = abi.inflateBegin(name);
      if (begun !== undefined) return new ReactorInflation(abi, begun, sink, leave);
    } catch (error) {
      leave();
      throw error;
    }
    // Not reached: the engine named the file a moment ago, and the same name gives an inflation again.
    leave();
    return undefined;
  }

  /** Whether the engine's rule names the file as compressed: `inflate_begin` returns a handle. */
  private async named(name: string): Promise<boolean> {
    const abi = await this.shared();
    const begun = abi.inflateBegin(name);
    if (begun === undefined) return false;
    try {
      // Nothing was pushed: the end of an empty file fails with its sentence, which is not asked here.
      abi.inflateEnd(begun.handle, () => undefined);
    } catch {
      // The inflation is dropped whatever its outcome (§4).
    }
    return true;
  }
}

/** A number of places, taken in the order of asking: who asks when none is free waits for one. */
class Places {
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

/**
 * One inflation, alone on the instance that began it. The instance is let go when the inflation
 * ends, fails or is cancelled (a trap ends it with the instance), so that the memory it grew is
 * collected with it.
 */
class ReactorInflation implements Inflation {
  readonly compression: Compression;
  readonly plainName: string;
  private readonly handle: number;
  private abi: ReactorAbi | undefined;

  constructor(
    abi: ReactorAbi,
    begun: BegunInflation,
    private readonly sink: InflatedSink,
    private readonly leave: () => void,
  ) {
    this.abi = abi;
    this.handle = begun.handle;
    this.compression = begun.compression;
    this.plainName = begun.plainName;
  }

  async push(bytes: Uint8Array): Promise<void> {
    if (this.abi === undefined) throw new Error('the inflation has ended');
    try {
      this.abi.inflateChunk(this.handle, bytes, this.sink);
    } catch (error) {
      // The engine drops an inflation that fails.
      this.letGo();
      throw error;
    }
  }

  async end(): Promise<void> {
    const abi = this.abi;
    if (abi === undefined) throw new Error('the inflation has ended');
    // `inflate_end` drops the inflation whatever its outcome.
    this.letGo();
    abi.inflateEnd(this.handle, this.sink);
  }

  /** Lets the instance and the place of the inflation go: no call is made on it but the one under way. */
  private letGo(): void {
    this.abi = undefined;
    this.leave();
  }

  async cancel(): Promise<void> {
    const abi = this.abi;
    if (abi === undefined) return;
    this.letGo();
    if (abi.stoppedBy !== undefined) return;
    try {
      abi.inflateEnd(this.handle, () => undefined);
    } catch {
      // A file read only in part fails to end; the reason it stopped is the one to report.
    }
  }
}
