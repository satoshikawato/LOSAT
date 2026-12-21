// The index scan of the adapter's serial reactor (ABI v2 `scan_begin` / `scan_chunk` /
// `scan_end`, docs/web/abi_v2.md §4, §9; plan TD-8): the RecordScanner of the Data worker.
// The response is the *scan* JSON as the adapter writes it, and a failure is the parser's
// error text.
//
// Each scan runs on an instance of its own, dropped when it ends, as each inflation and each check does (inflater.ts,
// checker.ts). On one instance the scans that run together shared its 4 GiB: an input of too many records stopped the instance
// under the others, which failed with it, and two that each fit did not fit together (line WPUB, 2026-12-22).
import type { FastaReader } from '../../domain/dataset.js';
import type { RecordScanner, ScanResponse } from '../../ports/scan.js';
import type { ReactorAbi } from './abi.js';
import { openInstance } from './instance.js';
import { Places } from './places.js';

/**
 * The most scans at once; further ones wait for their turn. A scan never waits for an inflation to begin (the one it reads from
 * has its place before the scan asks for one), so neither keeps the other waiting for good.
 *
 * Memory: an ordinary input's instance stays at the module's 3.9 MiB, but one scan may grow its instance to 4 GiB and hold up to
 * about 1 GB of copies of its answer (an input of records up to Chromium's string limit), so the scans of a tab hold at most
 * MAX_SCANS × about 5 GB (on one shared instance, which the scans had before, 4 GiB in all). The scans run on one thread, so 2 already
 * overlap the reading with the scanning: 250 files opened at once were read about as fast as with 8 (Chromium, line WPUB,
 * 2026-12-22; files of 200 bytes, median of 12 runs, 6.49 s against 6.00 s; `.gz` files, median of 6, 5.80 s against 6.46 s).
 * The cost: an input pasted while MAX_SCANS long reads run (a compressed genome takes tens of seconds) waits until one of them ends.
 */
export const MAX_SCANS = 2;

export class ReactorScanner implements RecordScanner {
  private readonly places = new Places(MAX_SCANS);

  /** `instantiate` opens an instance of the serial module for each scan. */
  constructor(private readonly instantiate: () => Promise<ReactorAbi>) {}

  async scan(reader: FastaReader, chunks: AsyncIterable<Uint8Array>): Promise<ScanResponse> {
    // Before the place, which only the `finally` below gives back.
    const iterator = chunks[Symbol.asyncIterator]();
    const leave = await this.places.take();
    /** The chunks ended. A scan that stops before lets them go (`return`), as `for await` does. */
    let ended = false;
    const next = async (): Promise<IteratorResult<Uint8Array>> => {
      // A `next` that fails ends them too.
      ended = true;
      const result = await iterator.next();
      ended = result.done === true;
      return result;
    };
    try {
      // The first chunk comes before the instance: a read that was stopped while it waited for its place opens none.
      let chunk = await next();
      const abi = await openInstance(this.instantiate);
      const scanner = abi.scanBegin(reader);
      for (; chunk.done !== true; chunk = await next()) abi.scanChunk(scanner, chunk.value);
      // A scan that stops before this goes with its instance: its end would make the whole answer first.
      return abi.scanEnd(scanner) as ScanResponse;
    } catch (error) {
      if (!ended) {
        try {
          await iterator.return?.();
        } catch {
          // The scan's own error is the one reported.
        }
      }
      throw error;
    } finally {
      leave();
    }
  }
}
