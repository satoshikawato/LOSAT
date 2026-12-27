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
 * has its place before the scan asks for one), so neither keeps the other waiting for good. As MAX_INFLATIONS (inflater.ts), it
 * keeps the instances of a tab within its address space (places.ts); it does not keep memory down, so no input waits while
 * fewer than MAX_SCANS are read (line WPUB, 2026-12-22, rule of 2026-11-05: memory is not bought with time; 2 at once was
 * rejected, under which an input pasted beside 2 long reads waited for one of them to end).
 *
 * Memory: an ordinary input's instance stays at a few MiB (3.9 MiB at its start, and about 330 bytes a record). In the worst
 * case, an input of millions of records, a scan in Chromium holds its instance's 4 GiB and about 1 GB of copies of its answer
 * (up to Chromium's string limit); Firefox and WebKit keep answers past that limit, so there the copies can be 2 to 3 GB
 * beyond the instance (0.9 GB of 5.6 million reads: largest page process 12.8 GB in Firefox, 16.4 GB in WebKit). MAX_SCANS
 * such inputs read at once hold MAX_SCANS times as much (on one shared instance, which the scans had before, 4 GiB in all).
 * The answer given in parts would lower this without a wait (line WPUB-DB-READ, item WPUB-DBREAD-COLS).
 */
export const MAX_SCANS = 8;

export class ReactorScanner implements RecordScanner {
  private readonly places = new Places(MAX_SCANS);

  /** `instantiate` opens an instance of the serial module for each scan. */
  constructor(private readonly instantiate: () => Promise<ReactorAbi>) {}

  async scan(reader: FastaReader, chunks: AsyncIterable<Uint8Array>, signal?: AbortSignal): Promise<ScanResponse> {
    // Before the place, which only the `finally` below gives back.
    const iterator = chunks[Symbol.asyncIterator]();
    let leave: (() => void) | undefined;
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
      // A read that is stopped while it waits for its place leaves the queue.
      leave = await this.places.take(signal);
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
      leave?.();
    }
  }
}
