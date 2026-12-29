// Input check port (plan §5.4): whether the engine reads an input, and the records it
// reads. The real implementation registers the input with the program's `register`
// (docs/web/abi_v2.md §4) on an instance of the serial reactor, one for each check, dropped at
// its end (in LOSAT Web with the worker of the check, infra/reactor/worker-checker.ts), so the
// verdict and its message are the engine's own (for example "query record 3 (id) has … which is
// not supported by LOSAT's BLASTN"). The application never rebuilds these rules; it shows the
// message and lets the user exclude the record.
import type { FastaReader, RecordKeys } from '../domain/dataset.js';

export type InputCheck =
  /**
   * `readerError`: the reader's error that ends a query's records, the CLI's text; a run reads the
   * records before it and ends with it, as the CLI's query batches do (line WQA's D10, 2026-11-19).
   */
  | { readonly ok: true; readonly records: RecordKeys; readonly readerError?: string }
  | { readonly ok: false; readonly message: string };

/**
 * The bytes of an input, which the engine reads while it registers it (ABI v2 §3 `losat_host.input_read`): at any
 * offset, more than once, a window at a time, so that neither side holds them whole for it. `size` is exact, known before the call.
 */
export interface InputSource {
  readonly size: number;
  /**
   * Fills `into` (the engine's memory, shared or not) with the bytes from `offset` on, all of them inside the input.
   * Synchronous. Its error ends the registration as it was thrown: it is the source's, no verdict on the input.
   */
  read(offset: number, into: Uint8Array): void;
}

export interface InputChecker {
  /** Registers the input, whole or as the engine reads it, with the engine's reader `reader` (its program, role and data loaders). */
  check(reader: FastaReader, input: Uint8Array | InputSource): Promise<InputCheck>;
}
