// Input check port (plan §5.4): whether the engine reads an input, and the records it
// reads. The real implementation registers the bytes with the program's `register`
// (docs/web/abi_v2.md §4) on an instance of the serial reactor in the Data worker, one for
// each check, dropped at its end, so the verdict and its message are the engine's own (for
// example "query record 3 (id) has … which is not supported by LOSAT's BLASTN"). The
// application never rebuilds these rules; it shows the message and lets the user exclude the record.
import type { FastaReader, RecordKey } from '../domain/dataset.js';

export type InputCheck =
  /**
   * `readerError`: the reader's error that ends a query's records, the CLI's text; a run reads the
   * records before it and ends with it, as the CLI's query batches do (line WQA's D10, 2026-11-19).
   */
  | { readonly ok: true; readonly records: readonly RecordKey[]; readonly readerError?: string }
  | { readonly ok: false; readonly message: string };

/**
 * The bytes of an input in pieces that follow each other, each copied into the engine's memory before the next one is asked
 * for, so that the caller need not hold the input whole: at most `size` bytes in all, the engine's memory taken for them, of
 * which the engine reads those that the pieces held. An error of the pieces (a read of the file that they come from) is the
 * caller's: it ends the call as it was thrown, before the engine reads anything. A run's pieces are all there when the call
 * starts (`Iterable`: moved to the Engine worker); a check's come as they are read from the input's file (`AsyncIterable`).
 */
export interface InputPieces<Pieces extends Iterable<Uint8Array> | AsyncIterable<Uint8Array> = Iterable<Uint8Array>> {
  readonly size: number;
  readonly pieces: Pieces;
}

export interface InputChecker {
  /**
   * Registers the input, whole or in pieces read as the engine takes them, with the engine's reader `reader` (its program,
   * role and data loaders).
   */
  check(reader: FastaReader, input: Uint8Array | InputPieces<AsyncIterable<Uint8Array>>): Promise<InputCheck>;
}
