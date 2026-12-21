// The letters of one record of a run's input, read by the engine's reader: ABI v2 `letters_begin` / `letters_chunk` /
// `letters_end` (docs/web/abi_v2.md §4, §5, §9; version 20). LOSAT Web extracts sequences with it, so that no other code
// reads FASTA letters. The real implementation is the adapter's serial reactor (infra/reactor/letters.ts).
import type { FastaReader } from '../domain/dataset.js';

export interface LettersRequest {
  /** The reader of the run's input, as `RecordScanner.scan` takes it. */
  readonly reader: FastaReader;
  /** Which record of the bytes to read, from 0 (`RecordReading.record`). */
  readonly record: number;
  /** The record's length (`RecordKey.length`). */
  readonly length: number;
}

export interface RecordLetterReader {
  /**
   * The record's letters in order as the reader stores them (upper case, `T` for `U` in a nucleotide input, the `N` or `X`
   * of a `>?` gap line), in chunks whose bytes are the caller's own. `chunks` are the bytes that `recordReading` names, in
   * parts of any size; they are read only as far as the record goes. Rejects when the number of letters is not `length`,
   * or in the reader's words; the caller then drops the letters that it has.
   */
  letters(request: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncIterable<Uint8Array>;
}
