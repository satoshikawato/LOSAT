// The letters of one record of a run input, read by the engine's reader. The two interfaces are those of the package's
// port `losat/ports` letters.ts (ABI version 20, `letters_begin` / `letters_chunk` / `letters_end`), which replaces this
// file when it is on this branch.
import type { FastaReader } from 'losat/domain';

export interface LettersRequest {
  /** The reader of the run's input, as `RecordScanner.scan` takes it. */
  readonly reader: FastaReader;
  /** Which record of the bytes to read, from 0. */
  readonly record: number;
  /** The record's length (`RecordKey.length`). */
  readonly length: number;
}

export interface RecordLetterReader {
  /**
   * The record's stored letters in order, ASCII upper case, in chunks whose bytes are the caller's own. Rejects when
   * their number is not `length`, or in the reader's words.
   */
  letters(request: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncIterable<Uint8Array>;
}
