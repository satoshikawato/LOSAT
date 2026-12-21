// The letters of records of a run's input, read by the engine's reader: ABI v2 `letters_begin` / `letters_chunk` /
// `letters_end` (docs/web/abi_v2.md §4, §5; version 20). LOSAT Web extracts sequences with it, so that no other code
// reads FASTA letters. The real implementation is the adapter's serial reactor (infra/reactor/letters.ts).
import type { FastaReader } from '../domain/dataset.js';

export interface LettersRequest {
  /** The reader of the run's input, as `RecordScanner.scan` takes it. */
  readonly reader: FastaReader;
  /** The records to read, each `record` above the one before it. */
  readonly records: readonly {
    /** Which record of the bytes it is, from 0 (`RecordReading.records`). */
    readonly record: number;
    /** The record's length (`RecordKey.length`). */
    readonly length: number;
  }[];
}

/** Letters of one record of a request. */
export interface RecordLetters {
  readonly record: number;
  /** ASCII; the bytes are the caller's own. */
  readonly letters: Uint8Array;
}

export interface RecordLetterReader {
  /**
   * The letters of the records as the reader stores them (upper case, `T` for `U` in a nucleotide input, the `N` or `X` of a
   * `>?` gap line): a record's in order, in one part or more, before the next record's; a record of length 0 has no part.
   * `chunks` are the bytes that `recordReadings` names, in parts of any size; they are read once, only as far as the last
   * record goes. What one chunk gives is held at once: all letters of a `>?` gap line, however short the line is. Rejects when
   * a record has another number of letters than its `length`, or in the reader's words; the caller then drops the letters that it has.
   */
  letters(request: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncIterable<RecordLetters>;
}
