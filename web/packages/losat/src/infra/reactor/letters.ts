// The letters of records from the adapter's serial reactor (ABI v2 `letters_begin` / `letters_chunk` / `letters_end`,
// docs/web/abi_v2.md §4, §5; version 20): the RecordLetterReader of the Data worker. A failure is the reader's error text.
import type { LettersRequest, RecordLetterReader, RecordLetters } from '../../ports/letters.js';
import type { ReactorAbi } from './abi.js';

export class ReactorLetterReader implements RecordLetterReader {
  /** `reactor` gives the session's shared instance (`reopening`), as the scanner takes it. */
  constructor(private readonly reactor: () => Promise<ReactorAbi>) {}

  async *letters({ reader, records }: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<RecordLetters, void, void> {
    const abi = await this.reactor();
    const reading = abi.lettersBegin(reader, records.map(({ record }) => record));
    let parts: RecordLetters[] = [];
    /** The record of `records` whose letters come, and how many of them came. */
    let at = 0;
    let count = 0;
    /** The first record with another number of letters than its length. An error thrown inside the engine's call would stop the instance. */
    let wrong: string | undefined;
    // The engine's bytes are valid only during the call. Letters past a record's length are counted, not kept: a gap line
    // may give 2,147,483,647 of them in one call.
    const keep = (record: number, letters: Uint8Array) => {
      endBefore(record);
      const wanted = records[at];
      if (wanted?.record !== record) {
        wrong ??= `the engine read letters of record ${record}, which are not wanted`;
        return;
      }
      const { length } = wanted;
      count += letters.length;
      if (count <= length) parts.push({ record, letters: letters.slice() });
      else wrong ??= `the engine read at least ${count} letters in a record of ${length}`;
    };
    /** The records before `record` have all their letters. */
    const endBefore = (record: number) => {
      for (; at < records.length && records[at]!.record < record; at++, count = 0) {
        const { length } = records[at]!;
        if (count !== length) wrong ??= `the engine read ${count} letters in a record of ${length}`;
      }
    };
    const checked = () => {
      if (wrong !== undefined) throw new Error(wrong);
      const ready = parts;
      parts = [];
      return ready;
    };
    let open = true;
    try {
      for await (const chunk of chunks) {
        let ended: boolean;
        try {
          ended = abi.lettersChunk(reading, chunk, keep);
        } catch (error) {
          // The engine drops a reading that fails.
          open = false;
          throw error;
        }
        if (ended) break;
        yield* checked();
      }
      open = false;
      abi.lettersEnd(reading, keep);
      endBefore(Infinity);
      yield* checked();
    } finally {
      // A reading that stops early (the caller's break, an error of `chunks`) still leaves the engine.
      if (open && abi.stoppedBy === undefined) {
        try {
          abi.lettersEnd(reading, () => undefined);
        } catch {
          // The reading was cut short on purpose, or the error that stopped it is the one to report.
        }
      }
    }
  }
}
