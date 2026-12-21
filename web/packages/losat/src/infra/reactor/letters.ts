// The letters of one record from the adapter's serial reactor (ABI v2 `letters_begin` / `letters_chunk` / `letters_end`,
// docs/web/abi_v2.md §4, §9; version 20): the RecordLetterReader of the Data worker. A failure is the reader's error text.
import type { LettersRequest, RecordLetterReader } from '../../ports/letters.js';
import type { ReactorAbi } from './abi.js';

export class ReactorLetterReader implements RecordLetterReader {
  /** `reactor` gives the session's shared instance (`reopening`), as the scanner takes it. */
  constructor(private readonly reactor: () => Promise<ReactorAbi>) {}

  async *letters(request: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<Uint8Array, void, void> {
    const { reader, record, length } = request;
    const abi = await this.reactor();
    const reading = abi.lettersBegin(reader, record);
    let count = 0;
    let parts: Uint8Array[] = [];
    // The engine's bytes are valid only during the call. Letters past `length` are counted, not kept: a gap line may give
    // 2,147,483,647 of them in one call.
    const keep = (bytes: Uint8Array) => {
      count += bytes.length;
      if (count <= length) parts.push(bytes.slice());
    };
    const checkCount = () => {
      if (count > length) throw new Error(`the engine read at least ${count} letters in a record of ${length}`);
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
        checkCount();
        const ready = parts;
        parts = [];
        yield* ready;
        if (ended) break;
      }
      open = false;
      const total = abi.lettersEnd(reading, keep);
      checkCount();
      if (total !== length || count !== length) throw new Error(`the engine read ${count} letters in a record of ${length}`);
      yield* parts;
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
