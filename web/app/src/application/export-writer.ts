// The writer of the exports (design §12.1): what makes a file hands it text and bytes in the order of the file, and it
// writes them to the download's sink in blocks of about 1 MiB, so that no export holds its whole file in memory. A
// failure at any point aborts the sink, so a partial file is never saved. Text is encoded into the block as it comes.
import type { Downloader, ExportSink } from '../ports/download';

/** The bytes of a block, about: few blocks, and little held at once. */
export const BLOCK_BYTES = 1 << 20;

const encoder = new TextEncoder();

export class ExportWriter {
  /** The block being filled; the sink keeps none of it once its write settles. */
  private readonly block: Uint8Array;
  private filled = 0;
  private bytesWritten = 0;

  constructor(
    private readonly sink: ExportSink,
    private readonly blockBytes = BLOCK_BYTES,
  ) {
    // Room for a block that is not yet full and, in UTF-8 (at most 3 bytes for a UTF-16 unit), some text more.
    this.block = new Uint8Array(3 * blockBytes + 4);
  }

  /** Bytes written to the sink so far. */
  get written(): number {
    return this.bytesWritten;
  }

  /** Appends text (UTF-8 in the file). */
  async text(text: string): Promise<void> {
    let rest = this.put(text);
    while (rest !== '') {
      await this.flush();
      rest = this.put(rest);
    }
    if (this.filled >= this.blockBytes) await this.flush();
  }

  /** Appends bytes as they are: into the block, or for a block or more of them as one write of their own. */
  async bytes(bytes: Uint8Array): Promise<void> {
    if (bytes.length >= this.blockBytes) {
      await this.flush();
      await this.sink.write(bytes);
      this.bytesWritten += bytes.length;
      return;
    }
    this.block.set(bytes, this.filled);
    this.filled += bytes.length;
    if (this.filled >= this.blockBytes) await this.flush();
  }

  /** Writes what the block holds. */
  async flush(): Promise<void> {
    if (this.filled === 0) return;
    await this.sink.write(this.block.subarray(0, this.filled));
    this.bytesWritten += this.filled;
    this.filled = 0;
  }

  /** Encodes as much of `text` as the block has room for; returns the rest. */
  private put(text: string): string {
    const { read, written } = encoder.encodeInto(text, this.block.subarray(this.filled));
    this.filled += written;
    return read < text.length ? text.slice(read) : '';
  }
}

/**
 * Writes one file through `write` and saves it. A failure of `write` (or of the sink) aborts the file, so nothing is
 * saved, and is thrown again. Resolves with the file's length in bytes.
 */
export async function writeFile(
  downloader: Pick<Downloader, 'open'>,
  fileName: string,
  mimeType: string,
  write: (writer: ExportWriter) => Promise<void>,
): Promise<number> {
  const sink = downloader.open(fileName, mimeType);
  try {
    const writer = new ExportWriter(sink);
    await write(writer);
    await writer.flush();
    await sink.close();
    return writer.written;
  } catch (error) {
    sink.abort();
    throw error;
  }
}
