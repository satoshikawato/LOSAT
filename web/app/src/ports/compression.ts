// Compression port: session files are gzip (design §12.2), written and read with the browser's CompressionStream and
// DecompressionStream, without a dependency. Both directions stream: neither holds a whole file.
export interface Compression {
  /**
   * The gzip data of `blocks`, in order, in pieces of about 1 MiB. `blocks` is read as the pieces are taken, and its
   * failure is thrown; leaving the iteration early ends `blocks`.
   */
  gzip(blocks: AsyncIterable<Uint8Array>): AsyncIterable<Uint8Array>;
  /**
   * The bytes that a gzip file holds, in order. It throws when the gzip data is damaged or cut short (often only at its
   * end, where the checksum is); leaving the iteration early stops reading the file, whatever it would still inflate to. So does
   * `signal`, also while a read of the file does not answer; the iteration then throws its reason.
   */
  gunzip(file: Blob, signal?: AbortSignal): AsyncIterable<Uint8Array>;
}
