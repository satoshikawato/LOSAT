// The Compression port with the browser's CompressionStream and DecompressionStream ('gzip'; Chromium 80, Firefox 113,
// Safari 16.4), which Node also has for the unit tests.
import type { Compression } from '../../ports/compression';
import { concatBytes } from '../bytes';

/** Compressed bytes are handed on in pieces of about this size: the stream's own chunks are tens of kB. */
const OUT_BYTES = 1024 * 1024;
/**
 * Bytes handed to the compressor at once. It compresses on the page's thread, a whole write at a time: a write of 8 MiB
 * held the page for 100-450 ms, a piece of 256 KiB takes a few milliseconds, and the page may draw between two pieces.
 */
const IN_BYTES = 256 * 1024;

/** Settles in a task of its own, so that the page can draw first; unlike a timer, it is never held back 4 ms. */
function nextTask(): Promise<void> {
  return new Promise((resolve) => {
    const { port1, port2 } = new MessageChannel();
    port1.onmessage = () => {
      port1.close();
      resolve();
    };
    port2.postMessage(undefined);
  });
}

export const browserCompression: Compression = {
  async *gzip(blocks) {
    const stream = new CompressionStream('gzip');
    const writer = stream.writable.getWriter();
    const reader = stream.readable.getReader();
    let failure: { readonly error: unknown } | undefined;
    const feeding = (async () => {
      try {
        for await (const block of blocks) {
          for (let at = 0; at < block.length; at += IN_BYTES) {
            await nextTask();
            // A copy: a stream may keep a chunk after its write settles (Node's does), and the caller may use its block again.
            await writer.write(block.slice(at, at + IN_BYTES));
          }
        }
        await writer.close();
      } catch (error) {
        failure = { error };
        await writer.abort(error).catch(() => undefined);
      }
    })();
    try {
      let parts: Uint8Array[] = [];
      let held = 0;
      for (;;) {
        const { done, value } = await reader.read();
        if (!done) {
          parts.push(value);
          held += value.length;
        }
        if ((done || held >= OUT_BYTES) && held > 0) {
          const piece = concatBytes(parts);
          parts = [];
          held = 0;
          yield piece;
        }
        if (done) break;
      }
      await feeding;
    } catch (error) {
      // The error of `blocks`, which the stream gives as its own.
      throw failure === undefined ? error : failure.error;
    } finally {
      // An iteration that stopped early: the next write fails, which ends `blocks`.
      await reader.cancel().catch(() => undefined);
      await feeding;
    }
  },
  async *gunzip(file) {
    const reader = file.stream().pipeThrough(new DecompressionStream('gzip')).getReader();
    try {
      for (;;) {
        const { done, value } = await reader.read();
        if (done) return;
        yield value;
      }
    } finally {
      // An iteration that stopped early (a refused file) stops reading it.
      await reader.cancel().catch(() => undefined);
    }
  },
};
