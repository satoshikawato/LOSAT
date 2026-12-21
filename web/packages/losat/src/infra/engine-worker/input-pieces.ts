// How the bytes of an input go into the engine's memory in pieces (InputPieces, ports/input-check.ts), so that no one holds
// a second copy of the whole input to give it:
// - a run's query and subject go from the page to the Engine worker in pieces, each with a buffer of its own that the
//   message moves, and from each piece into the engine's memory before the next one is taken. The page keeps the input for
//   the next search, so its bytes are copied once here. Posted whole and not moved, an input was copied by the browser in
//   one allocation, which ended the tab in WebKit from about 1.5 GB on (1.2 GB passed, 1.6 GB did not; measured
//   2026-12-21). LOSAT Web takes up to 2.1 GB (web/app/src/domain/dataset.ts, MAX_FASTA_BYTES);
// - the check of an input in the Data worker reads its pieces from the input's file when the engine asks for them
//   (`blobPieces`): read whole first, the input was held once more in the worker, beside the engine's copy, until the next
//   garbage collection (line WPUB-BIGFA, 2026-12-22).
import type { InputPieces } from '../../ports/input-check.js';
import type { BlobReader } from '../reactor/run-directory.js';

/** The most bytes of one piece: 16 MiB. */
export const INPUT_PIECE_BYTES = 16 * 1024 * 1024;

/** The bytes `start` to `end` as the ranges of pieces of at most `pieceBytes`, in order; none for an empty range. */
function* pieceRanges(start: number, end: number, pieceBytes: number): Generator<readonly [number, number]> {
  for (let at = start; at < end; at += pieceBytes) yield [at, Math.min(end, at + pieceBytes)];
}

/** `bytes` as pieces of at most `pieceBytes`, in order: copies, whose buffers a message can move. An empty input has none. */
export function inputPieces(bytes: Uint8Array, pieceBytes: number = INPUT_PIECE_BYTES): Uint8Array[] {
  return Array.from(pieceRanges(0, bytes.length, pieceBytes), ([from, to]) => new Uint8Array(bytes.subarray(from, to)));
}

/**
 * The bytes `start` to `end` of `blob` as pieces of at most `pieceBytes`, in order, each read with `read` when it is asked for
 * (a worker's FileReaderSync, run-directory.ts `fileReaderSync`): no more of the file is held than the piece that is being
 * copied. An empty range has none. A read's error ends the pieces as it was thrown.
 */
export function* blobPieces(blob: Blob, start: number, end: number, read: BlobReader, pieceBytes: number): Generator<Uint8Array> {
  for (const [from, to] of pieceRanges(start, end, pieceBytes)) yield read(blob, from, to);
}

/**
 * The pieces that a message moved here, for the one call that puts them into the engine's memory. The memory of each is given
 * back once the call has copied it (`ArrayBuffer.transfer`; an older browser without it frees it when the message
 * goes), so that the input is not held a second time during the search.
 */
export function takePieces(pieces: readonly Uint8Array[]): InputPieces {
  const size = pieces.reduce((sum, piece) => sum + piece.length, 0);
  return {
    size,
    pieces: (function* () {
      for (const piece of pieces) {
        yield piece;
        (piece.buffer as { transfer?: (size: number) => ArrayBuffer }).transfer?.(0);
      }
    })(),
  };
}
