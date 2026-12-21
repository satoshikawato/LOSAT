// How the bytes of a run's query and subject go from the page to the Engine worker: in pieces, each with a buffer of its
// own that the message moves, and from each piece into the engine's memory before the next one is taken. The page keeps the
// input for the next search, so its bytes are copied once here. Posted whole and not moved, an input was copied by the
// browser in one allocation, which ended the tab: in WebKit from about 1.5 GB on, in Chromium at 2^31 - 2 MiB, the largest input
// that LOSAT Web takes (web/app/src/domain/dataset.ts, MAX_FASTA_BYTES; measured 2026-12-21).
import type { InputPieces } from '../reactor/abi.js';

/** The most bytes of one piece: 16 MiB. */
export const INPUT_PIECE_BYTES = 16 * 1024 * 1024;

/** `bytes` as pieces of at most `pieceBytes`, in order: copies, whose buffers a message can move. An empty input has none. */
export function inputPieces(bytes: Uint8Array, pieceBytes: number = INPUT_PIECE_BYTES): Uint8Array[] {
  const pieces: Uint8Array[] = [];
  for (let at = 0; at < bytes.length; at += pieceBytes) pieces.push(new Uint8Array(bytes.subarray(at, at + pieceBytes)));
  return pieces;
}

/**
 * The pieces that a message moved here, for the one call that puts them into the engine's memory. The memory of each is given
 * back once the call has copied it (`ArrayBuffer.transfer`; a browser without it, Safari before 17.4, frees it when the message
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
