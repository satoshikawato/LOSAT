// How a run's query and subject go to the Engine worker: in pieces made from the page's bytes, each with a buffer of its own
// that the message moves. The page keeps the input for the next search, so the pieces are a second copy of it; the engine
// reads its records from them (PieceSource) and their memory is given back when it has (runtime.ts). Posted whole and not
// moved, an input was copied by the browser in one allocation, which ended the tab in WebKit from about 1.5 GB on (1.2 GB
// passed, 1.6 GB did not; measured 2026-12-21). LOSAT Web takes up to 2.1 GB (web/app/src/domain/dataset.ts, MAX_FASTA_BYTES).

/** The most bytes of one piece: 16 MiB. */
export const INPUT_PIECE_BYTES = 16 * 1024 * 1024;

/** The bytes `start` to `end` as the ranges of pieces of at most `pieceBytes`, in order; none for an empty range. */
export function* pieceRanges(start: number, end: number, pieceBytes: number): Generator<readonly [number, number]> {
  for (let at = start; at < end; at += pieceBytes) yield [at, Math.min(end, at + pieceBytes)];
}

/** `bytes` as pieces of at most `pieceBytes`, in order: copies, whose buffers a message can move. An empty input has none. */
export function inputPieces(bytes: Uint8Array, pieceBytes: number = INPUT_PIECE_BYTES): Uint8Array[] {
  return Array.from(pieceRanges(0, bytes.length, pieceBytes), ([from, to]) => new Uint8Array(bytes.subarray(from, to)));
}
