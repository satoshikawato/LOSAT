// The bytes of a run input, as ranges of the sources that it joins (DataService.buildRunInput and checkInput): the line ends
// between them, and the reads that the page waits for. The engine's check reads the same ranges synchronously (BlobSource).
import type { BlobRange, BlobRanges } from 'losat';
import { readRange } from './input-memory';

const LF = 0x0a;
const CR = 0x0d;
/** The line ends that go between two parts, as ranges of bytes like the rest of the input. */
const LF_END: BlobRange = { blob: new Blob(['\n']), start: 0, end: 1 };
const CR_END: BlobRange = { blob: new Blob(['\r']), start: 0, end: 1 };

/** The bytes of `ranges` from `from` on, in reads of at most a window, each made when it is asked for (readRange). */
export async function* readPieces(ranges: BlobRanges, from = 0): AsyncGenerator<Uint8Array> {
  for (let at = from; at < ranges.size; ) {
    const { blob, start, end, take } = ranges.readAt(at, ranges.windowBytes);
    const piece = take(await readRange(blob, start, end));
    at += piece.length;
    yield piece;
  }
}

/** The bytes of `ranges` in a buffer of their own: that of the read itself where one read gives them alone, as for a whole source. */
export async function readWhole(ranges: BlobRanges): Promise<Uint8Array> {
  let whole: Uint8Array | undefined;
  for (let at = 0; at < ranges.size; ) {
    const { blob, start, end, take } = ranges.readAt(at, ranges.size - at);
    const piece = take(await readRange(blob, start, end));
    // A read over left-out bytes is a part of a longer buffer, which may be as long as the input.
    if (piece.length === ranges.size && piece.buffer.byteLength === ranges.size) return piece;
    whole ??= new Uint8Array(ranges.size);
    whole.set(piece, at);
    at += piece.length;
  }
  return whole ?? new Uint8Array();
}

/**
 * The line end that a run input puts before each of its parts (`parts`: the ranges of each, none for a part without bytes):
 * after a part that does not end with LF an LF, but none after a CR and a CR after anything else while the parts before held CR
 * and no LF, so that a pure-CR stream stays in CR mode and joining CR files does not switch NCBI's line reader to mixed mode
 * (line WQA's D17). The last byte of a part decides most cases. The bytes of a part are read only while no LF was seen, up to
 * the first one, and nothing is read of the last part. `inPieces` makes the reads of a part.
 */
export async function lineEndsBefore(
  parts: ReadonlyArray<readonly BlobRange[]>,
  inPieces: (ranges: readonly BlobRange[]) => BlobRanges,
): Promise<ReadonlyArray<BlobRange | undefined>> {
  const lineEnds: Array<BlobRange | undefined> = parts.map(() => undefined);
  let lineEnd: BlobRange | undefined;
  let hasLf = false;
  let hasCr = false;
  const filled = [...parts.keys()].filter((i) => parts[i]!.length > 0);
  for (const i of filled) {
    lineEnds[i] = lineEnd;
    if (i === filled.at(-1)) break;
    const ranges = parts[i]!;
    const { blob, end } = ranges.at(-1)!;
    const [last] = await readRange(blob, end - 1, end);
    lineEnd = undefined;
    if (last === LF) {
      hasLf = true;
      continue;
    }
    if (!hasLf) {
      for await (const piece of readPieces(inPieces(ranges))) {
        hasLf = piece.includes(LF);
        hasCr ||= piece.includes(CR);
        if (hasLf) break;
      }
    }
    if (hasLf || !hasCr) {
      lineEnd = LF_END;
      hasLf = true;
    } else if (last !== CR) {
      lineEnd = CR_END;
    }
  }
  return lineEnds;
}
