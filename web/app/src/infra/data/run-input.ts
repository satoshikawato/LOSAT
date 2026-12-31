// The bytes of a run input, as ranges of the sources that it joins (DataService.buildRunInput and checkInput): the line ends
// between them, and the reads that the page waits for. The engine's check reads the same ranges (WorkerInputChecker). Every
// read here is that of the range's source (BlobRange.read: SourceFile.reader), which tells a file that was changed.
import type { BlobRange, BlobRanges, BlobRead } from 'losat';
import { untilAborted } from '../../domain/until-aborted';
import { pageMemory } from './input-memory';

const LF = 0x0a;
const CR = 0x0d;
/** The line ends that go between two parts, as ranges of bytes like the rest of the input. */
const LF_END: BlobRange = { blob: new Blob(['\n']), start: 0, end: 1 };
const CR_END: BlobRange = { blob: new Blob(['\r']), start: 0, end: 1 };

/**
 * The most bytes of a run's input that one read gives, unless the input is a whole source. Each read of a Blob has a cost of its
 * own, whatever its length: Chromium took 0.15 s for 320 MB from the disk in one read, 0.2 s in pieces of 32 MiB and 0.32 s in
 * those of 8. Longer ones are little faster and hold more memory beside the input (line WPUB-BIGFA, 2026-12-30).
 */
const RUN_PIECE_BYTES = 32 * 1024 * 1024;

/**
 * The bytes of `ranges` from `from` on, a window at a time, each read when it is asked for; InputMemoryError at one that the page has
 * no memory for. `signal` ends the read of a window, also where the disk does not answer.
 */
export async function* readPieces(ranges: BlobRanges, from = 0, signal?: AbortSignal): AsyncGenerator<Uint8Array> {
  for (let at = from; at < ranges.size; ) {
    const read = ranges.readAt(at, ranges.windowBytes);
    const piece = await untilAborted(pageMemory(() => read.load()), signal);
    at += piece.length;
    yield piece;
  }
}

/** Starts the read of the piece of `ranges` at `from`; undefined at their end. */
function startPiece(ranges: BlobRanges, from: number): { readonly read: BlobRead; readonly bytes: Promise<Uint8Array> } | undefined {
  if (from >= ranges.size) return undefined;
  const read = ranges.readAt(from, RUN_PIECE_BYTES);
  const bytes = pageMemory(() => read.raw());
  // Nobody awaits it when the piece before it cannot be used, whose error is the one thrown.
  bytes.catch(() => undefined);
  return { read, bytes };
}

/**
 * The bytes of `ranges` in a buffer of their own: that of the read itself for a whole source. Firefox cuts any other read of a
 * file that has only grown at the size that it had: its bytes are then those that the record table was read from.
 * Each piece is copied while the next one is read, so two are held beside the input.
 */
export async function readWhole(ranges: BlobRanges): Promise<Uint8Array> {
  if (ranges.size === 0) return new Uint8Array();
  const read = ranges.readAt(0, ranges.size);
  // Any other read may hold more than it gives: left-out bytes, or the blocks in which it starts and ends.
  if (ranges.columns.starts.length === 1 && ranges.size === read.blob.size) return pageMemory(() => read.load());
  const whole = new Uint8Array(ranges.size);
  let at = 0;
  for (let piece = startPiece(ranges, 0); piece !== undefined; ) {
    const bytes = await piece.bytes;
    const next = startPiece(ranges, at + piece.read.length);
    piece.read.put(bytes, whole, at);
    at += piece.read.length;
    piece = next;
  }
  return whole;
}

/**
 * The line end that a run input puts before each of its parts (`parts`: the ranges of each, none for a part without bytes):
 * after a part that does not end with LF an LF, but none after a CR and a CR after anything else while the parts before held CR
 * and no LF, so that a pure-CR stream stays in CR mode and joining CR files does not switch NCBI's line reader to mixed mode.
 * The last byte of a part, whose block is read for it, decides most cases. The bytes of a part are read only while no LF was seen, up to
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
    const end = ranges.at(-1)!;
    const [last] = await pageMemory(() => inPieces([{ ...end, start: end.end - 1 }]).readAt(0, 1).load());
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
