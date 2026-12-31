// Opens a session file: the one loop over its bytes. What it returns is a whole file, so that a caller which takes the runs
// into the session after it cannot take those of a file that is damaged further on.
import { failureName, failureText, recordMismatch, type FastaReader, type InputRole, type RecordKeys } from 'losat/domain';
import { readerOf, searchedTable, SessionFileError, type SessionManifest, type SessionStream } from './saved-session';
import { BlockChecks } from './saved-session-blocks';
import { readingKey, SessionParts, type RecordPlaces } from './saved-session-parts';
import { SessionFileReader } from './saved-session-reader';

/** Where the parts of a file go that the page does not keep, and who reads its texts. Each call is awaited before the next. */
export interface SessionSink {
  /**
   * The manifest came, and nothing is stored or allocated yet. What the page's memory cannot hold is refused right after it
   * (`SessionParts`): nobody is asked.
   */
  begin(manifest: SessionManifest): Promise<void>;
  /** The next bytes of a stored output of the run at `run` (from 1); valid until the call ends. */
  store(run: number, stream: SessionStream, bytes: Uint8Array): Promise<void>;
  /** One reading of a text by the engine's reader (`DatasetStore.indexInput`); a text that the reader refuses is its EngineCallError. */
  scan(reader: FastaReader, text: Uint8Array<ArrayBuffer>): Promise<TextIndex>;
  /** So many bytes more of the blocks are stored or kept, or of the texts are read: `sessionBytes` and `textBytesToRead` in all. */
  did?(bytes: number): void;
}

/** The bytes of the texts that `openSession` has read (`scan`) once the file is stored: each once for each reader. */
export function textBytesToRead(manifest: SessionManifest): number {
  const readings = new Map<string, number>();
  for (const run of manifest.runs) {
    for (const role of ['query', 'subject'] satisfies InputRole[]) {
      const { text } = run[role];
      const { held, size } = manifest.inputs[text - 1]!;
      const reader = readerOf(run, role);
      if (held && reader !== undefined) readings.set(readingKey(text, reader), size);
    }
  }
  return [...readings.values()].reduce((sum, size) => sum + size, 0);
}

type TextIndex = { readonly records: RecordKeys } & RecordPlaces;

/**
 * Reads the bytes of a session file after gzip to their end, which is where gzip's own checksum is compared (`pieces` throws
 * then), and returns what the page keeps of it. Until it returns, nothing of the file may be shown. It rejects with a
 * SessionFileError that says what is wrong with the file, or with the error of `sink`.
 */
export async function openSession(pieces: AsyncIterable<Uint8Array>, sink: SessionSink): Promise<SessionParts> {
  const reader = new SessionFileReader();
  let parts: SessionParts | undefined;
  let checks: BlockChecks | undefined;
  for await (const bytes of ungzipped(pieces)) {
    for (const event of reader.push(bytes)) {
      if (event.type === 'manifest') {
        await sink.begin(event.manifest);
        parts = new SessionParts(event.manifest);
        checks = new BlockChecks(event.manifest);
      } else if (event.type === 'block-end') checks!.end(event.block);
      else {
        const { block } = event.block;
        checks!.take(event.block, event.bytes);
        if (block.kind === 'stream') await sink.store(block.run, block.stream, event.bytes);
        else parts!.take(event.block, event.bytes);
        sink.did?.(event.bytes.length);
      }
    }
  }
  reader.finish();
  await readTexts(parts!, sink);
  return parts!;
}

/** An error of the bytes themselves in plain words: a browser may give one without any. */
async function* ungzipped(pieces: AsyncIterable<Uint8Array>): AsyncGenerator<Uint8Array, void, void> {
  try {
    yield* pieces;
  } catch (error) {
    if (error instanceof SessionFileError || failureName(error) === 'AbortError') throw error;
    const { message } = failureText(error);
    const detail = message === '' ? '' : ` (${message})`;
    // A file that went away or changed on the disk is a DOMException; DecompressionStream gives a TypeError.
    throw new SessionFileError(
      failureName(error) === 'TypeError'
        ? `This is not a LOSAT Web session file, or it is damaged or incomplete: its gzip data cannot be read to the end${detail}.`
        : `The session file cannot be read${detail}.`,
    );
  }
}

/**
 * Reads each text that a run searched as the engine read it. Where the records are not those by which the run counts its hits,
 * the run opens without the text (`SessionParts.misread`): a later LOSAT can read an odd input otherwise, and a file made by
 * hand can give the text of another input. The SHA-256 says that the text is the saved one, so the file is not damaged, and
 * the run's hits and outputs do not need it.
 */
async function readTexts(parts: SessionParts, sink: SessionSink): Promise<void> {
  /** The readings that did not give the records of a run, for the other runs of the same text. */
  const others = new Map<string, TextIndex | string>();
  const read = async (reader: FastaReader, text: Uint8Array<ArrayBuffer>): Promise<TextIndex | string> => {
    try {
      return await sink.scan(reader, text);
    } catch (error) {
      if (failureName(error) === 'EngineCallError') return failureText(error).message;
      throw error;
    }
  };
  for (const run of parts.manifest.runs) {
    for (const role of ['query', 'subject'] satisfies InputRole[]) {
      const input = run[role];
      const text = parts.text(input.text);
      const reader = readerOf(run, role);
      if (text === undefined || reader === undefined) continue;
      const table = searchedTable(run, role);
      const known = parts.placesOf(input.text, reader);
      if (known?.table === table) continue;
      const key = readingKey(input.text, reader);
      const other = others.get(key);
      const index = known === undefined ? (other ?? (await read(reader, text))) : { ...known, records: parts.keys(known.table) };
      if (known === undefined && other === undefined) sink.did?.(text.length);
      const why = typeof index === 'string' ? index : recordMismatch(parts.keys(table), index.records);
      if (why !== undefined) {
        parts.setMisread(run, role, why);
        if (known === undefined) others.set(key, index);
      } else if (known === undefined) {
        const { recordStarts, recordEnds } = index as TextIndex;
        parts.setPlaces(input.text, reader, { recordStarts: recordStarts!, recordEnds: recordEnds!, table });
      }
    }
  }
}
