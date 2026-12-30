// What the page keeps of a session file while it is read, as it keeps it of the session's own runs: the texts of the inputs,
// the record tables, the files that the runs made or named by -conffile, and the texts that they printed. Each is put
// together once, in the memory that it keeps; the runs' outputs go to the Data worker instead.
import type { FastaReader, InputRole, RecordIds, RecordKeys } from 'losat/domain';
import type { InputSnapshot } from './run';
import { runBlocks, sharedBlocks, SessionFileError, type PlacedBlock, type SessionManifest, type SessionRun } from './saved-session';

const LF = 0x0a;

/** Where the records of an input are in its text, as a scan of it finds them. */
export type RecordPlaces = Pick<InputSnapshot, 'recordStarts' | 'recordEnds'>;

/** The blocks of a file that the page keeps, in the file's order. */
const keptBlocks = (manifest: SessionManifest): readonly PlacedBlock[] =>
  [...sharedBlocks(manifest), ...manifest.runs.flatMap((run, k) => runBlocks(run, k + 1))].filter(({ block }) => block.kind !== 'stream');

/** The bytes of the page's memory that the file takes: its blocks, and for each table the ends of its IDs. */
export const memoryOf = (manifest: SessionManifest): number =>
  keptBlocks(manifest).reduce((sum, { length }) => sum + length, manifest.tables.reduce((sum, { records }) => sum + 8 * records, 0));

export class SessionParts {
  private readonly held = new Map<string, { readonly bytes: Uint8Array<ArrayBuffer>; written: number }>();
  private readonly ends: readonly Float64Array<ArrayBuffer>[];
  private readonly tables = new Map<number, RecordIds & Partial<RecordKeys>>();
  private readonly places = new Map<string, RecordPlaces & { readonly table: number }>();
  private readonly misreadTexts = new Map<SessionRun, Partial<Record<InputRole, string>>>();

  /** Asks the browser for all of the memory at once, before the first block, so that a file which it cannot hold costs nothing. */
  constructor(readonly manifest: SessionManifest) {
    try {
      for (const { name, length } of keptBlocks(manifest)) this.held.set(name, { bytes: new Uint8Array(length), written: 0 });
      this.ends = manifest.tables.map(({ records }) => new Float64Array(records));
    } catch {
      this.held.clear();
      throw new SessionFileError(`The session file cannot be opened: the browser has no memory for the ${memoryOf(manifest)} bytes of its sequences and files.`);
    }
  }

  /** Takes the next bytes of a block that is not a stored stream; they are copied. */
  take({ name }: PlacedBlock, bytes: Uint8Array): void {
    const part = this.held.get(name);
    if (part === undefined) throw new Error(`block ${name} belongs to the Data worker`);
    part.bytes.set(bytes, part.written);
    part.written += bytes.length;
  }

  /** The text of an input, by its position; undefined where the file only names it. */
  text(at: number): Uint8Array<ArrayBuffer> | undefined {
    return this.held.get(`input${at}`)?.bytes;
  }

  /** The records of a table; once its blocks have ended. */
  ids(at: number): RecordIds & Partial<RecordKeys> {
    let table = this.tables.get(at);
    if (table === undefined) {
      const { records, lengths } = this.manifest.tables[at - 1]!;
      const idBytes = this.held.get(`table${at}.ids`)!.bytes;
      const idEnds = this.ends[at - 1]!;
      for (let k = 0, end = idBytes.indexOf(LF); end >= 0; end = idBytes.indexOf(LF, end + 1)) idEnds[k++] = end;
      const column = lengths ? { lengths: new Float64Array(this.held.get(`table${at}.lengths`)!.bytes.buffer) } : {};
      this.tables.set(at, (table = Object.freeze({ count: records, idBytes, idEnds, ...column })));
    }
    return table;
  }

  keys(at: number): RecordKeys {
    // `checkManifest`: what names a table of lengths has one.
    return this.ids(at) as RecordKeys;
  }

  /** The positions of the subjects that the run at `position` found as a query (`SessionFound`). */
  foundAt(position: number): Float64Array<ArrayBuffer> {
    return new Float64Array(this.held.get(`run${position}.found`)!.bytes.buffer);
  }

  /** The bytes of a block of the run at `position`: `printed`, `conffile` or `file<k>`; undefined where it has none. */
  ofRun(position: number, name: string): Uint8Array<ArrayBuffer> | undefined {
    return this.held.get(`run${position}.${name}`)?.bytes;
  }

  /** Keeps where the records of an input are, and the table that has them, for the same text and reader (`placesOf`). */
  setPlaces(text: number, reader: FastaReader, places: RecordPlaces & { readonly table: number }): void {
    this.places.set(readingKey(text, reader), places);
  }

  placesOf(text: number, reader: FastaReader): (RecordPlaces & { readonly table: number }) | undefined {
    return this.places.get(readingKey(text, reader));
  }

  /** Says why the text of an input of `run` does not give the records by which the run counts its hits. */
  setMisread(run: SessionRun, role: InputRole, why: string): void {
    this.misreadTexts.set(run, { ...this.misreadTexts.get(run), [role]: why });
  }

  /** What `setMisread` said: the run then opens without the text. */
  misread(run: SessionRun, role: InputRole): string | undefined {
    return this.misreadTexts.get(run)?.[role];
  }
}

/** One reading of a text: another reader can find other records in it. */
export const readingKey = (text: number, { program, role, dataLoaders, parseDeflines }: FastaReader): string => [text, program, role, dataLoaders, parseDeflines].join(' ');
