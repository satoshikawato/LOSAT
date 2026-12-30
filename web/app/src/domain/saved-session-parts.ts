// What the page holds of a session file while it is read, as it holds it of the session's own runs: the texts of the inputs,
// the record tables, the files that the runs made and the texts that they printed. Each is put together once, in the memory
// that it keeps, from the pieces of the file; the runs' outputs go to the Data worker instead.
import type { RecordIds, RecordKeys } from 'losat/domain';
import { SessionFileError, sharedBlocks, runBlocks, type PlacedBlock, type SessionManifest, type SessionTable } from './saved-session';
import { Sha256 } from './sha256';

const LF = 0x0a;

export class SessionParts {
  private readonly held = new Map<string, { readonly bytes: Uint8Array<ArrayBuffer>; written: number; readonly hash: Sha256 | undefined }>();
  private tables: readonly (RecordIds & Partial<RecordKeys>)[] = [];

  constructor(readonly manifest: SessionManifest) {}

  /** Takes the next bytes of a block that is not a stored stream; they are copied. */
  take({ name, length, block }: PlacedBlock, bytes: Uint8Array): void {
    if (block.kind === 'stream') throw new Error(`block ${name} belongs to the Data worker`);
    let part = this.held.get(name);
    if (part === undefined) this.held.set(name, (part = { bytes: allocated(length), written: 0, hash: block.kind === 'input' ? new Sha256() : undefined }));
    part.bytes.set(bytes, part.written);
    // Piece by piece: `crypto.subtle` would copy the whole text once more.
    part.hash?.update(bytes);
    part.written += bytes.length;
  }

  /**
   * Once the file's inputs and record tables have come (`inputs-end`): makes the tables, and refuses the file where a text is
   * not the one of its SHA-256, or a table not one of as many records as the manifest gives.
   */
  checkInputs(): void {
    for (const { name, block } of sharedBlocks(this.manifest)) {
      if (block.kind !== 'input') continue;
      if ((this.held.get(name)?.hash ?? new Sha256()).digest() !== this.manifest.inputs[block.at - 1]!.sha256) {
        throw new SessionFileError(`The session file is damaged: block "${name}" is not the input whose SHA-256 the manifest gives.`);
      }
    }
    this.tables = this.manifest.tables.map((table, k) => this.tableOf(table, `table${k + 1}`));
  }

  /** The text of an input, by its position; undefined where the file only names it. */
  text(at: number): Uint8Array | undefined {
    return this.manifest.inputs[at - 1]!.held ? this.bytes(`input${at}`) : undefined;
  }

  ids(at: number): RecordIds {
    return this.tables[at - 1]!;
  }

  keys(at: number): RecordKeys {
    const { count, idBytes, idEnds, lengths } = this.tables[at - 1]!;
    if (lengths === undefined) throw new Error(`table ${at} has no lengths`);
    return Object.freeze({ count, idBytes, idEnds, lengths });
  }

  /** The bytes of the block `kind` of the run at `position`, or of its file `file`. */
  ofRun(position: number, kind: 'printed' | 'file', file = 0): Uint8Array {
    const placed = runBlocks(this.manifest.runs[position - 1]!, position).find(({ block }) => block.kind === kind && (block.kind !== 'file' || block.file === file));
    if (placed === undefined) throw new Error(`run ${position} has no such block`);
    return this.bytes(placed.name);
  }

  private bytes(name: string): Uint8Array<ArrayBuffer> {
    return this.held.get(name)?.bytes ?? new Uint8Array();
  }

  private tableOf({ records, lengths }: SessionTable, name: string): RecordIds & Partial<RecordKeys> {
    const wrong = (block: string, why: string): never => {
      throw new SessionFileError(`The session file is damaged: block "${name}.${block}" ${why}.`);
    };
    const idBytes = this.bytes(`${name}.ids`);
    const idEnds = new Float64Array(records);
    let count = 0;
    for (let at = idBytes.indexOf(LF); at >= 0; at = idBytes.indexOf(LF, at + 1)) idEnds[count++] = at;
    // With fewer or more of them the last of `records` is not at the end (a Float64Array ignores a store past its own).
    if (records > 0 && idEnds[records - 1] !== idBytes.length - 1) wrong('ids', `does not have the IDs of ${records} records`);
    const table = { count: records, idBytes, idEnds };
    if (!lengths) return Object.freeze(table);
    const values = new Float64Array(this.bytes(`${name}.lengths`).buffer);
    const bad = values.findIndex((length) => !Number.isSafeInteger(length) || length < 0);
    if (bad >= 0) wrong('lengths', `gives record ${bad + 1} the length ${values[bad]}`);
    return Object.freeze({ ...table, lengths: values });
  }
}

function allocated(length: number): Uint8Array<ArrayBuffer> {
  try {
    return new Uint8Array(length);
  } catch {
    throw new SessionFileError(`The session file cannot be opened: the browser has no memory for its sequences or files (${length} bytes in one block).`);
  }
}
