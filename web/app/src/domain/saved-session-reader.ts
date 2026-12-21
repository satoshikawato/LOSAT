// Reads the container of a session file (the bytes after gzip; docs/web/session_file.md) incrementally: the blocks of the
// runs pass through in pieces and are never held here; only the manifest and the candidates are collected, within the limits.
import { failureText } from 'losat/domain';
import {
  CANDIDATES_BLOCK,
  candidatesSteps,
  MANIFEST_BLOCK,
  manifestSteps,
  quoted,
  runBlocks,
  runSteps,
  runStepsPaced,
  SESSION_CONTAINER,
  SESSION_CONTAINER_VERSION,
  SESSION_END,
  SESSION_LIMITS,
  SessionFileError,
  type PlacedBlock,
  type SessionCandidate,
  type SessionLimits,
  type SessionManifest,
  type Steps,
} from './saved-session';

const NOT_SESSION = 'This is not a LOSAT Web session file';
const DAMAGED = 'The session file is damaged';
const INCOMPLETE = 'The session file is incomplete';

/** What the reader found, in the file's order. */
export type SessionEvent =
  | { readonly type: 'manifest'; readonly manifest: SessionManifest }
  /** Bytes of a run's block, in order: a view of the bytes given to `push`, valid until the next `push`. */
  | { readonly type: 'data'; readonly block: PlacedBlock; readonly bytes: Uint8Array }
  /** The last block of the run at this position ended. */
  | { readonly type: 'run-end'; readonly run: number }
  | { readonly type: 'candidates'; readonly candidates: readonly SessionCandidate[] }
  | { readonly type: 'end' };

interface Expected {
  readonly name: string;
  /** The block of a run, whose length its header must state. */
  readonly placed?: PlacedBlock;
  /** The run whose last block this is. */
  readonly ends?: number;
  /** The largest length its header may state, for the manifest and the candidates. */
  readonly max?: number;
}

const LF = 0x0a;

/**
 * `push` each piece in order, then `finish`. Every refusal is a SessionFileError that says what is wrong and where; after
 * one, the reader takes nothing more. No more bytes are taken than the lengths that the manifest and the headers state, so
 * that a small gzip file cannot inflate past them.
 */
export class SessionFileReader {
  private state: 'first' | 'header' | 'body' | 'body-end' | 'done' | 'failed' = 'first';
  private line: number[] = [];
  /** The blocks in the order they must come: the manifest, then those that it lists. */
  private readonly expected: Expected[];
  private next = 0;
  private block: { readonly expected: Expected; readonly length: number; remaining: number; readonly parts: Uint8Array[] } | undefined;
  private manifest: SessionManifest | undefined;
  private started = false;

  constructor(private readonly limits: SessionLimits = SESSION_LIMITS) {
    this.expected = [{ name: MANIFEST_BLOCK, max: limits.manifestBytes }];
  }

  push(bytes: Uint8Array): SessionEvent[] {
    const events: SessionEvent[] = [];
    try {
      runSteps(this.read(bytes, events));
    } catch (error) {
      this.state = 'failed';
      throw error;
    }
    return events;
  }

  /**
   * `push` with `pause` between the steps of reading the manifest (its parse, then the steps of
   * `manifestSteps`), so that the page draws while a large manifest is read. Call it again
   * only once it has settled.
   */
  async pushPaced(bytes: Uint8Array, pause: () => Promise<void>): Promise<SessionEvent[]> {
    const events: SessionEvent[] = [];
    try {
      await runStepsPaced(this.read(bytes, events), pause);
    } catch (error) {
      this.state = 'failed';
      throw error;
    }
    return events;
  }

  /** The end of the bytes: refuses a container that ended early. */
  finish(): void {
    const where = this.block === undefined ? '' : `block "${this.block.expected.name}"`;
    switch (this.state) {
      case 'done':
        return;
      case 'failed':
        throw new SessionFileError(`${DAMAGED}.`);
      case 'first':
        this.state = 'failed';
        throw new SessionFileError(this.started ? `${NOT_SESSION}: it ends inside its first line.` : `${NOT_SESSION}: it is empty.`);
      case 'header': {
        this.state = 'failed';
        const after = this.next === 0 ? 'its first line' : `block "${this.expected[this.next - 1]!.name}"`;
        const missing = this.next < this.expected.length ? `block "${this.expected[this.next]!.name}"` : 'its end line';
        throw new SessionFileError(
          this.line.length > 0 ? `${INCOMPLETE}: it ends inside the line after ${after}.` : `${INCOMPLETE}: it ends after ${after}, before ${missing}.`,
        );
      }
      case 'body':
        this.state = 'failed';
        throw new SessionFileError(
          `${INCOMPLETE}: it ends inside ${where} (${this.block!.length - this.block!.remaining} of its ${this.block!.length} bytes).`,
        );
      case 'body-end':
        this.state = 'failed';
        throw new SessionFileError(`${INCOMPLETE}: it ends after the bytes of ${where}, before the line end that closes it.`);
    }
  }

  private *read(bytes: Uint8Array, events: SessionEvent[]): Steps<void> {
    if (this.state === 'failed') throw new SessionFileError(`${DAMAGED}.`);
    let at = 0;
    if (bytes.length > 0) this.started = true;
    while (at < bytes.length) {
      switch (this.state) {
        case 'first':
        case 'header': {
          const lf = bytes.indexOf(LF, at);
          const end = lf < 0 ? bytes.length : lf;
          if (this.line.length + (end - at) > this.limits.lineBytes) this.longLine();
          for (let i = at; i < end; i++) this.line.push(bytes[i]!);
          at = end;
          if (lf < 0) break;
          at++;
          const text = String.fromCharCode(...this.line);
          this.line = [];
          if (this.state === 'first') this.firstLine(text);
          else this.headerLine(text, events);
          break;
        }
        case 'body': {
          const block = this.block!;
          const take = Math.min(block.remaining, bytes.length - at);
          const piece = bytes.subarray(at, at + take);
          if (block.expected.placed !== undefined) events.push({ type: 'data', block: block.expected.placed, bytes: piece });
          else block.parts.push(piece.slice());
          block.remaining -= take;
          at += take;
          if (block.remaining === 0) this.state = 'body-end';
          break;
        }
        case 'body-end': {
          const block = this.block!;
          if (bytes[at] !== LF) {
            throw new SessionFileError(`${DAMAGED}: block "${block.expected.name}" is longer than the ${block.length} bytes that its header states.`);
          }
          at++;
          yield* this.endBlock(events);
          break;
        }
        case 'done':
          throw new SessionFileError(`${DAMAGED}: there are bytes after its end line.`);
      }
    }
  }

  private longLine(): never {
    if (this.state === 'first') throw new SessionFileError(`${NOT_SESSION} (its first line is not "${SESSION_CONTAINER} ${SESSION_CONTAINER_VERSION}").`);
    const after = this.next === 0 ? 'its first line' : `block "${this.expected[this.next - 1]!.name}"`;
    throw new SessionFileError(`${DAMAGED}: the line after ${after} is not a block header (it is longer than ${this.limits.lineBytes} bytes).`);
  }

  private firstLine(text: string): void {
    const version = /^LOSAT-WEB-SESSION (\d{1,9})$/.exec(text);
    if (version !== null && Number(version[1]) > SESSION_CONTAINER_VERSION) {
      throw new SessionFileError(
        `The session file was saved by a newer LOSAT Web (its container is version ${Number(version[1])}; this LOSAT Web reads version ${SESSION_CONTAINER_VERSION}). Open it with a newer LOSAT Web.`,
      );
    }
    if (text !== `${SESSION_CONTAINER} ${SESSION_CONTAINER_VERSION}`) {
      throw new SessionFileError(`${NOT_SESSION} (its first line is ${quoted(text)}, not "${SESSION_CONTAINER} ${SESSION_CONTAINER_VERSION}").`);
    }
    this.state = 'header';
  }

  private headerLine(text: string, events: SessionEvent[]): void {
    const wanted = this.expected[this.next];
    const after = this.next === 0 ? 'its first line' : `block "${this.expected[this.next - 1]!.name}"`;
    if (text === SESSION_END) {
      if (wanted !== undefined) throw new SessionFileError(`${INCOMPLETE}: its end line comes after ${after}, where block "${wanted.name}" belongs.`);
      this.state = 'done';
      events.push({ type: 'end' });
      return;
    }
    const header = /^([a-z0-9.]{1,32}) (0|[1-9]\d{0,15})$/.exec(text);
    if (header === null) throw new SessionFileError(`${DAMAGED}: the line after ${after} is not a block header (${quoted(text)}).`);
    const [, name, digits] = header as unknown as [string, string, string];
    if (wanted === undefined) throw new SessionFileError(`${DAMAGED}: block "${name}" comes after ${after}, where its end line belongs.`);
    if (name !== wanted.name) throw new SessionFileError(`${DAMAGED}: block "${name}" comes after ${after}, where block "${wanted.name}" belongs.`);
    const length = Number(digits);
    if (!Number.isSafeInteger(length)) throw new SessionFileError(`${DAMAGED}: the length of block "${name}" is too large.`);
    if (wanted.placed !== undefined && length !== wanted.placed.length) {
      throw new SessionFileError(`${DAMAGED}: block "${name}" has ${length} bytes, but the manifest gives ${wanted.placed.length}.`);
    }
    if (wanted.max !== undefined && length > wanted.max) {
      throw new SessionFileError(`The session file's block "${name}" has ${length} bytes, more than the ${wanted.max} that LOSAT Web reads.`);
    }
    this.next++;
    this.block = { expected: wanted, length, remaining: length, parts: [] };
    this.state = length === 0 ? 'body-end' : 'body';
  }

  private *endBlock(events: SessionEvent[]): Steps<void> {
    const { expected, parts } = this.block!;
    this.block = undefined;
    this.state = 'header';
    if (expected.placed !== undefined) {
      if (expected.ends !== undefined) events.push({ type: 'run-end', run: expected.ends });
      return;
    }
    const json = parseJson(parts, expected.name);
    if (expected.name === MANIFEST_BLOCK) {
      yield;
      const manifest = yield* manifestSteps(json, this.limits);
      this.manifest = manifest;
      manifest.runs.forEach((run, k) => {
        const blocks = runBlocks(run, k + 1);
        blocks.forEach((placed, i) => {
          this.expected.push({ name: placed.name, placed, ...(i === blocks.length - 1 ? { ends: k + 1 } : {}) });
        });
      });
      if (manifest.candidates) this.expected.push({ name: CANDIDATES_BLOCK, max: this.limits.candidatesBytes });
      events.push({ type: 'manifest', manifest });
    } else {
      yield;
      events.push({ type: 'candidates', candidates: yield* candidatesSteps(json, this.manifest!, this.limits) });
    }
  }
}

function parseJson(parts: readonly Uint8Array[], name: string): unknown {
  let text: string;
  try {
    const decoder = new TextDecoder('utf-8', { fatal: true });
    text = parts.map((part, i) => decoder.decode(part, { stream: i < parts.length - 1 })).join('') + decoder.decode();
  } catch {
    throw new SessionFileError(`${DAMAGED}: block "${name}" is not UTF-8 text.`);
  }
  try {
    return JSON.parse(text) as unknown;
  } catch (error) {
    throw new SessionFileError(`${DAMAGED}: block "${name}" is not JSON (${failureText(error).message}).`);
  }
}

