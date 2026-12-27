// Data worker side of the run output channel (ports/run-output.ts).
import type { StoredOutput } from '../../domain/output-format.js';
import { isOutputPlace, type OutputPlace } from '../../domain/run-files.js';
import { isStoredOutput, OUTPUT_STREAMS, type OutputStream, type RunOutputMessage, type RunOutputSink } from '../../ports/run-output.js';

export type RunOutputResult =
  /** `end` arrived and its totals agree with what arrived. */
  | { readonly state: 'ended' }
  /** `fail` arrived and its totals agree with what arrived: the engine failed the run. */
  | { readonly state: 'failed' }
  /** `end` or `fail` arrived but the totals disagree, a message was not part of the protocol, or one was lost (`lose`). */
  | { readonly state: 'broken'; readonly detail: string }
  /** The receiver was closed before `end`. */
  | { readonly state: 'closed' };

export class RunOutputReceiver implements RunOutputSink {
  /** Settles once: on `end`, on `fail`, on a broken or lost message, or on `close`. */
  readonly finished: Promise<RunOutputResult>;
  private settle!: (result: RunOutputResult) => void;
  private done = false;
  private chunks = 0;
  private bytes = 0;
  private discards = 0;

  /**
   * `onChunk` receives each chunk in order until the output finishes, and `onDiscard` each
   * `discard` among them (drop what arrived of that output, whose error is at `error`); neither may
   * throw.
   */
  constructor(
    private readonly onChunk: (stream: OutputStream, bytes: Uint8Array) => void,
    private readonly onDiscard: (stream: StoredOutput, error: OutputPlace) => void,
  ) {
    this.finished = new Promise((resolve) => {
      this.settle = resolve;
    });
  }

  /** Takes the next message of the run (what the engine's RunOutputWriter sent), as it arrived. */
  postMessage(message: unknown): void {
    this.receive(message, this.onChunk, this.onDiscard);
  }

  /** The last message of the output could not be read: the output is broken, unless it had finished. */
  lose(): void {
    this.finish({ state: 'broken', detail: 'the browser could not pass its last message, which can happen when memory runs out' });
  }

  /** Stops receiving; later messages are dropped. */
  close(): void {
    this.finish({ state: 'closed' });
  }

  private receive(
    message: unknown,
    onChunk: (stream: OutputStream, bytes: Uint8Array) => void,
    onDiscard: (stream: StoredOutput, error: OutputPlace) => void,
  ): void {
    if (this.done) return;
    const data = message as Partial<RunOutputMessage> | null;
    if (data?.type === 'chunk' && OUTPUT_STREAMS.includes(data.stream as OutputStream) && data.bytes instanceof Uint8Array) {
      this.chunks++;
      this.bytes += data.bytes.length;
      onChunk(data.stream as OutputStream, data.bytes);
      return;
    }
    if (data?.type === 'discard' && isStoredOutput(data.stream) && isOutputPlace(data.error)) {
      this.discards++;
      onDiscard(data.stream, data.error);
      return;
    }
    if ((data?.type === 'end' || data?.type === 'fail') && typeof data.chunks === 'number' && typeof data.bytes === 'number' && typeof data.discards === 'number') {
      const complete = data.chunks === this.chunks && data.bytes === this.bytes && data.discards === this.discards;
      this.finish(
        complete
          ? { state: data.type === 'end' ? 'ended' : 'failed' }
          : {
              state: 'broken',
              detail:
                `the engine sent ${data.chunks} chunks (${data.bytes} bytes) and discarded ${data.discards} times, ` +
                `but ${this.chunks} chunks (${this.bytes} bytes) and ${this.discards} discards arrived`,
            },
      );
      return;
    }
    this.finish({ state: 'broken', detail: 'a message that is not part of the run output protocol arrived' });
  }

  private finish(result: RunOutputResult): void {
    if (this.done) return;
    this.done = true;
    this.settle(result);
  }
}
