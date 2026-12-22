// Streams a tool run's stdout, stderr and created files to the run that DataGateway.openToolRun
// staged, as DataGateway.toolOutput commands, so bytes go straight into session OPFS (tmp/) with
// each command's answer awaited (backpressure: nothing accumulates on the page). Each chunk is the
// sink's own (losat/ports: ToolSinks), and its buffer moves to the Data worker with the command
// (infra/data-worker/rpc.ts), as it did over the MessagePort that the Data worker made and moved
// to the page before #1899: LOSAT Web moves no MessagePort (losat: infra/engine-worker/signals.ts).
import { toError } from 'losat/domain';
import type { ToolDirectoryFileSink, ToolFileSink, ToolSinks } from 'losat/ports';
import type { ToolOutputCommand, ToolOutputReply, ToolOutputsSummary } from '../ports/data';

interface Pending {
  readonly resolve: (reply: Extract<ToolOutputReply, { ok: true }>) => void;
  readonly reject: (error: Error) => void;
}

export class ToolStorageSink {
  private nextId = 1;
  private nextFile = 0;
  private readonly pending = new Map<number, Pending>();
  private closed = false;
  private broken: Error | undefined;

  readonly sinks: ToolSinks;

  /** `write`: DataGateway.toolOutput of the staged run. */
  constructor(private readonly write: (command: ToolOutputCommand) => Promise<ToolOutputReply>) {
    const sendBytes = async (
      chunk: Uint8Array,
      make: (bytes: Uint8Array) => ToolOutputCommand,
    ): Promise<void> => {
      if (chunk.length === 0) return;
      await this.send(make(chunk));
    };

    const open = async (name?: string): Promise<string> => {
      const key = `file:${this.nextFile++}`;
      await this.send({ id: 0, op: 'open', key, ...(name === undefined ? {} : { name }) });
      return key;
    };
    /** The writes of the file `key`. */
    const writes = (key: string): Pick<ToolFileSink, 'write' | 'truncate'> => ({
      write: (chunk, offset) => sendBytes(chunk, (bytes) => ({ id: 0, op: 'write', key, offset, bytes })),
      truncate: async (length) => {
        await this.send({ id: 0, op: 'truncate', key, length });
      },
    });

    this.sinks = {
      onStdout: (chunk) => sendBytes(chunk, (bytes) => ({ id: 0, op: 'stdout', bytes })),
      onStderr: (chunk) => sendBytes(chunk, (bytes) => ({ id: 0, op: 'stderr', bytes })),
      onFile: async (name): Promise<ToolFileSink> => {
        const key = await open(name);
        return {
          ...writes(key),
          close: async () => {
            await this.send({ id: 0, op: 'close', key });
          },
        };
      },
      // makeblastdb's database: its bytes go into the storage while the run writes them.
      onDirectoryFile: async (): Promise<ToolDirectoryFileSink> => {
        const key = await open();
        return {
          ...writes(key),
          close: async (name) => {
            await this.send({ id: 0, op: 'close', key, name });
          },
          drop: async () => {
            await this.send({ id: 0, op: 'drop', key });
          },
        };
      },
    };
  }

  /** Seals all staged streams/files and closes the sink. */
  async commit(): Promise<ToolOutputsSummary> {
    try {
      const reply = await this.send({ id: 0, op: 'commit' });
      if (reply.summary === undefined) throw new Error('temporary storage returned no summary');
      return reply.summary;
    } finally {
      this.close();
    }
  }

  /** Drops staged blocks and closes the sink. Safe to call after a failure or commit. */
  async discard(): Promise<void> {
    if (this.closed) return;
    try {
      if (this.broken === undefined) await this.send({ id: 0, op: 'discard' });
    } catch {
      // Discard best-effort; caller also cleans up via deleteRun.
    } finally {
      this.close();
    }
  }

  /** Fails every pending ack immediately (used on cancel or Data worker end). */
  fail(reason: unknown): void {
    const error = toError(reason);
    if (this.broken === undefined) this.broken = error;
    for (const entry of this.pending.values()) entry.reject(error);
    this.pending.clear();
    this.close();
  }

  private close(): void {
    if (this.closed) return;
    this.closed = true;
  }

  private send(command: ToolOutputCommand): Promise<Extract<ToolOutputReply, { ok: true }>> {
    if (this.broken !== undefined) return Promise.reject(this.broken);
    if (this.closed) return Promise.reject(new Error('tool output channel is closed'));
    const id = this.nextId++;
    const payload = { ...command, id } as ToolOutputCommand;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.write(payload).then(
        (reply) => {
          const entry = this.pending.get(reply.id);
          if (entry === undefined) return;
          this.pending.delete(reply.id);
          if (reply.ok) {
            entry.resolve(reply);
          } else {
            const error = new Error(reply.error.message);
            error.name = reply.error.name;
            entry.reject(error);
          }
        },
        (error: unknown) => {
          // The Data worker ended or refused the call: every pending command fails with it.
          this.fail(toError(error));
        },
      );
    });
  }
}
