// The check of an input in a worker of its own (check-worker.ts). The engine reads an input in one synchronous call, 55 s for
// 2 GB, in which the thread that makes it answers nothing. The worker lives for one check: it is ended with its answer, its
// failure or the caller's abort, and the engine's memory goes with it.
import type { FastaReader } from '../../domain/dataset.js';
import { UNREADABLE_FAILURE, type FailureText } from '../../domain/failure.js';
import { isUnread } from '../../domain/unread.js';
import { UnavailableError } from '../../ports/engine.js';
import type { InputCheck } from '../../ports/input-check.js';
import { watchLife, webLocks, type LifeLocks } from '../worker-life.js';
import { startInTurn, workerError } from '../worker-start.js';
import { EngineAllocationError, EngineStoppedError } from './abi.js';
import type { BlobSource, RangeColumns } from './input-source.js';
import { engineNotStarted, openInstance } from './instance.js';
import { Places } from './places.js';

/** The verdict of a check (InputCheck) with the number of the records that the engine read, not their IDs. */
export type SourceCheck =
  | (Omit<Extract<InputCheck, { ok: true }>, 'records'> & { readonly records: { readonly count: number } })
  | Extract<InputCheck, { ok: false }>;

/** A check that reads its input from Blobs. ReactorInputChecker is one too, on the thread that calls it, without `stop`. */
export interface SourceChecker {
  /**
   * Rejects with the reason of `stop` once that is given. After another failure `source.unread` and `source.failed` say how
   * far the input was read, and whether the failure is that of a read.
   */
  check(reader: FastaReader, source: BlobSource, stop?: AbortSignal): Promise<SourceCheck>;
}

export interface CheckCommand {
  readonly reader: FastaReader;
  readonly module: WebAssembly.Module;
  readonly ranges: RangeColumns;
  readonly windowBytes: number;
}

export type CheckAnswer =
  /** The script runs. The worker holds the lock `lifeLock` until it ends (worker-life.ts); none where it could take none. */
  | { readonly type: 'started'; readonly lifeLock?: string }
  /** The worker could not read its command (isUnread, or its `messageerror`). */
  | { readonly type: 'unread' }
  | { readonly type: 'checked'; readonly check: SourceCheck }
  /** The check failed: the error, as much of it as crosses a worker, and `unread` and `failed` of the worker's source. */
  | ({ readonly type: 'failed'; readonly outOfMemory: boolean; readonly unread: number; readonly readFailed: boolean } & FailureText);

/**
 * The most checks at once, as MAX_SCANS (scanner.ts); further ones wait for their turn. It keeps the instances of a tab within
 * its address space (places.ts), not its memory down.
 */
export const MAX_CHECKS = 8;

export class WorkerInputChecker implements SourceChecker {
  private readonly places = new Places(MAX_CHECKS);

  /** `module` gives the compiled serial module, which each check's worker instantiates. */
  constructor(
    private readonly module: () => Promise<WebAssembly.Module>,
    private readonly createWorker: () => Worker = startWorker,
    private readonly locks: LifeLocks | undefined = webLocks(),
  ) {}

  async check(reader: FastaReader, source: BlobSource, stop?: AbortSignal): Promise<SourceCheck> {
    const leave = await this.places.take(stop);
    try {
      // An abort during the load comes before the load's own failure.
      const module = await openInstance(this.module).finally(() => stop?.throwIfAborted());
      const { columns, windowBytes } = source.ranges;
      return await startInTurn((started) => this.answer({ reader, module, ranges: columns, windowBytes }, source, started, stop), stop);
    } finally {
      leave();
    }
  }

  /**
   * What a new worker answers to `command`; `started` is called when its script runs. The end of a worker that the browser ends
   * before is not seen: until `stop` is given, this check waits, and so does every later start of a worker (startInTurn).
   */
  private answer(command: CheckCommand, source: BlobSource, started: () => void, stop: AbortSignal | undefined): Promise<SourceCheck> {
    return new Promise<SourceCheck>((resolve, reject) => {
      // Its event is over: a listener would not be called.
      if (stop?.aborted === true) {
        reject(stop.reason);
        return;
      }
      let worker: Worker;
      try {
        worker = this.createWorker();
      } catch (error) {
        reject(engineNotStarted(error));
        return;
      }
      let running = false;
      /** Aborted when the worker is ended here. */
      const over = new AbortController();
      const end = (): void => {
        over.abort();
        worker.onmessage = null;
        worker.onerror = null;
        worker.onmessageerror = null;
        worker.terminate();
      };
      const fail = (error: unknown): void => {
        end();
        reject(error);
      };
      const unread = (): void => fail(engineNotStarted(new Error('the browser could not pass a message, which can happen when memory runs out')));
      worker.onmessage = (event: MessageEvent<CheckAnswer | null>) => {
        const answer = event.data;
        if (isUnread(answer)) return unread();
        switch (answer.type) {
          case 'started':
            running = true;
            started();
            if (answer.lifeLock !== undefined && this.locks !== undefined) {
              watchLife(this.locks, answer.lifeLock, over.signal, () => fail(new EngineStoppedError('The engine stopped: the browser ended its worker')));
            }
            return;
          case 'unread':
            return unread();
          case 'checked':
            end();
            return resolve(answer.check);
          case 'failed':
            source.unread = answer.unread;
            source.failed = answer.readFailed;
            return fail(errorOf(answer));
        }
      };
      worker.onerror = (event) => {
        event.preventDefault();
        fail(running ? new EngineStoppedError(`The engine stopped: ${event.message || UNREADABLE_FAILURE}`) : engineNotStarted(new Error(workerError(event))));
      };
      worker.onmessageerror = unread;
      stop?.addEventListener('abort', () => fail(stop.reason), { signal: over.signal });
      try {
        worker.postMessage(command);
      } catch (error) {
        fail(engineNotStarted(error));
      }
    });
  }
}

function startWorker(): Worker {
  return new Worker(new URL('./check-worker.js', import.meta.url), { type: 'module', name: 'losat-check' });
}

/** The error of a check's worker again, of the class by which its readers know it (isOutOfMemory, isUnavailable, a RangeError). */
function errorOf({ name, message, outOfMemory }: Extract<CheckAnswer, { type: 'failed' }>): Error {
  switch (name) {
    case 'EngineAllocationError':
      return new EngineAllocationError(message);
    case 'EngineStoppedError':
      return new EngineStoppedError(message, { outOfMemory });
    case 'UnavailableError':
      return new UnavailableError(message);
    case 'RangeError':
      return new RangeError(message);
    default: {
      const rebuilt = new Error(message);
      rebuilt.name = name;
      return rebuilt;
    }
  }
}
