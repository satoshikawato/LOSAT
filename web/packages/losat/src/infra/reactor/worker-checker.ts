// The check of an input in a worker (check-worker.ts). The engine reads an input in one synchronous call, 55 s for 2 GB, in
// which the thread that makes it answers nothing. A worker keeps its engine and takes one check after another, so that the
// checks of many small inputs need few starts, and one worker stays ready for the next check.
import type { FastaReader } from '../../domain/dataset.js';
import { UNREADABLE_FAILURE, type FailureText } from '../../domain/failure.js';
import { isUnread } from '../../domain/unread.js';
import { UnavailableError } from '../../ports/engine.js';
import type { InputCheck } from '../../ports/input-check.js';
import { watchLife, webLocks, type LifeLocks } from '../worker-life.js';
import { startInTurn, workerError, WorkerStartTimeout } from '../worker-start.js';
import { EngineAllocationError, EngineStoppedError } from './abi.js';
import type { BlobSource, RangeColumns } from './input-source.js';
import { engineNotStarted, openInstance } from './instance.js';
import { ReadAhead } from './read-ahead.js';

/** The verdict of a check (InputCheck) with the number of the records that the engine read, not their IDs. */
export type SourceCheck =
  | (Omit<Extract<InputCheck, { ok: true }>, 'records'> & { readonly records: { readonly count: number } })
  | Extract<InputCheck, { ok: false }>;

/** A check that reads its input from Blobs. ReactorInputChecker is one too, on the thread that calls it, without `stop`. */
export interface SourceChecker {
  /**
   * Rejects with the reason of `stop` once that is given. After a verdict or another failure `source.unread` says how far the
   * caller's thread read the input ahead, by the reads of its ranges (BlobRange.read), and `source.failed` whether the failure
   * is that of a read.
   */
  check(reader: FastaReader, source: BlobSource, stop?: AbortSignal): Promise<SourceCheck>;
}

export type CheckCommand =
  /** The first command: the compiled serial module, of which the worker makes its engine. */
  | { readonly type: 'open'; readonly module: WebAssembly.Module }
  /** One check. The next one follows its verdict. `shared`: where this thread reads the input ahead; without it the worker reads it. */
  | { readonly type: 'check'; readonly reader: FastaReader; readonly ranges: RangeColumns; readonly windowBytes: number; readonly shared?: SharedArrayBuffer };

export type CheckAnswer =
  /** The script runs. The worker holds the lock `lifeLock` until it ends (worker-life.ts); none where it could take none. */
  | { readonly type: 'started'; readonly lifeLock?: string }
  /** It begins the check that it was given. */
  | { readonly type: 'begun' }
  /** Its engine needs the window of the input from `window` on, or will next: it is to be read into `slot` (ReadAhead.read). */
  | { readonly type: 'read'; readonly slot: number; readonly window: number }
  /** The worker could not read a command (isUnread, or its `messageerror`). */
  | { readonly type: 'unread' }
  /** `grown`: the engine's memory is larger than at its start. It cannot shrink. */
  | { readonly type: 'checked'; readonly check: SourceCheck; readonly grown: boolean }
  /** The check failed: the error, as much of it as crosses a worker, and `unread` and `failed` of the worker's source. */
  | ({ readonly type: 'failed'; readonly outOfMemory: boolean; readonly unread: number; readonly readFailed: boolean } & FailureText);

/**
 * The most workers at once, as MAX_SCANS (scanner.ts). It keeps the instances of a tab within its address space (places.ts),
 * not its memory down.
 */
export const MAX_CHECKS = 8;

/** A check that was asked for. */
interface Check {
  readonly reader: FastaReader;
  readonly source: BlobSource;
  /** The worker that has it; none while it waits. */
  worker?: CheckWorker | undefined;
  /** Whether a worker ended before it began this check. Another one gets it then, once. */
  again?: boolean;
  readonly resolve: (check: SourceCheck) => void;
  readonly reject: (error: unknown) => void;
}

/**
 * The checks and their workers. A check takes the worker that is ready; without one it waits for the first that is free: one
 * that ends its check, or a new one. Workers start one at a time. A worker lives as long as its engine can be trusted: it ends
 * with anything but a verdict. When no check waits, a worker whose engine's memory has grown ends too, as that memory comes back
 * only so, and one worker stays ready, a new one if need be. One that the browser ends while it is ready is not replaced before
 * the next check: a browser short of memory would end the next one too. Where the end of a worker cannot be seen
 * (`CheckWorker.watched`), none stays: the next check would wait for good for one that has ended. So a checker keeps a worker
 * with its engine: `end` ends it.
 */
export class WorkerInputChecker implements SourceChecker {
  /** The checks that wait, in the order of asking; one that is given again is the last. */
  private readonly waiting: Check[] = [];
  /** The worker without a check. */
  private ready: CheckWorker | undefined;
  /** The start of a worker that goes on: what ends it, and whether a check that waited for it was aborted. */
  private starting: { readonly stop: AbortController; left: boolean } | undefined;
  /** The workers that have started, until they end. */
  private readonly workers = new Set<CheckWorker>();
  /** What the checks fail with after `end`. */
  private ended: UnavailableError | undefined;

  /** `module` gives the compiled serial module, of which each worker makes its engine. It is asked at each start of a worker. */
  constructor(
    private readonly module: () => Promise<WebAssembly.Module>,
    private readonly createWorker: () => Worker = startWorker,
    private readonly locks: LifeLocks | undefined = webLocks(),
  ) {}

  /**
   * Starts a worker for the first check, unless there is one. One that cannot start is no error here: the check starts its own.
   * Of no use where this thread is refused Web Locks: the worker would not stay.
   */
  prepare(): void {
    if (this.workers.size === 0) this.start();
  }

  /** Ends every worker. The checks that run or wait, and later ones, reject with an UnavailableError. */
  end(): void {
    if (this.ended !== undefined) return;
    const error = (this.ended = new UnavailableError('The checker of the inputs was ended'));
    this.starting?.stop.abort(error);
    this.starting = undefined;
    for (const check of this.waiting.splice(0)) check.reject(error);
    for (const worker of [...this.workers]) worker.fail(error);
  }

  check(reader: FastaReader, source: BlobSource, stop?: AbortSignal): Promise<SourceCheck> {
    return new Promise((resolve, reject) => {
      if (stop?.aborted === true) {
        reject(stop.reason);
        return;
      }
      if (this.ended !== undefined) {
        reject(this.ended);
        return;
      }
      const settled = <T>(settle: (value: T) => void) => (value: T): void => {
        stop?.removeEventListener('abort', stopped);
        settle(value);
      };
      const check: Check = { reader, source, resolve: settled(resolve), reject: settled(reject) };
      // The engine cannot be told to stop: its worker ends. A check that waits has none.
      const stopped = (): void => {
        if (check.worker !== undefined) return check.worker.fail(stop!.reason);
        this.waiting.splice(this.waiting.indexOf(check), 1);
        if (this.starting !== undefined) this.starting.left = true;
        check.reject(stop!.reason);
      };
      stop?.addEventListener('abort', stopped);
      // The start that an aborted check waited for may never end. This check does not wait for it: an edit starts anew.
      if (this.starting?.left === true) {
        this.starting.stop.abort();
        this.starting = undefined;
      }
      this.give(check);
    });
  }

  /** Gives `check` the worker that is ready, or lets it wait for the first that is free. */
  private give(check: Check): void {
    const { ready } = this;
    if (ready === undefined) {
      this.waiting.push(check);
      this.start();
    } else {
      this.ready = undefined;
      ready.take(check);
    }
  }

  /** Starts a worker, unless one starts already or there are MAX_CHECKS. */
  private start(): void {
    if (this.starting !== undefined || this.workers.size === MAX_CHECKS || this.ended !== undefined) return;
    const stop = new AbortController();
    this.starting = { stop, left: false };
    this.open(stop.signal).then(
      (worker) => {
        // Given up after its script ran.
        if (stop.signal.aborted) return worker.end();
        this.starting = undefined;
        this.workers.add(worker);
        this.free(worker);
      },
      (error: unknown) => {
        if (stop.signal.aborted) return;
        this.starting = undefined;
        // The other workers take the checks that wait. Without one, each start that fails is told to one check, so the starts
        // end; one that took its whole time is told to all, as a start for each would keep the last of many for an hour.
        if (this.workers.size > 0) return;
        const told = isTimeout(error) ? this.waiting.length : 1;
        for (const check of this.waiting.splice(0, told)) check.reject(error);
        if (this.waiting.length > 0) this.start();
      },
    );
  }

  /** A new worker, once its script runs. `stop` ends the start. */
  private async open(stop: AbortSignal): Promise<CheckWorker> {
    const module = await openInstance(this.module);
    return startInTurn(
      (started, over) =>
        new Promise<CheckWorker>((resolve, reject) => {
          const worker = new CheckWorker(this.createWorker, module, this.locks, {
            started: () => {
              started();
              resolve(worker);
            },
            notStarted: (error) => {
              started();
              reject(error);
            },
            free: () => this.free(worker),
            lost: (check) => this.lost(worker, check),
          });
          over.addEventListener('abort', () => worker.fail(engineNotStarted(over.reason)));
        }),
      stop,
    );
  }

  /** `worker` has started, or has ended a check with a verdict. */
  private free(worker: CheckWorker): void {
    const next = this.waiting.shift();
    if (next !== undefined) {
      worker.take(next);
      if (this.waiting.length > 0) this.start();
    } else if (this.ready === undefined && worker.watched && !worker.grown) {
      this.ready = worker;
    } else {
      worker.end();
      this.lost(worker);
    }
  }

  /** `worker`, which had started, has ended, before it began `check` if that is given. */
  private lost(worker: CheckWorker, check?: Check): void {
    this.workers.delete(worker);
    if (this.ready === worker) this.ready = undefined;
    // For the checks that wait, or for the next one.
    else if (this.waiting.length > 0 || (this.ready === undefined && worker.watched)) this.start();
    if (check !== undefined) this.give(check);
  }
}

/** What a worker tells its checker. After `notStarted` or `lost` it tells nothing more. */
interface CheckWorkerEvents {
  /** Its script runs. It can take a check. */
  readonly started: () => void;
  readonly notStarted: (error: unknown) => void;
  /** Its check has a verdict. It can take the next one. */
  readonly free: () => void;
  /** It ended after its start: with the failure of its check, without a check, or before it began `check`, which goes on. */
  readonly lost: (check?: Check) => void;
}

/**
 * One worker, with at most one check. The end of a worker that the browser ends is not seen before its script runs: its start
 * fails at its limit (startInTurn), or ends at the check after an aborted one. Nor is that of one that is not `watched`: its
 * check then waits until it is aborted.
 */
class CheckWorker {
  /** Whether the engine's memory is larger than at its start. */
  grown = false;
  /** Whether its end is seen when the browser ends it: it holds a life lock, and this thread can wait for that. */
  watched = false;
  private readonly worker: Worker;
  private running = false;
  private check: Check | undefined;
  /** Reads the input of its check, where it can. */
  private ahead: ReadAhead | undefined;
  /** Whether it has begun its check. */
  private begun = false;
  /** Aborted when the worker is ended here. */
  private readonly over = new AbortController();

  constructor(create: () => Worker, module: WebAssembly.Module, locks: LifeLocks | undefined, private readonly events: CheckWorkerEvents) {
    try {
      this.worker = create();
    } catch (error) {
      throw engineNotStarted(error);
    }
    const unread = (): void => this.fail(engineNotStarted(new Error('the browser could not pass a message, which can happen when memory runs out')));
    this.worker.onmessage = (event: MessageEvent<CheckAnswer | null>) => {
      const answer = event.data;
      if (isUnread(answer)) return unread();
      switch (answer.type) {
        case 'started':
          this.running = true;
          if (answer.lifeLock !== undefined && locks !== undefined) {
            this.watched = true;
            watchLife(locks, answer.lifeLock, this.over.signal, () => this.stopped(new EngineStoppedError('The engine stopped: the browser ended its worker')));
          }
          return events.started();
        case 'begun':
          this.begun = true;
          return;
        case 'read':
          return this.ahead?.read(answer.slot, answer.window);
        case 'unread':
          return unread();
        case 'checked': {
          this.grown = answer.grown;
          const { check } = this;
          this.check = undefined;
          // The engine may have ended before the input did: it had what decides.
          if (check !== undefined && this.ahead !== undefined) check.source.unread = check.source.size;
          this.ahead?.end();
          this.ahead = undefined;
          check?.resolve(answer.check);
          return events.free();
        }
        case 'failed': {
          // The error of a read that this thread made is here.
          const failure = answer.readFailed ? this.ahead?.failureOf(answer.unread) : undefined;
          if (this.check !== undefined) {
            this.check.source.unread = failure?.at ?? answer.unread;
            this.check.source.failed = answer.readFailed;
          }
          return this.fail(failure === undefined ? errorOf(answer) : failure.error);
        }
      }
    };
    this.worker.onerror = (event) => {
      event.preventDefault();
      if (this.running) this.stopped(new EngineStoppedError(`The engine stopped: ${event.message || UNREADABLE_FAILURE}`));
      else this.fail(engineNotStarted(new Error(workerError(event))));
    };
    this.worker.onmessageerror = unread;
    this.post({ type: 'open', module });
  }

  /** Gives the worker, which has none, a check. */
  take(check: Check): void {
    this.check = check;
    this.begun = false;
    check.worker = this;
    const { ranges } = check.source;
    const { columns, windowBytes } = ranges;
    const ahead = (this.ahead = ReadAhead.of(ranges));
    this.post({ type: 'check', reader: check.reader, ranges: columns, windowBytes, ...(ahead && { shared: ahead.shared }) });
    ahead?.start();
  }

  private post(command: CheckCommand): void {
    try {
      this.worker.postMessage(command);
    } catch (error) {
      this.fail(engineNotStarted(error));
    }
  }

  /** The worker stopped by itself after its start, with `error`. A check that it had not begun goes to another worker, once. */
  private stopped(error: Error): void {
    const { check } = this;
    if (check === undefined || this.begun || check.again === true) return this.fail(error);
    check.again = true;
    check.worker = undefined;
    this.end();
    this.events.lost(check);
  }

  /** Ends the worker because of `error`, which is the failure of its start or of its check, if it has one. */
  fail(error: unknown): void {
    this.end();
    if (!this.running) return this.events.notStarted(error);
    this.check?.reject(error);
    this.events.lost();
  }

  end(): void {
    this.over.abort();
    this.ahead?.end();
    this.worker.onmessage = null;
    this.worker.onerror = null;
    this.worker.onmessageerror = null;
    this.worker.terminate();
  }
}

function startWorker(): Worker {
  return new Worker(new URL('./check-worker.js', import.meta.url), { type: 'module', name: 'losat-check' });
}

/** Whether `error` is that of a start that took its whole time (startInTurn), as `engineNotStarted` gives it. */
function isTimeout(error: unknown): boolean {
  return error instanceof Error && error.cause instanceof WorkerStartTimeout;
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
