// The worker of the checks of inputs (worker-checker.ts), one after another on one engine: the engine reads an input in one
// synchronous `register`, which keeps this thread and no other, from the memory into which its caller reads ahead, or from the
// ranges of Blobs. Its caller ends it.
import { failureText } from '../../domain/failure.js';
import { isUnread } from '../../domain/unread.js';
import { holdLife, webLocks } from '../worker-life.js';
import { isOutOfMemory, type ReactorAbi } from './abi.js';
import { ReactorInputChecker } from './checker.js';
import { BlobRanges, BlobSource, type RangeSource } from './input-source.js';
import { instantiateSerial, reopening } from './instance.js';
import { SharedSource } from './read-ahead.js';
import type { CheckAnswer, CheckCommand } from './worker-checker.js';

const scope = self as unknown as {
  onmessage: ((event: MessageEvent<CheckCommand | null>) => void) | null;
  onmessageerror: (() => void) | null;
  postMessage(message: CheckAnswer): void;
};

const unread = (): void => scope.postMessage({ type: 'unread' });
scope.onmessageerror = unread;
scope.onmessage = (event) => {
  if (isUnread(event.data)) return unread();
  if (event.data.type === 'open') return open(event.data.module);
  answer(event.data).catch(thrown);
};
/** For an answer that could not be posted: thrown outside of its promise it is an error event, for which the caller ends this worker. */
const thrown = (error: unknown): void => void setTimeout(() => { throw error; });

/** The engine of this worker, and the bytes of its memory when it opened. */
let engine: () => Promise<ReactorAbi>;
let openedBytes: number;

/** Opens the engine before the first check. One that does not open is that check's to open again, and to tell. */
function open(module: WebAssembly.Module): void {
  engine = reopening(async () => {
    const { abi } = await instantiateSerial(module);
    openedBytes = abi.memoryBytes();
    return abi;
  });
  engine().catch(() => undefined);
}

const lifeLock = `losat-web:check-life:${crypto.randomUUID()}`;
// The caller sends a check once it knows that this script runs, and which lock this worker holds, if it could take it: a check
// keeps this thread, and the lock could not be taken during it.
holdLife(webLocks(), lifeLock).then((held) => scope.postMessage({ type: 'started', ...(held ? { lifeLock } : {}) })).catch(thrown);

async function answer({ reader, ranges, windowBytes, shared }: Extract<CheckCommand, { type: 'check' }>): Promise<void> {
  scope.postMessage({ type: 'begun' });
  let source: RangeSource | undefined;
  try {
    const blobs = new BlobRanges(ranges, windowBytes);
    source = shared === undefined ? new BlobSource(blobs) : new SharedSource(blobs, shared, (slot, window) => scope.postMessage({ type: 'read', slot, window }));
    const checked = await new ReactorInputChecker(engine).check(reader, source);
    // The records end here: a caller of a check in a worker reads their number.
    const check = checked.ok ? { ...checked, records: { count: checked.records.count } } : checked;
    scope.postMessage({ type: 'checked', check, grown: (await engine()).memoryBytes() > openedBytes, unread: source.unread });
  } catch (error) {
    scope.postMessage({
      type: 'failed',
      ...failureText(error),
      outOfMemory: isOutOfMemory(error),
      unread: source?.unread ?? 0,
      // Ranges that this worker has no memory for cannot be read either.
      readFailed: source?.failed ?? true,
    });
  }
}
