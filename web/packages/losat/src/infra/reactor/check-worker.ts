// The worker of one check of an input (worker-checker.ts): the engine reads the input from the ranges of Blobs in one
// synchronous `register`, which keeps this thread and no other. Its caller ends it with its answer.
import { failureText } from '../../domain/failure.js';
import { isUnread } from '../../domain/unread.js';
import { holdLife, webLocks } from '../worker-life.js';
import { isOutOfMemory } from './abi.js';
import { ReactorInputChecker } from './checker.js';
import { BlobRanges, BlobSource } from './input-source.js';
import { instantiateSerial } from './instance.js';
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
  // An answer that could not be posted: thrown outside of the promise it is an error event, which ends the check.
  answer(event.data).catch((error: unknown) => setTimeout(() => { throw error; }));
};

const lifeLock = `losat-web:check-life:${crypto.randomUUID()}`;
/** Settles once the caller was told that this script runs, and which lock this worker holds, if it could take it. */
const started = holdLife(webLocks(), lifeLock).then((held) => scope.postMessage({ type: 'started', ...(held ? { lifeLock } : {}) }));

async function answer({ reader, module, ranges, windowBytes }: CheckCommand): Promise<void> {
  // The check keeps this thread: the lock could not be taken during it.
  await started;
  let source: BlobSource | undefined;
  try {
    source = new BlobSource(new BlobRanges(ranges, windowBytes));
    const checked = await new ReactorInputChecker(async () => (await instantiateSerial(module)).abi).check(reader, source);
    // The records end here: a caller of a check in a worker reads their number.
    scope.postMessage({ type: 'checked', check: checked.ok ? { ...checked, records: { count: checked.records.count } } : checked });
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
