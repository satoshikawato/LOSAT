import { failureText, isInstanceOf } from 'losat/domain';

/**
 * Whether the browser refused an allocation or a message for want of memory: a RangeError (a buffer that it could not
 * allocate), or an error that says "out of memory": Chromium's DataCloneError "Data cannot be cloned, out of memory." (V8's
 * serializer could not grow its buffer), and SpiderMonkey's exception of a full memory, the string "out of memory". Firefox and
 * WebKit sent the records of 12 million reads that Chromium could not (line WPUB-DB-READ, 2026-12-22): what their postMessage
 * throws for want of memory is unchecked. A DataCloneError of a value that cannot be cloned at all (a function, a detached
 * buffer) is none.
 */
export function isMemoryFailure(error: unknown): boolean {
  if (isInstanceOf(error, RangeError)) return true;
  // An error of a worker keeps its name and its message, not its class (rpc.ts).
  const { name, message } = failureText(error);
  return name === 'RangeError' || /\bout of memory\b/i.test(message);
}
