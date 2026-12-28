// How a call of the inputs (ports/data.ts, DatasetStore) says that there is no memory for its input: InputMemoryError, whose
// words the card of the input shows with what to do. Two sides can lack it: the engine, which says so in errors of its own
// (`withinMemory`), and the page, where any buffer may fail to be allocated (`pageMemory`).
import { isOutOfMemory } from 'losat';
import { InputMemoryError } from '../../ports/data';
import { isMemoryFailure } from '../memory-failure';

/** What `read` gives; InputMemoryError when the engine had no memory for the input (isOutOfMemory). Any other error passes. */
export async function withinMemory<T>(read: () => Promise<T>): Promise<T> {
  try {
    return await read();
  } catch (error) {
    throw isOutOfMemory(error) ? new InputMemoryError({ cause: error }) : error;
  }
}

/**
 * What `work` gives; InputMemoryError when the browser had no memory for a buffer of it (isMemoryFailure). `work` is the page's
 * own: reads, joins and copies of an input's bytes and columns. It holds no call of the engine and no check that throws a
 * RangeError, whose errors are not the input's: an instance that cannot be opened is LOSAT's failure (openInstance).
 */
export async function pageMemory<T>(work: () => T | Promise<T>): Promise<T> {
  try {
    return await work();
  } catch (error) {
    throw pageError(error);
  }
}

/** The error of the page's own work as `pageMemory` throws it. */
export function pageError(error: unknown): unknown {
  return isMemoryFailure(error) ? new InputMemoryError({ cause: error }) : error;
}

/**
 * The bytes of a source from `start` to `end` (a scan and a check read a range a piece at a time); InputMemoryError when the
 * page has no memory for them.
 */
export async function readRange(file: Blob, start: number, end: number): Promise<Uint8Array> {
  return pageMemory(async () => new Uint8Array(await file.slice(start, end).arrayBuffer()));
}
