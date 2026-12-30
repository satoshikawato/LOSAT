// What the compare worker serves (compare-worker.ts, over rpc.ts): the reading of a file of the user's that tells whether it is
// still the one that the page read (SourceFile.unchanged, the one rule).
import type { FileBlocks } from 'losat';
import { compareHere } from '../data/source-file';

export interface CompareService {
  /** The marks of all blocks of `file`; rejects as `SourceFile.unchanged`, for a file whose marks so far are `read`. */
  compare(file: File, read: FileBlocks): Promise<readonly string[]>;
}

export const COMPARE_METHODS: readonly (keyof CompareService)[] = ['compare'];

export const compareService: CompareService = {
  compare: (file, read) => compareHere(file, read),
};
