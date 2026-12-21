// A file that the user chose from the disk. The browser keeps a reference to it, not its bytes, and the file can change before
// it is used. Chromium and WebKit then refuse to read it; Firefox reads the file as it is now, a part of it cut at the size
// that it had when it was chosen. The rule for a search's FASTA inputs, its lists, PSSM and alignment, and for "Make database" is
// the same in each browser: they use what the page read of the file, or the whole file as it is now where the page read none of
// it, else they stop with `changedFileMessage`. A FASTA file too large to search, which "Make database" reads (`DraftSource.tooLarge`:
// the page reads none of it at the press), is read whole beside the run, where its length tells it changed (Firefox gives its parts
// cut at the size of the choice), and of a .gz, also the blocks of it that the page read. The files of a database (`-db`), a counts
// file of WindowMasker and the files of the Tools pages are given to the engine as the browser gives them.
//
// A FASTA file is told apart by the digests of its blocks (`FileAsRead`). When "Run LOSAT" or "Make database" uses it, the form
// reads what the run takes of it, or only its first block where the run takes bytes read before (the .gz of an inflated file:
// none), and the whole file is read again beside the run, whose results are kept only after that (coordinator.ts): a large file
// does not hold up the form. A file found changed is not read again until it is chosen again (infra/data/source-file.ts).
import { failureText, type FileBlocks } from 'losat/domain';
import { formatBytes } from './units';

/** What to do about a changed file, by where the form keeps it. */
const AGAIN = {
  /** A field that holds one file: the next choice replaces it. */
  field: 'Choose it again.',
  /** A card of its own (a FASTA input): the next choice adds a second card. */
  card: 'Remove it and choose it again.',
} as const;
export type ChosenIn = keyof typeof AGAIN;

/** Why the chosen file `name` cannot be used any more. */
export function changedFileMessage(name: string, chosenIn: ChosenIn): string {
  return `The file ${name} was changed, moved or deleted after it was chosen. ${AGAIN[chosenIn]}`;
}

/** Thrown where a chosen file is not the one that was read, or can no longer be read. */
export class ChangedFileError extends Error {
  constructor(name: string, chosenIn: ChosenIn, options?: { cause?: unknown }) {
    super(changedFileMessage(name, chosenIn), options);
    this.name = 'ChangedFileError';
  }
}

/** A chosen file with what the page read of it: the digests of its blocks, by which a later reader tells that it changed. */
export interface FileAsRead {
  readonly file: File;
  /** Absent where the page read none of the file: a later reader tells only a file of another length apart. */
  readonly blocks?: FileBlocks;
  /** The source of the Data worker whose file it is (`DataGateway.addSource`), if it is one. */
  readonly sourceId?: string;
}

/**
 * What a read of `file` that failed with `error` is told as. A browser that refuses a changed file refuses every part of it, so
 * a first byte that it still gives shows another reason, which the browser's words tell (Chromium reads no 2 GiB at once). A
 * file that was empty when it was chosen has no byte to try: it is told as changed.
 */
export async function readFailure(file: File, chosenIn: ChosenIn, error: unknown): Promise<Error> {
  const readable = await file
    .slice(0, 1)
    .arrayBuffer()
    .then((first) => first.byteLength === 1, () => false);
  if (!readable) return new ChangedFileError(file.name, chosenIn, { cause: error });
  return new Error(`The browser could not read the whole file ${file.name} (${formatBytes(file.size)}): ${failureText(error).message}`, { cause: error });
}

/**
 * The chosen file as it is now, for a file that the page has not read (a list of -seqidlist): a copy in memory of the bytes
 * just read, whole. The engine reads it when the run's turn comes, and the file on the disk can change again until then.
 * Rejects with `readFailure` where the browser does not read it.
 */
export async function currentFile(file: File): Promise<File> {
  let bytes: ArrayBuffer;
  try {
    bytes = await file.arrayBuffer();
  } catch (error) {
    throw await readFailure(file, 'field', error);
  }
  return new File([bytes], file.name, { type: file.type, lastModified: file.lastModified });
}
