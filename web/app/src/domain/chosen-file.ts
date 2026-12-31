// A file that the user chose from the disk. The browser keeps a reference to it, not its bytes, and the file can change
// before "Run LOSAT". Chromium and WebKit then refuse to read it; Firefox reads the file as it is now, a part of it cut at
// the size that it had when it was chosen. The rule for a FASTA file, a list, a PSSM and an alignment is the same in each
// browser: a run reads what the page read of the file, or the whole file as it is now where the page read none of it, else
// it stops with `changedFileMessage`. A FASTA file (a .gz itself) is read whole at each "Run LOSAT" and "Make database",
// also where the run has its bytes already (infra/data/source-file.ts): the run goes on beside that reading, and has no
// results before its end (Coordinator.checkFiles). A search strategy file is read whole when it is chosen, and once more at
// "Run LOSAT" (SearchDraft.checkStrategy); its query and subject are then text that the page holds. A file that is too
// large to search is read whole once it is chosen as well (SearchDraft.markFile). In Firefox, letters added to the file
// that a "Make database" run reads are found until the reading beside the run ends, not from there to the end of the run.
// Where that reading fails twice, which says nothing of the file, the run keeps its results, with `uncheckedFilesMessage`.
// The files of a database (`-db`), a counts file of WindowMasker and the files of the Tools pages are given to the engine
// as the browser gives them.

/** What to do about a changed file, by where the form keeps it. */
const AGAIN = {
  /** A field that holds one file: the next choice replaces it. */
  field: 'Choose it again.',
  /** A card of its own (a FASTA input): the next choice adds a second card. */
  card: 'Remove it and choose it again.',
} as const;
type ChosenIn = keyof typeof AGAIN;

/** Why a run cannot read the chosen file `name` any more. */
export function changedFileMessage(name: string, chosenIn: ChosenIn): string {
  return `The file ${name} was changed, moved or deleted after it was chosen. ${AGAIN[chosenIn]}`;
}

/** What stands with the results of a run whose files `names` could not be read again (`RunRecord.uncheckedFiles`). */
export function uncheckedFilesMessage(names: readonly string[]): string {
  const [last, ...before] = [...names].reverse();
  return `The ${before.length === 0 ? 'file' : `files ${before.reverse().join(', ')} and`} ${last} could not be checked for changes.`;
}

/** Thrown where a chosen file is not the one that was read, or can no longer be read. */
export class ChangedFileError extends Error {
  constructor(name: string, chosenIn: ChosenIn, options?: { cause?: unknown }) {
    super(changedFileMessage(name, chosenIn), options);
    this.name = 'ChangedFileError';
  }
}

/**
 * The bytes of the chosen file as it is now, whole, for a file that the page has not read (a list of -seqidlist). The run is given
 * a copy of them: the engine reads it when the run's turn comes, and the file on the disk can change again until then; a browser
 * that still reads such a file cuts it at the size that `file` says. Rejects with a ChangedFileError where the browser refuses
 * to read it.
 */
export async function currentBytes(file: File): Promise<Uint8Array<ArrayBuffer>> {
  try {
    return new Uint8Array(await file.arrayBuffer());
  } catch (error) {
    throw new ChangedFileError(file.name, 'field', { cause: error });
  }
}
