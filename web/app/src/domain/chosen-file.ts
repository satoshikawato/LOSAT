// A file that the user chose from the disk. The browser keeps a reference to it, not its bytes, and the file can change before
// "Run LOSAT". Chromium and WebKit then refuse to read it; Firefox reads the file as it is now, a part of it cut at the size
// that it had when it was chosen. LOSAT Web's rule is the same in each browser: a run reads what the page read of the file, or
// the whole file as it is now where the page read none of it, else it stops with `changedFileMessage`.

/** Why a run cannot read the chosen file `name` any more. */
export function changedFileMessage(name: string): string {
  return `The file ${name} was changed, moved or deleted after it was chosen. Choose it again.`;
}

/** Thrown where a chosen file is not the one that was read, or can no longer be read. */
export class ChangedFileError extends Error {
  constructor(name: string, options?: { cause?: unknown }) {
    super(changedFileMessage(name), options);
    this.name = 'ChangedFileError';
  }
}

/**
 * The chosen file as it is now, for a file that the page has not read (a list of -seqidlist): `file` itself, or a copy where
 * its size changed, since a browser that still reads such a file cuts it at the size that `file` says. Rejects with a
 * ChangedFileError where the browser refuses to read it.
 */
export async function currentFile(file: File): Promise<File> {
  let bytes: ArrayBuffer;
  try {
    bytes = await file.arrayBuffer();
  } catch (error) {
    throw new ChangedFileError(file.name, { cause: error });
  }
  return bytes.byteLength === file.size ? file : new File([bytes], file.name, { type: file.type, lastModified: file.lastModified });
}
