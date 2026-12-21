// Whether a file or a database that the form has is the one that a run read ("Edit Search", its question). A run keeps what
// tells its files, not the files: another file of the same name and size is never taken for the run's.
import { normalizeRunPath, type BlastDbDiscovery } from './blast-db';

/** What tells a file that the user chose, and that a run reads whole, from every other one. */
export interface FileMark {
  /** Its name in the run directory (`normalizeRunPath`). */
  readonly name: string;
  readonly size: number;
  /**
   * Lower-case hex SHA-256 of its bytes. The time of the file is not asked: the same file copied anew is the same, and Firefox
   * keeps the old time and size of a file that changed on the disk after it was chosen (chosen-file.ts).
   */
  readonly sha256: string;
}

/** What tells a file of a database, whose volumes are too large to be read for it: a file copied anew counts as another one. */
export interface DatabaseFileMark {
  /** Its path in the run directory. */
  readonly name: string;
  readonly size: number;
  readonly lastModified: number;
}

const markName = (name: string): string => normalizeRunPath(name) ?? name;

/** The mark of `file` as it is on the disk now. Rejects where the browser cannot read it any more. */
export async function markOf(file: File, digest: (bytes: Uint8Array) => Promise<string>): Promise<FileMark> {
  const bytes = new Uint8Array(await file.arrayBuffer());
  return Object.freeze({ name: markName(file.name), size: bytes.length, sha256: await digest(bytes) });
}

/** Whether the file of the mark is the one that a run read as `of`. */
export function isRunFile(mark: FileMark, of: Pick<FileMark, 'name' | 'sha256'>): boolean {
  return mark.name === markName(of.name) && mark.sha256 === of.sha256;
}

/** The marks of the files of a chosen database. */
export function databaseMarks({ files }: BlastDbDiscovery): readonly DatabaseFileMark[] {
  return Object.freeze(
    files.map(({ name, file }) => Object.freeze({ name, size: file.size, lastModified: file instanceof File ? file.lastModified : 0 })),
  );
}

/**
 * Whether the files chosen for a database are those that a run read as `of`: the same names, sizes and times. The files of a
 * database that a makeblastdb run made are told by that run.
 */
export function isRunDatabase(
  pick: { readonly discovery?: BlastDbDiscovery; readonly madeBy?: number },
  of: { readonly folder?: string; readonly files: readonly DatabaseFileMark[]; readonly madeBy?: number },
): boolean {
  if (pick.discovery === undefined || pick.madeBy !== of.madeBy) return false;
  if (of.madeBy !== undefined) return true;
  if (pick.discovery.folder !== of.folder || pick.discovery.files.length !== of.files.length) return false;
  const read = new Map(of.files.map((file) => [file.name, file]));
  return databaseMarks(pick.discovery).every(({ name, size, lastModified }) => {
    const file = read.get(name);
    return file !== undefined && file.size === size && file.lastModified === lastModified;
  });
}
