// Whether a file or a database that the form has is the one that a run read ("Edit Search", its question). A run keeps what
// tells its files, not the files: a file that the page reads whole by its bytes; WindowMasker counts, over 700 MB for human, by
// their size, their time and their ends; a database, whose files are not read for it, by the size and the time of each.
import { countsEnds, type CountsFile, type CountsUse } from 'losat/domain';
import { normalizeRunPath, type BlastDbDiscovery } from './blast-db';
import type { CountsOrigin } from './counts';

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
  return markOfBytes(file.name, new Uint8Array(await file.arrayBuffer()), digest);
}

/** The mark of a file `name` that holds `bytes`. */
export async function markOfBytes(name: string, bytes: Uint8Array, digest: (bytes: Uint8Array) => Promise<string>): Promise<FileMark> {
  return Object.freeze({ name: markName(name), size: bytes.length, sha256: await digest(bytes) });
}

/** Whether the file of the mark is the one that a run read as `of`. */
export function isRunFile(mark: FileMark, of: Pick<FileMark, 'name' | 'sha256'>): boolean {
  return mark.name === markName(of.name) && mark.sha256 === of.sha256;
}

/**
 * Whether `file`, as it is on the disk now, has the WindowMasker counts that a run read. As the engine tells the counts that it
 * holds from another file, the size, the time and the ends tell them; the file is read whole only where its time alone differs,
 * as that of a copy does. `read` is what the engine says of the run's counts once the run has completed. Of another run the ends
 * at "Run LOSAT" are known (`of`) and the whole file is not, so a copy with another time counts as another file. Rejects where
 * the browser cannot read the file any more.
 */
export async function isRunCounts(
  file: File,
  of: Partial<Pick<CountsFile, 'file'>> & Pick<CountsFile, 'size' | 'lastModified'> & Pick<CountsUse, 'ends'>,
  read: Pick<CountsUse, 'sha256' | 'ends'> | undefined,
  digest: (bytes: Uint8Array) => Promise<string>,
): Promise<boolean> {
  // Firefox gives the size and the time that a file had when it was chosen: its ends are read in any case.
  const ends = await digest(await countsEnds(file));
  if (file.size !== of.size || ends !== (read ?? of).ends) return false;
  if (file === of.file || file.lastModified === of.lastModified) return true;
  return read !== undefined && (await markOf(file, digest)).sha256 === read.sha256;
}

/** Whether a file of the name `name` is one that a run read under the name `of`. */
export function isRunName(name: string, of: string): boolean {
  return markName(name) === markName(of);
}

/**
 * Whether the counts that the browser keeps for a taxonomy ID are those of a run (`of`, `runOrigin`): the same bytes where the
 * SHA-256 of both is known, which the copy took while its bytes were saved; else the same file of NCBI's site, or the same
 * WindowMasker run. Nothing changes a kept copy, so its bytes (over 700 MB for human) are not read for it.
 */
export function isRunOrigin(origin: CountsOrigin, of: CountsOrigin): boolean {
  if (origin.sha256 !== undefined && of.sha256 !== undefined) return origin.sha256 === of.sha256;
  if (origin.kind === 'made') return of.kind === 'made' && origin.made.run === of.made.run && origin.made.madeAt === of.made.madeAt;
  // A site that sends no Last-Modified does not tell the file from the one before it.
  return of.kind === 'downloaded' && origin.url === of.url && origin.lastModified !== '' && origin.lastModified === of.lastModified;
}

/**
 * Where the counts of a run's taxonomy ID came from, with the SHA-256 of their bytes where it is known: what the engine read
 * (`read`, once the run has completed), else what the copy took when it was saved.
 */
export function runOrigin(of: { readonly origin?: CountsOrigin }, read: Pick<CountsUse, 'sha256'> | undefined): CountsOrigin | undefined {
  return of.origin === undefined || read === undefined ? of.origin : { ...of.origin, sha256: read.sha256 };
}

/** The marks of the files of a chosen database. */
export function databaseMarks({ files }: BlastDbDiscovery): readonly DatabaseFileMark[] {
  return Object.freeze(
    files.map(({ name, file }) => Object.freeze({ name, size: file.size, lastModified: file instanceof File ? file.lastModified : 0 })),
  );
}

/**
 * Whether the files chosen for a database are those that a run read as `of`: the same names (with the folder chosen), sizes and
 * times. The files of a database that a makeblastdb run made are told by that run.
 */
export function isRunDatabase(
  pick: { readonly discovery?: BlastDbDiscovery; readonly madeBy?: number },
  of: { readonly files: readonly DatabaseFileMark[]; readonly madeBy?: number },
): boolean {
  if (pick.discovery === undefined || pick.madeBy !== of.madeBy) return false;
  if (of.madeBy !== undefined) return true;
  if (pick.discovery.files.length !== of.files.length) return false;
  const read = new Map(of.files.map((file) => [file.name, file]));
  return databaseMarks(pick.discovery).every(({ name, size, lastModified }) => {
    const file = read.get(name);
    return file !== undefined && file.size === size && file.lastModified === lastModified;
  });
}
