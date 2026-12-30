// The WindowMasker unit counts file of a run (`-window_masker_db`, or `-window_masker_taxid`): the
// file that the engine reads under the name that the argv gives, or that the engine looks for
// (docs/web/abi_v2.md §4).

/** The counts file that a run gives the engine. */
export interface CountsFile {
  /** The value of `-window_masker_db` in the argv; for `-window_masker_taxid`, the name that the engine looks for (windowmasker/<taxid>/wmasker.obinary). */
  readonly name: string;
  readonly file: Blob;
  readonly size: number;
  readonly lastModified: number;
}

/** What a run did with its counts file. */
export interface CountsUse {
  readonly name: string;
  readonly size: number;
  /** Lower-case hex SHA-256 of the bytes that the engine read. */
  readonly sha256: string;
  /** Lower-case hex SHA-256 of the ends of the file (`countsEnds`) at that time. */
  readonly ends: string;
  /** The engine used the counts that it held from an earlier run. */
  readonly retained: boolean;
  /** Milliseconds spent giving the file to the engine; 0 when it was retained. */
  readonly loadMs: number;
}

/** Bytes at each end of a counts file that `countsEnds` reads. */
export const COUNTS_EDGE_BYTES = 64 * 1024;

/**
 * The first and the last `COUNTS_EDGE_BYTES` of a counts file as it is now. With its name, size and last-modified time they tell
 * the file from another one without reading it whole (over 700 MB for human): they hold the counts' metadata and parameters,
 * and the end of their last table. Rejects where the file cannot be read any more.
 */
export async function countsEnds(file: Blob): Promise<Uint8Array<ArrayBuffer>> {
  const head = file.slice(0, COUNTS_EDGE_BYTES).arrayBuffer();
  const tail = file.slice(Math.max(COUNTS_EDGE_BYTES, file.size - COUNTS_EDGE_BYTES)).arrayBuffer();
  const [first, last] = await Promise.all([head, tail]);
  const ends = new Uint8Array(first.byteLength + last.byteLength);
  ends.set(new Uint8Array(first));
  ends.set(new Uint8Array(last), first.byteLength);
  return ends;
}
