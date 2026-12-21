// The entries of an LMDB file (LMDB 0.9, 64-bit), the format of a version 5 database's .ndb/.pdb and .ntf/.ptf. Two such
// files with the same entries differ in their bytes where makeblastdb ran on systems of different memory pages (4 KiB on
// x86-64, 16 KiB on Apple silicon) or map sizes (Windows); makeblastdb-native.ts compares their entries there.

const PAGE_HEADER = 16;
const MAGIC = 0xbeefc0de;
/** Page flags (mdb.c: P_BRANCH, P_LEAF, P_LEAF2). */
const BRANCH = 0x01;
const LEAF = 0x02;
const FIXED_KEYS = 0x20;
/** Node flags (F_BIGDATA, F_SUBDATA, F_DUPDATA). */
const ON_OVERFLOW_PAGES = 0x01;
const DATABASE = 0x02;
const DUPLICATES = 0x04;
/** The page number of an empty tree's root (P_INVALID). */
const NO_PAGE = 0xffff_ffff_ffff_ffffn;

/** Whether `file` is an LMDB file: the magic number of its first page. */
export function isLmdb(file: Buffer): boolean {
  return file.length > PAGE_HEADER + 4 && file.readUInt32LE(PAGE_HEADER) === MAGIC;
}

/** One line per entry of `file`, in the order of the keys: the named databases it is in, its key and its value in hex. */
export function lmdbEntries(file: Buffer): string[] {
  if (!isLmdb(file)) throw new Error('not an LMDB file');
  // The two meta pages: magic, version, address, map size, the free list's and the main database's records, the last page
  // and the transaction. The page size is in the free list's record; the later transaction's page holds.
  const pageSize = file.readUInt32LE(PAGE_HEADER + 24);
  const transaction = (page: number) => file.readBigUInt64LE(page * pageSize + PAGE_HEADER + 128);
  const meta = (transaction(1) > transaction(0) ? pageSize : 0) + PAGE_HEADER;
  const lines: string[] = [];

  /** The entries of the database whose record is at `record`: each to `lines`, after `path`. */
  function database(record: Buffer, path: string): void {
    const count = Number(record.readBigUInt64LE(32));
    const root = record.readBigUInt64LE(40);
    const found = root === NO_PAGE ? 0 : page(file.subarray(Number(root) * pageSize), path);
    if (found !== count) throw new Error(`LMDB: ${found} entries read of ${count} in "${path}"`);
  }

  /** The entries under a page (or the page of a key's values inside its node), and how many they are. */
  function page(bytes: Buffer, path: string): number {
    const flags = bytes.readUInt16LE(10);
    const nodes = (bytes.readUInt16LE(12) - PAGE_HEADER) / 2;
    let found = 0;
    for (let i = 0; i < nodes; i += 1) {
      if (flags & FIXED_KEYS) {
        const size = bytes.readUInt16LE(8);
        lines.push(`${path}${bytes.subarray(PAGE_HEADER + i * size, PAGE_HEADER + (i + 1) * size).toString('hex')}`);
        found += 1;
        continue;
      }
      const at = bytes.readUInt16LE(PAGE_HEADER + 2 * i);
      const low = bytes.readUInt16LE(at) + bytes.readUInt16LE(at + 2) * 0x1_0000;
      const nodeFlags = bytes.readUInt16LE(at + 4);
      if (flags & BRANCH) {
        found += page(file.subarray((low + nodeFlags * 0x1_0000_0000) * pageSize), path);
        continue;
      }
      if (!(flags & LEAF)) throw new Error(`LMDB: a page with the flags ${flags}`);
      const dataAt = at + 8 + bytes.readUInt16LE(at + 6);
      const key = bytes.subarray(at + 8, dataAt);
      const data =
        nodeFlags & ON_OVERFLOW_PAGES
          ? file.subarray(Number(bytes.readBigUInt64LE(dataAt)) * pageSize + PAGE_HEADER).subarray(0, low)
          : bytes.subarray(dataAt, dataAt + low);
      if (nodeFlags & DUPLICATES) {
        const before = lines.length;
        if (nodeFlags & DATABASE) database(data, `${path}${key.toString('hex')} `);
        else page(data, `${path}${key.toString('hex')} `);
        found += lines.length - before;
      } else if (nodeFlags & DATABASE) {
        database(data, `${path}${key.toString('latin1')}: `);
        found += 1;
      } else {
        lines.push(`${path}${key.toString('hex')} ${data.toString('hex')}`);
        found += 1;
      }
    }
    return found;
  }

  database(file.subarray(meta + 72), '');
  return lines;
}
