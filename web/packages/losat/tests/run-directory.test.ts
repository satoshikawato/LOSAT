// The run's working directory of the browser host (src/infra/reactor/run-directory.ts) through its WASI functions, as
// the engine calls them: the preopen `.`, opening a file by its path, reading it in place, a descriptor that one
// thread opened read on another, and a search's directory that writes nothing (line WQA D12a, 2026-11-20); a tool's
// writable directory, the overlay of the run's files on the user's (line NP WW4b1, D-WW4b-1, 2026-11-27): each call
// that makeblastdb's `std::fs` makes, answered as Linux answers it, and the files that the run leaves. The bytes that the
// reads keep: one store for the run, which its threads share (line NP WW4m, 2026-11-30). A user's file that comes with the
// marks of its blocks: the run gets the bytes that the page read of it, or none (line WPUB, 2026-12-22).
import { describe, expect, it } from 'vitest';
import type { DirectoryFile, FileBlocks } from '../src/domain/run-files.ts';
import type { DirectoryFrame } from '../src/domain/tool-frames.ts';
import { blockMark } from '../src/infra/block-mark.ts';
import { AGAIN_BYTES, AHEAD_BYTES, BLOCK_BYTES, CHUNK_BYTES, FILE_FD_BASE, KEEP_BYTES, KEEP_PIECES, OUTSIDE_DIRECTORY, OUTSIDE_FD, pathNames, PREOPEN_FD, RUN_DIRECTORY, RunDirectory, TABLE_BYTES } from '../src/infra/reactor/run-directory.ts';
import type { BlobReader } from '../src/infra/reactor/input-source.ts';
import { RunFileChangedError } from '../src/ports/engine.ts';

const ERRNO = {
  SUCCESS: 0,
  BADF: 8,
  BUSY: 10,
  EXIST: 20,
  INVAL: 28,
  IO: 29,
  ISDIR: 31,
  NAMETOOLONG: 37,
  NOENT: 44,
  NOTDIR: 54,
  NOTEMPTY: 55,
  ROFS: 69,
  XDEV: 75,
  NOTCAPABLE: 76,
};
const RIGHT_FD_READ = 1n << 1n;
const RIGHT_FD_WRITE = 1n << 6n;
const OFLAGS_CREAT = 1;
const OFLAGS_DIRECTORY = 2;
const OFLAGS_TRUNC = 8;
const FILETYPE_DIRECTORY = 3;
const FILETYPE_REGULAR_FILE = 4;

type Call = (...args: Array<number | bigint>) => number;

/** The bytes of a Blob, as a dedicated worker's FileReaderSync gives them; the reads that it was asked for. */
function syncReader(contents: Map<Blob, Uint8Array>): { read: BlobReader; reads: Array<[number, number]> } {
  const reads: Array<[number, number]> = [];
  return {
    reads,
    read: (blob, start, end) => {
      reads.push([start, end]);
      return contents.get(blob)!.slice(start, end);
    },
  };
}

/** A guest of 64 KiB (or `pages` of it), the directory's WASI functions in front of a shim that answers EBADF, and helpers to call them. */
function guest(directory: RunDirectory, pages = 1) {
  const memory = new WebAssembly.Memory({ initial: pages });
  const base: Record<string, Call> = {};
  for (const name of [
    'fd_prestat_get',
    'fd_prestat_dir_name',
    'path_open',
    'path_filestat_get',
    'path_readlink',
    'path_create_directory',
    'path_unlink_file',
    'path_remove_directory',
    'fd_filestat_get',
    'fd_fdstat_get',
    'fd_read',
    'fd_pread',
    'fd_seek',
    'fd_tell',
    'fd_write',
    'fd_close',
    'fd_advise',
    'fd_readdir',
    'fd_fdstat_set_flags',
    'fd_sync',
    'fd_pwrite',
    'fd_filestat_set_size',
    'fd_filestat_set_times',
    'fd_allocate',
    'path_rename',
    'path_filestat_set_times',
  ]) {
    base[name] = () => ERRNO.BADF;
  }
  const wasi = directory.imports(base as unknown as WebAssembly.ModuleImports, () => memory) as unknown as Record<string, Call>;
  const view = () => new DataView(memory.buffer);
  const PATH = 1024;
  const OUT = 2048;
  const IOVS = 3072;
  const DATA = 4096;
  const encoder = new TextEncoder();
  const path = (text: string) => {
    const bytes = encoder.encode(text);
    new Uint8Array(memory.buffer).set(bytes, PATH);
    return [PATH, bytes.length] as const;
  };
  return {
    wasi,
    view,
    path,
    open(name: string, oflags = 0, rights = RIGHT_FD_READ): { errno: number; fd: number } {
      const errno = wasi.path_open!(PREOPEN_FD, 0, ...path(name), oflags, rights, 0n, 0, OUT);
      return { errno, fd: view().getUint32(OUT, true) };
    },
    /** `path_open` of `name` relative to the open descriptor `dirfd`. */
    openFrom(dirfd: number, name: string): { errno: number; fd: number } {
      const errno = wasi.path_open!(dirfd, 0, ...path(name), 0, RIGHT_FD_READ, 0n, 0, OUT);
      return { errno, fd: view().getUint32(OUT, true) };
    },
    stat(name: string): { errno: number; type: number; size: bigint } {
      const errno = wasi.path_filestat_get!(PREOPEN_FD, 0, ...path(name), OUT);
      return { errno, type: view().getUint8(OUT + 16), size: view().getBigUint64(OUT + 32, true) };
    },
    /** fd_read into two vectors of `first` and `second` bytes; the bytes read. */
    read(fd: number, first: number, second = 0): { errno: number; bytes: string } {
      view().setUint32(IOVS, DATA, true);
      view().setUint32(IOVS + 4, first, true);
      view().setUint32(IOVS + 8, DATA + first, true);
      view().setUint32(IOVS + 12, second, true);
      const errno = wasi.fd_read!(fd, IOVS, 2, OUT);
      const count = view().getUint32(OUT, true);
      return { errno, bytes: new TextDecoder().decode(new Uint8Array(memory.buffer, DATA, errno === 0 ? count : 0)) };
    },
    pread(fd: number, length: number, offset: bigint): { errno: number; bytes: string } {
      view().setUint32(IOVS, DATA, true);
      view().setUint32(IOVS + 4, length, true);
      const errno = wasi.fd_pread!(fd, IOVS, 1, offset, OUT);
      const count = view().getUint32(OUT, true);
      return { errno, bytes: new TextDecoder().decode(new Uint8Array(memory.buffer, DATA, errno === 0 ? count : 0)) };
    },
    seek(fd: number, offset: bigint, whence: number): { errno: number; at: bigint } {
      const errno = wasi.fd_seek!(fd, offset, whence, OUT);
      return { errno, at: view().getBigUint64(OUT, true) };
    },
  };
}

/** A directory of the files `files` (their bytes) for a run that only reads. */
function binaryDirectoryOf(files: Record<string, Uint8Array>) {
  const contents = new Map<Blob, Uint8Array>();
  const list = Object.entries(files).map(([name, bytes]) => {
    const file = new Blob([bytes as BlobPart]);
    contents.set(file, bytes);
    return { name, file };
  });
  const reader = syncReader(contents);
  const directory = new RunDirectory(undefined, reader.read);
  directory.open(list);
  return { directory, list, reader, contents };
}

function directoryOf(files: Record<string, string>, table?: SharedArrayBuffer) {
  const contents = new Map<Blob, Uint8Array>();
  const list = Object.entries(files).map(([name, text]) => {
    const file = new Blob([text]);
    contents.set(file, new TextEncoder().encode(text));
    return { name, file };
  });
  const reader = syncReader(contents);
  const directory = new RunDirectory(table, reader.read);
  directory.open(list);
  return { directory, list, reader, contents };
}

describe("the run's working directory", () => {
  it('is the preopen `/work`, the first directory that WASI asks about', () => {
    const { directory } = directoryOf({});
    const { wasi, view } = guest(directory);
    expect(wasi.fd_prestat_get!(PREOPEN_FD, 0)).toBe(ERRNO.SUCCESS);
    expect(view().getUint8(0)).toBe(0);
    expect(view().getUint32(4, true)).toBe(RUN_DIRECTORY.length);
    expect(wasi.fd_prestat_dir_name!(PREOPEN_FD, 16, RUN_DIRECTORY.length - 1)).toBe(ERRNO.NAMETOOLONG);
    expect(wasi.fd_prestat_dir_name!(PREOPEN_FD, 16, RUN_DIRECTORY.length)).toBe(ERRNO.SUCCESS);
    expect(new TextDecoder().decode(new Uint8Array(view().buffer, 16, RUN_DIRECTORY.length))).toBe('/work');
    // Descriptor 4 is the folder outside the run's directory (line NP WW4i); descriptor 5 is not a preopen: the shim's
    // answer, which ends the C library's scan.
    expect(wasi.fd_prestat_get!(OUTSIDE_FD, 0)).toBe(ERRNO.SUCCESS);
    expect(view().getUint32(4, true)).toBe(OUTSIDE_DIRECTORY.length);
    expect(wasi.fd_prestat_dir_name!(OUTSIDE_FD, 16, OUTSIDE_DIRECTORY.length)).toBe(ERRNO.SUCCESS);
    expect(new TextDecoder().decode(new Uint8Array(view().buffer, 16, OUTSIDE_DIRECTORY.length))).toBe('/outside');
    expect(wasi.fd_prestat_get!(5, 0)).toBe(ERRNO.BADF);
  });

  it('opens a file by its path, and reads it in place', () => {
    const { directory, reader } = directoryOf({ 'db/nt.nin': 'header-bytes', 'ids.txt': 'P1\nP2\n' });
    const g = guest(directory);
    for (const name of ['db/nt.nin', './db/nt.nin', 'db//nt.nin', 'db/../db/nt.nin', 'db/./nt.nin']) {
      const opened = g.open(name);
      expect(opened.errno, name).toBe(ERRNO.SUCCESS);
      expect(opened.fd).toBeGreaterThanOrEqual(FILE_FD_BASE);
      expect(g.wasi.fd_close!(opened.fd)).toBe(ERRNO.SUCCESS);
    }
    const { fd } = g.open('db/nt.nin');
    expect(g.read(fd, 6, 3)).toEqual({ errno: 0, bytes: 'header-by' });
    expect(g.read(fd, 100)).toEqual({ errno: 0, bytes: 'tes' });
    // At the end: 0 bytes, as a file system's read.
    expect(g.read(fd, 100)).toEqual({ errno: 0, bytes: '' });
    // The first read, at the file's start, read the file ahead (to its end, here), and the next took its bytes from there.
    expect(reader.reads).toEqual([[0, 12]]);
    expect(g.pread(fd, 5, 7n)).toEqual({ errno: 0, bytes: 'bytes' });
    // fd_pread does not move the position.
    expect(g.seek(fd, 0n, 1)).toEqual({ errno: 0, at: 12n });
    expect(g.seek(fd, -5n, 2)).toEqual({ errno: 0, at: 7n });
    expect(g.read(fd, 3)).toEqual({ errno: 0, bytes: 'byt' });
    expect(g.seek(fd, -1n, 0).errno).toBe(ERRNO.INVAL);
    expect(g.wasi.fd_tell!(fd, 2048)).toBe(ERRNO.SUCCESS);
    expect(g.view().getBigUint64(2048, true)).toBe(10n);
    expect(g.stat('db/nt.nin')).toEqual({ errno: 0, type: 4, size: 12n });
    expect(g.wasi.fd_filestat_get!(fd, 2048)).toBe(ERRNO.SUCCESS);
    expect(g.view().getBigUint64(2048 + 32, true)).toBe(12n);
    expect(g.wasi.fd_close!(fd)).toBe(ERRNO.SUCCESS);
    expect(g.wasi.fd_close!(fd)).toBe(ERRNO.BADF);
    expect(g.read(fd, 1).errno).toBe(ERRNO.BADF);
  });

  it('reads a file read in order ahead, twice as far each time up to AHEAD_BYTES', () => {
    const fasta = new Uint8Array(5 * AHEAD_BYTES + 123).map((_, i) => (i * 7) % 251);
    const mask = new Uint8Array(3 * AHEAD_BYTES).map((_, i) => (i * 13) % 241);
    const { directory, reader, contents } = binaryDirectoryOf({ 'in.fa': fasta, 'mask.asnb': mask });
    const g = guest(directory);
    const blobOf = new Map([...contents].map(([blob, bytes]) => [bytes, blob]));
    // The reads of each Blob, in order.
    const reads = new Map<Blob, Array<[number, number]>>();
    const plain = reader.read;
    (directory as unknown as { read: typeof plain }).read = (blob, start, end) => {
      (reads.get(blob) ?? reads.set(blob, []).get(blob)!).push([start, end]);
      return plain(blob, start, end);
    };
    const a = g.open('in.fa').fd;
    const b = g.open('mask.asnb').fd;
    // makeblastdb's FASTA reader asks for 32 KiB at a time; here a mask file is read in turn with it.
    const got = { a: [] as number[], b: [] as number[] };
    for (let done = false; !done; ) {
      done = true;
      for (const [fd, out] of [[a, got.a], [b, got.b]] as const) {
        g.view().setUint32(3072, 4096, true);
        g.view().setUint32(3076, 32768, true);
        expect(g.wasi.fd_read!(fd, 3072, 1, 2048)).toBe(ERRNO.SUCCESS);
        const count = g.view().getUint32(2048, true);
        if (count > 0) done = false;
        out.push(...new Uint8Array(g.view().buffer, 4096, count));
      }
    }
    expect(Buffer.from(got.a).equals(Buffer.from(fasta))).toBe(true);
    expect(Buffer.from(got.b).equals(Buffer.from(mask))).toBe(true);
    // Each file was read from its Blob once, in pieces that follow one another: 64 KiB, then twice as many, up to AHEAD_BYTES.
    for (const bytes of [fasta, mask]) {
      const pieces = reads.get(blobOf.get(bytes)!)!;
      expect(pieces[0]![0]).toBe(0);
      expect(pieces.at(-1)![1]).toBe(bytes.length);
      pieces.slice(1).forEach(([start], i) => expect(start).toBe(pieces[i]![1]));
      expect(pieces.slice(0, 4).map(([start, end]) => end - start)).toEqual([65536, 131072, 262144, 524288]);
      expect(Math.max(...pieces.map(([start, end]) => end - start))).toBe(AHEAD_BYTES);
    }
    expect(reads.get(blobOf.get(fasta)!)!.length).toBe(4 + Math.ceil((fasta.length - 983040) / AHEAD_BYTES));
  });

  /** A directory of one file `name` of `bytes`, and fd_pread of it that checks the bytes it gives against `bytes`. */
  function preadOf(name: string, bytes: Uint8Array) {
    const { directory, reader } = binaryDirectoryOf({ [name]: bytes });
    const g = guest(directory);
    const { fd } = g.open(name);
    const pread = (offset: number, length: number) => {
      g.view().setUint32(3072, 4096, true);
      g.view().setUint32(3076, length, true);
      expect(g.wasi.fd_pread!(fd, 3072, 1, BigInt(offset), 2048)).toBe(ERRNO.SUCCESS);
      expect(g.view().getUint32(2048, true)).toBe(Math.min(length, Math.max(0, bytes.length - offset)));
      expect(Buffer.from(new Uint8Array(g.view().buffer, 4096, Math.min(length, Math.max(0, bytes.length - offset)))).equals(Buffer.from(bytes.subarray(offset, offset + length)))).toBe(true);
    };
    return { directory, reader, pread };
  }

  it("takes the whole 64 KiB block of a read elsewhere in one block, keeps it, and reads ahead from 64 KiB where a read goes on from it; a read elsewhere over a block's end reads its own bytes", () => {
    const fasta = new Uint8Array(5 * AHEAD_BYTES + 123).map((_, i) => (i * 7) % 251);
    const { reader, pread } = preadOf('in.fa', fasta);
    const first = AHEAD_BYTES + 5;
    const second = first - 4096;
    pread(first, 100);
    pread(second, 100);
    pread(second + 100, 50);
    pread(second + 150, 50);
    pread(AHEAD_BYTES + BLOCK_BYTES, 100);
    pread(fasta.length - 100, 100);
    pread(3 * AHEAD_BYTES - 50, 100);
    // A read of a Blob costs the same up to 64 KiB (M1B, 2026-12-22: 1.1-1.4 ms in Chromium): a read elsewhere in one
    // block takes the block, the last one cut at the file's end; a read from where it ends goes on. A read elsewhere
    // over a block's end reads its own bytes: there each byte more costs its read (R1I, 2026-12-23).
    expect(reader.reads).toEqual([
      [AHEAD_BYTES, AHEAD_BYTES + BLOCK_BYTES],
      [AHEAD_BYTES - BLOCK_BYTES, AHEAD_BYTES],
      [AHEAD_BYTES + BLOCK_BYTES, AHEAD_BYTES + 2 * BLOCK_BYTES],
      [5 * AHEAD_BYTES, fasta.length],
      [3 * AHEAD_BYTES - 50, 3 * AHEAD_BYTES + 50],
    ]);
    // Bytes read before are kept: a read of them again (a search fetches a sequence that it found more than once, an index's
    // last offset is read for each block) and a read across two pieces take no read of the Blob.
    reader.reads.length = 0;
    pread(fasta.length - 100, 100);
    pread(fasta.length - 60, 20);
    pread(first - 10, 120);
    pread(second, 4096 + 100);
    pread(AHEAD_BYTES - BLOCK_BYTES, 10);
    pread(3 * AHEAD_BYTES - 20, 40);
    expect(reader.reads).toEqual([]);
  });

  it("reads each block once where a run fetches a database's sequences in score order, each in several passes, beyond KEEP_BYTES", () => {
    // blast_formatter of a -db archive (M1B, 2026-12-22): each subject's last byte, its sequence, its last byte again, in
    // the order of the scores (random places of the .nsq), and the subjects again in a second pass; 3,749 reads of the
    // Blobs for 500 subjects before, as each tiny read was a piece of its own and 64 pieces kept.
    const nsq = new Uint8Array(12 * AHEAD_BYTES).map((_, i) => (i * 3 + (i >> 9)) % 247);
    const { directory, reader, pread } = preadOf('db.nsq', nsq);
    let seed = 7;
    const next = () => (seed = (seed * 48271) % 2147483647);
    const subjects = Array.from({ length: 600 }, () => (next() % (nsq.length / BLOCK_BYTES)) * BLOCK_BYTES + (next() % (BLOCK_BYTES - 300)));
    const blocks = new Set(subjects.map((at) => Math.floor(at / BLOCK_BYTES)));
    expect(blocks.size * BLOCK_BYTES).toBeGreaterThan(KEEP_BYTES);
    for (let pass = 0; pass < 2; pass++) {
      for (const at of subjects) {
        pread(at + 299, 1);
        pread(at, 300);
        pread(at + 299, 1);
      }
      expect(reader.reads.length).toBe(blocks.size);
      expect(directory.keptBytes).toBeLessThanOrEqual(KEEP_BYTES + AGAIN_BYTES);
    }
    expect(new Set(reader.reads.map(([start, end]) => (expect(end - start).toBe(BLOCK_BYTES), start))).size).toBe(blocks.size);
  });

  it('keeps no more than KEEP_BYTES of a file read in order in passes, each pass reading as the first (an archive read three times)', () => {
    const archive = new Uint8Array(KEEP_BYTES + AGAIN_BYTES + AHEAD_BYTES).map((_, i) => (i * 5 + (i >> 11)) % 241);
    const { directory, reader, pread } = preadOf('run.asn', archive);
    const perPass: number[] = [];
    for (let pass = 0; pass < 3; pass++) {
      const before = reader.reads.length;
      for (let at = 0; at < archive.length; at += 32768) {
        pread(at, 32768);
        expect(directory.keptBytes).toBeLessThanOrEqual(KEEP_BYTES);
      }
      perPass.push(reader.reads.length - before);
    }
    expect(perPass).toEqual([perPass[0], perPass[0], perPass[0]]);
  });

  it("reads each place of a file ahead, however the reads of its places alternate (a database's index read in two places)", () => {
    const index = new Uint8Array(4 * AHEAD_BYTES).map((_, i) => (i * 11) % 239);
    const { reader, pread } = preadOf('db.pin', index);
    const B = 2 * AHEAD_BYTES;
    for (let at = 0; at < AHEAD_BYTES; at += 16384) {
      pread(at, 16384);
      pread(B + at, 16384);
    }
    const a = reader.reads.filter(([start]) => start < B);
    const b = reader.reads.filter(([start]) => start >= B);
    // Each place's reads follow one another, as a file read alone is read: twice as far ahead each time.
    for (const reads of [a, b]) reads.slice(1).forEach(([start], i) => expect(start).toBe(reads[i]![1]));
    expect(a.map(([start, end]) => end - start)).toEqual([65536, 131072, 262144, 524288, 1048576]);
    // The second place begins elsewhere (its whole block, which holds its next three reads), and goes on from there.
    expect(b.map(([start, end]) => end - start)).toEqual([65536, 65536, 131072, 262144, 524288]);
  });

  it('goes on in order from a read that begins inside the last one (a block of protein letters begins at the NUL before it)', () => {
    const letters = new Uint8Array(3 * AHEAD_BYTES).map((_, i) => (i * 5) % 233);
    const { reader, pread } = preadOf('db.psq', letters);
    // Blocks of 50,000 bytes (the guest's memory is 64 KiB), each from one byte before the last one's end.
    const block = 50_000;
    let blocks = 0;
    for (let at = 0; at + block <= letters.length; at += block - 1) {
      pread(at, block);
      blocks++;
    }
    // One read of the Blob after another, each where the last ended, far fewer than the blocks.
    reader.reads.slice(1).forEach(([start], i) => expect(start).toBe(reader.reads[i]![1]));
    expect(blocks).toBe(62);
    expect(reader.reads.length).toBeLessThanOrEqual(8);
  });

  it('keeps at most KEEP_BYTES of the bytes it read, in at most KEEP_PIECES pieces: those used last', () => {
    // Pieces: KEEP_PIECES + 1 small files read once each; the one used longest ago goes.
    const files: Record<string, Uint8Array> = {};
    for (let i = 0; i <= KEEP_PIECES; i++) files[`f${i}`] = new Uint8Array(200).fill(i);
    const { directory, reader } = binaryDirectoryOf(files);
    const g = guest(directory);
    const fds = Object.keys(files).map((name) => g.open(name).fd);
    for (const fd of fds) expect(g.read(fd, 10).errno).toBe(ERRNO.SUCCESS);
    expect(reader.reads).toEqual(fds.map(() => [0, 200]));
    reader.reads.length = 0;
    for (const fd of [fds[1]!, fds.at(-1)!]) expect(g.read(fd, 10).errno).toBe(ERRNO.SUCCESS);
    expect(reader.reads).toEqual([]);
    // f0's bytes went: its next read is a read elsewhere, which takes the whole file (its one block).
    expect(g.read(fds[0]!, 10).errno).toBe(ERRNO.SUCCESS);
    expect(reader.reads).toEqual([[0, 200]]);
    // Bytes: a file of twice KEEP_BYTES read in order keeps no more than KEEP_BYTES, its last bytes.
    const big = new Uint8Array(2 * KEEP_BYTES).map((_, i) => i % 249);
    const one = preadOf('big.fa', big);
    for (let at = 0; at < big.length; at += 32768) {
      one.pread(at, 32768);
      expect(one.directory.keptBytes).toBeLessThanOrEqual(KEEP_BYTES);
    }
    expect(one.directory.keptBytes).toBeGreaterThan(KEEP_BYTES - 2 * AHEAD_BYTES);
    one.reader.reads.length = 0;
    one.pread(big.length - 32768, 32768);
    expect(one.reader.reads).toEqual([]);
    one.pread(0, 32768);
    expect(one.reader.reads).toEqual([[0, 65536]]);
    // The next run's files: nothing of the last run's is kept.
    one.directory.open([]);
    expect(one.directory.keptBytes).toBe(0);
  });

  it('keeps nothing of a read of a Blob that failed, and reads it again', () => {
    const bytes = new TextEncoder().encode('abcdef');
    const file = new Blob([bytes]);
    let fail = true;
    const reads: Array<[number, number]> = [];
    const directory = new RunDirectory(undefined, (_blob, start, end) => {
      reads.push([start, end]);
      if (fail) throw new DOMException('the file changed', 'NotReadableError');
      return bytes.slice(start, end);
    });
    directory.open([{ name: 'a', file }]);
    const g = guest(directory);
    const { fd } = g.open('a');
    expect(g.pread(fd, 3, 0n).errno).toBe(ERRNO.IO);
    expect(directory.keptBytes).toBe(0);
    fail = false;
    expect(g.pread(fd, 3, 0n)).toEqual({ errno: 0, bytes: 'abc' });
    expect(g.pread(fd, 3, 3n)).toEqual({ errno: 0, bytes: 'def' });
    // At the end of the file: the read ahead stops there, and a read past it gives no bytes.
    expect(g.pread(fd, 3, 6n)).toEqual({ errno: 0, bytes: '' });
    expect(reads).toEqual([
      [0, 6],
      [0, 6],
    ]);
  });

  it("answers for its folders and for what it does not hold as a file system does", () => {
    const { directory } = directoryOf({ 'db/nt.nin': 'x' });
    const g = guest(directory);
    expect(g.stat('db')).toMatchObject({ errno: 0, type: 3 });
    expect(g.stat('.')).toMatchObject({ errno: 0, type: 3 });
    expect(g.stat('db/nt.pin').errno).toBe(ERRNO.NOENT);
    expect(g.open('nt.nal').errno).toBe(ERRNO.NOENT);
    // Out of the directory: WASI's capability, as the command line's sandbox would refuse.
    expect(g.open('../etc/passwd').errno).toBe(ERRNO.NOTCAPABLE);
    // A path is looked up one name after another, as the OS looks it up: `..` after a name that is not there, or
    // any name after a file, fails (review of D12a, low 4).
    expect(g.open('x/../db/nt.nin').errno).toBe(ERRNO.NOENT);
    expect(g.stat('x/..').errno).toBe(ERRNO.NOENT);
    expect(g.open('db/nt.nin/../nt.nin').errno).toBe(ERRNO.NOTDIR);
    expect(g.stat('db/nt.nin/x').errno).toBe(ERRNO.NOTDIR);
    expect(g.stat('db/nt.nin/').errno).toBe(ERRNO.NOTDIR);
    const { fd } = g.open('db/nt.nin');
    expect(g.wasi.path_open!(fd, 0, 1024, 1, 0, RIGHT_FD_READ, 0n, 0, 2048)).toBe(ERRNO.NOTDIR);
    // No file of the directory is a link.
    g.view().setUint16(1024, 0x6264, true); // "db"
    expect(g.wasi.path_readlink!(PREOPEN_FD, 1024, 2, 0, 0, 2048)).toBe(ERRNO.INVAL);
  });

  // Measured 2026-11-23 with the command line: `windowmasker -ustat counts/u4.ascii -in fa` with `fa` a folder fails its read ("error
  // reading the file: Is a directory", exit 3): on Linux the open of a folder for reading succeeds and its read fails with EISDIR.
  it('opens a folder for reading as Linux does, and fails its reads with EISDIR', () => {
    const { directory, reader } = directoryOf({ 'fa/dm2L_3k.fa': 'ACGT', 'fa/sub/x': 'x', 'ids.txt': 'P1\n' });
    const g = guest(directory);
    for (const name of ['fa', 'fa/', './fa', 'fa/sub/..', '.']) {
      const opened = g.open(name);
      expect(opened.errno, name).toBe(ERRNO.SUCCESS);
      expect(opened.fd).toBeGreaterThanOrEqual(FILE_FD_BASE);
      expect(g.wasi.fd_close!(opened.fd)).toBe(ERRNO.SUCCESS);
    }
    const { fd } = g.open('fa');
    expect(g.read(fd, 10).errno).toBe(ERRNO.ISDIR);
    expect(g.pread(fd, 10, 0n).errno).toBe(ERRNO.ISDIR);
    // No byte of any file was read from a Blob.
    expect(reader.reads).toEqual([]);
    // The stat calls say directory, and the descriptor is a directory's.
    expect(g.wasi.fd_filestat_get!(fd, 2048)).toBe(ERRNO.SUCCESS);
    expect(g.view().getUint8(2048 + 16)).toBe(FILETYPE_DIRECTORY);
    expect(g.wasi.fd_fdstat_get!(fd, 2048)).toBe(ERRNO.SUCCESS);
    expect(g.view().getUint8(2048)).toBe(FILETYPE_DIRECTORY);
    // Writes are not allowed on a descriptor that is open for reading; seeks and syncs are.
    expect(g.wasi.fd_write!(fd, 0, 0, 0)).toBe(ERRNO.BADF);
    expect(g.seek(fd, 0n, 0)).toEqual({ errno: 0, at: 0n });
    expect(g.wasi.fd_sync!(fd)).toBe(ERRNO.SUCCESS);
    // Paths are looked up from it, as the OS looks up a path from an open folder: and a file of it is opened.
    const inside = g.openFrom(fd, 'dm2L_3k.fa');
    expect(inside.errno).toBe(ERRNO.SUCCESS);
    expect(g.read(inside.fd, 4)).toEqual({ errno: 0, bytes: 'ACGT' });
    expect(g.openFrom(fd, 'sub/x').errno).toBe(ERRNO.SUCCESS);
    expect(g.openFrom(fd, '../ids.txt').errno).toBe(ERRNO.SUCCESS);
    expect(g.openFrom(fd, '../../x').errno).toBe(ERRNO.NOTCAPABLE);
    expect(g.openFrom(fd, 'nope').errno).toBe(ERRNO.NOENT);
    // The descriptor ends with the close, and with the run.
    expect(g.wasi.fd_close!(fd)).toBe(ERRNO.SUCCESS);
    expect(g.read(fd, 1).errno).toBe(ERRNO.BADF);
    expect(g.wasi.fd_close!(fd)).toBe(ERRNO.BADF);
    const again = g.open('fa').fd;
    directory.open([]);
    expect(g.read(again, 1).errno).toBe(ERRNO.BADF);
  });

  it('still refuses to open a folder for writing, with O_CREAT or O_TRUNC, or as a file', () => {
    const { directory } = directoryOf({ 'db/nt.nin': 'x' });
    const g = guest(directory);
    expect(g.open('db', 0, RIGHT_FD_READ | RIGHT_FD_WRITE).errno).toBe(ERRNO.ISDIR);
    expect(g.open('db', OFLAGS_TRUNC).errno).toBe(ERRNO.ISDIR);
    expect(g.open('db', OFLAGS_CREAT, RIGHT_FD_WRITE).errno).toBe(ERRNO.ISDIR);
    expect(g.open('db', OFLAGS_CREAT | 4).errno).toBe(ERRNO.EXIST);
    // O_DIRECTORY on a folder opens it; on a file, ENOTDIR.
    expect(g.open('db', OFLAGS_DIRECTORY).errno).toBe(ERRNO.SUCCESS);
    expect(g.open('db/nt.nin', OFLAGS_DIRECTORY).errno).toBe(ERRNO.NOTDIR);
    // The stat of a folder by its path is unchanged: directory.
    expect(g.stat('db')).toMatchObject({ errno: 0, type: FILETYPE_DIRECTORY });
    expect(g.stat('db/nt.nin')).toMatchObject({ errno: 0, type: FILETYPE_REGULAR_FILE });
  });

  it('lists the entries of a folder descriptor: `.`, `..`, then its files and folders', () => {
    const { directory } = directoryOf({ 'fa/b.fa': 'x', 'fa/a.fa': 'x', 'fa/sub/x': 'x', 'top': 'x' });
    const g = guest(directory);
    const names = (fd: number, room: number, cookie = 0n) => {
      expect(g.wasi.fd_readdir!(fd, 8192, room, cookie, 2048)).toBe(ERRNO.SUCCESS);
      const used = g.view().getUint32(2048, true);
      const found: Array<{ name: string; type: number; next: bigint }> = [];
      for (let at = 8192; at + 24 <= 8192 + used; ) {
        const length = g.view().getUint32(at + 16, true);
        if (at + 24 + length > 8192 + used) break;
        found.push({
          name: new TextDecoder().decode(new Uint8Array(g.view().buffer, at + 24, length)),
          type: g.view().getUint8(at + 20),
          next: g.view().getBigUint64(at, true),
        });
        at += 24 + length;
      }
      return { used, found };
    };
    const folder = g.open('fa').fd;
    const all = names(folder, 4096);
    expect(all.found.map((entry) => [entry.name, entry.type])).toEqual([
      ['.', FILETYPE_DIRECTORY],
      ['..', FILETYPE_DIRECTORY],
      ['a.fa', FILETYPE_REGULAR_FILE],
      ['b.fa', FILETYPE_REGULAR_FILE],
      ['sub', FILETYPE_DIRECTORY],
    ]);
    // Less than the buffer is used: that is the end. A buffer that is too small is filled, and the cookie goes on.
    expect(all.used).toBeLessThan(4096);
    const small = names(folder, 60);
    expect(small.used).toBe(60);
    expect(small.found.map((entry) => entry.name)).toEqual(['.', '..']);
    expect(names(folder, 4096, small.found.at(-1)!.next).found.map((entry) => entry.name)).toEqual(['a.fa', 'b.fa', 'sub']);
    expect(names(g.open('.').fd, 4096).found.map((entry) => entry.name)).toEqual(['.', '..', 'fa', 'top']);
    // A file is no directory.
    expect(g.wasi.fd_readdir!(g.open('top').fd, 8192, 100, 0n, 2048)).toBe(ERRNO.NOTDIR);
  });

  it('is read-only', () => {
    const { directory } = directoryOf({ 'db/nt.nin': 'x' });
    const g = guest(directory);
    expect(g.open('db/nt.nin', 0, RIGHT_FD_READ | RIGHT_FD_WRITE).errno).toBe(ERRNO.ROFS);
    expect(g.open('db/nt.nin', OFLAGS_TRUNC).errno).toBe(ERRNO.ROFS);
    expect(g.open('out.txt', OFLAGS_CREAT, RIGHT_FD_WRITE).errno).toBe(ERRNO.ROFS);
    expect(g.wasi.path_create_directory!(PREOPEN_FD, 1024, 1)).toBe(ERRNO.ROFS);
    expect(g.wasi.path_unlink_file!(PREOPEN_FD, 1024, 1)).toBe(ERRNO.ROFS);
    const { fd } = g.open('db/nt.nin');
    expect(g.wasi.fd_write!(fd, 0, 0, 0)).toBe(ERRNO.BADF);
  });

  it('gives a failed read of a Blob as EIO', () => {
    const file = new Blob(['abc']);
    const directory = new RunDirectory(undefined, () => {
      throw new DOMException('the file changed', 'NotReadableError');
    });
    directory.open([{ name: 'a', file }]);
    const g = guest(directory);
    const { fd } = g.open('a');
    expect(g.read(fd, 3).errno).toBe(ERRNO.IO);
    // A thread that cannot read synchronously (no FileReaderSync) fails the same way.
    const without = new RunDirectory(undefined, undefined);
    without.open([{ name: 'a', file }]);
    const h = guest(without);
    expect(h.read(h.open('a').fd, 3).errno).toBe(ERRNO.IO);
  });

  it("shares its descriptors with the instance's threads: one thread opens, another reads", () => {
    const table = new SharedArrayBuffer(TABLE_BYTES);
    const { list, contents } = directoryOf({ 'nt.00.nsq': '0123456789' }, table);
    // The Engine worker's directory and a thread worker's, on the same table; the thread takes the run's files.
    const main = new RunDirectory(table, syncReader(contents).read);
    main.open(list, { threads: 2 });
    const thread = new RunDirectory(table, syncReader(contents).read);
    thread.take(list, main.kept);
    const a = guest(main);
    const b = guest(thread);
    const { fd } = a.open('nt.00.nsq');
    expect(a.read(fd, 4).bytes).toBe('0123');
    // The position is the descriptor's, whichever thread reads.
    expect(b.read(fd, 3).bytes).toBe('456');
    expect(a.read(fd, 10).bytes).toBe('789');
    expect(b.wasi.fd_close!(fd)).toBe(ERRNO.SUCCESS);
    expect(a.read(fd, 1).errno).toBe(ERRNO.BADF);
  });

  it("ends an earlier run's descriptors when a run opens its files", () => {
    const { directory, list } = directoryOf({ a: 'one' });
    const g = guest(directory);
    const { fd } = g.open('a');
    directory.open(list);
    expect(g.read(fd, 1).errno).toBe(ERRNO.BADF);
    directory.open([]);
    expect(g.open('a').errno).toBe(ERRNO.NOENT);
  });

  it('refuses names that are not one path each', () => {
    const file = new Blob(['x']);
    const directory = new RunDirectory(undefined, () => new Uint8Array(0));
    expect(() => directory.open([{ name: '', file }])).toThrow(/not a path/);
    expect(() => directory.open([{ name: '../a', file }])).toThrow(/not a path/);
    expect(() => directory.open([{ name: 'a', file }, { name: './a', file }])).toThrow(/two files are named a/);
    expect(() => directory.open([{ name: 'db', file }, { name: 'db/a', file }])).toThrow(/both a file and a folder/);
    expect(pathNames('a/./b//c')).toEqual(['a', 'b', 'c']);
    expect(pathNames('a/../../b')).toBeUndefined();
  });
});

describe("the bytes that a run's reads keep: one store for the run, which its threads share (line NP WW4m)", () => {
  /** fd_pread of `length` bytes at `offset` through `g`, checked against `bytes`. */
  function preadChecked(g: ReturnType<typeof guest>, fd: number, bytes: Uint8Array, offset: number, length: number) {
    g.view().setUint32(3072, 4096, true);
    g.view().setUint32(3076, length, true);
    expect(g.wasi.fd_pread!(fd, 3072, 1, BigInt(offset), 2048)).toBe(ERRNO.SUCCESS);
    const count = Math.min(length, Math.max(0, bytes.length - offset));
    expect(g.view().getUint32(2048, true)).toBe(count);
    expect(Buffer.from(new Uint8Array(g.view().buffer, 4096, count)).equals(Buffer.from(bytes.subarray(offset, offset + length)))).toBe(true);
  }

  /**
   * fd_pread (`at` a number) or fd_read (`at` undefined: from the descriptor's position) of the vectors of `lengths`
   * bytes (a vector may be 0 long), each in a place of its own in the guest's memory that was filled with 0xEE; checks the
   * count and, vector by vector and byte by byte, that each holds the file's bytes that belong to it, and that what a
   * vector did not take is as it was. `bytes` are the file's bytes, `from` where the read begins in the file.
   */
  function readvChecked(g: ReturnType<typeof guest>, fd: number, bytes: Uint8Array, from: number, lengths: number[], at?: number) {
    const memory = new Uint8Array(g.view().buffer);
    memory.fill(0xee, 8192);
    const place = (i: number) => 8192 + i * 16384;
    lengths.forEach((length, i) => {
      g.view().setUint32(3072 + 8 * i, place(i), true);
      g.view().setUint32(3076 + 8 * i, length, true);
    });
    const errno = at === undefined
      ? g.wasi.fd_read!(fd, 3072, lengths.length, 2048)
      : g.wasi.fd_pread!(fd, 3072, lengths.length, BigInt(at), 2048);
    expect(errno).toBe(ERRNO.SUCCESS);
    const count = Math.min(lengths.reduce((sum, length) => sum + length, 0), Math.max(0, bytes.length - from));
    expect(g.view().getUint32(2048, true)).toBe(count);
    let done = 0;
    lengths.forEach((length, i) => {
      const taken = Math.min(length, count - done);
      const vector = memory.subarray(place(i), place(i) + length);
      expect(Buffer.from(vector.subarray(0, taken)).equals(Buffer.from(bytes.subarray(from + done, from + done + taken)))).toBe(true);
      expect(vector.subarray(taken).every((byte) => byte === 0xee)).toBe(true);
      done += taken;
    });
  }

  /** The Engine worker's directory and a thread worker's on one table, each with its own reads of the Blobs. */
  function threadsOf(files: Record<string, Uint8Array>) {
    const table = new SharedArrayBuffer(TABLE_BYTES);
    const contents = new Map<Blob, Uint8Array>();
    const list = Object.entries(files).map(([name, bytes]) => {
      const file = new Blob([bytes as BlobPart]);
      contents.set(file, bytes);
      return { name, file };
    });
    const mainReader = syncReader(contents);
    const threadReader = syncReader(contents);
    const main = new RunDirectory(table, mainReader.read);
    main.open(list, { threads: 2 });
    const thread = new RunDirectory(table, threadReader.read);
    thread.take(list, main.kept);
    return { table, list, contents, main, thread, mainReader, threadReader, a: guest(main), b: guest(thread) };
  }

  it("counts a thread's own piece's exact bytes, as before WW4m: 63 pieces of 128 KiB and a byte are all kept", () => {
    // R0 of WW4m counted the 4 KiB blocks that a piece takes: 62 of them filled KEEP_BYTES, and the 63rd was read again.
    // A read elsewhere whose bytes lie in more than one block reads its own bytes: here each file but its first byte.
    const length = 32 * 4096 + 1;
    const files: Record<string, Uint8Array> = {};
    for (let i = 0; i < 63; i++) files[`f${i}`] = new Uint8Array(length + 1).map((_, k) => (k * 3 + i) % 251);
    const { directory, reader } = binaryDirectoryOf(files);
    const g = guest(directory, 3);
    const fds = Object.keys(files).map((name) => g.open(name).fd);
    // Reads elsewhere (from byte 1): each its own bytes.
    fds.forEach((fd, i) => preadChecked(g, fd, files[`f${i}`]!, 1, length));
    expect(reader.reads.length).toBe(63);
    expect(directory.keptBytes).toBe(63 * length);
    reader.reads.length = 0;
    preadChecked(g, fds[62]!, files.f62!, 1, length);
    preadChecked(g, fds[0]!, files.f0!, 1, length);
    expect(reader.reads).toEqual([]);
    // A 64th piece of that size is past KEEP_BYTES by 64 bytes: the piece used longest ago (f0's) goes for it.
    files.f63 = new Uint8Array(length + 1).fill(3);
    const more = binaryDirectoryOf(files);
    const h = guest(more.directory, 3);
    const all = Object.keys(files).map((name) => h.open(name).fd);
    all.forEach((fd, i) => preadChecked(h, fd, files[`f${i}`]!, 1, length));
    expect(more.directory.keptBytes).toBe(63 * length);
    more.reader.reads.length = 0;
    preadChecked(h, all[0]!, files.f0!, 1, length);
    expect(more.reader.reads).toEqual([[1, length + 1]]);
  });

  it('takes a read of more than KEEP_BYTES from its Blob each time, and keeps none of it nor lets other bytes go for it', () => {
    const big = new Uint8Array(KEEP_BYTES + 3).map((_, k) => (k * 5) % 247);
    const { directory, reader } = binaryDirectoryOf({ big, small: new Uint8Array(50).fill(7) });
    const g = guest(directory, 130);
    const small = g.open('small').fd;
    const fd = g.open('big').fd;
    expect(g.read(small, 10).errno).toBe(ERRNO.SUCCESS);
    preadChecked(g, fd, big, 1, KEEP_BYTES + 1);
    preadChecked(g, fd, big, 1, KEEP_BYTES + 1);
    // A read elsewhere whose bytes lie in more than one block reads its own bytes: KEEP_BYTES and 1.
    expect(reader.reads).toEqual([
      [0, 50],
      [1, KEEP_BYTES + 2],
      [1, KEEP_BYTES + 2],
    ]);
    expect(directory.keptBytes).toBe(50);
    expect(g.read(small, 10).errno).toBe(ERRNO.SUCCESS);
    expect(reader.reads.length).toBe(3);
  });

  for (const threads of [1, 2]) {
    const instance = threads === 1 ? 'the serial instance' : 'a thread of a run of 2';
    /** The directory of a run of `threads` threads (its Engine worker's) and its reads of the Blobs. */
    const runOf = (files: Record<string, Uint8Array>) => {
      if (threads === 1) return binaryDirectoryOf(files);
      const { main, mainReader } = threadsOf(files);
      return { directory: main, reader: mainReader };
    };

    it(`reads into several vectors, one of them 0 long, byte by byte as the file has them, from bytes read and from bytes kept (${instance})`, () => {
      const bytes = new Uint8Array(300_000).map((_, k) => (k * 7 + (k >> 8)) % 251);
      const { directory, reader } = runOf({ f: bytes });
      const g = guest(directory, 3);
      const { fd } = g.open('f');
      // From the file's start in order (fd_read): 0-long vectors first, between and last.
      readvChecked(g, fd, bytes, 0, [0, 10, 0, 20, 0]);
      expect(reader.reads).toEqual([[0, 65536]]);
      readvChecked(g, fd, bytes, 30, [0, 0, 5]);
      readvChecked(g, fd, bytes, 35, [7, 0, 0, 9]);
      expect(reader.reads).toEqual([[0, 65536]]);
      // fd_pread of bytes that are kept, with a 0-long vector first and last.
      readvChecked(g, fd, bytes, 100, [0, 300, 0], 100);
      expect(reader.reads).toEqual([[0, 65536]]);
      // Nothing but 0-long vectors: no bytes, no read.
      readvChecked(g, fd, bytes, 51, [0, 0]);
      expect(reader.reads).toEqual([[0, 65536]]);
    });

    it(`reads into three vectors the bytes that lie in two pieces, the first kept by an earlier read (${instance})`, () => {
      const bytes = new Uint8Array(300_000).map((_, k) => (k * 11 + (k >> 9)) % 249);
      const { directory, reader } = runOf({ f: bytes });
      const g = guest(directory, 3);
      const { fd } = g.open('f');
      // The first read keeps a piece: the file's first 64 KiB (a shared piece with 2 threads).
      readvChecked(g, fd, bytes, 0, [100], 0);
      expect(reader.reads).toEqual([[0, 65536]]);
      // A read elsewhere keeps a piece of its whole block (the thread's own).
      readvChecked(g, fd, bytes, 250_000, [64, 0, 64], 250_000);
      expect(reader.reads).toEqual([[0, 65536], [196_608, 262_144]]);
      // This read begins in the first piece and ends past it: the first piece's end is the 3 vectors' middle one's.
      reader.reads.length = 0;
      readvChecked(g, fd, bytes, 65_536 - 150, [100, 150, 300], 65_536 - 150);
      // Only the bytes past the first piece were read: from where it ended, ahead of the read.
      expect(reader.reads.length).toBe(1);
      expect(reader.reads[0]![0]).toBe(65_536);
      // The two pieces are kept now: the same read, and one that crosses the other way in 4 vectors, take no more.
      reader.reads.length = 0;
      readvChecked(g, fd, bytes, 65_536 - 150, [100, 150, 300], 65_536 - 150);
      readvChecked(g, fd, bytes, 65_536 - 1, [1, 0, 1, 1000], 65_536 - 1);
      expect(reader.reads).toEqual([]);
      // A read that ends past the file's end: the vectors that the bytes do not reach are as they were.
      readvChecked(g, fd, bytes, bytes.length - 150, [100, 100, 100], bytes.length - 150);
    });
  }

  it('gives a thread the bytes that another thread of the run read, with no read of its own', () => {
    // Before WW4m each thread kept its own: the thread read them again.
    const nin = new Uint8Array(10_000).map((_, k) => (k * 7) % 253);
    const { a, b, mainReader, threadReader } = threadsOf({ 'db.pin': nin });
    const { fd } = a.open('db.pin');
    preadChecked(a, fd, nin, 0, 100);
    preadChecked(b, fd, nin, 0, 100);
    preadChecked(b, fd, nin, 5000, 50);
    preadChecked(b, fd, nin, nin.length - 8, 8);
    expect(mainReader.reads).toEqual([[0, nin.length]]);
    expect(threadReader.reads).toEqual([]);
  });

  it('reads the blocks that two threads take in turn ahead as one stream (the blocks of a database that a search\'s threads take)', () => {
    // Before WW4m each thread's next block followed the other's, not its own: a read of its own bytes for every block.
    const letters = new Uint8Array(3 * AHEAD_BYTES).map((_, k) => (k * 5) % 233);
    const { a, b, mainReader, threadReader } = threadsOf({ 'db.psq': letters });
    const { fd } = a.open('db.psq');
    const block = 50_000;
    let blocks = 0;
    for (let at = 0; at + block <= letters.length; at += block) preadChecked(blocks++ % 2 === 0 ? a : b, fd, letters, at, block);
    expect(blocks).toBe(62);
    const reads = [...mainReader.reads, ...threadReader.reads].sort(([x], [y]) => x - y);
    reads.slice(1).forEach(([start], i) => expect(start).toBe(reads[i]![1]));
    expect(reads.slice(0, 5).map(([start, end]) => end - start)).toEqual([65536, 131072, 262144, 524288, 1048576]);
    expect(reads.length).toBeLessThanOrEqual(7);
  });

  it('lets go of the shared piece used longest ago, whichever thread read it, at most KEEP_PIECES shared pieces for the run', () => {
    // Each read of a small file from its start reads ahead (to the file's end): a shared piece. Before WW4m each thread
    // kept KEEP_PIECES of its own: with two threads, nothing went.
    const files: Record<string, Uint8Array> = {};
    for (let i = 0; i <= KEEP_PIECES; i++) files[`f${i}`] = new Uint8Array(200).fill(i);
    const { a, b, mainReader, threadReader } = threadsOf(files);
    const fds = Object.keys(files).map((name) => a.open(name).fd);
    for (let i = 0; i < KEEP_PIECES; i++) preadChecked(i % 2 === 0 ? a : b, fds[i]!, files[`f${i}`]!, 0, 10);
    // f0 is used again (by the other thread): f1 is now the one used longest ago, and goes for the last file's.
    preadChecked(b, fds[0]!, files.f0!, 50, 10);
    preadChecked(b, fds[KEEP_PIECES]!, files[`f${KEEP_PIECES}`]!, 0, 10);
    mainReader.reads.length = 0;
    threadReader.reads.length = 0;
    preadChecked(a, fds[0]!, files.f0!, 100, 10);
    preadChecked(b, fds[3]!, files.f3!, 100, 10);
    expect(mainReader.reads).toEqual([]);
    expect(threadReader.reads).toEqual([]);
    // f1 was read by this thread: the run's shared piece used longest ago went all the same (a read elsewhere now, which
    // takes the whole file, its one block).
    preadChecked(b, fds[1]!, files.f1!, 100, 10);
    expect(threadReader.reads).toEqual([[0, 200]]);
  });

  it("keeps the run's shared bytes as its threads start and return, and gives the next run none of them; a thread's own bytes go with it", () => {
    const first = new Uint8Array(100).map((_, k) => (k * 7) % 251);
    const index = new Uint8Array(50).map((_, k) => (k * 3) % 251);
    const { list, main, thread, a, b, mainReader, threadReader, contents } = threadsOf({ 'db.pin': first, 'db.phr': index });
    const { fd } = a.open('db.pin');
    const own = a.open('db.phr').fd;
    // The thread's read from the file's start reads ahead (a shared piece: a block); its read elsewhere stays its own (the
    // whole file of 50 bytes, its one block).
    preadChecked(b, fd, first, 0, 9);
    preadChecked(b, own, index, 5, 10);
    expect(main.keptBytes).toBe(BLOCK_BYTES + 50);
    // The thread returns (`take([], undefined)`) and another starts with the run's files and store: the shared bytes stay
    // the run's, the thread's own went with it.
    thread.take([], undefined);
    expect(main.keptBytes).toBe(BLOCK_BYTES);
    thread.take(list, main.kept);
    preadChecked(a, fd, first, 0, 9);
    preadChecked(b, own, index, 5, 10);
    expect(mainReader.reads).toEqual([]);
    expect(threadReader.reads).toEqual([
      [0, 100],
      [0, 50],
      [0, 50],
    ]);
    // The next run: a file of the same name and size, other bytes.
    const other = new Uint8Array(100).map((_, k) => (k * 11 + 1) % 251);
    const next = [{ name: 'db.pin', file: new Blob([other as BlobPart]) }];
    contents.set(next[0]!.file, other);
    main.open(next, { threads: 2 });
    thread.take(next, main.kept);
    expect(main.keptBytes).toBe(0);
    const again = a.open('db.pin').fd;
    preadChecked(b, again, other, 0, 9);
    preadChecked(a, again, other, 0, 9);
    expect(threadReader.reads.slice(3)).toEqual([[0, 100]]);
    expect(mainReader.reads).toEqual([]);
  });

  it("gives each run a store of its own, which goes with the run; a thread of a run that starts late reads through that run's", () => {
    // Before R1 of WW4m a thread took the store's run number as it took the files: a thread of the first run that started
    // after the next run's files were opened kept the first run's bytes as the next run's, which the next run then read.
    const first = new TextEncoder().encode('first run');
    const { list, main, thread, a, b, mainReader, threadReader, contents } = threadsOf({ 'db.pin': first });
    const firstKept = main.kept;
    expect(firstKept).toBeInstanceOf(SharedArrayBuffer);
    const other = new TextEncoder().encode('other run');
    const next = [{ name: 'db.pin', file: new Blob([other as BlobPart]) }];
    contents.set(next[0]!.file, other);
    main.open(next, { threads: 2 });
    expect(main.kept).toBeInstanceOf(SharedArrayBuffer);
    expect(main.kept).not.toBe(firstKept);
    // The first run's thread takes its start only now: the first run's files and store.
    thread.take(list, firstKept);
    const { fd } = a.open('db.pin');
    preadChecked(b, fd, first, 0, 9);
    preadChecked(a, fd, other, 0, 9);
    expect(threadReader.reads).toEqual([[0, 9]]);
    expect(mainReader.reads).toEqual([[0, 9]]);
    // The runs end: no store is held, as no piece was before WW4m once a run ended.
    main.open([]);
    thread.take([], undefined);
    expect(main.kept).toBeUndefined();
    expect(thread.kept).toBeUndefined();
    expect(main.keptBytes).toBe(0);
    // A serial directory's store is an ArrayBuffer of the run's own.
    const serial = binaryDirectoryOf({ a: new Uint8Array(10) }).directory;
    expect(serial.kept).toBeInstanceOf(ArrayBuffer);
    expect(serial.kept).not.toBeInstanceOf(SharedArrayBuffer);
  });

  it("gives the run back a thread's bytes asked again when its worker ends; after a cancel the next run's store starts with none (line WPUB-COLTITLE, DECISIONS 80)", () => {
    /** The store's words AGAIN_ALL and AGAIN_N (kept-store.ts): the bytes and the pieces asked again of the whole run. */
    const againWords = (kept: ArrayBuffer | SharedArrayBuffer | undefined) => {
      const ints = new Int32Array(kept!, 0, 12);
      return [Atomics.load(ints, 10), Atomics.load(ints, 11)];
    };
    /** Through `g`: a read in the file's second block, one in its third, then the first again, which asks again for its block. */
    const askAgain = (g: ReturnType<typeof guest>, fd: number, bytes: Uint8Array) => {
      preadChecked(g, fd, bytes, BLOCK_BYTES + 100, 10);
      preadChecked(g, fd, bytes, 2 * BLOCK_BYTES + 100, 10);
      preadChecked(g, fd, bytes, BLOCK_BYTES + 100, 10);
    };
    const nsq = new Uint8Array(4 * BLOCK_BYTES).map((_, k) => (k * 13 + (k >> 9)) % 251);
    const { table, list, main, thread, a, b, threadReader, contents } = threadsOf({ 'db.nsq': nsq });
    const { fd } = a.open('db.nsq');
    const firstKept = main.kept;
    askAgain(b, fd, nsq);
    expect(threadReader.reads).toEqual([
      [BLOCK_BYTES, 2 * BLOCK_BYTES],
      [2 * BLOCK_BYTES, 3 * BLOCK_BYTES],
    ]);
    expect(againWords(firstKept)).toEqual([BLOCK_BYTES, 1]);
    // The thread returns (thread-worker.ts: `take([], undefined)`, also after a fault): its share goes back to the run.
    thread.take([], undefined);
    expect(againWords(firstKept)).toEqual([0, 0]);
    expect(main.keptBytes).toBe(0);
    // Another thread of the run starts and asks again; then the run is cancelled: its thread workers end without
    // returning, and the Engine worker's next run opens a store of its own, with nothing asked again in it.
    thread.take(list, firstKept);
    askAgain(b, fd, nsq);
    expect(againWords(firstKept)).toEqual([BLOCK_BYTES, 1]);
    const other = new Uint8Array(4 * BLOCK_BYTES).map((_, k) => (k * 7 + 3) % 251);
    const next = [{ name: 'db.nsq', file: new Blob([other as BlobPart]) }];
    contents.set(next[0]!.file, other);
    main.open(next, { threads: 2 });
    const nextKept = main.kept;
    expect(nextKept).not.toBe(firstKept);
    expect(againWords(nextKept)).toEqual([0, 0]);
    // The next run's thread (a new worker) asks again in the next run's store only, and gives it back as it returns.
    const nextReader = syncReader(contents);
    const fresh = new RunDirectory(table, nextReader.read);
    fresh.take(next, nextKept);
    askAgain(guest(fresh), a.open('db.nsq').fd, other);
    expect(nextReader.reads).toEqual([
      [BLOCK_BYTES, 2 * BLOCK_BYTES],
      [2 * BLOCK_BYTES, 3 * BLOCK_BYTES],
    ]);
    expect(againWords(nextKept)).toEqual([BLOCK_BYTES, 1]);
    main.open([]);
    fresh.take([], undefined);
    expect(againWords(nextKept)).toEqual([0, 0]);
  });

  it("lets go of a removed user's file's bytes once no descriptor has it open", () => {
    const w = writableOf({ 'a.fa': '>a\nACGT\n', 'b.fa': '>b\nTTTT\n' });
    expect(w.contents('a.fa')).toBe('>a\nACGT\n');
    expect(w.contents('b.fa')).toBe('>b\nTTTT\n');
    const both = w.directory.keptBytes;
    expect(w.unlink('a.fa')).toBe(ERRNO.SUCCESS);
    expect(w.directory.keptBytes * 2).toBe(both);
    w.reader.reads.length = 0;
    expect(w.contents('b.fa')).toBe('>b\nTTTT\n');
    expect(w.reader.reads).toEqual([]);
  });
});

/** The files that a run left, in the order of their ends, with the bytes that its frames wrote (each frame at most a chunk). */
function writtenOf({ directory, frames }: { readonly directory: RunDirectory; readonly frames: readonly DirectoryFrame[] }): Array<[string, Uint8Array]> {
  directory.giveWritten();
  const open = new Map<number, Uint8Array>();
  const ended: Array<[string, Uint8Array]> = [];
  for (const frame of frames) {
    if (frame.kind === 'begin') {
      expect(open.has(frame.number)).toBe(false);
      open.set(frame.number, new Uint8Array(0));
      continue;
    }
    const held = open.get(frame.number)!;
    const resized = (length: number) => {
      const bytes = new Uint8Array(length);
      bytes.set(held.subarray(0, length));
      return bytes;
    };
    if (frame.kind === 'bytes') {
      expect(frame.bytes.length).toBeLessThanOrEqual(CHUNK_BYTES);
      const bytes = resized(Math.max(held.length, frame.offset + frame.bytes.length));
      bytes.set(frame.bytes, frame.offset);
      open.set(frame.number, bytes);
    } else if (frame.kind === 'truncate') open.set(frame.number, resized(frame.length));
    else {
      open.delete(frame.number);
      if (frame.kind === 'end') ended.push([frame.name, held]);
    }
  }
  expect([...open.keys()]).toEqual([]);
  return ended;
}

const textOf = (bytes: Uint8Array) => new TextDecoder().decode(bytes);

/** A tool run's directory over `files` (writable), with the calls that Rust's `std::fs` makes on WASI. */
function writableOf(files: Record<string, string | Uint8Array>, pages?: number) {
  const contents = new Map<Blob, Uint8Array>();
  const list = Object.entries(files).map(([name, value]) => {
    const data = typeof value === 'string' ? new TextEncoder().encode(value) : value;
    const file = new Blob([data as BlobPart]);
    contents.set(file, data);
    return { name, file };
  });
  const reader = syncReader(contents);
  const directory = new RunDirectory(undefined, reader.read);
  const frames: DirectoryFrame[] = [];
  directory.open(list, { writable: true, give: (frame) => frames.push(frame) });
  const g = guest(directory, pages);
  const OUT = 2048;
  const IOVS = 3072;
  const DATA = 4096;
  const SECOND_PATH = 1536;
  const encoder = new TextEncoder();
  const memory8 = () => new Uint8Array(g.view().buffer);
  /** Puts the parts into the guest's memory as vectors; returns their count. */
  const vectors = (parts: Array<string | Uint8Array>) => {
    let at = DATA;
    parts.forEach((part, i) => {
      const data = typeof part === 'string' ? encoder.encode(part) : part;
      memory8().set(data, at);
      g.view().setUint32(IOVS + 8 * i, at, true);
      g.view().setUint32(IOVS + 8 * i + 4, data.length, true);
      at += data.length;
    });
    return parts.length;
  };
  const twoPaths = (from: string, to: string) => {
    const [fromAt, fromLength] = g.path(from);
    const data = encoder.encode(to);
    memory8().set(data, SECOND_PATH);
    return [fromAt, fromLength, SECOND_PATH, data.length] as const;
  };
  return {
    ...g,
    directory,
    frames,
    files: list,
    reader,
    /** `path_open` as Rust's `OpenOptions` asks: the rights of reading and writing, O_APPEND, O_CREAT, O_EXCL, O_TRUNC. */
    openWith(name: string, how: { read?: boolean; write?: boolean; append?: boolean; create?: boolean; truncate?: boolean; createNew?: boolean }) {
      const rights = (how.read ? RIGHT_FD_READ : 0n) | (how.write || how.append ? RIGHT_FD_WRITE : 0n);
      const oflags = (how.create || how.createNew ? OFLAGS_CREAT : 0) | (how.createNew ? 4 : 0) | (how.truncate ? OFLAGS_TRUNC : 0);
      const errno = g.wasi.path_open!(PREOPEN_FD, 0, ...g.path(name), oflags, rights, 0n, how.append ? 1 : 0, OUT);
      return { errno, fd: g.view().getUint32(OUT, true) };
    },
    write(fd: number, ...parts: Array<string | Uint8Array>) {
      const errno = g.wasi.fd_write!(fd, IOVS, vectors(parts), OUT);
      return { errno, count: errno === 0 ? g.view().getUint32(OUT, true) : 0 };
    },
    pwrite(fd: number, part: string, offset: bigint) {
      const errno = g.wasi.fd_pwrite!(fd, IOVS, vectors([part]), offset, OUT);
      return { errno, count: errno === 0 ? g.view().getUint32(OUT, true) : 0 };
    },
    tell(fd: number) {
      expect(g.wasi.fd_tell!(fd, OUT)).toBe(ERRNO.SUCCESS);
      return g.view().getBigUint64(OUT, true);
    },
    /** The whole file `name`, read through a descriptor of its own. */
    contents(name: string): string {
      const { errno, fd } = this.openWith(name, { read: true });
      expect(errno, name).toBe(ERRNO.SUCCESS);
      let text = '';
      for (;;) {
        const part = g.read(fd, 1000);
        expect(part.errno).toBe(ERRNO.SUCCESS);
        if (part.bytes === '') break;
        text += part.bytes;
      }
      expect(g.wasi.fd_close!(fd)).toBe(ERRNO.SUCCESS);
      return text;
    },
    fstat(fd: number) {
      expect(g.wasi.fd_filestat_get!(fd, OUT)).toBe(ERRNO.SUCCESS);
      return { type: g.view().getUint8(OUT + 16), nlink: g.view().getBigUint64(OUT + 24, true), size: g.view().getBigUint64(OUT + 32, true), mtime: g.view().getBigUint64(OUT + 48, true) };
    },
    fdstat(fd: number) {
      expect(g.wasi.fd_fdstat_get!(fd, OUT)).toBe(ERRNO.SUCCESS);
      return { flags: g.view().getUint16(OUT + 2, true), rights: g.view().getBigUint64(OUT + 8, true) };
    },
    mkdir: (name: string) => g.wasi.path_create_directory!(PREOPEN_FD, ...g.path(name)),
    unlink: (name: string) => g.wasi.path_unlink_file!(PREOPEN_FD, ...g.path(name)),
    rmdir: (name: string) => g.wasi.path_remove_directory!(PREOPEN_FD, ...g.path(name)),
    rename(from: string, to: string) {
      const [fromAt, fromLength, toAt, toLength] = twoPaths(from, to);
      return g.wasi.path_rename!(PREOPEN_FD, fromAt, fromLength, PREOPEN_FD, toAt, toLength);
    },
    /** The names of a folder's listing from `cookie` in a buffer of `room` bytes, and the cookie after the last. */
    list(fd: number, room: number, cookie = 0n) {
      const BUFFER = 8192;
      expect(g.wasi.fd_readdir!(fd, BUFFER, room, cookie, OUT)).toBe(ERRNO.SUCCESS);
      const used = g.view().getUint32(OUT, true);
      const names: string[] = [];
      let next = cookie;
      for (let at = BUFFER; at + 24 <= BUFFER + used; ) {
        const length = g.view().getUint32(at + 16, true);
        if (at + 24 + length > BUFFER + used) break;
        names.push(new TextDecoder().decode(new Uint8Array(g.view().buffer, at + 24, length)));
        next = g.view().getBigUint64(at, true);
        at += 24 + length;
      }
      return { names, next };
    },
  };
}

describe("a tool run's writable directory", () => {
  it('makes, writes and reads back a file, as `File::create`, `write_vectored` and `File::open` do', () => {
    const w = writableOf({});
    const made = w.openWith('db.pin', { write: true, create: true, truncate: true });
    expect(made.errno).toBe(ERRNO.SUCCESS);
    expect(w.write(made.fd, 'hello ')).toEqual({ errno: 0, count: 6 });
    expect(w.write(made.fd, 'wor', 'ld')).toEqual({ errno: 0, count: 5 });
    expect(w.stat('db.pin')).toEqual({ errno: 0, type: FILETYPE_REGULAR_FILE, size: 11n });
    expect(w.fstat(made.fd)).toMatchObject({ type: FILETYPE_REGULAR_FILE, nlink: 1n, size: 11n });
    expect(w.fstat(made.fd).mtime).toBeGreaterThan(0n);
    // Open for writing only: a read is EBADF, as Linux's read of an O_WRONLY descriptor; the rights say so.
    expect(w.read(made.fd, 4).errno).toBe(ERRNO.BADF);
    expect(w.fdstat(made.fd).rights & RIGHT_FD_WRITE).toBe(RIGHT_FD_WRITE);
    expect(w.fdstat(made.fd).rights & RIGHT_FD_READ).toBe(0n);
    expect(w.contents('db.pin')).toBe('hello world');
    const reading = w.openWith('db.pin', { read: true });
    expect(w.fdstat(reading.fd).rights & RIGHT_FD_WRITE).toBe(0n);
    // Open for reading: a write is EBADF and a cut EINVAL (Linux's ftruncate).
    expect(w.write(reading.fd, 'x').errno).toBe(ERRNO.BADF);
    expect(w.wasi.fd_filestat_set_size!(reading.fd, 0n)).toBe(ERRNO.INVAL);
    expect(w.wasi.fd_allocate!(reading.fd, 0n, 1n)).toBe(ERRNO.BADF);
    // `create_new` of a name that is there is EEXIST; a missing name ENOENT without O_CREAT and in a missing folder;
    // `x/` with O_CREAT EISDIR; a name after a file ENOTDIR.
    expect(w.openWith('db.pin', { write: true, createNew: true }).errno).toBe(ERRNO.EXIST);
    expect(w.openWith('none', { read: true }).errno).toBe(ERRNO.NOENT);
    expect(w.openWith('no/x', { write: true, create: true }).errno).toBe(ERRNO.NOENT);
    expect(w.openWith('new/', { write: true, create: true }).errno).toBe(ERRNO.ISDIR);
    expect(w.openWith('db.pin/x', { write: true, create: true }).errno).toBe(ERRNO.NOTDIR);
    expect(w.wasi.path_open!(PREOPEN_FD, 0, ...w.path('dir'), OFLAGS_CREAT | OFLAGS_DIRECTORY, RIGHT_FD_READ, 0n, 0, 2048)).toBe(ERRNO.INVAL);
    // O_TRUNC empties it.
    const again = w.openWith('db.pin', { write: true, truncate: true });
    expect(w.stat('db.pin').size).toBe(0n);
    expect(w.write(again.fd, 'new').count).toBe(3);
    // Not a link; syncs succeed.
    expect(w.wasi.path_readlink!(PREOPEN_FD, ...w.path('db.pin'), 0, 0, 2048)).toBe(ERRNO.INVAL);
    expect(w.wasi.fd_sync!(again.fd)).toBe(ERRNO.SUCCESS);
    expect(writtenOf(w).map(([name, bytes]) => [name, textOf(bytes)])).toEqual([['db.pin', 'new']]);
  });

  it('writes at the position, past the end with a hole of zeros, and at the end for O_APPEND, pwrite too (Linux)', () => {
    const w = writableOf({});
    const { fd } = w.openWith('f', { read: true, write: true, create: true });
    w.write(fd, 'abc');
    expect(w.seek(fd, 5n, 0)).toEqual({ errno: 0, at: 5n });
    w.write(fd, 'Z');
    expect(w.pread(fd, 10, 0n).bytes).toBe('abc\0\0Z');
    w.seek(fd, 1n, 0);
    w.write(fd, 'B');
    // pwrite writes at its offset and leaves the position.
    expect(w.pwrite(fd, 'C', 2n)).toEqual({ errno: 0, count: 1 });
    expect(w.tell(fd)).toBe(2n);
    expect(w.seek(fd, 0n, 2)).toEqual({ errno: 0, at: 6n });
    // A descriptor that appends writes at the end wherever it is, also with pwrite, as Linux's O_APPEND does.
    const log = w.openWith('f', { append: true });
    expect(w.fdstat(log.fd).flags).toBe(1);
    w.write(log.fd, '!');
    w.seek(log.fd, 0n, 0);
    w.write(log.fd, '?');
    expect(w.pwrite(log.fd, '#', 0n).count).toBe(1);
    expect(w.contents('f')).toBe('aBC\0\0Z!?#');
    // fcntl(F_SETFL) sets or clears O_APPEND on a descriptor open for writing, and nothing else.
    expect(w.wasi.fd_fdstat_set_flags!(log.fd, 0)).toBe(ERRNO.SUCCESS);
    w.seek(log.fd, 0n, 0);
    w.write(log.fd, 'a');
    expect(w.contents('f')).toBe('aBC\0\0Z!?#');
    expect(w.wasi.fd_fdstat_set_flags!(log.fd, 4)).toBe(ERRNO.NOTCAPABLE);
    expect(w.wasi.fd_fdstat_set_flags!(w.openWith('f', { read: true }).fd, 1)).toBe(ERRNO.NOTCAPABLE);
    expect(w.pwrite(fd, 'x', -1n).errno).toBe(ERRNO.INVAL);
  });

  it("cuts and extends a file (`set_len`, `fd_allocate`); a user's bytes past a cut do not come back, and its Blob is not changed", async () => {
    const w = writableOf({ u: '0123456789' });
    const { fd } = w.openWith('u', { read: true, write: true });
    // Read first: the user's bytes are then read ahead, and those past the cut must not come back from there either.
    expect(w.contents('u')).toBe('0123456789');
    expect(w.wasi.fd_filestat_set_size!(fd, 4n)).toBe(ERRNO.SUCCESS);
    expect(w.contents('u')).toBe('0123');
    expect(w.wasi.fd_filestat_set_size!(fd, 8n)).toBe(ERRNO.SUCCESS);
    expect(w.contents('u')).toBe('0123\0\0\0\0');
    expect(w.wasi.fd_allocate!(fd, 6n, 6n)).toBe(ERRNO.SUCCESS);
    expect(w.stat('u').size).toBe(12n);
    expect(w.wasi.fd_allocate!(fd, 0n, 2n)).toBe(ERRNO.SUCCESS);
    expect(w.stat('u').size).toBe(12n);
    expect(await w.files[0]!.file.text()).toBe('0123456789');
    expect(writtenOf(w).map(([name, bytes]) => [name, textOf(bytes)])).toEqual([['u', '0123\0\0\0\0\0\0\0\0']]);
  });

  it("writes into a large user's file in its view: the chunks that a write touches take the user's bytes of their range, the rest is read in place", () => {
    const size = 3 * CHUNK_BYTES;
    const big = new Uint8Array(size).map((_, i) => i % 251);
    const w = writableOf({ 'big.fa': big });
    const { fd } = w.openWith('big.fa', { read: true, write: true });
    w.seek(fd, BigInt(CHUNK_BYTES - 2), 0);
    expect(w.write(fd, 'WXYZ').count).toBe(4);
    // The two chunks around the write, each read from the Blob once.
    expect(w.reader.reads).toEqual([
      [0, CHUNK_BYTES],
      [CHUNK_BYTES, 2 * CHUNK_BYTES],
    ]);
    const expected = big.slice();
    expected.set(new TextEncoder().encode('WXYZ'), CHUNK_BYTES - 2);
    w.view().setUint32(3072, 4096, true);
    w.view().setUint32(3076, 8, true);
    expect(w.wasi.fd_pread!(fd, 3072, 1, BigInt(CHUNK_BYTES - 4), 2048)).toBe(ERRNO.SUCCESS);
    expect([...new Uint8Array(w.view().buffer, 4096, 8)]).toEqual([...expected.subarray(CHUNK_BYTES - 4, CHUNK_BYTES + 4)]);
    // A read of the third chunk takes the user's bytes in place: read ahead, as the file was read in order up to there.
    w.reader.reads.length = 0;
    expect(w.pread(fd, 3, BigInt(2 * CHUNK_BYTES)).errno).toBe(ERRNO.SUCCESS);
    expect(w.reader.reads).toEqual([[2 * CHUNK_BYTES, 2 * CHUNK_BYTES + 262144]]);
    expect(w.directory.writtenBytes).toBe(2 * CHUNK_BYTES);
    const [[name, bytes]] = writtenOf(w) as [[string, Uint8Array]];
    expect(name).toBe('big.fa');
    expect(Buffer.from(bytes).equals(Buffer.from(expected))).toBe(true);
    // The chunks were given up as the file went out.
    expect(w.directory.writtenBytes).toBe(0);
  });

  it('makes and removes folders, renames over a name, and removes files, answering as Linux does', () => {
    const w = writableOf({ 'old/db.pin': 'old', 'keep.txt': 'k' });
    expect(w.mkdir('out')).toBe(ERRNO.SUCCESS);
    expect(w.stat('out').type).toBe(FILETYPE_DIRECTORY);
    expect(w.mkdir('out')).toBe(ERRNO.EXIST);
    expect(w.mkdir('out/')).toBe(ERRNO.EXIST);
    expect(w.mkdir('no/x')).toBe(ERRNO.NOENT);
    expect(w.mkdir('keep.txt/x')).toBe(ERRNO.NOTDIR);
    expect(w.mkdir('../x')).toBe(ERRNO.NOTCAPABLE);
    // A volume written under its numbered name, then renamed to the database's name (makeblastdb's last step).
    const volume = w.openWith('out/db.00.pin', { write: true, create: true, truncate: true });
    w.write(volume.fd, 'v');
    expect(w.rename('out/db.00.pin', 'out/db.pin')).toBe(ERRNO.SUCCESS);
    expect(w.stat('out/db.00.pin').errno).toBe(ERRNO.NOENT);
    expect(w.contents('out/db.pin')).toBe('v');
    // A rename over a file replaces it.
    w.write(w.openWith('out/x', { write: true, create: true }).fd, 'X');
    expect(w.rename('out/x', 'out/db.pin')).toBe(ERRNO.SUCCESS);
    expect(w.contents('out/db.pin')).toBe('X');
    expect(w.rename('out/db.pin', 'out/db.pin')).toBe(ERRNO.SUCCESS);
    // A file onto a folder is EISDIR, a folder onto a file ENOTDIR, onto a folder that holds files ENOTEMPTY, into
    // itself EINVAL; `.` and the run directory EBUSY; a missing name ENOENT; a file to `x/` ENOTDIR.
    expect(w.rename('keep.txt', 'out')).toBe(ERRNO.ISDIR);
    expect(w.rename('old', 'keep.txt')).toBe(ERRNO.NOTDIR);
    expect(w.rename('old', 'out')).toBe(ERRNO.NOTEMPTY);
    expect(w.rename('old', 'old/sub')).toBe(ERRNO.INVAL);
    expect(w.rename('.', 'y')).toBe(ERRNO.BUSY);
    expect(w.rename('none', 'y')).toBe(ERRNO.NOENT);
    expect(w.rename('keep.txt', 'y/')).toBe(ERRNO.NOTDIR);
    expect(w.rename('keep.txt/', 'y')).toBe(ERRNO.NOTDIR);
    // unlink: a folder is EISDIR, a missing name ENOENT, `file/` ENOTDIR.
    expect(w.unlink('out')).toBe(ERRNO.ISDIR);
    expect(w.unlink('none')).toBe(ERRNO.NOENT);
    expect(w.unlink('keep.txt/')).toBe(ERRNO.NOTDIR);
    // rmdir: a folder that holds a file is ENOTEMPTY, a file ENOTDIR, `.` EINVAL.
    expect(w.rmdir('out')).toBe(ERRNO.NOTEMPTY);
    expect(w.rmdir('keep.txt')).toBe(ERRNO.NOTDIR);
    expect(w.rmdir('.')).toBe(ERRNO.INVAL);
    expect(w.rmdir('none')).toBe(ERRNO.NOENT);
    // The user's old database goes, and its folder.
    expect(w.unlink('old/db.pin')).toBe(ERRNO.SUCCESS);
    expect(w.rmdir('old/')).toBe(ERRNO.SUCCESS);
    expect(w.stat('old').errno).toBe(ERRNO.NOENT);
    // A folder that is renamed takes its files with it; an empty one onto an empty one replaces it.
    expect(w.mkdir('tmp')).toBe(ERRNO.SUCCESS);
    w.write(w.openWith('tmp/a', { write: true, create: true }).fd, 'A');
    expect(w.mkdir('final')).toBe(ERRNO.SUCCESS);
    expect(w.rename('tmp', 'final')).toBe(ERRNO.SUCCESS);
    expect(w.contents('final/a')).toBe('A');
    expect(w.stat('tmp').errno).toBe(ERRNO.NOENT);
    // The files of the run that are there, by name; the user's file that the run did not change is not one.
    expect(writtenOf(w).map(([name, bytes]) => [name, textOf(bytes)])).toEqual([
      ['final/a', 'A'],
      ['out/db.pin', 'X'],
    ]);
  });

  it('keeps a removed file readable and writable through its descriptors, and leaves it out of what the run leaves', () => {
    const w = writableOf({});
    const lock = w.openWith('db.pdb-lock', { read: true, write: true, create: true });
    w.write(lock.fd, 'L');
    const reading = w.openWith('db.pdb-lock', { read: true });
    expect(w.unlink('db.pdb-lock')).toBe(ERRNO.SUCCESS);
    expect(w.stat('db.pdb-lock').errno).toBe(ERRNO.NOENT);
    expect(w.read(reading.fd, 10).bytes).toBe('L');
    expect(w.fstat(reading.fd).nlink).toBe(0n);
    expect(w.write(lock.fd, 'M').count).toBe(1);
    expect(w.pread(reading.fd, 10, 0n).bytes).toBe('LM');
    expect(w.directory.writtenBytes).toBeGreaterThan(0);
    w.wasi.fd_close!(lock.fd);
    w.wasi.fd_close!(reading.fd);
    // Its bytes go with its last descriptor.
    expect(w.directory.writtenBytes).toBe(0);
    expect(writtenOf(w)).toEqual([]);
  });

  it('lists a folder as it was when the listing began: names that the run removes meanwhile come once', () => {
    const w = writableOf({ 'db/a': 'a', 'db/b': 'b', 'db/c': 'c' });
    w.write(w.openWith('db/d', { write: true, create: true }).fd, 'd');
    const folder = w.openWith('db', { read: true }).fd;
    const first = w.list(folder, 60);
    expect(first.names).toEqual(['.', '..']);
    expect(w.unlink('db/a')).toBe(ERRNO.SUCCESS);
    expect(w.list(folder, 4096, first.next).names).toEqual(['a', 'b', 'c', 'd']);
    expect(w.list(folder, 4096).names).toEqual(['.', '..', 'b', 'c', 'd']);
    expect(w.list(w.openWith('.', { read: true }).fd, 4096).names).toEqual(['.', '..', 'db']);
  });

  it("gives the files that the run made or changed by their names' bytes, a user's file renamed at its new name", () => {
    const w = writableOf({ B: 'b', a: 'a', z: 'zz' });
    expect(w.mkdir('d')).toBe(ERRNO.SUCCESS);
    w.write(w.openWith('d/x', { write: true, create: true }).fd, 'x');
    w.write(w.openWith('a.b', { write: true, create: true }).fd, 'ab');
    expect(w.rename('z', 'é')).toBe(ERRNO.SUCCESS);
    w.write(w.openWith('B', { write: true, append: true }).fd, '+');
    // An empty folder that the run made is not a file of it.
    expect(w.mkdir('empty')).toBe(ERRNO.SUCCESS);
    expect(writtenOf(w).map(([name, bytes]) => [name, textOf(bytes)])).toEqual([
      ['B', 'b+'],
      ['a.b', 'ab'],
      ['d/x', 'x'],
      ['é', 'zz'],
    ]);
    // The next run's files replace what this run made.
    const after: DirectoryFrame[] = [];
    w.directory.open([], { writable: true, give: (frame) => after.push(frame) });
    expect(w.stat('d').errno).toBe(ERRNO.NOENT);
    w.directory.giveWritten();
    expect(after).toEqual([]);
  });

  it("is writable only on an instance of its own table; a search's directory refuses every change with EROFS", () => {
    expect(() => new RunDirectory(new SharedArrayBuffer(TABLE_BYTES), () => new Uint8Array(0)).open([], { writable: true })).toThrow(/serial instance/);
    const { directory } = directoryOf({ 'db/nt.nin': 'x', a: 'a' });
    const g = guest(directory);
    const [from, fromLength] = g.path('a');
    expect(g.wasi.path_rename!(PREOPEN_FD, from, fromLength, PREOPEN_FD, from, fromLength)).toBe(ERRNO.ROFS);
    expect(g.wasi.path_remove_directory!(PREOPEN_FD, ...g.path('db'))).toBe(ERRNO.ROFS);
    expect(g.wasi.path_filestat_set_times!(PREOPEN_FD, 0, ...g.path('a'), 0n, 0n, 8)).toBe(ERRNO.ROFS);
    const { fd } = g.open('a');
    expect(g.wasi.fd_filestat_set_times!(fd, 0n, 0n, 8)).toBe(ERRNO.ROFS);
    expect(g.wasi.fd_pwrite!(fd, 0, 0, 0n, 2048)).toBe(ERRNO.BADF);
    expect(g.wasi.fd_filestat_set_size!(fd, 0n)).toBe(ERRNO.INVAL);
    expect(g.wasi.fd_allocate!(fd, 0n, 1n)).toBe(ERRNO.BADF);
  });
});

describe('the files that a tool run writes, on their way to the receiver while the run goes on', () => {
  const PART = 32 * 1024;
  /** `length` bytes that differ from place to place. */
  const pattern = (length: number, seed = 0) => new Uint8Array(length).map((_, i) => (i * 7 + (i >> 9) + seed) % 251);
  /** Writes `data` in parts, as a stream's buffer goes out. */
  const writeAll = (w: ReturnType<typeof writableOf>, fd: number, data: Uint8Array) => {
    for (let at = 0; at < data.length; at += PART) expect(w.write(fd, data.subarray(at, at + PART)).errno).toBe(ERRNO.SUCCESS);
  };
  const same = (a: Uint8Array, b: Uint8Array) => Buffer.from(a).equals(Buffer.from(b));
  const kinds = (frames: readonly DirectoryFrame[]) => frames.map((frame) => (frame.kind === 'bytes' ? [frame.number, frame.offset, frame.bytes.length] : [frame.number, frame.kind]));

  it('gives the bytes of a file written from its start to its end as they fill a chunk, and holds its first chunk and the one that it fills', () => {
    const w = writableOf({});
    const { fd } = w.openWith('db.00.nsq', { write: true, create: true, truncate: true });
    const data = pattern(4 * CHUNK_BYTES + 5000);
    writeAll(w, fd, data.subarray(0, CHUNK_BYTES));
    // A file of a chunk stays here until it grows.
    expect(w.frames).toEqual([]);
    let most = 0;
    for (let at = CHUNK_BYTES; at < data.length; at += PART) {
      writeAll(w, fd, data.subarray(at, at + PART));
      most = Math.max(most, w.directory.writtenBytes);
    }
    expect(most).toBeLessThanOrEqual(2 * CHUNK_BYTES);
    expect(kinds(w.frames)).toEqual([[0, 'begin'], [0, 0, CHUNK_BYTES], [0, CHUNK_BYTES, CHUNK_BYTES], [0, 2 * CHUNK_BYTES, CHUNK_BYTES], [0, 3 * CHUNK_BYTES, CHUNK_BYTES]]);
    // Its size and place are the file's, as for one that is kept.
    expect(w.tell(fd)).toBe(BigInt(data.length));
    expect(w.fstat(fd).size).toBe(BigInt(data.length));
    w.wasi.fd_close!(fd);
    // The run renames it at its end: the file comes under its last name.
    expect(w.rename('db.00.nsq', 'db.nsq')).toBe(ERRNO.SUCCESS);
    const [[name, bytes]] = writtenOf(w) as [[string, Uint8Array]];
    expect(name).toBe('db.nsq');
    expect(same(bytes, data)).toBe(true);
    expect(kinds(w.frames).slice(-2)).toEqual([[0, 4 * CHUNK_BYTES, 5000], [0, 'end']]);
    expect(w.directory.writtenBytes).toBe(0);
  });

  it('gives a file that one long write takes past a chunk at once, from its start, and holds its first chunk alone (the sequence of a long record)', () => {
    const data = pattern(5 * CHUNK_BYTES + 5000);
    // The file's first write, and one after a few bytes (`.nsq` begins with a NUL).
    for (const before of [0, 1]) {
      const w = writableOf({}, 100);
      const { fd } = w.openWith('db.nsq', { write: true, create: true });
      if (before > 0) w.write(fd, data.subarray(0, before));
      expect(w.frames).toEqual([]);
      expect(w.write(fd, data.subarray(before)).errno).toBe(ERRNO.SUCCESS);
      expect(kinds(w.frames)).toEqual([[0, 'begin'], ...[0, 1, 2, 3, 4].map((i) => [0, i * CHUNK_BYTES, CHUNK_BYTES])]);
      expect(w.directory.writtenBytes).toBeLessThanOrEqual(CHUNK_BYTES + 8192);
      const [[name, bytes]] = writtenOf(w) as [[string, Uint8Array]];
      expect(name).toBe('db.nsq');
      expect(same(bytes, data)).toBe(true);
    }
  });

  it('gives what it holds of such a file with the close of its last descriptor, and goes on after it when the file is opened again', () => {
    const w = writableOf({});
    const data = pattern(CHUNK_BYTES + 3 * PART);
    const first = w.openWith('a', { write: true, create: true });
    const second = w.openWith('a', { write: true, append: true });
    writeAll(w, first.fd, data);
    w.wasi.fd_close!(first.fd);
    expect(kinds(w.frames)).toEqual([[0, 'begin'], [0, 0, CHUNK_BYTES]]);
    w.wasi.fd_close!(second.fd);
    expect(kinds(w.frames).slice(2)).toEqual([[0, CHUNK_BYTES, 3 * PART]]);
    expect(w.directory.writtenBytes).toBe(CHUNK_BYTES);
    w.write(w.openWith('a', { write: true, append: true }).fd, 'more');
    const [[, bytes]] = writtenOf(w) as [[string, Uint8Array]];
    expect(same(bytes, Buffer.concat([data, Buffer.from('more')]))).toBe(true);
  });

  it("throws for a tool run's directory that was opened without a receiver: its files would be lost", () => {
    const { directory } = writableOf({});
    directory.open([], { writable: true });
    expect(() => directory.giveWritten()).toThrow('opened without `give`');
    directory.open([]);
    expect(() => directory.giveWritten()).not.toThrow();
  });

  it('gives a write before the end of such a file at its offset, writes that follow each other in one frame, and goes on at the end', () => {
    const w = writableOf({});
    const { fd } = w.openWith('db.not', { write: true, create: true });
    const data = pattern(CHUNK_BYTES + 3 * PART);
    writeAll(w, fd, data);
    const table = pattern(3000, 5);
    w.seek(fd, 8n, 0);
    for (let at = 0; at < table.length; at += 8) w.write(fd, table.subarray(at, at + 8));
    w.seek(fd, 0n, 2);
    w.write(fd, 'the end');
    const expected = new Uint8Array(data.length + 7);
    expected.set(data);
    expected.set(table, 8);
    expected.set(new TextEncoder().encode('the end'), data.length);
    const [[, bytes]] = writtenOf(w) as [[string, Uint8Array]];
    expect(same(bytes, expected)).toBe(true);
    expect(kinds(w.frames)).toEqual([[0, 'begin'], [0, 0, CHUNK_BYTES], [0, CHUNK_BYTES, 3 * PART], [0, 8, 3000], [0, data.length, 7], [0, 'end']]);
  });

  it('keeps a file that the run opened for reading too, a file of the user, and one of the folder outside, whole until the run ends', () => {
    const user = pattern(CHUNK_BYTES + 10, 3);
    const w = writableOf({ 'user.log': user });
    const data = pattern(CHUNK_BYTES + 3 * PART, 1);
    const lmdb = w.openWith('db.ndb', { read: true, write: true, create: true, truncate: true });
    writeAll(w, lmdb.fd, data);
    const log = w.openWith('user.log', { write: true, append: true });
    writeAll(w, log.fd, data);
    expect(w.wasi.path_open!(OUTSIDE_FD, 0, ...w.path('up.nsq'), OFLAGS_CREAT, RIGHT_FD_WRITE, 0n, 0, 2048)).toBe(ERRNO.SUCCESS);
    const outside = w.view().getUint32(2048, true);
    writeAll(w, outside, data);
    expect(w.frames).toEqual([]);
    // The bytes of each can be read back.
    expect(w.pread(lmdb.fd, 3, BigInt(CHUNK_BYTES + 1)).errno).toBe(ERRNO.SUCCESS);
    expect(w.wasi.path_open!(OUTSIDE_FD, 0, ...w.path('up.nsq'), 0, RIGHT_FD_READ, 0n, 0, 2048)).toBe(ERRNO.SUCCESS);
    expect(w.pread(w.view().getUint32(2048, true), 3, BigInt(CHUNK_BYTES + 1)).errno).toBe(ERRNO.SUCCESS);
    const files = writtenOf(w);
    expect(files.map(([name]) => name)).toEqual(['db.ndb', 'user.log']);
    expect(same(files[0]![1], data)).toBe(true);
    expect(same(files[1]![1], Buffer.concat([user, data]))).toBe(true);
  });

  it('drops a file that the run removes or renames another over, and takes nothing more of it', () => {
    const w = writableOf({});
    const data = pattern(CHUNK_BYTES + 2 * PART);
    const removed = w.openWith('db.00.nsq', { write: true, create: true });
    writeAll(w, removed.fd, data);
    expect(w.unlink('db.00.nsq')).toBe(ERRNO.SUCCESS);
    expect(w.write(removed.fd, 'more').count).toBe(4);
    expect(w.fstat(removed.fd).size).toBe(BigInt(data.length + 4));
    // What is left of it here goes with its last descriptor.
    w.wasi.fd_close!(removed.fd);
    expect(w.directory.writtenBytes).toBe(0);
    const target = w.openWith('db.nsq', { write: true, create: true });
    writeAll(w, target.fd, data);
    w.write(w.openWith('new', { write: true, create: true }).fd, 'new');
    expect(w.rename('new', 'db.nsq')).toBe(ERRNO.SUCCESS);
    expect(writtenOf(w).map(([name, bytes]) => [name, textOf(bytes)])).toEqual([['db.nsq', 'new']]);
    expect(kinds(w.frames)).toEqual([
      [0, 'begin'],
      [0, 0, CHUNK_BYTES],
      [0, 'drop'],
      [1, 'begin'],
      [1, 0, CHUNK_BYTES],
      [1, 'drop'],
      [2, 'begin'],
      [2, 0, 3],
      [2, 'end'],
    ]);
  });

  it('cuts and extends such a file, and empties one that is opened again', () => {
    const w = writableOf({});
    const data = pattern(CHUNK_BYTES + 3 * PART);
    const first = w.openWith('a', { write: true, create: true });
    writeAll(w, first.fd, data);
    expect(w.wasi.fd_filestat_set_size!(first.fd, BigInt(CHUNK_BYTES + PART))).toBe(ERRNO.SUCCESS);
    w.seek(first.fd, 0n, 2);
    w.write(first.fd, 'x');
    expect(w.wasi.fd_filestat_set_size!(first.fd, BigInt(CHUNK_BYTES + PART + 4))).toBe(ERRNO.SUCCESS);
    const second = w.openWith('b', { write: true, create: true });
    writeAll(w, second.fd, data);
    const again = w.openWith('b', { write: true, create: true, truncate: true });
    expect(again.errno).toBe(ERRNO.SUCCESS);
    w.write(again.fd, 'again');
    expect(w.contents('b')).toBe('again');
    const files = writtenOf(w);
    const expected = new Uint8Array(CHUNK_BYTES + PART + 4);
    expected.set(data.subarray(0, CHUNK_BYTES + PART));
    expected[CHUNK_BYTES + PART] = 'x'.charCodeAt(0);
    expect(files.map(([name]) => name)).toEqual(['a', 'b']);
    expect(same(files[0]![1], expected)).toBe(true);
    expect(textOf(files[1]![1])).toBe('again');
  });

  it('reads the first chunk of such a file back, with what the run wrote into it later (the header of an index file)', () => {
    const w = writableOf({});
    const { fd } = w.openWith('db.00.nin', { write: true, create: true });
    const data = pattern(CHUNK_BYTES + 3 * PART);
    writeAll(w, fd, data);
    // Into the first chunk, and over its end.
    w.seek(fd, 8n, 0);
    w.write(fd, 'table');
    w.seek(fd, BigInt(CHUNK_BYTES - 2), 0);
    w.write(fd, 'over');
    w.wasi.fd_close!(fd);
    expect(w.rename('db.00.nin', 'db.nin')).toBe(ERRNO.SUCCESS);
    const expected = data.slice();
    expected.set(new TextEncoder().encode('table'), 8);
    expected.set(new TextEncoder().encode('over'), CHUNK_BYTES - 2);
    const reading = w.openWith('db.nin', { read: true });
    expect(w.pread(reading.fd, 20, 0n)).toEqual({ errno: ERRNO.SUCCESS, bytes: textOf(expected.slice(0, 20)) });
    // A read that goes on past the chunk ends with it, as a read may.
    expect(w.pread(reading.fd, 100, BigInt(CHUNK_BYTES - 10))).toEqual({ errno: ERRNO.SUCCESS, bytes: textOf(expected.slice(CHUNK_BYTES - 10, CHUNK_BYTES)) });
    // At the file's end there is nothing to read, wherever its bytes are.
    expect(w.pread(reading.fd, 10, BigInt(data.length))).toEqual({ errno: ERRNO.SUCCESS, bytes: '' });
    const [[name, bytes]] = writtenOf(w) as [[string, Uint8Array]];
    expect(name).toBe('db.nin');
    expect(same(bytes, expected)).toBe(true);
    expect(w.directory.writtenBytes).toBe(0);
  });

  it('answers a read of bytes that have gone with EIO, and gives no files then: the run did not get what it asked for', () => {
    const w = writableOf({});
    const { fd } = w.openWith('a', { write: true, create: true });
    writeAll(w, fd, pattern(CHUNK_BYTES + 3 * PART));
    const reading = w.openWith('a', { read: true });
    expect(w.pread(reading.fd, 10, BigInt(CHUNK_BYTES)).errno).toBe(ERRNO.IO);
    const frames = w.frames.length;
    expect(() => w.directory.giveWritten()).toThrow("the run read a back after its bytes had left the engine's worker");
    expect(w.frames.length).toBe(frames);
    // The next run starts anew.
    w.directory.open([], { writable: true, give: () => undefined });
    expect(() => w.directory.giveWritten()).not.toThrow();
  });
});

describe('the folder outside the run directory (`/outside`, line NP WW4i)', () => {
  it("is a tool run's empty folder at each run, writable as the directory, apart from it, and no output of the run", () => {
    const w = writableOf({ 'in.fa': '>a\nACGT\n' });
    const OUT = 2048;
    const outsideOpen = (name: string, oflags: number, rights: bigint) => {
      const errno = w.wasi.path_open!(OUTSIDE_FD, 0, ...w.path(name), oflags, rights, 0n, 0, OUT);
      return { errno, fd: w.view().getUint32(OUT, true) };
    };
    // A folder, then a file in it, written and read back, as makeblastdb's database there (`create_dir_all`, `File::create`).
    expect(w.wasi.path_create_directory!(OUTSIDE_FD, ...w.path('0'))).toBe(ERRNO.SUCCESS);
    const made = outsideOpen('0/db.nsq', OFLAGS_CREAT | OFLAGS_TRUNC, RIGHT_FD_WRITE | RIGHT_FD_READ);
    expect(made.errno).toBe(ERRNO.SUCCESS);
    expect(w.write(made.fd, 'ACGT').count).toBe(4);
    expect(w.wasi.path_filestat_get!(OUTSIDE_FD, 0, ...w.path('0/db.nsq'), OUT)).toBe(ERRNO.SUCCESS);
    expect(w.view().getBigUint64(OUT + 32, true)).toBe(4n);
    expect(w.wasi.fd_filestat_get!(OUTSIDE_FD, OUT)).toBe(ERRNO.SUCCESS);
    expect(w.view().getUint8(OUT + 16)).toBe(FILETYPE_DIRECTORY);
    // A name does not leave it (`..` past it), and nothing moves between it and the run's directory (EXDEV).
    expect(outsideOpen('../work/in.fa', 0, RIGHT_FD_READ).errno).toBe(ERRNO.NOTCAPABLE);
    expect(w.open('../outside/0/db.nsq').errno).toBe(ERRNO.NOTCAPABLE);
    const [fromAt, fromLength] = w.path('0/db.nsq');
    const target = new TextEncoder().encode('moved');
    new Uint8Array(w.view().buffer).set(target, 1536);
    expect(w.wasi.path_rename!(OUTSIDE_FD, fromAt, fromLength, PREOPEN_FD, 1536, target.length)).toBe(ERRNO.XDEV);
    // The run's output is the run directory's files alone; the folder outside holds the file until the run removes it.
    expect(writtenOf(w)).toEqual([]);
    expect(w.wasi.path_unlink_file!(OUTSIDE_FD, ...w.path('0/db.nsq'))).toBe(ERRNO.SUCCESS);
    expect(w.wasi.path_remove_directory!(OUTSIDE_FD, ...w.path('0'))).toBe(ERRNO.SUCCESS);
    expect(w.wasi.path_remove_directory!(OUTSIDE_FD, ...w.path('.'))).toBe(ERRNO.INVAL);
    // The next run finds it empty, whatever the last one left.
    expect(w.wasi.path_create_directory!(OUTSIDE_FD, ...w.path('left'))).toBe(ERRNO.SUCCESS);
    w.directory.open([], { writable: true });
    expect(w.wasi.path_filestat_get!(OUTSIDE_FD, 0, ...w.path('left'), OUT)).toBe(ERRNO.NOENT);
    // A search's folder outside is read-only, as its directory.
    w.directory.open([]);
    expect(w.wasi.path_create_directory!(OUTSIDE_FD, ...w.path('x'))).toBe(ERRNO.ROFS);
    expect(outsideOpen('x', OFLAGS_CREAT, RIGHT_FD_WRITE).errno).toBe(ERRNO.ROFS);
  });

  it('enforces Linux NAME_MAX (255 UTF-8 bytes per component) on both /work and /outside', () => {
    const w = writableOf({});
    const OUT = 2048;
    const openAt = (dirfd: number, name: string, oflags: number, rights: bigint) => {
      const errno = w.wasi.path_open!(dirfd, 0, ...w.path(name), oflags, rights, 0n, 0, OUT);
      return { errno, fd: w.view().getUint32(OUT, true) };
    };
    const ascii255 = 'A'.repeat(255);
    const ascii256 = 'A'.repeat(256);
    // 85 * 3 = 255 UTF-8 bytes (fits); 86 * 3 = 258 UTF-8 bytes (exceeds NAME_MAX even though .length is 86).
    const utf8_255 = '\u3042'.repeat(85);
    const utf8_258 = '\u3042'.repeat(86);
    // 128 * 2 = 256 UTF-8 bytes (exceeds NAME_MAX even though .length is 128).
    const utf8_256 = '\u00e9'.repeat(128);

    for (const dirfd of [PREOPEN_FD, OUTSIDE_FD]) {
      const okAscii = openAt(dirfd, ascii255, OFLAGS_CREAT | OFLAGS_TRUNC, RIGHT_FD_WRITE | RIGHT_FD_READ);
      expect(okAscii.errno, `fd=${dirfd} ascii255`).toBe(ERRNO.SUCCESS);
      w.wasi.fd_close!(okAscii.fd);

      const okUtf8 = openAt(dirfd, utf8_255, OFLAGS_CREAT | OFLAGS_TRUNC, RIGHT_FD_WRITE | RIGHT_FD_READ);
      expect(okUtf8.errno, `fd=${dirfd} utf8_255`).toBe(ERRNO.SUCCESS);
      w.wasi.fd_close!(okUtf8.fd);

      for (const tooLong of [ascii256, utf8_256, utf8_258, `${ascii256}/x`]) {
        expect(openAt(dirfd, tooLong, OFLAGS_CREAT, RIGHT_FD_WRITE).errno, `open fd=${dirfd}`).toBe(ERRNO.NAMETOOLONG);
        expect(w.wasi.path_create_directory!(dirfd, ...w.path(tooLong)), `mkdir fd=${dirfd}`).toBe(ERRNO.NAMETOOLONG);
        expect(w.wasi.path_filestat_get!(dirfd, 0, ...w.path(tooLong), OUT), `stat fd=${dirfd}`).toBe(ERRNO.NAMETOOLONG);
      }

      const [fromAt, fromLength] = w.path(ascii255);
      const targetBytes = new TextEncoder().encode(ascii256);
      new Uint8Array(w.view().buffer).set(targetBytes, 1536);
      expect(w.wasi.path_rename!(dirfd, fromAt, fromLength, dirfd, 1536, targetBytes.length)).toBe(ERRNO.NAMETOOLONG);
    }
    expect(writtenOf(w).map(([name]) => name)).toEqual([ascii255, utf8_255]);
  });
});

describe("a user's file that comes with the marks of its blocks", () => {
  /** The store reads a block of its own for a read elsewhere: it lies in one of these. */
  const BLOCK = BLOCK_BYTES;
  /** `length` letters, not the same ones in any two blocks. */
  const letters = (length: number, step = 7) => new Uint8Array(length).map((_, i) => 65 + ((i * step + Math.floor(i / 256)) % 26));
  const marksOf = (bytes: Uint8Array, blockBytes = BLOCK): FileBlocks => ({
    blockBytes,
    marks: Array.from({ length: Math.ceil(bytes.length / blockBytes) }, (_, i) => blockMark(bytes.subarray(i * blockBytes, (i + 1) * blockBytes))),
  });
  /** The file `name` as the page read it, with its marks. */
  const pageRead = (name: string, bytes: Uint8Array, blockBytes = BLOCK): DirectoryFile => ({ name, file: new Blob([bytes as BlobPart]), blocks: marksOf(bytes, blockBytes) });
  const changedAt = (bytes: Uint8Array, at: number) => bytes.map((byte, i) => (i === at ? byte ^ 1 : byte));

  it('gives a block without a mark that of its first reading, which a later one is compared with', () => {
    // Blocks larger than what a read keeps: the second read of the block goes to the browser again.
    const size = 1024 * 1024;
    const bytes = letters(3 * size);
    const whole = pageRead('a.fa', bytes, size);
    const file: DirectoryFile = { ...whole, blocks: { blockBytes: size, marks: [whole.blocks!.marks[0], undefined, undefined] } };
    const disk = diskOf([[file, bytes]]);
    const directory = new RunDirectory(undefined, disk.reader);
    directory.open([file]);
    const g = guest(directory);
    const { fd } = g.open('a.fa');
    expect(g.pread(fd, 10, BigInt(size)).errno).toBe(ERRNO.SUCCESS);
    expect(directory.marks).toEqual(new Map([['a.fa', [whole.blocks!.marks[0], whole.blocks!.marks[1], undefined]]]));
    g.pread(fd, 10, 0n);
    disk.put(file, changedAt(bytes, size + 4000));
    expect(g.pread(fd, 10, BigInt(size + 900_000)).errno).toBe(ERRNO.IO);
    expect(directory.refused).toMatchObject({ fileName: 'a.fa' });
  });

  /** What the browser gives now for each File: its bytes (or fewer), or the error of its read. */
  function diskOf(given: Array<[DirectoryFile, Uint8Array | DOMException]>) {
    const contents = new Map<Blob, Uint8Array>();
    const failing = new Map<Blob, DOMException>();
    const put = (file: DirectoryFile, now: Uint8Array | DOMException) => {
      failing.delete(file.file);
      if (now instanceof DOMException) failing.set(file.file, now);
      else contents.set(file.file, now);
    };
    for (const [file, now] of given) put(file, now);
    const { read, reads } = syncReader(contents);
    const reader: BlobReader = (blob, start, end) => {
      const error = failing.get(blob);
      if (error !== undefined) throw error;
      return read(blob, start, end);
    };
    return { put, reads, reader };
  }

  /** A run's directory of one file, `db/a.fa` as the page read it, on a disk that holds `now`. */
  function oneFile(bytes: Uint8Array, now: Uint8Array | DOMException = bytes, blockBytes = BLOCK) {
    const file = pageRead('db/a.fa', bytes, blockBytes);
    const disk = diskOf([[file, now]]);
    const directory = new RunDirectory(undefined, disk.reader);
    directory.open([file]);
    return { file, disk, directory, g: guest(directory) };
  }

  it('gives a file that is as the page read it byte for byte, and reads each of its blocks once for reads in order', () => {
    // Blocks larger than the first reads ahead (64, 128 and 256 KiB): each read ahead goes on in the block of the one before.
    const bytes = letters(1_000_000);
    const { directory, disk, g } = oneFile(bytes, bytes, 300_000);
    const { fd } = g.open('db/a.fa');
    let text = '';
    for (;;) {
      const part = g.read(fd, 20_000, 10_000);
      expect(part.errno).toBe(ERRNO.SUCCESS);
      if (part.bytes === '') break;
      text += part.bytes;
    }
    expect(text === textOf(bytes)).toBe(true);
    expect(disk.reads).toEqual([[0, 300_000], [300_000, 600_000], [600_000, 900_000], [900_000, 1_000_000]]);
    expect(directory.refused).toBeUndefined();
  });

  it('gives the reads within the block that it read last from there: the store gets no copy of them', () => {
    const bytes = letters(600_000);
    const { directory, disk, g } = oneFile(bytes, bytes, 300_000);
    const { fd } = g.open('db/a.fa');
    let text = '';
    while (text.length < 300_000) {
      text += g.read(fd, 20_000).bytes;
      // The block, and the piece of the read that it was read for (FIRST_AHEAD_BYTES).
      expect(directory.keptBytes).toBe(300_000 + 65_536);
    }
    expect(text === textOf(bytes.subarray(0, 300_000))).toBe(true);
    // A read over its end takes the next one.
    expect(g.pread(fd, 20, 299_990n).bytes).toBe(textOf(bytes.subarray(299_990, 300_010)));
    expect(disk.reads.map(([start]) => start)).toContain(300_000);
  });

  it('reads the whole blocks that a read elsewhere lies in, keeps the last one, and counts it in what the reads keep', () => {
    const bytes = letters(5 * BLOCK + 100);
    const { directory, disk } = oneFile(bytes);
    const g = guest(directory, 3);
    const { fd } = g.open('db/a.fa');
    const at = (offset: number, length: number) => expect(g.pread(fd, length, BigInt(offset))).toEqual({ errno: 0, bytes: textOf(bytes.subarray(offset, offset + length)) });
    at(BLOCK + 50, 10);
    expect(directory.keptBytes).toBe(2 * BLOCK);
    at(BLOCK + 2000, 10);
    expect(disk.reads).toEqual([[BLOCK, 2 * BLOCK]]);
    // Over the end of a block and two whole ones, to the last block, which is what is left of the file.
    at(3 * BLOCK - 5, 10);
    at(4 * BLOCK - 1, BLOCK + 101);
    expect(disk.reads.slice(1)).toEqual([[2 * BLOCK, 3 * BLOCK], [3 * BLOCK, 4 * BLOCK], [4 * BLOCK, 5 * BLOCK], [5 * BLOCK, 5 * BLOCK + 100]]);
    directory.open([]);
    expect(directory.keptBytes).toBe(0);
  });

  const bytes = letters(5 * BLOCK + 100);
  it.each<[string, Uint8Array | DOMException, number]>([
    ['another letter in the block', changedAt(bytes, 3 * BLOCK + 4000), 3 * BLOCK],
    ['another letter in the last block, which is shorter', changedAt(bytes, bytes.length - 1), 5 * BLOCK],
    ['a file cut in the block', bytes.slice(0, 3 * BLOCK + 4000), 3 * BLOCK],
    ['a file cut before the block', bytes.slice(0, 2 * BLOCK), 3 * BLOCK],
    ['a read that the browser refuses', new DOMException('the file changed', 'NotReadableError'), 3 * BLOCK],
    ['a file that is gone', new DOMException('no such file', 'NotFoundError'), 3 * BLOCK],
  ])('refuses the run the file: %s', (_, now, offset) => {
    const { file, disk, directory, g } = oneFile(bytes);
    const { fd } = g.open('db/a.fa');
    expect(g.pread(fd, 10, BigInt(BLOCK)).errno).toBe(ERRNO.SUCCESS);
    disk.put(file, now);
    // The bytes that the engine asks for are the same: the block that they lie in is not.
    expect(g.pread(fd, 10, BigInt(offset))).toEqual({ errno: ERRNO.IO, bytes: '' });
    const { refused } = directory;
    expect(refused).toBeInstanceOf(RunFileChangedError);
    expect(refused).toMatchObject({ name: 'RunFileChangedError', fileName: 'db/a.fa', message: 'The file db/a.fa is not as the page read it: it was changed, moved or deleted' });
    // With the browser's reason, where it gave one.
    expect(refused!.cause).toBe(now instanceof DOMException ? now : undefined);
    // Nothing of the failed read is kept, and a file that is as it was again gives its bytes; the run stays without a result.
    expect(g.pread(fd, 10, BigInt(offset)).errno).toBe(ERRNO.IO);
    disk.put(file, bytes);
    expect(g.pread(fd, 10, BigInt(offset))).toEqual({ errno: 0, bytes: textOf(bytes.subarray(offset, offset + 10)) });
    expect(directory.refused?.fileName).toBe('db/a.fa');
  });

  it('does not open a file of another size than its marks are of', () => {
    const directory = new RunDirectory(undefined, () => new Uint8Array(0));
    const { blocks } = pageRead('a.fa', bytes);
    for (const length of [0, 5 * BLOCK, 6 * BLOCK + 1]) {
      const other = { name: 'a.fa', file: new Blob([letters(length) as BlobPart]), blocks: blocks! };
      let error: unknown;
      try {
        directory.open([other]);
      } catch (thrown) {
        error = thrown;
      }
      expect(error, String(length)).toBeInstanceOf(RunFileChangedError);
      expect((error as RunFileChangedError).fileName).toBe('a.fa');
    }
    // A file without a byte has no block.
    directory.open([pageRead('none.fa', new Uint8Array(0))]);
    const g = guest(directory);
    expect(g.read(g.open('none.fa').fd, 10)).toEqual({ errno: 0, bytes: '' });
    expect(directory.refused).toBeUndefined();
  });

  it('gives a file without marks as the browser gives it, also beside one that has them', () => {
    const plain: DirectoryFile = { name: 'b.fa', file: new Blob([bytes as BlobPart]) };
    const checked = pageRead('a.fa', bytes);
    const now = changedAt(bytes, 5);
    const disk = diskOf([[checked, bytes], [plain, now]]);
    const directory = new RunDirectory(undefined, disk.reader);
    directory.open([checked, plain]);
    const g = guest(directory);
    expect(g.pread(g.open('b.fa').fd, 10, 1n)).toEqual({ errno: 0, bytes: textOf(now.subarray(1, 11)) });
    expect(disk.reads).toEqual([[0, BLOCK]]);
    expect(g.pread(g.open('a.fa').fd, 10, 1n)).toEqual({ errno: 0, bytes: textOf(bytes.subarray(1, 11)) });
    expect(directory.refused).toBeUndefined();
  });

  it('gives of two files that have marks the bytes of the one that is read, also of a block with the same number', () => {
    const list = [pageRead('a.fa', bytes), pageRead('b.fa', letters(bytes.length, 11))];
    const disk = diskOf([[list[0]!, bytes], [list[1]!, letters(bytes.length, 11)]]);
    const directory = new RunDirectory(undefined, disk.reader);
    directory.open(list);
    const g = guest(directory);
    const [a, b] = [g.open('a.fa').fd, g.open('b.fa').fd];
    for (const offset of [BLOCK + 50, BLOCK + 2000]) {
      expect(g.pread(a, 10, BigInt(offset))).toEqual({ errno: 0, bytes: textOf(bytes.subarray(offset, offset + 10)) });
      expect(g.pread(b, 10, BigInt(offset))).toEqual({ errno: 0, bytes: textOf(letters(bytes.length, 11).subarray(offset, offset + 10)) });
    }
    expect(directory.refused).toBeUndefined();
  });

  it('holds one block at a time: the last one goes before the next is read', () => {
    const file = pageRead('a.fa', bytes);
    const held: number[] = [];
    const disk = diskOf([[file, bytes]]);
    const directory: RunDirectory = new RunDirectory(undefined, (blob, start, end) => {
      held.push(directory.keptBytes);
      return disk.reader(blob, start, end);
    });
    directory.open([file]);
    const g = guest(directory);
    const { fd } = g.open('a.fa');
    expect(g.pread(fd, 10, BigInt(BLOCK + 50)).errno).toBe(ERRNO.SUCCESS);
    expect(g.pread(fd, 10, BigInt(3 * BLOCK + 50)).errno).toBe(ERRNO.SUCCESS);
    // At the second read, only what the store keeps of the first one.
    expect(held).toEqual([0, BLOCK]);
    expect(directory.keptBytes).toBe(3 * BLOCK);
  });

  it('refuses the run a file that a thread of it could not read, the first one of them', () => {
    const table = new SharedArrayBuffer(TABLE_BYTES);
    const list = [pageRead('db.nin', bytes), pageRead('db.nsq', letters(3 * BLOCK, 11))];
    const disk = diskOf([[list[0]!, changedAt(bytes, 0)], [list[1]!, new DOMException('the file changed', 'NotReadableError')]]);
    const main = new RunDirectory(table, disk.reader);
    main.open(list, { threads: 2 });
    const thread = new RunDirectory(table, disk.reader);
    thread.take(list, main.kept);
    const a = guest(main);
    const b = guest(thread);
    expect(b.pread(a.open('db.nsq').fd, 10, 0n).errno).toBe(ERRNO.IO);
    expect(main.refused?.fileName).toBe('db.nsq');
    expect(a.pread(a.open('db.nin').fd, 10, 0n).errno).toBe(ERRNO.IO);
    expect(main.refused?.fileName).toBe('db.nsq');
    // A thread that starts after that, and one that has returned, leave it as it is.
    const late = new RunDirectory(table, disk.reader);
    late.take(list, main.kept);
    late.take([], undefined);
    expect(main.refused?.fileName).toBe('db.nsq');
  });

  it('gives the next run neither the refusal nor the block of the run before', () => {
    const { directory, disk, g } = oneFile(bytes);
    // Reads elsewhere than at the file's start, which take their own block and no more.
    expect(g.pread(g.open('db/a.fa').fd, 10, 5n).bytes).toBe(textOf(bytes.subarray(5, 15)));
    // The next run's file has the same number and the same blocks to read.
    const other = letters(bytes.length, 11);
    const next = pageRead('db/a.fa', other);
    disk.put(next, other);
    directory.open([next]);
    expect(g.pread(g.open('db/a.fa').fd, 10, 5n)).toEqual({ errno: 0, bytes: textOf(other.subarray(5, 15)) });
    disk.put(next, bytes);
    expect(g.pread(g.open('db/a.fa').fd, 10, BigInt(BLOCK + 5)).errno).toBe(ERRNO.IO);
    expect(directory.refused?.fileName).toBe('db/a.fa');
    directory.open([next]);
    expect(directory.refused).toBeUndefined();
    directory.open([]);
    expect(directory.refused).toBeUndefined();
  });

  it("gives a user's file that a tool's run renamed or wrote into with the bytes that the page read, or not at all", () => {
    const tool = (now: Uint8Array) => {
      const file = pageRead('in.fa', bytes);
      const disk = diskOf([[file, bytes]]);
      const directory = new RunDirectory(undefined, disk.reader);
      const frames: DirectoryFrame[] = [];
      directory.open([file], { writable: true, give: (frame) => frames.push(frame) });
      const g = guest(directory);
      const append = () => {
        expect(g.wasi.path_open!(PREOPEN_FD, 0, ...g.path('in.fa'), 0, RIGHT_FD_WRITE, 0n, 1, 2048)).toBe(ERRNO.SUCCESS);
        const fd = g.view().getUint32(2048, true);
        new Uint8Array(g.view().buffer).set(new TextEncoder().encode('END'), 4096);
        g.view().setUint32(3072, 4096, true);
        g.view().setUint32(3076, 3, true);
        return g.wasi.fd_write!(fd, 3072, 1, 2048);
      };
      const rename = () => {
        const [at, length] = g.path('in.fa');
        new Uint8Array(g.view().buffer).set(new TextEncoder().encode('out.fa'), 1536);
        return g.wasi.path_rename!(PREOPEN_FD, at, length, PREOPEN_FD, 1536, 6);
      };
      disk.put(file, now);
      return { directory, frames, append, rename };
    };
    const changed = changedAt(bytes, 2 * BLOCK);

    const good = tool(bytes);
    expect(good.append()).toBe(ERRNO.SUCCESS);
    expect(good.rename()).toBe(ERRNO.SUCCESS);
    expect(writtenOf(good).map(([name, held]) => [name, textOf(held)])).toEqual([['out.fa', `${textOf(bytes)}END`]]);

    // A write into a chunk of the file reads the file's bytes of that chunk.
    const written = tool(changed);
    expect(written.append()).toBe(ERRNO.IO);
    expect(written.directory.refused?.fileName).toBe('in.fa');

    const renamed = tool(changed);
    expect(renamed.rename()).toBe(ERRNO.SUCCESS);
    expect(() => renamed.directory.giveWritten()).toThrow(RunFileChangedError);
    expect(renamed.directory.refused?.fileName).toBe('in.fa');
    expect(renamed.frames.filter((frame) => frame.kind === 'end')).toEqual([]);
  });
});
