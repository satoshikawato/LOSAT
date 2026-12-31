// The run's working directory as the engine sees it (docs/web/abi_v2.md §3; line WQA D12a, 2026-11-20): WASI's
// preopened directory `/work` (descriptor 3, `RUN_DIRECTORY`), that holds the files that the argv names, as the user
// gave them (`DirectoryFile`: a BLAST database of `-db` with its volumes, `.nal`/`.pal`, `taxdb.*`, the lists of the
// filters, a tool's `-in`). The engine makes it its current directory and opens the files by name, as the command line
// opens them in its working directory: `db/nt` is the file `db/nt` of the run, and an absolute name such as `/db/nt`
// names a file outside it, where there is none (WASI's C library gives a path to the preopen whose name begins it,
// so under a preopen `.` the names `db/nt` and `/db/nt` were one file; review of D12a, low 4). A path is looked up
// one name after another, as the OS looks it up: a name after a file is ENOTDIR and a name after a missing one
// ENOENT, `..` included. A folder of the directory opens for reading as it does on Linux, where the open of a
// directory succeeds and its reads fail: the descriptor is a directory's (`fd_read` and `fd_pread` give EISDIR, the stat
// calls say directory, `fd_readdir` lists it, and a path opened from it is looked up in it); an open of a folder
// for writing is EISDIR (line NP WW3a, 2026-11-23: the command line's `windowmasker -in <folder>` says "Is a directory"
// from the read). The engine reads the files in place: a read takes its bytes from the file's Blob (`File.slice`) with
// `FileReaderSync`, so a file is never copied whole into the Wasm memory or into the browser's storage. A file read in
// order is read ahead, as an OS reads ahead (`readBase`): a read of a Blob costs about a millisecond up to 64 KiB (the
// browser's process reads the file), and past that a file not yet in the computer's cache costs time by its bytes, so a
// read that goes on in order reads ahead (the reads that follow take those bytes) and a read elsewhere takes its block
// only where it lies in one block. makeblastdb's FASTA reader, which asks for 32 KiB at a time, spent 83 to 87 % of its
// run in those reads (line NP WW4b1, 2026-11-27: 4,474 reads of a 146 MB genome in Chromium; 143 with the read-ahead).
// The bytes that the reads took are kept, at most 8 MiB per thread, as an OS keeps them in its cache: a search of `-db`
// reads a file in several places in turn (the index file's offsets of a block of sequences and the last offset, again
// for every block), begins a block of protein letters one byte before where the last block ended (the NUL before its
// first sequence), and fetches the sequences that it found more than once; each place then goes on from the bytes kept
// there (line NP WW4g, 2026-11-28: blastp of 5 proteins against 600,000 made 333 reads of the Blobs in Chromium, 95
// with the bytes kept). A read elsewhere whose bytes lie in one 64 KiB block of the file takes the whole block (one
// over more blocks reads its own bytes), and the bytes that a run asks for again are kept besides, up to 120 MiB for
// the whole run, which its threads share (line WPUB-COLTITLE, DECISIONS 80): blast_formatter of a -db archive fetches
// its subjects' sequences in the order of their scores, each in several reads and passes (line WPUB-COLTITLE M1B,
// 2026-12-22: 3,749 reads of the Blobs for 500 subjects of the 16S database in Chromium, 5.2 s of the run's 6.2, where
// a read took only its own bytes). The kept bytes are one store for
// the run (kept-store.ts), a buffer that `open` makes for the run's files and threads and that each thread of the run
// gets with them (line NP WW4m, 2026-11-30): the threads of a search take a database's blocks in turn, and each finds
// the bytes that any of them read ahead, so that the blocks are read ahead as one stream; a read that does not read
// ahead stays its thread's own, the Blob's bytes as the read took them, as before WW4m. The store is made at `open`,
// given to each thread with its start (`take`) and freed with the run; the bytes that it holds go straight into the
// caller's destination (the guest's vectors, `readInto`), with no copy of a read in between. The Node hosts of LOSAT's
// tests give the engine the same view from the OS (LOSAT/tests/wasi_thread_worker.js,
// `preopens: { "/work": directory }`).
//
// A search's directory is read-only: a call that would make, change or remove a name is EROFS, and a file opens for
// reading only (a search writes no named file on the Web: its outputs are streams). A tool's directory is writable
// (`open(files, { writable: true })`; line NP WW4b1, D-WW4b-1, 2026-11-27): makeblastdb writes its database there as the
// command line writes it into its working directory, with `std::fs`. The directory is then an overlay: the user's files
// below (their Blobs, never changed), and above them what the run makes and writes, in this worker's memory, in chunks
// of at most `CHUNK_BYTES` (a chunk holds the bytes of its range; a range of no chunk past the user's bytes is a hole
// and reads as zeros). The run creates, truncates, appends to, reads back, seeks in, cuts and extends its files, makes,
// renames (over another name) and removes files and folders, and lists them, and each call answers as Linux answers
// it. A file that the run removed stays readable through the descriptors that it has open, as on Linux. A rename or a
// write of a user's file changes the run's view only. After the run, the files that the run made or changed and that
// are still there are its output (`giveWritten`, by name in byte order): what the command line leaves in its folder.
// A file that it removed (a lock, a volume's name before its rename, what a failed run cleans up) is not there. Writes
// are possible only on the serial instance, whose table is its own: tool runs are serial (runtime.ts).
//
// A file that the run made and has open for writing only does not stay in this worker's memory as it grows
// (2026-12-21: a database of 2.5 GB took 2.5 GB here until the run ended): from the write at its end that takes it past
// `CHUNK_BYTES`, however long that write is (makeblastdb writes a record's sequence in one), its bytes go to the run's receiver (`open`, `give`) as frames, writes that follow each other
// joined into one frame of a chunk at most (`Sent`), which goes when its last descriptor closes too. A write before the end of such a file is a frame at its offset (the
// seek back to the table of a `.not`), a cut a frame too. Its first chunk stays here as well, for the reads of its start:
// makeblastdb opens the database that it finished once more, for the `.njs`, and reads the header of each volume's index
// file (traced over 28 sets of options, 2026-12-21: 72 bytes and the title; of what it wrote, it reads nothing else but the
// LMDB files and the alias file). A read past the first chunk finds nothing here: it is EIO, and `giveWritten` then
// throws, so that the run fails and does not end with files that lack what the read was for. A file that a descriptor opens
// for reading before that (makeblastdb's `.ndb` and `.ntf`, LMDB files, and their locks) is kept whole until the run ends,
// as a file of a chunk or less is, and a user's file that the run changes. `giveWritten` then gives the rest of each file and, with the end, its name.
//
// The directory has a second preopen, `/outside` (descriptor 4, `OUTSIDE_DIRECTORY`; line NP WW4i, 2026-11-28): a folder
// that is empty at the start of each run, where a tool run that writes through the file system makes the files that the
// engine puts outside the run's directory (makeblastdb's `-out ../db`, `-out /tmp/db`: the engine places them there,
// reads them back and gives them on stream 12 under their names, leaving the folder empty; abi_v2.md §3, §4). It is
// writable when the run's directory is, read-only for a search, holds no user's file, and is never part of the run's
// output (`giveWritten`), and its files are kept whole (the engine reads them back). A name does not leave it (`..` past it is ENOTCAPABLE) and nothing moves between it and the
// run's directory (EXDEV), as between two file systems.
//
// A file that the page gives with the marks of its blocks (`DirectoryFile.blocks`) is one that the page read before the run,
// and that may be another on the disk by now. The run then takes its bytes from whole blocks, each compared as it is read
// (`readBlocks`), so that every byte that the engine gets of it is one that the page read; a block that differs, or that the
// browser does not give, fails the read (EIO), and the run has no result, whatever the engine made of that (`refused`).
//
// LOSAT opens a database file when a search needs it (once for a run; the repeat database of BLASTN's -filtering_db at
// each query batch) (LOSAT/src/seqdb/file.rs: on WASI, positioned reads, `fd_pread`) and
// reads it from the search's threads. A descriptor that one thread opened must therefore be read on another: each
// thread worker has a WASI shim of its own, so the descriptors live in a table in memory that every thread of the instance shares (`table`, a
// SharedArrayBuffer for the threaded module), each entry the number of the file in the run's list (for a
// folder, its place in the run's list of folders) and its position. The table also says which file the run was refused.
// The list itself is the same on every thread: the Engine worker gives it to each thread that the run starts
// (thread-host.ts, `start`), and a File crosses to a worker without its bytes; each thread builds the same files and
// folders from it, in the same order.
import { fileReaderSync, type BlobReader } from './input-source.js';
import { isInstanceOf } from '../../domain/failure.js';
import type { BlockMarks, DirectoryFile, FileBlocks } from '../../domain/run-files.js';
import type { DirectoryFrame } from '../../domain/tool-frames.js';
import { RunFileChangedError } from '../../ports/engine.js';
import { blockMark } from '../block-mark.js';
import type { InputShare } from './input-share.js';
import { KeptStore, makeStore, type PiecePut, type PieceRead } from './kept-store.js';

export { AGAIN_BYTES, AHEAD_BYTES, BLOCK_BYTES, KEEP_BYTES, KEEP_PIECES } from './kept-store.js';

/** The descriptor of the preopened run directory, the first that WASI's C library asks about. */
export const PREOPEN_FD = 3;
/** The run directory's name: the preopen's, which the engine makes its current directory (abi_v2.md §3). */
export const RUN_DIRECTORY = '/work';
/** The descriptor of the preopened folder of the files that the engine puts outside the run's directory. */
export const OUTSIDE_FD = 4;
/** That folder's name (abi_v2.md §3; `OUTSIDE_DIRECTORY` in web/adapter/src/tool.rs). */
export const OUTSIDE_DIRECTORY = '/outside';
/** The number of that folder among the folders (`RunDirectory.dirNodes`), after the run directory's 0. */
const OUTSIDE_ID = 1;
/** The first descriptor of an open file of the directory: far from the shim's own (0-2 and the few it opens). */
export const FILE_FD_BASE = 0x40000000;
/** How many files of the directory may be open at once. */
export const OPEN_FILES = 1024;
/** Where the table says which file the run was refused (Int32): its number in the run's list plus 1; 0 when none was. */
const REFUSED = 12 * OPEN_FILES;
/**
 * The bytes of the table of descriptors (`RunDirectory.table`): per slot the file (Int32) and the position (BigInt64), and
 * after the slots the file that the run was refused. A slot is 0 when free, the file's number plus 1 for a file, and minus
 * the folder's number plus 1 for a folder.
 */
export const TABLE_BYTES = REFUSED + 4;
/** The most bytes that one read takes from a Blob, so that a large read does not hold a second copy of its bytes. */
const READ_LIMIT = 16 * 1024 * 1024;
/** The bytes of a chunk of what a run writes (a frame of a tool's file holds one chunk at most). */
export const CHUNK_BYTES = 1024 * 1024;
/** The smallest chunk: a small file does not take a whole chunk. */
const MIN_CHUNK_BYTES = 4096;
/** Linux's limit on a single path component's UTF-8 byte length (NAME_MAX = 255). */
const NAME_MAX = 255;
/** Puts a read's bytes into `array` from `offset` (`readBase`, `readNode`). */
const into = (array: Uint8Array, offset = 0): PiecePut => (bytes, at) => array.set(bytes, offset + at);
/** Shared UTF-8 encoder for path-component length checks, preopen names, and directory listings. */
const UTF8_ENCODER = new TextEncoder();

// WASI preview1's values (wasi_snapshot_preview1.witx).
const ERRNO_SUCCESS = 0;
const ERRNO_BADF = 8;
const ERRNO_BUSY = 10;
const ERRNO_EXIST = 20;
const ERRNO_FBIG = 22;
const ERRNO_INVAL = 28;
const ERRNO_IO = 29;
const ERRNO_ISDIR = 31;
const ERRNO_MFILE = 33;
const ERRNO_NAMETOOLONG = 37;
const ERRNO_NOENT = 44;
const ERRNO_NOSPC = 51;
const ERRNO_NOTDIR = 54;
const ERRNO_NOTEMPTY = 55;
const ERRNO_ROFS = 69;
const ERRNO_XDEV = 75;
const ERRNO_NOTCAPABLE = 76;
const FILETYPE_DIRECTORY = 3;
const FILETYPE_REGULAR_FILE = 4;
const OFLAGS_CREAT = 1;
const OFLAGS_DIRECTORY = 2;
const OFLAGS_EXCL = 4;
const OFLAGS_TRUNC = 8;
const FDFLAGS_APPEND = 1;
const FSTFLAGS_MTIM = 4;
const FSTFLAGS_MTIM_NOW = 8;
const RIGHT_FD_READ = 1n << 1n;
const RIGHT_FD_WRITE = 1n << 6n;
/** The rights of a file of the directory open for reading: every right but those that write. */
const FILE_RIGHTS =
  RIGHT_FD_READ |
  (1n << 2n) | // fd_seek
  (1n << 3n) | // fd_fdstat_set_flags
  (1n << 4n) | // fd_sync
  (1n << 5n) | // fd_tell
  (1n << 7n) | // fd_advise
  (1n << 21n); // fd_filestat_get
/** The rights that a file open for writing adds. */
const FILE_WRITE_RIGHTS =
  (1n << 0n) | // fd_datasync
  RIGHT_FD_WRITE |
  (1n << 8n) | // fd_allocate
  (1n << 22n) | // fd_filestat_set_size
  (1n << 23n); // fd_filestat_set_times
/** The rights of the directory: to look up, open and stat its files, and those of the files it opens. */
const DIRECTORY_RIGHTS =
  (1n << 13n) | // path_open
  (1n << 14n) | // fd_readdir
  (1n << 15n) | // path_readlink
  (1n << 18n) | // path_filestat_get
  (1n << 21n); // fd_filestat_get
/** The rights that a writable directory adds: to make, rename and remove its names. */
const DIRECTORY_WRITE_RIGHTS =
  (1n << 9n) | // path_create_directory
  (1n << 10n) | // path_create_file
  (1n << 16n) | // path_rename_source
  (1n << 17n) | // path_rename_target
  (1n << 19n) | // path_filestat_set_size
  (1n << 20n) | // path_filestat_set_times
  (1n << 25n) | // path_remove_directory
  (1n << 26n); // path_unlink_file
/** What a descriptor of a writable directory may do besides reading (`modes`). */
const MODE_WRITE = 1;
const MODE_APPEND = 2;
const MODE_NO_READ = 4;

/** The length of the buffer that holds `bytes` bytes of a chunk or a frame: a power of two, within the two limits. */
const roomFor = (bytes: number) => Math.min(CHUNK_BYTES, Math.max(MIN_CHUNK_BYTES, 2 ** Math.ceil(Math.log2(Math.max(1, bytes)))));

/** The order of two names as bytes. */
function compareBytes(a: Uint8Array, b: Uint8Array): number {
  for (let i = 0; i < Math.min(a.length, b.length); i++) if (a[i] !== b[i]) return a[i]! - b[i]!;
  return a.length - b.length;
}

/** Now, in nanoseconds since the epoch: the time that a change gives a file. */
const nowNs = () => BigInt(Date.now()) * 1_000_000n;

/**
 * The path `path` of the directory as its names (`a/./b//c` is `a`, `b`, `c`; `..` takes the name before it), or
 * undefined where `..` leaves the directory, which WASI does not allow (ENOTCAPABLE).
 */
export function pathNames(path: string): string[] | undefined {
  const names: string[] = [];
  for (const name of path.split('/')) {
    if (name === '' || name === '.') continue;
    if (name === '..') {
      if (names.pop() === undefined) return undefined;
      continue;
    }
    names.push(name);
  }
  return names;
}

/** What the WASI functions of the directory need: the guest's memory, as this thread sees it. */
export type GuestMemory = () => WebAssembly.Memory;

type WasiFunction = (...args: Array<number | bigint>) => unknown;
type WasiImports = Record<string, WasiFunction>;

/** A file of the directory: a user's (its bytes below the run's) or one that the run made. */
interface FileNode {
  readonly kind: 'file';
  /** Its number in `fileNodes`, which a descriptor's slot holds (plus 1). */
  readonly id: number;
  readonly ino: bigint;
  /** The user's bytes, if it was a user's file: those below `baseSize` that no chunk covers show. */
  readonly base: Blob | undefined;
  baseSize: number;
  /** What the run wrote, by chunk (index × CHUNK_BYTES); a chunk also holds the user's bytes of its range. */
  readonly chunks: Map<number, Uint8Array>;
  size: number;
  mtime: bigint;
  /** The path of the user's file that it was, if any. */
  readonly origin: string | undefined;
  /** The run made it, wrote it, cut or extended it. */
  changed: boolean;
  /** A descriptor of a tool's run opened it for reading: its bytes stay here. */
  read: boolean;
  /** Its bytes have gone to the run's receiver, and those that it writes go there too (`begin`); `chunks` holds its first chunk alone then. */
  sent: Sent | undefined;
  /** The folder that holds it under `name`; undefined once it is removed. */
  parent: DirNode | undefined;
  name: string;
}

/** What this worker holds of a file whose bytes go to the run's receiver: the frame that its next write may go on with. */
interface Sent {
  /** The number of the file's frames. */
  readonly number: number;
  /** The bytes of the frame, `length` of them, which stand at `start` of the file. */
  held: Uint8Array;
  start: number;
  length: number;
  /** The run removed the file: nothing more of it goes. */
  dropped: boolean;
}

/** A folder of the directory: the run directory (number 0), a folder of the user's paths, or one that the run made. */
interface DirNode {
  readonly kind: 'dir';
  /** Its number in `dirNodes`, which a descriptor's slot holds (minus, plus 1). */
  readonly id: number;
  readonly ino: bigint;
  readonly children: Map<string, FileNode | DirNode>;
  /** The folder that holds it under `name`; undefined for the run directory and once it is removed. */
  parent: DirNode | undefined;
  name: string;
  removed: boolean;
  mtime: bigint;
}

type DirectoryNode = FileNode | DirNode;

/** A path looked up: what it names, or the folder and name where it would be (a final `/`: `slash`), or an errno. */
type Found =
  | { readonly node: DirectoryNode; readonly name: string }
  | { readonly node: undefined; readonly parent: DirNode; readonly name: string; readonly slash: boolean }
  | { readonly errno: number };

/** An entry of a folder's listing (`fd_readdir`). */
interface ListEntry {
  readonly bytes: Uint8Array;
  readonly type: number;
  readonly ino: bigint;
}

/**
 * The run's working directory of one instance of the engine on one thread. The Engine worker opens the run's files
 * in it (`open`), which also ends the descriptors of an earlier run; a thread worker shares the table and takes the
 * same list for each thread that it runs (`take`). Its WASI functions (`imports`) stand in front of the shim's.
 */
export class RunDirectory {
  private files: readonly DirectoryFile[] = [];
  /** The `BLASTDB` of the run (`open`; EngineRunRequest.blastdb, ToolRunOptions.blastdb), folders of the directory; none for most runs. */
  private searchFolders: string | undefined;
  /** Whether a run may make, change and remove names (a tool's run; `open`). */
  private writable = false;
  /** The files, those of the list first (in its order), then those that the run made. */
  private fileNodes: FileNode[] = [];
  /**
   * The folders: the run directory first, then the folder outside it (`OUTSIDE_ID`), then those of the list's paths (in
   * the order they come), then the run's.
   */
  private dirNodes: DirNode[] = [];
  private nextIno = 2n;
  private readonly slots: Int32Array;
  private readonly positions: BigInt64Array;
  /** The word of the table at `REFUSED`. */
  private readonly refusal: Int32Array;
  /** The block that this thread read last of a file that has marks (`readBlocks`), by the file's number in the run's list. */
  private block: { readonly file: number; readonly index: number; readonly bytes: Uint8Array } | undefined;
  /** The marks that this thread's first readings gave to blocks without one, by the file's number, then the block's. */
  private readonly made = new Map<number, Map<number, string>>();
  /** The file that this thread was refused first, and the browser's error, where it gave one. */
  private refusedBy: { readonly file: DirectoryFile; readonly cause: unknown } | undefined;
  /** Per slot of a writable directory, what its descriptor may do (MODE_*); 0 for a read-only directory's. */
  private readonly modes = new Uint8Array(OPEN_FILES);
  /** Per slot of a folder that is being listed, the entries as the listing began (`fd_readdir`). */
  private readonly listings = new Map<number, readonly ListEntry[]>();
  /** The bytes that the run's reads took from the user's files (`readBase`): the run's store, one for its threads (`take`). */
  private store: KeptStore | undefined;
  private storeBuffer: ArrayBuffer | SharedArrayBuffer | undefined;
  /** Where the run's reads of its input are counted (`open`); undefined for a run whose share is not asked. */
  private share: InputShare | undefined;
  /** Where the bytes of the files that the run writes go (`open`); undefined for a directory that keeps them all. */
  private give: ((frame: DirectoryFrame) => void) | undefined;
  /** How many files have begun to go there. */
  private given = 0;
  /** The first file that the run read past the chunk of it that is here (`readInto`), if any: the run cannot end well. */
  private missed: string | undefined;

  /**
   * @param table the table of descriptors (`TABLE_BYTES`), a SharedArrayBuffer that every thread of the threaded
   *   instance shares, or an ArrayBuffer of the serial instance's own
   * @param read the read of a Blob (`fileReaderSync` in a worker); undefined where there is none, and a read then
   *   fails with EIO
   */
  constructor(
    readonly table: ArrayBuffer | SharedArrayBuffer = new ArrayBuffer(TABLE_BYTES),
    private readonly read: BlobReader | undefined = fileReaderSync(),
  ) {
    this.slots = new Int32Array(table, 0, OPEN_FILES);
    this.positions = new BigInt64Array(table, 4 * OPEN_FILES, OPEN_FILES);
    this.refusal = new Int32Array(table, REFUSED, 1);
    this.take([], undefined);
  }

  /** The files that the user gave the directory. */
  get list(): readonly DirectoryFile[] {
    return this.files;
  }

  /**
   * The error of the run when a read of it, on any of its threads, did not get the bytes that the page read of a file
   * (`DirectoryFile.blocks`): the first such file. The run has no result then, whatever the engine made of the failed read.
   */
  get refused(): RunFileChangedError | undefined {
    const file = this.files[Atomics.load(this.refusal, 0) - 1];
    if (file === undefined) return undefined;
    const reason = this.refusedBy?.file === file ? this.refusedBy.cause : undefined;
    return new RunFileChangedError(file.name, reason === undefined ? undefined : { cause: reason });
  }

  /** The marks of the files that came without some of them, by their names, with those that this thread's readings gave (`readBlocks`). */
  get marks(): ReadonlyMap<string, BlockMarks> {
    return new Map(
      this.files.flatMap(({ name, blocks }, file) =>
        blocks?.marks.includes(undefined) === true ? [[name, blocks.marks.map((mark, i) => mark ?? this.made.get(file)?.get(i))]] : [],
      ),
    );
  }

  /**
   * The `BLASTDB` of the run whose files the directory holds (`open`), which the engine's environment has for that run
   * (wasi.ts `environment`; docs/web/abi_v2.md §3); undefined when the run's command sets none, and between runs.
   */
  get blastdb(): string | undefined {
    return this.searchFolders;
  }

  /**
   * The run's store of the bytes that its reads keep (kept-store.ts): made by `open` of the Engine worker's directory
   * for the run's files, handed with them to each thread of the run (`take`), which reads and keeps in the same buffer, and
   * freed with the run (`open([])` or the next run's `open` drops it with the files). None while the directory has no files.
   */
  get kept(): ArrayBuffer | SharedArrayBuffer | undefined {
    return this.storeBuffer;
  }

  /**
   * The bytes of the user's files that the run's reads keep (`readBase`): the threads' own pieces (their exact bytes) and
   * the blocks of the pieces that they share, at most KEEP_BYTES per thread, and their own pieces asked again, at most
   * AGAIN_BYTES for the whole run, which its threads share (line WPUB-COLTITLE, DECISIONS 80); and
   * the block that this thread read last of a file that has marks (`readBlocks`).
   */
  get keptBytes(): number {
    return (this.store?.keptBytes ?? 0) + (this.block?.bytes.length ?? 0);
  }

  /** The bytes that the run's writes hold in this worker's memory (its chunks, also those of removed files still open, and the frames that go next). */
  get writtenBytes(): number {
    let total = 0;
    for (const node of this.fileNodes) {
      for (const chunk of node.chunks.values()) total += chunk.length;
      total += node.sent?.held.length ?? 0;
    }
    return total;
  }

  /**
   * Gives the directory the files of a run, with a store of its own for the bytes that its reads keep (a SharedArrayBuffer
   * when the table is one, which the run's threads then share), and ends the descriptors and drops the files and the
   * kept bytes that an earlier run left (the Engine worker, before a run's first call into the instance, while no thread
   * of the instance runs; `open([])` once the run has ended keeps nothing). Two files of one path are an error. `writable` makes it a tool run's directory, which only an instance of its own table (the
   * serial one) may have. `blastdb`: the `BLASTDB` of the run's command (`blastdb`), folders of `files`; none without it.
   * `threads`: the run's threads (its `-num_threads` on the threaded instance), each of which takes a place in the store; 1
   * without it. `share`: the share of the run's input that it has read (input-share.ts), which the reads of this directory
   * are told to (a tool's run: the reads of a search's other threads do not come here). `give`: takes the files that a
   * writable directory's run writes, each frame of bytes the receiver's own (it may move the buffer): those of a large file
   * while the run goes on, the rest with `giveWritten`. A file whose marks are not those of a file of its size is a
   * RunFileChangedError.
   */
  open(
    files: readonly DirectoryFile[],
    options: {
      readonly writable?: boolean;
      readonly blastdb?: string;
      readonly threads?: number;
      readonly share?: InputShare;
      readonly give?: (frame: DirectoryFrame) => void;
    } = {},
  ): void {
    const writable = options.writable === true;
    const shared = typeof SharedArrayBuffer === 'function' && this.table instanceof SharedArrayBuffer;
    if (writable && shared) {
      throw new Error("a directory whose descriptors the instance's threads share is read-only: a tool runs on the serial instance");
    }
    for (const { name, file, blocks } of files) {
      if (blocks !== undefined && blocks.marks.length !== Math.ceil(file.size / blocks.blockBytes)) throw new RunFileChangedError(name);
    }
    this.take(files, files.length === 0 ? undefined : makeStore(options.threads ?? 1, shared));
    this.searchFolders = options.blastdb;
    this.share = options.share;
    this.give = writable ? options.give : undefined;
    this.given = 0;
    this.missed = undefined;
    Atomics.store(this.refusal, 0, 0);
    this.refusedBy = undefined;
    this.writable = writable;
    this.slots.fill(0);
    this.positions.fill(0n);
    this.modes.fill(0);
    this.listings.clear();
  }

  /**
   * Gives the directory the files of a run that the Engine worker opened (`open`) and the run's store (`kept`): a thread
   * worker's, as a thread of the run starts (both come with its start), and once it has returned (none: the worker then
   * holds nothing of the run). The thread takes a place in the run's store and gives back its place in the one before
   * (kept-store.ts `leave`: its own pieces go).
   */
  take(files: readonly DirectoryFile[], kept: ArrayBuffer | SharedArrayBuffer | undefined): void {
    const root: DirNode = { kind: 'dir', id: 0, ino: 1n, children: new Map(), parent: undefined, name: '', removed: false, mtime: 0n };
    const outside: DirNode = { kind: 'dir', id: OUTSIDE_ID, ino: BigInt(files.length + 1 + OUTSIDE_ID), children: new Map(), parent: undefined, name: '', removed: false, mtime: 0n };
    const fileNodes: FileNode[] = [];
    // The folders are numbered in the order that the list's paths give them (the same on every thread), after the
    // folder outside the directory, and their inode numbers come after the files'.
    const dirNodes: DirNode[] = [root, outside];
    files.forEach((file, id) => {
      const names = pathNames(file.name);
      if (names === undefined || names.length === 0) throw new Error(`the file name ${JSON.stringify(file.name)} is not a path in the run's directory`);
      const path = names.join('/');
      let folder = root;
      for (let i = 0; i < names.length - 1; i++) {
        const child = folder.children.get(names[i]!);
        if (child?.kind === 'file') throw new Error(`${names.slice(0, i + 1).join('/')} is both a file and a folder`);
        if (child !== undefined) {
          folder = child;
          continue;
        }
        const number = dirNodes.length;
        const made: DirNode = { kind: 'dir', id: number, ino: BigInt(files.length + 1 + number), children: new Map(), parent: folder, name: names[i]!, removed: false, mtime: 0n };
        folder.children.set(made.name, made);
        dirNodes.push(made);
        folder = made;
      }
      const name = names.at(-1)!;
      const there = folder.children.get(name);
      if (there?.kind === 'file') throw new Error(`two files are named ${path}`);
      if (there !== undefined) throw new Error(`${path} is both a file and a folder`);
      const size = file.file.size;
      const mtime = BigInt(Math.max(0, Math.trunc((file.file as File).lastModified ?? 0))) * 1_000_000n;
      const node: FileNode = {
        kind: 'file',
        id,
        ino: BigInt(id + 2),
        base: file.file,
        baseSize: size,
        chunks: new Map(),
        size,
        mtime,
        origin: path,
        changed: false,
        read: false,
        sent: undefined,
        parent: folder,
        name,
      };
      folder.children.set(name, node);
      fileNodes.push(node);
    });
    this.files = files;
    this.block = undefined;
    this.made.clear();
    this.fileNodes = fileNodes;
    this.dirNodes = dirNodes;
    this.store?.leave();
    this.store = undefined;
    this.storeBuffer = kept;
    this.store = kept === undefined ? undefined : new KeptStore(kept);
    this.nextIno = BigInt(files.length + 1 + dirNodes.length);
  }

  /**
   * Gives the receiver of `open` the files that the run made or changed (written, cut, extended, or renamed from the user's
   * path) and that are still in the directory, once the run has ended, by their path in byte order: what has not gone of
   * each, then its end with the path (`db.pin`, `sub/db.pin`). The folders hold no output of their own. A file's chunks are
   * given up as they go, and the directory holds no file of the run once `open` gives it the next run's files. Throws when
   * the run read bytes of a file that had gone: what it made of the failed read is not what it would have made.
   */
  giveWritten(): void {
    const give = this.give;
    if (give === undefined) {
      // A search's directory has no output; a tool's would be lost without a word.
      if (this.writable) throw new Error('the directory of a tool run was opened without `give`, which takes its files');
      return;
    }
    if (this.missed !== undefined) throw new Error(`the run read ${this.missed} back after its bytes had left the engine's worker`);
    const found: Array<{ readonly node: FileNode; readonly name: string; readonly bytes: Uint8Array }> = [];
    const walk = (folder: DirNode, prefix: string) => {
      for (const [name, child] of folder.children) {
        const path = `${prefix}${name}`;
        if (child.kind === 'dir') walk(child, `${path}/`);
        else if (child.changed || child.origin !== path) found.push({ node: child, name: path, bytes: UTF8_ENCODER.encode(path) });
      }
    };
    walk(this.dirNodes[0]!, '');
    found.sort((a, b) => compareBytes(a.bytes, b.bytes));
    for (const { node, name } of found) {
      const sent = node.sent ?? this.begin(node, give);
      this.flush(sent, give);
      node.chunks.clear();
      give({ number: sent.number, kind: 'end', name });
    }
  }

  /** From here on the bytes of `node` go to the receiver `give`: its full chunks at once, the rest as the frame that its next write goes on with. */
  private begin(node: FileNode, give: (frame: DirectoryFrame) => void): Sent {
    const sent: Sent = { number: this.given++, held: new Uint8Array(0), start: node.size, length: 0, dropped: false };
    give({ number: sent.number, kind: 'begin' });
    let offset = 0;
    for (const bytes of this.pieces(node)) {
      // The receiver may move the chunk's buffer, which leaves `bytes` empty: its length is read first.
      const length = bytes.length;
      if (length === CHUNK_BYTES) give({ number: sent.number, kind: 'bytes', offset, bytes });
      else {
        sent.held = bytes;
        sent.start = offset;
        sent.length = length;
      }
      offset += length;
    }
    node.sent = sent;
    return sent;
  }

  /**
   * Whether the bytes of `node` go to the receiver from the write of `offset` to `end` on: a file that the run made in its
   * directory, that no descriptor opened for reading, and that this write at its end takes past a chunk.
   */
  private goes(node: FileNode, offset: number, end: number): boolean {
    if (end <= CHUNK_BYTES || offset !== node.size || node.read || node.base !== undefined) return false;
    let top: DirNode | undefined = node.parent;
    while (top?.parent !== undefined) top = top.parent;
    return top?.id === 0;
  }

  /** `begin` for a file that the run still writes: its first chunk stays here too. */
  private beginEarly(node: FileNode, give: (frame: DirectoryFrame) => void): void {
    const head = new Uint8Array(CHUNK_BYTES);
    const first = node.chunks.get(0);
    if (first !== undefined) head.set(first);
    this.begin(node, give);
    node.chunks.set(0, head);
  }

  /** Writes `data` at `offset` of a file whose bytes go to the receiver: with the frame that it goes on from, or in one of its own. */
  private send(sent: Sent, offset: number, data: Uint8Array, give: (frame: DirectoryFrame) => void): void {
    if (sent.dropped) return;
    if (offset !== sent.start + sent.length) {
      this.flush(sent, give);
      sent.start = offset;
    }
    for (let at = 0; at < data.length; ) {
      const part = Math.min(data.length - at, CHUNK_BYTES - sent.length);
      const needed = sent.length + part;
      if (sent.held.length < needed) {
        const grown = new Uint8Array(roomFor(needed));
        grown.set(sent.held.subarray(0, sent.length));
        sent.held = grown;
      }
      sent.held.set(data.subarray(at, at + part), sent.length);
      sent.length = needed;
      at += part;
      if (needed === CHUNK_BYTES) this.flush(sent, give);
    }
  }

  /** The frame that `sent` holds goes; the next one begins after it. */
  private flush(sent: Sent, give: (frame: DirectoryFrame) => void): void {
    const { number, start: offset, held, length } = sent;
    if (length === 0) return;
    sent.held = new Uint8Array(0);
    sent.start = offset + length;
    sent.length = 0;
    give({ number, kind: 'bytes', offset, bytes: length === held.length ? held : held.slice(0, length) });
  }

  /** The bytes of `node` from the start in pieces of at most CHUNK_BYTES: a chunk that the run wrote is given up as it is given. */
  private *pieces(node: FileNode): Generator<Uint8Array> {
    for (let start = 0; start < node.size; start += CHUNK_BYTES) {
      const index = start / CHUNK_BYTES;
      const length = Math.min(CHUNK_BYTES, node.size - start);
      const chunk = node.chunks.get(index);
      if (chunk !== undefined) {
        node.chunks.delete(index);
        if (chunk.length === length) yield chunk;
        else if (chunk.length > length) yield chunk.slice(0, length);
        else {
          // A hole after the bytes that the chunk holds.
          const whole = new Uint8Array(length);
          whole.set(chunk);
          yield whole;
        }
        continue;
      }
      const piece = new Uint8Array(length);
      const fromBase = Math.min(length, Math.max(0, node.baseSize - start));
      if (fromBase > 0) this.readBase(node, start, start + fromBase, into(piece));
      yield piece;
    }
  }

  /**
   * Puts the user's bytes `start` to `end` (within `baseSize`) of `node`'s Blob with `put`. The bytes that the run's reads
   * took from the Blobs are kept in the run's store, which its threads share (kept-store.ts `KeptStore.read`: a read
   * ahead in the run's blocks for every thread, at most KEEP_BYTES of them; any other read as its thread's own; at most
   * KEEP_BYTES in KEEP_PIECES pieces per thread, those used longest ago going first, and the threads' own pieces with the
   * blocks ever written at most KEEP_BYTES per thread; the own pieces that a read asked again at most AGAIN_BYTES for the
   * whole run besides, which its threads share: a thread whose piece would pass it lets go of its own pieces asked again
   * used longest ago, or keeps the piece among those it used once; line WPUB-COLTITLE, DECISIONS 80), as an OS keeps them
   * in its cache:
   * a read of bytes that are kept, by its own thread or read ahead by any thread of the run, takes them from there, also
   * when they lie in several pieces, and waits for those that another thread is reading ahead. Where the bytes are not all kept, the rest is read from
   * the Blob, and as an OS reads ahead: a read that goes on from kept bytes or begins at the file's start goes on in order
   * (FIRST_AHEAD_BYTES, then twice what the piece it goes on from took, at most AHEAD_BYTES), so that each place of a file,
   * and the blocks that the run's threads take in turn, are read as streams; a read elsewhere whose bytes lie in one block
   * of BLOCK_BYTES takes the whole block, one whose bytes lie in more blocks its own bytes.
   * Each part, kept or just read, goes to `put` as it is found, so that a hit is copied once, from the store into the
   * caller's destination. A file's number in the store is its number in the run's list, the same on every thread. The
   * kept bytes are the Blob's, which never changes; what the run writes is read from its chunks before this (`readNode`),
   * and a cut file reads none of them past its size. This is the one place that reads a user's file: of one that has marks
   * it reads whole blocks (`readBlocks`), and the store keeps bytes of blocks that were compared; a read within the block that
   * this thread read last takes its bytes from there, with no copy for the store.
   */
  private readBase(node: FileNode, start: number, end: number, put: PiecePut): void {
    const read = this.read;
    if (read === undefined) throw new Error('this thread cannot read a file synchronously');
    if (this.store === undefined) throw new Error("this thread has the run's files without the run's store");
    // A user's file has the same number here and in the run's list.
    const { block } = this;
    if (block?.file === node.id) {
      const from = start - block.index * this.files[node.id]!.blocks!.blockBytes;
      const to = from + end - start;
      if (from >= 0 && to <= block.bytes.length) return put(block.bytes.subarray(from, to), 0);
    }
    const blob = node.base!;
    const asItIs: PieceRead = (at, stop) => read(blob, at, stop);
    const { blocks } = this.files[node.id]!;
    const fromBlob: PieceRead = blocks === undefined ? asItIs : (at, stop) => this.readBlocks(node.id, blocks, asItIs, at, stop);
    this.store.read(node.id, node.baseSize, start, end, fromBlob, put);
  }

  /**
   * The bytes `start` to `end` of the file number `file` of the run's list, a copy, out of its whole `blocks`: each is read and
   * compared, and the last one stays for the read that goes on in it. A block that `read` does not give, or not as the page
   * read it (a shorter one has another mark too), refuses the run the file (`refused`), and the read throws. A block without a
   * mark gets that of this thread's first reading: a tool, whose files may have such blocks, reads on one thread.
   */
  private readBlocks(file: number, { blockBytes, marks }: FileBlocks, read: PieceRead, start: number, end: number): Uint8Array {
    const size = this.files[file]!.file.size;
    const out = new Uint8Array(end - start);
    for (let index = Math.floor(start / blockBytes); index * blockBytes < end; index++) {
      const from = index * blockBytes;
      let block = this.block;
      if (block?.file !== file || block.index !== index) {
        // Two blocks are not held at once.
        this.block = undefined;
        let bytes: Uint8Array | undefined;
        let cause: unknown;
        try {
          bytes = read(from, Math.min(size, from + blockBytes));
        } catch (error) {
          // The browser refuses a file that changed, or that is gone.
          cause = error;
        }
        const mark = bytes?.length === Math.min(size, from + blockBytes) - from ? blockMark(bytes) : undefined;
        let made = this.made.get(file);
        if (bytes === undefined || mark === undefined || mark !== (marks[index] ?? made?.get(index) ?? mark)) {
          Atomics.compareExchange(this.refusal, 0, 0, file + 1);
          this.refusedBy ??= { file: this.files[file]!, cause };
          throw new RunFileChangedError(this.files[file]!.name, cause === undefined ? undefined : { cause });
        }
        if (marks[index] === undefined) {
          if (made === undefined) this.made.set(file, (made = new Map()));
          made.set(index, mark);
        }
        this.block = block = { file, index, bytes };
      }
      const first = Math.max(start, from);
      out.set(block.bytes.subarray(first - from, end - from), first - start);
    }
    return out;
  }

  /** `node`'s kept bytes go (a file that the run removed and that no descriptor has open). */
  private forget(node: FileNode): void {
    this.store?.forget(node.id);
  }

  /**
   * Puts `length` bytes of `node` from `start` (within its size) with `put`: its chunks, the user's bytes below them, zeros
   * in a hole. A file that the run did not write puts the user's bytes straight from where they are (`readBase`: from
   * the run's store where they are kept, else from the Blob), with no buffer of the whole read in between.
   */
  private readNode(node: FileNode, start: number, length: number, put: PiecePut): void {
    const end = start + length;
    if (node.chunks.size === 0 && end <= node.baseSize) {
      this.readBase(node, start, end, put);
      return;
    }
    const out = new Uint8Array(length);
    let at = start;
    while (at < end) {
      const index = Math.floor(at / CHUNK_BYTES);
      const chunkStart = index * CHUNK_BYTES;
      const chunk = node.chunks.get(index);
      if (chunk !== undefined) {
        const pieceEnd = Math.min(end, chunkStart + CHUNK_BYTES);
        const held = Math.min(pieceEnd, chunkStart + chunk.length);
        if (held > at) out.set(chunk.subarray(at - chunkStart, held - chunkStart), at - start);
        at = pieceEnd;
        continue;
      }
      // The user's bytes up to the next chunk that the run wrote, in one read.
      let runEnd = Math.min(end, chunkStart + CHUNK_BYTES);
      while (runEnd < end && !node.chunks.has(runEnd / CHUNK_BYTES)) runEnd = Math.min(end, runEnd + CHUNK_BYTES);
      const baseEnd = Math.min(runEnd, node.baseSize);
      if (baseEnd > at) this.readBase(node, at, baseEnd, into(out, at - start));
      at = runEnd;
    }
    put(out, 0);
  }

  /** The chunk `index` of `node` with room for its first `needed` bytes: made from the user's bytes of its range, or grown. */
  private chunkFor(node: FileNode, index: number, needed: number): Uint8Array {
    const held = node.chunks.get(index);
    if (held === undefined) {
      const chunkStart = index * CHUNK_BYTES;
      const fromBase = Math.max(0, Math.min(node.baseSize, chunkStart + CHUNK_BYTES) - chunkStart);
      const chunk = new Uint8Array(roomFor(Math.max(needed, fromBase)));
      if (fromBase > 0) this.readBase(node, chunkStart, chunkStart + fromBase, into(chunk));
      node.chunks.set(index, chunk);
      return chunk;
    }
    if (held.length >= needed) return held;
    const grown = new Uint8Array(roomFor(needed));
    grown.set(held);
    node.chunks.set(index, grown);
    return grown;
  }

  /** Writes `data` into `node` at `offset`, past its end too (a hole between reads as zeros). */
  private writeNode(node: FileNode, offset: number, data: Uint8Array): void {
    const end = offset + data.length;
    const { give } = this;
    if (give !== undefined && node.sent === undefined && this.goes(node, offset, end)) this.beginEarly(node, give);
    if (give !== undefined && node.sent !== undefined) {
      this.send(node.sent, offset, data, give);
      if (offset < CHUNK_BYTES) this.keep(node, offset, data.subarray(0, CHUNK_BYTES - offset));
    } else this.keep(node, offset, data);
    if (end > node.size) node.size = end;
    node.changed = true;
    node.mtime = nowNs();
  }

  /** Puts `data` into the chunks of `node` from `offset`. */
  private keep(node: FileNode, offset: number, data: Uint8Array): void {
    const end = offset + data.length;
    for (let at = offset; at < end; ) {
      const index = Math.floor(at / CHUNK_BYTES);
      const chunkStart = index * CHUNK_BYTES;
      const pieceEnd = Math.min(end, chunkStart + CHUNK_BYTES);
      this.chunkFor(node, index, pieceEnd - chunkStart).set(data.subarray(at - offset, pieceEnd - offset), at - chunkStart);
      at = pieceEnd;
    }
  }

  /** Makes `node` `size` bytes long: cut (the user's bytes and the chunks past it go), or extended with zeros. */
  private resize(node: FileNode, size: number): void {
    const { sent } = node;
    if (sent !== undefined && this.give !== undefined && !sent.dropped) {
      this.flush(sent, this.give);
      this.give({ number: sent.number, kind: 'truncate', length: size });
    }
    if (size < node.size) {
      node.baseSize = Math.min(node.baseSize, size);
      for (const [index, chunk] of node.chunks) {
        const chunkStart = index * CHUNK_BYTES;
        if (chunkStart >= size) node.chunks.delete(index);
        else if (chunkStart + chunk.length > size) chunk.fill(0, size - chunkStart);
      }
    }
    node.size = size;
    node.changed = true;
    node.mtime = nowNs();
  }

  /** The run removed `node`: the receiver gives up what it took of it, and gets no more (its open descriptors write to nothing). */
  private drop(node: FileNode): void {
    const { sent } = node;
    if (sent === undefined || sent.dropped) return;
    sent.dropped = true;
    sent.held = new Uint8Array(0);
    sent.length = 0;
    this.give?.({ number: sent.number, kind: 'drop' });
  }

  /** The folder `folder` and every folder in it are no longer in the directory. */
  private static removeTree(folder: DirNode): void {
    folder.removed = true;
    folder.parent = undefined;
  }

  /**
   * The WASI functions of the directory in front of `base` (the shim's, which take every other descriptor): the
   * preopened run directory, and the files that it opens.
   */
  imports(base: WebAssembly.ModuleImports, memory: GuestMemory): WebAssembly.ModuleImports {
    const fallback = base as WasiImports;
    const own: WasiImports = {};
    const bytes = (pointer: number, length: number): Uint8Array => {
      const buffer = memory().buffer;
      // A shared memory that another thread grew: grow(0) gives this thread its new length.
      if (pointer + length > buffer.byteLength) memory().grow(0);
      return new Uint8Array(memory().buffer, pointer, length);
    };
    const view = (pointer: number, length: number) => {
      const target = bytes(pointer, length);
      return new DataView(target.buffer, target.byteOffset, target.byteLength);
    };
    const pathAt = (pointer: number, length: number) => new TextDecoder().decode(bytes(pointer, length).slice());
    /**
     * What a path of the directory names, looked up from `from`. Each name is looked up in the folder that the names
     * before it give, as the OS looks a path up: a name (`..` too) after a file is ENOTDIR, after a name that is not
     * there ENOENT (a final `/` after it asks for a folder: `slash`); `..` past the directory (or past the folder
     * outside it) is ENOTCAPABLE, as WASI gives it; a folder that the run removed holds nothing.
     */
    const lookup = (path: string, from: DirNode): Found => {
      let node: DirectoryNode | undefined = from;
      let parent: DirNode = from;
      let name = '.';
      const parts = path.split('/');
      for (let i = 0; i < parts.length; i++) {
        const part = parts[i]!;
        if (node === undefined) {
          if (parts.slice(i).every((rest) => rest === '')) return { node: undefined, parent, name, slash: true };
          return { errno: ERRNO_NOENT };
        }
        if (node.kind === 'file') return { errno: ERRNO_NOTDIR };
        if (part === '') continue;
        if (part === '.') {
          name = part;
          continue;
        }
        if (node.removed) return { errno: ERRNO_NOENT };
        if (part === '..') {
          if (node.parent === undefined) return node.id === 0 || node.id === OUTSIDE_ID ? { errno: ERRNO_NOTCAPABLE } : { errno: ERRNO_NOENT };
          node = node.parent;
          name = part;
          continue;
        }
        if (part.length > NAME_MAX || (part.length > 85 && UTF8_ENCODER.encode(part).byteLength > NAME_MAX)) {
          return { errno: ERRNO_NAMETOOLONG };
        }
        parent = node;
        name = part;
        node = node.children.get(part);
      }
      return node === undefined ? { node: undefined, parent, name, slash: false } : { node, name };
    };
    const slotOf = (fd: number) => fd - FILE_FD_BASE;
    const isFile = (fd: number) => slotOf(fd) >= 0 && slotOf(fd) < OPEN_FILES;
    /** The file of an open descriptor, or undefined (a free slot, and a folder's). */
    const openFile = (fd: number): FileNode | undefined => {
      const id = Atomics.load(this.slots, slotOf(fd)) - 1;
      return id < 0 ? undefined : this.fileNodes[id];
    };
    /** The folder that an open descriptor is, or undefined. */
    const openFolder = (fd: number): DirNode | undefined => {
      const state = Atomics.load(this.slots, slotOf(fd));
      return state < 0 ? this.dirNodes[-state - 1] : undefined;
    };
    /** The folder of a preopen's descriptor: the run directory, or the folder outside it; undefined for another. */
    const preopened = (fd: number): DirNode | undefined =>
      fd === PREOPEN_FD ? this.dirNodes[0] : fd === OUTSIDE_FD ? this.dirNodes[OUTSIDE_ID] : undefined;
    /** The folder that a path is looked up from: a preopen's, or an open folder's; undefined for any other descriptor. */
    const baseOf = (fd: number): DirNode | undefined => preopened(fd) ?? (isFile(fd) ? openFolder(fd) : undefined);
    /** The top folder of `node`: the run directory, the folder outside it, or a removed folder. */
    const topOf = (node: DirectoryNode): DirectoryNode => {
      let top = node;
      while (top.parent !== undefined) top = top.parent;
      return top;
    };
    /** The errno of a path call on a descriptor of the directory that is no folder (a free slot's, a file's). */
    const notFolder = (fd: number) => (Atomics.load(this.slots, slotOf(fd)) === 0 ? ERRNO_BADF : ERRNO_NOTDIR);
    const writeFilestat = (pointer: number, node: DirectoryNode) => {
      const out = view(pointer, 64);
      out.setBigUint64(0, 0n, true); // dev
      out.setBigUint64(8, node.ino, true); // ino: the run directory 1, the user's files 2 on, then the folders and the run's files
      out.setBigUint64(16, 0n, true);
      out.setUint8(16, node.kind === 'dir' ? FILETYPE_DIRECTORY : FILETYPE_REGULAR_FILE);
      const linked = node.kind === 'dir' ? !node.removed : node.parent !== undefined;
      out.setBigUint64(24, linked ? 1n : 0n, true); // nlink
      out.setBigUint64(32, BigInt(node.kind === 'file' ? node.size : 0), true);
      for (const at of [40, 48, 56]) out.setBigUint64(at, node.mtime, true);
    };
    /**
     * Reads up to the length of the vectors of `iovs` from `node` at `offset` into them; returns the count. The bytes go
     * straight into the vectors, in order (a vector may take a part of what `readNode` puts, or several parts, and a
     * vector 0 long takes none): a hit of the run's store is copied once, from the store into the guest's memory. Of a file
     * whose bytes have gone, the first chunk is here: a read that begins in it ends with it, and one past it is an error.
     */
    const readInto = (node: FileNode, iovs: number, count: number, offset: bigint): number => {
      const size = BigInt(node.size);
      if (offset >= size) return 0;
      const vectors = view(iovs, 8 * count);
      let wanted = 0;
      for (let i = 0; i < count; i++) wanted += vectors.getUint32(8 * i + 4, true);
      const here = node.sent === undefined ? node.size : Math.min(node.size, CHUNK_BYTES);
      const length = Math.min(wanted, Math.max(0, here - Number(offset)), READ_LIMIT);
      if (length === 0) {
        if (wanted === 0) return 0;
        this.missed ??= node.name;
        throw new Error(`the bytes of ${node.name} have left this worker`);
      }
      // The vector that takes the read's byte `vectorAt` on, as the parts come.
      let vector = 0;
      let vectorAt = 0;
      this.readNode(node, Number(offset), length, (data, at) => {
        for (let done = 0; done < data.length; ) {
          let vectorLength = vectors.getUint32(8 * vector + 4, true);
          while (at + done >= vectorAt + vectorLength) {
            vectorAt += vectorLength;
            vector++;
            vectorLength = vectors.getUint32(8 * vector + 4, true);
          }
          const within = at + done - vectorAt;
          const part = Math.min(vectorLength - within, data.length - done);
          bytes(vectors.getUint32(8 * vector, true) + within, part).set(data.subarray(done, done + part));
          done += part;
        }
      });
      this.share?.took(node.id, Number(offset), Number(offset) + length);
      return length;
    };
    /** Writes the vectors of `iovs` into `node` from `offset`; returns the count, or an errno past the largest file. */
    const writeFrom = (node: FileNode, iovs: number, count: number, offset: number): { readonly count: number } | { readonly errno: number } => {
      const vectors = view(iovs, 8 * count);
      let total = 0;
      for (let i = 0; i < count; i++) total += vectors.getUint32(8 * i + 4, true);
      if (offset + total > Number.MAX_SAFE_INTEGER) return { errno: ERRNO_FBIG };
      let at = offset;
      for (let i = 0; i < count; i++) {
        const length = vectors.getUint32(8 * i + 4, true);
        if (length === 0) continue;
        this.writeNode(node, at, bytes(vectors.getUint32(8 * i, true), length));
        at += length;
      }
      return { count: total };
    };
    /** Whether a descriptor's slot is open for writing (a file of a writable directory opened so). */
    const writes = (fd: number) => (this.modes[slotOf(fd)]! & MODE_WRITE) !== 0;
    /** Ends what this worker need not hold of a file once no descriptor has it open: a removed one's bytes, and the frame in progress of one that goes. */
    const letGo = (node: FileNode) => {
      if (node.parent !== undefined && node.sent === undefined) return;
      for (let slot = 0; slot < OPEN_FILES; slot++) if (Atomics.load(this.slots, slot) === node.id + 1) return;
      if (node.parent === undefined) {
        node.chunks.clear();
        this.forget(node);
      } else if (this.give !== undefined) this.flush(node.sent!, this.give);
    };
    /** Takes `node` out of its folder (the folder changes; a file stays readable through its open descriptors). */
    const unlink = (node: DirectoryNode) => {
      const parent = node.parent;
      if (parent === undefined) return;
      parent.children.delete(node.name);
      parent.mtime = nowNs();
      if (node.kind === 'dir') RunDirectory.removeTree(node);
      else {
        node.parent = undefined;
        this.drop(node);
        letGo(node);
      }
    };
    /**
     * Calls `body` for a descriptor of the directory's files; errors of a read are EIO, and a write that finds no
     * memory is ENOSPC (as a full disk). A descriptor of a folder gets `onFolder`: an errno (what Linux answers for that
     * call on a directory descriptor) or a function of its own.
     */
    const onFile = (
      name: string,
      body: (fd: number, file: FileNode, ...args: Array<number | bigint>) => number,
      onFolder: number | ((fd: number, folder: DirNode, ...args: Array<number | bigint>) => number) = ERRNO_BADF,
    ) => {
      own[name] = (fd, ...args) => {
        const descriptor = Number(fd);
        if (!isFile(descriptor)) return fallback[name]!(fd, ...args);
        const folder = openFolder(descriptor);
        if (folder !== undefined) return typeof onFolder === 'number' ? onFolder : onFolder(descriptor, folder, ...args);
        const file = openFile(descriptor);
        if (file === undefined) return ERRNO_BADF;
        try {
          return body(descriptor, file, ...args);
        } catch (error) {
          return isInstanceOf(error, RangeError) ? ERRNO_NOSPC : ERRNO_IO;
        }
      };
    };
    /** Calls `body` for a path of the directory looked up from `dirfd`; other descriptors go to the shim. */
    const onPath = (name: string, body: (from: DirNode, ...args: Array<number | bigint>) => number) => {
      own[name] = (dirfd, ...args) => {
        const descriptor = Number(dirfd);
        const from = baseOf(descriptor);
        if (from !== undefined) return body(from, ...args);
        if (isFile(descriptor)) return notFolder(descriptor);
        return fallback[name]!(dirfd, ...args);
      };
    };

    /** The name of a preopen's descriptor; undefined for another (the shim's: EBADF past them ends the C library's scan). */
    const preopenName = (fd: number): string | undefined => (fd === PREOPEN_FD ? RUN_DIRECTORY : fd === OUTSIDE_FD ? OUTSIDE_DIRECTORY : undefined);
    own.fd_prestat_get = (fd, pointer) => {
      const name = preopenName(Number(fd));
      if (name === undefined) return fallback.fd_prestat_get!(fd, pointer);
      const out = view(Number(pointer), 8);
      out.setUint8(0, 0); // a directory
      out.setUint32(4, name.length, true); // the length of its name
      return ERRNO_SUCCESS;
    };
    own.fd_prestat_dir_name = (fd, pointer, length) => {
      const name = preopenName(Number(fd));
      if (name === undefined) return fallback.fd_prestat_dir_name!(fd, pointer, length);
      if (Number(length) < name.length) return ERRNO_NAMETOOLONG;
      bytes(Number(pointer), name.length).set(UTF8_ENCODER.encode(name));
      return ERRNO_SUCCESS;
    };
    onPath('path_open', (from, _dirflags, path, pathLength, oflags, rightsBase, _rightsInheriting, fdflags, opened) => {
      const found = lookup(pathAt(Number(path), Number(pathLength)), from);
      if ('errno' in found) return found.errno;
      const flags = Number(oflags);
      const appends = (Number(fdflags) & FDFLAGS_APPEND) !== 0;
      const forWriting = (BigInt(rightsBase!) & RIGHT_FD_WRITE) !== 0n || appends;
      let node: DirectoryNode;
      if (found.node === undefined) {
        if (!(flags & OFLAGS_CREAT)) return ERRNO_NOENT;
        if (!this.writable) return ERRNO_ROFS;
        // As Linux: `open("x/", O_CREAT)` is EISDIR, and O_CREAT with O_DIRECTORY is EINVAL.
        if (found.slash) return ERRNO_ISDIR;
        if (flags & OFLAGS_DIRECTORY) return ERRNO_INVAL;
        const made: FileNode = {
          kind: 'file',
          id: this.fileNodes.length,
          ino: this.nextIno++,
          base: undefined,
          baseSize: 0,
          chunks: new Map(),
          size: 0,
          mtime: nowNs(),
          origin: undefined,
          changed: true,
          read: false,
          sent: undefined,
          parent: found.parent,
          name: found.name,
        };
        this.fileNodes.push(made);
        found.parent.children.set(made.name, made);
        found.parent.mtime = made.mtime;
        node = made;
      } else {
        node = found.node;
        if (flags & OFLAGS_CREAT && flags & OFLAGS_EXCL) return ERRNO_EXIST;
        if (node.kind === 'dir') {
          // As Linux: a folder opens for reading (its reads fail with EISDIR); for writing, with O_CREAT or O_TRUNC it is EISDIR.
          if (forWriting || flags & (OFLAGS_CREAT | OFLAGS_TRUNC)) return ERRNO_ISDIR;
        } else {
          if (flags & OFLAGS_DIRECTORY) return ERRNO_NOTDIR;
          if (!this.writable && (forWriting || flags & OFLAGS_TRUNC)) return ERRNO_ROFS;
          if (flags & OFLAGS_TRUNC && node.size > 0) this.resize(node, 0);
        }
      }
      if (node.kind === 'file' && this.writable && (BigInt(rightsBase!) & RIGHT_FD_READ) !== 0n) node.read = true;
      const state = node.kind === 'dir' ? -(node.id + 1) : node.id + 1;
      for (let slot = 0; slot < OPEN_FILES; slot++) {
        if (Atomics.compareExchange(this.slots, slot, 0, state) !== 0) continue;
        Atomics.store(this.positions, slot, 0n);
        this.modes[slot] = !this.writable || node.kind === 'dir' ? 0 : (forWriting ? MODE_WRITE : 0) | (appends ? MODE_APPEND : 0) | ((BigInt(rightsBase!) & RIGHT_FD_READ) === 0n ? MODE_NO_READ : 0);
        this.listings.delete(slot);
        view(Number(opened), 4).setUint32(0, FILE_FD_BASE + slot, true);
        return ERRNO_SUCCESS;
      }
      return ERRNO_MFILE;
    });
    onPath('path_filestat_get', (from, _flags, path, pathLength, pointer) => {
      const found = lookup(pathAt(Number(path), Number(pathLength)), from);
      if ('errno' in found) return found.errno;
      if (found.node === undefined) return ERRNO_NOENT;
      writeFilestat(Number(pointer), found.node);
      return ERRNO_SUCCESS;
    });
    onPath('path_readlink', (from, path, pathLength) => {
      const found = lookup(pathAt(Number(path), Number(pathLength)), from);
      if ('errno' in found) return found.errno;
      // No file of the directory is a symbolic link.
      return found.node === undefined ? ERRNO_NOENT : ERRNO_INVAL;
    });
    onPath('path_create_directory', (from, path, pathLength) => {
      if (!this.writable) return ERRNO_ROFS;
      const found = lookup(pathAt(Number(path), Number(pathLength)), from);
      if ('errno' in found) return found.errno;
      if (found.node !== undefined) return ERRNO_EXIST;
      const made: DirNode = { kind: 'dir', id: this.dirNodes.length, ino: this.nextIno++, children: new Map(), parent: found.parent, name: found.name, removed: false, mtime: nowNs() };
      this.dirNodes.push(made);
      found.parent.children.set(made.name, made);
      found.parent.mtime = made.mtime;
      return ERRNO_SUCCESS;
    });
    onPath('path_unlink_file', (from, path, pathLength) => {
      if (!this.writable) return ERRNO_ROFS;
      const found = lookup(pathAt(Number(path), Number(pathLength)), from);
      if ('errno' in found) return found.errno;
      if (found.node === undefined) return ERRNO_NOENT;
      // As Linux: unlink of a folder is EISDIR; `x/` of a file was ENOTDIR above.
      if (found.node.kind === 'dir') return ERRNO_ISDIR;
      unlink(found.node);
      return ERRNO_SUCCESS;
    });
    onPath('path_remove_directory', (from, path, pathLength) => {
      if (!this.writable) return ERRNO_ROFS;
      const found = lookup(pathAt(Number(path), Number(pathLength)), from);
      if ('errno' in found) return found.errno;
      if (found.node === undefined) return ERRNO_NOENT;
      if (found.node.kind === 'file') return ERRNO_NOTDIR;
      // As Linux: `rmdir(".")` is EINVAL, `rmdir("..")` ENOTEMPTY, the run directory itself EBUSY.
      if (found.name === '.') return ERRNO_INVAL;
      if (found.name === '..') return ERRNO_NOTEMPTY;
      if (found.node.parent === undefined) return ERRNO_BUSY;
      if (found.node.children.size > 0) return ERRNO_NOTEMPTY;
      unlink(found.node);
      return ERRNO_SUCCESS;
    });
    own.path_rename = (oldfd, oldPath, oldLength, newfd, newPath, newLength) => {
      const oldFrom = baseOf(Number(oldfd));
      const newFrom = baseOf(Number(newfd));
      if (oldFrom === undefined && newFrom === undefined) {
        if (isFile(Number(oldfd))) return notFolder(Number(oldfd));
        if (isFile(Number(newfd))) return notFolder(Number(newfd));
        return fallback.path_rename!(oldfd, oldPath, oldLength, newfd, newPath, newLength);
      }
      // One side outside the directory: another file system (EXDEV), or a descriptor that is no folder.
      if (oldFrom === undefined) return isFile(Number(oldfd)) ? notFolder(Number(oldfd)) : ERRNO_XDEV;
      if (newFrom === undefined) return isFile(Number(newfd)) ? notFolder(Number(newfd)) : ERRNO_XDEV;
      if (!this.writable) return ERRNO_ROFS;
      const source = lookup(pathAt(Number(oldPath), Number(oldLength)), oldFrom);
      if ('errno' in source) return source.errno;
      if (source.node === undefined) return ERRNO_NOENT;
      const target = lookup(pathAt(Number(newPath), Number(newLength)), newFrom);
      if ('errno' in target) return target.errno;
      const node = source.node;
      // As Linux: the names `.` and `..` and the run directory itself do not move (EBUSY).
      if (source.name === '.' || source.name === '..' || node.parent === undefined) return ERRNO_BUSY;
      // Between the run directory and the folder outside it, as between two file systems (EXDEV).
      if (topOf(node) !== topOf(target.node ?? target.parent)) return ERRNO_XDEV;
      if (target.node === undefined) {
        // `new/` names a folder: a file does not go there (ENOTDIR).
        if (target.slash && node.kind === 'file') return ERRNO_NOTDIR;
      } else {
        if (target.node === node) return ERRNO_SUCCESS;
        if (target.name === '.' || target.name === '..' || target.node.parent === undefined) return ERRNO_BUSY;
        if (node.kind === 'file' && target.node.kind === 'dir') return ERRNO_ISDIR;
        if (node.kind === 'dir' && target.node.kind === 'file') return ERRNO_NOTDIR;
        if (target.node.kind === 'dir' && target.node.children.size > 0) return ERRNO_NOTEMPTY;
      }
      const parent = target.node === undefined ? target.parent : target.node.parent!;
      // A folder does not go into itself or into a folder of its own (EINVAL).
      if (node.kind === 'dir') for (let up: DirNode | undefined = parent; up !== undefined; up = up.parent) if (up === node) return ERRNO_INVAL;
      if (target.node !== undefined) unlink(target.node);
      node.parent!.children.delete(node.name);
      node.parent!.mtime = nowNs();
      node.parent = parent;
      node.name = target.name;
      parent.children.set(node.name, node);
      parent.mtime = nowNs();
      return ERRNO_SUCCESS;
    };
    own.fd_filestat_get = (fd, pointer) => {
      const top = preopened(Number(fd));
      if (top !== undefined) {
        writeFilestat(Number(pointer), top);
        return ERRNO_SUCCESS;
      }
      if (!isFile(Number(fd))) return fallback.fd_filestat_get!(fd, pointer);
      const node = openFolder(Number(fd)) ?? openFile(Number(fd));
      if (node === undefined) return ERRNO_BADF;
      writeFilestat(Number(pointer), node);
      return ERRNO_SUCCESS;
    };
    own.fd_fdstat_get = (fd, pointer) => {
      const folder = preopened(Number(fd)) !== undefined || (isFile(Number(fd)) && openFolder(Number(fd)) !== undefined);
      if (!folder && !isFile(Number(fd))) return fallback.fd_fdstat_get!(fd, pointer);
      if (!folder && openFile(Number(fd)) === undefined) return ERRNO_BADF;
      const mode = folder ? 0 : this.modes[slotOf(Number(fd))]!;
      const fileRights = (mode & MODE_NO_READ ? FILE_RIGHTS & ~RIGHT_FD_READ : FILE_RIGHTS) | (mode & MODE_WRITE ? FILE_WRITE_RIGHTS : 0n);
      const folderRights = DIRECTORY_RIGHTS | (this.writable ? DIRECTORY_WRITE_RIGHTS : 0n);
      const out = view(Number(pointer), 24);
      out.setBigUint64(0, 0n, true);
      out.setUint8(0, folder ? FILETYPE_DIRECTORY : FILETYPE_REGULAR_FILE);
      out.setUint16(2, mode & MODE_APPEND ? FDFLAGS_APPEND : 0, true);
      out.setBigUint64(8, folder ? folderRights : fileRights, true);
      out.setBigUint64(16, folder ? FILE_RIGHTS | (this.writable ? FILE_WRITE_RIGHTS : 0n) | folderRights : 0n, true);
      return ERRNO_SUCCESS;
    };
    // A read of a folder's descriptor is EISDIR, as on Linux, where the open succeeded; of a file open for writing only, EBADF.
    onFile(
      'fd_read',
      (fd, file, iovs, count, nread) => {
        const slot = slotOf(fd);
        if (this.modes[slot]! & MODE_NO_READ) return ERRNO_BADF;
        const got = readInto(file, Number(iovs), Number(count), Atomics.load(this.positions, slot));
        Atomics.add(this.positions, slot, BigInt(got));
        view(Number(nread), 4).setUint32(0, got, true);
        return ERRNO_SUCCESS;
      },
      ERRNO_ISDIR,
    );
    onFile(
      'fd_pread',
      (fd, file, iovs, count, offset, nread) => {
        if (this.modes[slotOf(fd)]! & MODE_NO_READ) return ERRNO_BADF;
        const got = readInto(file, Number(iovs), Number(count), BigInt.asUintN(64, BigInt(offset!)));
        view(Number(nread), 4).setUint32(0, got, true);
        return ERRNO_SUCCESS;
      },
      ERRNO_ISDIR,
    );
    // A write goes at the descriptor's position, or at the end of a file opened to append (as Linux's O_APPEND, also for
    // `pwrite`); a descriptor that is not open for writing (a folder's, a file's opened to read) is EBADF.
    onFile('fd_write', (fd, file, iovs, count, written) => {
      const slot = slotOf(fd);
      if (!writes(fd)) return ERRNO_BADF;
      const at = this.modes[slot]! & MODE_APPEND ? file.size : Number(Atomics.load(this.positions, slot));
      const done = writeFrom(file, Number(iovs), Number(count), at);
      if ('errno' in done) return done.errno;
      Atomics.store(this.positions, slot, BigInt(at + done.count));
      view(Number(written), 4).setUint32(0, done.count, true);
      return ERRNO_SUCCESS;
    });
    onFile('fd_pwrite', (fd, file, iovs, count, offset, written) => {
      if (!writes(fd)) return ERRNO_BADF;
      const asked = BigInt.asIntN(64, BigInt(offset!));
      if (asked < 0n) return ERRNO_INVAL;
      if (asked > BigInt(Number.MAX_SAFE_INTEGER)) return ERRNO_FBIG;
      const at = this.modes[slotOf(fd)]! & MODE_APPEND ? file.size : Number(asked);
      const done = writeFrom(file, Number(iovs), Number(count), at);
      if ('errno' in done) return done.errno;
      view(Number(written), 4).setUint32(0, done.count, true);
      return ERRNO_SUCCESS;
    });
    // As Linux's ftruncate: a file not open for writing (or a folder) is EINVAL.
    onFile(
      'fd_filestat_set_size',
      (fd, file, size) => {
        if (!writes(fd)) return ERRNO_INVAL;
        const length = BigInt.asUintN(64, BigInt(size!));
        if (length > BigInt(Number.MAX_SAFE_INTEGER)) return ERRNO_FBIG;
        this.resize(file, Number(length));
        return ERRNO_SUCCESS;
      },
      ERRNO_INVAL,
    );
    // As Linux's posix_fallocate: the file is at least `offset + length` long; a descriptor not open for writing is EBADF.
    onFile('fd_allocate', (fd, file, offset, length) => {
      if (!writes(fd)) return ERRNO_BADF;
      const end = BigInt.asUintN(64, BigInt(offset!)) + BigInt.asUintN(64, BigInt(length!));
      if (end > BigInt(Number.MAX_SAFE_INTEGER)) return ERRNO_FBIG;
      if (Number(end) > file.size) this.resize(file, Number(end));
      return ERRNO_SUCCESS;
    });
    const setTimes = (node: DirectoryNode, mtime: number | bigint | undefined, flags: number | bigint | undefined) => {
      if (!this.writable) return ERRNO_ROFS;
      const which = Number(flags);
      if (which & FSTFLAGS_MTIM_NOW) node.mtime = nowNs();
      else if (which & FSTFLAGS_MTIM) node.mtime = BigInt.asUintN(64, BigInt(mtime!));
      return ERRNO_SUCCESS;
    };
    onFile(
      'fd_filestat_set_times',
      (_fd, file, _atim, mtim, flags) => setTimes(file, mtim, flags),
      (_fd, folder, _atim, mtim, flags) => setTimes(folder, mtim, flags),
    );
    onPath('path_filestat_set_times', (from, _lookupFlags, path, pathLength, _atim, mtim, flags) => {
      const found = lookup(pathAt(Number(path), Number(pathLength)), from);
      if ('errno' in found) return found.errno;
      if (found.node === undefined) return ERRNO_NOENT;
      return setTimes(found.node, mtim, flags);
    });
    /** The seek of a descriptor whose end is `size` bytes (a folder's is 0). */
    const seek = (fd: number, size: number, offset: number | bigint | undefined, whence: number | bigint | undefined, result: number | bigint | undefined) => {
      const slot = slotOf(fd);
      const from = [0n, Atomics.load(this.positions, slot), BigInt(size)][Number(whence)];
      const to = from === undefined ? -1n : from + BigInt.asIntN(64, BigInt(offset!));
      if (to < 0n) return ERRNO_INVAL;
      Atomics.store(this.positions, slot, to);
      view(Number(result), 8).setBigUint64(0, to, true);
      return ERRNO_SUCCESS;
    };
    onFile('fd_seek', (fd, file, offset, whence, result) => seek(fd, file.size, offset, whence, result), (fd, _folder, offset, whence, result) =>
      seek(fd, 0, offset, whence, result),
    );
    const tell = (fd: number, result: number | bigint | undefined) => {
      view(Number(result), 8).setBigUint64(0, Atomics.load(this.positions, slotOf(fd)), true);
      return ERRNO_SUCCESS;
    };
    onFile('fd_tell', (fd, _file, result) => tell(fd, result), (fd, _folder, result) => tell(fd, result));
    for (const name of ['fd_advise', 'fd_sync', 'fd_datasync']) onFile(name, () => ERRNO_SUCCESS, ERRNO_SUCCESS);
    // The flags of a descriptor: only O_APPEND, on a file open for writing, as Linux's fcntl(F_SETFL) sets it.
    const setFlags = (fd: number, flags: number | bigint | undefined, file: boolean) => {
      const wanted = Number(flags);
      if (wanted === 0 || (file && wanted === FDFLAGS_APPEND && writes(fd))) {
        const slot = slotOf(fd);
        this.modes[slot] = (this.modes[slot]! & ~MODE_APPEND) | (wanted === FDFLAGS_APPEND ? MODE_APPEND : 0);
        return ERRNO_SUCCESS;
      }
      return ERRNO_NOTCAPABLE;
    };
    onFile('fd_fdstat_set_flags', (fd, _file, flags) => setFlags(fd, flags, true), (fd, _folder, flags) => setFlags(fd, flags, false));
    onFile('fd_readdir', () => ERRNO_NOTDIR, (fd, folder, buffer, length, cookie, used) => {
      // The folder's entries, as the OS lists them: `.` and `..`, then the names in the folder, in byte order. A listing
      // that goes on (a cookie after the first) reads the entries that the folder had when it began (POSIX leaves a
      // name made or removed since then open), so a run that removes what it lists sees each entry once.
      const slot = slotOf(fd);
      const next0 = Number(BigInt.asUintN(32, BigInt(cookie!)));
      let entries = next0 === 0 ? undefined : this.listings.get(slot);
      if (entries === undefined) {
        const children = [...folder.children.values()].map((child) => ({
          bytes: UTF8_ENCODER.encode(child.name),
          type: child.kind === 'dir' ? FILETYPE_DIRECTORY : FILETYPE_REGULAR_FILE,
          ino: child.ino,
        }));
        children.sort((a, b) => compareBytes(a.bytes, b.bytes));
        entries = [
          { bytes: UTF8_ENCODER.encode('.'), type: FILETYPE_DIRECTORY, ino: folder.ino },
          { bytes: UTF8_ENCODER.encode('..'), type: FILETYPE_DIRECTORY, ino: (folder.parent ?? folder).ino },
          ...children,
        ];
        this.listings.set(slot, entries);
      }
      const room = Number(length);
      const target = bytes(Number(buffer), room);
      let written = 0;
      for (let next = next0; next < entries.length && written < room; next++) {
        const entry = entries[next]!;
        const record = new Uint8Array(24 + entry.bytes.length);
        const header = new DataView(record.buffer);
        header.setBigUint64(0, BigInt(next + 1), true); // d_next: the cookie of the entry after this
        header.setBigUint64(8, entry.ino, true); // d_ino
        header.setUint32(16, entry.bytes.length, true);
        header.setUint8(20, entry.type);
        record.set(entry.bytes, 24);
        const taken = Math.min(record.length, room - written);
        target.set(record.subarray(0, taken), written);
        written += taken;
      }
      view(Number(used), 4).setUint32(0, written, true);
      return ERRNO_SUCCESS;
    });
    own.fd_close = (fd) => {
      const descriptor = Number(fd);
      if (!isFile(descriptor)) return fallback.fd_close!(fd);
      const slot = slotOf(descriptor);
      const state = Atomics.load(this.slots, slot);
      if (state === 0 || Atomics.compareExchange(this.slots, slot, state, 0) !== state) return ERRNO_BADF;
      this.modes[slot] = 0;
      this.listings.delete(slot);
      const node = state > 0 ? this.fileNodes[state - 1] : undefined;
      if (node !== undefined) letGo(node);
      return ERRNO_SUCCESS;
    };
    const merged: WasiImports = { ...fallback };
    // Only the functions that the module imports from the shim are replaced; the others stay out.
    for (const [name, call] of Object.entries(own)) if (name in fallback) merged[name] = call;
    return merged as WebAssembly.ModuleImports;
  }
}
