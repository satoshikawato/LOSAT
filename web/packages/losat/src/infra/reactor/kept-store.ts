// The bytes that the reads of a run took from the user's files (their Blobs), kept for the run's next reads, as an OS
// keeps them in its cache (`KeptStore`; line NP WW4m, 2026-11-30). There is one store for each run, a buffer of its own
// that the run's directory makes when the run's files are opened (run-directory.ts `open`), for the run's number of
// threads (`makeStore`): a SharedArrayBuffer in the threaded instance, which every thread of the run gets with its start,
// beside the run's files (thread-host.ts `spawn`), or an ArrayBuffer in the serial instance; one code path for both. Each
// thread of the run takes a place of its own in the store (`new KeptStore`) and gives it back when it returns or faults
// (`leave`); a thread more than the run's, with no place, keeps its own pieces in a store of its own, as a thread did
// before WW4m. No one holds the store once the run's directory has the next run's files and its threads have returned.
//
// A read keeps its bytes in one of two ways (WW4m R3, DESIGN_R3.md, `V8-s8-b64`). A read that reads ahead (it takes bytes
// beyond those it asks for) in a run of more than one thread is a SHARED piece: its bytes, the whole read, are copied into
// the run's blocks, and any thread of the run takes them. A search's threads take a database's blocks in turn, so that no
// thread's next block follows its own last one: in one store the blocks form one stream again, read ahead as a file read
// in order (WW4m's replay of the reads that blastp of 5 proteins against 600,000 with 4 threads made in Chromium: 604
// reads of the Blobs with the bytes kept per thread, 111-114 with the read-ahead shared). Every other read is the thread's
// OWN piece: the Blob's array itself, not copied, which only the thread that read it takes, as each thread kept its reads
// before WW4m. Those are the reads that no other thread takes bytes of: the replay of blastn with 4 threads copied 1.0-1.7
// MiB instead of 40 MiB (every byte that R1 of WW4m read), and no thread read a file more than before WW4m, where R1's
// threads let go of each other's pieces. The serial instance's one thread has no other thread to share with: it copies
// nothing. An own piece is still written in the run's table (its file, place and read-ahead, not its bytes), so that a
// read of another thread that goes on from there reads ahead as from a piece of its own: without it, the replay lost the
// stream in 3 of 40 runs. A read elsewhere (one that neither goes on from kept bytes nor begins at the file's start)
// whose bytes lie in one block of BLOCK_BYTES of the file takes the whole block, cut at the file's end, as an OS reads a
// file's whole pages: a read of a Blob costs the same up to 64 KiB, and the runs that read at random ask for bytes near
// those they asked for before (line WPUB-COLTITLE M1B, 2026-12-22: blast_formatter of a -db archive of 500 subjects of the
// 16S database made 3,749 reads of the Blobs in Chromium, 5.2 s of its 6.2, where each read took only its own bytes;
// 62-82 % of the reads of the logged runs asked for bytes read before). A read elsewhere whose bytes lie in more than one
// block reads its own bytes, as before: past a block, each byte that a read adds costs its read, so the blocks around it
// would cost bytes and gain few reads (line WPUB-COLTITLE R1I, 2026-12-23: a search's 16 threads read a database's
// sequences in chunks of 256 KiB that follow one another, each while the others' reads are in flight, so each is a read
// elsewhere; taking their whole blocks read each block where two chunks meet twice, 25 % more bytes, and a file not in
// the computer's cache yet takes its time by its bytes: 14.5 s instead of 8.8 s of the threads all waiting in Firefox).
//
// Each thread is charged its own pieces (their exact bytes) and the shared pieces that it read (their whole blocks), at
// most KEEP_BYTES in KEEP_PIECES pieces, and lets go of those it used longest ago, of either kind, as each thread did
// before WW4m. An own piece of which a read asks again for bytes goes among the run's pieces asked again, at most
// AGAIN_BYTES besides for the whole run, which its threads share (line WPUB-COLTITLE, DECISIONS 80), and which the pieces
// used once never make go, as Linux keeps the pages used twice on a list of their own (mm/swap.c `folio_mark_accessed`);
// a thread whose piece would pass that bound lets go of its own pieces asked again used longest ago, and where those
// cannot make room the piece stays among those it used once. A read asks again for bytes of a piece not asked again yet (`asksAgain`) when it
// does not go on from where the last read that took bytes of the piece ended (it takes them from more than a byte before
// that end, or takes none past it), so that each place of a file read in several places in turn (a database's index)
// goes on, and when the thread's previous read of the file ended in another piece: a read's use of the piece where that
// read ended does not count, as Linux does not count a read's use of the page where the file's previous read ended
// (mm/filemap.c `filemap_read`, `pos_same_folio`), so that the reads of one fetch of a subject (its last byte, its
// sequence, its last byte again) ask nothing again. A file read in order asks nothing again, nor a file of more than
// KEEP_BYTES read in passes (its first pieces are gone when a pass comes back to them), and keeps what it kept before;
// the places that a run reads again and again stay however much it reads once meanwhile (a model of the two lists on
// M1B's logs: 213-294 reads of the Blobs, where KEEP_BYTES of whole blocks alone read 372-2,590 and 32 MiB of them by
// last use 213-252 but kept 32 MiB of a file read in order too). The shared pieces are at most KEEP_BYTES in
// KEEP_PIECES pieces for the whole run: past that, the shared piece used longest ago goes, whichever thread read it
// (its charge falls). A piece of more than KEEP_BYTES is not kept. A shared piece's bytes lie in whole blocks of
// BLOCK_BYTES, 64 KiB, not always the next ones, its last block in part: a read-ahead takes 64 KiB times a power of 2,
// so only a read cut at a file's end leaves part of a block. A block is written only when a piece first takes it (never
// filled before), and stays written when its piece goes. The run's memory for kept bytes, its own pieces' bytes and the
// blocks that it ever wrote, is at most its number of threads times KEEP_BYTES, the bound of its threads before WW4m
// (review of R3, should-fix 2): where an own piece would pass it, the reading thread's own pieces used once longest ago
// go, and where none of those is left, the read is not kept; and AGAIN_BYTES for the run for the pieces asked again.
// A shared piece never passes it: it writes a block for the first time only where no written block is free, and the
// run's memory is then its threads' charges. The blocks that the run never wrote are counted as the browser counts them
// (one that gives a buffer all of its pages at once gives it the KEEP_BYTES of blocks). The serial instance's store has
// no blocks: its one thread keeps at most KEEP_BYTES of pieces used once, as before WW4m, and the run's AGAIN_BYTES of
// pieces asked again.
//
// One lock word (Atomics) guards the table of pieces and the free blocks, and the bytes are copied into and out of the
// blocks under it. A read of bytes that the thread's own pieces keep takes no lock: they are its own arrays, which no
// other thread changes (review of R3, nit 3); the first read that asks again for bytes of a piece takes it, as the
// piece's charge moves among the run's pieces asked again, words that another thread changes too when it lets go of the
// piece (`forget`); while the run's pieces asked again have no room for it (other threads hold all of the run's
// AGAIN_PIECES, or so much of its AGAIN_BYTES that the piece does not fit, or the thread has no place in the run's
// store), each later read that asks again for it takes the lock again. The lock is taken where another thread let go
// of the piece (`forget`), or where a shared piece made before it held some of its bytes when it was made: a read takes
// them from the piece made first. Each use takes a stamp from the run's clock: the uses that the table records (a
// shared piece's, a new or kept piece's) and the uses of own pieces under the lock take it while they hold the lock,
// so that the stamps of shared pieces grow in the order in which the threads hold it; the bytes of own pieces taken
// without the lock take their own stamp (second review of R3b, nit B). A read of the Blob happens outside the lock: for
// a shared piece, on a piece that it reserved as being filled. A thread that needs bytes of a piece being filled waits
// on the piece's word (`Atomics.wait`), which the filler changes and notifies once the bytes are in or its read failed,
// then looks again. The filler settles its piece however its read ends (`finally`): after a failed read the piece is
// free, the first waiter to look again reserves it and reads the bytes itself, and the others wait on that read, so
// that each thread that cannot have the bytes reports its own error. A piece being filled is never taken for another; a
// read ahead that finds no room among the shared pieces (they are all being filled) is the thread's own, read ahead as
// before WW4m, and nothing goes for it before. An own piece is written in the table only once its read has its bytes,
// so that a failed read leaves nothing. Every wait, for a piece or for the lock, waits in slices of WAIT_SLICE_MS, as
// every wait of the package does: WebKit ends a worker whose thread waits only once the wait returns (thread-host.ts,
// shared-memory.ts `endWaits`), and a cancel ends the run's workers while one may be inside a fill. The serial instance
// never waits: it has no piece being filled.
//
// The file of a piece is a number that means the same file on every thread of the run (its number in the run's list of
// files, run-directory.ts); a run never takes the bytes of another's files, which are in another store. Positions are
// kept in Float64Array, exact for every size of file.
// The module uses only syntax that Node can run by stripping its types (tests/support/kept-store-worker.ts).

/** The most bytes that a read of a file in order takes beyond what it asks for (`KeptStore.read`); the first time, 64 KiB. */
export const AHEAD_BYTES = 1024 * 1024;
export const FIRST_AHEAD_BYTES = 64 * 1024;
/**
 * The most bytes of the user's files that a thread of a run is charged for among the pieces that it used once (its own
 * pieces that no read asked again and the shared pieces that it read, `KeptStore.read`), and in how many pieces: those it
 * used last. The same bound holds the run's shared pieces, those used last by any thread. 8 MiB is room for a full
 * read-ahead in each of the 8 places that a search's reads in OID order take at once (LOSAT/core/src/seqdb/file.rs
 * `IN_ORDER_WINDOWS`), and in one store the threads' places form one stream per place. It was each reading thread's bound
 * before line NP WW4m, and it is again. KEEP_PIECES lets the bytes decide: a piece holds a block at least (a read
 * elsewhere in one block takes the block, one over more blocks its own bytes, a read ahead FIRST_AHEAD_BYTES at least
 * from where it begins) but where a file's end cuts it or a read elsewhere of less than a block crosses a block's end
 * (0.1-0.3 % of the reads of M1B's logs).
 */
export const KEEP_BYTES = 8 * AHEAD_BYTES;
/**
 * The bytes of a block of a file: a read elsewhere whose bytes lie in one block takes the whole block, as a read of a Blob
 * costs the same up to 64 KiB (line WPUB-COLTITLE M1B, 2026-12-22: 1.1-1.4 ms in Chromium, 0.67 ms in Firefox); one
 * whose bytes lie in more blocks reads its own bytes, as each byte more costs its read there (R1I, 2026-12-23). The
 * shared pieces lie in blocks of this size too: a piece takes whole blocks, its last one in part. A shared piece reads
 * ahead FIRST_AHEAD_BYTES times a power of 2, so it fills its blocks but at a file's end.
 */
export const BLOCK_BYTES = FIRST_AHEAD_BYTES;
export const KEEP_PIECES = KEEP_BYTES / BLOCK_BYTES;
/**
 * The most bytes of the threads' own pieces that their reads asked again (`KeptStore.read`), for the whole run, besides the
 * KEEP_BYTES of each thread, and in how many pieces (AGAIN_PIECES, the run's pieces asked again in its table): those each
 * thread used last. A run that reads at random asks again for bytes that it read before, far apart: the subjects'
 * sequences that blast_formatter of a -db archive fetches in the order of their scores, each in several reads and passes,
 * and the index offsets and sequences that a search fetches again (M1B: 62-82 % of 3,749-51,762 reads, with a median of
 * 572-4,156 reads between). One bound for the run, which its threads share, as an OS has one cache for a program's
 * threads (line WPUB-COLTITLE, DECISIONS 80, 2026-12-23): blast_formatter of a 10-query -max_target_seqs 1000 archive on a
 * 99 MiB database held 89.7 MiB asked again in its one thread, and a 16-thread search of that database 89 MiB for the
 * whole run, 31 MiB in one thread and at most 6 MiB in each other (RS2B: the formatter took 8,982 reads of the Blobs
 * instead of 21,340 with 120 MiB per thread instead of 24, 55.9 % less time in Chromium and 55.2 % in Firefox; 56 MiB
 * gave about half). 120 MiB holds both, and a run of T threads keeps at most 120 MiB plus T times KEEP_BYTES, where 120 MiB per
 * thread would allow T times 128 MiB. A thread may hold all of it; one whose piece asked again does not fit lets go of
 * its own pieces asked again used longest ago, never another thread's, and where those cannot make room the piece stays
 * among those it used once (`askAgain`): no thread waits for room. A place asked again while it is among the thread's
 * last KEEP_BYTES read once stays; a run that comes back to a place only after more than KEEP_BYTES read once reads it
 * again. A run that asks nothing again (a file read in order, or one of more than KEEP_BYTES read in passes) keeps
 * nothing more than KEEP_BYTES per thread.
 */
export const AGAIN_BYTES = 15 * KEEP_BYTES;
/** The run's pieces asked again (1,920), any thread's: one thread may hold them all. */
const AGAIN_PIECES = AGAIN_BYTES / BLOCK_BYTES;
/**
 * The own pieces of each thread's place in the table, those that no read asked again (KEEP_PIECES): a piece asked again
 * moves among the run's AGAIN_PIECES (`askAgain`).
 */
const OWN_SLOTS = KEEP_PIECES;
/** The blocks of a store of more than one thread: those of the shared pieces, at most KEEP_BYTES. */
const BLOCKS = KEEP_BYTES / BLOCK_BYTES;
/**
 * The longest that a wait of the store waits before it looks again (thread-host.ts `WAIT_SLICE_MS`): a worker that WebKit
 * is ending ends between two slices, and a wait that a notify ended looks again at once.
 */
export const WAIT_SLICE_MS = 100;

// The Int32 words of the store: first its own.
/** 0 when free, 1 when a thread holds it, 2 when a thread holds it and another waits for it. */
const LOCK = 0;
/** The blocks handed out so far: those from here on were never used (never written). */
const HIGH = 1;
/** The first block of the chain of blocks that pieces gave back, plus 1 (0: none). */
const FREE = 2;
/** The blocks of that chain. */
const FREE_BLOCKS = 3;
/** The threads that wait for bytes being read (`waiting`). */
const WAITING = 4;
/** The run's threads (`makeStore`): the places of the store. */
const THREADS = 5;
/** Changes when a thread lets go of another thread's own pieces (`forget`): the owner then lets go of their arrays. */
const FORGOT = 6;
/** The bytes of the shared pieces' blocks, whole blocks, of those being filled too (at most KEEP_BYTES). */
const SHARED_BYTES = 7;
/** The shared pieces (at most KEEP_PIECES). */
const SHARED_PIECES = 8;
// Word 9 is not used (it counted the bytes of the own pieces, OWN_BYTES among the Float64 words now).
/**
 * The bytes of the own pieces of every thread that a read asked again: at most AGAIN_BYTES for the run, whatever its
 * threads (`askAgain` adds a piece only within it), so an Int32 word holds it (125,829,120 < 2^31).
 */
const AGAIN_ALL = 10;
/** The own pieces of every thread that a read asked again: at most AGAIN_PIECES for the run. */
const AGAIN_N = 11;
const HEAD_INTS = 12;
// Then each thread's place: whether a thread holds it, the bytes and pieces used once that its thread is charged for, and
// the bytes and pieces of its own that its reads asked again.
const TAKEN = 0;
const CHARGED = 1;
const PIECES = 2;
const AGAIN_CHARGED = 3;
const AGAIN_COUNT = 4;
const PLACE_INTS = 6;
// Then the pieces: KEEP_PIECES shared ones, then OWN_SLOTS own ones of each place that no read asked again, then the run's
// AGAIN_PIECES own pieces asked again, any thread's. Each piece's: what it is, its file, its first block plus 1 (the next
// ones follow in the chain; a shared piece's), how many bytes its read took beyond those it asked for, the word that its
// waiters wait on, which changes at each change of the piece, the place of the thread that read it, and whether a read
// asked it again (an own piece's, among the run's pieces asked again).
const STATE = 0;
const FILE = 1;
const FIRST_BLOCK = 2;
const AHEAD = 3;
const SEQ = 4;
const OWNER = 5;
const AGAIN = 6;
const PIECE_INTS = 8;
// Then per block, the block after it in its piece or in the free chain, plus 1 (0: none).
// The Float64 words: the store's clock of uses (a BigInt64 word that a read adds 1 to, `Atomics.add`, under the lock and
// for the bytes of own pieces that it takes without the lock, `KeptStore.stamp`), its count of pieces made, and the bytes
// of the own pieces of every thread (OWN_BYTES, a BigInt64 word: those that no read asked again, with the blocks ever
// written, are at most THREADS times KEEP_BYTES, past 2^31 at 256 threads; those asked again at most AGAIN_BYTES), then
// each piece's start in its file, length, last use and when it was made (the piece made first goes first among those last
// used together, as a list in order would).
const CLOCK = 0;
const BORN = 1;
const OWN_BYTES = 2;
const HEAD_FLOATS = 3;
const START = 0;
const LENGTH = 1;
const USED = 2;
const PIECE_BORN = 3;
const PIECE_FLOATS = 4;

const EMPTY = 0;
const FILLING = 1;
const READY = 2;

/** Where the parts of a store of `threads` threads lie: Int32 words, Float64 words from `floatsAt`, blocks from `blocksAt`. */
function layoutOf(threads: number) {
  const pieces = KEEP_PIECES + threads * OWN_SLOTS + AGAIN_PIECES;
  const piecesAt = HEAD_INTS + threads * PLACE_INTS;
  const nextAt = piecesAt + pieces * PIECE_INTS;
  const blocks = threads > 1 ? BLOCKS : 0;
  const ints = nextAt + blocks;
  const floatsAt = Math.ceil((4 * ints) / 8) * 8;
  const floats = HEAD_FLOATS + pieces * PIECE_FLOATS;
  const blocksAt = Math.ceil((floatsAt + 8 * floats) / 4096) * 4096;
  return { pieces, piecesAt, nextAt, blocks, ints, floatsAt, floats, blocksAt, bytes: blocksAt + blocks * BLOCK_BYTES };
}

/**
 * The bytes of the store of a run of `threads` threads: its table (per thread OWN_SLOTS own pieces of 64 bytes, 8 KiB,
 * and a place of 24 bytes; KEEP_PIECES shared pieces and the run's AGAIN_PIECES own pieces asked again, 64 bytes each,
 * 128 KiB), then, with more than one thread, the blocks of the shared pieces (KEEP_BYTES).
 */
export function storeBytes(threads: number): number {
  return layoutOf(threads).bytes;
}

/**
 * A new store for a run of `threads` threads (its directory's `open`): a SharedArrayBuffer that the run's threads share,
 * or an ArrayBuffer of the serial instance's run.
 */
export function makeStore(threads: number, shared: boolean): ArrayBuffer | SharedArrayBuffer {
  if (!Number.isInteger(threads) || threads < 1) throw new Error(`a run has 1 thread or more, not ${threads}`);
  const bytes = storeBytes(threads);
  const buffer = shared ? new SharedArrayBuffer(bytes) : new ArrayBuffer(bytes);
  new Int32Array(buffer, 0, HEAD_INTS)[THREADS] = threads;
  return buffer;
}

/** Takes the first place of the store `buffer` of `threads` threads that no thread holds, or -1 where its threads hold all. */
function placeIn(buffer: ArrayBuffer | SharedArrayBuffer, threads: number): number {
  const ints = new Int32Array(buffer, 0, HEAD_INTS + threads * PLACE_INTS);
  for (let t = 0; t < threads; t++) if (Atomics.compareExchange(ints, HEAD_INTS + t * PLACE_INTS + TAKEN, 0, 1) === 0) return t;
  return -1;
}

/** Reads the bytes `start` to `end` of the file from its Blob. */
export type PieceRead = (start: number, end: number) => Uint8Array;
/**
 * Takes bytes of a read (`KeptStore.read`), in the order of the file: `bytes` are the file's from the read's byte `at` on,
 * a view of the store's blocks or of the Blob's bytes that it copies before it returns (the guest's vectors, an array).
 */
export type PiecePut = (bytes: Uint8Array, at: number) => void;

/** A thread's own piece: the bytes of the Blob that its read took, which only this thread takes. */
interface OwnPiece {
  /** Its piece in the run's table, among the thread's own, or among the run's pieces asked again once a read asked it again. */
  piece: number;
  /** The piece's word when it was made or moved (`askAgain`): another means that another thread let go of it (`forget`). */
  seq: number;
  readonly file: number;
  readonly start: number;
  readonly bytes: Uint8Array;
  readonly ahead: number;
  readonly born: number;
  /**
   * Whether a shared piece of the file made before it held some of its bytes when it was made: a read then takes those
   * bytes from the piece made first, which only the table shows (under the lock).
   */
  readonly shadowed: boolean;
  used: number;
  /** Whether a read asked again for its bytes (`asksAgain`): it is among the thread's pieces asked again. */
  again: boolean;
  /** Where the last read that took bytes of it ended. */
  lastEnd: number;
}

/** The kept bytes of the user's files of a run, in its buffer (`makeStore`), as one thread of the run sees them (above). */
export class KeptStore {
  private readonly ints: Int32Array;
  private readonly floats: Float64Array;
  /** The store's clock of uses (the first Float64 word, as a BigInt64 word). */
  private readonly clock: BigInt64Array;
  /** The bytes of the own pieces of every thread (the Float64 word OWN_BYTES, as a BigInt64 word). */
  private readonly ownBytes: BigInt64Array;
  private readonly blocks: Uint8Array;
  /** Whether other threads share the buffer: only then may a thread wait. */
  private readonly shared: boolean;
  /** The run's threads: with one, no piece is shared. */
  private readonly threads: number;
  private readonly piecesAt: number;
  /** The pieces of the table: KEEP_PIECES shared ones, then OWN_SLOTS own ones of each place, then the run's AGAIN_PIECES. */
  private readonly pieceCount: number;
  private readonly nextAt: number;
  private readonly blockCount: number;
  /** The Int32 word of this thread's place. */
  private readonly placeAt: number;
  private readonly place: number;
  /** The first of this thread's own pieces in the table (OWN_SLOTS of them). */
  private readonly ownFirst: number;
  /** The first of the run's own pieces asked again in the table (AGAIN_PIECES of them). */
  private readonly againFirst: number;
  /**
   * The bytes of the run's own pieces asked again that this thread may take part of: AGAIN_BYTES for a thread with a place
   * in the run's store, none for a thread more than the run's.
   */
  private readonly againBound: number;
  /** This thread's own pieces, in the order they were made. */
  private mine: OwnPiece[] = [];
  /** The FORGOT word as this thread last saw it. */
  private forgot: number;
  /** Where this thread's last read of each file that gave its bytes ended (`read`, `asksAgain`). */
  private readonly lastEnds = new Map<number, number>();

  /**
   * Takes a place in the run's store for this thread, the first that no thread of the run holds. A thread more than the
   * run's (all of its places are held: the experiment LOSAT_X_TBNOWNPOOLS starts more threads than the run's, which
   * thread workers left from an earlier run of more threads run) keeps its reads in a store of its own, as the serial
   * instance's one thread keeps them: its own pieces, at most KEEP_BYTES of those used once, as each thread kept them
   * before WW4m (review of R3, nit 5). It has no share of the run's AGAIN_BYTES, which are in the run's store, so what its
   * reads ask again stays among what it read once, and the run keeps no more than AGAIN_BYTES asked again however many
   * threads read (line WPUB-COLTITLE, DECISIONS 80). Another thread's `forget` does not reach them; the file's number
   * names no other file of the run, so they are not read again and go with the thread's store at the run's end. Such a
   * thread needs more threads than the run's to run (in WebAssembly the engine starts none: LOSAT_X_TBNOWNPOOLS runs
   * natively only).
   * @param buffer the run's store (`makeStore`): a SharedArrayBuffer that every thread of the run of the threaded instance
   *   gets with its start, or an ArrayBuffer of the serial instance's run
   */
  constructor(buffer: ArrayBuffer | SharedArrayBuffer) {
    let threads = buffer.byteLength >= 4 * HEAD_INTS ? new Int32Array(buffer, 0, HEAD_INTS)[THREADS]! : 0;
    if (threads < 1 || buffer.byteLength !== storeBytes(threads)) throw new Error('a run\'s store is made by makeStore for its threads');
    let place = placeIn(buffer, threads);
    this.againBound = place < 0 ? 0 : AGAIN_BYTES;
    if (place < 0) {
      buffer = makeStore(1, false);
      threads = 1;
      place = placeIn(buffer, threads);
    }
    const layout = layoutOf(threads);
    this.ints = new Int32Array(buffer, 0, layout.ints);
    this.floats = new Float64Array(buffer, layout.floatsAt, layout.floats);
    this.clock = new BigInt64Array(buffer, layout.floatsAt + 8 * CLOCK, 1);
    this.ownBytes = new BigInt64Array(buffer, layout.floatsAt + 8 * OWN_BYTES, 1);
    this.blocks = new Uint8Array(buffer, layout.blocksAt, layout.blocks * BLOCK_BYTES);
    this.shared = typeof SharedArrayBuffer === 'function' && buffer instanceof SharedArrayBuffer;
    this.threads = threads;
    this.piecesAt = layout.piecesAt;
    this.pieceCount = layout.pieces;
    this.nextAt = layout.nextAt;
    this.blockCount = layout.blocks;
    this.place = place;
    this.placeAt = HEAD_INTS + place * PLACE_INTS;
    this.ownFirst = KEEP_PIECES + place * OWN_SLOTS;
    this.againFirst = KEEP_PIECES + threads * OWN_SLOTS;
    this.forgot = Atomics.load(this.ints, FORGOT);
  }

  /**
   * The bytes that the run's threads are charged for: their own pieces' bytes (used once or asked again) and the shared
   * pieces' blocks, those being filled too.
   */
  get keptBytes(): number {
    let total = 0;
    for (let t = 0; t < this.threads; t++) {
      const at = HEAD_INTS + t * PLACE_INTS;
      total += Atomics.load(this.ints, at + CHARGED) + Atomics.load(this.ints, at + AGAIN_CHARGED);
    }
    return total;
  }

  /**
   * The bytes that this thread is charged for among the pieces used once (at most KEEP_BYTES): its own pieces that no read
   * asked again and the blocks of the shared pieces that it read.
   */
  get chargedBytes(): number {
    return Atomics.load(this.ints, this.placeAt + CHARGED);
  }

  /** The bytes of this thread's own pieces that its reads asked again (at most the run's AGAIN_BYTES, of every thread). */
  get againBytes(): number {
    return Atomics.load(this.ints, this.placeAt + AGAIN_CHARGED);
  }

  /**
   * The run's memory for kept bytes: its own pieces' bytes and the blocks that it ever wrote (at most its threads times
   * KEEP_BYTES, and AGAIN_BYTES for the run).
   */
  get memoryBytes(): number {
    return Number(Atomics.load(this.ownBytes, 0)) + Atomics.load(this.ints, HIGH) * BLOCK_BYTES;
  }

  /** The bytes of the blocks of the run's shared pieces (at most KEEP_BYTES), whichever thread read them. */
  get sharedBytes(): number {
    return Atomics.load(this.ints, SHARED_BYTES);
  }

  /** The threads that wait for bytes that another thread is reading. */
  get waiting(): number {
    return Atomics.load(this.ints, WAITING);
  }

  /**
   * Gives back this thread's place (its thread returned): its own pieces go, the shared pieces that it read stay for the
   * run's other threads, charged to the place. The store is not read through this object again.
   */
  leave(): void {
    this.lock();
    try {
      this.release();
      for (const own of this.mine) this.drop(own.piece);
      this.mine = [];
    } finally {
      this.unlock();
    }
    Atomics.store(this.ints, this.placeAt + TAKEN, 0);
  }

  /** Lets go of the pieces of the file `file` (a file that the run removed), those of every thread. */
  forget(file: number): void {
    const woken: number[] = [];
    this.lock();
    try {
      let others = false;
      for (let piece = 0; piece < this.pieceCount; piece++) {
        const i = this.piecesAt + piece * PIECE_INTS;
        if (this.ints[i + STATE] === EMPTY || this.ints[i + FILE] !== file) continue;
        const owner = this.ints[i + OWNER];
        this.drop(piece);
        if (piece < KEEP_PIECES) woken.push(piece);
        else if (owner !== this.place) others = true;
      }
      this.mine = this.mine.filter((own) => own.file !== file);
      this.lastEnds.delete(file);
      if (others) this.ints[FORGOT] = this.ints[FORGOT]! + 1;
    } finally {
      this.unlock();
    }
    for (const piece of woken) this.wake(piece);
  }

  /**
   * Puts the bytes `start` to `end` (within `size`) of the file `file` with `put`, each byte once: those that the
   * pieces keep straight from them (a shared piece's under the lock), the others from the bytes of the read of the
   * Blob; no other copy is made but that of a shared piece's bytes into its blocks. Bytes that a read of the run took
   * from the file are taken from the pieces that keep them, the thread's own pieces and the shared ones, also when they
   * lie in several. Where they are not all kept, the rest is read with `read`, and as an OS reads ahead: a read that
   * goes on from kept bytes (its first bytes are kept, also in another thread's own piece, or it begins where kept
   * bytes end, whichever thread read them) or begins at the file's start goes on in order, and takes, beyond its own
   * bytes, twice what the read of the piece it goes on from took (FIRST_AHEAD_BYTES after a piece of no more than its
   * own bytes, at most AHEAD_BYTES). Each place of a file thus has its read-ahead, however its reads alternate with the
   * file's other places, and the blocks that a run's threads take in turn are read as one stream. A read elsewhere whose
   * bytes lie in one block of the file (BLOCK_BYTES, cut at the file's end) takes the whole block, which costs no more to
   * read than its own bytes, so that the reads here and there of a run that reads at random (a search's fetch of the
   * sequences that it found, blast_formatter's of a -db archive's subjects in the order of their scores) find the bytes
   * around them kept; a read that goes on from there reads ahead from FIRST_AHEAD_BYTES. A read elsewhere whose bytes lie
   * in more blocks reads its own bytes: each byte more costs its read there, and its edge blocks would be read twice where
   * other threads read the bytes beside it at the same time (a search's threads' chunks of a database's sequences). What
   * a read took is kept (unless it is more than KEEP_BYTES): as a shared piece where it read ahead and the run has other
   * threads, else as the thread's own; the pieces used longest ago go. A thread's own piece of which a read asks again
   * for bytes (`asksAgain`: the read does not go on from where the last read that took bytes of the piece ended, and the
   * thread's previous read of the file ended in another piece) goes among the run's pieces asked again (at most
   * AGAIN_BYTES for the run, which its threads share, each thread's used last; `askAgain`), which the pieces used once (at
   * most KEEP_BYTES) never make go: a file read in order asks nothing
   * again and keeps what it kept before, and the places that a run reads again stay however much it reads once meanwhile.
   */
  read(file: number, size: number, start: number, end: number, read: PieceRead, put: PiecePut): void {
    if (end <= start) return;
    this.readFrom(file, size, start, end, read, put, this.lastEnds.get(file) ?? -1);
    // The read gave its bytes (a read that fails is no read of the file): the thread's next read of it compares with it.
    this.lastEnds.set(file, end);
  }

  /** `read`, where the thread's previous read of the file that gave its bytes ended at `previous` (-1: none). */
  private readFrom(file: number, size: number, start: number, end: number, read: PieceRead, put: PiecePut, previous: number): void {
    let at = start;
    // How many bytes the read of the piece that this read goes on from took ahead: the last piece that holds some of its
    // bytes, or one that ends where it begins.
    let fromAhead: number | undefined;
    for (;;) {
      let waitOn = -1;
      let waitSeq = 0;
      let reserved = -1;
      let reservedSeq = 0;
      let from = at;
      let stop = 0;
      let ahead = 0;
      let keep = false;
      // The thread's own pieces are its own arrays, which no other thread changes: the bytes that they keep are taken
      // without the lock (review of R3, nit 3) while the piece is still in the table (no other thread let go of it) and no
      // shared piece made before it held its bytes (a read takes them from the piece made first). Their use takes its own
      // stamp, which only the thread's own pieces keep.
      let ownUse = 0;
      while (at < end) {
        const own = this.ownAt(file, at);
        if (own === undefined || own.shadowed || Atomics.load(this.ints, this.piecesAt + own.piece * PIECE_INTS + SEQ) !== own.seq) break;
        // A piece asked again first changes its charges, under the lock.
        if (this.asksAgain(own, at, end, previous)) break;
        if (ownUse === 0) ownUse = this.stamp();
        own.used = ownUse;
        fromAhead = own.ahead;
        const until = Math.min(end, own.start + own.bytes.length);
        put(own.bytes.subarray(at - own.start, until - own.start), at - start);
        own.lastEnd = until;
        at = until;
      }
      if (at >= end) return;
      this.lock();
      try {
        // The uses under the lock take a stamp taken under it: a stamp taken before the thread's own bytes (without the
        // lock) would mark a shared piece that it uses after another thread's uses as used before them (second review of
        // R3b, nit B).
        const use = this.stamp();
        this.release();
        while (at < end) {
          const own = this.ownAt(file, at);
          const piece = this.threads > 1 ? this.sharedAt(file, at) : -1;
          const i = this.piecesAt + piece * PIECE_INTS;
          const f = HEAD_FLOATS + piece * PIECE_FLOATS;
          const sharedReady = piece >= 0 && this.ints[i + STATE] === READY;
          if (own !== undefined && (!sharedReady || own.born < this.floats[f + PIECE_BORN]!)) {
            if (this.asksAgain(own, at, end, previous)) this.askAgain(own);
            own.used = use;
            fromAhead = own.ahead;
            const until = Math.min(end, own.start + own.bytes.length);
            put(own.bytes.subarray(at - own.start, until - own.start), at - start);
            own.lastEnd = until;
            at = until;
            continue;
          }
          if (piece < 0) break;
          if (!sharedReady) {
            waitOn = piece;
            waitSeq = Atomics.load(this.ints, i + SEQ);
            break;
          }
          this.floats[f + USED] = use;
          fromAhead = this.ints[i + AHEAD]!;
          const until = Math.min(end, this.floats[f + START]! + this.floats[f + LENGTH]!);
          this.copyOut(piece, at, until, put, at - start);
          at = until;
        }
        if (waitOn < 0 && at < end) {
          if (fromAhead === undefined) {
            const origin = this.origin(file, at);
            if (origin >= 0) fromAhead = this.ints[this.piecesAt + origin * PIECE_INTS + AHEAD]!;
          }
          ahead = fromAhead !== undefined || at === 0 ? Math.min(AHEAD_BYTES, Math.max(FIRST_AHEAD_BYTES, 2 * (fromAhead ?? 0))) : 0;
          // A read elsewhere whose bytes lie in one block takes the whole block (no read-ahead: a read that goes on from it
          // reads ahead from FIRST_AHEAD_BYTES); one whose bytes lie in more blocks reads its own bytes, as each added byte
          // costs its read there.
          const block = at - (at % BLOCK_BYTES);
          const inBlock = ahead === 0 && end <= block + BLOCK_BYTES;
          from = inBlock ? block : at;
          stop = Math.min(size, ahead > 0 ? Math.max(end, at + ahead) : inBlock ? block + BLOCK_BYTES : end);
          // A read ahead is for the run's other threads too (at most AHEAD_BYTES), where the run's shared pieces have room
          // for it (not where they are all being filled).
          if (ahead > 0 && stop > end && this.threads > 1) {
            reserved = this.reserve(file, at, stop - at, ahead, use);
            if (reserved >= 0) reservedSeq = Atomics.load(this.ints, this.piecesAt + reserved * PIECE_INTS + SEQ);
          }
          // Else the thread's own, with its read-ahead or its blocks; a piece of more than KEEP_BYTES is not kept, and
          // reads as it did before WW4m.
          keep = reserved < 0 && stop - from <= KEEP_BYTES;
        }
      } finally {
        this.unlock();
      }
      if (waitOn >= 0) {
        this.wait(waitOn, waitSeq);
        continue;
      }
      if (at >= end) return;
      let data: Uint8Array | undefined;
      try {
        const got = read(from, stop);
        if (got.length !== stop - from) throw new Error(`a read of ${stop - from} bytes of a file gave ${got.length}`);
        data = got;
      } finally {
        // However the read ended: the bytes go into the piece, or the piece is freed, and its waiters look again.
        if (reserved >= 0) this.settle(reserved, reservedSeq, data);
      }
      if (keep) this.keep(file, from, data, ahead, end);
      put(data.subarray(at - from, end - from), at - start);
      return;
    }
  }

  /**
   * Whether the read from `at` to `end` of the file, taking bytes of the thread's own piece `own` from `at`, asks again for
   * bytes of it that a read took before, a piece not asked again yet: it does not go on from where the last read that took
   * bytes of the piece ended (it begins before that end, less one byte, or takes no byte past it), and the thread's
   * previous read of the file, which ended at `previous`, ended in another piece. A read in order, also one that begins at
   * the NUL before a block of protein letters, goes on; the reads of one fetch of a subject (its last byte, its sequence,
   * its last byte again) begin in the piece where the one before ended, as Linux counts a page's use once for the reads
   * that begin in the page where the previous read of the file ended (mm/filemap.c `filemap_read`, `pos_same_folio`).
   */
  private asksAgain(own: OwnPiece, at: number, end: number, previous: number): boolean {
    if (own.again || (at >= own.lastEnd - 1 && end > own.lastEnd)) return false;
    return !(own.start < previous && previous <= own.start + own.bytes.length);
  }

  /** Puts the bytes `data` of a read into its shared piece (or frees the piece of a read that failed), and wakes its waiters. */
  private settle(piece: number, seq: number, data: Uint8Array | undefined): void {
    const i = this.piecesAt + piece * PIECE_INTS;
    this.lock();
    try {
      // The run forgot the file meanwhile (`forget`): the piece is no longer this read's.
      if (Atomics.load(this.ints, i + SEQ) !== seq) return;
      if (data === undefined) this.drop(piece);
      else {
        this.copyIn(piece, data);
        this.ints[i + STATE] = READY;
        Atomics.add(this.ints, i + SEQ, 1);
      }
    } finally {
      this.unlock();
    }
    this.wake(piece);
  }

  /**
   * Keeps the bytes `bytes` of the file from `start` that this thread's read took as its own piece, used now: a stamp of
   * the read's pass before its read of the Blob would mark it used before the uses of the thread's shared pieces by other
   * threads meanwhile (second review of R3b, nit B), which a thread's own store before WW4m never saw. `end`: where the
   * bytes that the read asked for end.
   */
  private keep(file: number, start: number, bytes: Uint8Array, ahead: number, end: number): void {
    this.lock();
    try {
      const use = this.stamp();
      this.release();
      if (!this.makeRoom(bytes.length, bytes.length)) return;
      let piece = this.ownFirst;
      while (this.ints[this.piecesAt + piece * PIECE_INTS + STATE] !== EMPTY) {
        if (++piece === this.ownFirst + OWN_SLOTS) throw new Error("the kept store has no free piece among a thread's own");
      }
      const i = this.piecesAt + piece * PIECE_INTS;
      const shadowed = this.threads > 1 && this.sharedOver(file, start, start + bytes.length);
      const born = this.made(piece, file, start, bytes.length, ahead, use, READY);
      this.mine.push({ piece, seq: this.ints[i + SEQ]!, file, start, bytes, ahead, born, shadowed, used: use, again: false, lastEnd: end });
    } finally {
      this.unlock();
    }
  }

  /**
   * Under the lock: the thread's own piece `own`, of which a read asks again for bytes, goes among the run's pieces asked
   * again: it moves to one of the run's AGAIN_PIECES in the table and its charge moves there from those used once. Where
   * the run's pieces asked again would pass AGAIN_BYTES or AGAIN_PIECES, this thread's own pieces asked again used longest
   * ago go until it fits; where all of them could not make room (the run's other threads hold the rest of the bound), none
   * goes and the piece stays among those used once, as it was: no thread lets go of another's piece for it, nor waits for
   * room (line WPUB-COLTITLE, DECISIONS 80). A thread more than the run's has no share (`againBound`).
   */
  private askAgain(own: OwnPiece): void {
    const length = own.bytes.length;
    const fits = (bytes: number, pieces: number) => bytes + length <= this.againBound && pieces < AGAIN_PIECES;
    if (!fits(this.ints[AGAIN_ALL]! - this.ints[this.placeAt + AGAIN_CHARGED]!, this.ints[AGAIN_N]! - this.ints[this.placeAt + AGAIN_COUNT]!)) return;
    while (!fits(this.ints[AGAIN_ALL]!, this.ints[AGAIN_N]!)) {
      let oldest = -1;
      for (let k = 0; k < this.mine.length; k++) {
        const piece = this.mine[k]!;
        if (!piece.again) continue;
        if (oldest < 0 || piece.used < this.mine[oldest]!.used || (piece.used === this.mine[oldest]!.used && piece.born < this.mine[oldest]!.born)) oldest = k;
      }
      if (oldest < 0) throw new Error("the kept store counts more of a thread's pieces asked again than the thread has");
      this.drop(this.mine[oldest]!.piece);
      this.mine.splice(oldest, 1);
    }
    let piece = this.againFirst;
    while (this.ints[this.piecesAt + piece * PIECE_INTS + STATE] !== EMPTY) {
      if (++piece === this.againFirst + AGAIN_PIECES) throw new Error('the kept store has no free piece among the run\'s pieces asked again');
    }
    // The piece moves: its words and its start, length, last use and birth go to the new place, the old one is empty.
    const from = this.piecesAt + own.piece * PIECE_INTS;
    const to = this.piecesAt + piece * PIECE_INTS;
    for (const word of [STATE, FILE, AHEAD, OWNER]) this.ints[to + word] = this.ints[from + word]!;
    this.ints[to + FIRST_BLOCK] = 0;
    this.ints[to + AGAIN] = 1;
    const floatsFrom = HEAD_FLOATS + own.piece * PIECE_FLOATS;
    this.floats.copyWithin(HEAD_FLOATS + piece * PIECE_FLOATS, floatsFrom, floatsFrom + PIECE_FLOATS);
    this.ints[from + STATE] = EMPTY;
    Atomics.add(this.ints, from + SEQ, 1);
    Atomics.add(this.ints, to + SEQ, 1);
    own.piece = piece;
    own.seq = this.ints[to + SEQ]!;
    own.again = true;
    this.ints[this.placeAt + CHARGED] = this.ints[this.placeAt + CHARGED]! - length;
    this.ints[this.placeAt + PIECES] = this.ints[this.placeAt + PIECES]! - 1;
    this.ints[this.placeAt + AGAIN_CHARGED] = this.ints[this.placeAt + AGAIN_CHARGED]! + length;
    this.ints[this.placeAt + AGAIN_COUNT] = this.ints[this.placeAt + AGAIN_COUNT]! + 1;
    this.ints[AGAIN_ALL] = this.ints[AGAIN_ALL]! + length;
    this.ints[AGAIN_N] = this.ints[AGAIN_N]! + 1;
  }

  /**
   * Under the lock: a shared piece for `length` (at most AHEAD_BYTES) bytes of the file from `start`, being filled, with its
   * blocks, charged to this thread; -1 where the run's shared pieces have no room (they are all being filled), before
   * anything goes. This thread's pieces used longest ago go to make room within its charge, then the shared pieces used
   * longest ago, whichever thread read them, within the run's KEEP_BYTES and KEEP_PIECES of shared pieces.
   */
  private reserve(file: number, start: number, length: number, ahead: number, use: number): number {
    const need = Math.ceil(length / BLOCK_BYTES);
    const charge = need * BLOCK_BYTES;
    // Nothing goes for a piece that then finds no room.
    if (!this.sharedRoom(charge) || !this.makeRoom(charge, 0)) return -1;
    while (this.ints[SHARED_BYTES]! + charge > KEEP_BYTES || this.ints[SHARED_PIECES]! >= KEEP_PIECES) {
      const oldest = this.oldest(0, KEEP_PIECES, -1);
      if (oldest < 0) throw new Error('the kept store has fewer ready shared pieces than its room for them counted');
      this.drop(oldest);
    }
    let piece = 0;
    while (this.ints[this.piecesAt + piece * PIECE_INTS + STATE] !== EMPTY) piece++;
    if (this.ints[FREE_BLOCKS]! + this.blockCount - this.ints[HIGH]! < need) throw new Error('the kept store has fewer free blocks than its shared pieces leave');
    let first = 0;
    let last = -1;
    for (let k = 0; k < need; k++) {
      let block: number;
      const free = this.ints[FREE]!;
      if (free !== 0) {
        block = free - 1;
        this.ints[FREE] = this.ints[this.nextAt + block]!;
        this.ints[FREE_BLOCKS] = this.ints[FREE_BLOCKS]! - 1;
      } else {
        block = this.ints[HIGH]!;
        this.ints[HIGH] = block + 1;
      }
      this.ints[this.nextAt + block] = 0;
      if (last < 0) first = block + 1;
      else this.ints[this.nextAt + last] = block + 1;
      last = block;
    }
    this.ints[this.piecesAt + piece * PIECE_INTS + FIRST_BLOCK] = first;
    this.ints[SHARED_BYTES] = this.ints[SHARED_BYTES]! + charge;
    this.ints[SHARED_PIECES] = this.ints[SHARED_PIECES]! + 1;
    this.made(piece, file, start, length, ahead, use, FILLING);
    return piece;
  }

  /**
   * Under the lock: whether the run's shared pieces have room for `charge` more bytes and a piece more once the ready ones
   * go (those being filled stay).
   */
  private sharedRoom(charge: number): boolean {
    if (this.ints[SHARED_BYTES]! + charge <= KEEP_BYTES && this.ints[SHARED_PIECES]! < KEEP_PIECES) return true;
    let bytes = charge;
    let pieces = 1;
    for (let piece = 0; piece < KEEP_PIECES; piece++) {
      if (this.ints[this.piecesAt + piece * PIECE_INTS + STATE] !== FILLING) continue;
      bytes += this.chargeOf(piece);
      pieces++;
    }
    return bytes <= KEEP_BYTES && pieces <= KEEP_PIECES;
  }

  /**
   * Under the lock: writes the piece (its blocks taken), charged to this thread (a shared piece its blocks' bytes, an own
   * piece its bytes), and returns when it was made.
   */
  private made(piece: number, file: number, start: number, length: number, ahead: number, use: number, state: number): number {
    const i = this.piecesAt + piece * PIECE_INTS;
    const f = HEAD_FLOATS + piece * PIECE_FLOATS;
    this.ints[i + STATE] = state;
    this.ints[i + FILE] = file;
    this.ints[i + AHEAD] = ahead;
    this.ints[i + OWNER] = this.place;
    this.ints[i + AGAIN] = 0;
    const born = this.floats[BORN]! + 1;
    this.floats[BORN] = born;
    this.floats[f + START] = start;
    this.floats[f + LENGTH] = length;
    this.floats[f + USED] = use;
    this.floats[f + PIECE_BORN] = born;
    this.ints[this.placeAt + CHARGED] = this.ints[this.placeAt + CHARGED]! + this.chargeOf(piece);
    this.ints[this.placeAt + PIECES] = this.ints[this.placeAt + PIECES]! + 1;
    if (piece >= KEEP_PIECES) Atomics.add(this.ownBytes, 0, BigInt(length));
    Atomics.add(this.ints, i + SEQ, 1);
    return born;
  }

  /**
   * Under the lock: lets this thread's pieces used once longest ago go (its own that no read asked again and the ready
   * shared ones that it read), until `charge` more bytes and a piece more fit in its KEEP_BYTES and KEEP_PIECES, and `own`
   * more bytes of own pieces fit in the run's memory: the bytes of the run's own pieces used once and the blocks that it
   * ever wrote (HIGH), at most its threads times KEEP_BYTES (those asked again have AGAIN_BYTES for the run besides). A
   * shared piece that goes leaves its blocks written, so only the thread's own pieces make room there.
   * False, with nothing gone, where they cannot (the run's other threads keep the rest of its memory). A shared piece
   * (`own` 0) never crosses the run's memory: it takes a block never written only where no written block is free, and
   * the run's memory is then its threads' charges, each at most KEEP_BYTES.
   */
  private makeRoom(charge: number, own: number): boolean {
    const memory = this.threads * KEEP_BYTES - this.ints[HIGH]! * BLOCK_BYTES;
    const onceBytes = () => Number(this.ownBytes[0]!) - this.ints[AGAIN_ALL]!;
    if (own > 0 && onceBytes() + own > memory) {
      let mine = 0;
      for (let k = 0; k < this.mine.length; k++) if (!this.mine[k]!.again) mine += this.mine[k]!.bytes.length;
      if (onceBytes() - mine + own > memory) return false;
    }
    for (;;) {
      const over = this.ints[this.placeAt + CHARGED]! + charge > KEEP_BYTES || this.ints[this.placeAt + PIECES]! >= KEEP_PIECES;
      if (!over && onceBytes() + own <= memory) return true;
      let oldest = -1;
      let oldestUsed = Infinity;
      let oldestBorn = Infinity;
      for (let k = 0; k < this.mine.length; k++) {
        const piece = this.mine[k]!;
        if (piece.again || piece.used > oldestUsed || (piece.used === oldestUsed && piece.born >= oldestBorn)) continue;
        oldest = k;
        oldestUsed = piece.used;
        oldestBorn = piece.born;
      }
      const shared = over && this.threads > 1 ? this.oldest(0, KEEP_PIECES, this.place) : -1;
      if (shared >= 0) {
        const f = HEAD_FLOATS + shared * PIECE_FLOATS;
        const used = this.floats[f + USED]!;
        if (used < oldestUsed || (used === oldestUsed && this.floats[f + PIECE_BORN]! < oldestBorn)) {
          this.drop(shared);
          continue;
        }
      }
      if (oldest < 0) return false;
      this.drop(this.mine[oldest]!.piece);
      this.mine.splice(oldest, 1);
    }
  }

  /**
   * Under the lock: the ready piece of `from` to `until` used longest ago (of those used together, the one made first), of
   * the thread at `owner` (any thread: -1), or -1.
   */
  private oldest(from: number, until: number, owner: number): number {
    let oldest = -1;
    let oldestUsed = Infinity;
    let oldestBorn = Infinity;
    for (let piece = from; piece < until; piece++) {
      const i = this.piecesAt + piece * PIECE_INTS;
      if (this.ints[i + STATE] !== READY || (owner >= 0 && this.ints[i + OWNER] !== owner)) continue;
      const f = HEAD_FLOATS + piece * PIECE_FLOATS;
      const used = this.floats[f + USED]!;
      const born = this.floats[f + PIECE_BORN]!;
      if (used > oldestUsed || (used === oldestUsed && born >= oldestBorn)) continue;
      oldest = piece;
      oldestUsed = used;
      oldestBorn = born;
    }
    return oldest;
  }

  /** This thread's own piece of the file that holds its byte `at` (the one made first), if any: its own list, no lock. */
  private ownAt(file: number, at: number): OwnPiece | undefined {
    for (const own of this.mine) if (own.file === file && own.start <= at && at < own.start + own.bytes.length) return own;
    return undefined;
  }

  /** Under the lock: whether a shared piece of the file, ready or being filled, holds some of its bytes `from` to `until`. */
  private sharedOver(file: number, from: number, until: number): boolean {
    for (let piece = 0; piece < KEEP_PIECES; piece++) {
      const i = this.piecesAt + piece * PIECE_INTS;
      if (this.ints[i + STATE] === EMPTY || this.ints[i + FILE] !== file) continue;
      const f = HEAD_FLOATS + piece * PIECE_FLOATS;
      const pieceStart = this.floats[f + START]!;
      if (pieceStart < until && from < pieceStart + this.floats[f + LENGTH]!) return true;
    }
    return false;
  }

  /** Under the lock: the shared piece of the file that holds its byte `at` (a ready one first, the one made first), or -1. */
  private sharedAt(file: number, at: number): number {
    let ready = -1;
    let readyBorn = Infinity;
    let filling = -1;
    let fillingBorn = Infinity;
    for (let piece = 0; piece < KEEP_PIECES; piece++) {
      const i = this.piecesAt + piece * PIECE_INTS;
      const state = this.ints[i + STATE];
      if (state === EMPTY || this.ints[i + FILE] !== file) continue;
      const f = HEAD_FLOATS + piece * PIECE_FLOATS;
      const pieceStart = this.floats[f + START]!;
      if (at < pieceStart || at >= pieceStart + this.floats[f + LENGTH]!) continue;
      const born = this.floats[f + PIECE_BORN]!;
      if (state === READY && born < readyBorn) {
        ready = piece;
        readyBorn = born;
      } else if (state === FILLING && born < fillingBorn) {
        filling = piece;
        fillingBorn = born;
      }
    }
    return ready >= 0 ? ready : filling;
  }

  /**
   * Under the lock: the piece that a read of the file from `at`, of which no kept byte is this thread's to take, goes on
   * from (the one made first), or -1: another thread's own piece that holds the byte `at`, else any piece that ends there.
   */
  private origin(file: number, at: number): number {
    let holds = -1;
    let holdsBorn = Infinity;
    let ends = -1;
    let endsBorn = Infinity;
    for (let piece = this.threads > 1 ? 0 : KEEP_PIECES; piece < this.pieceCount; piece++) {
      const i = this.piecesAt + piece * PIECE_INTS;
      if (this.ints[i + STATE] === EMPTY || this.ints[i + FILE] !== file) continue;
      const f = HEAD_FLOATS + piece * PIECE_FLOATS;
      const pieceStart = this.floats[f + START]!;
      const pieceEnd = pieceStart + this.floats[f + LENGTH]!;
      const born = this.floats[f + PIECE_BORN]!;
      // This thread's pieces and the shared ones that hold `at` are taken or waited for before: one that holds it here is
      // another thread's own.
      if (pieceStart <= at && at < pieceEnd && born < holdsBorn) {
        holds = piece;
        holdsBorn = born;
      } else if (pieceEnd === at && born < endsBorn) {
        ends = piece;
        endsBorn = born;
      }
    }
    return holds >= 0 ? holds : ends;
  }

  /** Under the lock: what the piece is charged: a shared piece its whole blocks, an own piece its bytes. */
  private chargeOf(piece: number): number {
    const length = this.floats[HEAD_FLOATS + piece * PIECE_FLOATS + LENGTH]!;
    return piece < KEEP_PIECES ? Math.ceil(length / BLOCK_BYTES) * BLOCK_BYTES : length;
  }

  /**
   * Under the lock: the piece is empty, and its thread's charge falls; a shared piece's blocks go back to the free chain,
   * in their order (the next piece takes them so, and its copies take spans of several blocks). An own piece's array goes
   * with its thread's list (`mine`, `release`).
   */
  private drop(piece: number): void {
    const i = this.piecesAt + piece * PIECE_INTS;
    const charge = this.chargeOf(piece);
    const first = this.ints[i + FIRST_BLOCK]!;
    if (first !== 0) {
      let last = first - 1;
      let count = 1;
      while (this.ints[this.nextAt + last] !== 0) {
        last = this.ints[this.nextAt + last]! - 1;
        count++;
      }
      this.ints[this.nextAt + last] = this.ints[FREE]!;
      this.ints[FREE] = first;
      this.ints[FREE_BLOCKS] = this.ints[FREE_BLOCKS]! + count;
    }
    const again = this.ints[i + AGAIN] === 1;
    if (piece < KEEP_PIECES) {
      this.ints[SHARED_BYTES] = this.ints[SHARED_BYTES]! - charge;
      this.ints[SHARED_PIECES] = this.ints[SHARED_PIECES]! - 1;
    } else {
      Atomics.sub(this.ownBytes, 0, BigInt(charge));
      if (again) {
        this.ints[AGAIN_ALL] = this.ints[AGAIN_ALL]! - charge;
        this.ints[AGAIN_N] = this.ints[AGAIN_N]! - 1;
      }
    }
    const owner = HEAD_INTS + this.ints[i + OWNER]! * PLACE_INTS;
    this.ints[owner + (again ? AGAIN_CHARGED : CHARGED)] = this.ints[owner + (again ? AGAIN_CHARGED : CHARGED)]! - charge;
    this.ints[owner + (again ? AGAIN_COUNT : PIECES)] = this.ints[owner + (again ? AGAIN_COUNT : PIECES)]! - 1;
    this.ints[i + AGAIN] = 0;
    this.ints[i + STATE] = EMPTY;
    this.ints[i + FIRST_BLOCK] = 0;
    Atomics.add(this.ints, i + SEQ, 1);
  }

  /** Under the lock: lets go of the arrays of this thread's own pieces that another thread let go of (`forget`). */
  private release(): void {
    const forgot = this.ints[FORGOT]!;
    if (forgot === this.forgot) return;
    this.forgot = forgot;
    this.mine = this.mine.filter((own) => this.ints[this.piecesAt + own.piece * PIECE_INTS + SEQ] === own.seq);
  }

  /** Under the lock: puts the piece's bytes of the file from `from` to `until`, the read's from its byte `at`, with `put`. */
  private copyOut(piece: number, from: number, until: number, put: PiecePut, at: number): void {
    this.copy(piece, from - this.floats[HEAD_FLOATS + piece * PIECE_FLOATS + START]!, until - from, (blockAt, n, done) => put(this.blocks.subarray(blockAt, blockAt + n), at + done));
  }

  /** Under the lock: copies the bytes of the piece's read into its blocks. */
  private copyIn(piece: number, data: Uint8Array): void {
    this.copy(piece, 0, data.length, (blockAt, n, done) => this.blocks.set(data.subarray(done, done + n), blockAt));
  }

  /**
   * Under the lock: the `length` bytes of the shared piece from its byte `offset` in its blocks, as spans of blocks that
   * follow one another: `span(where in the blocks, bytes, bytes before it)`.
   */
  private copy(piece: number, offset: number, length: number, span: (blockAt: number, bytes: number, done: number) => void): void {
    let block = this.ints[this.piecesAt + piece * PIECE_INTS + FIRST_BLOCK]! - 1;
    for (let skip = Math.floor(offset / BLOCK_BYTES); skip > 0; skip--) block = this.ints[this.nextAt + block]! - 1;
    let inBlock = offset % BLOCK_BYTES;
    let done = 0;
    while (done < length) {
      // The blocks that follow `block` in the buffer as in the piece are one span.
      let last = block;
      while ((last - block + 1) * BLOCK_BYTES - inBlock < length - done && this.ints[this.nextAt + last] === last + 2) last++;
      const n = Math.min(length - done, (last - block + 1) * BLOCK_BYTES - inBlock);
      span(block * BLOCK_BYTES + inBlock, n, done);
      done += n;
      inBlock = 0;
      block = this.ints[this.nextAt + last]! - 1;
    }
  }

  /**
   * Waits until the piece's word is no longer `seq` (its bytes are in, or its read failed), or for WAIT_SLICE_MS: the
   * read then looks again, and waits again while the piece is still being filled.
   */
  private wait(piece: number, seq: number): void {
    if (!this.shared) throw new Error('a read waits for bytes that another thread reads: this store is no other thread\'s');
    Atomics.add(this.ints, WAITING, 1);
    try {
      Atomics.wait(this.ints, this.piecesAt + piece * PIECE_INTS + SEQ, seq, WAIT_SLICE_MS);
    } finally {
      Atomics.sub(this.ints, WAITING, 1);
    }
  }

  /** Wakes the threads that wait on the piece's word. */
  private wake(piece: number): void {
    if (this.shared) Atomics.notify(this.ints, this.piecesAt + piece * PIECE_INTS + SEQ);
  }

  /** The next stamp of the run's clock of uses: later than every stamp taken before by any thread of the run. */
  private stamp(): number {
    return Number(Atomics.add(this.clock, 0, 1n)) + 1;
  }

  /**
   * Takes the lock, waiting while another thread holds it (a futex lock: 2 when a thread may wait for it), in slices of
   * WAIT_SLICE_MS after each of which it tries again.
   */
  private lock(): void {
    let held = Atomics.compareExchange(this.ints, LOCK, 0, 1);
    if (held === 0) return;
    if (!this.shared) throw new Error('a store that no other thread shares is locked by its own thread');
    for (;;) {
      if (held === 2 || Atomics.compareExchange(this.ints, LOCK, 1, 2) !== 0) Atomics.wait(this.ints, LOCK, 2, WAIT_SLICE_MS);
      held = Atomics.compareExchange(this.ints, LOCK, 0, 2);
      if (held === 0) return;
    }
  }

  private unlock(): void {
    if (Atomics.sub(this.ints, LOCK, 1) === 1) return;
    Atomics.store(this.ints, LOCK, 0);
    Atomics.notify(this.ints, LOCK, 1);
  }
}
