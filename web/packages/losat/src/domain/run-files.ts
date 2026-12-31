// The files of NCBI's application start and end that are not inputs or outputs of a search (line RG
// item E1w-3b; docs/web/abi_v2.md §4, §5): the registry file of `-conffile`, which a host gives the
// engine (`file_begin` kind 2), the search strategy file of `-import_search_strategy` (kind 3), and the files that a run makes besides its outputs (stream 8: the file
// of `-logfile NAME` and, line RG item F1w, the search strategy file of `-export_search_strategy NAME`),
// which the engine sends after the run as a ZIP archive of stored entries.

/**
 * The registry file of `-conffile`: the file, under the name that the argv gives (the engine's
 * *start*). A Blob crosses to a worker without a copy of its bytes; the engine reads it in chunks.
 */
export interface RegistryFile {
  readonly name: string;
  readonly file: Blob;
}

/**
 * The search strategy file of `-import_search_strategy` (`file_begin` kind 3): the file, under the name that the argv
 * gives. The engine's import reads it in each `validate`, `register_inputs`, `strategy` and `run` of the argv, as the command
 * line does.
 */
export interface StrategyFile {
  readonly name: string;
  readonly file: Blob;
}

/**
 * A file of the run's working directory (docs/web/abi_v2.md §3): a file that the argv names, as the user gave
 * it, under its path in that directory (`/` between the names of its folders; the argv names it so, as on the
 * command line run from that directory): the files of a BLAST database of `-db` (`nt.nal`, `nt.00.nin`, ...,
 * `taxdb.btd`), and the lists of its filters (`-seqidlist ids.txt`). The engine opens it by that name and reads it
 * in place: a Blob crosses to a worker without a copy of its bytes (line WQA D12a, 2026-11-20).
 */
export interface DirectoryFile {
  readonly name: string;
  readonly file: Blob;
  /**
   * What the page read of `file`, for a file on the user's disk, which can change after that (a browser may then give its bytes
   * as they are now, without a word): the run compares each block that it reads, and a block with other bytes, or one that
   * the browser does not give, ends the run with a RunFileChangedError in place of a result. A block that the page did not read
   * has no mark: the run's first reading of it gives one, for its later readings (`ToolRunResult.marks`). The run reads no byte past
   * `file.size`: a file that only grew, which Firefox gives cut at its size of the choice, passes (a reading of the whole file as
   * a stream finds it). Without it the run takes the bytes that the browser gives.
   */
  readonly blocks?: FileBlocks;
}

/** The marks (`blockMark`) of the blocks of a file, one for each: undefined for a block that was not read. */
export type BlockMarks = readonly (string | undefined)[];

/** The bytes of a file as the marks of its blocks: each of `blockBytes`, the last one of the rest. */
export interface FileBlocks {
  readonly blockBytes: number;
  readonly marks: BlockMarks;
}

/**
 * A file that a run made besides its outputs (stream 8): the file of `-logfile NAME`, of
 * `-export_search_strategy NAME` or of a PSSM option, named as the command line's file of NAME (the
 * engine's *start*: `logs` for `-logfile logs/`, `s.asn` for `-export_search_strategy ./s.asn`).
 */
export interface RunFile {
  readonly name: string;
  /** The bytes as the engine wrote them. */
  readonly bytes: Uint8Array;
  /**
   * The option that named the file (`runFileOption`): absent for the file of `-logfile`, as the
   * runs kept before line RG item F1w have it.
   */
  readonly option?: RunFileOption;
}

/** The options whose files a run makes besides its outputs (stream 8), without the hyphen. */
export type RunFileOption = 'logfile' | 'export_search_strategy' | 'out_pssm' | 'out_ascii_pssm';
const RUN_FILE_OPTIONS: readonly RunFileOption[] = Object.freeze(['logfile', 'export_search_strategy', 'out_pssm', 'out_ascii_pssm']);

/** Whether `value` is an option whose file a run makes. */
export const isRunFileOption = (value: unknown): value is RunFileOption => RUN_FILE_OPTIONS.includes(value as RunFileOption);

/**
 * A file of the engine's archive of a run's files (stream 8, `readStoredZip`), with the option whose file it is
 * as the engine says (the comment of its entry, docs/web/abi_v2.md §5): absent in the archive of a module before
 * line RG item F1w-r2's third round, which labels no entry.
 */
export interface StoredRunFile {
  readonly name: string;
  readonly bytes: Uint8Array;
  readonly label?: RunFileOption;
}

/** The option that named a file of a run (`RunFile.option`; `logfile` where it is absent). */
export function runFileOption(file: RunFile): RunFileOption {
  return file.option ?? 'logfile';
}

function matchesPssmFile(fileName: string, baseName: string | null | undefined, saveEach: boolean): boolean {
  if (baseName == null) return false;
  if (!saveEach) return fileName === baseName;
  return fileName.startsWith(`${baseName}.`) && /^\d+$/.test(fileName.slice(baseName.length + 1));
}

/**
 * The files of a run (stream 8) with the option that named each: the option whose file the engine says it is
 * (`StoredRunFile.label`), which the engine's *start* of the argv must name so (ABI v2 §9: `log_file_name`,
 * `strategy_file`, `out_pssm`, `out_ascii_pssm`, `save_each_pssm`, the command line's file name under which a run
 * gives the file of each option); a file that its option's name in the start does not give is an error of the
 * engine. The names cannot tell the files apart: one host name may be both the `-logfile` name and another option's
 * where the run opens only the other option's file (`-logfile sub/../X -export_search_strategy X` without a folder
 * `sub`: the log's folder as written is missing, and NCBI 2.17.0 makes only the strategy file `X`). The archive of
 * a module before line RG item F1w-r2's third round labels no file: there the names of the start are matched in
 * order (the file of `-logfile`, the strategy file, the PSSM files). The `-logfile` value as written (`log_file`) is
 * not matched: it may be the name of another option's file (`-logfile -` makes no file, and
 * `-export_search_strategy ./-` makes the file `-`). A file that none of them names is an error of the engine.
 */
export function namedRunFiles(
  files: readonly StoredRunFile[],
  start: {
    readonly logFileName?: string | null;
    readonly strategyFile: string | null;
    readonly outPssm?: string | null;
    readonly outAsciiPssm?: string | null;
    readonly saveEachPssm?: boolean;
  },
): RunFile[] {
  const saveEach = start.saveEachPssm === true;
  const names = (option: RunFileOption, name: string): boolean => {
    switch (option) {
      case 'logfile':
        return start.logFileName != null && name === start.logFileName;
      case 'export_search_strategy':
        return name === start.strategyFile;
      case 'out_pssm':
        return matchesPssmFile(name, start.outPssm, saveEach);
      case 'out_ascii_pssm':
        return matchesPssmFile(name, start.outAsciiPssm, saveEach);
    }
  };
  return files.map((file) => {
    if (file.label !== undefined) {
      if (!names(file.label, file.name)) {
        throw new Error(
          `the engine's archive of the run's files (ABI v2 stream 8) has a file of -${file.label} that the argv names otherwise: ${JSON.stringify(file.name)}`,
        );
      }
      return file.label === 'logfile' ? { name: file.name, bytes: file.bytes } : { name: file.name, bytes: file.bytes, option: file.label };
    }
    if (start.logFileName != null && file.name === start.logFileName) return { name: file.name, bytes: file.bytes };
    if (file.name === start.strategyFile) return { name: file.name, bytes: file.bytes, option: 'export_search_strategy' };
    const isAscii = matchesPssmFile(file.name, start.outAsciiPssm, saveEach);
    const isAsn = matchesPssmFile(file.name, start.outPssm, saveEach);
    // When both options target the same path, NCBI writes ASN.1 then overwrites with ASCII.
    if (isAscii && (!isAsn || start.outAsciiPssm === start.outPssm)) {
      return { name: file.name, bytes: file.bytes, option: 'out_ascii_pssm' };
    }
    if (isAsn) return { name: file.name, bytes: file.bytes, option: 'out_pssm' };
    throw new Error(`the engine's archive of the run's files (ABI v2 stream 8) has a file that the argv does not name: ${JSON.stringify(file.name)}`);
  });
}

/**
 * What a run prints in place of a search, as the command line does (ABI v2 §5, stream 11; the *start*
 * field `prints`, §9): its help (`-h`, `-help`, `-help-full`, and the XML of `-xmlhelp`), or its
 * version (`-version`, `-version-full`, `-version-full-xml`, `-version-full-json`). Such a run needs no
 * inputs and searches nothing. Line WQA's D14, 2026-11-20.
 */
export type PrintedKind = 'help' | 'version';

/** Whether `value` is what a run prints (`PrintedKind`). */
export function isPrintedKind(value: unknown): value is PrintedKind {
  return value === 'help' || value === 'version';
}

/**
 * Where messages of a run are, as the engine says (docs/web/abi_v2.md §5): where the run's messages go (its signal of
 * stream 10, `RuntimeInfo.messages`), and where the error of an output that the run could not write is (its signal of
 * stream 9). `diagnostics`, the run's diagnostics (stream 3, the CLI's standard error); `logfile`, the file of the run's
 * -logfile (stream 8: TBLASTX writes the messages of its run there); `nowhere`, where -logfile names no file (TBLASTX's
 * `-logfile ""` or `-logfile /dev/null`, which write them nowhere, as the CLI does). Line WQA's sweep, D7, 2026-11-20.
 */
export type MessagePlace = 'diagnostics' | 'logfile' | 'nowhere';
export const MESSAGE_PLACES: readonly MessagePlace[] = Object.freeze(['diagnostics', 'logfile', 'nowhere']);

/**
 * Where the error of an output that a run could not write is (its signal of stream 9, ABI v2 §5): a place of messages, or
 * `run`, the error that ended the run, for an output that a run which failed does not keep: the CLI's run of the argv does
 * not write it (line WQA's sweep, D15, 2026-11-20).
 */
export type OutputPlace = MessagePlace | 'run';

/** Whether `value` is the place of the error of an output (`OutputPlace`). */
export function isOutputPlace(value: unknown): value is OutputPlace {
  return value === 'run' || isMessagePlace(value);
}

/** Whether `value` is a place of messages of a run (`MessagePlace`). */
export function isMessagePlace(value: unknown): value is MessagePlace {
  return MESSAGE_PLACES.includes(value as MessagePlace);
}

const LOCAL_HEADER = 0x04034b50;
const CENTRAL_HEADER = 0x02014b50;
const END_OF_CENTRAL_DIRECTORY = 0x06054b50;
/** General purpose flags that a stored entry of the engine's archive may have: bit 11, a UTF-8 name. */
const UTF8_FLAG = 0x0800;

let crcTable: Uint32Array | undefined;

/** The CRC-32 of ZIP (ISO-HDLC: the reflected polynomial 0xEDB88320). */
function crc32(bytes: Uint8Array): number {
  if (crcTable === undefined) {
    crcTable = new Uint32Array(256);
    for (let n = 0; n < 256; n++) {
      let c = n;
      for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
      crcTable[n] = c >>> 0;
    }
  }
  let crc = ~0;
  for (const byte of bytes) crc = crcTable[(crc ^ byte) & 0xff]! ^ (crc >>> 8);
  return ~crc >>> 0;
}

/**
 * The files of the engine's archive of a run's files (stream 8), in its order. The archive is the
 * adapter's (web/adapter/src/zip.rs): stored entries (method 0), each with its CRC-32 and sizes in
 * its local header (no data descriptor) and a UTF-8 name, then a central directory that lists the
 * same entries, each with the option whose file it is as its comment (`StoredRunFile.label`; none in
 * the archive of an earlier module), then the end record. Anything else, an entry whose bytes do not
 * have its CRC-32, a comment that is no such option, and an archive that labels some entries and not
 * others (the engine labels every file, an earlier module none), is an error of the engine's archive.
 */
export function readStoredZip(archive: Uint8Array): StoredRunFile[] {
  const view = new DataView(archive.buffer, archive.byteOffset, archive.byteLength);
  const fail = (reason: string): never => {
    throw new Error(`the engine's archive of the run's files (ABI v2 stream 8) cannot be read: ${reason}`);
  };
  const u16 = (at: number) => (at + 2 <= archive.length ? view.getUint16(at, true) : fail(`it ends at byte ${archive.length}`));
  const u32 = (at: number) => (at + 4 <= archive.length ? view.getUint32(at, true) : fail(`it ends at byte ${archive.length}`));
  const decoder = new TextDecoder('utf-8', { fatal: true });
  const files: StoredRunFile[] = [];
  const entries: Array<{
    readonly offset: number;
    readonly crc: number;
    readonly size: number;
    readonly name: Uint8Array;
    readonly text: string;
    readonly bytes: Uint8Array;
  }> = [];
  let at = 0;
  while (u32(at) === LOCAL_HEADER) {
    const n = entries.length + 1;
    const flags = u16(at + 6);
    if ((flags & ~UTF8_FLAG) !== 0) fail(`entry ${n} has the flags 0x${flags.toString(16)} (a data descriptor, or encryption)`);
    const method = u16(at + 8);
    if (method !== 0) fail(`entry ${n} is not stored (method ${method})`);
    const crc = u32(at + 14);
    const size = u32(at + 18);
    if (u32(at + 22) !== size) fail(`entry ${n} has two sizes`);
    const nameLength = u16(at + 26);
    const data = at + 30 + nameLength + u16(at + 28);
    if (data + size > archive.length) fail(`entry ${n} ends past the archive`);
    const name = archive.subarray(at + 30, at + 30 + nameLength);
    const bytes = archive.slice(data, data + size);
    if (crc32(bytes) !== crc) fail(`the bytes of entry ${n} do not have its CRC-32`);
    let text: string;
    try {
      text = decoder.decode(name);
    } catch {
      return fail(`the name of entry ${n} is not UTF-8`);
    }
    entries.push({ offset: at, crc, size, name, text, bytes });
    at = data + size;
  }
  // The central directory lists the same entries, and the end record ends the archive.
  const start = at;
  for (const [index, entry] of entries.entries()) {
    const n = index + 1;
    if (u32(at) !== CENTRAL_HEADER) fail(`the central directory has no header for entry ${n}`);
    const nameLength = u16(at + 28);
    const name = archive.subarray(at + 46, at + 46 + nameLength);
    const same =
      u16(at + 10) === 0 &&
      u32(at + 16) === entry.crc &&
      u32(at + 20) === entry.size &&
      u32(at + 24) === entry.size &&
      u32(at + 42) === entry.offset &&
      name.length === entry.name.length &&
      name.every((byte, i) => byte === entry.name[i]);
    if (!same) fail(`the central directory differs from entry ${n}`);
    const commentAt = at + 46 + nameLength + u16(at + 30);
    const commentLength = u16(at + 32);
    if (commentAt + commentLength > archive.length) fail(`the comment of entry ${n} ends past the archive`);
    let comment: string;
    try {
      comment = decoder.decode(archive.subarray(commentAt, commentAt + commentLength));
    } catch {
      return fail(`the comment of entry ${n} is not UTF-8`);
    }
    if (comment === '') {
      files.push({ name: entry.text, bytes: entry.bytes });
    } else if (isRunFileOption(comment)) {
      files.push({ name: entry.text, bytes: entry.bytes, label: comment as RunFileOption });
    } else {
      fail(`entry ${n} has the comment ${JSON.stringify(comment)}, which is no option of a run's file`);
    }
    at = commentAt + commentLength;
  }
  const labeled = files.findIndex((file) => file.label !== undefined);
  const unlabeled = files.findIndex((file) => file.label === undefined);
  if (labeled >= 0 && unlabeled >= 0) fail(`it labels entry ${labeled + 1} and not entry ${unlabeled + 1}`);
  if (u32(at) !== END_OF_CENTRAL_DIRECTORY) fail(`no end record after ${entries.length} entries`);
  const count = u16(at + 10);
  if (u16(at + 8) !== count || count !== entries.length || u32(at + 12) !== at - start || u32(at + 16) !== start) {
    fail('the end record does not describe the central directory');
  }
  if (at + 22 + u16(at + 20) !== archive.length) fail('bytes follow the end record');
  return files;
}
