// The native command line's runs that the e2e of the tool tabs compares the browser's runs with (line NP WW4b1, line WW
// WW4b2; the Masking tab's tools, line NP WW4c): a run in a folder of its inputs with the browser's zone (`TZ`), its paths
// written as the engine's `/work`; the files of a run's "Download all" (a tar) read back; what
// may differ between two runs of the same input (the seconds of the times that makeblastdb prints and stores as
// MM/DD/YYYY HH:MM:SS, and the elapsed time) masked; and the browser's run equal to the native run just before it or
// just after it, so that the minute of the index file's date and of the metadata file's time stays compared (a minute
// may pass between two runs, never two).
// The page writes the files of makeblastdb on Linux x86-64 on every system; the native LOSAT writes those of makeblastdb on
// its own (LOSAT/src/writedb/platform.rs). Both are compared byte for byte on Linux, elsewhere in a form without what
// makeblastdb takes from the system (`withoutSystem`).
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { mkdirSync, mkdtempSync, readdirSync, readFileSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import type { Page } from '@playwright/test';
import { REPOSITORY } from './harness-server';
import { isLmdb, lmdbEntries } from './lmdb';
import { NATIVE, SYSTEM, zoneVariable } from './native';

/** What a run wrote: its exit status, its streams and the files of its folder that it made or changed, by name. */
export interface Written {
  readonly status: number;
  readonly stdout: Buffer;
  readonly stderr: Buffer;
  readonly files: ReadonlyMap<string, Buffer>;
}

/** The files under `folder`, by their paths in it, in the byte order of the names. */
export function treeOf(folder: string, prefix = ''): Map<string, Buffer> {
  const files = new Map<string, Buffer>();
  for (const name of readdirSync(join(folder, prefix)).sort()) {
    const path = prefix === '' ? name : `${prefix}/${name}`;
    if (statSync(join(folder, path)).isDirectory()) for (const [inner, bytes] of treeOf(folder, path)) files.set(inner, bytes);
    else files.set(path, readFileSync(join(folder, path)));
  }
  return files;
}

/** A new folder holding `files` (each by its path in the folder). */
export function folderOf(files: ReadonlyMap<string, Buffer>): string {
  const folder = mkdtempSync(join(tmpdir(), 'losat-makeblastdb-'));
  for (const [name, bytes] of files) {
    mkdirSync(dirname(join(folder, name)), { recursive: true });
    writeFileSync(join(folder, name), bytes);
  }
  return folder;
}

/**
 * The native command line's run of `argv` (the words after `losat`: the tool, then its words) in a folder of `inputs`, in
 * the time zone `zone`, its paths written as `/work`.
 */
export function nativeRun(argv: readonly string[], inputs: ReadonlyMap<string, Buffer>, zone: string): Written {
  const folder = folderOf(inputs);
  try {
    const run = spawnSync(NATIVE!, argv, { cwd: folder, env: { ...process.env, TZ: zoneVariable(zone) }, maxBuffer: 1 << 28 });
    if (run.error) throw run.error;
    const place = (bytes: Buffer) => Buffer.from(bytes.toString('latin1').split(folder).join('/work'), 'latin1');
    const said = (bytes: Buffer) => (SYSTEM === 'win32' ? Buffer.from(unixPaths(place(bytes).toString('latin1')), 'latin1') : place(bytes));
    const files = new Map<string, Buffer>();
    for (const [name, bytes] of treeOf(folder)) if (!inputs.get(name)?.equals(bytes)) files.set(name, place(bytes));
    return { status: run.status ?? -1, stdout: said(run.stdout), stderr: said(run.stderr), files };
  } finally {
    rmSync(folder, { recursive: true, force: true });
  }
}

/** The paths under `/work` in `text` with `/` between their folders, and the folders that a database was searched in with `:` between them, as Unix writes both. */
function unixPaths(text: string): string {
  return text
    .replace(/\/work[^\s\];]*/g, (path) => path.replaceAll('\\', '/'))
    .replace(/(?<=in search path \[)[^\]]*/g, (folders) => folders.replaceAll(';', ':'));
}

/** The bytes with the seconds of the times that makeblastdb prints and stores (MM/DD/YYYY HH:MM:SS) and its elapsed time masked. */
export function withoutSeconds(bytes: Buffer): string {
  return bytes
    .toString('latin1')
    .replace(/(\d{2}\/\d{2}\/\d{4} \d{2}:\d{2}):\d{2}/g, '$1:##')
    .replace(/( sequences? in )[0-9.e+-]+( seconds)/g, '$1#$2');
}

/**
 * A version 5 index file (.nin/.pin) without the NULs after its date, which fill its header to a multiple of 8 bytes: how
 * many there are follows the size of the system's C `long` (4 bytes on Windows, 8 elsewhere).
 */
function withoutPadding(index: Buffer): Buffer {
  if (index.readUInt32BE(0) !== 5) return index;
  // The version, the type and the volume, then three texts, each after its length: the title, the LMDB file and the date.
  let at = 12;
  for (let text = 0; text < 2; text += 1) at += 4 + index.readUInt32BE(at);
  const end = at + 4 + index.readUInt32BE(at);
  return Buffer.concat([index.subarray(0, at), Buffer.from(index.subarray(at + 4, end).toString('latin1').replace(/\0+$/, ''), 'latin1'), index.subarray(end)]);
}

/**
 * The metadata file `name` (.njs/.pjs) with, in place of the two sums of file sizes it holds, what they say more than the
 * sizes of `files` that they are the sums of: 0 bytes.
 */
function withoutSizes(text: string, name: string, files: ReadonlyMap<string, Buffer>): string {
  const folder = name.slice(0, name.lastIndexOf('/') + 1);
  const sizes = (JSON.parse(text) as { readonly files: readonly string[] }).files.map((file) => ({ file, size: files.get(folder + file)!.length }));
  const sum = (kept: (file: string) => boolean) => sizes.reduce((all, { file, size }) => (kept(file) ? all + size : all), 0);
  return text
    .replace(/("bytes-total": )(\d+)/, (_all, key: string, bytes: string) => `${key}${Number(bytes) - sum(() => true)}`)
    .replace(/("bytes-to-cache": )(\d+)/, (_all, key: string, bytes: string) => `${key}${Number(bytes) - sum((file) => /\.[np](in|sq)$/.test(file))}`);
}

/**
 * The file `name` of `files` without what makeblastdb takes from the system it runs on: the entries of an LMDB file, whose
 * pages have the size of the system's and whose length on Windows is its map's; the ends of the lines of an alias and of a
 * metadata file (CRLF on Windows); the sizes and the padding that follow from these.
 */
function withoutSystem(name: string, files: ReadonlyMap<string, Buffer>): Buffer {
  const bytes = files.get(name)!;
  if (isLmdb(bytes)) return Buffer.from(lmdbEntries(bytes).join('\n'), 'latin1');
  if (/\.[np]in$/.test(name)) return withoutPadding(bytes);
  if (!/\.[np](al|js)$/.test(name)) return bytes;
  const text = bytes.toString('latin1').replaceAll('\r\n', '\n');
  return Buffer.from(name.endsWith('js') ? withoutSizes(text, name, files) : text, 'latin1');
}

/**
 * Each file as its name and the SHA-256 of its bytes `withoutSeconds`, in the order of the names; for a native LOSAT that is
 * not on Linux, of its bytes `withoutSystem`.
 */
export function maskedFiles(files: ReadonlyMap<string, Buffer>): string[] {
  const compared = (name: string, bytes: Buffer) => withoutSeconds(SYSTEM === 'linux' ? bytes : withoutSystem(name, files));
  return [...files].map(([name, bytes]) => `${name} ${createHash('sha256').update(compared(name, bytes), 'latin1').digest('hex')}`).sort();
}

/** A run as its exit status, its streams `withoutSeconds` and `maskedFiles`. */
export function maskedOf(written: Written): string[] {
  return [`status ${written.status}`, `stdout ${withoutSeconds(written.stdout)}`, `stderr ${withoutSeconds(written.stderr)}`, ...maskedFiles(written.files)];
}

/**
 * The native run (masked) that the browser's run (masked) is, line by line: each line (the status, a stream, a file) the
 * line of one of `natives` (the runs just before and just after the browser's) equal to it, or the first's, to show the
 * difference. The minute may turn inside the browser's run, between two files that store the time (the database's
 * `.pin` and the mask data's `.paa`), so that its files match the run before in part and the run after in part.
 */
export function asNative(browser: readonly string[], natives: readonly (readonly string[])[]): readonly string[] {
  return natives[0]!.map((line, i) => natives.find((native) => native[i] === browser[i])?.[i] ?? line);
}

/** The names and bytes of the files in a tar archive (ustar, with pax `path` records). */
export function untar(bytes: Buffer): Map<string, Buffer> {
  const files = new Map<string, Buffer>();
  let at = 0;
  let paxPath: string | undefined;
  while (at + 512 <= bytes.length) {
    const header = bytes.subarray(at, at + 512);
    if (header.every((byte) => byte === 0)) break;
    const field = (from: number, length: number) => header.subarray(from, from + length).toString('utf8').replace(/\0.*$/s, '');
    const size = Number.parseInt(field(124, 12).trim(), 8);
    const type = String.fromCharCode(header[156]!);
    const body = bytes.subarray(at + 512, at + 512 + size);
    if (type === 'x') {
      paxPath = /\d+ path=(.*)\n/.exec(body.toString('utf8'))?.[1];
    } else {
      const prefix = field(345, 155);
      const name = paxPath ?? (prefix === '' ? field(0, 100) : `${prefix}/${field(0, 100)}`);
      files.set(name, Buffer.from(body));
      paxPath = undefined;
    }
    at += 512 + Math.ceil(size / 512) * 512;
  }
  return files;
}

/** The files of a finished run's "Download all" (a tar), by name, and the archive's name. */
export async function downloadAll(page: Page): Promise<{ readonly name: string; readonly files: Map<string, Buffer> }> {
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('tool-made-files-download-all').click()]);
  return { name: download.suggestedFilename(), files: untar(readFileSync((await download.path())!)) };
}

/**
 * The inputs of a database with GI-indexed masks (`LOSAT/tests/seqdb/gi_mask/in`): sequences with and without a GI and
 * their dustmasker masks, by the names that the runs give them.
 */
export const GI_MASK_INPUTS: ReadonlyMap<string, string> = new Map(
  ['nucl.fa', 'dust_nucl.asnb'].map((name) => [name, join(REPOSITORY, 'LOSAT/tests/seqdb/gi_mask/in', name)]),
);

/** makeblastdb's words for that database, before its `-out`: one GI-indexed mask named `gm1` (line NP WW4l). */
export const GI_MASK_MAKEBLASTDB = ['-in', 'nucl.fa', '-dbtype', 'nucl', '-parse_seqids', '-mask_data', 'dust_nucl.asnb', '-gi_mask', '-gi_mask_name', 'gm1'];

/** The first three sequences of that `nucl.fa` as a query, under names that read as no Seq-id (q1, q2, q3). */
export function giMaskQuery(): string {
  const records = readFileSync(GI_MASK_INPUTS.get('nucl.fa')!, 'utf8').split(/^>.*\n/m).slice(1, 4);
  return records.map((sequence, index) => `>q${index + 1}\n${sequence}`).join('');
}
