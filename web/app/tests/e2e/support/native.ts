// The expectations of V-BR (plan §6.1, §6.2, TD-5): the native CLI of the same commit, run
// with the argv that the application ran (one format at a time, one thread), as V-ABI does
// (web/adapter/tests/v_abi.js), and the NCBI-frozen bytes of LOSAT/tests/outfmt0_manifest.tsv in
// LOSAT's words (LOSAT states its own version and error prefixes, LOSAT/core/src/wording.rs, AGENTS.md
// rule 8; the freezes stay NCBI's).
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { mkdtempSync, readFileSync, realpathSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import type { OutputFormat } from 'losat/domain';
import type { SearchCase } from '../harness/engine';
import { REPOSITORY } from './harness-server';

/** The native LOSAT binary of the same commit as the reactors (LOSAT_WEB_NATIVE). */
export const NATIVE = process.env['LOSAT_WEB_NATIVE'] || undefined;
export const NO_NATIVE_REASON = 'V-BR needs LOSAT_WEB_NATIVE: the native LOSAT built from the same commit as the reactors';

/** The system that the native LOSAT runs on: this one. */
export const SYSTEM: NodeJS.Platform = process.platform;

/**
 * A new temporary folder for runs of the native LOSAT, by its path without links: macOS's temporary folder is behind one
 * (/var is /private/var), and a program's messages name its working directory by the path without them.
 */
export function nativeFolder(prefix: string): string {
  return realpathSync(mkdtempSync(join(tmpdir(), prefix)));
}

/** The zones of the tests as Windows' C runtime reads `TZ` (a name, the hours west of UTC, a name of summer time by the rules of the United States); it knows no IANA name and takes one for UTC. */
const WINDOWS_ZONES: Readonly<Record<string, string>> = {
  UTC: 'UTC0',
  'America/New_York': 'EST5EDT',
  'Asia/Kolkata': 'IST-5:30',
  'Asia/Tokyo': 'JST-9',
};

/** The value of `TZ` that gives the native LOSAT the time zone `zone` (an IANA name). */
export function zoneVariable(zone: string): string {
  if (SYSTEM !== 'win32') return zone;
  const value = WINDOWS_ZONES[zone];
  if (value === undefined) throw new Error(`no TZ value of Windows is known for ${zone}`);
  return value;
}

/**
 * The name under which the native LOSAT on `system` can read a file that the page read as `name`: `name` itself but on
 * Windows, where a file's name holds none of < > : " / \ | ? * and a program that opens a name ending in a space or a dot
 * gets the name without it. There each such character is an underscore: a name of the same length, so that a report that
 * holds it breaks its lines at the same places (`withName`).
 */
export function readableName(name: string, system: NodeJS.Platform = SYSTEM): string {
  return system === 'win32' ? name.replace(/[<>:"/\\|?*]|[ .]+$/g, (characters) => '_'.repeat(characters.length)) : name;
}

/** `output` of a run that read `name` under its `readableName`, with `name` in its place, also where a line breaks at one of its spaces. */
export function withName(output: Buffer, name: string, readable: string): Buffer {
  if (readable === name) return output;
  const bytes = (text: string) => Buffer.from(text, 'utf8').toString('latin1');
  const own = bytes(name);
  let at = 0;
  const words = bytes(readable)
    .split(' ')
    .map((word) => {
      const from = at;
      at += word.length + 1;
      return { word, own: own.slice(from, at - 1) };
    });
  const pattern = new RegExp(words.map(({ word }) => word.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')).join('(\\s+)'), 'g');
  const named = (_all: string, ...spaces: string[]) => words.map((word, i) => (i === 0 ? '' : spaces[i - 1]!) + word.own).join('');
  return Buffer.from(output.toString('latin1').replace(pattern, named), 'latin1');
}

const FORMATS: readonly OutputFormat[] = [0, 6, 7];

export interface NativeExpectation {
  readonly sha256: Record<OutputFormat, string>;
  /** SHA-256 of the CLI's standard error (the warnings; stream 3 of the adapter). */
  readonly stderrSha256: string;
}

function sha256(bytes: Uint8Array | string): string {
  return createHash('sha256').update(bytes).digest('hex');
}

const cache = new Map<string, NativeExpectation>();

/**
 * The SHA-256 of a manifest row's frozen NCBI bytes (LOSAT/tests/fixtures/outfmt0/<fixture_id>.out,
 * checked against the row's `stdout_sha256`) in LOSAT's words: what LOSAT writes for the row
 * (`losat_wording.py map-output`, the one mapping of LOSAT/core/src/wording.rs, as check_losat.py
 * compares the rows).
 */
function frozenInLosatWords(row: Record<string, string>): string {
  const file = join(REPOSITORY, 'LOSAT/tests/fixtures/outfmt0', `${row['fixture_id']!}.out`);
  const ncbi = readFileSync(file);
  if (sha256(ncbi) !== row['stdout_sha256']) throw new Error(`${file} is not the manifest's frozen bytes (stdout_sha256)`);
  const mapped = spawnSync('python3', ['-I', join(REPOSITORY, 'LOSAT/tests/losat_wording.py'), 'map-output', '-'], {
    input: ncbi,
    maxBuffer: 1 << 30,
  });
  if (mapped.error) throw mapped.error;
  if (mapped.status !== 0) throw new Error(`losat_wording.py map-output ${file}: ${mapped.stderr.toString()}`);
  return sha256(mapped.stdout);
}

/** Runs the native CLI for every format with `argv` (program first) from `cwd` (relative to the repository, or absolute), with `env` added to the environment. */
export function nativeExpectation(argv: readonly string[], cwd: string, env: Readonly<Record<string, string>> = {}): NativeExpectation {
  const key = JSON.stringify([argv, cwd, env]);
  const cached = cache.get(key);
  if (cached !== undefined) return cached;
  if (NATIVE === undefined) throw new Error(NO_NATIVE_REASON);
  const formats: Partial<Record<OutputFormat, string>> = {};
  let stderr: string | undefined;
  for (const format of FORMATS) {
    const args = [...argv, '-outfmt', String(format), '-num_threads', '1'];
    const result = spawnSync(NATIVE, args, { cwd: resolve(REPOSITORY, cwd), maxBuffer: 1 << 30, env: { ...process.env, ...env } });
    if (result.status !== 0) throw new Error(`native ${args.join(' ')} failed (${result.status}): ${result.stderr}`);
    formats[format] = sha256(result.stdout);
    const warnings = sha256(result.stderr);
    if (stderr !== undefined && stderr !== warnings) throw new Error(`native ${argv.join(' ')}: the warnings differ between formats`);
    stderr = warnings;
  }
  const expectation = { sha256: formats as Record<OutputFormat, string>, stderrSha256: stderr! };
  cache.set(key, expectation);
  return expectation;
}

/** A V-BR search: the inputs are repository files, named in the argv relative to `cwd`. */
export interface VbrCase {
  readonly id: string;
  readonly program: SearchCase['program'];
  readonly options: readonly string[];
  /** The directory that the argv's file names are relative to: repository-relative, or absolute. */
  readonly cwd: string;
  readonly query: string;
  readonly subject: string;
  /** NCBI BLAST+ 2.17.0 stdout SHA-256 by format (every V-BR cell is certified, S08). */
  readonly frozen: Partial<Record<OutputFormat, { readonly sha256: string }>>;
}

/** The search of a V-BR case at `threads`. */
export function searchOf(vbr: VbrCase, threads: number | 'auto'): SearchCase {
  const file = (name: string) => ({ url: `/__files/${vbr.cwd === '.' ? '' : `${vbr.cwd}/`}${name}`, name });
  return {
    id: `${vbr.id} n=${threads}`,
    program: vbr.program,
    options: vbr.options,
    query: file(vbr.query),
    subject: file(vbr.subject),
    threads,
  };
}

/**
 * Cases from LOSAT/tests/outfmt0_manifest.tsv (run from LOSAT/). Rows of the same search
 * (program, task, inputs and options) that freeze different formats become one case.
 */
export function manifestCase(id: string, rowIds: readonly string[]): VbrCase {
  const lines = readFileSync(join(REPOSITORY, 'LOSAT/tests/outfmt0_manifest.tsv'), 'utf8').split('\n');
  const header = lines.find((line) => line.startsWith('fixture_id\t'))!.split('\t');
  const rows = lines
    .filter((line) => line !== '' && !line.startsWith('#') && !line.startsWith('fixture_id\t'))
    .map((line) => Object.fromEntries(line.split('\t').map((value, i) => [header[i]!, value])) as Record<string, string>);
  let vbr: VbrCase | undefined;
  const frozen: { [F in OutputFormat]?: { sha256: string } } = {};
  for (const rowId of rowIds) {
    const row = rows.find((candidate) => candidate['fixture_id'] === rowId);
    if (row === undefined) throw new Error(`no fixture ${rowId} in outfmt0_manifest.tsv`);
    // A row under an approved deviation (for example a genetic code) is not plain NCBI bytes.
    if (row['contract']) throw new Error(`${rowId} has the contract ${row['contract']}; V-BR uses plain fixtures`);
    const program = row['program'] as SearchCase['program'];
    const options = [...(row['task'] ? ['-task', row['task']] : []), ...(row['extra_args'] ? row['extra_args'].split(' ') : [])];
    const next: VbrCase = { id, program, options, cwd: 'LOSAT', query: row['query']!, subject: row['subject']!, frozen };
    if (vbr !== undefined && JSON.stringify([vbr.program, vbr.options, vbr.query, vbr.subject]) !== JSON.stringify([program, options, next.query, next.subject])) {
      throw new Error(`${rowId} is not the same search as the other rows of ${id}`);
    }
    vbr = next;
    const format = Number(row['outfmt'] || '0') as OutputFormat;
    frozen[format] = { sha256: frozenInLosatWords(row) };
  }
  return vbr!;
}

/**
 * The V-BR cells (plan §7 S09): BLASTP, TBLASTN, BLASTN, TBLASTX and BLASTX (line SX), every
 * format each supports (0, 6, 7), compared with the native CLI and with NCBI's frozen bytes.
 */
export function vbrCases(): VbrCase[] {
  return [
    manifestCase('compact.blastn', ['compact.blastn']),
    manifestCase('multi.blastn', ['multi.blastn']),
    manifestCase('mask.lcase.megablast', ['mask.lcase.megablast']),
    manifestCase('width.blastp', ['width.blastp']),
    manifestCase('width.tblastn', ['width.tblastn']),
    manifestCase('tblastx.multi', ['tblastx.multi.0', 'tblastx.multi.7']),
    // BLASTX's frozen NCBI rows of the three formats are those of blastx-fast (-subject, DW-36).
    manifestCase('bxfast.def', ['bxfast.def.0', 'bxfast.def.6', 'bxfast.def.7']),
    // BLASTX's ranges (line SX, DW-39): a query range in both records, a subject range, both,
    // and 12 queries over several batches, some skipped by the range.
    manifestCase('sxd.blastx.qloc', ['sxd.blastx.qloc.0', 'sxd.blastx.qloc.6', 'sxd.blastx.qloc.7']),
    manifestCase('sxd.blastx.sloc', ['sxd.blastx.sloc.0']),
    manifestCase('sxd.blastx.qsloc', ['sxd.blastx.qsloc.7']),
    manifestCase('sxd.blastx.qmany', ['sxd.blastx.qmany.0', 'sxd.blastx.qmany.7']),
    {
      // A genome of 306,008 nt against its 111 proteins: BLASTX reads the query in 31 batches
      // of up to 10,002 letters and, at 2 threads or more, searches the batches with the flow of
      // LOSAT_X_BXFLOW (its workers wait with `recv_timeout` and `rayon::yield_now`, which
      // must work in a browser's Worker; DECISIONS of line SX 5 (f)).
      id: 'blastx.batches',
      program: 'blastx',
      options: [],
      cwd: 'LOSAT',
      query: 'tests/fasta/MjeNMV.fasta',
      subject: 'tests/fasta/MjeNMV.faa',
      frozen: {},
    },
    {
      // A genetic code other than the standard one (TLOSAN Stage D fixtures, V-ABI quick).
      id: 'tblastn.code4',
      program: 'tblastn',
      options: ['-task', 'tblastn', '-db_gencode', '4'],
      cwd: '.',
      query: 'docs/evidence/tlosan_stage_d/all_codes_20260925/fixtures/code4.faa',
      subject: 'docs/evidence/tlosan_stage_d/all_codes_20260925/fixtures/code4.fna',
      frozen: {},
    },
    {
      // A query of 64,069 residues: TBLASTN searches it in four batches of 20,000 residues,
      // each with its own thread pool, so threads of one pool start while those of the
      // previous one end (the ThreadHost waits for them, S09).
      id: 'tblastn.batches',
      program: 'tblastn',
      options: [],
      cwd: 'LOSAT',
      query: 'tests/fasta/SicyWSV.faa',
      subject: 'tests/fasta/outfmt0/tblastx_multi_subject.fasta',
      frozen: {},
    },
    {
      // Several subjects that the threaded module reduces in its wasm-threads-only path
      // (verification_cells.tsv, the TBLASTX threaded command-WASI row; V-ABI quick).
      id: 'tblastx.threaded-direct',
      program: 'tblastx',
      options: [],
      cwd: '.',
      query: 'docs/evidence/losat_web_e1c/run-20260928T203929Z/tblastx-threaded-direct/q.fna',
      subject: 'docs/evidence/losat_web_e1c/run-20260928T203929Z/tblastx-threaded-direct/s.fna',
      frozen: {},
    },
    // The defaults of every mode and task of the search form (WA-RS-03): megablast and BLASTX
    // with their outfmt 7 rows (def7.*), dc-megablast, blastn-short, blastp-fast, blastp-short, tblastn-fast.
    manifestCase('multi.megablast', ['multi.megablast', 'def7.multi.megablast']),
    manifestCase('dc.default', ['dc.default', 'dc.default.7']),
    manifestCase('short.default', ['short.default', 'short.default.7']),
    manifestCase('e2e.blastp.fast', ['e2e.blastp.fast']),
    manifestCase('short.blastp.def', ['score.blastp.short.def.0', 'score.blastp.short.def.6', 'score.blastp.short.def.7']),
    manifestCase('pyl.blastx', ['pyl.blastx.0', 'pyl.blastx.6', 'def7.pyl.blastx']),
    manifestCase('tfast.e2e.def', ['tfast.e2e.def.0', 'def7.tfast.e2e']),
  ];
}
