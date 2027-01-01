// The Engine worker's side of a tool run on the built serial reactor, in Node (review L8, M3 of WW3a, 2026-11-23): the
// `EngineRuntime.tool` that the worker calls (the run's directory opened and let go, the retained input released, a second run
// on the same instance), the worker's check of a tool's words with the run's directory (`EngineRuntime.validateTool`, which
// reads `-conffile`), and the command line's answer for `-in <folder>` (the open of a folder succeeds, its read fails with
// EISDIR). Runs with LOSAT_WEB_REACTORS (the folder of web/adapter/tools/build_reactors.py's output); the windowmasker rows read
// no frame of stream 12, so the reactors of an earlier frame layout serve as well. The makeblastdb rows (ABI version 17, line
// NP WW4b1, 2026-11-27) need reactors of version 17: makeblastdb writes its database into the run's writable directory, and the
// files that the run left there come as frames, the bytes of a large one while the run goes on, their names after it; a database given in the directory is replaced as the
// command line replaces it, and the directory goes back to nothing after the run; the share of the input read (`WorkerTool.input`)
// is told while the run goes on. The directory reads a file's bytes through
// the `FileReaderSync` that a worker has, which Node lacks: the test gives it Blobs that carry their bytes.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { gzipSync } from 'node:zlib';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { DirectoryFile } from '../src/domain/run-files.ts';
import type { DirectoryFrame, ToolFrame } from '../src/domain/tool-frames.ts';
import { ROLE_SUBJECT, type ReactorAbi } from '../src/infra/reactor/abi.ts';
import { compileReactor } from '../src/infra/reactor/instance.ts';
import { KEEP_BYTES, RunDirectory } from '../src/infra/reactor/run-directory.ts';
import type { WorkerTool, WorkerToolValidate } from '../src/infra/engine-worker/protocol.ts';
import { InstanceUse } from '../src/infra/engine-worker/instance-use.ts';
import { EngineRuntime, type ToolPosts } from '../src/infra/engine-worker/runtime.ts';

const LOSAT = fileURLToPath(new URL('../../../../LOSAT', import.meta.url));
const REACTORS = process.env['LOSAT_WEB_REACTORS'];

/** A Blob that carries its bytes, so that a synchronous read can give them (a slice of it carries its part). */
class MemoryBlob extends Blob {
  constructor(readonly data: Uint8Array) {
    super([data as BlobPart]);
  }

  override slice(start?: number, end?: number): Blob {
    return new MemoryBlob(this.data.slice(start, end));
  }
}

const memoryFile = (name: string, contents: Uint8Array | string): DirectoryFile => ({
  name,
  file: new MemoryBlob(typeof contents === 'string' ? new TextEncoder().encode(contents) : contents),
});

const fixture = (path: string) => new Uint8Array(readFileSync(join(LOSAT, 'tests/winmask', path)));
const corpus = (path: string) => new Uint8Array(readFileSync(join(LOSAT, 'tests/dropin_corpus', path)));

/** A frame of stream 12, or one of a file of the run's directory. */
type Posted = ToolFrame | (DirectoryFrame & { readonly directory: true });

/**
 * What a run posted. The bytes are taken as the Engine worker's posts take them (tool-posts.ts): their buffer is transferred
 * (here to a copy that the test keeps), which leaves the runtime's array empty, as the main thread's receipt of a post does.
 */
function posts(): ToolPosts & { stdout: Uint8Array[]; stderr: Uint8Array[]; frames: Posted[]; percents: number[] } {
  const posted = { stdout: [] as Uint8Array[], stderr: [] as Uint8Array[], frames: [] as Posted[], percents: [] as number[] };
  const taken = (bytes: Uint8Array) => structuredClone(bytes, { transfer: [bytes.buffer as ArrayBuffer] });
  return {
    ...posted,
    chunk: (stream, bytes) => posted[stream].push(taken(bytes)),
    file: (frame) => posted.frames.push(frame.kind === 'bytes' ? { ...frame, bytes: taken(frame.bytes) } : frame),
    directory: (frame) => posted.frames.push({ ...frame, ...(frame.kind === 'bytes' ? { bytes: taken(frame.bytes) } : {}), directory: true } as Posted),
    inputRead: (percent) => posted.percents.push(percent),
  };
}
const joined = (chunks: Uint8Array[]) => Buffer.concat(chunks);

/**
 * The files of a run's frames, those of stream 12 in the order of their begin frames, then those of the directory in the
 * order of their ends: each file's bytes as its frames wrote them, each at its offset, and whether the bytes came one after
 * another from offset 0 and the file ended.
 */
function filesOf(frames: readonly Posted[]): Array<{ name: string; bytes: Buffer; inOrder: boolean }> {
  const files = new Map<string, { name: string; bytes: Buffer; inOrder: boolean; ended: boolean }>();
  const ends: string[] = [];
  for (const frame of frames) {
    const key = `${'directory' in frame ? 'directory' : 'stream'} ${frame.number}`;
    if (frame.kind === 'begin') {
      files.set(key, { name: 'name' in frame ? frame.name : '', bytes: Buffer.alloc(0), inOrder: true, ended: false });
      continue;
    }
    const file = files.get(key)!;
    const resized = (length: number) => Buffer.concat([file.bytes.subarray(0, length)], length);
    if (frame.kind === 'bytes') {
      if (frame.offset !== file.bytes.length || file.ended) file.inOrder = false;
      if (frame.offset === file.bytes.length) file.bytes = Buffer.concat([file.bytes, frame.bytes]);
      else {
        file.bytes = resized(Math.max(file.bytes.length, frame.offset + frame.bytes.length));
        file.bytes.set(frame.bytes, frame.offset);
      }
    } else if (frame.kind === 'truncate') {
      file.bytes = resized(frame.length);
      file.inOrder = false;
    } else if (frame.kind === 'drop') files.delete(key);
    else {
      file.ended = true;
      if ('name' in frame) {
        file.name = frame.name;
        ends.push(key);
      }
    }
  }
  const stream = [...files.keys()].filter((key) => !key.startsWith('directory'));
  // Every file of the directory that was not dropped has its name.
  expect(files.size).toBe(stream.length + ends.length);
  return [...stream, ...ends].map((key) => files.get(key)!).map((file) => ({ name: file.name, bytes: file.bytes, inOrder: file.inOrder && file.ended }));
}

describe.skipIf(REACTORS === undefined)('the Engine worker runtime and tools, on the built serial reactor', () => {
  let module: WebAssembly.Module;
  beforeAll(async () => {
    // The directory of a worker reads Blobs with FileReaderSync (run-directory.ts, `fileReaderSync`).
    (globalThis as { FileReaderSync?: unknown }).FileReaderSync = class {
      readAsArrayBuffer(blob: MemoryBlob): ArrayBuffer {
        return blob.data.slice().buffer;
      }
    };
    module = (await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')))).module;
  });
  afterAll(() => {
    delete (globalThis as { FileReaderSync?: unknown }).FileReaderSync;
  });

  const runtime = () =>
    new EngineRuntime({
      serial: async () => module,
      threads: () => Promise.reject(new Error('unused')),
      builds: { serial: 'serial', threads: 'threads' },
      use: undefined,
    });
  const toolOf = (argv: string[], files?: DirectoryFile[]): WorkerTool => ({ type: 'tool', generation: 1, runId: 't', argv, ...(files === undefined ? {} : { files }) });
  const validateOf = (argv: string[], files?: DirectoryFile[]): WorkerToolValidate => ({ type: 'tool-validate', generation: 1, id: 'v', argv, ...(files === undefined ? {} : { files }) });

  it('opens the run directory for a tool run, lets it go after, and runs again on the same instance', async () => {
    const worker = runtime();
    const genome = memoryFile('g.fa', fixture('fasta/dm2L_3k.fa'));
    const argv = ['windowmasker', '-mk_counts', '-in', 'g.fa', '-unit', '5', '-out', '-'];
    const first = posts();
    const one = await worker.tool(toolOf(argv, [genome]), first);
    expect(one.status).toBe(0);
    const counts = joined(first.stdout.length === 0 ? [] : first.stdout);
    expect(counts.length).toBeGreaterThan(0);
    expect(one.memory.instanceRuns).toBe(1);
    // The run's files were let go with the run: the same words without them fail as the command line does in an empty folder.
    const empty = posts();
    const two = await worker.tool(toolOf(argv), empty);
    expect(two.status).not.toBe(0);
    expect(joined(empty.stderr).length).toBeGreaterThan(0);
    expect(joined(empty.stdout).length).toBe(0);
    // A third run on the same instance with the files again: the same bytes.
    const third = posts();
    const again = await worker.tool(toolOf(argv, [genome]), third);
    expect(again.status).toBe(0);
    expect(again.memory.instanceRuns).toBe(3);
    expect(joined(third.stdout).equals(counts)).toBe(true);
  });

  it('says that the tool runs once the engine is loaded, before the tool writes anything, and not when it cannot be loaded', async () => {
    const said: string[] = [];
    const run = posts();
    await runtime().tool(toolOf(['windowmasker', '-version']), run, (phase) => said.push(`${phase} ${run.stdout.length}`));
    expect(said).toEqual(['running 0']);
    expect(run.stdout.length).toBeGreaterThan(0);
    const away = new EngineRuntime({
      serial: () => Promise.reject(new Error('no engine file')),
      threads: () => Promise.reject(new Error('no engine file')),
      builds: { serial: 'serial', threads: 'threads' },
      use: undefined,
    });
    await expect(away.tool(toolOf(['windowmasker', '-version']), posts(), (phase) => said.push(phase))).rejects.toThrow('no engine file');
    expect(said).toEqual(['running 0']);
  });

  it('releases the subject that the instance retained for searches before it runs a tool', async () => {
    const worker = runtime();
    await worker.tool(toolOf(['windowmasker', '-version']), posts());
    const loaded = (worker as unknown as { loaded: { retained?: unknown; instance: { abi: ReactorAbi } } }).loaded;
    const registered = loaded.instance.abi.register('blastp', ROLE_SUBJECT, false, false, new TextEncoder().encode('>s\nMKVLAGG\n'));
    loaded.retained = { key: 'k', dataLoaders: false, handle: registered.handle, records: registered.records };
    await worker.tool(toolOf(['windowmasker', '-version']), posts());
    expect(loaded.retained).toBeUndefined();
    // The handle is the engine's no more.
    expect(() => loaded.instance.abi.release(registered.handle)).toThrow();
  });

  it("checks a tool's words with the run's directory: `-conffile` names a file that the command line reads (M3)", async () => {
    const worker = runtime();
    const argv = ['windowmasker', '-conffile', 'wm.ini', '-mk_counts', '-in', 'g.fa', '-out', 'c'];
    const files = [memoryFile('wm.ini', '[BLAST]\nBLAST_USAGE_REPORT=false\n'), memoryFile('g.fa', fixture('fasta/dm2L_3k.fa'))];
    expect(await worker.validateTool(validateOf(argv, files))).toEqual({ ok: true });
    // No instance was loaded: the check loaded the serial one and marks it, so that a preparation for threads may replace it.
    expect((worker as unknown as { loaded: { path: string; checkOnly: boolean } }).loaded).toMatchObject({ path: 'serial', checkOnly: true });
    // Without the directory the registry file is not there, as for the command line in a folder without it.
    const refused = await worker.validateTool(validateOf(argv));
    expect(refused.ok).toBe(false);
    expect(!refused.ok && refused.message).toContain('Registry file "wm.ini" not found');
    // The files were let go after the first check, and a run of the same words takes its own.
    const refusedAgain = await worker.validateTool(validateOf(argv));
    expect(refusedAgain.ok).toBe(false);
    const run = posts();
    // (To stdout, as the reactors of an earlier frame layout also serve this test.)
    expect((await worker.tool(toolOf([...argv.slice(0, -1), '-'], files), run)).status).toBe(0);
    // A malformed registry file that the run rejects, the check rejects too.
    const broken = await worker.validateTool(validateOf(argv, [memoryFile('wm.ini', '[BLAST\nBLAST_USAGE_REPORT=false\n'), files[1]!]));
    expect(broken.ok).toBe(false);
  });

  it('opens a folder given as `-in` and fails its read, as the command line does: "Is a directory"', async () => {
    const worker = runtime();
    const files = [memoryFile('counts/dm_u2.obinary', fixture('counts/dm_u2.obinary')), memoryFile('fa/dm2L_3k.fa', fixture('fasta/dm2L_3k.fa'))];
    const run = posts();
    const done = await worker.tool(toolOf(['windowmasker', '-ustat', 'counts/dm_u2.obinary', '-in', 'fa'], files), run);
    expect(done.status).toBe(3);
    expect(joined(run.stderr).toString()).toContain("Application's execution failed: error reading the file: Is a directory");
  });

  it('runs makeblastdb in the writable directory: its database comes by name, and the input does not', async () => {
    const worker = runtime();
    const run = posts();
    const done = await worker.tool(toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-parse_seqids', '-out', 'dbs/db'], [memoryFile('ns.fna', corpus('ns.fna'))]), run);
    expect(done.status).toBe(0);
    expect(joined(run.stdout).toString()).toMatch(/^\n\nBuilding a new DB, current time: \d\d\/\d\d\/\d{4} \d\d:\d\d:\d\d\n/);
    expect(joined(run.stderr).length).toBe(0);
    const files = filesOf(run.frames);
    // `-parse_seqids` of version 5: the ten files of the command line, in the folder that the run made.
    expect(files.map((file) => file.name)).toEqual(['ndb', 'nhr', 'nin', 'njs', 'nog', 'nos', 'not', 'nsq', 'ntf', 'nto'].map((extension) => `dbs/db.${extension}`));
    expect(files.every((file) => file.inOrder && file.bytes.length > 0)).toBe(true);
    expect(files.find((file) => file.name === 'dbs/db.nin')!.bytes.subarray(0, 4)).toEqual(Buffer.from([0, 0, 0, 5]));
    // A second run without the files: the run's directory went back to nothing, so the database of the first one is not there.
    const after = posts();
    const again = await worker.tool(toolOf(['makeblastdb', '-in', 'dbs/db', '-input_type', 'blastdb', '-dbtype', 'nucl', '-out', 'copy']), after);
    expect(again.status).not.toBe(0);
    expect(after.frames).toEqual([]);
  });

  it('tells the share of the input read as whole percents that only rise, a compressed file in its own bytes, to 100', async () => {
    const worker = runtime();
    // 3 MB of letters that do not compress away, so that the file is read in several reads, plain and as .gz.
    let state = 1;
    let fasta = '';
    for (let i = 0; i < 30; i++) {
      let sequence = '';
      for (let j = 0; j < 100_000; j++) sequence += 'ACGT'[(state = (state * 48271) % 2147483647) & 3];
      fasta += `>s${i}\n${sequence}\n`;
    }
    const files = [memoryFile('a.fa', fasta), memoryFile('b.fa.gz', new Uint8Array(gzipSync(fasta)))];
    const share = async (argv: string[], input: readonly string[]) => {
      const run = posts();
      expect((await worker.tool({ ...toolOf(argv, files), input }, run)).status).toBe(0);
      expect(run.percents).toEqual([...new Set(run.percents)].sort((a, b) => a - b));
      return run.percents;
    };
    const makeblastdb = (input: string) => ['makeblastdb', '-in', input, '-dbtype', 'nucl', '-out', 'db'];
    for (const name of ['a.fa', 'b.fa.gz']) {
      const percents = await share(makeblastdb(name), [name]);
      expect(percents.length, name).toBeGreaterThan(5);
      expect(percents.at(-1), name).toBe(100);
    }
    // Two files are one share: the first is the larger part of it, not the whole.
    const both = await share(makeblastdb('a.fa b.fa.gz'), ['a.fa', 'b.fa.gz']);
    expect(both.at(-1)).toBe(100);
    expect(both.filter((percent) => percent > 80 && percent < 100).length).toBeGreaterThan(1);
    expect((await share(['dustmasker', '-in', 'a.fa', '-out', 'm'], ['a.fa'])).at(-1)).toBe(100);
    // None is told of a run that names no input, nor of one that does not ask, whatever the run before it asked: that one
    // asked for a file that it did not read, so a share left over from it would be told by the next run's reads.
    expect(await share(makeblastdb('a.fa'), [])).toEqual([]);
    const asked = posts();
    expect((await worker.tool({ ...toolOf(makeblastdb('a.fa'), files), input: ['b.fa.gz'] }, asked)).status).toBe(0);
    const unasked = posts();
    expect((await worker.tool(toolOf(makeblastdb('b.fa.gz'), files), unasked)).status).toBe(0);
    expect(unasked.percents).toEqual([]);
    expect(asked.percents).toEqual([]);
  });

  it('posts a database file larger than a chunk in frames one after another, each at its offset (their buffers transferred)', async () => {
    const worker = runtime();
    // 1,500 proteins of 1,000 residues: a .psq of about 1.5 MB, more than one chunk (CHUNK_BYTES, 1 MiB) of the directory.
    const residues = 'ACDEFGHIKLMNPQRSTVWY';
    let fasta = '';
    for (let i = 0; i < 1500; i++) {
      let sequence = '';
      for (let j = 0; j < 1000; j++) sequence += residues[(i * 7 + j * 13 + ((i * j) % 17)) % residues.length];
      fasta += `>p${i} protein ${i}\n${sequence.replace(/(.{60})/g, '$1\n')}\n`;
    }
    const run = posts();
    const done = await worker.tool(toolOf(['makeblastdb', '-in', 'big.faa', '-dbtype', 'prot', '-out', 'big'], [memoryFile('big.faa', fasta)]), run);
    expect(done.status).toBe(0);
    const psq = filesOf(run.frames).find((file) => file.name === 'big.psq')!;
    expect(psq.inOrder).toBe(true);
    // One byte per residue, a 0 between the sequences and one at the start.
    expect(psq.bytes.length).toBe(1500 * 1001 + 1);
    const number = run.frames.find((frame) => frame.kind === 'end' && 'name' in frame && frame.name === 'big.psq')!.number;
    // Its first chunk went while the run wrote the rest, before the files that stay below a chunk.
    expect(run.frames.slice(0, 2)).toMatchObject([{ number, kind: 'begin' }, { number, kind: 'bytes', offset: 0 }]);
    const offsets = run.frames.flatMap((frame) => (frame.kind === 'bytes' && frame.number === number ? [frame.offset] : []));
    expect(offsets).toEqual([0, 1024 * 1024]);
  });

  it('writes the metadata file of a database whose index file is larger than a chunk: makeblastdb reads the header of the index back when its bytes have gone', async () => {
    const worker = runtime();
    // 12 bytes of the .nin for each sequence: 100,000 make 1.2 MB, more than one chunk (CHUNK_BYTES, 1 MiB) of the directory.
    const count = 100_000;
    const fasta = Array.from({ length: count }, (_, i) => `>s${i}\nACGTACGTACGT\n`).join('');
    const run = posts();
    const done = await worker.tool(toolOf(['makeblastdb', '-in', 'many.fna', '-dbtype', 'nucl', '-out', 'many'], [memoryFile('many.fna', fasta)]), run);
    expect([done.status, joined(run.stderr).toString()]).toEqual([0, '']);
    const files = filesOf(run.frames);
    expect(files.map((file) => file.name)).toEqual(['many.ndb', 'many.nhr', 'many.nin', 'many.njs', 'many.not', 'many.nsq', 'many.ntf', 'many.nto']);
    const bytes = (name: string) => files.find((file) => file.name === name)!.bytes;
    expect(bytes('many.nin').length).toBeGreaterThan(1024 * 1024);
    const metadata = JSON.parse(bytes('many.njs').toString()) as Record<string, unknown>;
    expect(metadata).toMatchObject({ 'number-of-sequences': count, 'number-of-letters': 12 * count, description: 'many.fna' });
    // The sizes that it counts are those of the files that came, the metadata file not among them.
    expect(metadata['bytes-total']).toBe(files.reduce((sum, file) => sum + (file.name === 'many.njs' ? 0 : file.bytes.length), 0));
  });

  it('replaces a database of the directory as the command line does: the old files it removed never come, and a log is appended to', async () => {
    const worker = runtime();
    // An older database of the same name made with `-parse_seqids` (its .nog and .nos), and a log of an earlier run.
    const older = ['ndb', 'nhr', 'nin', 'njs', 'nog', 'nos', 'not', 'nsq', 'ntf', 'nto'].map((extension) => memoryFile(`db.${extension}`, corpus(`ndbp.${extension}`)));
    const log = memoryFile('mk.log', 'an earlier run\n');
    const run = posts();
    const done = await worker.tool(toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-out', 'db', '-logfile', 'mk.log'], [memoryFile('ns.fna', corpus('ns.fna')), ...older, log]), run);
    expect(done.status).toBe(0);
    const files = filesOf(run.frames);
    // The new database has no .nog and .nos: the run removed the old ones, which do not come.
    expect(files.map((file) => file.name)).toEqual(['db.ndb', 'db.nhr', 'db.nin', 'db.njs', 'db.not', 'db.nsq', 'db.ntf', 'db.nto', 'mk.log']);
    const logged = files.find((file) => file.name === 'mk.log')!.bytes.toString();
    expect(logged.startsWith('an earlier run\n\n\nBuilding a new DB, current time: ')).toBe(true);
    // The given files are the user's: their Blobs are as they were.
    expect(Buffer.from((log.file as MemoryBlob).data).toString()).toBe('an earlier run\n');
    expect(Buffer.from((older[4]!.file as MemoryBlob).data).equals(Buffer.from(corpus('ndbp.nog')))).toBe(true);
  });

  it.each(['5', '4'])('gives the letters of one sequence of a database made here (version %s, several volumes), by its number, with blastdbcmd', async (version) => {
    const worker = runtime();
    const text = Buffer.from(corpus('ns.fna')).toString();
    // The input has lines of upper-case letters only, ambiguity codes among them, so its letters are the lines joined.
    const sequences = text.split('>').slice(1).map((record) => record.split('\n').slice(1).join(''));
    expect(sequences.every((letters) => /^[ACGTRYKMSWBDHVN]+$/.test(letters))).toBe(true);
    const made = posts();
    const make = ['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-blastdb_version', version, '-max_file_sz', '4000', '-out', 'db'];
    expect((await worker.tool(toolOf(make, [memoryFile('ns.fna', corpus('ns.fna'))]), made)).status).toBe(0);
    const database = filesOf(made.frames).map((file) => memoryFile(file.name, new Uint8Array(file.bytes)));
    expect(database.some((file) => file.name === 'db.01.nsq')).toBe(true);
    const read = async (oid: number, words: string[]) => {
      const alias = memoryFile('one.nal', `TITLE one\nDBLIST db\nFIRST_OID ${oid + 1}\nLAST_OID ${oid + 1}\n`);
      const run = posts();
      const done = await worker.tool(toolOf(['blastdbcmd', '-db', 'one', '-dbtype', 'nucl', '-entry', 'all', ...words, '-outfmt', '%s'], [...database, alias]), run);
      expect([done.status, joined(run.stderr).toString(), run.frames]).toEqual([0, '', []]);
      return joined(run.stdout).toString();
    };
    const minus = (letters: string) => [...letters].reverse().map((letter) => 'TGCAYRMKSWVHDBN'['ACGTRYKMSWBDHVN'.indexOf(letter)]).join('');
    for (const [oid, letters] of sequences.entries()) {
      expect(await read(oid, [])).toBe(`${letters}\n`);
      expect(await read(oid, ['-range', '11-40', '-strand', 'plus'])).toBe(`${letters.slice(10, 40)}\n`);
      expect(await read(oid, ['-range', '11-40', '-strand', 'minus'])).toBe(`${minus(letters.slice(10, 40))}\n`);
      expect(await read(oid, ['-strand', 'minus'])).toBe(`${minus(letters)}\n`);
    }
  });

  it("refuses blastdbcmd's -out and -logfile that name a file which the run reads", async () => {
    const worker = runtime();
    const files = [memoryFile('q.fa', '>a\nACGT\n')];
    for (const words of [['-db', 'db', '-entry_batch', 'ids.txt'], ['-db', 'db', '-entry_batch', './ids.txt'], ['-db', 'db', '-taxidlist', 'ids.txt'], ['-db', 'ids', '-dbtype', 'prot', '-info'], ['-list', '.']]) {
      const own = words[0] === '-list' || words[1] === 'ids' ? 'ids.pin' : 'ids.txt';
      for (const [option, kind] of [['-out', 'an output'], ['-logfile', 'a -logfile']] as const) {
        const argv = ['blastdbcmd', ...words, option, own];
        const run = posts();
        const done = await worker.tool(toolOf(argv, files), run);
        const error = joined(run.stderr).toString();
        expect(error).toMatch(new RegExp(`^Error: ${kind} file '${own}' that is .* is not supported by LOSAT's BLASTDBCMD\\n$`));
        expect([done.status, joined(run.stdout).length, run.frames]).toEqual([1, 0, []]);
        expect(await worker.validateTool(validateOf(argv, files))).toEqual({ ok: false, message: error.trimEnd() });
        // A name that the run does not read passes the check.
        expect(await worker.validateTool(validateOf(['blastdbcmd', ...words, option, 'other.txt'], files))).toEqual({ ok: true });
      }
    }
  });

  it("writes makeblastdb's -logfile where the command line writes it: a file outside the directory comes first, by its path, and /dev/stdout is the standard output", async () => {
    // Line NP WW4b1 R2, finding 1, 2026-11-28 (abi_v2.md §4): the file outside is a file of stream 12, numbered before
    // the files that the run left in its directory.
    const worker = runtime();
    const outside = posts();
    expect((await worker.tool(toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-out', 'db', '-logfile', '/tmp/mk.log'], [memoryFile('ns.fna', corpus('ns.fna'))]), outside)).status).toBe(0);
    const files = filesOf(outside.frames);
    expect(files[0]!.name).toBe('/tmp/mk.log');
    expect(files[0]!.inOrder).toBe(true);
    expect(files[0]!.bytes.toString()).toContain('Adding sequences from FASTA; added 6 sequences');
    expect(files.slice(1).map((file) => file.name)).toEqual(['db.ndb', 'db.nhr', 'db.nin', 'db.njs', 'db.not', 'db.nsq', 'db.ntf', 'db.nto']);
    expect(joined(outside.stdout).length).toBe(0);
    const stdout = posts();
    expect((await worker.tool(toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-out', 'db', '-logfile', '/dev/stdout'], [memoryFile('ns.fna', corpus('ns.fna'))]), stdout)).status).toBe(0);
    expect(joined(stdout.stdout).toString()).toContain('Adding sequences from FASTA; added 6 sequences');
    expect(filesOf(stdout.frames).map((file) => file.name)).toEqual(['db.ndb', 'db.nhr', 'db.nin', 'db.njs', 'db.not', 'db.nsq', 'db.ntf', 'db.nto']);
  });

  it("checks makeblastdb's words before its run without writing: the argument reader's errors, and a valid argv whose input is missing", async () => {
    // Every call of the instance's directory that makes, changes or removes a name (line NP WW4b1 R2, finding 3,
    // 2026-11-28): an open that makes, empties or writes a file, and the calls that make, rename or remove names.
    const writes: string[] = [];
    let watching = false;
    const imports = RunDirectory.prototype.imports;
    const spy = vi.spyOn(RunDirectory.prototype, 'imports').mockImplementation(function (this: RunDirectory, base, memory) {
      const own = imports.call(this, base, memory) as Record<string, (...args: Array<number | bigint>) => unknown>;
      const path = (pointer: number | bigint, length: number | bigint) =>
        new TextDecoder().decode(new Uint8Array(memory().buffer, Number(pointer) >>> 0, Number(length) >>> 0).slice());
      const open = own['path_open']!;
      own['path_open'] = (...args) => {
        const [, , pointer, length, oflags, rights, , fdflags] = args;
        // O_CREAT (1), O_TRUNC (8); the right to write (fd_write, bit 6); O_APPEND (1).
        const writing = (Number(oflags) & 9) !== 0 || (BigInt(rights!) & (1n << 6n)) !== 0n || (Number(fdflags) & 1) !== 0;
        if (watching && writing) writes.push(`path_open ${path(pointer!, length!)}`);
        return open(...args);
      };
      for (const name of ['path_create_directory', 'path_unlink_file', 'path_remove_directory', 'path_rename', 'path_link', 'path_symlink']) {
        const call = own[name];
        if (call === undefined) continue;
        own[name] = (...args) => {
          if (watching) writes.push(name);
          return call(...args);
        };
      }
      return own as WebAssembly.ModuleImports;
    });
    try {
      const worker = runtime();
      watching = true;
      expect(await worker.validateTool(validateOf(['makeblastdb', '-in', 'x.fna', '-dbtype', 'nucl', '-logfile', 'v.log']))).toEqual({ ok: true });
      const refused = await worker.validateTool(validateOf(['makeblastdb', '-in', 'x.fna', '-logfile', 'v.log']));
      expect(refused.ok).toBe(false);
      expect(!refused.ok && refused.message).toContain('dbtype');
      watching = false;
      expect(writes).toEqual([]);
      // The spy sees what a run writes: the same words run make v.log, the one file left in the empty directory.
      const run = posts();
      watching = true;
      expect((await worker.tool(toolOf(['makeblastdb', '-in', 'x.fna', '-dbtype', 'nucl', '-logfile', 'v.log']), run)).status).not.toBe(0);
      watching = false;
      expect(writes).toContain('path_open v.log');
      expect(filesOf(run.frames).map((file) => file.name)).toEqual(['v.log']);
    } finally {
      spy.mockRestore();
    }
  });

  it("reads the host's time zone at each run's start: a zone changed between two runs of one instance is the second run's", async () => {
    // The engine reads its environment, `TZ`, at the start of each run, and the host makes `TZ` then (wasi.ts; line NP
    // WW4b1 R2, finding 5, 2026-11-28): the user's zone changed between two runs (here Node's, through `process.env.TZ`)
    // gives the second run's dates in the new zone, on the same instance.
    const worker = runtime();
    const saved = process.env['TZ'];
    /** The offset from UTC, in seconds, of the time that makeblastdb's report gives for its start. */
    const offsetOf = async (zone: string, runs: number) => {
      process.env['TZ'] = zone;
      const run = posts();
      const started = Date.now();
      const done = await worker.tool(toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-out', 'db'], [memoryFile('ns.fna', corpus('ns.fna'))]), run);
      expect(done.status).toBe(0);
      expect(done.memory.instanceRuns).toBe(runs);
      const report = joined(run.stdout).toString();
      const time = /Building a new DB, current time: (\d\d)\/(\d\d)\/(\d{4}) (\d\d):(\d\d):(\d\d)/.exec(report);
      expect(time, report).not.toBeNull();
      const [month, day, year, hour, minute, second] = time!.slice(1).map(Number) as [number, number, number, number, number, number];
      const local = Date.UTC(year, month - 1, day, hour, minute, second);
      // To the quarter hour: the run takes seconds.
      return Math.round((local - started) / 900_000) * 900;
    };
    try {
      expect(await offsetOf('Asia/Tokyo', 1)).toBe(9 * 3600);
      expect(await offsetOf('America/Phoenix', 2)).toBe(-7 * 3600);
      expect(await offsetOf('Asia/Kolkata', 3)).toBe(5.5 * 3600);
    } finally {
      if (saved === undefined) delete process.env['TZ'];
      else process.env['TZ'] = saved;
    }
  });

  it('rejects a 252-byte makeblastdb -out inside /work and in ../ as the CLI does for v4 and v5 (PR #1737 R2)', async () => {
    const worker = runtime();
    const longName = 'A'.repeat(252);
    const multiSeq = memoryFile('ns.fna', corpus('ns.fna'));
    const oneSeq = memoryFile('one.fa', '>s1\nACGTACGTACGTACGTACGTAAACCCGGGTTT\n');

    for (const [inputName, inputFile, version, out, expectedStatus, expectedStderr] of [
      ['one.fa', oneSeq, '5', longName, 1, 'LOSAT database creation error: LMDB runtime error: mdb_env_open: File name too long\n'],
      ['one.fa', oneSeq, '5', `../${longName}`, 1, 'LOSAT database creation error: LMDB runtime error: mdb_env_open: File name too long\n'],
      ['ns.fna', multiSeq, '5', longName, 2, 'LOSAT database error: LMDB runtime error: mdb_env_open: File name too long\n'],
      ['ns.fna', multiSeq, '5', `../${longName}`, 2, 'LOSAT database error: LMDB runtime error: mdb_env_open: File name too long\n'],
      [
        'ns.fna',
        multiSeq,
        '4',
        longName,
        2,
        `LOSAT database error: No alias or index file found for nucleotide database [/work/${longName}] in search path [/work::]. Please verify the spelling of the BLAST database and its molecule type.\n`,
      ],
      [
        'ns.fna',
        multiSeq,
        '4',
        `../${longName}`,
        2,
        `LOSAT database error: No alias or index file found for nucleotide database [/${longName}] in search path [/work::]. Please verify the spelling of the BLAST database and its molecule type.\n`,
      ],
    ] as const) {
      const run = posts();
      const done = await worker.tool(
        toolOf(['makeblastdb', '-in', inputName, '-dbtype', 'nucl', '-blastdb_version', version, '-out', out], [inputFile]),
        run,
      );
      expect(done.status, `${inputName} v${version} -out ${out.slice(0, 6)}`).toBe(expectedStatus);
      expect(joined(run.stderr).toString(), `${inputName} v${version} -out ${out.slice(0, 6)}`).toBe(expectedStderr);
      expect(filesOf(run.frames), `${inputName} v${version} -out ${out.slice(0, 6)}`).toEqual([]);
    }
  });

  it('enforces Linux PATH_MAX on makeblastdb -out in ../ and inside /work and rewrites multi-volume alias errors (PR #1737 R3)', async () => {
    const worker = runtime();
    const multiSeq = memoryFile('ns.fna', corpus('ns.fna'));
    const dirs = `${'A'.repeat(250)}/`.repeat(15) + `${'C'.repeat(200)}/`;
    // Outside /work: ../X -> NCBI /X has length 4092, so /X.nin = 4096 (>= PATH_MAX) and /X.ndb-lock = 4101.
    // Relocated /outside/0/<base> is short (< 512 B), so only the engine's Receiver check_disk_path stops it.
    const xOut = `${dirs}${'n'.repeat(4091 - dirs.length)}`;
    expect(xOut.length).toBe(4091);

    for (const [label, version, out, expectedStderr] of [
      [
        'outside v4 PATH_MAX',
        '4',
        `../${xOut}`,
        `LOSAT database error: No alias or index file found for nucleotide database [/${xOut}] in search path [/work::]. Please verify the spelling of the BLAST database and its molecule type.\n`,
      ],
      ['outside v5 PATH_MAX', '5', `../${xOut}`, 'LOSAT database error: LMDB runtime error: mdb_env_open: File name too long\n'],
    ] as const) {
      const run = posts();
      const done = await worker.tool(
        toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-blastdb_version', version, '-out', out], [multiSeq]),
        run,
      );
      expect(done.status, label).toBe(2);
      expect(joined(run.stderr).toString(), label).toBe(expectedStderr);
      expect(filesOf(run.frames), label).toEqual([]);
    }

    // Inside /work: deep -out whose parent directory reaches PATH_MAX (/work/<deepDir> >= 4096) fails directory
    // creation with exit 255 and NCBI's message (and produces no files), matching Linux CLI.
    const lastDir = 'D'.repeat(130);
    const deepDir = `${dirs}${lastDir}`;
    expect(`/work/${deepDir}`.length).toBeGreaterThanOrEqual(4096);
    for (const version of ['4', '5'] as const) {
      const run = posts();
      const done = await worker.tool(
        toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-blastdb_version', version, '-out', `${deepDir}/db`], [multiSeq]),
        run,
      );
      expect(done.status, `inside v${version} deep -out`).toBe(255);
      expect(joined(run.stderr).toString(), `inside v${version} deep -out`).toBe(`Error: Failed to create directory '${lastDir}'\n\n`);
      expect(filesOf(run.frames), `inside v${version} deep -out`).toEqual([]);
    }

    // Browser 2-byte boundary: ../<4087> -> NCBI /<4087>.00.nin is 4095 (< PATH_MAX) while typed ../<4087>.00.nin is
    // 4097 (>= PATH_MAX); hand-back checks NCBI's path and succeeds cleanly.
    const xFit = `${dirs}${'n'.repeat(4087 - dirs.length)}`;
    expect(xFit.length).toBe(4087);
    {
      const run = posts();
      const done = await worker.tool(
        toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-parse_seqids', '-blastdb_version', '4', '-max_file_sz', '4000', '-out', `../${xFit}`], [multiSeq]),
        run,
      );
      expect(done.status, 'outside v4 4095-byte volume boundary').toBe(0);
      expect(joined(run.stderr).toString(), 'outside v4 4095-byte volume boundary').toBe('');
      const names = filesOf(run.frames).map((file) => file.name);
      expect(names).toContain(`../${xFit}.nal`);
      expect(names).toContain(`../${xFit}.00.nin`);
    }

    // Multi-volume 249-byte name outside /work: <249>.nal (253 B) is created, <249>.00.nin (256 B) exceeds NAME_MAX,
    // and the alias diagnostic must name /<249>, never /outside/0/<249>.
    const long249 = 'A'.repeat(249);
    {
      const run = posts();
      const done = await worker.tool(
        toolOf(['makeblastdb', '-in', 'ns.fna', '-dbtype', 'nucl', '-parse_seqids', '-blastdb_version', '4', '-max_file_sz', '4000', '-out', `../${long249}`], [multiSeq]),
        run,
      );
      expect(done.status, 'outside multivolume 249 v4').toBe(2);
      expect(joined(run.stderr).toString(), 'outside multivolume 249 v4').toBe(
        `LOSAT database error: Could not find volume or alias file (${long249}.00) referenced in alias file (/${long249}).\n`,
      );
      expect(filesOf(run.frames).map((file) => file.name)).toEqual([`../${long249}.nal`]);
    }
  });
});

// --- the check of a tool's words does not disturb the runtime that the searches use (M2 of the second review) ---------------
// A fake loaded instance stands in for a threaded one (the built threaded reactor needs a cross-origin isolated page and
// workers, which Node lacks): the runtime's decisions are what is tested, with the calls of the engine recorded.

interface FakeLoaded {
  path: 'serial' | 'threaded';
  runs: number;
  retained: { key: string } | undefined;
  counts: { key: string } | undefined;
  ran: Set<string>;
  checkOnly: boolean;
  threads?: { terminate: () => boolean };
  instance: { abi: { stoppedBy: Error | undefined; validateTool: (argv: readonly string[]) => unknown }; wasi: { clear: () => void } };
  directory: { open: (files: readonly DirectoryFile[], options?: { keep?: number }) => void };
}

function fakeLoaded(path: 'serial' | 'threaded', log: string[], extra: Partial<FakeLoaded> = {}): FakeLoaded {
  const loaded: FakeLoaded = {
    path,
    runs: 0,
    retained: undefined,
    counts: undefined,
    ran: new Set(),
    checkOnly: false,
    ...(path === 'threaded' ? { threads: { terminate: () => (log.push('terminate threads'), true) } } : {}),
    instance: {
      abi: {
        stoppedBy: undefined,
        validateTool: (argv) => {
          log.push(`validate ${argv.join(' ')}`);
          return { ok: true };
        },
      },
      wasi: { clear: () => log.push('wasi clear') },
    },
    directory: { open: (files) => log.push(`directory ${files.map((file) => file.name).join(',')}`) },
    ...extra,
  };
  return loaded;
}

describe('a check of a tool on the runtime that the searches use', () => {
  const runtimeOf = (loaded: FakeLoaded, use?: InstanceUse) => {
    const runtime = new EngineRuntime({
      serial: () => Promise.reject(new Error('the serial module must not be loaded')),
      threads: () => Promise.reject(new Error('the threaded module must not be loaded')),
      builds: { serial: 'serial', threads: 'threads' },
      use,
    });
    (runtime as unknown as { loaded: FakeLoaded }).loaded = loaded;
    return runtime;
  };
  const check = (argv: string[], files?: DirectoryFile[]): WorkerToolValidate => ({ type: 'tool-validate', generation: 1, id: 'v', argv, ...(files === undefined ? {} : { files }) });

  it('leaves a threaded instance as it is: its thread workers, the subject and the counts file that it retains, its warm-up', async () => {
    const log: string[] = [];
    const retained = { key: 'subject' };
    const counts = { key: 'counts' };
    const loaded = fakeLoaded('threaded', log, { retained, counts, ran: new Set(['blastn']), runs: 2 });
    const use = InstanceUse.create();
    // The call into the threaded instance is a use, as a search's are.
    loaded.instance.abi.validateTool = (argv) => {
      log.push(`validate ${argv.join(' ')} (uses ${use.uses()})`);
      return { ok: true };
    };
    const runtime = runtimeOf(loaded, use);
    const wm = memoryFile('wm.ini', '[X]\n');
    expect(await runtime.validateTool(check(['windowmasker', '-conffile', 'wm.ini'], [wm]))).toEqual({ ok: true });
    expect(log).toEqual(['directory wm.ini', 'wasi clear', 'validate windowmasker -conffile wm.ini (uses 1)', 'directory ']);
    expect(use.uses()).toBe(0);
    const held = (runtime as unknown as { loaded: FakeLoaded }).loaded;
    expect(held).toBe(loaded);
    expect(held.path).toBe('threaded');
    expect(held.retained).toBe(retained);
    expect(held.counts).toBe(counts);
    expect([...held.ran]).toEqual(['blastn']);
    expect(held.runs).toBe(2);
  });

  it('opens the files with a store no larger than one thread begins with, as the check reads only their registry files', async () => {
    const opens: unknown[] = [];
    const loaded = fakeLoaded('serial', [], { directory: { open: (files, options) => opens.push([files.length, options]) } });
    await runtimeOf(loaded).validateTool(check(['windowmasker', '-conffile', 'wm.ini'], [memoryFile('wm.ini', '[X]\n')]));
    expect(opens).toEqual([[1, { keep: KEEP_BYTES }], [0, undefined]]);
  });

  it('does not call into a threaded instance that the Gateway is ending, and lets the directory go', async () => {
    const log: string[] = [];
    const loaded = fakeLoaded('threaded', log);
    const use = InstanceUse.create();
    use.retire();
    await expect(runtimeOf(loaded, use).validateTool(check(['windowmasker']))).rejects.toThrow('the runtime is ending');
    expect(log).toEqual(['directory ']);
  });

  it('leaves a stopped threaded instance to the Gateway, which ends the worker; a stopped serial one is dropped', async () => {
    const log: string[] = [];
    const threaded = fakeLoaded('threaded', log);
    threaded.instance.abi.validateTool = () => {
      threaded.instance.abi.stoppedBy = new Error('stopped');
      throw threaded.instance.abi.stoppedBy;
    };
    const runtime = runtimeOf(threaded, InstanceUse.create());
    await expect(runtime.validateTool(check(['windowmasker']))).rejects.toThrow('stopped');
    // The thread workers and the keeper stay until the worker ends (as after a search).
    expect(log).not.toContain('terminate threads');
    expect((runtime as unknown as { loaded: FakeLoaded }).loaded).toBe(threaded);
    const serial = fakeLoaded('serial', log);
    serial.instance.abi.validateTool = () => {
      serial.instance.abi.stoppedBy = new Error('stopped');
      throw serial.instance.abi.stoppedBy;
    };
    const again = runtimeOf(serial);
    await expect(again.validateTool(check(['windowmasker']))).rejects.toThrow('stopped');
    expect((again as unknown as { loaded: FakeLoaded | undefined }).loaded).toBeUndefined();
  });

  it('does not keep a serial instance that only a check loaded from the preparation for a threaded search, and keeps one that ran a search', async () => {
    const log: string[] = [];
    // The check loaded a serial instance and nothing used it: the preparation for threads replaces it (here the page cannot run
    // threaded, so the attempt shows as that error).
    const idle = runtimeOf(fakeLoaded('serial', log, { checkOnly: true }));
    await expect(idle.prepare(4)).rejects.toThrow(/cross-origin isolated/);
    // One that a preparation loaded stays too (the application's test of `prepare` pins it), though nothing used it.
    const prepared = runtimeOf(fakeLoaded('serial', log));
    await expect(prepared.prepare(4)).resolves.toBeUndefined();
    // A serial instance that ran something keeps its place: a queued search may still use it.
    const used = runtimeOf(fakeLoaded('serial', log, { checkOnly: true, runs: 1 }));
    await expect(used.prepare(4)).resolves.toBeUndefined();
    const warmed = runtimeOf(fakeLoaded('serial', log, { checkOnly: true, ran: new Set(['blastp']) }));
    await expect(warmed.prepare(4)).resolves.toBeUndefined();
  });
});
