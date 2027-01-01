// A tool run through the package (`WasmEngine.runTool`, ABI v2 version 13, `losat_web2_tool`; line NP WW3a, D-WW3-6,
// 2026-11-22): the frames of stream 12, the router that hands the tool's streams to the caller's sinks or collects them
// as Blobs, `ReactorAbi.tool` and `validateTool` over a fake engine, the Gateway's run with a fake Engine worker (the
// sinks take the chunks before the run's result), and, with LOSAT_WEB_REACTORS (the folder of
// web/adapter/tools/build_reactors.py's output, as database.test.ts), `windowmasker` on the serial reactor in Node.
import { closeSync, openAsBlob, openSync, readdirSync, readFileSync, readSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { recordKeys } from '../src/domain/dataset.ts';
import { parseToolDescription } from '../src/domain/tool-description.ts';
import { FRAME_BEGIN, FRAME_BYTES, FRAME_END, FRAME_TRUNCATE, ownedFrame, parseToolFrame, type DirectoryFrame, type ToolFrame } from '../src/domain/tool-frames.ts';
import { RunCancelledError, type EngineGateway, type EngineRunRequest, type ToolFileSink } from '../src/ports/engine.ts';
import { ABI_VERSION, EngineCallError, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { ReactorInputChecker } from '../src/infra/reactor/checker.ts';
import { ABI_EXPORTS } from '../src/infra/reactor/artifact.ts';
import { compileReactor, instantiateSerial } from '../src/infra/reactor/instance.ts';
import { RunDirectory } from '../src/infra/reactor/run-directory.ts';
import { WasmEngine } from '../src/infra/engine-worker/gateway.ts';
import { TOOL_CREDIT_LIMIT } from '../src/infra/engine-worker/tool-credit.ts';
import { BLOB_FOLD_BYTES, ToolOutputRouter } from '../src/infra/engine-worker/tool-output.ts';
import type { EngineCommand, EngineEvent, WorkerRun, WorkerTool, WorkerToolValidate } from '../src/infra/engine-worker/protocol.ts';
import { ENDED_CHECK_MS, ENGINE_ENDED, ENGINE_NOT_STARTED } from '../src/infra/engine-worker/gateway.ts';
import { answer, keyFrames, send } from './support/record-frames.ts';

const encode = (text: string) => new TextEncoder().encode(text);
const text = (bytes: Uint8Array) => new TextDecoder().decode(bytes);

/** A frame of stream 12 as the engine emits it: the file's number, the kind, the payload. */
function frame(number: number, kind: number, payload: Uint8Array = new Uint8Array(0)): Uint8Array {
  const bytes = new Uint8Array(8 + payload.length);
  const view = new DataView(bytes.buffer);
  view.setUint32(0, number, true);
  view.setUint32(4, kind, true);
  bytes.set(payload, 8);
  return bytes;
}

/** The u64 LE of a value. */
function u64(value: bigint | number): Uint8Array {
  const bytes = new Uint8Array(8);
  new DataView(bytes.buffer).setBigUint64(0, BigInt(value), true);
  return bytes;
}

/** A frame of bytes as the engine emits it: the offset, then the bytes. */
function bytesFrame(number: number, offset: bigint | number, data: Uint8Array | string): Uint8Array {
  const payload = typeof data === 'string' ? encode(data) : data;
  const joined = new Uint8Array(8 + payload.length);
  joined.set(u64(offset), 0);
  joined.set(payload, 8);
  return frame(number, FRAME_BYTES, joined);
}

describe('the frames of stream 12', () => {
  it('reads the beginning, the bytes (with their offset), the truncation and the end of a file', () => {
    expect(parseToolFrame(frame(0, FRAME_BEGIN, encode('c.counts')))).toEqual({ number: 0, kind: 'begin', name: 'c.counts' });
    expect(parseToolFrame(bytesFrame(7, 0, new Uint8Array([1, 2, 3])))).toEqual({ number: 7, kind: 'bytes', offset: 0, bytes: new Uint8Array([1, 2, 3]) });
    expect(parseToolFrame(bytesFrame(7, 4096, new Uint8Array([4])))).toEqual({ number: 7, kind: 'bytes', offset: 4096, bytes: new Uint8Array([4]) });
    expect(parseToolFrame(frame(3, FRAME_TRUNCATE, u64(0)))).toEqual({ number: 3, kind: 'truncate', length: 0 });
    expect(parseToolFrame(frame(3, FRAME_TRUNCATE, u64(2 ** 40)))).toEqual({ number: 3, kind: 'truncate', length: 2 ** 40 });
    expect(parseToolFrame(frame(0xffff_ffff, FRAME_END))).toEqual({ number: 0xffff_ffff, kind: 'end' });
    // A name may be any UTF-8 and may hold `/`, and a write of no bytes has a frame of the offset only.
    expect(parseToolFrame(frame(1, FRAME_BEGIN, encode('dir/名前.txt')))).toEqual({ number: 1, kind: 'begin', name: 'dir/名前.txt' });
    expect(parseToolFrame(frame(1, FRAME_BYTES, u64(5)))).toEqual({ number: 1, kind: 'bytes', offset: 5, bytes: new Uint8Array(0) });
  });

  it('reads a frame that is a view into larger memory, and owns a copy of its bytes', () => {
    const memory = new Uint8Array(64);
    memory.set(bytesFrame(2, 12, new Uint8Array([9, 8])), 20);
    const parsed = parseToolFrame(memory.subarray(20, 38));
    expect(parsed).toEqual({ number: 2, kind: 'bytes', offset: 12, bytes: new Uint8Array([9, 8]) });
    const owned = ownedFrame(parsed);
    memory.fill(0);
    expect(owned).toEqual({ number: 2, kind: 'bytes', offset: 12, bytes: new Uint8Array([9, 8]) });
    expect(parsed).toEqual({ number: 2, kind: 'bytes', offset: 12, bytes: new Uint8Array([0, 0]) });
  });

  it('refuses a frame that breaks the ABI', () => {
    expect(() => parseToolFrame(new Uint8Array(7))).toThrow(/7 bytes, fewer than its 8/);
    expect(() => parseToolFrame(frame(0, 4))).toThrow(/kind 4/);
    expect(() => parseToolFrame(frame(0, FRAME_END, new Uint8Array(1)))).toThrow(/end of file 0 .* 1 bytes of payload/);
    expect(() => parseToolFrame(frame(4, FRAME_BEGIN, new Uint8Array([0xff, 0xfe])))).toThrow(/name of file 4 .* not UTF-8/);
    // A frame of bytes holds at least its offset: a frame of 8 or 15 bytes in all has none.
    expect(() => parseToolFrame(frame(1, FRAME_BYTES))).toThrow(/file 1 .* 0 bytes of payload, fewer than their 8 of offset/);
    expect(() => parseToolFrame(frame(1, FRAME_BYTES, new Uint8Array(7)))).toThrow(/7 bytes of payload, fewer than their 8 of offset/);
    // A truncate holds its length and nothing else.
    expect(() => parseToolFrame(frame(1, FRAME_TRUNCATE))).toThrow(/truncate of file 1 .* 0 bytes of payload, not 8/);
    expect(() => parseToolFrame(frame(1, FRAME_TRUNCATE, new Uint8Array(9)))).toThrow(/9 bytes of payload, not 8/);
    // An offset or a length that a number cannot hold exactly.
    const safe = BigInt(Number.MAX_SAFE_INTEGER);
    expect(parseToolFrame(bytesFrame(1, safe, ''))).toMatchObject({ offset: Number.MAX_SAFE_INTEGER });
    expect(() => parseToolFrame(bytesFrame(1, safe + 1n, 'x'))).toThrow(/offset of the bytes of file 1 .* more than 9007199254740991/);
    expect(() => parseToolFrame(frame(2, FRAME_TRUNCATE, u64(2n ** 64n - 1n)))).toThrow(/length of the truncate of file 2 .* more than/);
  });
});

/** A sink that logs what it is given, with a delay in each call when `slow`. */
function loggingSink(log: string[], slow = false): ToolFileSink {
  const pause = () => (slow ? new Promise<void>((resolve) => setTimeout(resolve, 5)) : undefined);
  return {
    write: async (chunk) => {
      log.push(`write ${text(chunk)} begin`);
      await pause();
      log.push(`write ${text(chunk)} end`);
    },
    truncate: (length) => {
      log.push(`truncate ${length}`);
    },
    close: async () => {
      log.push('close begin');
      await pause();
      log.push('close end');
    },
    abort: (reason) => {
      log.push(`abort ${String(reason)}`);
    },
  };
}

describe('the output router of a tool run', () => {
  it('collects what has no sink as Blobs: the streams, and the files in the order of their numbers', async () => {
    const router = new ToolOutputRouter(undefined, () => undefined);
    router.stdout(encode('out1 '));
    router.stderr(encode('err'));
    router.stdout(encode('out2'));
    router.frame({ number: 0, kind: 'begin', name: 'log.txt' });
    router.frame({ number: 1, kind: 'begin', name: 'c.counts' });
    router.frame({ number: 1, kind: 'bytes', offset: 0, bytes: encode('ab') });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('log') });
    router.frame({ number: 1, kind: 'bytes', offset: 2, bytes: encode('cd') });
    // The files end in the other order; two openings of one name are two files.
    router.frame({ number: 1, kind: 'end' });
    router.frame({ number: 2, kind: 'begin', name: 'log.txt' });
    router.frame({ number: 2, kind: 'end' });
    router.frame({ number: 0, kind: 'end' });
    const collected = await router.finish();
    expect(await collected.stdout.text()).toBe('out1 out2');
    expect(await collected.stderr.text()).toBe('err');
    expect(collected.files.map((file) => file.name)).toEqual(['log.txt', 'c.counts', 'log.txt']);
    expect(await Promise.all(collected.files.map((file) => file.file.text()))).toEqual(['log', 'abcd', '']);
  });

  it('folds a large collected stream into its Blob without joining it', async () => {
    const router = new ToolOutputRouter(undefined, () => undefined);
    const chunk = new Uint8Array(BLOB_FOLD_BYTES / 2 + 1).fill(7);
    for (let i = 0; i < 3; i++) router.stdout(chunk.slice());
    router.stdout(encode('end'));
    const { stdout } = await router.finish();
    expect(stdout.size).toBe(3 * chunk.length + 3);
    expect(await stdout.slice(3 * chunk.length).text()).toBe('end');
  });

  it('collects a file that is written at any offset as its exact bytes: append, overwrite before the end, a hole, truncate', async () => {
    const router = new ToolOutputRouter(undefined, () => undefined);
    const at = (number: number, offset: number, data: string): ToolFrame => ({ number, kind: 'bytes', offset, bytes: encode(data) });
    for (const number of [0, 1, 2, 3]) router.frame({ number, kind: 'begin', name: `f${number}` });
    // 0: appends, then an overwrite in the middle and one that runs past the end.
    router.frame(at(0, 0, 'abcdef'));
    router.frame(at(0, 6, 'gh'));
    router.frame(at(0, 2, 'CD'));
    router.frame(at(0, 7, 'HIJ'));
    // 1: a write past the end leaves zero bytes between.
    router.frame(at(1, 0, 'ab'));
    router.frame(at(1, 5, 'f'));
    // 2: a hole at the start of an empty file, and a truncate that cuts, then one that adds zero bytes.
    router.frame(at(2, 3, 'x'));
    router.frame({ number: 2, kind: 'truncate', length: 2 });
    router.frame({ number: 2, kind: 'truncate', length: 4 });
    // 3: a truncate to 0 empties the file; the bytes after it start again from 0.
    router.frame(at(3, 0, 'old bytes'));
    router.frame({ number: 3, kind: 'truncate', length: 0 });
    router.frame(at(3, 0, 'new'));
    router.frame(at(3, 3, ''));
    for (const number of [0, 1, 2, 3]) router.frame({ number, kind: 'end' });
    const { files } = await router.finish();
    const bytes = await Promise.all(files.map(async (file) => new Uint8Array(await file.file.arrayBuffer())));
    expect(Array.from(bytes[0]!)).toEqual([...encode('abCDefgHIJ')]);
    expect(Array.from(bytes[1]!)).toEqual([97, 98, 0, 0, 0, 102]);
    expect(Array.from(bytes[2]!)).toEqual([0, 0, 0, 0]);
    expect(Array.from(bytes[3]!)).toEqual([...encode('new')]);
  });

  it('collects a hole larger than a piece without one array of its size', async () => {
    const router = new ToolOutputRouter(undefined, () => undefined);
    router.frame({ number: 0, kind: 'begin', name: 'sparse' });
    router.frame({ number: 0, kind: 'bytes', offset: 3 * 1024 * 1024 + 5, bytes: encode('end') });
    router.frame({ number: 0, kind: 'end' });
    const { files } = await router.finish();
    const blob = files[0]!.file;
    expect(blob.size).toBe(3 * 1024 * 1024 + 8);
    expect(await blob.slice(3 * 1024 * 1024).text()).toBe('\0\0\0\0\0end');
    expect(new Uint8Array(await blob.slice(0, 1000).arrayBuffer()).every((byte) => byte === 0)).toBe(true);
  });

  it('gives the sink the offsets and the truncations as they come', async () => {
    const calls: string[] = [];
    const router = new ToolOutputRouter(
      {
        onFile: () => ({
          write: (chunk, offset) => void calls.push(`write ${text(chunk)}@${offset}`),
          truncate: (length) => void calls.push(`truncate ${length}`),
          close: () => void calls.push('close'),
        }),
      },
      () => undefined,
    );
    router.frame({ number: 0, kind: 'begin', name: 'x' });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('log') });
    router.frame({ number: 0, kind: 'truncate', length: 0 });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('counts') });
    router.frame({ number: 0, kind: 'bytes', offset: 9, bytes: encode('after a hole') });
    router.frame({ number: 0, kind: 'end' });
    await router.finish();
    expect(calls).toEqual(['write log@0', 'truncate 0', 'write counts@0', 'write after a hole@9', 'close']);
  });

  it('takes the credit of each chunk and frame once it is handled, also those dropped after a failure', async () => {
    const taken: number[] = [];
    const router = new ToolOutputRouter(
      {
        onFile: () => ({
          write: (chunk) => {
            if (text(chunk) === 'bad') throw new Error('disk full');
          },
          truncate: () => undefined,
          close: () => undefined,
        }),
      },
      () => undefined,
      { take: (bytes) => void taken.push(bytes) },
    );
    router.stdout(encode('abcd'));
    router.frame({ number: 0, kind: 'begin', name: 'f' });
    router.directoryFrame({ number: 0, kind: 'begin' });
    router.directoryFrame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('ACGTA') });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('bad') });
    router.frame({ number: 0, kind: 'bytes', offset: 3, bytes: encode('later!') });
    router.directoryFrame({ number: 0, kind: 'bytes', offset: 5, bytes: encode('ACGTACGT') });
    router.stderr(encode('xy'));
    await expect(router.finish()).rejects.toThrow('disk full');
    expect(taken.filter((bytes) => bytes !== 0)).toEqual([4, 5, 3, 6, 8, 2]);
  });

  it('gives a stream with a sink to the sink, in order and one call at a time, and keeps nothing of it', async () => {
    const log: string[] = [];
    const router = new ToolOutputRouter(
      {
        onStdout: async (chunk) => {
          log.push(`stdout ${text(chunk)}`);
          await new Promise((resolve) => setTimeout(resolve, 5));
        },
        onStderr: (chunk) => void log.push(`stderr ${text(chunk)}`),
        onFile: (name) => {
          log.push(`open ${name}`);
          return loggingSink(log, true);
        },
      },
      () => undefined,
    );
    router.stdout(encode('a'));
    router.stderr(encode('b'));
    router.frame({ number: 0, kind: 'begin', name: 'f' });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('x') });
    router.stdout(encode('c'));
    router.frame({ number: 0, kind: 'bytes', offset: 1, bytes: encode('y') });
    router.frame({ number: 0, kind: 'end' });
    const collected = await router.finish();
    expect(log).toEqual([
      'stdout a', 'stderr b', 'open f', 'write x begin', 'write x end', 'stdout c', 'write y begin', 'write y end', 'close begin', 'close end',
    ]);
    expect(collected.stdout.size).toBe(0);
    expect(collected.stderr.size).toBe(0);
    expect(collected.files).toEqual([]);
  });

  it('collects the file that its sink declines, and streams the others', async () => {
    const log: string[] = [];
    const router = new ToolOutputRouter({ onFile: (name) => (name === 'big' ? loggingSink(log) : undefined) }, () => undefined);
    router.frame({ number: 0, kind: 'begin', name: 'big' });
    router.frame({ number: 1, kind: 'begin', name: 'small' });
    router.frame({ number: 1, kind: 'bytes', offset: 0, bytes: encode('s') });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('B') });
    router.frame({ number: 0, kind: 'end' });
    router.frame({ number: 1, kind: 'end' });
    const { files } = await router.finish();
    expect(files.map((file) => file.name)).toEqual(['small']);
    expect(log).toEqual(['write B begin', 'write B end', 'close begin', 'close end']);
  });

  it("fails with a sink's error: it drops what is queued, tells the open files, and says so once", async () => {
    const log: string[] = [];
    const failed = vi.fn();
    const router = new ToolOutputRouter(
      {
        onFile: () => ({
          ...loggingSink(log),
          write: (chunk) => {
            if (text(chunk) === 'bad') throw new Error('disk full');
          },
        }),
      },
      failed,
    );
    router.frame({ number: 0, kind: 'begin', name: 'f' });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('bad') });
    router.frame({ number: 0, kind: 'bytes', offset: 3, bytes: encode('later') });
    router.frame({ number: 0, kind: 'end' });
    await expect(router.finish()).rejects.toThrow('disk full');
    expect(failed).toHaveBeenCalledTimes(1);
    expect(log).toEqual(['abort Error: disk full']);
  });

  it('fails for frames that no run sends: a file twice, an unknown file, bytes after the end, a file left open', async () => {
    const run = async (frames: ToolFrame[]) => {
      const router = new ToolOutputRouter(undefined, () => undefined);
      for (const next of frames) router.frame(next);
      return router.finish();
    };
    const begin = (number: number): ToolFrame => ({ number, kind: 'begin', name: 'f' });
    await expect(run([begin(0), begin(0)])).rejects.toThrow(/began its file 0 twice/);
    await expect(run([{ number: 3, kind: 'end' }])).rejects.toThrow(/file 3, which it did not begin/);
    await expect(run([begin(0), { number: 0, kind: 'end' }, { number: 0, kind: 'bytes', offset: 0, bytes: encode('x') }])).rejects.toThrow(/after its end/);
    await expect(run([begin(0)])).rejects.toThrow(/file 0 \(f\) still open/);
  });

  /** The frames of a run's directory: a file that is cut, one that the run removes, and one that it writes at an offset. */
  const directoryFrames: DirectoryFrame[] = [
    { number: 0, kind: 'begin' },
    { number: 0, kind: 'bytes', offset: 0, bytes: encode('abcdef') },
    { number: 1, kind: 'begin' },
    { number: 1, kind: 'bytes', offset: 0, bytes: encode('gone') },
    { number: 0, kind: 'truncate', length: 4 },
    { number: 1, kind: 'drop' },
    { number: 2, kind: 'begin' },
    { number: 2, kind: 'bytes', offset: 0, bytes: encode('12345678') },
    { number: 2, kind: 'bytes', offset: 2, bytes: encode('XY') },
    { number: 2, kind: 'end', name: 'db.nin' },
    { number: 0, kind: 'end', name: 'db.nsq' },
  ];

  it('gives the files of the directory to `onDirectoryFile` as their bytes come, each with its name at its end or a drop', async () => {
    const log: string[] = [];
    let opened = 0;
    const onFile = vi.fn();
    const router = new ToolOutputRouter(
      {
        onFile,
        onDirectoryFile: () => {
          const id = opened++;
          return {
            write: (chunk, offset) => void log.push(`${id} write ${text(chunk)} at ${offset}`),
            truncate: (length) => void log.push(`${id} truncate ${length}`),
            close: (name) => void log.push(`${id} close ${name}`),
            drop: () => void log.push(`${id} drop`),
            abort: () => void log.push(`${id} abort`),
          };
        },
      },
      () => undefined,
    );
    for (const next of directoryFrames) router.directoryFrame(next);
    expect((await router.finish()).files).toEqual([]);
    expect(onFile).not.toHaveBeenCalled();
    expect(log).toEqual(['0 write abcdef at 0', '1 write gone at 0', '0 truncate 4', '1 drop', '2 write 12345678 at 0', '2 write XY at 2', '2 close db.nin', '0 close db.nsq']);
  });

  it('without it, offers each file of the directory to `onFile` when its name comes, and collects those that it declines', async () => {
    const log: string[] = [];
    const router = new ToolOutputRouter({ onFile: (name) => (name === 'db.nsq' ? loggingSink(log) : undefined) }, () => undefined);
    // A file of stream 12 with a number that a file of the directory has too.
    router.frame({ number: 0, kind: 'begin', name: 'out.txt' });
    for (const next of directoryFrames) router.directoryFrame(next);
    router.frame({ number: 0, kind: 'end' });
    const { files } = await router.finish();
    expect(await Promise.all(files.map(async ({ name, file }) => [name, await file.text()]))).toEqual([
      ['out.txt', ''],
      ['db.nin', '12XY5678'],
    ]);
    expect(log).toEqual(['write abcd begin', 'write abcd end', 'close begin', 'close end']);
  });

  it('fails when a sink of the directory fails, tells the open ones, and fails for a file without its name and for unknown ones', async () => {
    const log: string[] = [];
    const failed = vi.fn();
    const sink = (name: string, write: () => void) => ({
      write,
      truncate: () => undefined,
      close: () => void log.push(`${name} close`),
      drop: () => void log.push(`${name} drop`),
      abort: (reason: unknown) => void log.push(`${name} ${String(reason)}`),
    });
    const sinks = [
      sink('a', () => undefined),
      sink('b', () => {
        throw new Error('disk full');
      }),
    ];
    const router = new ToolOutputRouter({ onDirectoryFile: () => sinks.shift()! }, failed);
    for (const number of [0, 1]) router.directoryFrame({ number, kind: 'begin' });
    router.directoryFrame({ number: 1, kind: 'bytes', offset: 0, bytes: encode('x') });
    router.directoryFrame({ number: 0, kind: 'end', name: 'late' });
    await expect(router.finish()).rejects.toThrow('disk full');
    expect(failed).toHaveBeenCalledTimes(1);
    expect(log).toEqual(['a Error: disk full', 'b Error: disk full']);

    const run = (frames: DirectoryFrame[]) => {
      const other = new ToolOutputRouter(undefined, () => undefined);
      for (const next of frames) other.directoryFrame(next);
      return other.finish();
    };
    await expect(run([{ number: 0, kind: 'begin' }])).rejects.toThrow(/without the name of file 0 of its directory/);
    await expect(run([{ number: 0, kind: 'begin' }, { number: 0, kind: 'begin' }])).rejects.toThrow(/began file 0 of its directory twice/);
    await expect(run([{ number: 7, kind: 'drop' }])).rejects.toThrow(/file 7 of its directory, which is not open/);
  });

  it("fails with the error of an `onFile` sink that a file of the directory was offered to, and tells it", async () => {
    const log: string[] = [];
    const router = new ToolOutputRouter(
      {
        onFile: () => ({
          ...loggingSink(log),
          write: () => {
            throw new Error('disk full');
          },
        }),
      },
      () => undefined,
    );
    for (const next of directoryFrames) router.directoryFrame(next);
    await expect(router.finish()).rejects.toThrow('disk full');
    expect(log).toEqual(['abort Error: disk full']);
  });

  it.each([
    ['a write', 2],
    ['the last write', 3],
  ])('aborts while `onFile` takes a collected file of the directory (in %s): no write or close comes after it, and the sink hears the reason', async (_, during) => {
    const log: string[] = [];
    let release!: () => void;
    const held = new Promise<void>((resolve) => (release = resolve));
    let writes = 0;
    const sink: ToolFileSink = {
      write: async (chunk, offset) => {
        log.push(`write ${chunk.length} at ${offset}`);
        if (++writes === during) await held;
      },
      truncate: () => undefined,
      close: () => void log.push('close'),
      abort: (reason) => void log.push(`abort ${String(reason)}`),
    };
    const router = new ToolOutputRouter({ onFile: () => sink }, () => undefined);
    const piece = 1024 * 1024;
    router.directoryFrame({ number: 0, kind: 'begin' });
    router.directoryFrame({ number: 0, kind: 'bytes', offset: 0, bytes: new Uint8Array(3 * piece) });
    router.directoryFrame({ number: 0, kind: 'end', name: 'db.nsq' });
    await vi.waitFor(() => expect(log).toHaveLength(during));
    const aborted = router.abort('cancelled');
    release();
    await aborted;
    expect(log).toEqual([...[0, 1, 2].slice(0, during).map((i) => `write ${piece} at ${i * piece}`), 'abort cancelled']);
    await expect(router.finish()).rejects.toBe('cancelled');
  });

  it('aborts: the sinks of open files hear the reason, and what is queued is dropped', async () => {
    const log: string[] = [];
    const router = new ToolOutputRouter({ onFile: () => loggingSink(log, true) }, () => undefined);
    router.frame({ number: 0, kind: 'begin', name: 'f' });
    router.frame({ number: 0, kind: 'bytes', offset: 0, bytes: encode('x') });
    await vi.waitFor(() => expect(log).toEqual(['write x begin', 'write x end']));
    const aborted = router.abort('cancelled');
    router.frame({ number: 0, kind: 'bytes', offset: 1, bytes: encode('y') });
    await aborted;
    expect(log).toEqual(['write x begin', 'write x end', 'abort cancelled']);
    await expect(router.finish()).rejects.toBe('cancelled');
  });
});

// --- ReactorAbi over a fake engine -----------------------------------------------------------------------------------

type Emit = (stream: number, bytes: Uint8Array) => void;

/** A fake engine whose `losat_web2_tool` and `losat_web2_validate` run the given scripts, and log their argv. */
function fakeEngine(options: { tool?: (emit: Emit, argv: string[]) => number; validate?: (emit: Emit, argv: string[]) => number; error?: string } = {}) {
  const memory = new WebAssembly.Memory({ initial: 8 });
  const log: string[] = [];
  const ref: { abi?: ReactorAbi } = {};
  let next = 4096;
  const emit: Emit = (stream, bytes) => {
    new Uint8Array(memory.buffer, 100_000, bytes.length).set(bytes);
    ref.abi!.emit(stream, 100_000, bytes.length);
  };
  // The adapter's reading of an argv (web/adapter/src/lib.rs `words`): NUL-separated words, the empty one after the last NUL dropped.
  const argvOf = (ptr: number, len: number) => {
    const words = text(new Uint8Array(memory.buffer, ptr, len).slice()).split('\0');
    if (words.at(-1) === '') words.pop();
    return words;
  };
  const exports = {
    memory,
    losat_web2_abi_version: () => ABI_VERSION,
    losat_web2_alloc: (len: number) => {
      const ptr = next;
      next += len;
      return ptr;
    },
    losat_web2_dealloc: () => 0,
    losat_web2_last_error_ptr: () => {
      const bytes = encode(options.error ?? '');
      new Uint8Array(memory.buffer, 90_000, bytes.length).set(bytes);
      return 90_000;
    },
    losat_web2_last_error_len: () => encode(options.error ?? '').length,
    losat_web2_tool: (ptr: number, len: number) => {
      const argv = argvOf(ptr, len);
      log.push(`tool ${argv.join(' ')}`);
      return options.tool?.(emit, argv) ?? 0;
    },
    losat_web2_validate: (ptr: number, len: number) => {
      const argv = argvOf(ptr, len);
      log.push(`validate ${argv.join(' ')}`);
      return options.validate?.(emit, argv) ?? 0;
    },
  };
  const abi = new ReactorAbi(exports as unknown as AbiExports);
  ref.abi = abi;
  return { abi, log };
}

describe('ReactorAbi.tool and validateTool', () => {
  it('speaks ABI version 25 and the module check wants losat_web2_tool', () => {
    expect(ABI_VERSION).toBe(25);
    expect(ABI_EXPORTS).toContain('losat_web2_tool');
  });

  it('hands streams 11, 3 and 12 to the callbacks as each emit arrives, and returns the status of stream 2', () => {
    const calls: string[] = [];
    const { abi, log } = fakeEngine({
      tool: (emit) => {
        emit(11, encode('out'));
        emit(12, frame(0, FRAME_BEGIN, encode('log.txt')));
        emit(3, encode('err'));
        emit(12, frame(1, FRAME_BEGIN, encode('c.counts')));
        emit(12, bytesFrame(1, 0, 'abc'));
        emit(12, bytesFrame(0, 0, 'L'));
        emit(12, frame(1, FRAME_END));
        emit(12, frame(0, FRAME_END));
        emit(2, encode('{"status":3}'));
        return 0;
      },
    });
    const kept: Uint8Array[] = [];
    const status = abi.tool(['windowmasker', '-mk_counts', '-in', 'x.fa'], {
      stdout: (bytes) => calls.push(`stdout ${text(bytes)}`),
      stderr: (bytes) => calls.push(`stderr ${text(bytes)}`),
      file: (parsed) => {
        if (parsed.kind === 'bytes') kept.push(parsed.bytes);
        calls.push(`file ${parsed.number} ${parsed.kind}${parsed.kind === 'begin' ? ` ${parsed.name}` : parsed.kind === 'bytes' ? `@${parsed.offset} ${text(parsed.bytes)}` : ''}`);
      },
    });
    expect(status).toBe(3);
    expect(log).toEqual(['tool windowmasker -mk_counts -in x.fa']);
    // Each call came as the engine emitted it, in order, and the status stream 2 is not a callback's.
    expect(calls).toEqual([
      'stdout out',
      'file 0 begin log.txt',
      'stderr err',
      'file 1 begin c.counts',
      'file 1 bytes@0 abc',
      'file 0 bytes@0 L',
      'file 1 end',
      'file 0 end',
    ]);
    expect(kept).toHaveLength(2);
  });

  it('keeps nothing of the streams, and keeps no sink after the call', () => {
    const { abi } = fakeEngine({
      tool: (emit) => {
        emit(11, encode('out'));
        emit(2, encode('{"status":0}'));
        return 0;
      },
    });
    let seen = 0;
    abi.tool(['windowmasker'], { stdout: () => seen++, stderr: () => seen++, file: () => seen++ });
    expect(seen).toBe(1);
    // An emit after the run reaches no callback.
    expect(() => abi.emit(11, 0, 0)).not.toThrow();
    expect(seen).toBe(1);
  });

  it("throws the engine's message for a name that is not a tool, and for a run that sent no status", () => {
    const refused = fakeEngine({ tool: () => -1, error: 'blastp is not available in the browser (ABI v2)' });
    expect(() => refused.abi.tool(['blastp'], { stdout: () => undefined, stderr: () => undefined, file: () => undefined })).toThrow(EngineCallError);
    expect(() => refused.abi.tool(['blastp'], { stdout: () => undefined, stderr: () => undefined, file: () => undefined })).toThrow(
      'blastp is not available in the browser (ABI v2)',
    );
    const none = { stdout: () => undefined, stderr: () => undefined, file: () => undefined };
    expect(() => fakeEngine({ tool: () => 0 }).abi.tool(['windowmasker'], none)).toThrow('the engine sent no response');
    const noStatus = fakeEngine({ tool: (emit) => (emit(2, encode('{"files":1}')), 0) });
    expect(() => noStatus.abi.tool(['windowmasker'], none)).toThrow(/no exit status/);
  });

  it('validates the words of a tool: valid, or the command line\'s text; no response is read', () => {
    const valid = fakeEngine();
    expect(valid.abi.validateTool(['windowmasker', '-mk_counts', '-in', 'x.fa'])).toEqual({ ok: true });
    expect(valid.log).toEqual(['validate windowmasker -mk_counts -in x.fa']);
    // `validate` of a search reads a response; for a tool's argv the engine emits none, and the call does not wait for one.
    const refused = fakeEngine({ validate: () => -1, error: "USAGE\n====\nError: one of '-mk_counts', '-convert' or '-ustat <stat_file>' must be specified" });
    expect(refused.abi.validateTool(['windowmasker', '-in', 'x.fa'])).toEqual({
      ok: false,
      message: "USAGE\n====\nError: one of '-mk_counts', '-convert' or '-ustat <stat_file>' must be specified",
    });
  });

  it('reads data_loaders and optional parse_deflines from validate and passes FastaReader.parseDeflines to scan_begin and register', async () => {
    const valid = fakeEngine({
      validate: (emit) => {
        emit(2, encode('{"data_loaders":true,"parse_deflines":true}'));
        return 0;
      },
    });
    expect(valid.abi.validate(['blastp', '-parse_deflines'])).toEqual({ ok: true, dataLoaders: true, parseDeflines: true });
    const refused = fakeEngine({
      validate: (emit) => {
        emit(2, encode('{"data_loaders":false,"parse_deflines":true}'));
        return -1;
      },
      error: 'bad option',
    });
    expect(refused.abi.validate(['blastp', '-parse_deflines', '-evalue', '0'])).toEqual({
      ok: false,
      message: 'bad option',
      dataLoaders: false,
      parseDeflines: true,
    });
    // Finding 3: when parse_deflines is omitted from *validation* (unparseable argv), validate
    // omits parseDeflines so the host keeps its previous value.
    const unparsed = fakeEngine({
      validate: (emit) => {
        emit(2, encode('{"data_loaders":true}'));
        return -1;
      },
      error: 'Value is missing',
    });
    const unparsedResult = unparsed.abi.validate(['blastp', '-parse_deflines', '-evalue']);
    expect(unparsedResult).toEqual({ ok: false, message: 'Value is missing', dataLoaders: true });
    expect('parseDeflines' in unparsedResult).toBe(false);

    const scanCalls: Array<readonly [string, number, number, number]> = [];
    const registerCalls: Array<readonly [string, number, number, number, number]> = [];
    const memory = new WebAssembly.Memory({ initial: 2 });
    let next = 4096;
    const ref: { abi?: ReactorAbi } = {};
    const abi = new ReactorAbi({
      memory,
      losat_web2_abi_version: () => ABI_VERSION,
      losat_web2_alloc: (len: number) => {
        const ptr = next;
        next += len;
        return ptr;
      },
      losat_web2_dealloc: () => 0,
      losat_web2_last_error_ptr: () => 0,
      losat_web2_last_error_len: () => 0,
      losat_web2_scan_begin: (ptr: number, len: number, role: number, dataLoaders: number, parseDeflines: number) => {
        const program = text(new Uint8Array(memory.buffer, ptr, len).slice());
        scanCalls.push([program, role, dataLoaders, parseDeflines]);
        return scanCalls.length;
      },
      losat_web2_register: (ptr: number, len: number, role: number, dataLoaders: number, parseDeflines: number, bLen: number) => {
        const program = text(new Uint8Array(memory.buffer, ptr, len).slice());
        registerCalls.push([program, role, dataLoaders, parseDeflines, bLen]);
        const outPtr = next;
        next += 1000;
        send(memory, outPtr, ref.abi!.emit, answer('{"handle":1,"record_count":1}', keyFrames([{ id: 's', length: 6 }])));
        return registerCalls.length;
      },
      losat_web2_release: () => 0,
    } as unknown as AbiExports);
    ref.abi = abi;
    expect(abi.scanBegin({ program: 'blastp', role: 'subject', dataLoaders: true, parseDeflines: false })).toBe(1);
    expect(abi.scanBegin({ program: 'blastn', role: 'query', dataLoaders: false, parseDeflines: true })).toBe(2);
    expect(scanCalls).toEqual([
      ['blastp', 1, 1, 0],
      ['blastn', 0, 0, 1],
    ]);
    // Finding 2: ReactorInputChecker passes reader.parseDeflines through abi.register.
    const checker = new ReactorInputChecker(async () => abi);
    const bytes = encode('>s\nACGTAC\n');
    expect(await checker.check({ program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false }, bytes)).toEqual({
      ok: true,
      records: recordKeys([{ id: 's', length: 6 }]),
    });
    expect(await checker.check({ program: 'blastn', role: 'subject', dataLoaders: false, parseDeflines: true }, bytes)).toEqual({
      ok: true,
      records: recordKeys([{ id: 's', length: 6 }]),
    });
    expect(registerCalls).toEqual([
      ['blastn', 1, 1, 0, bytes.length],
      ['blastn', 1, 0, 1, bytes.length],
    ]);
  });
});

// --- the Gateway with a fake Engine worker ----------------------------------------------------------------------------

class FakeWorker {
  readonly posted: EngineCommand[] = [];
  terminated = false;
  onmessage: ((event: MessageEvent<EngineEvent>) => void) | null = null;
  onerror: ((event: ErrorEvent) => void) | null = null;
  onmessageerror: (() => void) | null = null;

  postMessage(command: EngineCommand): void {
    this.posted.push(command);
  }

  terminate(): void {
    this.terminated = true;
  }

  get tools(): WorkerTool[] {
    return this.posted.filter((command): command is WorkerTool => command.type === 'tool');
  }

  get validations(): WorkerToolValidate[] {
    return this.posted.filter((command): command is WorkerToolValidate => command.type === 'tool-validate');
  }

  get generation(): number {
    return this.posted.find((command) => command.type === 'init')!.generation;
  }

  send(event: EngineEvent): void {
    this.onmessage?.({ data: event } as MessageEvent<EngineEvent>);
  }
}

const ASSETS = {
  serial: { url: '/serial.wasm', sha256: 'a'.repeat(64), size: 1, artifactSha256: 'a'.repeat(64) },
  threads: { url: '/threads.wasm', sha256: 'b'.repeat(64), size: 1, artifactSha256: 'c'.repeat(64), transform: 'shared-memory guard' },
};

function setup(threadsLoaded: Promise<void> = Promise.resolve()) {
  const workers: FakeWorker[] = [];
  const engine = new WasmEngine({
    assets: ASSETS,
    control: {
      describe: () => Promise.reject(new Error('unused')),
      start: () => Promise.reject(new Error('unused')),
      validate: () => Promise.reject(new Error('unused')),
      strategyInputs: () => Promise.reject(new Error('unused')),
    },
    hardwareConcurrency: 8,
    createWorker: () => {
      const worker = new FakeWorker();
      workers.push(worker);
      return worker as unknown as Worker;
    },
    loadModule: async (module) => {
      if (module === 'threads') await threadsLoaded;
      return { asset: ASSETS[module] };
    },
  });
  return { engine, workers };
}

const MEMORY = { linearBytesBefore: 1, linearBytesAfter: 2, instanceRuns: 1 };

/** Starts a tool run and waits until the worker has the command. */
async function started(engine: WasmEngine, workers: FakeWorker[], ...args: Parameters<WasmEngine['runTool']>) {
  const promise = engine.runTool(...args);
  await vi.waitFor(() => expect(workers[0]?.tools).toHaveLength(1));
  const worker = workers[0]!;
  const { runId, generation } = worker.tools[0]!;
  return {
    promise,
    worker,
    chunk: (stream: 'stdout' | 'stderr', value: string) => worker.send({ type: 'tool-chunk', generation, runId, stream, bytes: encode(value) }),
    file: (parsed: ToolFrame) => worker.send({ type: 'tool-file', generation, runId, frame: parsed }),
    directoryFile: (parsed: DirectoryFrame) => worker.send({ type: 'tool-directory-file', generation, runId, frame: parsed }),
    done: (status: number) => worker.send({ type: 'tool-done', generation, runId, result: { status, memory: MEMORY } }),
    fail: (message: string, stopped = false) =>
      worker.send({ type: 'done', generation, runId, ok: false, error: { name: 'EngineCallError', message, ...(stopped ? { stopped: true } : {}) } }),
  };
}

describe('WasmEngine.runTool', () => {
  it('posts the argv and the directory to the worker, and resolves with the status and the collected streams', async () => {
    const { engine, workers } = setup();
    const file = new Blob(['>x\nACGT\n']);
    const run = await started(engine, workers, ['windowmasker', '-mk_counts', '-in', 'x.fa', '-out', 'c.counts'], { directory: [{ name: 'x.fa', file }] });
    expect(run.worker.tools[0]).toMatchObject({ type: 'tool', argv: ['windowmasker', '-mk_counts', '-in', 'x.fa', '-out', 'c.counts'], files: [{ name: 'x.fa', file }] });
    run.chunk('stdout', 'hello ');
    run.chunk('stderr', 'warn');
    run.file({ number: 0, kind: 'begin', name: 'c.counts' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('12') });
    run.chunk('stdout', 'world');
    run.file({ number: 0, kind: 'bytes', offset: 2, bytes: encode('34') });
    run.file({ number: 0, kind: 'end' });
    run.done(0);
    const result = await run.promise;
    expect(result.status).toBe(0);
    expect(await result.stdout.text()).toBe('hello world');
    expect(await result.stderr.text()).toBe('warn');
    expect(result.files.map((collected) => collected.name)).toEqual(['c.counts']);
    expect(await result.files[0]!.file.text()).toBe('1234');
  });

  it("takes the files of the run's directory from the worker while the run goes on, with the credit of their bytes, and has them in the result", async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['makeblastdb', '-in', 'x.fa', '-dbtype', 'nucl', '-out', 'db']);
    // The bytes that the worker has posted, as it counts them before each post (tool-posts.ts).
    const cells = new Int32Array(run.worker.tools[0]!.credit!);
    cells[0] = 10;
    run.directoryFile({ number: 0, kind: 'begin' });
    run.directoryFile({ number: 0, kind: 'bytes', offset: 0, bytes: encode('ACGT') });
    run.directoryFile({ number: 0, kind: 'bytes', offset: 4, bytes: encode('ACG') });
    await vi.waitFor(() => expect(cells[0]).toBe(3));
    run.directoryFile({ number: 1, kind: 'begin' });
    run.directoryFile({ number: 1, kind: 'bytes', offset: 0, bytes: encode('idx') });
    run.directoryFile({ number: 1, kind: 'end', name: 'db.nin' });
    run.directoryFile({ number: 0, kind: 'end', name: 'db.nsq' });
    await vi.waitFor(() => expect(cells[0]).toBe(0));
    run.done(0);
    const { status, files } = await run.promise;
    expect(status).toBe(0);
    expect(await Promise.all(files.map(async ({ name, file }) => [name, await file.text()]))).toEqual([
      ['db.nin', 'idx'],
      ['db.nsq', 'ACGTACG'],
    ]);
  });

  it('gives each file chunk to its sink before the result: the run does not resolve until the sinks have taken everything', async () => {
    const { engine, workers } = setup();
    const log: string[] = [];
    let release!: () => void;
    const gate = new Promise<void>((resolve) => (release = resolve));
    const run = await started(engine, workers, ['windowmasker', '-mk_counts'], {
      sinks: {
        onStdout: (chunk) => void log.push(`stdout ${text(chunk)}`),
        onFile: (name) => {
          log.push(`open ${name}`);
          return {
            truncate: () => undefined,
            write: async (chunk) => {
              // The first write is slow: the next frames wait for it, and the result for them all.
              if (log.filter((entry) => entry.startsWith('write')).length === 0) await gate;
              log.push(`write ${text(chunk)}`);
            },
            close: () => void log.push('close'),
          };
        },
      },
    });
    let resolved = false;
    void run.promise.then(() => (resolved = true));
    run.file({ number: 0, kind: 'begin', name: 'c.counts' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('ab') });
    run.chunk('stdout', 'o');
    run.file({ number: 0, kind: 'bytes', offset: 2, bytes: encode('cd') });
    run.file({ number: 0, kind: 'end' });
    run.done(0);
    await vi.waitFor(() => expect(log).toEqual(['open c.counts']));
    expect(resolved).toBe(false);
    release();
    const result = await run.promise;
    expect(log).toEqual(['open c.counts', 'write ab', 'stdout o', 'write cd', 'close']);
    // What a sink took is not in the result.
    expect(result.files).toEqual([]);
    expect(result.stdout.size).toBe(0);
    expect(await result.stderr.text()).toBe('');
  });

  it('shows two writes at the sink while the run has no result yet', async () => {
    const { engine, workers } = setup();
    const writes: string[] = [];
    const run = await started(engine, workers, ['windowmasker', '-mk_counts'], {
      sinks: { onFile: () => ({ write: (chunk) => void writes.push(text(chunk)), truncate: () => undefined, close: () => undefined }) },
    });
    let resolved = false;
    void run.promise.then(() => (resolved = true));
    run.file({ number: 0, kind: 'begin', name: 'f' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('one') });
    run.file({ number: 0, kind: 'bytes', offset: 3, bytes: encode('two') });
    run.file({ number: 0, kind: 'end' });
    await vi.waitFor(() => expect(writes).toEqual(['one', 'two']));
    expect(resolved).toBe(false);
    run.done(3);
    expect((await run.promise).status).toBe(3);
  });

  it('runs one at a time, a search included', async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['windowmasker']);
    await expect(engine.runTool(['windowmasker'])).rejects.toThrow('the engine runs one search at a time');
    run.done(0);
    await run.promise;
    // The next run is free.
    const next = engine.runTool(['windowmasker']);
    await vi.waitFor(() => expect(workers[0]!.tools).toHaveLength(2));
    const second = workers[0]!.tools[1]!;
    workers[0]!.send({ type: 'tool-done', generation: second.generation, runId: second.runId, result: { status: 1, memory: MEMORY } });
    expect((await next).status).toBe(1);
  });

  it("rejects with the engine's error (a name that is not a tool) and keeps the worker; the next run is free", async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['blastp']);
    run.fail('blastp is not available in the browser (ABI v2)');
    await expect(run.promise).rejects.toThrow('blastp is not available in the browser (ABI v2)');
    expect(run.worker.terminated).toBe(false);
    const next = engine.runTool(['windowmasker']);
    await vi.waitFor(() => expect(workers[0]!.tools).toHaveLength(2));
    const command = workers[0]!.tools[1]!;
    workers[0]!.send({ type: 'tool-done', generation: command.generation, runId: command.runId, result: { status: 0, memory: MEMORY } });
    expect((await next).status).toBe(0);
  });

  it('ends the worker of an instance that stopped', async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['windowmasker']);
    run.fail('The engine stopped: unreachable', true);
    await expect(run.promise).rejects.toThrow('The engine stopped: unreachable');
    expect(run.worker.terminated).toBe(true);
  });

  it('cancels with a signal: the run rejects, the worker ends, and the sinks of open files hear it', async () => {
    const { engine, workers } = setup();
    const controller = new AbortController();
    const log: string[] = [];
    const run = await started(engine, workers, ['windowmasker', '-mk_counts'], {
      signal: controller.signal,
      sinks: { onFile: () => loggingSink(log) },
    });
    run.file({ number: 0, kind: 'begin', name: 'f' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('x') });
    await vi.waitFor(() => expect(log).toEqual(['write x begin', 'write x end']));
    controller.abort();
    await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
    expect(run.worker.terminated).toBe(true);
    await vi.waitFor(() => expect(log).toHaveLength(3));
    expect(log[2]).toMatch(/^abort RunCancelledError/);
  });

  it('rejects at once for a signal that is already aborted', async () => {
    const { engine } = setup();
    await expect(engine.runTool(['windowmasker'], { signal: AbortSignal.abort() })).rejects.toBeInstanceOf(RunCancelledError);
  });

  it("ends the run with a sink's error: the worker ends, and the error is the sink's", async () => {
    const { engine, workers } = setup();
    const log: string[] = [];
    const run = await started(engine, workers, ['windowmasker', '-mk_counts'], {
      sinks: {
        onFile: () => ({
          ...loggingSink(log),
          write: () => {
            throw new Error('the file cannot be written');
          },
        }),
      },
    });
    run.file({ number: 0, kind: 'begin', name: 'f' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('x') });
    await expect(run.promise).rejects.toThrow('the file cannot be written');
    expect(run.worker.terminated).toBe(true);
    expect(log).toEqual(['abort Error: the file cannot be written']);
  });

  it('fails when the worker stops, and a later run starts a new worker', async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['windowmasker']);
    run.worker.send({ type: 'started', generation: run.worker.generation });
    run.worker.onerror?.({ preventDefault: () => undefined, message: 'boom' } as unknown as ErrorEvent);
    await expect(run.promise).rejects.toThrow('boom');
    const next = engine.runTool(['windowmasker']);
    await vi.waitFor(() => expect(workers).toHaveLength(2));
    await vi.waitFor(() => expect(workers[1]!.tools).toHaveLength(1));
    const command = workers[1]!.tools[0]!;
    workers[1]!.send({ type: 'tool-done', generation: command.generation, runId: command.runId, result: { status: 0, memory: MEMORY } });
    expect((await next).status).toBe(0);
  });

  it('renews the runtime before the next run when the memory that the tool left is over the limit', async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['windowmasker']);
    run.worker.send({
      type: 'tool-done',
      generation: run.worker.generation,
      runId: run.worker.tools[0]!.runId,
      result: { status: 0, memory: { linearBytesBefore: 0, linearBytesAfter: 2 ** 32, instanceRuns: 1 } },
    });
    await run.promise;
    void engine.runTool(['windowmasker']);
    await vi.waitFor(() => expect(workers).toHaveLength(2));
    expect(workers[0]!.terminated).toBe(true);
  });

  it('is an EngineGateway that also runs tools', () => {
    const { engine } = setup();
    const gateway: EngineGateway = engine;
    expect(gateway).toBe(engine);
  });

  it('gives the sink a write before the file ends and before the result arrives (the worker is driven step by step)', async () => {
    const { engine, workers } = setup();
    const log: string[] = [];
    const run = await started(engine, workers, ['windowmasker', '-mk_counts'], {
      sinks: {
        onFile: (name) => {
          log.push(`open ${name}`);
          return {
            write: (chunk, offset) => void log.push(`write ${text(chunk)} at ${offset}`),
            truncate: (length) => void log.push(`truncate ${length}`),
            close: () => void log.push('close'),
          };
        },
      },
    });
    let resolved = false;
    void run.promise.then(() => (resolved = true));
    run.file({ number: 0, kind: 'begin', name: 'sub/out' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('one') });
    // The first bytes are at the sink while the file is open: no end frame and no result has come.
    await vi.waitFor(() => expect(log).toEqual(['open sub/out', 'write one at 0']));
    run.file({ number: 0, kind: 'truncate', length: 1 });
    run.file({ number: 0, kind: 'bytes', offset: 1, bytes: encode('two') });
    await vi.waitFor(() => expect(log).toEqual(['open sub/out', 'write one at 0', 'truncate 1', 'write two at 1']));
    expect(resolved).toBe(false);
    run.file({ number: 0, kind: 'end' });
    await vi.waitFor(() => expect(log.at(-1)).toBe('close'));
    // The file is closed, and the result still waits for the engine's status.
    expect(resolved).toBe(false);
    run.done(0);
    expect((await run.promise).status).toBe(0);
  });

  it('collects one file that the run opened twice as one Blob with the POSIX bytes: the append of the log, the truncate of -out, an overwrite', async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['windowmasker', '-mk_counts', '-out', 'x', '-logfile', 'x']);
    run.file({ number: 0, kind: 'begin', name: 'x' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('log1\n') });
    run.file({ number: 0, kind: 'truncate', length: 0 });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('COUNTS') });
    run.file({ number: 0, kind: 'bytes', offset: 6, bytes: encode('-log2') });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('co') });
    run.file({ number: 0, kind: 'end' });
    run.done(0);
    const { files } = await run.promise;
    expect(files.map((file) => file.name)).toEqual(['x']);
    expect(await files[0]!.file.text()).toBe('coUNTS-log2');
  });

  it('gives the run a credit counter where the page can share memory, and closes it when the run ends', async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['windowmasker']);
    const { credit } = run.worker.tools[0]!;
    expect(credit).toBeInstanceOf(SharedArrayBuffer);
    const cells = new Int32Array(credit!);
    // The page takes what it handled: a chunk with no sink goes into a Blob at once.
    cells[0] = 5;
    run.chunk('stdout', 'hello');
    await vi.waitFor(() => expect(cells[0]).toBe(0));
    expect(cells[1]).toBe(0);
    run.done(0);
    await run.promise;
    // The run is over: the worker that waits goes on.
    expect(cells[1]).toBe(1);
  });

  it('closes the credit of a run that is cancelled, so that a waiting worker never hangs', async () => {
    const { engine, workers } = setup();
    const controller = new AbortController();
    const run = await started(engine, workers, ['windowmasker'], { signal: controller.signal });
    const cells = new Int32Array(run.worker.tools[0]!.credit!);
    controller.abort();
    await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
    expect(cells[1]).toBe(1);
  });

  it("asks for the share of the input that the run reads, and tells the caller of this run's until it is cancelled", async () => {
    const { engine, workers } = setup();
    const controller = new AbortController();
    const told: number[] = [];
    const file = new Blob(['>x\nACGT\n']);
    const run = await started(engine, workers, ['makeblastdb', '-in', 'x.fa', '-dbtype', 'nucl'], {
      directory: [{ name: 'x.fa', file }],
      input: { names: ['x.fa'], onRead: (percent) => void told.push(percent) },
      signal: controller.signal,
    });
    const { runId, generation, input } = run.worker.tools[0]!;
    expect(input).toEqual(['x.fa']);
    const read = (percent: number, of = runId) => run.worker.send({ type: 'tool-input-read', generation, runId: of, percent });
    read(14);
    read(15, 'another run');
    read(29);
    expect(told).toEqual([14, 29]);
    controller.abort();
    await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
    read(44);
    expect(told).toEqual([14, 29]);
  });

  it('tells the caller that the engine started the tool once the worker has loaded it, and not after a cancel', async () => {
    const { engine, workers } = setup();
    const controller = new AbortController();
    const onStart = vi.fn();
    const run = await started(engine, workers, ['windowmasker'], { onStart, signal: controller.signal });
    const { runId, generation } = run.worker.tools[0]!;
    expect(onStart).not.toHaveBeenCalled();
    run.worker.send({ type: 'phase', generation, runId: 'another run', phase: 'running' });
    expect(onStart).not.toHaveBeenCalled();
    run.worker.send({ type: 'phase', generation, runId, phase: 'running' });
    expect(onStart).toHaveBeenCalledTimes(1);
    controller.abort();
    await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
    run.worker.send({ type: 'phase', generation, runId, phase: 'running' });
    expect(onStart).toHaveBeenCalledTimes(1);
  });

  it('asks for no share of the input when the caller does not', async () => {
    const { engine, workers } = setup();
    const run = await started(engine, workers, ['makeblastdb', '-in', 'x.fa']);
    expect(run.worker.tools[0]).not.toHaveProperty('input');
    run.done(0);
    await run.promise;
  });

  it('takes the credit of the bytes that a sink took, after its call settled, and of those it dropped after a failure', async () => {
    const { engine, workers } = setup();
    let release!: () => void;
    const gate = new Promise<void>((resolve) => (release = resolve));
    const run = await started(engine, workers, ['windowmasker', '-mk_counts'], {
      sinks: { onFile: () => ({ write: () => gate, truncate: () => undefined, close: () => undefined }) },
    });
    const cells = new Int32Array(run.worker.tools[0]!.credit!);
    cells[0] = 7;
    run.file({ number: 0, kind: 'begin', name: 'f' });
    run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('abc') });
    run.file({ number: 0, kind: 'bytes', offset: 3, bytes: encode('defg') });
    // The sink holds the first write: nothing is taken yet.
    await new Promise((resolve) => setTimeout(resolve, 20));
    expect(cells[0]).toBe(7);
    release();
    await vi.waitFor(() => expect(cells[0]).toBe(0));
    run.file({ number: 0, kind: 'end' });
    run.done(0);
    await run.promise;
  });

  describe('validateTool', () => {
    it('posts the check with its directory to the worker and answers with the verdict, without making the engine busy', async () => {
      const { engine, workers } = setup();
      const wm = new Blob(['[X]\n']);
      const pending = engine.validateTool(['windowmasker', '-conffile', 'wm.ini', '-mk_counts'], { directory: [{ name: 'wm.ini', file: wm }] });
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(1));
      const worker = workers[0]!;
      const command = worker.validations[0]!;
      expect(command).toMatchObject({ type: 'tool-validate', argv: ['windowmasker', '-conffile', 'wm.ini', '-mk_counts'], files: [{ name: 'wm.ini', file: wm }] });
      // A run may start while the check is pending.
      const run = engine.runTool(['windowmasker', '-mk_counts']);
      await vi.waitFor(() => expect(worker.tools).toHaveLength(1));
      worker.send({ type: 'tool-validated', generation: command.generation, id: command.id, verdict: { ok: false, message: 'Error: bad' } });
      expect(await pending).toEqual({ ok: false, message: 'Error: bad' });
      // And a check may be asked while the run is in progress.
      const during = engine.validateTool(['windowmasker', '-mk_counts']);
      await vi.waitFor(() => expect(worker.validations).toHaveLength(2));
      const second = worker.validations[1]!;
      worker.send({ type: 'tool-validated', generation: second.generation, id: second.id, verdict: { ok: true } });
      expect(await during).toEqual({ ok: true });
      const { runId, generation } = worker.tools[0]!;
      worker.send({ type: 'tool-done', generation, runId, result: { status: 0, memory: MEMORY } });
      expect((await run).status).toBe(0);
    });

    it('rejects with the error of the check, and posts the other checks to the next worker when the instance stopped', async () => {
      const { engine, workers } = setup();
      const first = engine.validateTool(['windowmasker', '-a']);
      const second = engine.validateTool(['windowmasker', '-b']);
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(2));
      const [one, two] = workers[0]!.validations as [WorkerToolValidate, WorkerToolValidate];
      workers[0]!.send({ type: 'started', generation: one.generation });
      workers[0]!.send({ type: 'tool-validate-failed', generation: one.generation, id: one.id, error: { name: 'EngineStoppedError', message: 'the engine stopped', stopped: true } });
      await expect(first).rejects.toThrow('the engine stopped');
      expect(workers[0]!.terminated).toBe(true);
      await vi.waitFor(() => expect(workers[1]?.validations).toHaveLength(1));
      const again = workers[1]!.validations[0]!;
      expect(again).toMatchObject({ id: two.id, argv: ['windowmasker', '-b'] });
      workers[1]!.send({ type: 'tool-validated', generation: again.generation, id: again.id, verdict: { ok: true } });
      expect(await second).toEqual({ ok: true });
    });

    it('posts a pending check again to the next worker when a cancel ends the worker', async () => {
      const { engine, workers } = setup();
      const controller = new AbortController();
      const run = await started(engine, workers, ['windowmasker', '-mk_counts'], { signal: controller.signal });
      const pending = engine.validateTool(['windowmasker', '-mk_counts', '-in', 'g.fa'], { directory: [{ name: 'g.fa', file: new Blob(['>x\nA\n']) }] });
      await vi.waitFor(() => expect(run.worker.validations).toHaveLength(1));
      controller.abort();
      await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
      expect(run.worker.terminated).toBe(true);
      await vi.waitFor(() => expect(workers[1]?.validations).toHaveLength(1));
      const again = workers[1]!.validations[0]!;
      expect(again.files?.map((file) => file.name)).toEqual(['g.fa']);
      // The answer of the ended worker is not heard; the new worker's is.
      run.worker.send({ type: 'tool-validated', generation: run.worker.generation, id: again.id, verdict: { ok: false, message: 'old' } });
      workers[1]!.send({ type: 'tool-validated', generation: again.generation, id: again.id, verdict: { ok: true } });
      expect(await pending).toEqual({ ok: true });
    });

    describe('whose caller waits no more', () => {
      beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] }));
      afterEach(() => void vi.useRealTimers());
      const query = encode('>q\nACGT\n');
      const search = (runId: string) => ({ runId, argv: ['blastn'], query: { bytes: query, records: [], sha256: 'q', revisionIds: [] } }) as unknown as EngineRunRequest;
      const searches = (worker: FakeWorker | undefined) => (worker?.posted ?? []).filter((command): command is WorkerRun => command.type === 'run');
      const turn = (worker: FakeWorker, at: number) => {
        const { id, generation } = worker.validations[at]!;
        worker.send({ type: 'tool-validating', generation, id });
      };
      const say = (worker: FakeWorker, at: number) => {
        const { id, generation } = worker.validations[at]!;
        worker.send({ type: 'tool-validated', generation, id, verdict: { ok: true } });
      };
      /** A check that the worker is at, and that its caller then ends. */
      async function ended(threadsLoaded?: Promise<void>) {
        const { engine, workers } = setup(threadsLoaded);
        const stop = new AbortController();
        const check = engine.validateTool(['windowmasker', '-a'], { signal: stop.signal });
        await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(1));
        turn(workers[0]!, 0);
        const end = async () => {
          stop.abort();
          await expect(check).rejects.toBe(stop.signal.reason);
        };
        return { engine, workers, worker: workers[0]!, end };
      }

      it('keeps the worker when it answers in time, and the run behind it stays there', async () => {
        const { engine, workers, worker, end } = await ended();
        const run = await started(engine, workers, ['windowmasker', '-mk_counts']);
        await end();
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS - 1);
        expect(worker.terminated).toBe(false);
        say(worker, 0);
        await vi.advanceTimersByTimeAsync(2 * ENDED_CHECK_MS);
        expect(worker.terminated).toBe(false);
        run.done(0);
        expect((await run.promise).status).toBe(0);
        expect(workers).toHaveLength(1);
      });

      it('ends the worker that may read a file for it for good; the other checks go to the next worker', async () => {
        const { engine, workers, worker, end } = await ended();
        const other = engine.validateTool(['windowmasker', '-b']);
        await vi.waitFor(() => expect(worker.validations).toHaveLength(2));
        await end();
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        expect(worker.terminated).toBe(true);
        await vi.waitFor(() => expect(workers[1]?.validations).toHaveLength(1));
        expect(workers[1]!.validations[0]!.argv).toEqual(['windowmasker', '-b']);
        say(workers[1]!, 0);
        expect(await other).toEqual({ ok: true });
        // One whose signal was given before is not asked.
        const stop = new AbortController();
        stop.abort();
        await expect(engine.validateTool(['windowmasker', '-a'], { signal: stop.signal })).rejects.toBe(stop.signal.reason);
        expect(workers[1]!.validations).toHaveLength(1);
      });

      it('gives the search that waits behind it to the next worker, with its inputs, before the other checks', async () => {
        const { engine, workers, worker, end } = await ended();
        const other = engine.validateTool(['windowmasker', '-b']);
        await vi.waitFor(() => expect(worker.validations).toHaveLength(2));
        const phases: string[] = [];
        const searched = engine.run(search('s1'), { postMessage: () => undefined }, (phase) => phases.push(phase));
        await vi.waitFor(() => expect(searches(worker)).toHaveLength(1));
        await end();
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        await vi.waitFor(() => expect(workers[1]?.validations).toHaveLength(1));
        expect(workers[1]!.posted.map(({ type }) => type).filter((type) => type !== 'threads')).toEqual(['init', 'run', 'tool-validate']);
        const again = searches(workers[1])[0]!;
        expect(again.query!.pieces).toEqual([query]);
        // What the ended worker still says is not heard.
        worker.send({ type: 'phase', generation: worker.generation, runId: 's1', phase: 'running' });
        workers[1]!.send({ type: 'phase', generation: again.generation, runId: 's1', phase: 'preparing' });
        expect(phases).toEqual(['preparing']);
        workers[1]!.send({ type: 'done', generation: again.generation, runId: 's1', ok: true, result: { path: 'serial', threads: 1, memory: MEMORY } } as unknown as EngineEvent);
        expect((await searched).runtimeGeneration).toBe(again.generation);
        say(workers[1]!, 0);
        expect(await other).toEqual({ ok: true });
        expect(workers).toHaveLength(2);
      });

      it('leaves a search that still loads its module alone: it is posted once', async () => {
        let load!: () => void;
        const { engine, workers, worker, end } = await ended(new Promise((resolve) => (load = resolve)));
        void engine.run({ ...search('s1'), requestedThreads: 4 }, { postMessage: () => undefined }, () => undefined);
        await end();
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        expect(worker.terminated).toBe(true);
        load();
        await vi.waitFor(() => expect(searches(workers[1])).toHaveLength(1));
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        expect(searches(workers[1])).toHaveLength(1);
        expect(searches(worker)).toHaveLength(0);
        expect(workers).toHaveLength(2);
      });

      it('gives a tool run that waits behind it to the next worker, where it can be cancelled', async () => {
        const { engine, workers, end } = await ended();
        const cancel = new AbortController();
        const run = await started(engine, workers, ['windowmasker', '-mk_counts'], { signal: cancel.signal });
        await end();
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        await vi.waitFor(() => expect(workers[1]?.tools).toHaveLength(1));
        cancel.abort();
        await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
        expect(workers[1]!.terminated).toBe(true);
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        expect(workers).toHaveLength(2);
      });

      it('counts the bytes of a tool run that goes to the next worker from zero', async () => {
        const { engine, workers, end } = await ended();
        const run = await started(engine, workers, ['windowmasker', '-mk_counts']);
        // The first worker had posted this when it ended, and the page takes none of it.
        const before = new Int32Array(run.worker.tools[0]!.credit!);
        before[0] = TOOL_CREDIT_LIMIT + 1;
        await end();
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        await vi.waitFor(() => expect(workers[1]?.tools).toHaveLength(1));
        const [next] = workers[1]!.tools;
        const cells = new Int32Array(next!.credit!);
        expect(cells[0]).toBe(0);
        cells[0] = 5;
        const at = { generation: next!.generation, runId: next!.runId };
        workers[1]!.send({ type: 'tool-chunk', ...at, stream: 'stdout', bytes: encode('hello') });
        await vi.waitFor(() => expect(cells[0]).toBe(0));
        expect(before[0]).toBe(TOOL_CREDIT_LIMIT + 1);
        engine.cancel(next!.runId);
        await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
        expect(cells[1]).toBe(1);
      });

      it('does not end the next worker when its own ended before', async () => {
        const { engine, workers, end } = await ended();
        const cancel = new AbortController();
        const run = await started(engine, workers, ['windowmasker', '-mk_counts'], { signal: cancel.signal });
        await end();
        cancel.abort();
        await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
        const next = engine.runTool(['windowmasker', '-mk_counts']);
        await vi.waitFor(() => expect(workers[1]?.tools).toHaveLength(1));
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        expect(workers[1]!.terminated).toBe(false);
        const { runId, generation } = workers[1]!.tools[0]!;
        workers[1]!.send({ type: 'tool-done', generation, runId, result: { status: 0, memory: MEMORY } });
        expect((await next).status).toBe(0);
      });

      it('has its time from its turn on, however long the run before it takes', async () => {
        const { engine, workers } = setup();
        const run = await started(engine, workers, ['windowmasker', '-mk_counts']);
        const stop = new AbortController();
        const check = engine.validateTool(['windowmasker', '-a'], { signal: stop.signal });
        await vi.waitFor(() => expect(run.worker.validations).toHaveLength(1));
        stop.abort();
        await expect(check).rejects.toBe(stop.signal.reason);
        await vi.advanceTimersByTimeAsync(5 * ENDED_CHECK_MS);
        run.done(0);
        expect((await run.promise).status).toBe(0);
        turn(run.worker, 0);
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS - 1);
        expect(run.worker.terminated).toBe(false);
        await vi.advanceTimersByTimeAsync(1);
        expect(run.worker.terminated).toBe(true);
      });

      it('does not start a run again that has its status and waits for its sinks', async () => {
        const { engine, workers } = setup();
        let release!: () => void;
        const gate = new Promise<void>((resolve) => (release = resolve));
        const run = await started(engine, workers, ['windowmasker', '-mk_counts'], { sinks: { onStdout: () => gate } });
        const stop = new AbortController();
        const check = engine.validateTool(['windowmasker', '-a'], { signal: stop.signal });
        await vi.waitFor(() => expect(run.worker.validations).toHaveLength(1));
        run.chunk('stdout', 'x');
        run.done(0);
        turn(run.worker, 0);
        stop.abort();
        await expect(check).rejects.toBe(stop.signal.reason);
        await vi.advanceTimersByTimeAsync(ENDED_CHECK_MS);
        expect(run.worker.terminated).toBe(true);
        release();
        expect((await run.promise).status).toBe(0);
        expect(workers).toHaveLength(1);
      });

      it('leaves the next check of the worker its time', async () => {
        const { engine, workers, worker, end } = await ended();
        const other = engine.validateTool(['windowmasker', '-b']);
        await vi.waitFor(() => expect(worker.validations).toHaveLength(2));
        await end();
        say(worker, 0);
        turn(worker, 1);
        await vi.advanceTimersByTimeAsync(2 * ENDED_CHECK_MS);
        expect(worker.terminated).toBe(false);
        say(worker, 1);
        expect(await other).toEqual({ ok: true });
        expect(workers).toHaveLength(1);
      });
    });

    it('ended before it went to a worker, ends none; ended after its answer, changes nothing', async () => {
      const { engine, workers } = setup();
      const early = new AbortController();
      const unasked = engine.validateTool(['windowmasker', '-a'], { signal: early.signal });
      const late = new AbortController();
      const answered = engine.validateTool(['windowmasker', '-b'], { signal: late.signal });
      early.abort();
      await expect(unasked).rejects.toBe(early.signal.reason);
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(1));
      const worker = workers[0]!;
      const { id, generation } = worker.validations[0]!;
      worker.send({ type: 'tool-validated', generation, id, verdict: { ok: true } });
      expect(await answered).toEqual({ ok: true });
      late.abort();
      const again = new AbortController();
      const unposted = engine.validateTool(['windowmasker', '-a'], { signal: again.signal });
      again.abort();
      await expect(unposted).rejects.toBe(again.signal.reason);
      expect(worker.terminated).toBe(false);
    });

    it('ended, is not posted again when the run that waits behind it is cancelled', async () => {
      const { engine, workers } = setup();
      const stop = new AbortController();
      const check = engine.validateTool(['windowmasker', '-a'], { signal: stop.signal });
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(1));
      const cancel = new AbortController();
      const run = await started(engine, workers, ['windowmasker', '-mk_counts'], { signal: cancel.signal });
      stop.abort();
      await expect(check).rejects.toBe(stop.signal.reason);
      cancel.abort();
      await expect(run.promise).rejects.toBeInstanceOf(RunCancelledError);
      expect(run.worker.terminated).toBe(true);
      const next = engine.runTool(['windowmasker', '-mk_counts']);
      await vi.waitFor(() => expect(workers[1]?.tools).toHaveLength(1));
      expect(workers[1]!.validations).toEqual([]);
      const { runId, generation } = workers[1]!.tools[0]!;
      workers[1]!.send({ type: 'tool-done', generation, runId, result: { status: 0, memory: MEMORY } });
      expect((await next).status).toBe(0);
    });

    it('ended, still ends the worker when the instance stopped at it', async () => {
      const { engine, workers } = setup();
      const run = await started(engine, workers, ['windowmasker', '-mk_counts']);
      const stop = new AbortController();
      const check = engine.validateTool(['windowmasker', '-a'], { signal: stop.signal });
      await vi.waitFor(() => expect(run.worker.validations).toHaveLength(1));
      const { id, generation } = run.worker.validations[0]!;
      stop.abort();
      await expect(check).rejects.toBe(stop.signal.reason);
      run.worker.send({ type: 'started', generation });
      run.worker.send({ type: 'tool-validate-failed', generation, id, error: { name: 'EngineStoppedError', message: 'the engine stopped', stopped: true } });
      await expect(run.promise).rejects.toThrow(ENGINE_ENDED);
      expect(run.worker.terminated).toBe(true);
    });

    it('fails with the reason when the worker never started, and does not start workers for good', async () => {
      const { engine, workers } = setup();
      const pending = engine.validateTool(['windowmasker']);
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(1));
      workers[0]!.onerror?.({ preventDefault: () => undefined, message: '' } as unknown as ErrorEvent);
      await expect(pending).rejects.toThrow(ENGINE_NOT_STARTED);
      await new Promise((resolve) => setTimeout(resolve, 20));
      expect(workers).toHaveLength(1);
    });

    it('settles a run that waits behind a check whose instance stopped, and accepts the next run (M1 of the second review)', async () => {
      const { engine, workers } = setup();
      const checked = engine.validateTool(['windowmasker', '-conffile', 'g.fa', '-mk_counts']).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(1));
      const worker = workers[0]!;
      const check = worker.validations[0]!;
      // The run is posted to the same worker, behind the check.
      const ran = engine.runTool(['windowmasker', '-mk_counts']).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      await vi.waitFor(() => expect(worker.tools).toHaveLength(1));
      worker.send({ type: 'started', generation: check.generation });
      worker.send({ type: 'tool-validate-failed', generation: check.generation, id: check.id, error: { name: 'EngineStoppedError', message: 'the engine stopped', stopped: true } });
      expect(await checked).toBe('the engine stopped');
      // The worker that held the stopped instance ends, as it does for a run, and the run behind the check says so.
      expect(worker.terminated).toBe(true);
      expect(await ran).toBe(ENGINE_ENDED);
      // The engine is free: the next run is accepted and goes to a new worker.
      const next = engine.runTool(['windowmasker']);
      await vi.waitFor(() => expect(workers[1]?.tools).toHaveLength(1));
      const command = workers[1]!.tools[0]!;
      workers[1]!.send({ type: 'tool-done', generation: command.generation, runId: command.runId, result: { status: 0, memory: MEMORY } });
      expect((await next).status).toBe(0);
    });

    it('settles a search that waits behind a check whose instance stopped', async () => {
      const { engine, workers } = setup();
      const checked = engine.validateTool(['windowmasker']).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(1));
      const sink = { postMessage: () => undefined };
      const request = { runId: 'search-1', argv: ['blastp'], query: { bytes: new Uint8Array(1), records: [], sha256: 'q', revisionIds: [] } } as unknown as EngineRunRequest;
      const searched = engine.run(request, sink, () => undefined).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      await vi.waitFor(() => expect(workers[0]!.posted.some((command) => command.type === 'run')).toBe(true));
      const check = workers[0]!.validations[0]!;
      workers[0]!.send({ type: 'started', generation: check.generation });
      workers[0]!.send({ type: 'tool-validate-failed', generation: check.generation, id: check.id, error: { name: 'EngineStoppedError', message: 'the engine stopped', stopped: true } });
      expect(await checked).toBe('the engine stopped');
      expect(await searched).toBe(ENGINE_ENDED);
      // The engine is free: the next search is accepted and goes to a new worker.
      void engine.run({ ...request, runId: 'search-2' }, sink, () => undefined).catch(() => undefined);
      await vi.waitFor(() => expect(workers[1]?.posted.some((command) => command.type === 'run')).toBe(true));
    });

    it('keeps the result of a run whose status arrived when a later check stops the worker', async () => {
      const { engine, workers } = setup();
      let release!: () => void;
      const gate = new Promise<void>((resolve) => (release = resolve));
      const run = await started(engine, workers, ['windowmasker', '-mk_counts'], {
        sinks: { onFile: () => ({ write: () => gate, truncate: () => undefined, close: () => undefined }) },
      });
      run.file({ number: 0, kind: 'begin', name: 'f' });
      run.file({ number: 0, kind: 'bytes', offset: 0, bytes: encode('x') });
      run.file({ number: 0, kind: 'end' });
      run.done(0);
      const checked = engine.validateTool(['windowmasker']).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      await vi.waitFor(() => expect(run.worker.validations).toHaveLength(1));
      const check = run.worker.validations[0]!;
      run.worker.send({ type: 'started', generation: check.generation });
      run.worker.send({ type: 'tool-validate-failed', generation: check.generation, id: check.id, error: { name: 'EngineStoppedError', message: 'the engine stopped', stopped: true } });
      expect(await checked).toBe('the engine stopped');
      // The sink is still taking the file: the run has its status and keeps it.
      release();
      expect((await run.promise).status).toBe(0);
    });

    it('rejects every waiting check with the error when a worker cannot be started (no unhandled rejection)', async () => {
      const engine = new WasmEngine({
        assets: ASSETS,
        control: { describe: () => Promise.reject(new Error('unused')), start: () => Promise.reject(new Error('unused')), validate: () => Promise.reject(new Error('unused')), strategyInputs: () => Promise.reject(new Error('unused')) },
        hardwareConcurrency: 8,
        createWorker: () => {
          throw new Error('workers are refused here');
        },
        loadModule: async (module) => ({ asset: ASSETS[module] }),
      });
      const verdicts = [engine.validateTool(['windowmasker', '-a']), engine.validateTool(['windowmasker', '-b'])].map((check) =>
        Promise.race([check.then(() => 'resolved', (error: Error) => error.message), new Promise<string>((resolve) => setTimeout(() => resolve('never settled'), 1000))]),
      );
      expect(await Promise.all(verdicts)).toEqual(['workers are refused here', 'workers are refused here']);
      // A later check asks again (and fails the same way): none is left waiting.
      await expect(engine.validateTool(['windowmasker'])).rejects.toThrow('workers are refused here');
    });

    it('does not count the ends that other runs caused: a check behind three cancelled runs is posted a fourth time', async () => {
      const { engine, workers } = setup();
      const pending = engine.validateTool(['windowmasker', '-mk_counts']);
      for (let n = 0; n < 3; n++) {
        await vi.waitFor(() => expect(workers[n]?.validations).toHaveLength(1));
        const controller = new AbortController();
        const run = engine.runTool(['windowmasker'], { signal: controller.signal });
        await vi.waitFor(() => expect(workers[n]!.tools).toHaveLength(1));
        controller.abort();
        await expect(run).rejects.toBeInstanceOf(RunCancelledError);
        expect(workers[n]!.terminated).toBe(true);
      }
      await vi.waitFor(() => expect(workers[3]?.validations).toHaveLength(1));
      const again = workers[3]!.validations[0]!;
      workers[3]!.send({ type: 'tool-validated', generation: again.generation, id: again.id, verdict: { ok: true } });
      expect(await pending).toEqual({ ok: true });
    });

    it('counts the ends that the check\'s own worker caused: a stop or a crash while it held the check', async () => {
      const { engine, workers } = setup();
      const stopped = engine.validateTool(['windowmasker', '-a']).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      const bystander = engine.validateTool(['windowmasker', '-b']).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      // Two workers end by a crash, one with a run on it (not the check's), one with none; a third ends by the stop of the
      // first check. The bystander has then been ended by two workers that held it, and a run's crash does not count.
      await vi.waitFor(() => expect(workers[0]?.validations).toHaveLength(2));
      const run = engine.runTool(['windowmasker']).then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      await vi.waitFor(() => expect(workers[0]!.tools).toHaveLength(1));
      workers[0]!.send({ type: 'started', generation: workers[0]!.generation });
      workers[0]!.onerror?.({ preventDefault: () => undefined, message: 'the run crashed' } as unknown as ErrorEvent);
      expect(await run).toMatch(/the run crashed/);
      for (const n of [1, 2]) {
        await vi.waitFor(() => expect(workers[n]?.validations).toHaveLength(2));
        workers[n]!.send({ type: 'started', generation: workers[n]!.generation });
        workers[n]!.onerror?.({ preventDefault: () => undefined, message: 'boom' } as unknown as ErrorEvent);
      }
      // The run's crash did not count: the two checks went to a fourth worker after the crashes of workers 1 and 2.
      await vi.waitFor(() => expect(workers[3]?.validations).toHaveLength(2));
      const first = workers[3]!.validations.find((command) => command.argv[1] === '-a')!;
      const second = workers[3]!.validations.find((command) => command.argv[1] === '-b')!;
      workers[3]!.send({ type: 'started', generation: first.generation });
      workers[3]!.send({ type: 'tool-validate-failed', generation: first.generation, id: first.id, error: { name: 'EngineStoppedError', message: 'the engine stopped', stopped: true } });
      expect(await stopped).toBe('the engine stopped');
      // The second check was ended by three workers that held it (two crashes and the stop of the first): it is given up.
      expect(await bystander).toBe(ENGINE_ENDED);
      expect(second.id).toBeDefined();
      expect(workers).toHaveLength(4);
    });

    it('gives up a check that three workers ended', async () => {
      const { engine, workers } = setup();
      const pending = engine.validateTool(['windowmasker']);
      const settled = pending.then(
        () => 'resolved',
        (error: Error) => error.message,
      );
      for (let n = 0; n < 3; n++) {
        await vi.waitFor(() => expect(workers[n]?.validations).toHaveLength(1));
        workers[n]!.send({ type: 'started', generation: workers[n]!.generation });
        workers[n]!.onerror?.({ preventDefault: () => undefined, message: 'boom' } as unknown as ErrorEvent);
      }
      expect(await settled).toMatch(/stopped/);
      expect(workers).toHaveLength(3);
    });
  });
});

// --- windowmasker on the built serial reactor, in Node ----------------------------------------------------------------

const LOSAT = fileURLToPath(new URL('../../../../LOSAT', import.meta.url));
const REACTORS = process.env['LOSAT_WEB_REACTORS'];

describe.skipIf(REACTORS === undefined)('windowmasker through the host', () => {
  it('counts a FASTA file into c.counts and log.txt, and refuses the words that the command line refuses', async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const path = join(LOSAT, 'tests/winmask/fasta/dm2L_3k.fa');
    const fasta = await openAsBlob(path);
    // The run's directory reads a Blob's bytes from its file, as FileReaderSync reads a File in a worker.
    const directory = new RunDirectory(undefined, (blob, start, end) => {
      expect(blob).toBe(fasta);
      const bytes = new Uint8Array(end - start);
      const descriptor = openSync(path, 'r');
      try {
        return bytes.subarray(0, readSync(descriptor, bytes, 0, bytes.length, start));
      } finally {
        closeSync(descriptor);
      }
    });
    const { abi } = await instantiateSerial(module, directory);
    const run = async (argv: string[]) => {
      const router = new ToolOutputRouter(undefined, (error) => {
        throw error;
      });
      const status = abi.tool(argv, {
        stdout: (bytes) => router.stdout(bytes.slice()),
        stderr: (bytes) => router.stderr(bytes.slice()),
        file: (parsed) => router.frame(ownedFrame(parsed)),
      });
      return { status, ...(await router.finish()) };
    };
    directory.open([{ name: 'dm2L_3k.fa', file: fasta }]);
    const words = ['windowmasker', '-mk_counts', '-in', 'dm2L_3k.fa', '-unit', '5', '-out', 'c.counts', '-logfile', 'log.txt'];
    expect(abi.validateTool(words)).toEqual({ ok: true });
    const made = await run(words);
    expect(made.status).toBe(0);
    expect(made.files.map((file) => file.name).sort()).toEqual(['c.counts', 'log.txt']);
    expect(made.files.find((file) => file.name === 'c.counts')!.file.size).toBeGreaterThan(0);
    // The same words again, on the same instance: the same bytes.
    const again = await run(words);
    expect(again.status).toBe(0);
    for (const name of ['c.counts', 'log.txt']) {
      expect(Buffer.from(await again.files.find((file) => file.name === name)!.file.arrayBuffer()).equals(Buffer.from(await made.files.find((file) => file.name === name)!.file.arrayBuffer())), name).toBe(true);
    }
    // One file opened twice is one file (D-WW3-9, M2): the log and `-out` share it, the run empties it when `-out` opens it, and
    // the counts are at least there. The host's Blob is that file's bytes at any offset.
    const same = await run(['windowmasker', '-mk_counts', '-in', 'dm2L_3k.fa', '-unit', '5', '-out', 'out.counts', '-logfile', 'out.counts']);
    expect(same.status).toBe(0);
    expect(same.files.map((file) => file.name)).toEqual(['out.counts']);
    expect(same.files[0]!.file.size).toBeGreaterThanOrEqual(made.files.find((file) => file.name === 'c.counts')!.file.size);
    // The command line's refusal of a command line that names no mode: exit status 3, its text on the standard error.
    const mode = "one of '-mk_counts', '-convert' or '-ustat <stat_file>' must be specified";
    const refused = await run(['windowmasker', '-in', 'x.fa']);
    expect(refused.status).toBe(3);
    expect(await refused.stderr.text()).toContain(mode);
    const verdict = abi.validateTool(['windowmasker', '-in', 'x.fa']);
    expect(verdict.ok).toBe(false);
    expect(!verdict.ok && verdict.message).toContain(mode);
    // Another program is no tool: the engine's message, before any stream.
    expect(() => abi.tool(['blastp'], { stdout: () => undefined, stderr: () => undefined, file: () => undefined })).toThrow('blastp is not available in the browser (ABI v2)');
  }, 120_000);
});

describe.skipIf(REACTORS === undefined)('blast_formatter through the host', () => {
  it('formats -subject and -db archives in outfmt 0 to 4, 8, 9 and 12, writes -out/-logfile, describes options, and validates', async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const bfDir = join(LOSAT, 'tests/blast_formatter');
    const paths = new Map<Blob, string>();
    const open = async (rel: string) => {
      const full = join(bfDir, rel);
      const blob = await openAsBlob(full);
      paths.set(blob, full);
      return { name: rel, file: blob };
    };
    const entries = [
      await open('in/bn.asn'),
      await open('in/db.asn'),
      await open('in/batch.asn'),
      ...(await Promise.all(
        readdirSync(join(bfDir, 'in/db'))
          .sort()
          .map((file) => open(`in/db/${file}`)),
      )),
    ];
    const directory = new RunDirectory(undefined, (blob, start, end) => {
      const full = paths.get(blob);
      if (full === undefined) throw new Error('unknown blob');
      const bytes = new Uint8Array(end - start);
      const descriptor = openSync(full, 'r');
      try {
        return bytes.subarray(0, readSync(descriptor, bytes, 0, bytes.length, start));
      } finally {
        closeSync(descriptor);
      }
    });
    const { abi } = await instantiateSerial(module, directory);
    const run = async (argv: string[]) => {
      const router = new ToolOutputRouter(undefined, (error) => {
        throw error;
      });
      const status = abi.tool(argv, {
        stdout: (bytes) => router.stdout(bytes.slice()),
        stderr: (bytes) => router.stderr(bytes.slice()),
        file: (parsed) => router.frame(ownedFrame(parsed)),
      });
      return { status, ...(await router.finish()) };
    };
    directory.open(entries);

    // -xmlhelp parses cleanly into a ToolDescription.
    const xmlRun = await run(['blast_formatter', '-xmlhelp']);
    expect(xmlRun.status).toBe(0);
    const parsed = parseToolDescription(await xmlRun.stdout.text());
    expect(parsed.tool).toBe('blast_formatter');
    const flags = new Set(parsed.parameters.map((p) => p.flag));
    expect(flags).toContain('-archive');
    expect(flags).toContain('-outfmt');
    expect(flags).toContain('-out');
    expect(flags).toContain('-max_target_seqs');

    // -subject archive and local -db archive across supported formats (0 to 4, 8, 9, 12).
    for (const archive of ['in/bn.asn', 'in/db.asn']) {
      for (const outfmt of ['0', '1', '2', '3', '4', '8', '9', '12']) {
        const words = ['blast_formatter', '-archive', archive, '-outfmt', outfmt];
        expect(abi.validateTool(words)).toEqual({ ok: true });
        const res = await run(words);
        expect(res.status, `${archive} outfmt ${outfmt}`).toBe(0);
        expect(res.stdout.size, `${archive} outfmt ${outfmt}`).toBeGreaterThan(0);
        expect(await res.stderr.text()).toBe('');

        // Writing to -out + -logfile produces the exact same bytes on stream 12.
        const toFile = await run([...words, '-out', 'report.out', '-logfile', 'run.log']);
        expect(toFile.status).toBe(0);
        expect(toFile.stdout.size).toBe(0);
        expect(toFile.files.map((f) => f.name).sort()).toEqual(['report.out', 'run.log']);
        const fileBytes = Buffer.from(await toFile.files.find((f) => f.name === 'report.out')!.file.arrayBuffer());
        const stdoutBytes = Buffer.from(await res.stdout.arrayBuffer());
        expect(fileBytes.equals(stdoutBytes), `${archive} outfmt ${outfmt} file parity`).toBe(true);
      }
    }

    // -rid is refused at both validateTool and runTool.
    const ridVerdict = abi.validateTool(['blast_formatter', '-rid', 'ABCDEFGH01R']);
    expect(ridVerdict.ok).toBe(false);
    expect(!ridVerdict.ok && ridVerdict.message).toContain("not supported by LOSAT's BLAST_FORMATTER");
    const ridRun = await run(['blast_formatter', '-rid', 'ABCDEFGH01R']);
    expect(ridRun.status).toBe(1);
    expect(await ridRun.stderr.text()).toContain("not supported by LOSAT's BLAST_FORMATTER");

    // An empty last word reaches the engine (encodeArgv ends every word with NUL, the adapter's words() reads it back):
    // `-rid ''` is the CLI's empty RID, not a -rid without its value.
    const emptyRid = abi.validateTool(['blast_formatter', '-rid', '']);
    expect(emptyRid).toEqual({ ok: false, message: 'LOSAT engine error: Empty RID string specified' });
    const emptyRidRun = await run(['blast_formatter', '-rid', '']);
    expect(emptyRidRun.status).toBe(3);
    expect(await emptyRidRun.stderr.text()).toBe('LOSAT engine error: Empty RID string specified\n');

    // Overwriting an existing run-directory file with -out is refused by the run, when it reaches -out (after it has
    // read the archive's first search, which may fail first with NCBI's error); the check leaves it to the run, so
    // that both give the command line's first error (review of WW4c, F1).
    const overwriteArgv = ['blast_formatter', '-archive', 'in/bn.asn', '-outfmt', '8', '-out', 'in/bn.asn'];
    expect(abi.validateTool(overwriteArgv)).toEqual({ ok: true });
    const overwrite = await run(overwriteArgv);
    expect(overwrite.status).toBe(1);
    expect(await overwrite.stderr.text()).toContain("an output file 'in/bn.asn' that is a file of the run's directory");
  }, 120_000);
});

// dustmasker, segmasker and convert2blastmask (line NP WW4c, 2026-11-28): the package runs them as any tool, by name; the
// bytes are NCBI BLAST+ 2.17.0's of the same words (LOSAT/tests/<tool>/ncbi/<row>.{out,err,rc}, the rows of cases.tsv).
describe.skipIf(REACTORS === undefined)('the masking tools through the host', () => {
  const rows = [
    { tool: 'dustmasker', row: 'basic_maskinfo_asn1_bin', words: ['-in', 'in/basic.fa', '-outfmt', 'maskinfo_asn1_bin'] },
    { tool: 'segmasker', row: 'basic_maskinfo_asn1_text', words: ['-in', 'in/basic.fa', '-outfmt', 'maskinfo_asn1_text'] },
    { tool: 'convert2blastmask', row: 'lc_txt', words: ['-in', 'in/lc.fa', '-masking_algorithm', 'dust', '-masking_options', 'o'] },
  ] as const;
  for (const { tool, row, words } of rows) {
    it(`${tool}: describes its options, writes NCBI's bytes to the standard output and to -out, and refuses as the command line`, async () => {
      const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
      const dir = join(LOSAT, 'tests', tool);
      const input = words[1];
      const path = join(dir, input);
      const blob = await openAsBlob(path);
      const directory = new RunDirectory(undefined, (file, start, end) => {
        expect(file).toBe(blob);
        const bytes = new Uint8Array(end - start);
        const descriptor = openSync(path, 'r');
        try {
          return bytes.subarray(0, readSync(descriptor, bytes, 0, bytes.length, start));
        } finally {
          closeSync(descriptor);
        }
      });
      const { abi } = await instantiateSerial(module, directory);
      const run = async (argv: string[]) => {
        const router = new ToolOutputRouter(undefined, (error) => {
          throw error;
        });
        const status = abi.tool(argv, {
          stdout: (bytes) => router.stdout(bytes.slice()),
          stderr: (bytes) => router.stderr(bytes.slice()),
          file: (parsed) => router.frame(ownedFrame(parsed)),
        });
        return { status, ...(await router.finish()) };
      };
      directory.open([{ name: input, file: blob }]);
      const ncbi = (suffix: string) => readFileSync(join(dir, 'ncbi', `${row}.${suffix}`));

      const described = await run([tool, '-xmlhelp']);
      expect(described.status).toBe(0);
      const description = parseToolDescription(await described.stdout.text());
      expect(description.tool).toBe(tool);
      expect(description.parameters.map((param) => param.flag)).toEqual(expect.arrayContaining(['-in', '-out', '-outfmt', '-parse_seqids']));

      const argv = [tool, ...words];
      expect(abi.validateTool(argv)).toEqual({ ok: true });
      const printed = await run(argv);
      expect(printed.status).toBe(Number(ncbi('rc').toString().trim()));
      expect(Buffer.from(await printed.stdout.arrayBuffer()).equals(ncbi('out')), `${tool} ${row} stdout`).toBe(true);
      expect(Buffer.from(await printed.stderr.arrayBuffer()).equals(ncbi('err')), `${tool} ${row} stderr`).toBe(true);

      const written = await run([...argv, '-out', 'mask.out', '-logfile', 'run.log']);
      expect(written.status).toBe(0);
      expect(written.stdout.size).toBe(0);
      expect(written.files.map((file) => file.name)).toEqual(['run.log', 'mask.out']);
      const file = written.files.find((entry) => entry.name === 'mask.out')!.file;
      expect(Buffer.from(await file.arrayBuffer()).equals(ncbi('out')), `${tool} ${row} -out`).toBe(true);

      // An -out that names a file of the run's directory is LOSAT Web's refusal, at the check and at the run.
      const existing = [...argv, '-out', input];
      const verdict = abi.validateTool(existing);
      expect(verdict.ok).toBe(false);
      expect(!verdict.ok && verdict.message).toContain(`an output file '${input}'`);
      const refused = await run(existing);
      expect(refused.status).toBe(1);
      expect(refused.files).toEqual([]);
      expect(await refused.stderr.text()).toContain(`an output file '${input}'`);
    }, 120_000);
  }

  it("convert2blastmask without -masking_algorithm: the command line's exit status and text, at the check and at the run", async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const { abi } = await instantiateSerial(module, new RunDirectory(undefined, () => new Uint8Array(0)));
    const argv = ['convert2blastmask', '-in', 'in/lc.fa', '-masking_options', 'o'];
    // NCBI's record (LOSAT/tests/convert2blastmask/ncbi/noalgo.err) in LOSAT's words (losat::wording, which the command
    // line's own test applies): the usage of NCBI's text, then the error without NCBI's exception class.
    const ncbi = readFileSync(join(LOSAT, 'tests/convert2blastmask/ncbi/noalgo.err')).toString();
    const verdict = abi.validateTool(argv);
    expect(verdict.ok).toBe(false);
    const message = verdict.ok ? '' : verdict.message;
    expect(message.startsWith(ncbi.slice(0, ncbi.indexOf('Error:')))).toBe(true);
    expect(message).toContain('Error:  Argument "masking_algorithm". Mandatory value is missing:  `String\'');
    const router = new ToolOutputRouter(undefined, (error) => {
      throw error;
    });
    const status = abi.tool(argv, {
      stdout: (bytes) => router.stdout(bytes.slice()),
      stderr: (bytes) => router.stderr(bytes.slice()),
      file: (parsed) => router.frame(ownedFrame(parsed)),
    });
    const result = await router.finish();
    expect(status).toBe(Number(readFileSync(join(LOSAT, 'tests/convert2blastmask/ncbi/noalgo.rc')).toString().trim()));
    // The check's text is the run's standard error without its last line end (abi_v2.md §4).
    expect(await result.stderr.text()).toBe(`${message}\n`);
  }, 120_000);
});
