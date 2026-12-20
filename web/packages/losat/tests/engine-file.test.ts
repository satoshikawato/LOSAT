// build/reactors.ts, engineFile: the gzip file that LOSAT Web's build and this package's build make of each module
// (record DW-58 of docs/losat_web_gui_plan.md: a static host takes no file over 25 MiB).
import { gunzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { engineFile } from '../build/reactors.ts';

describe('engineFile', () => {
  // The bytes of a module that compress well and of one that does not.
  const modules = [new Uint8Array(100_000).fill(7), Uint8Array.from({ length: 100_000 }, (_, i) => (i * 2_654_435_761) >>> 24)];

  it('compresses the module with gzip -9 into a file that depends on no time, name or system', () => {
    for (const bytes of modules) {
      const file = engineFile('threads', { bytes, sha256: 'c'.repeat(64), artifactSha256: 'd'.repeat(64) });
      expect(file.bytes).toBe(bytes);
      expect(gunzipSync(file.file)).toEqual(Buffer.from(bytes));
      // ID1 ID2, deflate, no flags (no file name), modification time 0, extra flags 2 (level 9), system 255 (unknown).
      expect([...file.file.subarray(0, 10)]).toEqual([0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 2, 255]);
      expect(engineFile('threads', { bytes, sha256: 'c'.repeat(64), artifactSha256: 'd'.repeat(64) }).file).toEqual(file.file);
    }
  });

  it("names the file by the kind, with the module's digest for LOSAT Web", () => {
    const module = { bytes: modules[0]!, sha256: 'c'.repeat(64), artifactSha256: 'd'.repeat(64) };
    expect(engineFile('serial', module).name).toBe('losat-web-serial.wasm.gzip');
    expect(engineFile('threads', module, { digest: true }).name).toBe(`losat-web-threads-${'c'.repeat(16)}.wasm.gzip`);
  });

  it('compresses the module once, when the file is first read', () => {
    const file = engineFile('serial', { bytes: modules[1]!, sha256: 'c'.repeat(64), artifactSha256: 'd'.repeat(64) });
    expect(Object.getOwnPropertyDescriptor(file, 'file')?.get).toBeTypeOf('function');
    expect(file.file).toBe(file.file);
  });
});
