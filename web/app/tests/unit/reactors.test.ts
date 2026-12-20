// build/reactors.ts: a site built with the engine carries none of the development build's fakes, and the code that
// the page's first paint does not need (the Results tab, the four tools, the support table) loads in later chunks.
import { resolve } from 'node:path';
import { gunzipSync } from 'node:zlib';
import vue from '@vitejs/plugin-vue';
import { build, type Rollup } from 'vite';
import { beforeAll, describe, expect, it } from 'vitest';
import { losatNotices } from '../../build/notices';
import { engineFile, losatEngine, type Reactors } from '../../build/reactors';
import { losatVerification } from '../../build/verification';

const APP_ROOT = resolve(import.meta.dirname, '../..');
const LATER = ['ResultsPanel.vue', 'WindowMaskerPanel.vue', 'MaskingPanel.vue', 'MakeblastdbPanel.vue', 'FormatArchivePanel.vue', 'losat-verification'];

describe('a site built with the engine', () => {
  let built: Rollup.RollupOutput;
  beforeAll(async () => {
    const dummyWasm = new Uint8Array([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]);
    const reactors: Reactors = {
      dir: '/mock-reactors',
      serial: engineFile('serial', { bytes: dummyWasm, sha256: 'a'.repeat(64), artifactSha256: 'a'.repeat(64) }),
      threads: engineFile('threads', { bytes: dummyWasm, sha256: 'b'.repeat(64), artifactSha256: 'b'.repeat(64) }),
    };
    const notices = losatNotices();
    const prevNodeEnv = process.env['NODE_ENV'];
    process.env['NODE_ENV'] = 'production';
    try {
      built = (await build({
        root: APP_ROOT,
        mode: 'production',
        configFile: false,
        logLevel: 'silent',
        plugins: [vue(), losatEngine({ reactors }), losatVerification(), notices.site],
        define: { __LOSAT_TEST_HOOKS__: 'false' },
        worker: { format: 'es', plugins: () => [losatEngine({ reactors, emit: false }), notices.worker()] },
        build: { target: 'es2022', modulePreload: { polyfill: false }, write: false },
      })) as Rollup.RollupOutput;
    } finally {
      if (prevNodeEnv === undefined) delete process.env['NODE_ENV'];
      else process.env['NODE_ENV'] = prevNodeEnv;
    }
  }, 300_000);

  it('carries no fake engine, no fake readers and no descriptions of them; the tabs past Search load later', () => {
    const chunks = built.output.filter((item): item is Rollup.OutputChunk => item.type === 'chunk');
    const entry = chunks.find((chunk) => chunk.isEntry)!;
    const dataWorker = built.output.find(
      (item): item is Rollup.OutputAsset => item.type === 'asset' && /assets\/data-worker-.*\.js$/.test(item.fileName),
    )!;
    const dataWorkerCode = typeof dataWorker.source === 'string' ? dataWorker.source : Buffer.from(dataWorker.source).toString('utf8');
    const fake = /infra\/fake\/|describe\.json|-xmlhelp\.json/;
    expect(chunks.flatMap((chunk) => chunk.moduleIds).filter((id) => fake.test(id))).toEqual([]);
    for (const code of [entry.code, dataWorkerCode]) {
      expect(code).not.toContain('FAKE ENGINE OUTPUT');
      expect(code).not.toContain('FakeScanner');
      expect(code).not.toContain('FakeInputChecker');
    }
    for (const module of LATER) {
      expect(entry.moduleIds.filter((id) => id.includes(module)), module).toEqual([]);
      expect(chunks.some((chunk) => !chunk.isEntry && chunk.moduleIds.some((id) => id.includes(module))), module).toBe(true);
    }
  });

  it('has the page\'s CSS in one file, loaded with the first code, plots.css before styles.css', () => {
    // A part that loads later would add its CSS after styles.css and turn the ties of equal specificity that
    // styles.css wins (main.ts) the other way: the Dot Plot's tool band 6 px under it, its popup's heading larger.
    const css = built.output.filter((item) => item.fileName.endsWith('.css'));
    expect(css.map((item) => item.fileName)).toEqual([expect.stringMatching(/^assets\/index-[^/]+\.css$/)]);
    const source = String((css[0] as Rollup.OutputAsset).source);
    for (const [plots, styles] of [['.plot-tools{', '.tool-band{'], ['.plot-popup h4{', '.hits-view h4,']] as const) {
      expect(source.indexOf(plots), plots).toBeGreaterThanOrEqual(0);
      expect(source.indexOf(plots), `${plots} before ${styles}`).toBeLessThan(source.indexOf(styles));
    }
  });

  // Line WPUB DECISIONS 13: a static host takes no file over 25 MiB, so the build writes each module gzip-compressed,
  // named by the module's SHA-256, and no plain module.
  it('writes each engine module as a .wasm.gz named by the module\'s SHA-256, and no .wasm', () => {
    const engine = built.output.filter((item): item is Rollup.OutputAsset => item.type === 'asset' && item.fileName.startsWith('engine/'));
    expect(engine.map((item) => item.fileName).sort()).toEqual([
      'engine/losat-web-serial-aaaaaaaaaaaaaaaa.wasm.gz',
      'engine/losat-web-threads-bbbbbbbbbbbbbbbb.wasm.gz',
    ]);
    for (const item of engine) expect(gunzipSync(item.source as Uint8Array)).toEqual(Buffer.from([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]));
    expect(built.output.filter((item) => item.fileName.endsWith('.wasm'))).toEqual([]);
  });

  it('names no file with a leading underscore (a host may keep such names for itself)', () => {
    expect(built.output.map((item) => item.fileName).filter((name) => name.split('/').some((part) => part.startsWith('_')))).toEqual([]);
  });
});

describe('engineFile', () => {
  // The bytes of a module that compress well and of one that does not.
  const modules = [new Uint8Array(100_000).fill(7), Uint8Array.from({ length: 100_000 }, (_, i) => (i * 2_654_435_761) >>> 24)];

  it('compresses the module with gzip -9 into a file that depends on no time, name or system', () => {
    for (const bytes of modules) {
      const file = engineFile('threads', { bytes, sha256: 'c'.repeat(64), artifactSha256: 'd'.repeat(64) });
      expect(file.name).toBe(`engine/losat-web-threads-${'c'.repeat(16)}.wasm.gz`);
      expect(file.bytes).toBe(bytes);
      expect(gunzipSync(file.file)).toEqual(Buffer.from(bytes));
      // ID1 ID2, deflate, no flags (no file name), modification time 0, extra flags 2 (level 9), system 255 (unknown).
      expect([...file.file.subarray(0, 10)]).toEqual([0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 2, 255]);
      expect(engineFile('threads', { bytes, sha256: 'c'.repeat(64), artifactSha256: 'd'.repeat(64) }).file).toEqual(file.file);
    }
  });
});
