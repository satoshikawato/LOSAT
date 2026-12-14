// build/reactors.ts: a site built with the engine carries none of the development build's fakes, and the code that
// the page's first paint does not need (the Results tab, the four tools, the support table) loads in later chunks.
import { resolve } from 'node:path';
import vue from '@vitejs/plugin-vue';
import { build, type Rollup } from 'vite';
import { describe, expect, it } from 'vitest';
import { losatNotices } from '../../build/notices';
import { losatEngine, type Reactors } from '../../build/reactors';
import { losatVerification } from '../../build/verification';

const APP_ROOT = resolve(import.meta.dirname, '../..');
const LATER = ['ResultsPanel.vue', 'WindowMaskerPanel.vue', 'MaskingPanel.vue', 'MakeblastdbPanel.vue', 'FormatArchivePanel.vue', 'losat-verification'];

describe('a site built with the engine', () => {
  it('carries no fake engine, no fake readers and no descriptions of them; the tabs past Search load later', async () => {
    const dummyWasm = new Uint8Array([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]);
    const reactors: Reactors = {
      dir: '/mock-reactors',
      serial: {
        bytes: dummyWasm,
        sha256: 'a'.repeat(64),
        artifactSha256: 'a'.repeat(64),
        name: 'engine/losat-web-serial-aaaaaaaaaaaaaaaa.wasm',
      },
      threads: {
        bytes: dummyWasm,
        sha256: 'b'.repeat(64),
        artifactSha256: 'b'.repeat(64),
        name: 'engine/losat-web-threads-bbbbbbbbbbbbbbbb.wasm',
      },
    };
    const notices = losatNotices();
    const prevNodeEnv = process.env['NODE_ENV'];
    process.env['NODE_ENV'] = 'production';
    let built: Rollup.RollupOutput;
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
  }, 300_000);
});
