// build/reactors.ts: a site built with the engine carries none of the development build's fakes, and the code that
// the page's first paint does not need (the Results tab, the four tools, the support table) loads in later chunks.
import { resolve } from 'node:path';
import vue from '@vitejs/plugin-vue';
import { build, type Rollup } from 'vite';
import { beforeAll, describe, expect, it } from 'vitest';
import { losatNotices } from '../../build/notices';
import { losatEngine, type Reactors } from '../../build/reactors';
import { losatVerification } from '../../build/verification';

const APP_ROOT = resolve(import.meta.dirname, '../..');
const LATER = ['ResultsPanel.vue', 'WindowMaskerPanel.vue', 'MaskingPanel.vue', 'MakeblastdbPanel.vue', 'FormatArchivePanel.vue', 'losat-verification'];

describe('a site built with the engine', () => {
  let built: Rollup.RollupOutput;
  beforeAll(async () => {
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

  it('names no file with a leading underscore (a host may keep such names for itself)', () => {
    expect(built.output.map((item) => item.fileName).filter((name) => name.split('/').some((part) => part.startsWith('_')))).toEqual([]);
  });
});
