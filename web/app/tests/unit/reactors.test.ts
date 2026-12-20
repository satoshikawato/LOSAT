// build/reactors.ts: a site built with the engine carries none of the development build's fakes, and the code that
// the page's first paint does not need (the Results tab, the four tools, the support table) loads in later chunks.
import { resolve } from 'node:path';
import { gunzipSync } from 'node:zlib';
import vue from '@vitejs/plugin-vue';
import { build, type Rollup } from 'vite';
import { beforeAll, describe, expect, it } from 'vitest';
import { losatNotices } from '../../build/notices';
import { ENGINE_FILE_TYPE, losatEngine, reactorFile, type Reactors } from '../../build/reactors';
import { losatVerification } from '../../build/verification';

const APP_ROOT = resolve(import.meta.dirname, '../..');
const LATER = ['ResultsPanel.vue', 'WindowMaskerPanel.vue', 'MaskingPanel.vue', 'MakeblastdbPanel.vue', 'FormatArchivePanel.vue', 'losat-verification'];

describe('a site built with the engine', () => {
  let built: Rollup.RollupOutput;
  beforeAll(async () => {
    const dummyWasm = new Uint8Array([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]);
    const reactors: Reactors = {
      dir: '/mock-reactors',
      serial: reactorFile('serial', { bytes: dummyWasm, sha256: 'a'.repeat(64), artifactSha256: 'a'.repeat(64) }),
      threads: reactorFile('threads', { bytes: dummyWasm, sha256: 'b'.repeat(64), artifactSha256: 'b'.repeat(64) }),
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

  // Record DW-58 (docs/losat_web_gui_plan.md): a static host takes no file over 25 MiB, so the build writes each module
  // gzip-compressed (the package's engineFile, tested in web/packages/losat/tests/engine-file.test.ts), named by the
  // module's SHA-256, and no plain module.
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

describe('reactorFile', () => {
  it("is the package's engine file named by the module's SHA-256, in engine/", () => {
    const bytes = new Uint8Array(1_000).fill(7);
    const file = reactorFile('threads', { bytes, sha256: 'c'.repeat(64), artifactSha256: 'd'.repeat(64) });
    expect(file.name).toBe(`losat-web-threads-${'c'.repeat(16)}.wasm.gz`);
    expect(file.path).toBe(`engine/${file.name}`);
    expect(file.bytes).toBe(bytes);
    expect(gunzipSync(file.file)).toEqual(Buffer.from(bytes));
  });
});

describe('the development server', () => {
  /** A response that records what the plugin's middleware sets. */
  function response() {
    const headers = new Map<string, string>();
    const sent: { body?: unknown } = {};
    return {
      statusCode: 200,
      headers,
      sent,
      setHeader: (name: string, value: string) => headers.set(name.toLowerCase(), value),
      hasHeader: (name: string) => headers.has(name.toLowerCase()),
      end: (body?: unknown) => {
        sent.body = body;
      },
    };
  }

  // The type of `_headers` reaches the development and preview servers as it reaches the deployed site; without one,
  // the file has the type that Cloudflare gives a `.gz` (web/tools/check_deploy_headers.mjs expects the same).
  it('serves an engine file as stored, with the type of a rule of _headers or else ENGINE_FILE_TYPE', () => {
    const bytes = new Uint8Array([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]);
    const reactors: Reactors = {
      dir: '/mock-reactors',
      serial: reactorFile('serial', { bytes, sha256: 'a'.repeat(64), artifactSha256: 'a'.repeat(64) }),
      threads: reactorFile('threads', { bytes, sha256: 'b'.repeat(64), artifactSha256: 'b'.repeat(64) }),
    };
    const plugin = losatEngine({ reactors });
    (plugin.configResolved as (config: unknown) => void)({ base: '/', command: 'serve', root: APP_ROOT, build: { outDir: 'dist' } });
    let middleware: ((request: unknown, response: unknown, next: () => void) => void) | undefined;
    (plugin.configureServer as (server: unknown) => void)({ middlewares: { use: (use: typeof middleware) => (middleware = use) } });
    const request = { url: `/${reactors.serial.path}`, method: 'GET', headers: {} };
    const next = () => {
      throw new Error('the engine file was not served');
    };

    const plain = response();
    middleware!(request, plain, next);
    expect(plain.headers.get('content-type')).toBe(ENGINE_FILE_TYPE);
    expect(plain.headers.has('content-encoding')).toBe(false);
    expect(plain.sent.body).toEqual(reactors.serial.file);

    const typed = response();
    typed.setHeader('Content-Type', 'application/octet-stream');
    middleware!(request, typed, next);
    expect(typed.headers.get('content-type')).toBe('application/octet-stream');
    expect(typed.sent.body).toEqual(reactors.serial.file);
  });
});
