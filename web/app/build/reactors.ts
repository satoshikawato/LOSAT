// The engine reactors (docs/web/abi_v2.md §2) enter the build from the directory that
// web/adapter/tools/build_reactors.py writes: `LOSAT_WEB_REACTORS=<output dir>`. The
// package's reader (web/packages/losat/build/reactors.ts) checks the two modules against the
// SHA-256 of that build's artifacts.json and guards the threaded one; the plugin writes each module
// into the build compressed with gzip, as engine/losat-web-<serial|threads>-<16 hex of the module's
// SHA-256>.wasm.gz (engineFile), and provides their URLs and the modules' digests and sizes to the
// application as the module `virtual:losat-engine`. A static host takes no file over 25 MiB, and the
// threaded module alone is more (line WPUB DECISIONS 13); the loader decompresses every module
// (web/packages/losat/src/infra/reactor/instance.ts, loadReactor). Without the variable, the
// build has no engine (ENGINE_ASSETS is null) and the application uses the FakeEngine, with its
// banner (web/AGENTS.md rule 7). The FakeEngine and the fake readers of the Data worker come from
// the modules `virtual:losat-fake-engine` and `virtual:losat-fake-data`, which import them only in a
// build without the engine: a build with it carries none of their code and none of the descriptions
// (describe.json, the -xmlhelp files) that they read.
import { readFileSync } from 'node:fs';
import type { IncomingMessage, ServerResponse } from 'node:http';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { constants, gzipSync } from 'node:zlib';
import type { Plugin } from 'vite';
import { REACTOR_KINDS, REACTORS_ENV, readReactors, type ReactorBytes, type ReactorKind } from '../../packages/losat/build/reactors.ts';

export { REACTORS_ENV };

const VIRTUAL_ID = 'virtual:losat-engine';
const RESOLVED_ID = `\0${VIRTUAL_ID}`;
const VIRTUAL_FAKE_ENGINE_ID = 'virtual:losat-fake-engine';
const RESOLVED_FAKE_ENGINE_ID = `\0${VIRTUAL_FAKE_ENGINE_ID}`;
const VIRTUAL_FAKE_DATA_ID = 'virtual:losat-fake-data';
const RESOLVED_FAKE_DATA_ID = `\0${VIRTUAL_FAKE_DATA_ID}`;
const FAKE_ENGINE_MODULE = fileURLToPath(new URL('../src/infra/fake/fake-engine.ts', import.meta.url));
const FAKE_FASTA_MODULE = fileURLToPath(new URL('../src/infra/fake/fake-fasta.ts', import.meta.url));
const NAMES = REACTOR_KINDS;

/**
 * The type that the development and preview servers and the E2E harness give an engine file: the one Cloudflare gives
 * a name that ends in `.gz` (web/tools/check_deploy_headers.mjs checks the deployed site), so that they answer as the
 * site does. Never with `Content-Encoding`: the browser would decompress the file before the loader does.
 */
export const ENGINE_FILE_TYPE = 'application/gzip';

/** A name of an engine file in a build: the kind of module and the first 16 hex digits of the module's SHA-256. */
const ENGINE_FILE_NAME = /^engine\/losat-web-(?:serial|threads)-[0-9a-f]{16}\.wasm\.gz$/;

export interface ReactorFile extends ReactorBytes {
  /** The file name in the build: engine/losat-web-<kind>-<16 hex of `sha256`>.wasm.gz. */
  readonly name: string;
  /** The file's bytes: the module (`bytes`, whose SHA-256 is `sha256`) compressed with gzip -9. */
  readonly file: Uint8Array;
}

export interface Reactors {
  readonly dir: string;
  readonly serial: ReactorFile;
  readonly threads: ReactorFile;
}

/** The reactors named by LOSAT_WEB_REACTORS, or undefined when it is not set. */
export function findReactors(env: NodeJS.ProcessEnv = process.env): Reactors | undefined {
  const value = env[REACTORS_ENV];
  if (value === undefined || value === '') return undefined;
  const build = readReactors(value);
  return { dir: build.dir, serial: engineFile('serial', build.serial), threads: engineFile('threads', build.threads) };
}

/**
 * The engine file of a module: gzip at level 9 (Node's zlib), with no file name and modification time 0 in its header
 * (Node writes none), and the header's operating-system byte set to 255 ("unknown", RFC 1952 §2.3.1), which zlib
 * otherwise takes from the system it was built for. So the file depends on no time, name or system; only another zlib
 * could compress the same module otherwise, and the name, the SHA-256 check and what compiles stay the module's.
 */
export function engineFile(kind: ReactorKind, module: ReactorBytes): ReactorFile {
  const file = gzipSync(module.bytes, { level: constants.Z_BEST_COMPRESSION });
  file[9] = 255;
  return { ...module, name: `engine/losat-web-${kind}-${module.sha256.slice(0, 16)}.wasm.gz`, file };
}

/**
 * Answers a request for an engine file: `file`, with the type of ENGINE_FILE_TYPE and an ETag of its name (which
 * names the module it holds), and 304 to a request that has that ETag already. The headers of `_headers` (the
 * isolation headers and the engine's caching) are set by the server's own middleware (vite.config.ts).
 */
function sendEngineFile(request: IncomingMessage, response: ServerResponse, name: string, file: Uint8Array): void {
  const etag = `"${name.slice(name.lastIndexOf('/') + 1)}"`;
  response.setHeader('ETag', etag);
  if (request.headers['if-none-match'] === etag) {
    response.statusCode = 304;
    response.end();
    return;
  }
  response.setHeader('Content-Type', ENGINE_FILE_TYPE);
  response.setHeader('Content-Length', String(file.length));
  response.end(request.method === 'HEAD' ? undefined : file);
}

/**
 * The plugin. `emit` writes the engine files into the build; worker bundles use the same
 * plugin with `emit: false`, because the main bundle already writes them. Pass the same
 * `reactors` (findReactors()) to both, so that the modules are read, guarded and compressed once.
 */
export function losatEngine(options: { readonly reactors?: Reactors | undefined; readonly emit?: boolean } = {}): Plugin {
  const reactors = 'reactors' in options ? options.reactors : findReactors();
  const emit = options.emit ?? true;
  let base = '/';
  let building = false;
  let outDir = 'dist';
  return {
    name: 'losat-engine',
    configResolved(config) {
      base = config.base;
      building = config.command === 'build';
      outDir = resolve(config.root, config.build.outDir);
    },
    resolveId(id) {
      if (id === VIRTUAL_ID) return RESOLVED_ID;
      if (id === VIRTUAL_FAKE_ENGINE_ID) return RESOLVED_FAKE_ENGINE_ID;
      if (id === VIRTUAL_FAKE_DATA_ID) return RESOLVED_FAKE_DATA_ID;
      return undefined;
    },
    load(id) {
      if (id === RESOLVED_FAKE_ENGINE_ID) {
        if (reactors !== undefined) return 'export const createFakeEngine = null;\n';
        return `import { FakeEngine } from ${JSON.stringify(FAKE_ENGINE_MODULE)};\nexport const createFakeEngine = (options) => new FakeEngine(options);\n`;
      }
      if (id === RESOLVED_FAKE_DATA_ID) {
        if (reactors !== undefined) return 'export const createFakeDataParts = null;\n';
        return (
          `import { FakeInputChecker, FakeScanner } from ${JSON.stringify(FAKE_FASTA_MODULE)};\n` +
          'export const createFakeDataParts = () => ({ scanner: new FakeScanner(), checker: new FakeInputChecker() });\n'
        );
      }
      if (id !== RESOLVED_ID) return undefined;
      if (reactors === undefined) return 'export const ENGINE_ASSETS = null;\n';
      // The URL is the gzip file's; the SHA-256 and the size are the module's, the bytes that compile.
      const asset = (file: ReactorFile) => ({
        url: `${base}${file.name}`,
        sha256: file.sha256,
        size: file.bytes.length,
        artifactSha256: file.artifactSha256,
        ...(file.transform === undefined ? {} : { transform: file.transform }),
      });
      const assets = { serial: asset(reactors.serial), threads: asset(reactors.threads) };
      return `export const ENGINE_ASSETS = Object.freeze(${JSON.stringify(assets)});\n`;
    },
    buildStart() {
      if (!emit || !building || reactors === undefined) return;
      for (const kind of NAMES) {
        const file = reactors[kind];
        this.emitFile({ type: 'asset', fileName: file.name, source: file.file });
      }
    },
    configureServer(server) {
      // The development server serves the engine files that this plugin compressed.
      server.middlewares.use((request: IncomingMessage, response: ServerResponse, next: () => void) => {
        const file = reactors === undefined ? undefined : NAMES.map((kind) => reactors[kind]).find((f) => request.url === `${base}${f.name}`);
        if (file === undefined) {
          next();
          return;
        }
        sendEngineFile(request, response, file.name, file.file);
      });
    },
    configurePreviewServer(server) {
      // `vite preview` serves the engine files of the build here, before its file server, which would mark a name that
      // ends in `.gz` `Content-Encoding: gzip` and give it the type of the name before `.gz` (application/wasm).
      server.middlewares.use((request: IncomingMessage, response: ServerResponse, next: () => void) => {
        const path = new URL(request.url ?? '/', 'http://localhost').pathname;
        const name = path.startsWith(base) ? path.slice(base.length) : '';
        if (!ENGINE_FILE_NAME.test(name)) {
          next();
          return;
        }
        let file: Uint8Array;
        try {
          file = readFileSync(join(outDir, name));
        } catch {
          next();
          return;
        }
        sendEngineFile(request, response, name, file);
      });
    },
  };
}
