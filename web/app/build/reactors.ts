// The engine reactors (docs/web/abi_v2.md §2) enter the build from the directory that
// web/adapter/tools/build_reactors.py writes: `LOSAT_WEB_REACTORS=<output dir>`. The
// package's reader (web/packages/losat/build/reactors.ts) checks the two modules against the
// SHA-256 of that build's artifacts.json, leaves their function names out and guards the threaded one; the plugin writes each module
// into the build as the gzip file that the package's engineFile makes of it, as the package's own
// build does, at engine/losat-web-<serial|threads>-<16 hex of the module's SHA-256>.wasm.gzip, and
// provides their URLs and the modules' digests and sizes to the application as the module
// `virtual:losat-engine`. A static host takes no file over 25 MiB, and both modules are larger
// (record DW-58 of docs/losat_web_gui_plan.md); the loader decompresses every module
// (web/packages/losat/src/infra/reactor/instance.ts, loadReactor). Without the variable, the
// build has no engine (ENGINE_ASSETS is null) and the application uses the FakeEngine, with its
// banner (web/AGENTS.md rule 7). The FakeEngine and the fake readers of the Data worker come from
// the modules `virtual:losat-fake-engine` and `virtual:losat-fake-data`, which import them only in a
// build without the engine: a build with it carries none of their code and none of the descriptions
// (describe.json, the -xmlhelp files) that they read.
import type { IncomingMessage, ServerResponse } from 'node:http';
import { fileURLToPath } from 'node:url';
import type { Plugin } from 'vite';
import {
  engineFile,
  REACTOR_KINDS,
  REACTORS_ENV,
  readReactors,
  type EngineFile,
  type ReactorBytes,
  type ReactorKind,
} from '../../packages/losat/build/reactors.ts';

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

export interface ReactorFile extends EngineFile {
  /** Where the build has the file: engine/<name>, `name` being losat-web-<kind>-<16 hex of `sha256`>.wasm.gzip. */
  readonly path: string;
}

export interface Reactors {
  readonly dir: string;
  readonly serial: ReactorFile;
  readonly threads: ReactorFile;
}

/** The reactors named by LOSAT_WEB_REACTORS, or undefined when it is not set. Each file is compressed when first read. */
export function findReactors(env: NodeJS.ProcessEnv = process.env): Reactors | undefined {
  const value = env[REACTORS_ENV];
  if (value === undefined || value === '') return undefined;
  const build = readReactors(value);
  return { dir: build.dir, serial: reactorFile('serial', build.serial), threads: reactorFile('threads', build.threads) };
}

/** The engine file of a module (engineFile, named by the module's SHA-256) and where the build has it. */
export function reactorFile(kind: ReactorKind, module: ReactorBytes): ReactorFile {
  const file = engineFile(kind, module, { digest: true });
  // Not a spread: that would compress the module now.
  return Object.assign(file, { path: `engine/${file.name}` });
}

/**
 * Answers a request of the development server for an engine file: `file` as it is, with an ETag of its name (which
 * names the module it holds), and 304 to a request that has that ETag already. The headers of `_headers` (the isolation
 * headers, the engine's type and caching) are set by the server's own middleware (vite.config.ts) before this one.
 */
function sendEngineFile(request: IncomingMessage, response: ServerResponse, name: string, file: Uint8Array): void {
  const etag = `"${name.slice(name.lastIndexOf('/') + 1)}"`;
  response.setHeader('ETag', etag);
  if (request.headers['if-none-match'] === etag) {
    response.statusCode = 304;
    response.end();
    return;
  }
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
  return {
    name: 'losat-engine',
    configResolved(config) {
      base = config.base;
      building = config.command === 'build';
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
          `import { FakeInputChecker, FakeLetterReader, FakeScanner } from ${JSON.stringify(FAKE_FASTA_MODULE)};\n` +
          'export const createFakeDataParts = () => ({ scanner: new FakeScanner(), checker: new FakeInputChecker(), letters: new FakeLetterReader() });\n'
        );
      }
      if (id !== RESOLVED_ID) return undefined;
      if (reactors === undefined) return 'export const ENGINE_ASSETS = null;\n';
      // The URL is the gzip file's; the SHA-256 and the size are the module's, the bytes that compile.
      const asset = (file: ReactorFile) => ({
        url: `${base}${file.path}`,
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
        this.emitFile({ type: 'asset', fileName: file.path, source: file.file });
      }
    },
    configureServer(server) {
      // The development server serves the engine files that this plugin compressed.
      server.middlewares.use((request: IncomingMessage, response: ServerResponse, next: () => void) => {
        const file = reactors === undefined ? undefined : NAMES.map((kind) => reactors[kind]).find((f) => request.url === `${base}${f.path}`);
        if (file === undefined) {
          next();
          return;
        }
        sendEngineFile(request, response, file.path, file.file);
      });
    },
  };
}
