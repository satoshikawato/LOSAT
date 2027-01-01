// Builds the npm package `losat` into dist/ (plan LIB-4, docs/losat_library_surface_plan.md §4.2):
//
// - the JavaScript and the type declarations of src/ (tsc, tsconfig.build.json), with the test
//   hooks of the Engine worker defined as false, as LOSAT Web's build defines them
//   (src/test-hooks.d.ts; web/app/vite.config.ts);
// - the two reactors of LOSAT_WEB_REACTORS (web/adapter/tools/build_reactors.py's output), read
//   (without their function names) and guarded by build/reactors.ts as LOSAT Web's build reads them, each as the gzip file that
//   engineFile makes of it, as LOSAT Web's build writes it (reactors/losat-web-<kind>.wasm.gzip;
//   loadReactor decompresses it), with their identity record (reactors/artifacts.json) and
//   reactors/index.js, which gives the files' URLs and the modules' digests and sizes as
//   ENGINE_ASSETS;
// - abi.json: the package's version, the engine's version (LOSAT/Cargo.toml; the package's
//   version must be the same) and the ABI version that the serial reactor reports
//   (`losat_web2_abi_version`, read here through the package's own host);
// - package.json for publishing (its exports name dist's files), README.md, LICENSE, and the
//   notices of the code from other projects (THIRD_PARTY_NOTICES) and of the code the reactors
//   link (THIRD_PARTY_LICENSES), from the repository's root.
//
// `npm pack` and `npm publish` run in dist/. Publishing is the maintainer's act (plan §4.2).
import { execFileSync } from 'node:child_process';
import { copyFileSync, mkdirSync, readdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { join } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { engineFile, REACTOR_KINDS, REACTORS_ENV, readReactors, type EngineFile } from './reactors.ts';

const PACKAGE = fileURLToPath(new URL('..', import.meta.url));
const DIST = join(PACKAGE, 'dist');
const REPOSITORY = join(PACKAGE, '../../..');
const TEST_HOOKS = '__LOSAT_TEST_HOOKS__';

interface Manifest {
  readonly name: string;
  readonly version: string;
  readonly description: string;
  readonly license: string;
  readonly repository: unknown;
  readonly dependencies: Readonly<Record<string, string>>;
}

/** The version of the engine crate (LOSAT/Cargo.toml [package]). */
export function engineVersion(): string {
  let section = '';
  for (const line of readFileSync(join(REPOSITORY, 'LOSAT/Cargo.toml'), 'utf8').split('\n')) {
    const header = /^\s*\[([^\]]+)\]\s*$/.exec(line);
    if (header !== null) section = header[1]!.trim();
    const version = section === 'package' ? /^\s*version\s*=\s*"([^"]+)"/.exec(line)?.[1] : undefined;
    if (version !== undefined) return version;
  }
  throw new Error('LOSAT/Cargo.toml has no [package] version');
}

/** The files under `dir`, relative to it, with forward slashes. */
function files(dir: string, prefix = ''): string[] {
  return readdirSync(dir, { withFileTypes: true }).flatMap((entry) =>
    entry.isDirectory() ? files(join(dir, entry.name), `${prefix}${entry.name}/`) : [`${prefix}${entry.name}`],
  );
}

/**
 * The offsets of the identifiers `name` in the JavaScript `text` (comments and strings excluded).
 * Each must be a reference to the global, as `if (name)` or `name ? a : b` are: a property, a
 * declaration or a shorthand property of that name is refused, because `false` cannot stand there.
 */
export function identifierOffsets(text: string, name: string): number[] {
  const ts = createRequire(import.meta.url)('typescript') as typeof import('typescript');
  const source = ts.createSourceFile('module.js', text, ts.ScriptTarget.Latest, true, ts.ScriptKind.JS);
  const offsets: number[] = [];
  const visit = (node: import('typescript').Node): void => {
    if (ts.isIdentifier(node) && node.text === name) {
      const parent = node.parent;
      const named = (ts.isPropertyAccessExpression(parent) && parent.name === node) || ts.isShorthandPropertyAssignment(parent) ||
        ((ts.isPropertyAssignment(parent) || ts.isVariableDeclaration(parent) || ts.isFunctionDeclaration(parent) || ts.isParameter(parent) ||
          ts.isBindingElement(parent) || ts.isMethodDeclaration(parent) || ts.isPropertyDeclaration(parent)) && parent.name === node);
      if (named) throw new Error(`${name} at ${node.getStart(source)} is not a reference to the global flag`);
      offsets.push(node.getStart(source));
    }
    ts.forEachChild(node, visit);
  };
  visit(source);
  return offsets;
}

/** Replaces the test hooks' flag by `false` in the emitted JavaScript; returns how many it replaced. */
function defineTestHooks(): number {
  let replaced = 0;
  for (const file of files(DIST)) {
    if (!file.endsWith('.js')) continue;
    const path = join(DIST, file);
    let text = readFileSync(path, 'utf8');
    const offsets = identifierOffsets(text, TEST_HOOKS);
    for (const offset of offsets.reverse()) text = `${text.slice(0, offset)}false${text.slice(offset + TEST_HOOKS.length)}`;
    if (offsets.length > 0) writeFileSync(path, text);
    replaced += offsets.length;
  }
  return replaced;
}

/** The asset of an engine file: the URL is the file's; the SHA-256 and the size are the module's, the bytes that compile. */
function assetSource(kind: string, reactor: EngineFile): string {
  const fields = [
    `url: new URL('./${reactor.name}', import.meta.url).href`,
    `sha256: '${reactor.sha256}'`,
    `size: ${reactor.bytes.length}`,
    `artifactSha256: '${reactor.artifactSha256}'`,
    ...(reactor.transform === undefined ? [] : [`transform: ${JSON.stringify(reactor.transform)}`]),
  ];
  return `  ${kind}: Object.freeze({\n${fields.map((field) => `    ${field},\n`).join('')}  }),\n`;
}

export async function build(env: NodeJS.ProcessEnv = process.env): Promise<void> {
  const manifest = JSON.parse(readFileSync(join(PACKAGE, 'package.json'), 'utf8')) as Manifest;
  const engine = engineVersion();
  if (manifest.version !== engine) {
    throw new Error(`package.json has version ${manifest.version}, but the engine (LOSAT/Cargo.toml) has ${engine}: the package takes the engine's version`);
  }
  const directory = env[REACTORS_ENV];
  if (directory === undefined || directory === '') {
    throw new Error(`set ${REACTORS_ENV} to the output directory of web/adapter/tools/build_reactors.py: the package carries the two reactors`);
  }
  const reactors = readReactors(directory);

  rmSync(DIST, { recursive: true, force: true });
  const tsc = createRequire(import.meta.url).resolve('typescript/bin/tsc');
  execFileSync(process.execPath, [tsc, '-p', join(PACKAGE, 'tsconfig.build.json')], { stdio: 'inherit' });
  if (defineTestHooks() === 0) throw new Error(`no ${TEST_HOOKS} in the emitted JavaScript: the Engine worker's test hooks moved`);

  const at = join(DIST, 'reactors');
  mkdirSync(at, { recursive: true });
  const files = { serial: engineFile('serial', reactors.serial), threads: engineFile('threads', reactors.threads) };
  for (const kind of REACTOR_KINDS) writeFileSync(join(at, files[kind].name), files[kind].file);
  // The record of build_reactors.py as it wrote it (its digests are those of the artifacts, before the names go and the guard comes).
  copyFileSync(join(reactors.dir, 'artifacts.json'), join(at, 'artifacts.json'));
  writeFileSync(
    join(at, 'index.js'),
    '// The two reactors of this package (written by build/build.ts), each compressed with gzip. A bundler that\n' +
      '// follows `new URL(..., import.meta.url)` copies the files into its build.\n' +
      `export const ENGINE_ASSETS = Object.freeze({\n${REACTOR_KINDS.map((kind) => assetSource(kind, files[kind])).join('')}});\n`,
  );
  writeFileSync(
    join(at, 'index.d.ts'),
    "import type { EngineAssets } from '../index.js';\n\n/** The URLs, sizes and SHA-256 of this package's two reactors. */\nexport declare const ENGINE_ASSETS: EngineAssets;\n",
  );

  // The ABI version, from the serial reactor through the package's own host.
  const host = (await import(pathToFileURL(join(DIST, 'index.js')).href)) as typeof import('../src/index.ts');
  const compiled = await host.compileReactor(reactors.serial.bytes);
  const { abi } = await host.instantiateSerial(compiled.module);
  const abiVersion = abi.abiVersion();
  writeFileSync(join(DIST, 'abi.json'), `${JSON.stringify({ package: manifest.version, engine, abi_version: abiVersion }, null, 2)}\n`);

  const entry = (path: string) => ({ types: `./${path}.d.ts`, default: `./${path}.js` });
  const published = {
    name: manifest.name,
    version: manifest.version,
    description: manifest.description,
    license: manifest.license,
    repository: manifest.repository,
    type: 'module',
    exports: {
      '.': entry('index'),
      './domain': entry('domain/index'),
      './ports': entry('ports/index'),
      './reactors': entry('reactors/index'),
      './reactors/*.wasm.gzip': './reactors/*.wasm.gzip',
      './reactors/artifacts.json': './reactors/artifacts.json',
      './abi.json': './abi.json',
    },
    dependencies: manifest.dependencies,
  };
  writeFileSync(join(DIST, 'package.json'), `${JSON.stringify(published, null, 2)}\n`);
  copyFileSync(join(PACKAGE, 'README.md'), join(DIST, 'README.md'));
  copyFileSync(join(REPOSITORY, 'LICENSE'), join(DIST, 'LICENSE'));
  copyFileSync(join(REPOSITORY, 'THIRD_PARTY_NOTICES'), join(DIST, 'THIRD_PARTY_NOTICES'));
  copyFileSync(join(REPOSITORY, 'THIRD_PARTY_LICENSES'), join(DIST, 'THIRD_PARTY_LICENSES'));
}

if (process.argv[1] !== undefined && import.meta.url === pathToFileURL(process.argv[1]).href) await build();
