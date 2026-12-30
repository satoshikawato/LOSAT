// The release of a production build of the site (requirement REQ-17): /release.json, the id of the release in index.html
// (release-list.ts), and the service worker /sw.js (src/infra/service-worker/).
//
// The list is written in closeBundle, after every other plugin's: by then the site is complete in the output folder. The
// files of public/ came first (Vite copies them before it writes the bundle), and the engine files (reactors.ts), the
// notices (notices.ts) and sw.js are assets of the bundle. The list is of what is in the folder, and the build fails
// when that is not exactly the bundle's files and public/'s, or when the list does not hold after it is written.
//
// The service worker is a bundle of its own, one classic script: a browser that has no module workers takes it, and it
// has one fixed name, which the browser asks for again to find a new version.
import { existsSync } from 'node:fs';
import { resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { build, type Plugin, type Rollup } from 'vite';
import { engineVersion } from '../../packages/losat/build/build.ts';
import { RELEASE_LIST_PATH, SERVICE_WORKER_PATH } from '../src/domain/release.ts';
import { filesUnder, releaseErrors, writeRelease } from './release-list.ts';

const SERVICE_WORKER = fileURLToPath(new URL('../src/infra/service-worker/service-worker.ts', import.meta.url));

/** The service worker's one script. `plugins`: those of its bundle. */
async function serviceWorkerScript(root: string, mode: string, target: string | false | readonly string[], plugins: Plugin[]): Promise<string> {
  const fileName = SERVICE_WORKER_PATH.slice(1);
  const built = (await build({
    root,
    mode,
    configFile: false,
    publicDir: false,
    logLevel: 'warn',
    plugins,
    build: {
      write: false,
      target: target as string | false | string[],
      modulePreload: false,
      rolldownOptions: { input: SERVICE_WORKER, output: { format: 'iife', entryFileNames: fileName } },
    },
  })) as Rollup.RollupOutput;
  const [chunk, ...others] = built.output;
  if (others.length > 0 || chunk.imports.length + chunk.dynamicImports.length > 0) {
    throw new Error(`the service worker must be one script, but its build has ${built.output.map((file) => file.fileName).join(', ')}`);
  }
  return chunk.code;
}

/**
 * The plugin. `workerPlugins`: the plugins of the service worker's bundle, as Vite's `worker.plugins` are those of the
 * other workers (the notices list the packages of every bundle).
 */
export function losatRelease(options: { readonly workerPlugins?: () => Plugin[] } = {}): Plugin {
  let root = '';
  let mode = 'production';
  let target: string | false | readonly string[] = 'es2022';
  let dist = '';
  let publicDir = '';
  /** The files of the bundle on disk; undefined until they are written, so that a build that failed gets no list. */
  let written: readonly string[] | undefined;
  return {
    name: 'losat-release',
    apply: 'build',
    // Rolldown makes the digest in a chunk's name from code that names each module relative to `cwd`, by default the
    // folder that the build was started in: one tree would give two releases.
    config: (user) => ({ build: { rolldownOptions: { cwd: resolve(user.root ?? '.') } } }),
    configResolved(config) {
      ({ root, mode, publicDir } = config);
      if (!config.build.copyPublicDir) publicDir = '';
      if (config.build.target !== undefined) target = config.build.target;
      dist = resolve(root, config.build.outDir);
    },
    async buildStart() {
      written = undefined;
      const source = await serviceWorkerScript(root, mode, target, options.workerPlugins?.() ?? []);
      this.emitFile({ type: 'asset', fileName: SERVICE_WORKER_PATH.slice(1), source });
    },
    writeBundle(_, bundle) {
      written = Object.keys(bundle);
    },
    closeBundle: {
      order: 'post',
      sequential: true,
      handler() {
        if (written === undefined) return;
        const expected = new Set(written);
        if (publicDir !== '' && existsSync(publicDir)) for (const file of filesUnder(publicDir)) expected.add(file.rel);
        const found = new Set(filesUnder(dist).map((file) => file.rel));
        const errors = [
          ...[...expected].filter((rel) => !found.has(rel)).map((rel) => `${rel} is not in the site`),
          ...[...found].filter((rel) => !expected.has(rel)).map((rel) => `${rel} is in the site, but this build did not write it`),
        ];
        if (errors.length === 0) {
          writeRelease(dist, engineVersion());
          errors.push(...releaseErrors(dist));
        }
        if (errors.length > 0) throw new Error(`the release of ${dist} is not complete (${RELEASE_LIST_PATH}):\n${errors.join('\n')}`);
      },
    },
  };
}
