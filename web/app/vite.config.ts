import { defineConfig } from 'vitest/config';
import vue from '@vitejs/plugin-vue';
import type { Plugin } from 'vite';
import { HEADERS_FILE, parseHeadersFile, pathHeaders, siteHeaders } from './build/headers.ts';
import { readFileSync } from 'node:fs';
import { findReactors, losatEngine } from './build/reactors.ts';
import { losatNotices } from './build/notices.ts';
import { losatRelease } from './build/release.ts';
import { losatAnalytics } from './build/analytics.ts';
import { engineVersion } from '../packages/losat/build/build.ts';
import { ENTRY_FOLDER } from './src/domain/release.ts';

const headers = siteHeaders();
const rules = parseHeadersFile(readFileSync(HEADERS_FILE, 'utf8'));
const reactors = findReactors();
// The license and the notices, with the npm packages of the main and the worker bundles.
const notices = losatNotices();
// The dev server injects component styles as inline <style> elements, which the
// production CSP forbids. It therefore serves the isolation headers without the CSP;
// `vite preview` (used by the E2E tests) serves the production headers unchanged.
const withoutCsp = (values: Record<string, string>) =>
  Object.fromEntries(Object.entries(values).filter(([name]) => name !== 'Content-Security-Policy'));
const devHeaders = withoutCsp(headers);

/** Where the build puts the script and the style sheet that index.html names; all else that Vite writes goes to assets/. */
const entry = ENTRY_FOLDER.slice(1);

/**
 * The headers on every response of a server, 304 Not Modified included, with the rules of
 * `_headers` that match the path (the engine modules' caching). Vite's `headers` options do
 * not reach a 304, and WebKit judges a revalidated worker script by the headers of the 304:
 * without Cross-Origin-Embedder-Policy and Cross-Origin-Resource-Policy there, it refuses
 * the Engine worker that a cancel starts again (S12).
 */
function headersOnEveryResponse(): Plugin {
  const set = (res: { setHeader(name: string, value: string): unknown }, values: Record<string, string>) => {
    for (const [name, value] of Object.entries(values)) res.setHeader(name, value);
  };
  const of = (url: string | undefined) => pathHeaders(new URL(url ?? '/', 'http://localhost').pathname, rules);
  return {
    name: 'losat-headers-on-every-response',
    configureServer(server) {
      server.middlewares.use((req, res, next) => {
        set(res, withoutCsp(of(req.url)));
        next();
      });
    },
    configurePreviewServer(server) {
      server.middlewares.use((req, res, next) => {
        set(res, of(req.url));
        next();
      });
    },
  };
}

export default defineConfig({
  // The engine modules (LOSAT_WEB_REACTORS); the worker bundles read the same description.
  // The headers first, so that they reach the engine modules that losatEngine serves in dev.
  plugins: [
    headersOnEveryResponse(),
    vue(),
    losatEngine({ reactors }),
    notices.site,
    losatAnalytics(),
    losatRelease({ workerPlugins: () => [notices.worker()] }),
  ],
  define: { __LOSAT_TEST_HOOKS__: 'false', __LOSAT_VERSION__: JSON.stringify(engineVersion()) },
  server: { headers: devHeaders },
  preview: { headers },
  worker: { format: 'es', plugins: () => [losatEngine({ reactors, emit: false }), notices.worker()] },
  // No module preload polyfill. The chunks that load after the main one (the Results tab, the four
  // tools, the subject sets of the small examples, the -html text of domain/outfmt0-html.ts) are
  // fetched by import(); Vite's preload helper, which calls it, adds modulepreload links for the
  // chunks they share, and a browser without modulepreload fetches those when the import reaches
  // them: the polyfill would only fetch them earlier there. Its code (adapted from es-module-shims)
  // has no notice in the site (build/notices.ts stops the build if it comes back). The preload helper
  // is in the main chunk with the notices of Vite and Rolldown (build/notices.ts, VIRTUAL_OWNERS).
  build: {
    target: 'es2022',
    modulePreload: { polyfill: false },
    rolldownOptions: {
      output: {
        entryFileNames: `${entry}[name]-[hash].js`,
        // Vite names index.html as the source of its script's style sheet. web/tools/check_web_dist.mjs checks the built page.
        assetFileNames: ({ originalFileNames }) => `${originalFileNames.includes('index.html') ? entry : 'assets/'}[name]-[hash][extname]`,
      },
    },
  },
  test: {
    include: ['tests/unit/**/*.test.ts'],
    setupFiles: ['tests/unit/support/setup.ts'],
    environment: 'node',
  },
});
