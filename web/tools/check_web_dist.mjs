#!/usr/bin/env node
// Pre-deploy bundle checks for LOSAT Web (`web/app/dist/` -> Cloudflare Workers Static Assets).
//
// Checks performed before uploading static files:
//   1. Required site assets and license notices exist and are non-empty.
//   2. Both real engine modules are present, each compressed with gzip as
//      `engine/losat-web-<serial|threads>-<16 hex>.wasm.gzip` (app/build/reactors.ts), and referenced
//      by the built JS (no FakeEngine build): each file decompresses as gzip to a Wasm module whose
//      SHA-256 starts with the 16 hex digits of its name, and dist/engine/ holds no other file (no
//      `.wasm` module that is not compressed).
//   3. Every file, the engine files included, is under Cloudflare's 25 MiB static-asset limit
//      (warn at >= 85%) and total file count is under the Free-tier 20,000-file limit. The limit
//      is on the file as stored and served: an engine file is the compressed module.
//   4. `dist/_headers` matches `web/app/public/_headers` byte for byte and stays within
//      Cloudflare's `_headers` rule and line-length limits; it lets browsers keep `/engine/*` for good
//      (`immutable`), `/assets/*` for at least a day (a tab that has lost its connection needs its worker
//      scripts) and at most a week, and nothing else longer than a week: the host gives a missing file the headers
//      of its path, so a browser keeps "not found" as long. It lets them keep no file whose name carries no digest
//      of its content, nor a file that index.html names, whose script imports no other file statically: the page
//      would stay empty. It has Cloudflare send the page as it was built (`no-transform`).
//   5. No build-machine path leaks into shipped JS, CSS, HTML, Wasm (the decompressed engine
//      modules), or manifest files.
//   6. `release.json` lists exactly the files of dist (but `_headers`, `sw.js`, itself and the files that only
//      crawlers read: app/build/release-list.ts, OUTSIDE_THE_LIST), each with its SHA-256 and size, and the rules of `_headers`; its id is the one that these give and that `index.html`
//      names (app/build/release-list.ts, the check that the build makes of itself); `sw.js` is one classic script.
//   7. A file that the site loads by itself carries a digest of its content in its name, so that no page can
//      load a file of another release under a name of its own. The exceptions are the icons and the manifest
//      that `index.html` links.
//   8. `index.html` holds one measurement ID of Google Analytics, as a build that counts visits writes it
//      (app/build/analytics.ts), or none.

import { createHash } from 'node:crypto';
import { existsSync, readdirSync, readFileSync, statSync } from 'node:fs';
import { dirname, extname, join, posix, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { Script } from 'node:vm';
import { gunzipSync } from 'node:zlib';
import { analyticsTagError } from '../app/build/analytics.ts';
import { assetsCachingHolds, KEPT_AT_MOST_SECONDS, keptSeconds, parseHeadersFile, pathHeaders } from '../app/build/headers.ts';
import { filesUnder, OUTSIDE_THE_LIST, releaseErrors } from '../app/build/release-list.ts';
import { ENTRY_FOLDER } from '../app/src/domain/release.ts';

export { parseHeadersFile, pathHeaders };

/** Cloudflare Workers Static Assets per-file size limit (25 MiB). */
export const CLOUDFLARE_ASSET_MAX_BYTES = 25 * 1024 * 1024;
/** Warning threshold (85% of 25 MiB). */
export const CLOUDFLARE_ASSET_WARN_BYTES = Math.floor(CLOUDFLARE_ASSET_MAX_BYTES * 0.85);
/** Cloudflare Workers Static Assets file-count limit on the Free plan. */
export const CLOUDFLARE_ASSET_MAX_FILES = 20_000;
/** Cloudflare `_headers` limits. */
export const CLOUDFLARE_HEADERS_MAX_RULES = 100;
export const CLOUDFLARE_HEADERS_MAX_LINE_CHARS = 2_000;

export const REQUIRED_DIST_FILES = [
  'index.html',
  '_headers',
  'release.json',
  'sw.js',
  'manifest.webmanifest',
  'favicon.svg',
  'favicon-32.png',
  'apple-touch-icon.png',
  'icon-192.png',
  'icon-512.png',
  'icon-maskable-512.png',
  'robots.txt',
  'sitemap.xml',
  'llms.txt',
  'card.png',
  'LICENSE.txt',
  'THIRD_PARTY_NOTICES.txt',
  'THIRD_PARTY_LICENSES.txt',
  'THIRD_PARTY_LICENSES_FONTS.txt',
  'THIRD_PARTY_LICENSES_NPM.txt',
];

const WASM_MAGIC = Buffer.from([0x00, 0x61, 0x73, 0x6d]);
const GZIP_MAGIC = Buffer.from([0x1f, 0x8b]);
// The engine files (app/build/reactors.ts): `<kind>-` and the first 16 hex digits of the SHA-256
// of the module, which the file holds compressed with gzip.
const ENGINE_NAME_RE = /^losat-web-(serial|threads)-([0-9a-f]{16})\.wasm\.gzip$/;
// A name that carries a digest of its content: Vite's end in `-`, 8 characters of it and one
// extension, the engine files' in `-`, 16 hex digits of their module's SHA-256 and `.wasm.gzip`
// (app/build/reactors.ts), the only tail of two extensions taken. An English word of 8 letters
// fits too (`inter-variable.woff2`), so a file that the build copies from public/ under its own
// name is judged by where it comes from, not by this.
const DIGEST_NAME_RE = /-(?:[A-Za-z0-9_-]{8}|[0-9a-f]{16})(?:\.[A-Za-z0-9]+|\.wasm\.gzip)$/;
const PRIVACY_SCAN_EXTS = new Set(['.js', '.mjs', '.css', '.html', '.wasm', '.webmanifest']);
const GENERIC_HOST_PATH_PATTERNS = [
  /(?<![A-Za-z0-9._~%-])\/home\/[A-Za-z0-9._-]+\//,
  /(?<![A-Za-z0-9._~%-])\/Users\/[A-Za-z0-9._-]+\//,
  /(?<![A-Za-z0-9._~%-])\/__w\/[A-Za-z0-9._-]+\//,
  /(?<![A-Za-z0-9._~%-])\/github\/workspace\//,
  /(?<![A-Za-z0-9._~%-])[A-Za-z]:\\{1,2}Users\\{1,2}[A-Za-z0-9._-]+\\{1,2}/,
];

/** The `<link>` relations of index.html whose files keep their names: a browser shows them, no page runs them. */
const NAMED_LINKS = new Set(['icon', 'apple-touch-icon', 'manifest']);

/** An HTML text without its links to icons and the manifest. */
function withoutNamedLinks(html) {
  return html.replace(/<link\b[^>]*>/gi, (tag) => (NAMED_LINKS.has(/\brel="([^"]*)"/i.exec(tag)?.[1] ?? '') ? '' : tag));
}

/** Whether `text` (HTML, CSS or JavaScript) names the file `rel` of the site. */
function namesFile(text, rel) {
  const name = rel.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  return new RegExp(`(?<![A-Za-z0-9_.-])${name}(?![A-Za-z0-9_-])`).test(text);
}

/** A static import, or a re-export, at the start of a statement of a built script: it loads with the script. `import(` loads later. */
const STATIC_IMPORT_RE = /(?:^|[;}\n])\s*(?:import\s*(?:[\w$*{][^"'();]*?\bfrom\s*)?|export\s*[*{][^"'();]*?\bfrom\s*)["']([^"'\n]+)["']/g;

function normalizeForbidPaths(paths) {
  const out = [];
  const seen = new Set();
  for (const raw of paths ?? []) {
    const cleaned = String(raw ?? '').trim().replace(/[\\/]+$/, '');
    // Ignore trivial short roots such as `/root` or `/` to avoid binary false positives.
    if (cleaned.length < 8 || seen.has(cleaned)) continue;
    seen.add(cleaned);
    out.push(cleaned);
  }
  return out;
}

/** The module that an engine file holds, or the reason it holds none. */
function engineModule(bytes) {
  if (bytes.length < 2 || !bytes.subarray(0, 2).equals(GZIP_MAGIC)) return { why: 'is not gzip data (it does not start with the gzip magic bytes)' };
  let module;
  try {
    module = gunzipSync(bytes);
  } catch (error) {
    return { why: `does not decompress as gzip (${error instanceof Error ? error.message : String(error)})` };
  }
  if (module.length < 8 || !module.subarray(0, 4).equals(WASM_MAGIC)) return { why: 'does not decompress to a WebAssembly module (no WebAssembly magic header)' };
  return { module };
}

function formatMiB(bytes) {
  return `${(bytes / (1024 * 1024)).toFixed(2)} MiB`;
}

/**
 * Checks a built `web/app/dist/` directory for Cloudflare Workers Static Assets deployment.
 * Returns `{ ok, errors, warnings, filesCount, largestFiles, engineFiles, engineModules }`.
 */
export function checkWebDist(distDir, options = {}) {
  const maxBytes = options.maxBytes ?? CLOUDFLARE_ASSET_MAX_BYTES;
  const warnBytes = options.warnBytes ?? Math.floor(maxBytes * 0.85);
  const maxFiles = options.maxFiles ?? CLOUDFLARE_ASSET_MAX_FILES;
  const forbidPaths = normalizeForbidPaths(options.forbidPaths);
  const sourceHeadersPath = options.headersPath;

  const errors = [];
  const warnings = [];

  if (!existsSync(distDir) || !statSync(distDir).isDirectory()) {
    return {
      ok: false,
      errors: [`dist directory does not exist: ${distDir}`],
      warnings,
      filesCount: 0,
      largestFiles: [],
      engineFiles: { serial: null, threads: null },
      engineModules: { serial: null, threads: null },
    };
  }

  const files = filesUnder(distDir);
  if (files.length === 0) {
    errors.push(`dist directory is empty: ${distDir}`);
  }
  if (files.length > maxFiles) {
    errors.push(`dist has ${files.length} files, exceeding the ${maxFiles}-file limit`);
  }

  // 1. Required files present and non-empty.
  for (const rel of REQUIRED_DIST_FILES) {
    const abs = join(distDir, rel);
    if (!existsSync(abs) || !statSync(abs).isFile()) {
      errors.push(`missing required file in dist: ${rel}`);
    } else if (statSync(abs).size === 0) {
      errors.push(`required file in dist is empty: ${rel}`);
    }
  }

  // 2. Real engine modules present, compressed with gzip (reject FakeEngine builds).
  const engineDir = join(distDir, 'engine');
  let serialFile = null;
  let threadsFile = null;
  // The decompressed modules by file (`engine/...`), for their sizes and the scan of section 5, and
  // the engine files that hold none (an error already).
  const modules = new Map();
  const noModule = new Set();
  if (!existsSync(engineDir) || !statSync(engineDir).isDirectory()) {
    errors.push('missing dist/engine/ directory (build likely used FakeEngine instead of LOSAT_WEB_REACTORS)');
  } else {
    const engineEntries = readdirSync(engineDir).sort();
    for (const name of engineEntries) {
      if (!ENGINE_NAME_RE.test(name)) {
        errors.push(`dist/engine/${name} is not an engine file of this build (losat-web-<serial|threads>-<16 hex>.wasm.gzip)`);
      }
    }
    const serials = engineEntries.filter((name) => ENGINE_NAME_RE.exec(name)?.[1] === 'serial');
    const threads = engineEntries.filter((name) => ENGINE_NAME_RE.exec(name)?.[1] === 'threads');
    if (serials.length !== 1) {
      errors.push(`expected exactly 1 serial engine file in dist/engine/, found ${serials.length}`);
    } else {
      serialFile = `engine/${serials[0]}`;
    }
    if (threads.length !== 1) {
      errors.push(`expected exactly 1 threaded engine file in dist/engine/, found ${threads.length}`);
    } else {
      threadsFile = `engine/${threads[0]}`;
    }

    for (const rel of [serialFile, threadsFile]) {
      if (!rel) continue;
      const { module, why } = engineModule(readFileSync(join(distDir, rel)));
      if (!module) {
        errors.push(`${rel} ${why}`);
        noModule.add(rel);
        continue;
      }
      modules.set(rel, module);
      const digest = createHash('sha256').update(module).digest('hex');
      if (!digest.startsWith(ENGINE_NAME_RE.exec(posix.basename(rel))[2])) {
        errors.push(`${rel} holds a module whose SHA-256 (${digest}) does not start with the digest in its name`);
      }
    }
  }

  // Confirm built JS references both emitted Wasm filenames (not ENGINE_ASSETS = null).
  const jsFiles = files.filter((f) => /\.m?js$/.test(f.rel) && !OUTSIDE_THE_LIST.includes(f.rel));
  if (jsFiles.length === 0) {
    errors.push('no JavaScript bundles found in dist');
  } else if (serialFile && threadsFile) {
    const combinedJs = jsFiles.map((f) => readFileSync(f.abs, 'utf8')).join('\n');
    if (!combinedJs.includes(serialFile)) {
      errors.push(`built JS in dist does not reference ${serialFile} (FakeEngine build?)`);
    }
    if (!combinedJs.includes(threadsFile)) {
      errors.push(`built JS in dist does not reference ${threadsFile} (FakeEngine build?)`);
    }
  }

  // 3. Per-file size limit (25 MiB on Cloudflare Workers Static Assets), on every file as stored:
  //    an engine file counts compressed, as the host stores and serves it.
  const largestFiles = [...files].sort((a, b) => b.size - a.size).slice(0, 5);
  for (const file of files) {
    if (file.size > maxBytes) {
      errors.push(`${file.rel} is ${file.size} bytes (${formatMiB(file.size)}), exceeding the per-file limit of ${maxBytes} bytes (${formatMiB(maxBytes)})`);
    } else if (file.size >= warnBytes) {
      const pct = ((file.size / maxBytes) * 100).toFixed(1);
      warnings.push(`${file.rel} is ${formatMiB(file.size)} (${pct}% of the ${formatMiB(maxBytes)} single-file limit)`);
    }
  }

  // The files of public/ (the folder of the source `_headers`) keep their names, whatever those look like.
  const publicDir = sourceHeadersPath ? dirname(sourceHeadersPath) : undefined;
  const carriesDigest = (rel) =>
    DIGEST_NAME_RE.test(posix.basename(rel)) && !(publicDir !== undefined && existsSync(join(publicDir, rel)));

  // 4. `_headers` exact match and Cloudflare limits.
  const distHeadersPath = join(distDir, '_headers');
  if (existsSync(distHeadersPath)) {
    const distHeadersText = readFileSync(distHeadersPath, 'utf8');
    if (sourceHeadersPath) {
      if (!existsSync(sourceHeadersPath)) {
        errors.push(`source _headers file not found: ${sourceHeadersPath}`);
      } else {
        const sourceText = readFileSync(sourceHeadersPath, 'utf8');
        if (distHeadersText !== sourceText) {
          errors.push(`dist/_headers differs from ${sourceHeadersPath}`);
        }
      }
    }

    const lines = distHeadersText.split(/\r?\n/);
    for (let i = 0; i < lines.length; i += 1) {
      if (lines[i].length > CLOUDFLARE_HEADERS_MAX_LINE_CHARS) {
        errors.push(`dist/_headers line ${i + 1} has ${lines[i].length} chars, exceeding Cloudflare's ${CLOUDFLARE_HEADERS_MAX_LINE_CHARS}-char limit`);
      }
    }

    try {
      const rules = parseHeadersFile(distHeadersText);
      if (rules.size > CLOUDFLARE_HEADERS_MAX_RULES) {
        errors.push(`dist/_headers has ${rules.size} rules, exceeding Cloudflare's ${CLOUDFLARE_HEADERS_MAX_RULES}-rule limit`);
      }
      const rootHeaders = pathHeaders('/', rules);
      if (rootHeaders['Cross-Origin-Opener-Policy'] !== 'same-origin') {
        errors.push('dist/_headers must set Cross-Origin-Opener-Policy: same-origin on /*');
      }
      if (rootHeaders['Cross-Origin-Embedder-Policy'] !== 'require-corp') {
        errors.push('dist/_headers must set Cross-Origin-Embedder-Policy: require-corp on /*');
      }
      if (rootHeaders['Cross-Origin-Resource-Policy'] !== 'same-origin') {
        errors.push('dist/_headers must set Cross-Origin-Resource-Policy: same-origin on /*');
      }
      if (!rootHeaders['Content-Security-Policy']) {
        errors.push('dist/_headers must set Content-Security-Policy on /*');
      }
      const engineHeaders = pathHeaders('/engine/losat-web-threads-0000000000000000.wasm.gzip', rules);
      if (!engineHeaders['Cache-Control'] || !engineHeaders['Cache-Control'].includes('immutable')) {
        errors.push('dist/_headers must set an immutable Cache-Control rule on /engine/*');
      }
      // The Cache-Control of a path where it lets a browser keep the file, else undefined. The host's own, for a path
      // without a rule, makes a browser ask at every use.
      const keptWith = (path) => {
        const caching = pathHeaders(path, rules)['Cache-Control'];
        return caching === undefined || keptSeconds(caching) === 0 ? undefined : caching;
      };
      const assets = ['/assets/chunk-00000000.js', ...files.filter((file) => file.rel.startsWith('assets/')).map((file) => `/${file.rel}`)];
      const wrong = assets.find((path) => !assetsCachingHolds(pathHeaders(path, rules)['Cache-Control'] ?? ''));
      if (wrong !== undefined) {
        const caching = pathHeaders(wrong, rules)['Cache-Control'];
        errors.push(`dist/_headers must let browsers keep /assets/* for at least a day and at most a week, but ${wrong} gets ${caching === undefined ? 'no Cache-Control' : JSON.stringify(caching)}`);
      }
      // A browser does not ask again for a file that it may keep, so it may keep only a file whose URL
      // changes with its content: one whose name carries its digest. `release.json` and
      // `sw.js` must show a new release at once.
      if (keptWith('/') !== undefined) {
        errors.push('dist/_headers must not let browsers keep /');
      }
      if (!/\bno-transform\b/i.test(rootHeaders['Cache-Control'] ?? '')) {
        errors.push('dist/_headers must give / a Cache-Control with no-transform: Cloudflare may otherwise put a script into the page');
      }
      for (const file of files) {
        const caching = keptWith(`/${file.rel}`);
        if (caching === undefined) continue;
        if (!carriesDigest(file.rel)) {
          errors.push(`dist/_headers lets browsers keep ${file.rel}, but its name carries no digest of its content`);
        }
        // /assets/ has its own rule above; the engine's loader asks past a "not found" that the browser keeps.
        if (!/^(?:assets|engine)\//.test(file.rel) && !((keptSeconds(caching) ?? Infinity) <= KEPT_AT_MOST_SECONDS)) {
          errors.push(`dist/_headers lets browsers keep ${file.rel} for more than a week, or without a limit (${caching}), and with it a "not found" of it: only /engine/ may be kept so`);
        }
      }
      // What loads before LOSAT's code runs, which could ask past a "not found" that the browser keeps.
      const page = files.find((file) => file.rel === 'index.html');
      const html = page === undefined ? '' : withoutNamedLinks(readFileSync(page.abs, 'utf8'));
      for (const file of files) {
        if (!namesFile(html, file.rel)) continue;
        if (keptWith(`/${file.rel}`) !== undefined) {
          errors.push(`index.html loads ${file.rel}, which dist/_headers lets browsers keep: a browser would keep a "not found" of it, and the page would stay empty (it belongs into ${ENTRY_FOLDER})`);
        }
        if (!/\.m?js$/.test(file.rel)) continue;
        for (const [, imported] of readFileSync(file.abs, 'utf8').matchAll(STATIC_IMPORT_RE)) {
          errors.push(`${file.rel}, a script of index.html, imports ${imported} statically: without that file the page would stay empty (import it with import(), or keep it in the script)`);
        }
      }
    } catch (error) {
      errors.push(`dist/_headers failed to parse: ${error instanceof Error ? error.message : String(error)}`);
    }
  }

  // 5. Build-machine path leak scan (TD-11 / V-PRIV).
  // Exact caller-supplied host paths (`--forbid-path`: workspace, HOME, CARGO_HOME, RUNNER_TEMP)
  // are rejected in every scanned file including the Wasm modules, which are scanned decompressed
  // (the gzip data of an engine file shows no path). Generic `/home/<user>/` regexes apply only to
  // web text assets (`.js`, `.css`, `.html`, `.webmanifest`), because the Wasm engine embeds NCBI's
  // static `rpsbproc` version strings that contain `/home/tomcat/` and `/home/coremake/`.
  const forbidBuffers = forbidPaths.map((p) => ({ text: p, buf: Buffer.from(p, 'utf8') }));
  for (const file of files) {
    const compressed = file.rel.toLowerCase().endsWith('.wasm.gzip');
    const ext = compressed ? '.wasm' : extname(file.rel).toLowerCase();
    if (!PRIVACY_SCAN_EXTS.has(ext) || noModule.has(file.rel)) continue;
    let buf = compressed ? modules.get(file.rel) : readFileSync(file.abs);
    if (buf === undefined) {
      const { module, why } = engineModule(readFileSync(file.abs));
      if (!module) {
        errors.push(`${file.rel} could not be scanned for build-machine paths: it ${why}`);
        continue;
      }
      buf = module;
    }
    for (const needle of forbidBuffers) {
      if (buf.includes(needle.buf)) {
        errors.push(`build-machine path leaked into ${file.rel}: ${needle.text}`);
      }
    }
    if (ext === '.wasm') continue;
    const text = buf.toString('utf8');
    for (const pattern of GENERIC_HOST_PATH_PATTERNS) {
      const match = text.match(pattern);
      if (match) {
        errors.push(`host path pattern leaked into ${file.rel}: ${match[0]}`);
      }
    }
  }

  // 6. The release: its list, its id and the service worker. A missing file is an error of section 1.
  const has = (rel) => files.some((file) => file.rel === rel);
  if (has('release.json')) errors.push(...releaseErrors(distDir));
  if (has('sw.js')) {
    try {
      // Compiled, not run: `import` and `export` are syntax errors in a classic script.
      new Script(readFileSync(join(distDir, 'sw.js'), 'utf8'), { filename: 'sw.js' });
    } catch (error) {
      errors.push(`sw.js is not a classic script: ${String(error)}`);
    }
  }

  // 7. What the site loads by itself. A `.txt` file (a license or a notice) is only linked, for the reader to open.
  const texts = files
    .filter((file) => /\.(?:html|css|m?js)$/.test(file.rel) && !OUTSIDE_THE_LIST.includes(file.rel))
    .map((file) => {
      const text = readFileSync(file.abs, 'utf8');
      return { rel: file.rel, text: file.rel.endsWith('.html') ? withoutNamedLinks(text) : text };
    });
  for (const file of files) {
    if (file.rel === 'index.html' || file.rel.endsWith('.txt') || OUTSIDE_THE_LIST.includes(file.rel) || carriesDigest(file.rel)) continue;
    for (const { rel, text } of texts) {
      if (namesFile(text, file.rel)) errors.push(`${rel} loads ${file.rel}, whose name carries no digest of its content`);
    }
  }

  // 8. The measurement ID of Google Analytics.
  if (has('index.html')) {
    const wrong = analyticsTagError(readFileSync(join(distDir, 'index.html'), 'utf8'));
    if (wrong !== undefined) errors.push(`index.html ${wrong}`);
  }

  return {
    ok: errors.length === 0,
    errors,
    warnings,
    filesCount: files.length,
    largestFiles: largestFiles.map((f) => ({ rel: f.rel, size: f.size })),
    engineFiles: { serial: serialFile, threads: threadsFile },
    // The sizes of the decompressed modules (what the browser compiles); the files' sizes are in `largestFiles`.
    engineModules: {
      serial: serialFile && modules.has(serialFile) ? { rel: serialFile, moduleSize: modules.get(serialFile).length } : null,
      threads: threadsFile && modules.has(threadsFile) ? { rel: threadsFile, moduleSize: modules.get(threadsFile).length } : null,
    },
  };
}

function parseCliArgs(argv) {
  const args = { dist: 'web/app/dist', headers: 'web/app/public/_headers', forbidPaths: [] };
  for (let i = 0; i < argv.length; i += 1) {
    const flag = argv[i];
    if (flag === '--dist') {
      args.dist = argv[++i];
    } else if (flag === '--headers') {
      args.headers = argv[++i];
    } else if (flag === '--forbid-path') {
      args.forbidPaths.push(argv[++i]);
    } else if (flag === '--help' || flag === '-h') {
      console.log('Usage: node web/tools/check_web_dist.mjs --dist <dir> [--headers <path>] [--forbid-path <path>...]');
      process.exit(0);
    } else {
      throw new Error(`unknown argument: ${flag}`);
    }
  }
  return args;
}

if (process.argv[1] && import.meta.url === pathToFileURL(resolve(process.argv[1])).href) {
  const cli = parseCliArgs(process.argv.slice(2));
  const result = checkWebDist(resolve(cli.dist), {
    headersPath: cli.headers ? resolve(cli.headers) : undefined,
    forbidPaths: cli.forbidPaths,
  });

  console.log(`Checked ${result.filesCount} files in ${cli.dist}`);
  for (const file of result.largestFiles) {
    const pct = ((file.size / CLOUDFLARE_ASSET_MAX_BYTES) * 100).toFixed(1);
    console.log(`  ${file.rel}: ${formatMiB(file.size)} (${pct}% of the 25 MiB file limit)`);
  }
  for (const engine of [result.engineModules.serial, result.engineModules.threads]) {
    if (engine) console.log(`  ${engine.rel} decompresses to a module of ${engine.moduleSize} bytes (${formatMiB(engine.moduleSize)})`);
  }
  for (const warning of result.warnings) {
    console.warn(`WARNING: ${warning}`);
  }
  if (!result.ok) {
    for (const error of result.errors) {
      console.error(`ERROR: ${error}`);
    }
    process.exit(1);
  }
  console.log(`OK: serial=${result.engineFiles.serial}, threads=${result.engineFiles.threads}`);
}
