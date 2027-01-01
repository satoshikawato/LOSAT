'use strict';
// Unit tests for LOSAT Web Cloudflare Workers Static Assets deployment tooling:
//   - web/deploy/cloudflare.config.ts
//   - web/tools/check_web_dist.mjs
//   - web/tools/check_deploy_headers.mjs
//   - the job `deploy-tools` of .github/workflows/web.yml, and what it checks in web.yml and the workflows that web.yml
//     calls: no credentials, actions and the Playwright image pinned, its own filter
//
// Run with: node --test web/tools/test_web_deploy_tools.js

const assert = require('node:assert/strict');
const { execFile, spawnSync } = require('node:child_process');
const { createHash, randomBytes } = require('node:crypto');
const { appendFileSync, mkdtempSync, mkdirSync, readdirSync, readFileSync, rmSync, writeFileSync } = require('node:fs');
const { createServer } = require('node:http');
const { tmpdir } = require('node:os');
const { extname, join, resolve } = require('node:path');
const test = require('node:test');
const { promisify } = require('node:util');
const { gzipSync } = require('node:zlib');

const execFileAsync = promisify(execFile);

const REPO_ROOT = resolve(__dirname, '..', '..');
const SOURCE_HEADERS = join(REPO_ROOT, 'web', 'app', 'public', '_headers');
const SOURCE_ROBOTS = join(REPO_ROOT, 'web', 'app', 'public', 'robots.txt');
const DEPLOY_CHECK_SCRIPT = join(__dirname, 'check_deploy_headers.mjs');
const WASM_HEADER = Buffer.from([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]);
const BUNDLE = 'entry/index-B2QqZQDy.js';
const STYLES = 'entry/index-D3kXw_9a.css';
/** A script that the bundle loads later. */
const CHUNK = 'assets/ResultsPanel-Zx81_aBc.js';
/** The engine version that the test dist's release.json names. */
const ENGINE_VERSION = '0.0.0';
/** The release of the page that a host serves before it has the new one. */
const OLDER_RELEASE = '01de401de401de40';
/** What the previous version serves at the paths that every release has. */
const OLDER_FILES = { '/release.json': JSON.stringify({ format: 1, id: OLDER_RELEASE, files: [] }), '/sw.js': 'self.skipWaiting();\n', '/robots.txt': '# Cloudflare alone\n' };

const headersToolPromise = import('../app/build/headers.ts');
const distToolPromise = import('./check_web_dist.mjs');
const deployToolPromise = import('./check_deploy_headers.mjs');
const reactorsToolPromise = import('../app/build/reactors.ts');
const releaseToolPromise = import('../app/build/release-list.ts');
const analyticsToolPromise = import('../app/build/analytics.ts');

/** The build's reactorFile (app/build/reactors.ts), set before the tests. */
let buildReactorFile;
/** The build's writeRelease (app/build/release-list.ts), set before the tests. */
let buildWriteRelease;
/** The engine files of the test dist and the mock site, by kind (engineFixture), set before the tests. */
const ENGINES = {};
/** Their names in engine/. */
let SERIAL_GZ;
let THREADS_GZ;
/** What the mock site serves: the bytes of the files of a test dist by their paths on the site, set before the tests. */
let SITE;

test.before(async () => {
  buildReactorFile = (await reactorsToolPromise).reactorFile;
  const { filesUnder, sitePath, writeRelease } = await releaseToolPromise;
  buildWriteRelease = writeRelease;
  ENGINES.serial = engineFixture('serial', Buffer.concat([WASM_HEADER, Buffer.from('the serial module')]));
  ENGINES.threads = engineFixture('threads', Buffer.concat([WASM_HEADER, Buffer.from('the threaded module')]));
  SERIAL_GZ = ENGINES.serial.name;
  THREADS_GZ = ENGINES.threads.name;
  const { REQUIRED_DIST_FILES } = await distToolPromise;
  SITE = withTempDir((dir) => {
    const files = filesUnder(makeValidDist(dir, REQUIRED_DIST_FILES)).filter((file) => file.rel !== '_headers');
    return new Map(files.map((file) => [sitePath(file.rel), readFileSync(file.abs)]));
  });
});

function sha256Hex(bytes) {
  return createHash('sha256').update(bytes).digest('hex');
}

/**
 * The engine file that the build writes for `module`: `name`, its name in engine/ (with the first 16 hex digits of the
 * module's SHA-256), and `file`, the module compressed with gzip.
 */
function engineFixture(kind, module) {
  const sha256 = sha256Hex(module);
  const built = buildReactorFile(kind, { bytes: module, sha256, artifactSha256: sha256 });
  assert.equal(built.path, `engine/${built.name}`);
  return { name: built.name, file: Buffer.from(built.file), module };
}

/**
 * The HTML of a page of `release` that loads `script` and the style sheet, with the icons and the manifest that the site links. The build
 * puts the id in; a page of no release has none ('').
 */
function indexHtml(release = '', script = BUNDLE) {
  return [
    '<!doctype html><html><head>',
    `<meta name="losat-release" content="${release}" />`,
    '<link rel="icon" href="/favicon.svg" type="image/svg+xml" />',
    '<link rel="apple-touch-icon" href="/apple-touch-icon.png" />',
    '<link rel="manifest" href="/manifest.webmanifest" />',
    `<link rel="stylesheet" crossorigin href="/${STYLES}">`,
    `</head><body><div id="app"></div><script type="module" src="/${script}"></script></body></html>\n`,
  ].join('');
}

/** Makes the release of the test dist (release.json, and its id in index.html) that of the files it has now, as the build does last. */
function listRelease(distDir) {
  return buildWriteRelease(distDir, ENGINE_VERSION);
}

/** Writes the JS bundle of the test dist: it names the two engine files, after `prefix`. Then lists the release. */
function writeBundle(distDir, serialName, threadsName, prefix = '') {
  writeFileSync(
    join(distDir, BUNDLE),
    `${prefix}export const ENGINE_ASSETS = { serial: { url: "/engine/${serialName}" }, threads: { url: "/engine/${threadsName}" } }; import("../${CHUNK}");\n`,
  );
  listRelease(distDir);
}

/**
 * Puts `file` into the test dist's engine/ as `name` in place of the engine file of `kind`, and names it in the JS
 * bundle. Returns `name`.
 */
function replaceEngine(distDir, kind, name, file) {
  const engineDir = join(distDir, 'engine');
  for (const entry of readdirSync(engineDir)) {
    if (entry.startsWith(`losat-web-${kind}-`)) rmSync(join(engineDir, entry));
  }
  writeFileSync(join(engineDir, name), file);
  const names = Object.fromEntries(
    ['serial', 'threads'].map((k) => [k, readdirSync(engineDir).find((entry) => entry.startsWith(`losat-web-${k}-`))]),
  );
  writeBundle(distDir, names.serial, names.threads);
  return name;
}

function makeValidDist(baseDir, requiredFiles) {
  const distDir = join(baseDir, 'dist');
  for (const folder of ['assets', 'entry']) mkdirSync(join(distDir, folder), { recursive: true });
  mkdirSync(join(distDir, 'engine'), { recursive: true });

  const headersBytes = readFileSync(SOURCE_HEADERS);
  for (const rel of requiredFiles) {
    if (rel === '_headers') {
      writeFileSync(join(distDir, rel), headersBytes);
    } else if (rel === 'index.html') {
      writeFileSync(join(distDir, rel), indexHtml());
    } else if (rel === 'robots.txt') {
      writeFileSync(join(distDir, rel), readFileSync(SOURCE_ROBOTS));
    } else if (rel === 'sw.js') {
      writeFileSync(join(distDir, rel), '(function(){self.addEventListener("fetch",()=>{})})();\n');
    } else if (rel !== 'release.json') {
      writeFileSync(join(distDir, rel), `placeholder:${rel}\n`);
    }
  }

  writeFileSync(join(distDir, STYLES), 'body{margin:0}\n');
  writeFileSync(join(distDir, CHUNK), 'import{a}from"../entry/index-B2QqZQDy.js";export{a as b};\n');
  writeFileSync(join(distDir, 'engine', SERIAL_GZ), ENGINES.serial.file);
  writeFileSync(join(distDir, 'engine', THREADS_GZ), ENGINES.threads.file);
  writeBundle(distDir, SERIAL_GZ, THREADS_GZ);
  return distDir;
}

/** Asserts that `errors` are the `expected` ones, in order: each a string that is the error, or a pattern that it matches. */
function assertErrors(errors, expected) {
  assert.equal(errors.length, expected.length, errors.join('\n'));
  expected.forEach((want, i) => (want instanceof RegExp ? assert.match(errors[i], want) : assert.equal(errors[i], want)));
}

function withTempDir(fn) {
  const dir = mkdtempSync(join(tmpdir(), 'losat-web-deploy-test-'));
  try {
    return fn(dir);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
}

test('cloudflare.config.ts gives production the domain of site.ts alone and a preview no domain', async () => {
  const { default: buildConfig } = await import('../deploy/cloudflare.config.ts');
  const { SITE } = await import('../deploy/site.ts');
  const { losatAnalytics } = await analyticsToolPromise;
  const same = {
    name: SITE.worker,
    compatibilityDate: '2026-11-26',
    previewUrls: true,
    assets: { htmlHandling: 'auto-trailing-slash', notFoundHandling: 'none' },
  };
  const production = { worker: { ...same, workersDev: false, domains: [SITE.domain] } };
  assert.deepEqual(buildConfig(), production);
  assert.deepEqual(buildConfig({ isPreview: false }), production);
  assert.deepEqual(buildConfig({ isPreview: true }), { worker: { ...same, workersDev: true } });
  // What the host takes for a Worker's name and for a domain, and the build for a measurement ID.
  assert.match(SITE.worker, /^[a-z0-9]([a-z0-9-]{0,61}[a-z0-9])?$/);
  assert.match(SITE.domain, /^([a-z0-9]([a-z0-9-]*[a-z0-9])?\.)+[a-z]{2,}$/);
  assert.doesNotThrow(() => losatAnalytics(SITE.analyticsId));
});

test('checkWebDist passes on a complete real-engine dist bundle', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    // Wasm binaries may hold static upstream version strings, which must not false-fail,
    // while actual caller-supplied build-machine paths are rejected.
    const serial = engineFixture('serial', Buffer.concat([WASM_HEADER, Buffer.from('/home/tomcat/static')]));
    replaceEngine(distDir, 'serial', serial.name, serial.file);
    const result = checkWebDist(distDir, {
      headersPath: SOURCE_HEADERS,
      forbidPaths: ['/home/ci-runner/work/LOSAT'],
    });
    assert.equal(result.ok, true, result.errors.join('\n'));
    assert.equal(result.engineFiles.serial, `engine/${serial.name}`);
    assert.equal(result.engineFiles.threads, `engine/${THREADS_GZ}`);
    assert.deepEqual(result.engineModules, {
      serial: { rel: `engine/${serial.name}`, moduleSize: serial.module.length },
      threads: { rel: `engine/${THREADS_GZ}`, moduleSize: ENGINES.threads.module.length },
    });
  });
});

test('checkWebDist wants each engine module compressed with gzip under the digest of the module', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  const check = (distDir) => checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const digest = sha256Hex(ENGINES.serial.module).slice(0, 16);

    // A module that is not compressed, beside the engine files.
    const plain = `losat-web-serial-${digest}.wasm`;
    writeFileSync(join(distDir, 'engine', plain), ENGINES.serial.module);
    listRelease(distDir);
    const withPlain = check(distDir);
    assert.equal(withPlain.ok, false);
    assert.deepEqual(withPlain.errors, [
      `dist/engine/${plain} is not an engine file of this build (losat-web-<serial|threads>-<16 hex>.wasm.gzip)`,
    ]);
    rmSync(join(distDir, 'engine', plain));
    listRelease(distDir);
    assert.equal(check(distDir).ok, true);

    // A file under another module's name.
    const other = 'losat-web-serial-0123456789abcdef.wasm.gzip';
    replaceEngine(distDir, 'serial', other, ENGINES.serial.file);
    const misnamed = check(distDir);
    assert.equal(misnamed.ok, false);
    assert.deepEqual(misnamed.errors, [
      `engine/${other} holds a module whose SHA-256 (${sha256Hex(ENGINES.serial.module)}) does not start with the digest in its name`,
    ]);

    // The module itself, the module of another file, and gzip data cut short, each under the module's name.
    for (const [file, why] of [
      [ENGINES.serial.module, 'is not gzip data (it does not start with the gzip magic bytes)'],
      [gzipSync(Buffer.from('not a module')), 'does not decompress to a WebAssembly module (no WebAssembly magic header)'],
      [ENGINES.serial.file.subarray(0, ENGINES.serial.file.length - 4), 'does not decompress as gzip ('],
    ]) {
      replaceEngine(distDir, 'serial', SERIAL_GZ, file);
      const result = check(distDir);
      assert.equal(result.ok, false);
      assert.equal(result.errors.length, 1, result.errors.join('\n'));
      assert.ok(result.errors[0].startsWith(`engine/${SERIAL_GZ} ${why}`), result.errors[0]);
      assert.equal(result.engineModules.serial, null);
    }
  });
});

test('checkWebDist rejects FakeEngine builds without real Wasm reactors', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    rmSync(join(distDir, 'engine'), { recursive: true, force: true });
    const result = checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
    assert.equal(result.ok, false);
    assert.ok(result.errors.some((e) => e.includes('FakeEngine')));
  });
});

test('checkWebDist enforces single-file size limit on the engine files as stored and warns at >= 85%', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    // The limits follow the test engine file's size, which stays four times the largest other file
    // of the test dist (`_headers`, which grows with its comments), so only that file reaches them.
    // Its module is random, so gzip cannot make the file smaller than the module.
    const moduleBytes = 4 * readFileSync(SOURCE_HEADERS).length;
    const threads = engineFixture('threads', Buffer.concat([WASM_HEADER, randomBytes(moduleBytes - WASM_HEADER.length)]));
    replaceEngine(distDir, 'threads', threads.name, threads.file);
    const fileBytes = threads.file.length;
    assert.ok(fileBytes > moduleBytes);

    // The file at 90 % of the limit: warned, not failed.
    const warned = checkWebDist(distDir, { headersPath: SOURCE_HEADERS, maxBytes: Math.ceil(fileBytes / 0.9) });
    assert.equal(warned.ok, true, warned.errors.join('\n'));
    assert.equal(warned.warnings.length, 1, warned.warnings.join('\n'));
    assert.ok(warned.warnings[0].startsWith(`engine/${threads.name} is `), warned.warnings[0]);

    // One byte over the limit: failed, also when the module alone would be within it.
    const failed = checkWebDist(distDir, { headersPath: SOURCE_HEADERS, maxBytes: fileBytes - 1 });
    assert.equal(failed.ok, false);
    assert.ok(moduleBytes <= fileBytes - 1);
    assert.deepEqual(failed.errors, [
      `engine/${threads.name} is ${fileBytes} bytes (${(fileBytes / (1024 * 1024)).toFixed(2)} MiB), exceeding the per-file limit of ${fileBytes - 1} bytes (${((fileBytes - 1) / (1024 * 1024)).toFixed(2)} MiB)`,
    ]);

    // A module over the limit whose file is under it: the host takes the file.
    const zeros = engineFixture('threads', Buffer.concat([WASM_HEADER, Buffer.alloc(moduleBytes - WASM_HEADER.length)]));
    replaceEngine(distDir, 'threads', zeros.name, zeros.file);
    const compressed = checkWebDist(distDir, { headersPath: SOURCE_HEADERS, maxBytes: moduleBytes - 1 });
    assert.equal(compressed.ok, true, compressed.errors.join('\n'));
    assert.equal(compressed.engineModules.threads.moduleSize, moduleBytes);
  });
});

test('checkWebDist catches _headers drift and leaked build-machine paths in JS and Wasm', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    writeFileSync(join(distDir, '_headers'), '/*\n  X-Content-Type-Options: nosniff\n');
    // The path is in the module, which the engine file holds compressed: it shows only decompressed.
    const leakedPath = '/home/runner/work/LOSAT';
    const threads = engineFixture('threads', Buffer.concat([WASM_HEADER, Buffer.from(leakedPath)]));
    assert.ok(!threads.file.includes(Buffer.from(leakedPath)));
    replaceEngine(distDir, 'threads', threads.name, threads.file);
    writeBundle(distDir, SERIAL_GZ, threads.name, 'const leaked = "/home/runner/work/LOSAT/LOSAT/src/main.rs"; ');
    const result = checkWebDist(distDir, {
      headersPath: SOURCE_HEADERS,
      forbidPaths: [leakedPath],
    });
    assert.equal(result.ok, false);
    assert.ok(result.errors.some((e) => e.includes('dist/_headers differs')));
    assert.ok(result.errors.some((e) => e.includes('build-machine path leaked into entry/index-B2QqZQDy.js')));
    assert.ok(result.errors.includes(`build-machine path leaked into engine/${threads.name}: ${leakedPath}`));
  });
});

test('checkWebDist allows RefSeq URL paths while rejecting leaked host paths', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const refseqSentence = 'NCBI places no restrictions on the use of RefSeq (ncbi.nlm.nih.gov/home/about/policies).';
    writeFileSync(
      join(distDir, BUNDLE),
      `export const note = ${JSON.stringify(refseqSentence)}; export const ENGINE_ASSETS = { serial: "/engine/${SERIAL_GZ}", threads: "/engine/${THREADS_GZ}" };\n`,
    );
    listRelease(distDir);
    const clean = checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
    assert.equal(clean.ok, true, clean.errors.join('\n'));

    for (const leakedPath of [
      '/home/runner/work/x/',
      'file:///Users/alice/repo/',
      '/__w/LOSAT/LOSAT/',
      '/github/workspace/web/',
      'C:\\Users\\alice\\repo\\',
    ]) {
      writeFileSync(
        join(distDir, BUNDLE),
        `export const leaked = ${JSON.stringify(leakedPath)}; export const ENGINE_ASSETS = { serial: "/engine/${SERIAL_GZ}", threads: "/engine/${THREADS_GZ}" };\n`,
      );
      const leaked = checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
      assert.equal(leaked.ok, false, `expected leak detection for ${leakedPath}`);
      assert.ok(
        leaked.errors.some((e) => e.includes('host path pattern leaked into entry/index-B2QqZQDy.js')),
        `missing leak error for ${leakedPath}: ${leaked.errors.join('\n')}`,
      );
    }
  });
});

test('checkWebDist reuses app/build/headers.ts and rejects duplicate _headers patterns', async () => {
  const { parseHeadersFile: appParse, pathHeaders: appPathHeaders } = await headersToolPromise;
  const { checkWebDist, parseHeadersFile, pathHeaders, REQUIRED_DIST_FILES } = await distToolPromise;
  assert.equal(parseHeadersFile, appParse);
  assert.equal(pathHeaders, appPathHeaders);

  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    writeFileSync(join(distDir, '_headers'), `${readFileSync(SOURCE_HEADERS, 'utf8')}\n/*\n  X-Dup: 1\n`);
    const result = checkWebDist(distDir);
    assert.equal(result.ok, false);
    assert.ok(result.errors.some((e) => e.includes('duplicate _headers path rule')));
  });
});

test('checkWebDist wants /engine/* kept for good, /assets/* for a day to a week, and no file whose name has no digest', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  const immutable = '  Cache-Control: public, max-age=31536000, immutable';
  const source = readFileSync(SOURCE_HEADERS, 'utf8');

  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const ok = checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
    assert.equal(ok.ok, true, ok.errors.join('\n'));

    const errorsWith = (headers) => {
      assert.notEqual(headers, source);
      writeFileSync(join(distDir, '_headers'), headers);
      listRelease(distDir);
      return checkWebDist(distDir).errors;
    };
    // Without the /assets/* rule, or with too short a time, a page that has lost its connection cannot start its workers
    // again. With too long a time a browser keeps the "not found" of a file that was missing for a moment as long.
    const assetsRule = /^(\/assets\/\*\n) {2}Cache-Control: ([^\n]*)\n/m;
    const assetsErrors = (got) => [`dist/_headers must let browsers keep /assets/* for at least a day and at most a week, but /assets/chunk-00000000.js gets ${got}`];
    assert.deepEqual(errorsWith(source.replace(assetsRule, '')), assetsErrors('no Cache-Control'));
    for (const [caching, holds] of [
      ['public, max-age=86400', true],
      ['public, max-age=86399', false],
      ['public, max-age=0, must-revalidate', false],
      ['public', false],
      ['public, max-age=604801', false],
      ['public, max-age=31536000, immutable', false],
      ['public, max-age=604800, immutable', false],
    ]) {
      assert.deepEqual(errorsWith(source.replace(assetsRule, `$1  Cache-Control: ${caching}\n`)), holds ? [] : assetsErrors(JSON.stringify(caching)), caching);
    }
    // Nor a file of another folder. The engine's files may be kept for good, and must be.
    mkdirSync(join(distDir, 'other'));
    writeFileSync(join(distDir, 'other', 'part-Ab12_x-9.js'), '1;\n');
    assert.deepEqual(errorsWith(`${source}/other/*\n  Cache-Control: max-age=604800\n`), []);
    // `public` alone leaves the time to the browser.
    for (const caching of ['public, max-age=31536000, immutable', 'max-age=604801', 'public']) {
      assert.deepEqual(errorsWith(`${source}/other/*\n  Cache-Control: ${caching}\n`), [
        `dist/_headers lets browsers keep other/part-Ab12_x-9.js for more than a week, or without a limit (${caching}), and with it a "not found" of it: only /engine/ may be kept so`,
      ]);
    }
    rmSync(join(distDir, 'other'), { recursive: true });
    assert.deepEqual(errorsWith(source.replace(', immutable', '')), ['dist/_headers must set an immutable Cache-Control rule on /engine/*']);

    // Without no-transform Cloudflare may put a script into the page.
    const noTransform = ['dist/_headers must give / a Cache-Control with no-transform: Cloudflare may otherwise put a script into the page'];
    assert.deepEqual(errorsWith(source.replace(', no-transform', '')), noTransform);
    const withoutPageRule = source.replace(/^\/\n {2}Cache-Control: [^\n]*\n/m, '');
    assert.deepEqual(errorsWith(withoutPageRule), noTransform);

    // A file of public/ keeps its name when it changes, and so do the release's list and the service worker:
    // a browser that may keep such a file would show the old one.
    for (const rel of ['favicon.svg', 'release.json', 'sw.js']) {
      assert.deepEqual(errorsWith(`${source}/${rel}\n  Cache-Control: public, max-age=60\n`), [
        `dist/_headers lets browsers keep ${rel}, but its name carries no digest of its content`,
      ]);
    }

    // So does a file that public/assets/ would put among Vite's.
    writeFileSync(join(distDir, '_headers'), source);
    writeFileSync(join(distDir, 'assets', 'logo.png'), 'png');
    const unhashed = checkWebDist(distDir);
    assert.equal(unhashed.ok, false);
    assert.ok(unhashed.errors.some((e) => e.includes('lets browsers keep assets/logo.png, but')));
    rmSync(join(distDir, 'assets', 'logo.png'));

    // A digest comes before one extension (Vite's) or before `.wasm.gzip` (the engine files'): eight
    // letters before two other extensions are a word, not a digest.
    writeFileSync(join(distDir, 'assets', 'notes-handbook.tar.gz'), 'gz');
    const twoExtensions = checkWebDist(distDir);
    assert.equal(twoExtensions.ok, false);
    assert.ok(twoExtensions.errors.some((e) => e.includes('lets browsers keep assets/notes-handbook.tar.gz, but')));
    rmSync(join(distDir, 'assets', 'notes-handbook.tar.gz'));

    writeFileSync(join(distDir, '_headers'), withoutPageRule.replace(/^\/\*\n/m, `/*\n${immutable}\n`));
    const everything = checkWebDist(distDir);
    assert.equal(everything.ok, false);
    assert.ok(everything.errors.includes('dist/_headers must not let browsers keep /'));
    assert.ok(everything.errors.some((e) => e.includes('lets browsers keep index.html, but')));
    assert.ok(!everything.errors.some((e) => /keep (?:engine|entry)\/.* carries no digest/.test(e)));
  });
});

test('checkWebDist wants what index.html loads to be asked for at every visit, and to need no other file', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const page = readFileSync(join(distDir, 'index.html'), 'utf8');
    const bundle = readFileSync(join(distDir, BUNDLE), 'utf8');
    const kept = (rel) =>
      `index.html loads ${rel}, which dist/_headers lets browsers keep: a browser would keep a "not found" of it, and the page would stay empty (it belongs into /entry/)`;
    const imports = (path) =>
      `${BUNDLE}, a script of index.html, imports ${path} statically: without that file the page would stay empty (import it with import(), or keep it in the script)`;
    const errorsOf = (html, script) => {
      writeFileSync(join(distDir, 'index.html'), html);
      writeFileSync(join(distDir, BUNDLE), script);
      listRelease(distDir);
      return checkWebDist(distDir, { headersPath: SOURCE_HEADERS }).errors;
    };
    assert.deepEqual(errorsOf(page, bundle), []);

    // A rule for the folder of the two, however short its time.
    const source = readFileSync(SOURCE_HEADERS, 'utf8');
    writeFileSync(join(distDir, '_headers'), `${source}/entry/*\n  Cache-Control: public, max-age=60\n`);
    listRelease(distDir);
    assert.deepEqual(checkWebDist(distDir).errors, [kept(BUNDLE), kept(STYLES)]);
    writeFileSync(join(distDir, '_headers'), source);

    // The script, the style sheet or a preload of index.html in the folder that browsers keep.
    const styles = 'assets/index-D3kXw_9a.css';
    writeFileSync(join(distDir, styles), 'body{margin:0}');
    assert.deepEqual(errorsOf(page.replace(STYLES, styles), bundle), [kept(styles)]);
    assert.deepEqual(errorsOf(page.replace('</head>', `<link rel="modulepreload" crossorigin href="/${CHUNK}"></head>`), bundle), [
      kept(CHUNK),
      imports('../entry/index-B2QqZQDy.js').replace(BUNDLE, CHUNK),
    ]);

    // A static import of the script, in the forms that a bundler writes. Its import() of the same file is none.
    const chunk = '../assets/ResultsPanel-Zx81_aBc.js';
    for (const statement of [`import{a as b,$ as c}from"${chunk}";`, `import"${chunk}";`, `import * as a from '${chunk}';`, `export*from"${chunk}";`, `export{a as b}from"${chunk}";`]) {
      assert.deepEqual(errorsOf(page, statement + bundle), [imports(chunk)], statement);
      assert.deepEqual(errorsOf(page, `var x=1;${statement}${bundle}`), [imports(chunk)], statement);
    }
    assert.deepEqual(errorsOf(page, `const f=()=>import("${chunk}");const importer="from";export{f as "g"};${bundle}`), []);
  });
});

test('checkWebDist judges a file of public/ by where it comes from, even when its name looks like a digest', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  const immutable = '  Cache-Control: public, max-age=31536000, immutable';
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    // A public/ folder of its own: the build copies each of its files to dist/ under the same name.
    const publicDir = join(dir, 'public');
    const headersText = `${readFileSync(SOURCE_HEADERS, 'utf8')}/fonts/*\n${immutable}\n`;
    for (const rel of ['fonts/inter/inter-variable.woff2', 'assets/logo-portrait.png']) {
      for (const root of [publicDir, distDir]) {
        mkdirSync(join(root, rel, '..'), { recursive: true });
        writeFileSync(join(root, rel), 'bytes');
      }
    }
    writeFileSync(join(publicDir, '_headers'), headersText);
    writeFileSync(join(distDir, '_headers'), headersText);

    // `-variable` and `-portrait` have eight letters, as many as Vite's digests.
    const result = checkWebDist(distDir, { headersPath: join(publicDir, '_headers') });
    assert.equal(result.ok, false);
    assert.deepEqual(
      result.errors.filter((e) => e.includes('carries no digest')),
      [
        'dist/_headers lets browsers keep assets/logo-portrait.png, but its name carries no digest of its content',
        'dist/_headers lets browsers keep fonts/inter/inter-variable.woff2, but its name carries no digest of its content',
      ],
    );
    // What Vite wrote next to them is not public/'s, and its name carries its digest.
    assert.ok(!result.errors.some((e) => e.includes('keep entry/')));

    // Nor may the page load such a file under its own name.
    appendFileSync(join(distDir, BUNDLE), 'new Image().src = "/assets/logo-portrait.png";\n');
    listRelease(distDir);
    const loaded = checkWebDist(distDir, { headersPath: join(publicDir, '_headers') });
    assert.ok(
      loaded.errors.includes(`${BUNDLE} loads assets/logo-portrait.png, whose name carries no digest of its content`),
      loaded.errors.join('\n'),
    );
  });
});

test('checkWebDist wants release.json to list exactly the files of dist, under the id that index.html names', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const list = join(distDir, 'release.json');
    const index = join(distDir, 'index.html');
    const page = readFileSync(index, 'utf8');
    const { id, files, headers } = listRelease(distDir);
    assert.match(id, /^[0-9a-f]{16}$/);
    const relist = (change) => writeFileSync(list, JSON.stringify({ format: 1, id, version: ENGINE_VERSION, files, headers, ...change }));
    const listed = (path) => files.find((file) => file.path === path);
    // Of a file whose bytes are now `text`, and of the id that follows from the changed files.
    const differs = (path, text) =>
      `release.json lists ${path} as ${listed(path).size} bytes with SHA-256 ${listed(path).sha256}, but the file has ${Buffer.byteLength(text)} with ${sha256Hex(text)}`;
    const otherId = /^release\.json has the id "[0-9a-f]{16}", but the site's files and headers give [0-9a-f]{16}$/;
    const otherPage = page.replace(id, OLDER_RELEASE);
    const noMeta = page.replace(/<meta name="losat-release"[^>]*>/, '');

    const cases = [
      [() => rmSync(list), ['missing required file in dist: release.json']],
      [() => writeFileSync(list, '<!doctype html>'), [/^release\.json is not JSON: SyntaxError: /]],
      [() => relist({ format: 2 }), ['release.json has format 2, not 1']],
      [() => relist({ version: '' }), ['release.json names no engine version']],
      [() => relist({ files: files.toReversed() }), ['release.json is not sorted by path, or lists a path twice']],
      [() => relist({ files: [files[0], ...files] }), ['release.json is not sorted by path, or lists a path twice']],
      [
        () => relist({ files: [...files, { path: '/zz.js', sha256: sha256Hex(''), size: 0 }] }),
        ['release.json lists /zz.js, which the site does not have'],
      ],
      [() => relist({ files: files.filter((file) => file.path !== '/LICENSE.txt') }), ['/LICENSE.txt is missing from release.json']],
      [() => relist({ headers: headers.slice(1) }), ['release.json has other headers than _headers']],
      // A file that came, and one that changed, after the list was written.
      [() => writeFileSync(join(distDir, 'extra.txt'), 'extra'), ['/extra.txt is missing from release.json', otherId]],
      [() => writeFileSync(join(distDir, 'LICENSE.txt'), 'MIT'), [differs('/LICENSE.txt', 'MIT'), otherId]],
      [
        () => relist({ id: OLDER_RELEASE }),
        [
          `release.json has the id "${OLDER_RELEASE}", but the site's files and headers give ${id}`,
          `index.html names the release "${id}", and release.json "${OLDER_RELEASE}"`,
        ],
      ],
      [
        () => writeFileSync(index, otherPage),
        [differs('/', otherPage), `index.html names the release "${OLDER_RELEASE}", and release.json "${id}"`],
      ],
      [
        () => writeFileSync(index, noMeta),
        [differs('/', noMeta), 'index.html has no <meta name="losat-release">, which names its release'],
      ],
    ];
    for (const [change, expected] of cases) {
      makeValidDist(dir, REQUIRED_DIST_FILES);
      assert.deepEqual(checkWebDist(distDir, { headersPath: SOURCE_HEADERS }).errors, []);
      change();
      const { ok, errors } = checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
      rmSync(join(distDir, 'extra.txt'), { force: true });
      assert.equal(ok, false, String(change));
      assertErrors(errors, expected);
    }
  });
});

test('checkWebDist wants sw.js to be one classic script', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    // release.json does not list the service worker, so another one leaves the release as it is.
    for (const script of ['import "./assets/rules-AbCdEf12.js";', 'export {};', 'self.addEventListener(']) {
      writeFileSync(join(distDir, 'sw.js'), script);
      assertErrors(checkWebDist(distDir, { headersPath: SOURCE_HEADERS }).errors, [/^sw\.js is not a classic script: SyntaxError: /]);
    }
    rmSync(join(distDir, 'sw.js'));
    assertErrors(checkWebDist(distDir, { headersPath: SOURCE_HEADERS }).errors, ['missing required file in dist: sw.js']);
  });
});

test('checkWebDist wants a digest in the name of a file that the site loads by itself', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  const css = 'assets/ResultsPanel-AbCdEf12.css';
  const font = 'fonts/inter/inter-latin-400-normal.woff2';
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const bundle = readFileSync(join(distDir, BUNDLE), 'utf8');
    const put = (rel, text) => {
      mkdirSync(join(distDir, rel, '..'), { recursive: true });
      writeFileSync(join(distDir, rel), text);
    };
    const errorsNow = () => {
      listRelease(distDir);
      return checkWebDist(distDir, { headersPath: SOURCE_HEADERS }).errors;
    };
    const noDigest = (by, rel) => `${by} loads ${rel}, whose name carries no digest of its content`;

    // The icons and the manifest that index.html links (indexHtml), a licence that the page links, a font that
    // carries its digest, and a file that nothing names.
    put(css, '@font-face{src:url(/assets/inter-latin-400-normal-Zz_9aB-c.woff2)}');
    put('assets/inter-latin-400-normal-Zz_9aB-c.woff2', 'wOF2');
    put(font, 'wOF2');
    put(BUNDLE, `${bundle}export const licence = "/LICENSE.txt";\n`);
    assert.deepEqual(errorsNow(), []);

    // A font of public/ that the CSS names, and an icon that the code loads.
    put(css, `@font-face{src:url(/${font})}`);
    put(BUNDLE, `${bundle}new Image().src = "/icon-192.png";\n`);
    assert.deepEqual(errorsNow(), [noDigest(css, font), noDigest(BUNDLE, 'icon-192.png')]);
    rmSync(join(distDir, css));
    put(BUNDLE, bundle);

    // A script and a style sheet of index.html: only its links to icons and the manifest are exempt.
    put('theme.css', 'body{}');
    put('theme.js', '0;');
    put('index.html', indexHtml().replace('</head>', '<link rel="stylesheet" href="/theme.css" /><script src="/theme.js"></script></head>'));
    assert.deepEqual(errorsNow(), [noDigest('index.html', 'theme.css'), noDigest('index.html', 'theme.js')]);
  });
});

test('checkWebDist takes one measurement ID of Google Analytics in index.html, as the build writes it, or none', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  const { analyticsTag } = await analyticsToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const tag = analyticsTag('G-TEST000000');
    const wrong = 'index.html may hold the measurement ID of Google Analytics only once, as <meta name="losat-analytics" content="G-...">';
    for (const [tags, expected] of [
      ['', []],
      [tag, []],
      [tag + tag, [wrong]],
      [tag + analyticsTag('G-TEST000001'), [wrong]],
      [analyticsTag(''), [wrong]],
      [analyticsTag('UA-12345-6'), [wrong]],
      [tag.replaceAll('"', "'"), [wrong]],
    ]) {
      writeFileSync(join(distDir, 'index.html'), indexHtml().replace('</head>', `${tags}</head>`));
      listRelease(distDir);
      assert.deepEqual(checkWebDist(distDir, { headersPath: SOURCE_HEADERS }).errors, expected, tags);
    }
  });
});

test('the URL to check comes from --url or from the JSON of cf previews deploy, and an empty stdout is named', async () => {
  const { extractCfPreviewUrl, parseCfPreviewJson, resolveTargetUrlFromCli } = await deployToolPromise;

  assert.equal(
    extractCfPreviewUrl({
      preview_urls: ['https://preview-losat-web.example.workers.dev/'],
      deployment_urls: ['https://abc123-losat-web.example.workers.dev'],
    }),
    'https://preview-losat-web.example.workers.dev',
  );
  assert.equal(
    parseCfPreviewJson(JSON.stringify({ preview_urls: ['https://preview-losat-web.example.workers.dev/'] })),
    'https://preview-losat-web.example.workers.dev',
  );
  assert.throws(() => parseCfPreviewJson(''), /cf JSON output is empty/);
  assert.throws(() => parseCfPreviewJson('   \n'), /cf JSON output is empty/);
  assert.throws(() => parseCfPreviewJson('{bad json'), /not valid JSON/);

  assert.equal(resolveTargetUrlFromCli({ url: ' https://losat.app/ ' }), 'https://losat.app');
  assert.throws(() => resolveTargetUrlFromCli({ url: 'losat.app' }), /invalid --url value: "losat\.app"/);
  assert.throws(() => resolveTargetUrlFromCli({}), /provide --url <url> or --cf-json <preview-json-path>/);

  withTempDir((dir) => {
    const emptyJson = join(dir, 'empty.json');
    writeFileSync(emptyJson, '');
    assert.throws(() => resolveTargetUrlFromCli({ cfJson: emptyJson }), /cf JSON output is empty/);
    const previewJson = join(dir, 'preview.json');
    writeFileSync(previewJson, JSON.stringify({ preview_urls: ['https://check-losat-web.example.workers.dev'] }));
    assert.equal(resolveTargetUrlFromCli({ cfJson: previewJson }), 'https://check-losat-web.example.workers.dev');

    const cliEmpty = spawnSync(process.execPath, [DEPLOY_CHECK_SCRIPT, '--cf-json', emptyJson], {
      encoding: 'utf8',
    });
    assert.equal(cliEmpty.status, 1);
    assert.match(cliEmpty.stderr, /cf JSON output is empty/);
    assert.doesNotMatch(cliEmpty.stderr, /SyntaxError/);
  });
});

const CONTENT_TYPES = {
  '': 'text/html; charset=utf-8',
  '.gzip': 'application/gzip',
  '.js': 'text/javascript; charset=utf-8',
  '.json': 'application/json',
  '.png': 'image/png',
  '.svg': 'image/svg+xml',
  '.txt': 'text/plain; charset=utf-8',
  '.webmanifest': 'application/manifest+json',
};

/**
 * The headers of the host's answer with `body` to a request of `path`: those of `_headers` (`rules`), over the host's
 * own `Cache-Control`, with a type and an ETag. An engine file is served as it is, without Content-Encoding.
 */
function hostHeaders(pathHeaders, path, body, rules) {
  return {
    'Cache-Control': 'public, max-age=0, must-revalidate',
    ...pathHeaders(path, rules),
    'Content-Type': CONTENT_TYPES[extname(path)],
    ETag: `"${sha256Hex(body).slice(0, 16)}"`,
  };
}

async function withMockSite(options, fn) {
  const { parseHeadersFile, pathHeaders } = await headersToolPromise;
  const rules = parseHeadersFile(readFileSync(SOURCE_HEADERS, 'utf8'));
  // The files of a test dist. `options.changed` has by path what the site serves otherwise: `body`, `headers` (an
  // undefined one is not sent), or null for a file that it does not have.
  const routes = new Map([...SITE].map(([path, body]) => [path, { body }]));
  for (const [path, change] of Object.entries(options.changed ?? {})) {
    if (change === null) routes.delete(path);
    else routes.set(path, { ...routes.get(path), ...change });
  }
  // As a host serves for a few seconds after a deploy: the previous version, whose root (`options.olderPage`) is of
  // another release and loads another bundle, and which has none of the new engine files, for the first
  // `options.olderRoots` requests of `/` (Infinity: always). `options.olderFiles` has by path for how many requests a
  // file is still the older one while `/` is already the new one.
  // `options.conditionalStatuses` has by path the statuses that the next conditional requests (with `If-None-Match`) of
  // the file get, in order, before it is served as usual (a host that has not yet got a new file at every edge);
  // `options.plainStatuses` the same for the requests without `If-None-Match`. `options.missingHeaders` has by path the
  // headers of its 404 beside those of `_headers`, `options.olderMissing` those of the first such 404s, in order (a host that
  // still answers with the version before).
  const site = { rootRequests: 0, requests: [], conditionalRequests: {}, plainRequests: {} };
  const olderRoot = { body: options.olderPage ?? indexHtml(OLDER_RELEASE, 'entry/index-0ldBu1ld.js') };

  const server = createServer((req, res) => {
    const reqPath = new URL(req.url ?? '/', 'http://127.0.0.1').pathname;
    site.requests.push(reqPath);
    const older = site.rootRequests < (options.olderRoots ?? 0);
    if (reqPath === '/' && req.headers['if-none-match'] === undefined) site.rootRequests += 1;
    let entry = routes.get(reqPath);
    if (older && reqPath === '/') entry = olderRoot;
    else if (older && reqPath.startsWith('/engine/')) entry = undefined;
    const nth = site.requests.filter((path) => path === reqPath).length;
    if (req.headers['if-none-match'] !== undefined) {
      site.conditionalRequests[reqPath] = (site.conditionalRequests[reqPath] ?? 0) + 1;
      const status = options.conditionalStatuses?.[reqPath]?.shift();
      if (status !== undefined) {
        res.writeHead(status, { 'Content-Type': 'text/plain' });
        res.end();
        return;
      }
    } else {
      site.plainRequests[reqPath] = (site.plainRequests[reqPath] ?? 0) + 1;
      const status = options.plainStatuses?.[reqPath]?.shift();
      if (status !== undefined) {
        res.writeHead(status, { 'Content-Type': 'text/plain' });
        res.end();
        return;
      }
    }
    if (nth <= (options.olderFiles?.[reqPath] ?? 0)) entry = { body: OLDER_FILES[reqPath] };
    if (!entry) {
      // As Cloudflare does: the headers of the path, and no Cache-Control of its own.
      res.writeHead(options.missingStatus ?? 404, { 'Content-Type': 'text/plain', ...pathHeaders(reqPath, rules), ...(options.olderMissing?.[reqPath]?.shift() ?? options.missingHeaders?.[reqPath]) });
      res.end('Not found');
      return;
    }
    // A host that drops the connection on an engine file before it answers.
    if (options.resetEngine && reqPath.startsWith('/engine/')) {
      req.socket.destroy();
      return;
    }

    const headers = { ...hostHeaders(pathHeaders, reqPath, entry.body, rules), ...entry.headers };
    for (const name of Object.keys(headers)) if (headers[name] === undefined) delete headers[name];
    if (options.sendNoindex) headers['X-Robots-Tag'] = 'noindex';
    if (options.dropEngineImmutable && reqPath.startsWith('/engine/')) delete headers['Cache-Control'];
    if (options.dropEngineEtag && reqPath.startsWith('/engine/')) delete headers.ETag;
    if (options.engineType && reqPath.startsWith('/engine/')) headers['Content-Type'] = options.engineType;
    // A host that marks the file compressed for the transfer (as it would a `.wasm` that it compressed itself).
    if (options.engineContentEncoding && reqPath.startsWith('/engine/')) headers['Content-Encoding'] = options.engineContentEncoding;

    if (headers.ETag !== undefined && req.headers['if-none-match'] === headers.ETag) {
      const h304 = { ...headers };
      delete h304['Content-Type'];
      if (options.dropCoepOn304) delete h304['Cross-Origin-Embedder-Policy'];
      res.writeHead(304, h304);
      res.end();
      return;
    }

    res.writeHead(200, headers);
    if (req.method === 'HEAD') {
      res.end();
    } else if (reqPath === options.stallBody) {
      // A host that sends the headers and the first bytes of the body, then nothing more. After 3 s it drops the
      // connection, so that a check that no longer meets its deadline fails the test instead of keeping it alive.
      res.write(Buffer.from(entry.body).subarray(0, 8));
      const drop = setTimeout(() => res.destroy(), 3000);
      res.on('close', () => clearTimeout(drop));
    } else {
      res.end(entry.body);
    }
  });

  await new Promise((done) => server.listen(0, '127.0.0.1', done));
  // Closed also when the test `options.testContext` ends, so that a test that times out in `fn` does not keep the
  // process alive.
  options.testContext?.after(() => {
    server.closeAllConnections();
    if (server.listening) server.close();
  });
  const addr = server.address();
  const baseUrl = `http://127.0.0.1:${addr.port}`;
  try {
    return await fn(baseUrl, site);
  } finally {
    server.closeAllConnections();
    await new Promise((done) => server.close(done));
  }
}

test('checkDeployedSite passes against a compliant server (including 304 and noindex)', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const { REQUIRED_DIST_FILES } = await distToolPromise;
  await withMockSite({ sendNoindex: true }, async (url) => {
    const result = await checkDeployedSite(url, {
      headersPath: SOURCE_HEADERS,
      expectNoindex: true,
      retries: 1,
      retryDelayMs: 10,
    });
    assert.equal(result.ok, true, result.errors.join('\n'));
    assert.ok(result.checkedPaths.includes(`/engine/${SERIAL_GZ}`) && result.checkedPaths.includes(`/engine/${THREADS_GZ}`));

    // The engine files of a dist that the site serves.
    const dir = mkdtempSync(join(tmpdir(), 'losat-web-deploy-dist-'));
    try {
      const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
      const withDist = await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, distDir, retries: 1, retryDelayMs: 10 });
      assert.equal(withDist.ok, true, withDist.errors.join('\n'));
    } finally {
      rmSync(dir, { recursive: true, force: true });
    }
  });
});

test('checkDeployedSite wants the text of robots.txt, whatever Cloudflare puts around it, and no headers', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const check = (url) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 1, retryDelayMs: 1 });
  const cloudflares = '# As a condition of accessing this website, you agree\n';
  const headers = { 'Cache-Control': undefined };
  await withMockSite({ changed: { '/robots.txt': { body: `${cloudflares}\n${readFileSync(SOURCE_ROBOTS, 'utf8')}`, headers } } }, async (url) => {
    assert.deepEqual((await check(url)).errors, []);
  });
  await withMockSite({ changed: { '/robots.txt': { body: cloudflares, headers } } }, async (url) => {
    assertErrors((await check(url)).errors, ['/robots.txt: does not hold the text of web/app/public/robots.txt']);
  });
  await withMockSite({ changed: { '/robots.txt': null } }, async (url) => {
    assertErrors((await check(url)).errors, ['/robots.txt: expected HTTP 200, got 404']);
  });
  // The version before, for the first request after a deploy.
  await withMockSite({ olderFiles: { '/robots.txt': 1 } }, async (url, site) => {
    assert.deepEqual((await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 3, retryDelayMs: 1 })).errors, []);
    assert.equal(site.plainRequests['/robots.txt'], 2);
  });
});

test('checkDeployedSite wants each engine file as built: its module, gzip without Content-Encoding, its type', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const { REQUIRED_DIST_FILES } = await distToolPromise;
  const check = (url, distDir) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, distDir, retries: 1, retryDelayMs: 10 });
  const serialPath = `/engine/${SERIAL_GZ}`;
  const engineErrors = (result) => result.errors.filter((e) => e.startsWith('/engine/'));

  // A body that holds another module than the name says.
  const otherModule = Buffer.concat([WASM_HEADER, Buffer.from('another module')]);
  await withMockSite({ changed: { [serialPath]: { body: engineFixture('serial', otherModule).file } } }, async (url) => {
    assert.deepEqual(engineErrors(await check(url)), [
      `${serialPath}: the body decompresses to a module whose SHA-256 (${sha256Hex(otherModule)}) does not start with the digest in its name`,
    ]);
  });

  // A dist whose file of that name holds another module than the site serves.
  await withMockSite({}, async (url) => {
    const dir = mkdtempSync(join(tmpdir(), 'losat-web-deploy-dist-'));
    try {
      const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
      writeFileSync(join(distDir, 'engine', SERIAL_GZ), engineFixture('serial', otherModule).file);
      const distFile = join(distDir, 'engine', SERIAL_GZ);
      assert.deepEqual(engineErrors(await check(url, distDir)), [
        `${serialPath}: the body decompresses to a module (SHA-256 ${sha256Hex(ENGINES.serial.module)}) other than the one in ${distFile} (SHA-256 ${sha256Hex(otherModule)})`,
      ]);
    } finally {
      rmSync(dir, { recursive: true, force: true });
    }
  });

  // A host that marks the files `Content-Encoding: gzip`: a client takes the gzip off, as a browser would.
  await withMockSite({ engineContentEncoding: 'gzip' }, async (url) => {
    const errors = engineErrors(await check(url));
    for (const path of [serialPath, `/engine/${THREADS_GZ}`]) {
      assert.ok(errors.some((e) => e.startsWith(`${path}: served with Content-Encoding "gzip"`)), errors.join('\n'));
      assert.ok(errors.some((e) => e.startsWith(`${path}: the body does not decompress as gzip`)), errors.join('\n'));
    }
  });

  // A `_headers` that gives the engine files no type (Cloudflare gives a `.gzip` name none of its own).
  await withMockSite({}, async (url) => {
    const dir = mkdtempSync(join(tmpdir(), 'losat-web-deploy-headers-'));
    try {
      const headersPath = join(dir, '_headers');
      const source = readFileSync(SOURCE_HEADERS, 'utf8');
      const untyped = source.replace(/^  Content-Type: application\/gzip\n/m, '');
      assert.notEqual(untyped, source);
      writeFileSync(headersPath, untyped);
      const result = await checkDeployedSite(url, { headersPath, retries: 1, retryDelayMs: 10 });
      assert.deepEqual(engineErrors(result), [
        `${serialPath}: _headers gives the engine files no Content-Type`,
        `/engine/${THREADS_GZ}: _headers gives the engine files no Content-Type`,
      ]);
    } finally {
      rmSync(dir, { recursive: true, force: true });
    }
  });

  // Another type than `_headers` gives (application/gzip), and no ETag to revalidate with.
  await withMockSite({ engineType: 'application/wasm', dropEngineEtag: true }, async (url) => {
    assert.deepEqual(engineErrors(await check(url)), [
      `${serialPath}: expected Content-Type application/gzip, got "application/wasm"`,
      `${serialPath}: missing ETag header on 200 response (cannot test 304 revalidation)`,
      `/engine/${THREADS_GZ}: expected Content-Type application/gzip, got "application/wasm"`,
      `/engine/${THREADS_GZ}: missing ETag header on 200 response (cannot test 304 revalidation)`,
    ]);
  });
});

test('checkDeployedSite waits until the live site serves the build of --dist, then checks that build', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const { REQUIRED_DIST_FILES } = await distToolPromise;
  const dir = mkdtempSync(join(tmpdir(), 'losat-web-deploy-dist-'));
  try {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const { id: release } = listRelease(distDir);
    const check = (url, retries) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, distDir, retries, retryDelayMs: 1 });
    const enginePaths = [`/engine/${SERIAL_GZ}`, `/engine/${THREADS_GZ}`];

    // The previous version for the first three requests of `/`: its engine files are not there yet (404).
    await withMockSite({ olderRoots: 3 }, async (url, site) => {
      const result = await check(url, 5);
      assert.equal(result.ok, true, result.errors.join('\n'));
      assert.equal(site.rootRequests, 4);
      for (const path of enginePaths) {
        assert.ok(result.checkedPaths.includes(path), path);
        // Every request of the engine file came after the fourth `/`, the first of the new build.
        assert.ok(site.requests.indexOf(path) > site.requests.lastIndexOf('/'), site.requests.join(' '));
      }
    });

    // A site that never serves the new build: no header check runs, and the message names the expected release and the
    // one that the site serves (or none: a version from before the releases had names).
    const page = indexHtml(OLDER_RELEASE);
    for (const [olderPage, is] of [
      [page, `is of release ${OLDER_RELEASE}`],
      [page.replace(/<meta name="losat-release"[^>]*>/, ''), 'names no release'],
      [indexHtml(''), 'names no release'],
    ]) {
      await withMockSite({ olderRoots: Infinity, olderPage }, async (url, site) => {
        const result = await check(url, 3);
        assert.equal(result.ok, false);
        assertErrors(result.errors, [
          new RegExp(`^the live site does not serve release ${release} after 3 attempts over \\d+ s: GET / ${is}$`),
        ]);
        assert.deepEqual(result.checkedPaths, []);
        assert.deepEqual(site.requests, ['/', '/', '/']);
      });
    }

    // The page is already of the new release, but `/release.json` or `/sw.js` still comes from the older one for two
    // requests: the check waits for it. When it stays the older one, the check of that file says so.
    const files = ['/release.json', '/sw.js'];
    for (const path of files) {
      const round = ['/', ...files.slice(0, files.indexOf(path) + 1)];
      await withMockSite({ olderFiles: { [path]: 2 } }, async (url, site) => {
        const result = await check(url, 5);
        assert.equal(result.ok, true, result.errors.join('\n'));
        const waited = [...round, ...round, '/', ...files];
        assert.deepEqual(site.requests.slice(0, waited.length), waited);
      });
      await withMockSite({ olderFiles: { [path]: Infinity } }, async (url) => {
        const { errors } = await check(url, 3);
        assert.equal(errors[0], `${path}: the body is not that of ${join(distDir, path.slice(1))}`);
      });
    }

    // Without --dist the first page that answers 200 is checked, as before: here the previous version, whose
    // bundle the site no longer has, and whose release is not the one that the site lists.
    await withMockSite({ olderRoots: Infinity }, async (url) => {
      const result = await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 1, retryDelayMs: 1 });
      assert.deepEqual(result.errors.slice(0, 2), [
        `/release.json: is of release "${release}", but / is of release ${OLDER_RELEASE}`,
        '/entry/index-0ldBu1ld.js: expected HTTP 200, got 404',
      ]);
    });

    // A dist whose index.html names no release, or that has none, cannot say what to wait for.
    const index = join(distDir, 'index.html');
    for (const change of [() => writeFileSync(index, indexHtml('')), () => writeFileSync(index, '<!doctype html>\n'), () => rmSync(index)]) {
      change();
      await withMockSite({}, async (url, site) => {
        assert.deepEqual((await check(url, 3)).errors, [`${index} names no release to check`]);
        assert.deepEqual(site.requests, []);
      });
    }
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

test('checkDeployedSite wants /release.json and /sw.js of the page it serves, asked for again at every use', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const { REQUIRED_DIST_FILES } = await distToolPromise;
  const check = (changed, distDir) =>
    withMockSite({ changed }, async (url) => {
      const { ok, errors } = await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, distDir, retries: 1, retryDelayMs: 10 });
      assert.equal(ok, errors.length === 0);
      return errors;
    });
  const list = JSON.parse(SITE.get('/release.json').toString('utf8'));
  const page = SITE.get('/').toString('utf8');
  const [listType, workerType] = ['application/json', 'text/javascript or application/javascript'];
  const askAgain = (path, value) => `${path}: a browser must ask again at every use, but Cache-Control is ${JSON.stringify(value)}`;
  const rewritten = page.replace('</body>', '<script src="https://host.invalid/beacon.js"></script></body>');
  const changedPage = (html, listed) =>
    `/: the page has SHA-256 ${sha256Hex(html)}, but /release.json lists ${listed}: the host changed it`;

  for (const [changed, expected] of [
    // Two forms that a host may use.
    [{ '/sw.js': { headers: { 'Content-Type': 'application/javascript', 'Cache-Control': 'no-cache' } } }, []],

    [{ '/release.json': null, '/sw.js': null }, ['/release.json: expected HTTP 200, got 404', '/sw.js: expected HTTP 200, got 404']],
    [
      { '/release.json': { headers: { 'Content-Type': 'text/plain' } }, '/sw.js': { headers: { 'Content-Type': undefined } } },
      [`/release.json: expected Content-Type ${listType}, got "text/plain"`, `/sw.js: expected Content-Type ${workerType}, got ""`],
    ],
    [
      { '/sw.js': { headers: { 'Cross-Origin-Embedder-Policy': undefined } } },
      ['/sw.js: missing header Cross-Origin-Embedder-Policy'],
    ],
    // Kept for good, for some hours, and for as long as the browser likes.
    [
      { '/release.json': { headers: { 'Cache-Control': 'public, max-age=0, immutable' } }, '/sw.js': { headers: { 'Cache-Control': 'public, max-age=14400' } } },
      [askAgain('/release.json', 'public, max-age=0, immutable'), askAgain('/sw.js', 'public, max-age=14400')],
    ],
    [{ '/sw.js': { headers: { 'Cache-Control': undefined } } }, [askAgain('/sw.js', '')]],

    // A list that is none, that is of another release, and that does not list the page.
    [{ '/release.json': { body: '<!doctype html>' } }, [/^\/release\.json: not JSON \(.+\)$/]],
    [{ '/release.json': { body: 'null' } }, [`/release.json: is of release undefined, but / is of release ${list.id}`]],
    [
      { '/release.json': { body: JSON.stringify({ ...list, id: OLDER_RELEASE }) } },
      [`/release.json: is of release "${OLDER_RELEASE}", but / is of release ${list.id}`],
    ],
    [{ '/release.json': { body: JSON.stringify({ ...list, files: {} }) } }, ['/release.json: does not list /']],
    [
      { '/release.json': { body: JSON.stringify({ ...list, files: list.files.filter((file) => file.path !== '/') }) } },
      ['/release.json: does not list /'],
    ],

    // A page that the host rewrote, and one of no release.
    [{ '/': { body: rewritten } }, [changedPage(rewritten, sha256Hex(page))]],
    [{ '/': { body: indexHtml('') } }, [`/release.json: is of release "${list.id}", but / names no release`]],
    [
      { '/': { body: indexHtml('') }, '/release.json': { body: JSON.stringify({ ...list, id: '' }) } },
      ['/release.json: is of release "", but / names no release'],
    ],
  ]) {
    assertErrors(await check(changed), expected);
  }

  // With a dist, both files are the dist's, to the byte.
  const dir = mkdtempSync(join(tmpdir(), 'losat-web-deploy-dist-'));
  try {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const changed = { '/release.json': { body: JSON.stringify(list) }, '/sw.js': { body: 'self.skipWaiting();\n' } };
    assert.deepEqual(await check(changed), []);
    assert.deepEqual(await check(changed, distDir), [
      `/release.json: the body is not that of ${join(distDir, 'release.json')}`,
      `/sw.js: the body is not that of ${join(distDir, 'sw.js')}`,
    ]);
    rmSync(join(distDir, 'sw.js'));
    assert.deepEqual(await check({}, distDir), [`/sw.js: ${join(distDir, 'sw.js')} does not exist, so the body cannot be compared`]);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

// The timeout option of the test (10 s) fails a check that would wait for a stalled body without end.
test('checkDeployedSite fails within timeoutMs on a body that stalls after its headers, naming the path', { timeout: 10_000 }, async (t) => {
  const { checkDeployedSite } = await deployToolPromise;
  const timeoutMs = 200;
  const check = (url) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 2, retryDelayMs: 1, timeoutMs });
  const timed = async (run) => {
    const started = Date.now();
    const outcome = await run();
    return { outcome, ms: Date.now() - started };
  };

  // `/`: each attempt ends at the deadline, and the check fails once the attempts are spent.
  await withMockSite({ stallBody: '/', testContext: t }, async (url, site) => {
    const { outcome: result, ms } = await timed(() => check(url));
    assert.deepEqual(result.errors, [`root reachability failed: GET /: no complete response within ${timeoutMs} ms`]);
    assert.deepEqual(site.requests, ['/', '/']);
    assert.ok(ms < 2 * timeoutMs + 2000, `${ms} ms`);
  });

  // An engine file: the check ends at its request, which it reports as an error.
  const enginePath = `/engine/${SERIAL_GZ}`;
  const message = `GET ${enginePath}: no complete response within ${timeoutMs} ms`;
  await withMockSite({ stallBody: enginePath, testContext: t }, async (url) => {
    const { outcome: result, ms } = await timed(() => check(url));
    assert.equal(result.ok, false);
    assert.deepEqual(result.errors, [message]);
    assert.equal(result.checkedPaths.at(-1), enginePath);
    assert.ok(ms < timeoutMs + 2000, `${ms} ms`);
  });

  // The CLI prints that message and exits 1.
  await withMockSite({ stallBody: enginePath, testContext: t }, async (url) => {
    await assert.rejects(
      execFileAsync(
        process.execPath,
        [DEPLOY_CHECK_SCRIPT, '--url', url, '--headers', SOURCE_HEADERS, '--retries', '1', '--timeout-ms', String(timeoutMs)],
        { encoding: 'utf8' },
      ),
      (error) => error.code === 1 && error.stderr.includes(`ERROR: ${message}\n`),
    );
  });
});

test('checkDeployedSite keeps the errors found before a request that fails after /, and names its path and cause', async (t) => {
  const { checkDeployedSite } = await deployToolPromise;
  const { parseHeadersFile, pathHeaders } = await headersToolPromise;
  const rules = parseHeadersFile(readFileSync(SOURCE_HEADERS, 'utf8'));
  const enginePath = `/engine/${SERIAL_GZ}`;
  // A host that answers `/` (with a wrong header) and what comes after it, then resets the connection on an engine file.
  const requests = [];
  const fetchImpl = async (url, init) => {
    const path = new URL(url).pathname;
    requests.push(path);
    if (path === enginePath) {
      throw new TypeError('fetch failed', { cause: Object.assign(new Error('read ECONNRESET'), { code: 'ECONNRESET' }) });
    }
    const headers = hostHeaders(pathHeaders, path, SITE.get(path), rules);
    if (path === '/') headers['Referrer-Policy'] = 'origin';
    if (init.headers?.['If-None-Match'] === headers.ETag) return new Response(null, { status: 304, headers });
    return new Response(SITE.get(path), { status: 200, headers });
  };
  const result = await checkDeployedSite('https://losat.invalid', {
    headersPath: SOURCE_HEADERS,
    fetchImpl,
    retries: 1,
    retryDelayMs: 1,
  });
  assert.equal(result.ok, false);
  assert.deepEqual(result.errors, [
    '/: header Referrer-Policy expected "no-referrer", got "origin"',
    `GET ${enginePath}: fetch failed (read ECONNRESET)`,
  ]);
  const files = [STYLES, BUNDLE, CHUNK].map((rel) => `/${rel}`);
  assert.deepEqual(result.checkedPaths, ['/', '/release.json', '/sw.js', ...files, enginePath]);
  assert.deepEqual(requests, ['/', '/', '/release.json', '/sw.js', ...files.flatMap((path) => [path, path]), enginePath]);

  // The CLI prints every error, those found before and that of the request (with undici's cause), and exits 1.
  await withMockSite({ resetEngine: true, testContext: t }, async (url) => {
    await assert.rejects(
      execFileAsync(
        process.execPath,
        [DEPLOY_CHECK_SCRIPT, '--url', url, '--headers', SOURCE_HEADERS, '--retries', '1', '--expect-noindex'],
        { encoding: 'utf8' },
      ),
      (error) => {
        assert.equal(error.code, 1);
        const lines = error.stderr.split('\n').filter((line) => line.startsWith('ERROR: '));
        assert.equal(lines.length, 2, error.stderr);
        assert.equal(lines[0], 'ERROR: /: expected X-Robots-Tag containing "noindex" on preview URL, got ""');
        assert.ok(lines[1].startsWith(`ERROR: GET ${enginePath}: fetch failed (`) && lines[1].endsWith(')'), lines[1]);
        return true;
      },
    );
  });
});

test('checkDeployedSite catches missing COEP on 304, missing noindex, missing immutable, and non-404 fallback', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const mock = { sendNoindex: false, dropCoepOn304: true, dropEngineImmutable: true, changed: { [`/${CHUNK}`]: { headers: { 'Cache-Control': undefined } } }, missingStatus: 200 };
  await withMockSite(mock, async (url) => {
    const result = await checkDeployedSite(url, {
      headersPath: SOURCE_HEADERS,
      expectNoindex: true,
      retries: 1,
      retryDelayMs: 10,
    });
    assert.equal(result.ok, false);
    assert.ok(result.errors.some((e) => e.includes('(304)') && e.includes('Cross-Origin-Embedder-Policy')));
    assert.ok(result.errors.some((e) => e.includes('X-Robots-Tag')));
    for (const path of [`/${CHUNK}`, `/engine/${SERIAL_GZ}`, `/engine/${THREADS_GZ}`]) {
      assert.ok(result.errors.includes(`${path}: missing header Cache-Control`), `${path}: ${result.errors.join('\n')}`);
    }
    assert.ok(result.errors.some((e) => e.includes('expected HTTP 404')));
  });
});

test('checkDeployedSite wants the files that the page names asked for again at every use, later ones kept for a day to a week, and no 404 kept longer', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const check = (url) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 1, retryDelayMs: 1 });
  const forGood = 'public, max-age=31536000, immutable';
  const week = 'public, max-age=604800';
  for (const path of [`/${BUNDLE}`, `/${STYLES}`]) {
    for (const caching of [forGood, 'public, max-age=60', undefined]) {
      await withMockSite({ changed: { [path]: { headers: { 'Cache-Control': caching } } } }, async (url) => {
        const { errors } = await check(url);
        assert.deepEqual(errors, [`${path}: a browser must ask again at every use, but Cache-Control is ${JSON.stringify(caching ?? '')}`]);
      });
    }
    await withMockSite({ changed: { [path]: { headers: { 'Cross-Origin-Resource-Policy': 'cross-origin' } } } }, async (url) => {
      assert.ok((await check(url)).errors.includes(`${path}: header Cross-Origin-Resource-Policy expected "same-origin", got "cross-origin"`));
    });
    await withMockSite({ changed: { [path]: { headers: { ETag: undefined } } } }, async (url) => {
      assert.deepEqual((await check(url)).errors, [`${path}: missing ETag header on 200 response (cannot test 304 revalidation)`]);
    });
  }
  // So must it for the page itself and for a public file, whose names stay.
  for (const path of ['/', '/favicon.svg']) {
    for (const caching of [forGood, week]) {
      await withMockSite({ changed: { [path]: { headers: { 'Cache-Control': caching } } } }, async (url) => {
        assert.deepEqual((await check(url)).errors, [
          ...(path === '/' ? [`/: header Cache-Control expected "public, max-age=0, must-revalidate, no-transform", got ${JSON.stringify(caching)}`] : []),
          `${path}: a browser must ask again at every use, but Cache-Control is ${JSON.stringify(caching)}`,
        ]);
      });
    }
  }
  for (const caching of [forGood, 'public, max-age=0, must-revalidate', 'public, max-age=86399', undefined]) {
    await withMockSite({ changed: { [`/${CHUNK}`]: { headers: { 'Cache-Control': caching } } } }, async (url) => {
      assert.deepEqual((await check(url)).errors, [
        caching === undefined ? `/${CHUNK}: missing header Cache-Control` : `/${CHUNK}: header Cache-Control expected ${JSON.stringify(week)}, got ${JSON.stringify(caching)}`,
        `/${CHUNK}: a browser must keep it for at least a day and at most a week, but Cache-Control is ${JSON.stringify(caching ?? '')}`,
      ]);
    });
  }
  // The file of /assets/ that is checked is one that these two name: none is an error, but not when one of them did not come.
  const noLater = '/: its scripts and style sheets name no file of /assets/';
  const bundle = `const e = ["/engine/${SERIAL_GZ}", "/engine/${THREADS_GZ}"];`;
  await withMockSite({ changed: { [`/${BUNDLE}`]: { body: Buffer.from(bundle) } } }, async (url) => {
    assert.deepEqual((await check(url)).errors, [noLater]);
  });
  await withMockSite({ plainStatuses: { [`/${BUNDLE}`]: [404] } }, async (url) => {
    const { errors } = await check(url);
    assert.equal(errors[0], `/${BUNDLE}: expected HTTP 200, got 404`);
    assert.ok(!errors.includes(noLater), errors.join('\n'));
  });
  // Of a 404 the host says nothing (Cloudflare, for a path without a rule), or how long it holds.
  const entryProbe = '/entry/__losat_missing_probe__.js';
  const assetsProbe = '/assets/__losat_missing_probe__.js';
  for (const [probe, caching, kept] of [
    [entryProbe, undefined, undefined],
    [entryProbe, 'public, max-age=0, must-revalidate', undefined],
    [entryProbe, 'no-store', undefined],
    [entryProbe, forGood, ''],
    [entryProbe, 'max-age=60', ''],
    [entryProbe, 'public', ''],
    [assetsProbe, undefined, undefined],
    [assetsProbe, week, undefined],
    [assetsProbe, 'max-age=604801', ' longer than a week'],
    [assetsProbe, forGood, ' longer than a week'],
  ]) {
    await withMockSite({ missingHeaders: { [probe]: caching === undefined ? {} : { 'Cache-Control': caching } } }, async (url, site) => {
      const result = await check(url);
      assert.deepEqual(result.errors, kept === undefined ? [] : [`${probe}: a browser would keep this 404${kept}: Cache-Control is ${JSON.stringify(caching)}`]);
      assert.ok(result.checkedPaths.includes(probe));
      assert.equal(site.plainRequests[probe], 1);
    });
  }
});

test('checkDeployedSite asks again for a file that is missing while the version before may still answer', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const older = { 'Cache-Control': 'public, max-age=31536000, immutable' };
  for (const probe of ['/assets/__losat_missing_probe__.js', '/entry/__losat_missing_probe__.js']) {
    const check = (url) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 3, retryDelayMs: 1 });
    await withMockSite({ olderMissing: { [probe]: [older, older] } }, async (url, site) => {
      assert.deepEqual((await check(url)).errors, []);
      assert.equal(site.plainRequests[probe], 3);
    });
    await withMockSite({ missingHeaders: { [probe]: older } }, async (url, site) => {
      const { errors } = await check(url);
      assert.equal(errors.length, 1);
      assert.match(errors[0], new RegExp(`^${probe}: a browser would keep this 404.* after 3 attempts over \\d+ s$`));
      assert.equal(site.plainRequests[probe], 3);
    });
  }
});

test('checkDeployedSite asks again for a 304 that got 404, and only for 404', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const path = `/engine/${THREADS_GZ}`;
  const check = (url) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 3, retryDelayMs: 1 });

  // The host does not yet serve the new file to the first two conditional requests, then it does.
  await withMockSite({ conditionalStatuses: { [path]: [404, 404] } }, async (url, site) => {
    const result = await check(url);
    assert.equal(result.ok, true, result.errors.join('\n'));
    assert.equal(site.conditionalRequests[path], 3);
  });

  // 404 at every attempt: the error names the attempts and the seconds, and no attempt is added.
  await withMockSite({ conditionalStatuses: { [path]: [404, 404, 404] } }, async (url, site) => {
    const result = await check(url);
    assert.equal(result.ok, false);
    assertErrors(result.errors, [new RegExp(`^${path} \\(If-None-Match\\): expected HTTP 304, got 404 after 3 attempts over \\d+ s$`)]);
    assert.equal(site.conditionalRequests[path], 3);
  });

  // Any other status is an error at once.
  for (const status of [200, 500]) {
    await withMockSite({ conditionalStatuses: { [path]: [status, 404] } }, async (url, site) => {
      const result = await check(url);
      assert.equal(result.ok, false);
      assertErrors(result.errors, [`${path} (If-None-Match): expected HTTP 304, got ${status}`]);
      assert.equal(site.conditionalRequests[path], 1);
    });
  }
});

test('checkDeployedSite checks the headers of a 304 that came after a 404', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const path = `/engine/${THREADS_GZ}`;
  await withMockSite({ conditionalStatuses: { [path]: [404] }, dropCoepOn304: true }, async (url, site) => {
    const result = await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 3, retryDelayMs: 1 });
    assert.equal(result.ok, false);
    assert.equal(site.conditionalRequests[path], 2);
    assert.ok(
      result.errors.includes(`${path} (304): missing header Cross-Origin-Embedder-Policy`),
      result.errors.join('\n'),
    );
  });
});

test('checkDeployedSite asks again for a file of the release that got 404, and only for 404', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const check = (url, retries = 3) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries, retryDelayMs: 1 });
  // A file of the page, one that it loads later, an engine file and a public file, each asked for without If-None-Match.
  for (const path of [`/${BUNDLE}`, `/${CHUNK}`, `/engine/${SERIAL_GZ}`, '/favicon.svg']) {
    // 404, then the file: passes.
    await withMockSite({ plainStatuses: { [path]: [404] } }, async (url, site) => {
      const result = await check(url);
      assert.equal(result.ok, true, result.errors.join('\n'));
      assert.equal(site.plainRequests[path], 2);
    });
    // 404 at every attempt: the error names the attempts and the seconds, and no attempt is added.
    await withMockSite({ plainStatuses: { [path]: [404, 404, 404, 404] } }, async (url, site) => {
      const result = await check(url);
      assert.equal(result.ok, false);
      assert.ok(
        result.errors.some((e) => new RegExp(`^${path}: expected HTTP 200, got 404 after 3 attempts over \\d+ s$`).test(e)),
        result.errors.join('\n'),
      );
      assert.equal(site.plainRequests[path], 3);
    });
    // Any other status is an error at once.
    await withMockSite({ plainStatuses: { [path]: [500, 404] } }, async (url, site) => {
      const result = await check(url);
      assert.equal(result.ok, false);
      assert.ok(result.errors.includes(`${path}: expected HTTP 200, got 500`), result.errors.join('\n'));
      assert.equal(site.plainRequests[path], 1);
    });
  }
  // With one attempt there is no asking again, and the message is the plain one.
  await withMockSite({ plainStatuses: { '/favicon.svg': [404] } }, async (url, site) => {
    const result = await check(url, 1);
    assert.deepEqual(result.errors, ['/favicon.svg: expected HTTP 200, got 404']);
    assert.equal(site.plainRequests['/favicon.svg'], 1);
  });
  // The unknown path that must return 404 is asked for once.
  await withMockSite({}, async (url, site) => {
    assert.equal((await check(url)).ok, true);
    assert.equal(site.plainRequests['/__losat_missing_probe__'], 1);
  });
});

test('checkDeployedSite waits for the 404s of the whole check within one bound', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  // retries 4 and a base of 1 ms: the waits of `/` are 1 + 2 + 3 = 6 ms, and the 404 waits of the check share them.
  const paths = ['/manifest.webmanifest', '/favicon.svg', '/LICENSE.txt', '/THIRD_PARTY_NOTICES.txt'];
  const never = Array(50).fill(404);
  const plainStatuses = Object.fromEntries(paths.map((path) => [path, [...never]]));
  await withMockSite({ plainStatuses }, async (url, site) => {
    const result = await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 4, retryDelayMs: 1 });
    assert.equal(result.ok, false);
    // The first file used the bound (4 attempts); the others got their first request only, and fail at once.
    assert.deepEqual(
      paths.map((path) => site.plainRequests[path]),
      [4, 1, 1, 1],
    );
    assertErrors(result.errors, [
      /^\/manifest\.webmanifest: expected HTTP 200, got 404 after 4 attempts over \d+ s$/,
      '/favicon.svg: expected HTTP 200, got 404',
      '/LICENSE.txt: expected HTTP 200, got 404',
      '/THIRD_PARTY_NOTICES.txt: expected HTTP 200, got 404',
    ]);
  });
  // A file that recovers uses only the waits that it needs: 404, 404, then 200 (waits 1 + 2 ms), and the next file,
  // which gets one 404, waits 1 ms more (3 + 1 = 4 fits in the bound of 6 ms) and passes at its second request.
  await withMockSite({ plainStatuses: { [paths[0]]: [404, 404], [paths[1]]: [404] } }, async (url, site) => {
    const result = await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 4, retryDelayMs: 1 });
    assert.equal(result.ok, true, result.errors.join('\n'));
    assert.deepEqual([site.plainRequests[paths[0]], site.plainRequests[paths[1]]], [3, 2]);
  });
});

test('check_deploy_headers CLI refuses a --retries that is not a positive integer', () => {
  for (const value of ['0', '1.5', 'abc', '-2', '']) {
    const run = spawnSync(process.execPath, [DEPLOY_CHECK_SCRIPT, '--url', 'http://127.0.0.1:9', '--retries', value], {
      encoding: 'utf8',
    });
    assert.equal(run.status, 1, `${JSON.stringify(value)}: ${run.stderr}`);
    assert.match(run.stderr, /^ERROR: --retries wants a positive integer, got /m);
    assert.doesNotMatch(run.stderr, /at \S+ \(|node:internal/);
  }
  const missing = spawnSync(process.execPath, [DEPLOY_CHECK_SCRIPT, '--url', 'http://127.0.0.1:9', '--retries'], { encoding: 'utf8' });
  assert.equal(missing.status, 1);
  assert.match(missing.stderr, /--retries wants a positive integer, got undefined/);
});

test('check_deploy_headers CLI checks the site of --url and names it', async () => {
  await withMockSite({ sendNoindex: false }, async (url) => {
    const { stdout } = await execFileAsync(
      process.execPath,
      [DEPLOY_CHECK_SCRIPT, '--url', url, '--headers', SOURCE_HEADERS, '--retries', '1'],
      { encoding: 'utf8' },
    );
    assert.match(stdout, /^Checked \d+ endpoints on /);
    assert.ok(stdout.includes(`passed on ${url}\n`), stdout);
  });
});

// ---- .github/workflows/web.yml and the workflows that it calls

/** A path from the repository's root, read as text. */
const readRepoFile = (path) => readFileSync(join(REPO_ROOT, path), 'utf8');
const LOCKFILE = 'web/package-lock.json';

/** A workflow's text without its comment lines. */
const uncommented = (text) => text.replace(/^[ \t]*#.*$/gm, '');

/** Where a key of a workflow can start: at a line's start (after a `- `), or after the `{`, `[` or `,` of a flow collection. */
const KEY_START = String.raw`(?:^[ \t]*(?:-[ \t]*)?|[[{,][ \t]*)`;

/**
 * The anchors and shorthand tags before a key (`&a`, `!!str`), each followed by a space. Each stops at a flow indicator
 * (`,`, `[`, `]`, `{`, `}`), as YAML's anchor and tag characters do: so the pattern reads a line in linear time, also a
 * long one of flow starts (`,&,&...`). A verbatim tag (`!<tag:yaml.org,2002:str>`) can hold flow indicators: it is not
 * read here, and `UNREAD_KEY` refuses it.
 */
const PROPERTIES = String.raw`(?:(?:&[^\s,[\]{}]+|![^\s,[\]{}<]*)[ \t]+)*`;

/**
 * The places where a workflow's text has the key `key`, spelled out (plain, or quoted without an escape): in a block
 * mapping (`key: v`, `- key: v`) or in a flow one (`- { name: n, key: v }`, `[key: v]`), with or without an anchor or
 * a shorthand tag before it (`&a key: v`, `!!str key: v`). `value` reads what follows the colon. A new pattern at each
 * call: a `g` pattern keeps its place between calls.
 */
const keyAt = (key, value = '') => new RegExp(String.raw`${KEY_START}${PROPERTIES}(["']?)${key}\1[ \t]*:${value}`, 'gm');

/**
 * A key that `keyAt` does not read, which could be any key: an explicit one (`? key`, its colon on the next line), an
 * alias (`*a : v`), one with a verbatim tag (`!<tag:yaml.org,2002:str> key: v`: any verbatim tag where a key can start
 * is refused, as its end is not read), or a double-quoted one with an escape
 * (`"k\x65y": v`), with or without an anchor or a tag before it (`&a "k\x65y": v`). A double-quoted value with an
 * escape (`- "a\tb"`, a `run:` line that starts with one) is no key: the closed scalar must be followed by the key's
 * colon. Its first escape is the one the pattern requires, so a long quoted text with many escapes is read in linear
 * time.
 */
const UNREAD_KEY = new RegExp(
  String.raw`${KEY_START}(?:\?(?:[ \t]|$)|\*[^\s,[\]{}]+[ \t]*:(?:[ \t]|$)|${PROPERTIES}(?:!<|"[^"\\\n]*\\.(?:[^"\\\n]|\\.)*"[ \t]*:))`,
);

/** The value of each `uses:` key of a workflow (`keyAt`), on its line or on the next one. */
const usesOf = (text) => [...uncommented(text).matchAll(keyAt('uses', String.raw`\s*([^\s#,}\]]+)`))].map((match) => match[2]);

/**
 * A workflow of this repository that a job calls (`uses: ./.github/workflows/web-walk.yml`): GitHub runs it at the
 * caller's commit, which pins it, and its text is part of the run.
 */
const LOCAL_WORKFLOW = /^\.\/\.github\/workflows\/[^/]+$/;

/**
 * The files of a run of web.yml, by path from the repository's root: web.yml and every workflow of this repository
 * that it calls, and that those call.
 */
function workflowRun(read = readRepoFile) {
  const files = new Map();
  const visit = (path) => {
    if (files.has(path)) return;
    files.set(path, read(path));
    for (const used of usesOf(files.get(path))) if (LOCAL_WORKFLOW.test(used)) visit(used.slice(2));
  };
  visit('.github/workflows/web.yml');
  return files;
}

/** The version of @playwright/test that `npm ci` installs for web/app: the entry of the lock file that Node resolves from there. */
function playwrightVersion(read = readRepoFile) {
  const { packages } = JSON.parse(read(LOCKFILE));
  const version = (packages['app/node_modules/@playwright/test'] ?? packages['node_modules/@playwright/test'])?.version;
  assert.match(version ?? '', /^\d+\.\d+\.\d+/, `${LOCKFILE} has no @playwright/test`);
  return version;
}

/**
 * What is wrong in the files of a run (`workflowRun`), each line naming its file:
 * - Cloudflare publishes the site (web/deploy/README.md): without a secret or a variable, nothing here can. So no file
 *   reads one, and no file has a `secrets:` key: no job gives secrets to a workflow that it calls (`secrets: inherit` or
 *   a map), and no workflow that a job calls takes any (`on.workflow_call.secrets`).
 * - Every action, and every workflow of another repository, is pinned by a full commit SHA.
 * - Every file names Playwright's image, for its jobs to run in (web.yml's `app` has the reasons; which of its jobs do
 *   is the file's to say: web.yml's `platforms` runs on Windows and macOS). The image's tag is the version of
 *   @playwright/test that `npm ci` installs (the image holds the browsers of that version only, so a bump of
 *   @playwright/test without the tag, or of the tag alone, fails here, not as a missing browser), and a sha256 digest
 *   pins it as the actions are pinned (that the digest is the tag's is the bump's to keep).
 * The keys are read with `keyAt`; a key that it does not read (`UNREAD_KEY`) is refused, as is the image in a form
 * that this does not read.
 */
function runDefects(files, playwright) {
  const defects = [];
  const want = `v${playwright}-noble`;
  for (const [path, text] of files) {
    const body = uncommented(text);
    const lines = body.split('\n');
    if (/\$\{\{[^}]*\b(?:secrets|vars)\b/.test(text)) defects.push(`${path}: reads a secret or a variable`);
    if (keyAt('secrets').test(body)) defects.push(`${path}: has a \`secrets:\` key: no workflow of the run gives secrets or takes them`);
    for (const line of lines.filter((l) => UNREAD_KEY.test(l))) defects.push(`${path}: a key in a form that this check does not read: ${line.trim()}`);
    for (const action of usesOf(text)) {
      if (!LOCAL_WORKFLOW.test(action) && !/@[0-9a-f]{40}$/.test(action)) defects.push(`${path}: action must be pinned by full 40-char commit SHA: ${action}`);
    }
    const images = lines.filter((l) => l.includes('mcr.microsoft.com/playwright'));
    if (images.length === 0) defects.push(`${path}: no Playwright image: run its jobs in mcr.microsoft.com/playwright:${want}@sha256:<digest>, as web.yml's \`app\` does`);
    for (const line of images) {
      const image = /^[ \t]+(?:image|container):[ \t]*mcr\.microsoft\.com\/playwright:(\S+)$/.exec(line)?.[1];
      if (image === undefined) {
        defects.push(`${path}: the Playwright image in a form that this check does not read: ${line.trim()}`);
        continue;
      }
      const [tag, digest] = image.split('@');
      if (tag !== want) defects.push(`${path}: the container image is playwright:${tag}, but @playwright/test installs ${want}: change the tag and the digest together`);
      if (!/^sha256:[0-9a-f]{64}$/.test(digest ?? '')) defects.push(`${path}: the container image playwright:${image} has no @sha256 digest: pin it as the actions are pinned`);
    }
  }
  return defects;
}

test('web.yml and the workflows that it calls hold no credentials and pin their actions and their Playwright image', () => {
  const files = workflowRun();
  assert.ok(usesOf(files.get('.github/workflows/web.yml')).length > 0);
  assert.deepEqual(runDefects(files, playwrightVersion()), []);
});

test('the checks of a run of web.yml read every workflow that it calls, and refuse what it must not hold', () => {
  const sha = 'a'.repeat(40);
  const digest = `sha256:${'0'.repeat(64)}`;
  const fake = {
    '.github/workflows/web.yml': [
      'on: pull_request',
      'jobs:',
      '  app:',
      '    container:',
      `      image: mcr.microsoft.com/playwright:v1.2.3-noble@${digest}`,
      '    steps:',
      `      - uses: actions/checkout@${sha} # v7`,
      '      # - uses: actions/not-a-step@v1',
      '  walk:',
      '    uses: ./.github/workflows/called.yml',
      '    secrets: inherit',
      '',
    ].join('\n'),
    '.github/workflows/called.yml': [
      'on: workflow_call',
      'jobs:',
      '  walk:',
      '    container:',
      '      image: mcr.microsoft.com/playwright:v1.2.3-noble',
      '    env:',
      '      CF: ${{ secrets.CLOUDFLARE_API_TOKEN }}',
      '    steps:',
      '      - uses: actions/checkout@v7',
      '      - { name: cache, uses: actions/cache@v5 }',
      '      - uses: ./.github/actions/local-thing',
      '  nested:',
      '    uses: ./.github/workflows/nested.yml',
      '',
    ].join('\n'),
    '.github/workflows/nested.yml': [
      'jobs:',
      '  n:',
      "    container: 'mcr.microsoft.com/playwright:v1.2.3-noble'",
      '    steps:',
      '      - uses:',
      '          actions/setup-node@v7',
      '      - run: echo ${{ vars.CLOUDFLARE_ACCOUNT_ID }}',
      '  m:',
      '    steps: [uses: actions/cache@v4]',
      '',
    ].join('\n'),
  };
  const files = workflowRun((path) => fake[path]);
  assert.deepEqual([...files.keys()], ['.github/workflows/web.yml', '.github/workflows/called.yml', '.github/workflows/nested.yml']);
  assert.deepEqual(runDefects(files, '1.2.3'), [
    '.github/workflows/web.yml: has a `secrets:` key: no workflow of the run gives secrets or takes them',
    '.github/workflows/called.yml: reads a secret or a variable',
    '.github/workflows/called.yml: action must be pinned by full 40-char commit SHA: actions/checkout@v7',
    '.github/workflows/called.yml: action must be pinned by full 40-char commit SHA: actions/cache@v5',
    '.github/workflows/called.yml: action must be pinned by full 40-char commit SHA: ./.github/actions/local-thing',
    '.github/workflows/called.yml: the container image playwright:v1.2.3-noble has no @sha256 digest: pin it as the actions are pinned',
    '.github/workflows/nested.yml: reads a secret or a variable',
    '.github/workflows/nested.yml: action must be pinned by full 40-char commit SHA: actions/setup-node@v7',
    '.github/workflows/nested.yml: action must be pinned by full 40-char commit SHA: actions/cache@v4',
    `.github/workflows/nested.yml: the Playwright image in a form that this check does not read: container: 'mcr.microsoft.com/playwright:v1.2.3-noble'`,
  ]);
  // A bump of @playwright/test without the image, and a workflow without the image.
  const web = new Map([['.github/workflows/web.yml', fake['.github/workflows/web.yml'].replace(/    uses: \.\/[^]*/, '')]]);
  assert.deepEqual(runDefects(web, '1.2.4'), [
    '.github/workflows/web.yml: the container image is playwright:v1.2.3-noble, but @playwright/test installs v1.2.4-noble: change the tag and the digest together',
  ]);
  assert.deepEqual(runDefects(new Map([['.github/workflows/web.yml', 'jobs:\n  a:\n    steps:\n      - run: true\n']]), '1.2.3'), [
    ".github/workflows/web.yml: no Playwright image: run its jobs in mcr.microsoft.com/playwright:v1.2.3-noble@sha256:<digest>, as web.yml's `app` does",
  ]);
});

test('each workflow of a run of web.yml names Playwright\'s image, and none gives or takes secrets, whatever its layout', () => {
  const image = `mcr.microsoft.com/playwright:v1.2.3-noble@sha256:${'0'.repeat(64)}`;
  const walk = "  walk:\n    needs: [changes]\n    if: needs.changes.outputs.walk == 'true'\n    uses: ./.github/workflows/called.yml\n";
  const run = {
    '.github/workflows/web.yml': `on: pull_request\njobs:\n  app:\n    container:\n      image: ${image}\n    steps:\n      - run: npm run e2e\n${walk}`,
    '.github/workflows/called.yml': `on: workflow_call\njobs:\n  walk:\n    container:\n      image: ${image}\n    steps:\n      - run: npx playwright test\n`,
  };
  const defects = (file, from, to) => {
    const edited = { ...run };
    assert.ok(edited[file].includes(from), from);
    edited[file] = edited[file].replace(from, to);
    const files = workflowRun((path) => edited[path]);
    assert.deepEqual([...files.keys()], Object.keys(run), 'the call is followed');
    return runDefects(files, '1.2.3');
  };
  assert.deepEqual(runDefects(workflowRun((path) => run[path]), '1.2.3'), []);
  // One file's image does not cover another's.
  const noImage = (file) => [`.github/workflows/${file}: no Playwright image: run its jobs in mcr.microsoft.com/playwright:v1.2.3-noble@sha256:<digest>, as web.yml's \`app\` does`];
  const container = `    container:\n      image: ${image}\n`;
  assert.deepEqual(defects('.github/workflows/called.yml', container, ''), noImage('called.yml'));
  assert.deepEqual(defects('.github/workflows/called.yml', image, `node:24-bookworm@sha256:${'1'.repeat(64)}`), noImage('called.yml'));
  assert.deepEqual(defects('.github/workflows/web.yml', container, ''), noImage('web.yml'));
  // A `secrets:` key, wherever the job's layout puts it, and in a called workflow's declaration.
  const secrets = (file) => [`.github/workflows/${file}: has a \`secrets:\` key: no workflow of the run gives secrets or takes them`];
  for (const layout of [
    walk.replace('  walk:', '  walk: # the full walk') + '    secrets: inherit\n',
    `  walk: { needs: [changes], if: "needs.changes.outputs.walk == 'true'", uses: ./.github/workflows/called.yml, secrets: inherit }\n`,
    walk.replace(/^    /gm, '      ') + '      secrets: inherit\n',
    walk + '    "secrets": inherit\n',
    walk + "    &s 'secrets' : inherit\n",
    walk + '    secrets:\n      token: a-token\n',
  ]) {
    assert.deepEqual(defects('.github/workflows/web.yml', walk, layout), secrets('web.yml'), layout);
  }
  assert.deepEqual(defects('.github/workflows/called.yml', 'on: workflow_call\n', 'on:\n  workflow_call:\n    secrets:\n      token:\n        required: true\n'), secrets('called.yml'));
  // A key that `keyAt` does not read could be `secrets`.
  assert.deepEqual(defects('.github/workflows/web.yml', walk, `${walk}    ? secrets\n    : inherit\n`), [
    '.github/workflows/web.yml: a key in a form that this check does not read: ? secrets',
  ]);
  assert.deepEqual(defects('.github/workflows/web.yml', walk, `${walk.replace('  walk:\n', '  walk:\n    name: &a-key secrets\n')}    *a-key : inherit\n`), [
    '.github/workflows/web.yml: a key in a form that this check does not read: *a-key : inherit',
  ]);
  for (const key of ['"secr\\x65ts": inherit', '&s "secr\\x65ts": inherit', '!!str "secr\\x65ts": inherit', '"se\\"crets": inherit', '!<tag:yaml.org,2002:str> secrets: inherit', '&s !<tag:yaml.org,2002:str> secrets: inherit']) {
    assert.deepEqual(defects('.github/workflows/web.yml', walk, `${walk}    ${key}\n`), [
      `.github/workflows/web.yml: a key in a form that this check does not read: ${key}`,
    ]);
  }
  assert.deepEqual(defects('.github/workflows/called.yml', '      - run: npx playwright test\n', '      - &u "us\\x65s": actions/cache@v4\n'), [
    '.github/workflows/called.yml: a key in a form that this check does not read: - &u "us\\x65s": actions/cache@v4',
  ]);
  // A double-quoted value with an escape is no key.
  for (const step of [
    '      - shell: pwsh\n        run: |\n          "C:\\Program Files\\Git\\usr\\bin" | Out-File -FilePath $env:GITHUB_PATH -Append\n',
    `      - run: awk -F, '{print $1, "\\t" $2}' /dev/null\n`,
    '      - run: echo\n        env:\n          LIST: ["a\\tb"]\n',
  ]) {
    assert.deepEqual(defects('.github/workflows/called.yml', '      - run: npx playwright test\n', `      - run: npx playwright test\n${step}`), [], step);
  }
});

test('`changes` runs `deploy-tools` on a change of any file that the checks of the workflows read', () => {
  const workflow = readRepoFile('.github/workflows/web.yml');
  const pattern = /^ +deploy_tools_inputs='([^']+)'$/m.exec(workflow)?.[1];
  assert.ok(pattern, 'deploy_tools_inputs');
  assert.match(workflow, /^ +if grep -Eq "\$deploy_tools_inputs" <<< "\$files"; then\n +deploy_tools=true\n/m);
  // The filter runs grep -E on the pull request's file list: so does this test, one file at a time.
  const read = [...workflowRun().keys(), LOCKFILE, 'web/tools/test_web_deploy_tools.js'];
  const missed = read.filter((path) => spawnSync('grep', ['-Eq', '--', pattern], { input: `${path}\n` }).status !== 0);
  assert.deepEqual(missed, [], `add them to deploy_tools_inputs in web.yml: ${pattern}`);
});

test('`web result` waits for the job of these tests, which runs them', () => {
  const workflow = readRepoFile('.github/workflows/web.yml');
  const job = (name) => workflow.match(new RegExp(`^  ${name}:\\n(?:(?:    .*| *)\\n)*`, 'm'))?.[0] ?? '';
  assert.match(job('result'), /^    needs: \[[^\]]*\bdeploy-tools\b/m);
  const tools = job('deploy-tools');
  assert.match(tools, /^    if: needs\.changes\.outputs\.deploy_tools == 'true'$/m);
  for (const command of ['node --test web/tools/test_web_deploy_build.js', 'node --test web/tools/test_web_deploy_tools.js', 'cf deploy "$RUNNER_TEMP/tiny-site" --dry-run', `grep -F '"workersDev":false'`, 'cf previews deploy "$RUNNER_TEMP/tiny-site" --preview-name check --dry-run']) {
    assert.ok(tools.includes(command), command);
  }
});
