'use strict';
// Unit tests for LOSAT Web Cloudflare Workers Static Assets deployment tooling:
//   - web/deploy/cloudflare.config.ts
//   - web/tools/check_web_dist.mjs
//   - web/tools/check_deploy_headers.mjs
//   - .github/workflows/web-deploy.yml static safety invariants
//
// Run with: node --test web/tools/test_web_deploy_tools.js

const assert = require('node:assert/strict');
const { execFile, spawnSync } = require('node:child_process');
const { createHash, randomBytes } = require('node:crypto');
const { mkdtempSync, mkdirSync, readdirSync, readFileSync, rmSync, writeFileSync } = require('node:fs');
const { createServer } = require('node:http');
const { tmpdir } = require('node:os');
const { join, resolve } = require('node:path');
const test = require('node:test');
const { promisify } = require('node:util');
const { gzipSync } = require('node:zlib');

const execFileAsync = promisify(execFile);

const REPO_ROOT = resolve(__dirname, '..', '..');
const SOURCE_HEADERS = join(REPO_ROOT, 'web', 'app', 'public', '_headers');
const WORKFLOW_PATH = join(REPO_ROOT, '.github', 'workflows', 'web-deploy.yml');
const DEPLOY_CHECK_SCRIPT = join(__dirname, 'check_deploy_headers.mjs');
const SOURCE_ROBOTS = join(REPO_ROOT, 'web', 'app', 'public', 'robots.txt');
const WASM_HEADER = Buffer.from([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]);
const BUNDLE = 'assets/index-B2QqZQDy.js';

const headersToolPromise = import('../app/build/headers.ts');
const distToolPromise = import('./check_web_dist.mjs');
const deployToolPromise = import('./check_deploy_headers.mjs');
const reactorsToolPromise = import('../app/build/reactors.ts');
const analyticsToolPromise = import('../app/build/analytics.ts');

/** The build's reactorFile (app/build/reactors.ts), set before the tests. */
let buildReactorFile;
/** The engine files of the test dist and the mock site, by kind (engineFixture), set before the tests. */
const ENGINES = {};
/** Their names in engine/. */
let SERIAL_GZ;
let THREADS_GZ;

test.before(async () => {
  buildReactorFile = (await reactorsToolPromise).reactorFile;
  ENGINES.serial = engineFixture('serial', Buffer.concat([WASM_HEADER, Buffer.from('the serial module')]));
  ENGINES.threads = engineFixture('threads', Buffer.concat([WASM_HEADER, Buffer.from('the threaded module')]));
  SERIAL_GZ = ENGINES.serial.name;
  THREADS_GZ = ENGINES.threads.name;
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

/** Writes the JS bundle of the test dist: it names the two engine files, after `prefix`. */
function writeBundle(distDir, serialName, threadsName, prefix = '') {
  writeFileSync(
    join(distDir, BUNDLE),
    `${prefix}export const ENGINE_ASSETS = { serial: { url: "/engine/${serialName}" }, threads: { url: "/engine/${threadsName}" } };\n`,
  );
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
  mkdirSync(join(distDir, 'assets'), { recursive: true });
  mkdirSync(join(distDir, 'engine'), { recursive: true });

  const headersBytes = readFileSync(SOURCE_HEADERS);
  for (const rel of requiredFiles) {
    if (rel === '_headers') {
      writeFileSync(join(distDir, rel), headersBytes);
    } else if (rel === 'robots.txt') {
      writeFileSync(join(distDir, rel), readFileSync(SOURCE_ROBOTS));
    } else if (rel === 'index.html') {
      writeFileSync(
        join(distDir, rel),
        '<!doctype html><html><body><div id="app"></div><script type="module" src="/assets/index-B2QqZQDy.js"></script></body></html>\n',
      );
    } else {
      writeFileSync(join(distDir, rel), `placeholder:${rel}\n`);
    }
  }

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
    const withPlain = check(distDir);
    assert.equal(withPlain.ok, false);
    assert.deepEqual(withPlain.errors, [
      `dist/engine/${plain} is not an engine file of this build (losat-web-<serial|threads>-<16 hex>.wasm.gzip)`,
    ]);
    rmSync(join(distDir, 'engine', plain));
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
    assert.ok(result.errors.some((e) => e.includes('build-machine path leaked into assets/index-B2QqZQDy.js')));
    assert.ok(result.errors.includes(`build-machine path leaked into engine/${threads.name}: ${leakedPath}`));
  });
});

test('checkWebDist allows RefSeq URL paths while rejecting leaked host paths', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const refseqSentence = 'NCBI places no restrictions on the use of RefSeq (ncbi.nlm.nih.gov/home/about/policies).';
    writeFileSync(
      join(distDir, 'assets', 'index-B2QqZQDy.js'),
      `export const note = ${JSON.stringify(refseqSentence)}; export const ENGINE_ASSETS = { serial: "/engine/${SERIAL_GZ}", threads: "/engine/${THREADS_GZ}" };\n`,
    );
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
        join(distDir, 'assets', 'index-B2QqZQDy.js'),
        `export const leaked = ${JSON.stringify(leakedPath)}; export const ENGINE_ASSETS = { serial: "/engine/${SERIAL_GZ}", threads: "/engine/${THREADS_GZ}" };\n`,
      );
      const leaked = checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
      assert.equal(leaked.ok, false, `expected leak detection for ${leakedPath}`);
      assert.ok(
        leaked.errors.some((e) => e.includes('host path pattern leaked into assets/index-B2QqZQDy.js')),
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

test('checkWebDist wants /assets/* and /engine/* kept for good, and no file whose name has no digest', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  const immutable = '  Cache-Control: public, max-age=31536000, immutable';
  const source = readFileSync(SOURCE_HEADERS, 'utf8');

  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    mkdirSync(join(distDir, 'fonts', 'inter'), { recursive: true });
    writeFileSync(join(distDir, 'fonts', 'inter', 'inter-latin-400-normal.woff2'), 'wOF2');
    const ok = checkWebDist(distDir, { headersPath: SOURCE_HEADERS });
    assert.equal(ok.ok, true, ok.errors.join('\n'));

    // Without the /assets/* rule a return visit asks again for every bundle.
    const withoutAssets = source.replace(/^\/assets\/\*\n {2}Cache-Control: [^\n]*\n/m, '');
    assert.notEqual(withoutAssets, source);
    writeFileSync(join(distDir, '_headers'), withoutAssets);
    const missing = checkWebDist(distDir);
    assert.equal(missing.ok, false);
    assert.ok(missing.errors.some((e) => e.includes('immutable Cache-Control rule on /assets/*')));

    // Without no-transform Cloudflare may put a script into the page.
    const withoutPageRule = source.replace(/^\/\n {2}Cache-Control: [^\n]*\n/m, '');
    for (const headers of [source.replace(', no-transform', ''), withoutPageRule]) {
      assert.notEqual(headers, source);
      writeFileSync(join(distDir, '_headers'), headers);
      assert.deepEqual(checkWebDist(distDir).errors, ['dist/_headers must give / a Cache-Control with no-transform: Cloudflare may otherwise put a script into the page']);
    }

    // A file of public/ keeps its name when it changes: a browser that was told it is immutable
    // would keep the old one.
    writeFileSync(join(distDir, '_headers'), `${source}/fonts/*\n${immutable}\n`);
    const fonts = checkWebDist(distDir);
    assert.equal(fonts.ok, false);
    assert.deepEqual(
      fonts.errors.filter((e) => e.includes('carries no digest')),
      ['dist/_headers marks fonts/inter/inter-latin-400-normal.woff2 immutable, but its name carries no digest of its content'],
    );

    // So does a file that public/assets/ would put among Vite's.
    writeFileSync(join(distDir, '_headers'), source);
    writeFileSync(join(distDir, 'assets', 'logo.png'), 'png');
    const unhashed = checkWebDist(distDir);
    assert.equal(unhashed.ok, false);
    assert.ok(unhashed.errors.some((e) => e.includes('marks assets/logo.png immutable')));
    rmSync(join(distDir, 'assets', 'logo.png'));

    // A digest comes before one extension (Vite's) or before `.wasm.gzip` (the engine files'): eight
    // letters before two other extensions are a word, not a digest.
    writeFileSync(join(distDir, 'assets', 'notes-handbook.tar.gz'), 'gz');
    const twoExtensions = checkWebDist(distDir);
    assert.equal(twoExtensions.ok, false);
    assert.ok(twoExtensions.errors.some((e) => e.includes('marks assets/notes-handbook.tar.gz immutable')));
    rmSync(join(distDir, 'assets', 'notes-handbook.tar.gz'));

    writeFileSync(join(distDir, '_headers'), withoutPageRule.replace(/^\/\*\n/m, `/*\n${immutable}\n`));
    const everything = checkWebDist(distDir);
    assert.equal(everything.ok, false);
    assert.ok(everything.errors.includes('dist/_headers must not mark / immutable'));
    assert.ok(everything.errors.some((e) => e.includes('marks index.html immutable')));
    assert.ok(!everything.errors.some((e) => e.includes('marks engine/') || e.includes('marks assets/index-')));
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
        'dist/_headers marks assets/logo-portrait.png immutable, but its name carries no digest of its content',
        'dist/_headers marks fonts/inter/inter-variable.woff2 immutable, but its name carries no digest of its content',
      ],
    );
    // What Vite wrote next to them is not public/'s, and its name carries its digest.
    assert.ok(!result.errors.some((e) => e.includes('marks assets/index-')));
  });
});

test('checkWebDist takes one measurement ID of Google Analytics in index.html, as the build writes it, or none', async () => {
  const { checkWebDist, REQUIRED_DIST_FILES } = await distToolPromise;
  const { analyticsTag } = await analyticsToolPromise;
  withTempDir((dir) => {
    const distDir = makeValidDist(dir, REQUIRED_DIST_FILES);
    const index = '<!doctype html><html><head></head><body></body></html>';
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
      writeFileSync(join(distDir, 'index.html'), index.replace('</head>', `${tags}</head>`));
      assert.deepEqual(checkWebDist(distDir, { headersPath: SOURCE_HEADERS }).errors, expected, tags);
    }
  });
});

test('preview JSON parsing and production URL resolution handle domain, workers.dev, and empty stdout', async () => {
  const { extractCfPreviewUrl, parseCfPreviewJson, resolveProductionUrl, resolveTargetUrlFromCli } = await deployToolPromise;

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

  assert.equal(resolveProductionUrl({ domains: 'losat.app' }), 'https://losat.app');
  assert.equal(resolveProductionUrl({ domains: ' https://losat.app/ , www.losat.app ' }), 'https://losat.app');
  assert.equal(
    resolveProductionUrl({ domains: '', workersDevUrl: 'https://losat-web.example.workers.dev/' }),
    'https://losat-web.example.workers.dev',
  );
  assert.throws(() => resolveProductionUrl({ domains: '', workersDevUrl: '' }), /cannot determine production URL/);

  withTempDir((dir) => {
    const emptyJson = join(dir, 'empty.json');
    writeFileSync(emptyJson, '');
    assert.throws(
      () => resolveTargetUrlFromCli({ cfJson: emptyJson, target: 'preview' }),
      /cf JSON output is empty/,
    );
    assert.throws(
      () => resolveTargetUrlFromCli({ cfJson: emptyJson, target: 'production' }),
      /--cf-json is only supported for preview/,
    );

    const cliEmpty = spawnSync(process.execPath, [DEPLOY_CHECK_SCRIPT, '--cf-json', emptyJson], {
      encoding: 'utf8',
    });
    assert.equal(cliEmpty.status, 1);
    assert.match(cliEmpty.stderr, /cf JSON output is empty/);
    assert.doesNotMatch(cliEmpty.stderr, /SyntaxError/);

    const cliProdCfJson = spawnSync(
      process.execPath,
      [DEPLOY_CHECK_SCRIPT, '--cf-json', emptyJson, '--target', 'production', '--domains', 'losat.app'],
      { encoding: 'utf8' },
    );
    assert.equal(cliProdCfJson.status, 1);
    assert.match(cliProdCfJson.stderr, /--cf-json is only supported for preview/);
  });
});

async function withMockSite(options, fn) {
  const { parseHeadersFile, pathHeaders } = await headersToolPromise;
  const rules = parseHeadersFile(readFileSync(SOURCE_HEADERS, 'utf8'));
  const routes = new Map([
    [
      '/',
      {
        body: '<!doctype html><html><body><div id="app"></div><script type="module" src="/assets/index-B2QqZQDy.js"></script></body></html>',
        contentType: 'text/html; charset=utf-8',
        etag: '"root-v1"',
      },
    ],
    [
      '/assets/index-B2QqZQDy.js',
      {
        body: `export const assets = ["/engine/${SERIAL_GZ}", "/engine/${THREADS_GZ}"];`,
        contentType: 'application/javascript; charset=utf-8',
        etag: '"js-v1"',
      },
    ],
    // As the site serves an engine file: as it is, typed application/gzip by `_headers`, without Content-Encoding.
    [
      `/engine/${SERIAL_GZ}`,
      { body: options.serialBody ?? ENGINES.serial.file, contentType: options.engineType ?? 'application/gzip', etag: '"serial-v1"' },
    ],
    [
      `/engine/${THREADS_GZ}`,
      { body: ENGINES.threads.file, contentType: options.engineType ?? 'application/gzip', etag: '"threads-v1"' },
    ],
    ['/manifest.webmanifest', { body: '{}', contentType: 'application/manifest+json', etag: '"mf-v1"' }],
    ['/favicon.svg', { body: '<svg/>', contentType: 'image/svg+xml', etag: '"fav-v1"' }],
    ['/robots.txt', { body: readFileSync(SOURCE_ROBOTS), contentType: 'text/plain', etag: '"robots-v1"' }],
    ['/sitemap.xml', { body: '<urlset/>', contentType: 'application/xml', etag: '"map-v1"' }],
    ['/llms.txt', { body: '# LOSAT', contentType: 'text/plain; charset=utf-8', etag: '"llms-v1"' }],
    ['/card.png', { body: 'png', contentType: 'image/png', etag: '"card-v1"' }],
    ['/LICENSE.txt', { body: 'MIT', contentType: 'text/plain', etag: '"lic-v1"' }],
    ['/THIRD_PARTY_NOTICES.txt', { body: 'notices', contentType: 'text/plain', etag: '"not-v1"' }],
    ['/THIRD_PARTY_LICENSES.txt', { body: 'licenses', contentType: 'text/plain', etag: '"tpl-v1"' }],
    ['/THIRD_PARTY_LICENSES_NPM.txt', { body: 'npm', contentType: 'text/plain', etag: '"npm-v1"' }],
  ]);
  // As a host serves for a few seconds after a deploy: the previous version, whose root loads another bundle and
  // which has none of the new engine files, for the first `options.olderRoots` requests of `/` (Infinity: always).
  // `options.olderHeaders` has the headers (`headers`) that the first `requests` requests of `/` get, those of the version
  // before a deploy that changes only `_headers`.
  // `options.conditionalStatuses` has by path the statuses that the next conditional requests (with `If-None-Match`) of
  // the file get, in order, before it is served as usual (a host that has not yet got a new file at every edge);
  // `options.plainStatuses` the same for the requests without `If-None-Match`.
  // `options.changed` has by path the body that is served instead (null: none, so 404), and `options.olderFiles` by path
  // how many of the first requests get Cloudflare's text of robots.txt alone, as from the version before.
  const olderRequests = { ...options.olderFiles };
  const site = { rootRequests: 0, requests: [], conditionalRequests: {}, plainRequests: {} };
  const olderRoot = {
    body: '<!doctype html><html><body><div id="app"></div><script type="module" src="/assets/index-0ldBu1ld.js"></script></body></html>',
    contentType: 'text/html; charset=utf-8',
    etag: '"root-v0"',
  };

  const server = createServer((req, res) => {
    const reqPath = new URL(req.url ?? '/', 'http://127.0.0.1').pathname;
    site.requests.push(reqPath);
    const older = site.rootRequests < (options.olderRoots ?? 0);
    if (reqPath === '/' && req.headers['if-none-match'] === undefined) site.rootRequests += 1;
    let entry = routes.get(reqPath);
    if (older && reqPath === '/') entry = olderRoot;
    else if (older && reqPath.startsWith('/engine/')) entry = undefined;
    const changed = options.changed?.[reqPath];
    if (changed !== undefined) entry = changed === null ? undefined : { ...entry, body: changed };
    if (olderRequests[reqPath] > 0) {
      olderRequests[reqPath] -= 1;
      entry = { ...entry, body: '# Cloudflare alone\n' };
    }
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
    if (!entry) {
      res.writeHead(options.missingStatus ?? 404, { 'Content-Type': 'text/plain' });
      res.end('Not found');
      return;
    }
    // A host that drops the connection on an engine file before it answers.
    if (options.resetEngine && reqPath.startsWith('/engine/')) {
      req.socket.destroy();
      return;
    }

    const headers = { ...pathHeaders(reqPath, rules), 'Content-Type': entry.contentType, ETag: entry.etag };
    if (reqPath === '/' && site.rootRequests <= (options.olderHeaders?.requests ?? 0)) Object.assign(headers, options.olderHeaders.headers);
    if (options.sendNoindex) headers['X-Robots-Tag'] = 'noindex';
    if (options.dropEngineImmutable && reqPath.startsWith('/engine/')) delete headers['Cache-Control'];
    if (options.dropEngineEtag && reqPath.startsWith('/engine/')) delete headers.ETag;
    // A host that marks the file compressed for the transfer (as it would a `.wasm` that it compressed itself).
    if (options.engineContentEncoding && reqPath.startsWith('/engine/')) headers['Content-Encoding'] = options.engineContentEncoding;
    if (options.dropAssetsImmutable && reqPath.startsWith('/assets/')) delete headers['Cache-Control'];

    if (req.headers['if-none-match'] === entry.etag) {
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

test('checkDeployedSite wants the text of robots.txt, whatever Cloudflare puts around it', async () => {
  const { checkDeployedSite } = await deployToolPromise;
  const check = (url) => checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 1, retryDelayMs: 1 });
  const cloudflares = '# As a condition of accessing this website, you agree\n';
  await withMockSite({ changed: { '/robots.txt': `${cloudflares}\n${readFileSync(SOURCE_ROBOTS, 'utf8')}` } }, async (url) => {
    assert.deepEqual((await check(url)).errors, []);
  });
  await withMockSite({ changed: { '/robots.txt': cloudflares } }, async (url) => {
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
  await withMockSite({ serialBody: engineFixture('serial', otherModule).file }, async (url) => {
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

    // A site that never serves the new build: no header check runs, and the message names the expected script.
    await withMockSite({ olderRoots: Infinity }, async (url, site) => {
      const result = await check(url, 3);
      assert.equal(result.ok, false);
      assert.equal(result.errors.length, 1, result.errors.join('\n'));
      assert.match(
        result.errors[0],
        /^the live site does not serve the build of .*index\.html after 3 attempts over \d+ s: GET \/ loads \/assets\/index-0ldBu1ld\.js, not \/assets\/index-B2QqZQDy\.js$/,
      );
      assert.deepEqual(result.checkedPaths, []);
      assert.deepEqual(site.requests, ['/', '/', '/']);
    });

    // A deploy that changes only `_headers`: the page of before loads the same scripts, with other headers.
    const headersOfBefore = { 'Cache-Control': 'public, max-age=0, must-revalidate' };
    await withMockSite({ olderHeaders: { requests: 3, headers: headersOfBefore } }, async (url, site) => {
      const result = await check(url, 5);
      assert.equal(result.ok, true, result.errors.join('\n'));
      assert.equal(site.rootRequests, 4);
    });
    // When they stay, the check ends after its attempts and names the header.
    await withMockSite({ olderHeaders: { requests: Infinity, headers: headersOfBefore } }, async (url, site) => {
      const result = await check(url, 3);
      assert.deepEqual(result.errors, ['/: header Cache-Control expected "public, max-age=0, must-revalidate, no-transform", got "public, max-age=0, must-revalidate"']);
      assert.equal(site.rootRequests, 3);
    });

    // Without --dist the first page that answers 200 is checked, as before: here the previous version, whose
    // bundle the site no longer has.
    await withMockSite({ olderRoots: Infinity }, async (url) => {
      const result = await checkDeployedSite(url, { headersPath: SOURCE_HEADERS, retries: 1, retryDelayMs: 1 });
      assert.ok(result.errors.includes('/assets/index-0ldBu1ld.js: expected HTTP 200, got 404'), result.errors.join('\n'));
    });

    // A dist whose index.html loads no module script cannot name the build to wait for.
    writeFileSync(join(distDir, 'index.html'), '<!doctype html><html><body><div id="app"></div></body></html>\n');
    await withMockSite({}, async (url, site) => {
      const result = await check(url, 3);
      assert.deepEqual(result.errors, [`${join(distDir, 'index.html')}: no module <script src="..."> names the build to check`]);
      assert.deepEqual(site.requests, []);
    });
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
  const bodies = new Map([
    ['/', `<!doctype html><html><body><div id="app"></div><script type="module" src="/${BUNDLE}"></script></body></html>`],
    [`/${BUNDLE}`, `export const assets = ["${enginePath}", "/engine/${THREADS_GZ}"];`],
  ]);
  // A host that answers `/` (with a wrong header) and the bundle, then resets the connection on an engine file.
  const requests = [];
  const fetchImpl = async (url, init) => {
    const path = new URL(url).pathname;
    requests.push(path);
    if (path === enginePath) {
      throw new TypeError('fetch failed', { cause: Object.assign(new Error('read ECONNRESET'), { code: 'ECONNRESET' }) });
    }
    const headers = { ...pathHeaders(path, rules), ETag: `"${path}"` };
    if (path === '/') headers['Referrer-Policy'] = 'origin';
    if (init.headers?.['If-None-Match'] === headers.ETag) return new Response(null, { status: 304, headers });
    return new Response(bodies.get(path), { status: 200, headers });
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
  assert.deepEqual(result.checkedPaths, ['/', `/${BUNDLE}`, enginePath]);
  assert.deepEqual(requests, ['/', '/', `/${BUNDLE}`, `/${BUNDLE}`, enginePath]);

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
  const mock = { sendNoindex: false, dropCoepOn304: true, dropEngineImmutable: true, dropAssetsImmutable: true, missingStatus: 200 };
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
    for (const path of ['/assets/index-B2QqZQDy.js', `/engine/${SERIAL_GZ}`, `/engine/${THREADS_GZ}`]) {
      assert.ok(result.errors.includes(`${path}: missing header Cache-Control`), `${path}: ${result.errors.join('\n')}`);
    }
    assert.ok(result.errors.some((e) => e.includes('expected HTTP 404')));
  });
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
  // The bundle, an engine file and a public file, each asked for without If-None-Match.
  for (const path of ['/assets/index-B2QqZQDy.js', `/engine/${SERIAL_GZ}`, '/favicon.svg']) {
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

test('checkDeployedSite CLI passes in production --url mode without --cf-json', async () => {
  await withMockSite({ sendNoindex: false }, async (url) => {
    const dir = mkdtempSync(join(tmpdir(), 'losat-web-deploy-cli-'));
    try {
      const urlFile = join(dir, 'deploy-url.txt');
      await execFileAsync(
        process.execPath,
        [
          DEPLOY_CHECK_SCRIPT,
          '--url',
          url,
          '--headers',
          SOURCE_HEADERS,
          '--retries',
          '1',
          '--write-url-file',
          urlFile,
        ],
        { encoding: 'utf8' },
      );
      assert.equal(readFileSync(urlFile, 'utf8').trim(), url);
    } finally {
      rmSync(dir, { recursive: true, force: true });
    }
  });
});

test('web-deploy.yml follows workflow security and pinning invariants', () => {
  const workflow = readFileSync(WORKFLOW_PATH, 'utf8');
  assert.doesNotMatch(workflow, /^\s*ref:\s*\$\{\{\s*inputs\./m, 'must never check out an input ref');
  assert.match(workflow, /^permissions:\s*\n\s+contents:\s*read\b/m, 'top-level permissions must be contents: read');
  for (const match of workflow.matchAll(/^\s*-?\s*uses:\s*([^\s#]+)/gm)) {
    const ref = match[1];
    if (ref.startsWith('./')) continue;
    assert.match(ref, /@[0-9a-f]{40}$/, `action must be pinned by full 40-char commit SHA: ${ref}`);
  }
  assert.doesNotMatch(workflow, /\brun:[^\n]*\$\{\{\s*inputs\./, 'inputs must pass via env:, not inline in run:');
  assert.doesNotMatch(
    workflow,
    /deploy\s+\.\.\/app\/dist\s*>/,
    'production cf deploy writes no JSON to stdout and must not be redirected to a JSON file',
  );
  assert.match(workflow, /--url\s+"\$PROD_URL"/, 'production post-deploy check must pass --url directly');
});

// To stop the counting, the ID (or the line) goes out of the workflow: this test passes then too.
test('web-deploy.yml never gives a measurement ID of Google Analytics to a preview, and the dry run gets what production gets', async () => {
  const lines = readFileSync(WORKFLOW_PATH, 'utf8').split('\n').filter((line) => /LOSAT_WEB_GA_MEASUREMENT_ID|G-[A-Z0-9]{4}/.test(line));
  assert.ok(lines.length <= 1, lines.join('\n'));
  if (lines.length === 0) return;
  const [, expression] = /^ {10}LOSAT_WEB_GA_MEASUREMENT_ID: \$\{\{ (.+) \}\}$/.exec(lines[0]);
  // The expression gives the same in JavaScript as in GitHub Actions.
  const given = (target, repository = 'satoshikawato/LOSAT') => new Function('inputs', 'github', `return ${expression};`)({ target }, { repository });
  const { losatAnalytics } = await analyticsToolPromise;
  assert.equal(given('preview'), '');
  assert.equal(given('production', 'somebody/LOSAT'), '', 'the site of a fork');
  assert.equal(given('dry-run'), given('production'));
  assert.doesNotThrow(() => losatAnalytics(given('production')));
});
