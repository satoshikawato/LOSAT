#!/usr/bin/env node
// Post-deploy HTTP header and 304 revalidation checks for LOSAT Web on Cloudflare Workers Static Assets.
//
// Reads `web/app/public/_headers` as the single source of truth for expected response headers and checks:
//   1. `GET /` returns 200 with every `/*` security/isolation header and `<div id="app">`.
//   2. Optional `--expect-noindex` confirms `X-Robots-Tag` contains `noindex` (preview URLs).
//   3. The main `/assets/*.js` bundle returns 200 with every header `_headers` gives it (immutable
//      `Cache-Control` included), and conditional `If-None-Match` requests on `/`, that bundle, and
//      both `/engine/*.wasm.gz` files return `304 Not Modified` while still carrying COOP, COEP,
//      CORP, and CSP (WebKit/Safari blocks restarting the Engine worker when a 304 omits COEP/CORP).
//   4. Both engine files `/engine/losat-web-{serial,threads}-*.wasm.gz` (each a module compressed
//      with gzip, app/build/reactors.ts) return 200, asked for as a browser asks (it accepts gzip),
//      with the Content-Type `_headers` gives them (or the host's own type for `.gz`,
//      application/gzip), no `Content-Encoding` (a browser would decompress the file before the
//      engine loader, which decompresses it itself, and the engine would not load), and every
//      header `_headers` gives them (immutable `Cache-Control` included); the body decompresses as
//      gzip to a module whose SHA-256 starts with the 16 hex digits of the file's name and, with
//      `--dist`, equals that of the module in the dist file of that name.
//   5. Required public metadata and license files return 200, and an unknown path returns 404.

import { createHash } from 'node:crypto';
import { existsSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { gunzipSync } from 'node:zlib';
import { parseHeadersFile, pathHeaders } from '../app/build/headers.ts';

const REVALIDATION_REQUIRED_HEADERS = [
  'Cross-Origin-Opener-Policy',
  'Cross-Origin-Embedder-Policy',
  'Cross-Origin-Resource-Policy',
  'Content-Security-Policy',
];

const PUBLIC_FILES_TO_CHECK = [
  '/manifest.webmanifest',
  '/favicon.svg',
  '/LICENSE.txt',
  '/THIRD_PARTY_NOTICES.txt',
  '/THIRD_PARTY_LICENSES.txt',
  '/THIRD_PARTY_LICENSES_NPM.txt',
];

const ENGINE_FILENAME_RE = /engine\/losat-web-(?:serial|threads)-[0-9a-f]{16}\.wasm\.gz/g;
const ENGINE_PATH_RE = /^\/engine\/losat-web-(?:serial|threads)-([0-9a-f]{16})\.wasm\.gz$/;
/** The type a host gives a `.gz` file that `_headers` gives none (Cloudflare's, and that of the dev and preview servers). */
const ENGINE_DEFAULT_TYPE = 'application/gzip';
/** What a browser sends: it would take a response compressed with any of these. */
const BROWSER_ACCEPT_ENCODING = 'gzip, deflate, br, zstd';
const SCRIPT_SRC_RE = /<script\b[^>]*\bsrc=["']([^"']+\.js)["']/gi;

function firstHttpsUrl(value) {
  if (typeof value === 'string') {
    const trimmed = value.trim();
    return /^https?:\/\/\S+$/.test(trimmed) ? trimmed : undefined;
  }
  if (Array.isArray(value)) {
    for (const item of value) {
      const found = firstHttpsUrl(item);
      if (found) return found;
    }
    return undefined;
  }
  if (value && typeof value === 'object') {
    for (const item of Object.values(value)) {
      const found = firstHttpsUrl(item);
      if (found) return found;
    }
  }
  return undefined;
}

/**
 * Extracts the deployed preview base URL from parsed `cf previews deploy` JSON stdout.
 */
export function extractCfPreviewUrl(payload) {
  const root = payload && typeof payload === 'object' ? payload : {};
  const candidates = [
    root.preview_urls,
    root.deployment_urls,
    root.result?.preview_urls,
    root.result?.deployment_urls,
    root.url,
    root.urls,
    root,
  ];

  for (const candidate of candidates) {
    const found = firstHttpsUrl(candidate);
    if (found) return found.replace(/\/+$/, '');
  }
  throw new Error('could not extract preview URL from cf previews deploy JSON output');
}

/**
 * Parses `cf previews deploy` stdout JSON and extracts the preview base URL.
 * Reports a clear error if stdout was empty (for example, `cf deploy` writes no JSON to stdout).
 */
export function parseCfPreviewJson(rawText) {
  const trimmed = String(rawText ?? '').trim();
  if (trimmed.length === 0) {
    throw new Error(
      'cf JSON output is empty: cf did not write JSON to stdout (`--cf-json` is only for `cf previews deploy`; pass `--url` for production `cf deploy`)',
    );
  }
  let parsed;
  try {
    parsed = JSON.parse(trimmed);
  } catch (error) {
    throw new Error(`cf JSON output is not valid JSON: ${error instanceof Error ? error.message : String(error)}`);
  }
  return extractCfPreviewUrl(parsed);
}

/**
 * Resolves the production base URL without reading `cf deploy` stdout (which emits no JSON).
 * Uses `https://<first domain>` when `domains` is set; otherwise uses `workersDevUrl`.
 */
export function resolveProductionUrl(options = {}) {
  const domains = String(options.domains ?? '')
    .split(',')
    .map((d) => d.trim())
    .filter((d) => d.length > 0);
  if (domains.length > 0) {
    const first = domains[0].replace(/^https?:\/\//, '').replace(/\/+$/, '');
    return `https://${first}`;
  }
  const workersDevUrl = String(options.workersDevUrl ?? '').trim().replace(/\/+$/, '');
  if (workersDevUrl.length > 0) {
    if (!/^https?:\/\/\S+$/.test(workersDevUrl)) {
      throw new Error(`invalid workers.dev URL: ${JSON.stringify(workersDevUrl)}`);
    }
    return workersDevUrl;
  }
  throw new Error(
    'cannot determine production URL: pass --url, or set LOSAT_WEB_DOMAINS or LOSAT_WEB_WORKERS_DEV_URL',
  );
}

function assertHeadersMatch(sitePath, actualHeaders, expectedMap, errors, label = sitePath) {
  for (const [name, expectedValue] of Object.entries(expectedMap)) {
    const actual = actualHeaders.get(name);
    if (actual === null) {
      errors.push(`${label}: missing header ${name}`);
    } else if (actual.trim() !== expectedValue.trim()) {
      errors.push(`${label}: header ${name} expected ${JSON.stringify(expectedValue)}, got ${JSON.stringify(actual)}`);
    }
  }
}

function discoverDistEnginePaths(distDir) {
  if (!distDir) return [];
  const engineDir = join(distDir, 'engine');
  if (!existsSync(engineDir)) return [];
  return readdirSync(engineDir)
    .filter((name) => ENGINE_PATH_RE.test(`/engine/${name}`))
    .sort()
    .map((name) => `/engine/${name}`);
}

/** The SHA-256 of the module that gzip data `bytes` holds, or why it holds none. */
function moduleDigest(bytes) {
  try {
    return { digest: createHash('sha256').update(gunzipSync(bytes)).digest('hex') };
  } catch (error) {
    return { why: error instanceof Error ? error.message : String(error) };
  }
}

function discoverScriptPathsFromHtml(html) {
  const paths = [];
  const seen = new Set();
  for (const match of html.matchAll(SCRIPT_SRC_RE)) {
    const src = match[1];
    if (!src || src.startsWith('http://') || src.startsWith('https://')) continue;
    const normalized = src.startsWith('/') ? src : `/${src}`;
    if (!seen.has(normalized)) {
      seen.add(normalized);
      paths.push(normalized);
    }
  }
  return paths;
}

async function fetchWithTimeout(fetchImpl, url, init, timeoutMs) {
  const controller = new AbortController();
  const timer = setTimeout(() => controller.abort(), timeoutMs);
  try {
    return await fetchImpl(url, { ...init, redirect: 'manual', signal: controller.signal });
  } finally {
    clearTimeout(timer);
  }
}

async function waitForRoot(fetchImpl, baseUrl, retries, retryDelayMs, timeoutMs) {
  let lastError;
  for (let attempt = 1; attempt <= retries; attempt += 1) {
    try {
      const response = await fetchWithTimeout(fetchImpl, `${baseUrl}/`, { method: 'GET' }, timeoutMs);
      if (response.status === 200) return response;
      lastError = new Error(`GET / returned HTTP ${response.status}`);
    } catch (error) {
      lastError = error;
    }
    if (attempt < retries) {
      await new Promise((done) => setTimeout(done, retryDelayMs * attempt));
    }
  }
  throw lastError ?? new Error(`GET ${baseUrl}/ failed after ${retries} attempts`);
}

async function checkRevalidation304(fetchImpl, baseUrl, sitePath, etag, expectedHeaders, errors, timeoutMs) {
  if (!etag) {
    errors.push(`${sitePath}: missing ETag header on 200 response (cannot test 304 revalidation)`);
    return;
  }
  const response = await fetchWithTimeout(
    fetchImpl,
    `${baseUrl}${sitePath}`,
    { method: 'GET', headers: { 'If-None-Match': etag } },
    timeoutMs,
  );
  if (response.status !== 304) {
    errors.push(`${sitePath} (If-None-Match): expected HTTP 304, got ${response.status}`);
    return;
  }
  const subset = {};
  for (const name of REVALIDATION_REQUIRED_HEADERS) {
    if (expectedHeaders[name] !== undefined) subset[name] = expectedHeaders[name];
  }
  assertHeadersMatch(sitePath, response.headers, subset, errors, `${sitePath} (304)`);
}

/**
 * Checks a live deployed LOSAT Web URL against `web/app/public/_headers`.
 * Returns `{ ok, url, errors, checkedPaths }`.
 */
export async function checkDeployedSite(baseUrl, options = {}) {
  const normalizedBase = baseUrl.replace(/\/+$/, '');
  const fetchImpl = options.fetchImpl ?? globalThis.fetch;
  const retries = options.retries ?? 6;
  const retryDelayMs = options.retryDelayMs ?? 2000;
  const timeoutMs = options.timeoutMs ?? 15_000;
  const expectNoindex = Boolean(options.expectNoindex);
  const headersPath = options.headersPath ?? resolve('web/app/public/_headers');
  const distDir = options.distDir;

  const rules = parseHeadersFile(readFileSync(headersPath, 'utf8'));
  const errors = [];
  const checkedPaths = [];

  // 1. Root document `/` (200 + headers + optional noindex + 304).
  let rootResponse;
  try {
    rootResponse = await waitForRoot(fetchImpl, normalizedBase, retries, retryDelayMs, timeoutMs);
  } catch (error) {
    return {
      ok: false,
      url: normalizedBase,
      errors: [`root reachability failed: ${error instanceof Error ? error.message : String(error)}`],
      checkedPaths,
    };
  }

  checkedPaths.push('/');
  const rootExpected = pathHeaders('/', rules);
  assertHeadersMatch('/', rootResponse.headers, rootExpected, errors);
  if (expectNoindex) {
    const robots = rootResponse.headers.get('X-Robots-Tag') ?? '';
    if (!/\bnoindex\b/i.test(robots)) {
      errors.push(`/: expected X-Robots-Tag containing "noindex" on preview URL, got ${JSON.stringify(robots)}`);
    }
  }
  const rootHtml = await rootResponse.text();
  if (!rootHtml.includes('<div id="app">')) {
    errors.push('/: HTML body does not contain <div id="app">');
  }
  await checkRevalidation304(
    fetchImpl,
    normalizedBase,
    '/',
    rootResponse.headers.get('ETag'),
    rootExpected,
    errors,
    timeoutMs,
  );

  // 2. Main script bundle (`/assets/*.js`: 200 + headers + 304 + fallback Wasm discovery).
  const scriptPaths = discoverScriptPathsFromHtml(rootHtml);
  let enginePaths = discoverDistEnginePaths(distDir);
  if (scriptPaths.length === 0) {
    errors.push('/: no module <script src="..."> asset found in HTML');
  } else {
    const mainScript = scriptPaths[0];
    checkedPaths.push(mainScript);
    const scriptResp = await fetchWithTimeout(fetchImpl, `${normalizedBase}${mainScript}`, { method: 'GET' }, timeoutMs);
    if (scriptResp.status !== 200) {
      errors.push(`${mainScript}: expected HTTP 200, got ${scriptResp.status}`);
    } else {
      const scriptExpected = pathHeaders(mainScript, rules);
      assertHeadersMatch(mainScript, scriptResp.headers, scriptExpected, errors);
      const scriptText = await scriptResp.text();
      if (enginePaths.length === 0) {
        const discovered = new Set();
        for (const match of scriptText.matchAll(ENGINE_FILENAME_RE)) {
          discovered.add(`/${match[0]}`);
        }
        enginePaths = [...discovered].sort();
      }
      await checkRevalidation304(
        fetchImpl,
        normalizedBase,
        mainScript,
        scriptResp.headers.get('ETag'),
        scriptExpected,
        errors,
        timeoutMs,
      );
    }
  }

  // 3. Engine files (`/engine/losat-web-{serial,threads}-*.wasm.gz`: 200 + type + no Content-Encoding +
  // immutable + the module's SHA-256 + 304).
  if (enginePaths.length < 2) {
    errors.push(`expected 2 engine file paths (serial and threads), found ${enginePaths.length}`);
  }
  for (const enginePath of enginePaths) {
    checkedPaths.push(enginePath);
    const resp = await fetchWithTimeout(
      fetchImpl,
      `${normalizedBase}${enginePath}`,
      { method: 'GET', headers: { 'Accept-Encoding': BROWSER_ACCEPT_ENCODING } },
      timeoutMs,
    );
    if (resp.status !== 200) {
      errors.push(`${enginePath}: expected HTTP 200, got ${resp.status}`);
      continue;
    }
    const engineExpected = pathHeaders(enginePath, rules);
    const expectedType = engineExpected['Content-Type'] ?? ENGINE_DEFAULT_TYPE;
    const contentType = resp.headers.get('Content-Type') ?? '';
    if (contentType.split(';')[0].trim().toLowerCase() !== expectedType.toLowerCase()) {
      errors.push(`${enginePath}: expected Content-Type ${expectedType}, got ${JSON.stringify(contentType)}`);
    }
    const encoding = resp.headers.get('Content-Encoding');
    if (encoding !== null && encoding.trim().toLowerCase() !== 'identity') {
      errors.push(
        `${enginePath}: served with Content-Encoding ${JSON.stringify(encoding)}: a browser decompresses such a file before the engine loader, which decompresses it itself, so the engine would not load`,
      );
    }
    assertHeadersMatch(enginePath, resp.headers, engineExpected, errors);
    const served = moduleDigest(Buffer.from(await resp.arrayBuffer()));
    if (served.digest === undefined) {
      errors.push(`${enginePath}: the body does not decompress as gzip (${served.why})`);
    } else if (!served.digest.startsWith(ENGINE_PATH_RE.exec(enginePath)?.[1] ?? '-')) {
      errors.push(`${enginePath}: the body decompresses to a module whose SHA-256 (${served.digest}) does not start with the digest in its name`);
    } else if (distDir) {
      const distFile = join(distDir, enginePath.slice(1));
      const built = existsSync(distFile) ? moduleDigest(readFileSync(distFile)) : { why: 'no such file' };
      if (built.digest === undefined) {
        errors.push(`${enginePath}: the dist file ${distFile} holds no module to compare (${built.why})`);
      } else if (built.digest !== served.digest) {
        errors.push(`${enginePath}: the body decompresses to a module (SHA-256 ${served.digest}) other than the one in ${distFile} (SHA-256 ${built.digest})`);
      }
    }
    await checkRevalidation304(fetchImpl, normalizedBase, enginePath, resp.headers.get('ETag'), engineExpected, errors, timeoutMs);
  }

  // 4. Required public metadata & license files.
  for (const publicPath of PUBLIC_FILES_TO_CHECK) {
    checkedPaths.push(publicPath);
    const resp = await fetchWithTimeout(fetchImpl, `${normalizedBase}${publicPath}`, { method: 'GET' }, timeoutMs);
    if (resp.status !== 200) {
      errors.push(`${publicPath}: expected HTTP 200, got ${resp.status}`);
      continue;
    }
    assertHeadersMatch(publicPath, resp.headers, pathHeaders(publicPath, rules), errors);
    await resp.arrayBuffer();
  }

  // 5. Missing route returns 404 (confirms `notFoundHandling: "none"`).
  const missingPath = '/__losat_missing_probe__';
  checkedPaths.push(missingPath);
  const missingResp = await fetchWithTimeout(fetchImpl, `${normalizedBase}${missingPath}`, { method: 'GET' }, timeoutMs);
  if (missingResp.status !== 404) {
    errors.push(`${missingPath}: expected HTTP 404, got ${missingResp.status}`);
  }

  return { ok: errors.length === 0, url: normalizedBase, errors, checkedPaths };
}

function parseCliArgs(argv) {
  const args = {
    url: undefined,
    cfJson: undefined,
    target: 'preview',
    domains: '',
    workersDevUrl: '',
    dist: undefined,
    headers: 'web/app/public/_headers',
    expectNoindex: false,
    retries: 6,
    timeoutMs: 15_000,
    writeUrlFile: undefined,
  };
  for (let i = 0; i < argv.length; i += 1) {
    const flag = argv[i];
    if (flag === '--url') args.url = argv[++i];
    else if (flag === '--cf-json') args.cfJson = argv[++i];
    else if (flag === '--target') args.target = argv[++i];
    else if (flag === '--domains') args.domains = argv[++i];
    else if (flag === '--workers-dev-url') args.workersDevUrl = argv[++i];
    else if (flag === '--dist') args.dist = argv[++i];
    else if (flag === '--headers') args.headers = argv[++i];
    else if (flag === '--expect-noindex') args.expectNoindex = true;
    else if (flag === '--retries') args.retries = Number(argv[++i]);
    else if (flag === '--timeout-ms') args.timeoutMs = Number(argv[++i]);
    else if (flag === '--write-url-file') args.writeUrlFile = argv[++i];
    else if (flag === '--help' || flag === '-h') {
      console.log(
        'Usage: node web/tools/check_deploy_headers.mjs (--url <url> | --cf-json <preview-json-path> | --target production [--domains <csv>] [--workers-dev-url <url>]) [--dist <dir>] [--headers <path>] [--expect-noindex] [--write-url-file <path>]',
      );
      process.exit(0);
    } else {
      throw new Error(`unknown argument: ${flag}`);
    }
  }
  return args;
}

/** Resolves the target URL from CLI flags without ever parsing `cf deploy` stdout for production. */
export function resolveTargetUrlFromCli(cli) {
  if (cli.url) {
    const trimmed = String(cli.url).trim().replace(/\/+$/, '');
    if (!/^https?:\/\/\S+$/.test(trimmed)) {
      throw new Error(`invalid --url value: ${JSON.stringify(cli.url)}`);
    }
    return trimmed;
  }
  if (cli.cfJson) {
    if (cli.target === 'production') {
      throw new Error(
        '--cf-json is only supported for preview deployments (`cf deploy` does not write JSON to stdout); pass --url for production',
      );
    }
    const raw = readFileSync(resolve(cli.cfJson), 'utf8');
    return parseCfPreviewJson(raw);
  }
  if (cli.target === 'production' || cli.domains || cli.workersDevUrl) {
    return resolveProductionUrl({ domains: cli.domains, workersDevUrl: cli.workersDevUrl });
  }
  throw new Error('provide --url <url>, --cf-json <preview-json-path>, or --target production with --domains / --workers-dev-url');
}

if (process.argv[1] && import.meta.url === pathToFileURL(resolve(process.argv[1])).href) {
  const cli = parseCliArgs(process.argv.slice(2));
  let targetUrl;
  try {
    targetUrl = resolveTargetUrlFromCli(cli);
  } catch (error) {
    console.error(`ERROR: ${error instanceof Error ? error.message : String(error)}`);
    process.exit(1);
  }
  if (cli.writeUrlFile) {
    writeFileSync(resolve(cli.writeUrlFile), `${targetUrl}\n`, 'utf8');
  }

  const result = await checkDeployedSite(targetUrl, {
    headersPath: resolve(cli.headers),
    distDir: cli.dist ? resolve(cli.dist) : undefined,
    expectNoindex: cli.expectNoindex,
    retries: cli.retries,
    timeoutMs: cli.timeoutMs,
  });

  console.log(`Checked ${result.checkedPaths.length} endpoints on ${result.url}`);
  if (!result.ok) {
    for (const error of result.errors) {
      console.error(`ERROR: ${error}`);
    }
    process.exit(1);
  }
  console.log(`OK: all headers, 304 revalidation, engine files (gzip, no Content-Encoding, module SHA-256), and 404 checks passed on ${result.url}`);
}
