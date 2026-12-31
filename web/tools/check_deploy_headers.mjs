#!/usr/bin/env node
// Post-deploy HTTP header and 304 revalidation checks for LOSAT Web on Cloudflare Workers Static Assets.
//
// Reads `web/app/public/_headers` as the single source of truth for expected response headers and checks:
//   0. With `--dist` (web/deploy/deploy.mjs always passes it), the checks wait until the live `/` is of the release of
//      that dist: until its `<meta name="losat-release">` has the id that the dist's `index.html` has
//      (app/build/release-list.ts); a deploy that changes only `_headers` has another id too. For a few seconds
//      after a deploy the host may still serve the previous version, whose engine files have other names; a site
//      that still serves it after every attempt fails with a message that names the expected release. In those
//      seconds one request may already be answered by the new version and the next one by the previous, so
//      `/release.json` and `/sw.js`, whose names stay the same in every release, are waited for too.
//   1. `GET /` returns 200 with every `/*` security/isolation header and `<div id="app">`.
//      `/release.json` and `/sw.js` return 200 with their types and every header `_headers` gives them, and a
//      `Cache-Control` that makes a browser ask again at every use (a browser that keeps them would learn of a
//      new release late). `/release.json` has the id that `/` names, and the bytes of `/` are those that it
//      lists: a browser keeps a release for offline use only when every file has its listed SHA-256, so a host
//      that rewrites the page would leave LOSAT without that. With `--dist`, both files are those of the dist.
//   2. Optional `--expect-noindex` confirms `X-Robots-Tag` contains `noindex` (preview URLs).
//   3. `/` and the scripts and style sheets that it names (`/entry/*`) return 200 with every header `_headers` gives
//      them, an ETag, and a `Cache-Control` that makes a browser ask again at every use (point 5 says why). One file of
//      `/assets/` that they load later returns 200 with every header `_headers` gives it, and with a `Cache-Control`
//      that lets a browser keep it for at least a day and at most a week. Conditional `If-None-Match` requests on `/`,
//      all these files and both `/engine/*.wasm.gzip` files return `304 Not Modified` while still carrying COOP, COEP,
//      CORP, and CSP (WebKit/Safari blocks restarting the Engine worker when a 304 omits COEP/CORP).
//      A request for a file of this release (these files, an engine file, a public file) that gets 404, and a
//      conditional request that gets 404, is asked again (the host may not yet serve a file that it has just
//      uploaded), with the backoff of `/`, but within one bound shared by the whole check: the waits after 404s add
//      up to at most the waits of `/` (90 s by default; the one race of a deploy is one event), so a deploy that
//      really lacks files fails within the 20 minutes that Cloudflare gives a build (web/deploy/deploy.mjs). Any
//      other status than 200 (304 for a conditional request) is an error at once.
//   4. Both engine files `/engine/losat-web-{serial,threads}-*.wasm.gzip` (each a module compressed
//      with gzip, app/build/reactors.ts) return 200, asked for as a browser asks (it accepts gzip),
//      with the Content-Type `_headers` gives them (the host knows no type for `.gzip`),
//      no `Content-Encoding` (a browser would decompress the file before the engine loader,
//      which decompresses it itself, and the engine would not load), and every
//      header `_headers` gives them (immutable `Cache-Control` included); the body decompresses as
//      gzip to a module whose SHA-256 starts with the 16 hex digits of the file's name and, with
//      `--dist`, equals that of the module in the dist file of that name.
//   5. Required public metadata and license files return 200 with a `Cache-Control` that makes a browser ask again at every
//      use, and an unknown path returns 404. Under `/entry/` that 404 lets no browser keep it: a page whose script was
//      missing for a moment would stay empty at later visits. Under `/assets/` a browser keeps it for at most a week. An
//      unknown path is asked for again, within the bound of point 3, while the answer is another: the host may still
//      answer with the version before, whose 404 has the headers of its own `_headers`.
//      `/robots.txt` returns 200 and holds the site's text; its headers and what stands around it may be Cloudflare's own.

import { existsSync, readdirSync, readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { gunzipSync } from 'node:zlib';
import { assetsCachingHolds, KEPT_AT_MOST_SECONDS, keptSeconds, parseHeadersFile, pathHeaders } from '../app/build/headers.ts';
import { releaseOfPage, sha256Hex } from '../app/build/release-list.ts';
import { ENTRY_FOLDER, RELEASE_LIST_PATH, SERVICE_WORKER_PATH } from '../app/src/domain/release.ts';

const REVALIDATION_REQUIRED_HEADERS = [
  'Cross-Origin-Opener-Policy',
  'Cross-Origin-Embedder-Policy',
  'Cross-Origin-Resource-Policy',
  'Content-Security-Policy',
];

const PUBLIC_FILES_TO_CHECK = [
  '/manifest.webmanifest',
  '/favicon.svg',
  '/sitemap.xml',
  '/llms.txt',
  '/card.png',
  '/LICENSE.txt',
  '/THIRD_PARTY_NOTICES.txt',
  '/THIRD_PARTY_LICENSES.txt',
  '/THIRD_PARTY_LICENSES_FONTS.txt',
  '/THIRD_PARTY_LICENSES_NPM.txt',
];

/** The files that show a new release, with the types that a host may give them. */
const RELEASE_FILES = [
  { path: RELEASE_LIST_PATH, types: ['application/json'] },
  { path: SERVICE_WORKER_PATH, types: ['text/javascript', 'application/javascript'] },
];

const ENGINE_FILENAME_RE = /engine\/losat-web-(?:serial|threads)-[0-9a-f]{16}\.wasm\.gzip/g;
const ENGINE_PATH_RE = /^\/engine\/losat-web-(?:serial|threads)-([0-9a-f]{16})\.wasm\.gzip$/;
/** What a browser sends: it would take a response compressed with any of these. */
const BROWSER_ACCEPT_ENCODING = 'gzip, deflate, br, zstd';
/** A file that Vite's scripts and style sheets name: `assets/`, a name and the digest of the content. */
const ASSET_RE = /\bassets\/[\w.-]*-[\w-]{8}\.(?:js|css|woff2)\b/;
const PAGE_FILE_RE = /<(?:script\b[^>]*\bsrc|link\b(?=[^>]*\brel=["']stylesheet["'])[^>]*\bhref)=["']([^"']+\.(?:js|css))["']/gi;
/**
 * Attempts at `GET /` and the base of their linear backoff: waits of 2, 4, ..., 18 s, 90 s in all, so a new
 * version that takes a minute or more to reach the host's edge is still checked, and a site that never shows it
 * fails within about two minutes. A site that already serves it passes at the first attempt. The requests for the
 * files of this release that get 404 and for unknown paths (getRetrying) use the same attempts and base, but all together
 * wait at most the 90 s of `/` by default (`retryDelayMs * retries * (retries - 1) / 2`): at worst the check
 * waits about 90 s for `/` and 90 s for those, well inside the 20 minutes that Cloudflare gives a build.
 */
const DEFAULT_RETRIES = 10;
const DEFAULT_RETRY_DELAY_MS = 2000;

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

/** Wants a Cache-Control that makes a browser ask the site again at every use. */
function assertAsksAgain(sitePath, headers, errors) {
  const caching = headers.get('Cache-Control') ?? '';
  if (keptSeconds(caching) !== 0) {
    errors.push(`${sitePath}: a browser must ask again at every use, but Cache-Control is ${JSON.stringify(caching)}`);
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
    return { digest: sha256Hex(gunzipSync(bytes)) };
  } catch (error) {
    return { why: error instanceof Error ? error.message : String(error) };
  }
}

/** The paths of the scripts and the style sheets that `html` loads from the site itself. */
function discoverPageFiles(html) {
  const paths = [];
  const seen = new Set();
  for (const match of html.matchAll(PAGE_FILE_RE)) {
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

/** A request that got no complete answer: its message names the path and why (`cause`: the error of the request). */
class RequestFailedError extends Error {}

/**
 * `GET` of `sitePath` on `baseUrl` with the request headers `headers`. The headers and the whole body of the answer
 * are read under one deadline of `timeoutMs`, so that a host that stalls in the body fails like one that stalls before
 * its headers. Returns `{ status, headers, body }` (`body`: a Buffer of the bytes read). A request that fails (no
 * complete answer within `timeoutMs`, or a network error) throws a RequestFailedError `GET <sitePath>: <what failed>`,
 * followed by ` (<its cause>)` when the error has one, so that undici's cause (ECONNRESET, ENOTFOUND, ...) is kept.
 */
async function getUnderDeadline(fetchImpl, baseUrl, sitePath, headers, timeoutMs) {
  const controller = new AbortController();
  const timer = setTimeout(() => controller.abort(), timeoutMs);
  try {
    const response = await fetchImpl(`${baseUrl}${sitePath}`, { method: 'GET', headers, redirect: 'manual', signal: controller.signal });
    const body = Buffer.from(await response.arrayBuffer());
    return { status: response.status, headers: response.headers, body };
  } catch (error) {
    let what;
    if (controller.signal.aborted) {
      what = `no complete response within ${timeoutMs} ms`;
    } else {
      what = error instanceof Error ? error.message : String(error);
      const cause = error instanceof Error ? error.cause : undefined;
      if (cause !== undefined) {
        // An AggregateError (every address of a host refused) may carry no message, only its code.
        const why = cause instanceof Error ? cause.message || cause.code || cause.name : String(cause);
        what = `${what} (${why})`;
      }
    }
    throw new RequestFailedError(`GET ${sitePath}: ${what}`, { cause: error });
  } finally {
    clearTimeout(timer);
  }
}

/** The live site did not serve the release of the dist at the last attempt. */
class OtherReleaseError extends Error {}

/**
 * Waits until `GET /` returns 200 and, when `release` (the id of the dist's release) is given, until the page is of
 * that release, so that the checks see the build being deployed, not the version the host served before it. Right after a
 * deploy the host may answer `/` from the new version and another file from the previous one, so it also waits until the
 * site serves `files` (path and bytes: the dist's `/release.json` and `/sw.js`); at the last attempt it does not ask for
 * them, and their own checks say what differs. Returns the answer (as `getUnderDeadline` gives it) and its HTML.
 */
async function waitForRoot(fetchImpl, baseUrl, retries, retryDelayMs, timeoutMs, release, files) {
  const started = Date.now();
  let lastError;
  let other;
  const found = await retryUntil(retries, retryDelayMs, async (attempt) => {
    other = undefined;
    try {
      const response = await getUnderDeadline(fetchImpl, baseUrl, '/', undefined, timeoutMs);
      if (response.status === 200) {
        const html = new TextDecoder().decode(response.body);
        const live = releaseOfPage(html);
        if (release === undefined || live === release) {
          let same = true;
          for (const [path, body] of attempt === retries ? [] : files) {
            const served = await getUnderDeadline(fetchImpl, baseUrl, path, undefined, timeoutMs);
            same = served.status === 200 && served.body.equals(body);
            if (!same) break;
          }
          if (same) return { response, html };
        } else other = live ? `is of release ${live}` : 'names no release';
      } else {
        lastError = new Error(`GET / returned HTTP ${response.status}`);
      }
    } catch (error) {
      lastError = error;
    }
    return undefined;
  });
  if (found) return found;
  if (other) {
    throw new OtherReleaseError(`the live site does not serve release ${release} after ${retries} attempts over ${secondsSince(started)} s: GET / ${other}`);
  }
  throw lastError ?? new Error(`GET ${baseUrl}/ failed after ${retries} attempts`);
}

/**
 * Runs `attempt(n)` for n = 1 .. `retries` until it returns something other than undefined, which it returns;
 * waits `retryDelayMs * n` ms after attempt n (not after the last). Returns undefined when every attempt gave undefined.
 */
async function retryUntil(retries, retryDelayMs, attempt) {
  for (let n = 1; n <= retries; n += 1) {
    const result = await attempt(n);
    if (result !== undefined) return result;
    if (n < retries) await new Promise((done) => setTimeout(done, retryDelayMs * n));
  }
  return undefined;
}

function secondsSince(started) {
  return Math.round((Date.now() - started) / 1000);
}

/**
 * `GET` of a file of this release (`headers`: the request headers), asked again when the host answers 404, as
 * right after an upload it may answer 200 to the request for a file and 404 to the next (retryUntil: up to
 * `context.retry.retries` attempts, the waits of waitForRoot). Only 404 is asked again; any other status is the
 * answer at once. For an unknown path, whose 404 is wanted, `again` says which answers are asked again. All these waits
 * of one check share one bound, `context.retry.budgetMs`, which `context.retry.waitedMs` counts: a request whose next
 * wait would pass it takes the answer that it has, so a site that lacks many files does not wait for each. Returns the
 * answer of `getUnderDeadline` and the `attempts` and `seconds` that it took.
 */
async function getRetrying(context, sitePath, headers, again = ({ status }) => status === 404) {
  const { fetchImpl, normalizedBase, timeoutMs, retry } = context;
  const started = Date.now();
  let attempts = 0;
  let last;
  const answer = await retryUntil(retry.retries, retry.retryDelayMs, async (attempt) => {
    attempts = attempt;
    last = await getUnderDeadline(fetchImpl, normalizedBase, sitePath, headers, timeoutMs);
    if (!again(last)) return last;
    const wait = retry.retryDelayMs * attempt;
    if (retry.waitedMs + wait > retry.budgetMs) return last;
    retry.waitedMs += wait;
    return undefined;
  });
  return { ...(answer ?? last), attempts, seconds: secondsSince(started) };
}

/** The end of an error `got 404` of a request that getRetrying asked again. */
function afterAttempts(response) {
  if (response.status !== 404 || response.attempts < 2) return '';
  return ` after ${response.attempts} attempts over ${response.seconds} s`;
}

/**
 * Asks for `sitePath` with `If-None-Match: etag` (getRetrying) and checks the 304. Any other status than 304 is
 * an error at once.
 */
async function checkRevalidation304(context, sitePath, etag, expectedHeaders) {
  const { errors } = context;
  if (!etag) {
    errors.push(`${sitePath}: missing ETag header on 200 response (cannot test 304 revalidation)`);
    return;
  }
  const response = await getRetrying(context, sitePath, { 'If-None-Match': etag });
  if (response.status !== 304) {
    errors.push(`${sitePath} (If-None-Match): expected HTTP 304, got ${response.status}${afterAttempts(response)}`);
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
 * Returns `{ ok, url, errors, checkedPaths }`. `/` is tried up to `retries` times (waitForRoot). After `/`, a GET of
 * the bundle, an engine file or a public file, or a conditional request, that gets 404 is asked again, within one
 * bound of `retryDelayMs * retries * (retries - 1) / 2` for the waits of all (getRetrying). After `/`, a request that
 * fails (no complete answer within `timeoutMs`, or a network error) ends the check: the result is not ok, and its
 * errors are those found so far followed by that request's error, which names its path and cause.
 */
export async function checkDeployedSite(baseUrl, options = {}) {
  const normalizedBase = baseUrl.replace(/\/+$/, '');
  const fetchImpl = options.fetchImpl ?? globalThis.fetch;
  const retries = options.retries ?? DEFAULT_RETRIES;
  const retryDelayMs = options.retryDelayMs ?? DEFAULT_RETRY_DELAY_MS;
  const timeoutMs = options.timeoutMs ?? 15_000;
  const expectNoindex = Boolean(options.expectNoindex);
  const headersPath = options.headersPath ?? resolve('web/app/public/_headers');
  const distDir = options.distDir;

  const rules = parseHeadersFile(readFileSync(headersPath, 'utf8'));
  const errors = [];
  const checkedPaths = [];

  // 0. The release to check: the dist's `index.html` names it.
  let release;
  const files = [];
  if (distDir) {
    const indexPath = join(distDir, 'index.html');
    release = existsSync(indexPath) ? releaseOfPage(readFileSync(indexPath, 'utf8')) : undefined;
    if (!release) {
      return { ok: false, url: normalizedBase, errors: [`${indexPath} names no release to check`], checkedPaths };
    }
    for (const path of [RELEASE_LIST_PATH, SERVICE_WORKER_PATH]) {
      const file = join(distDir, path.slice(1));
      if (existsSync(file)) files.push([path, readFileSync(file)]);
    }
  }

  // 1. Root document `/` of that release (200 + headers + optional noindex + 304).
  let root;
  try {
    root = await waitForRoot(fetchImpl, normalizedBase, retries, retryDelayMs, timeoutMs, release, files);
  } catch (error) {
    const message = error instanceof Error ? error.message : String(error);
    return {
      ok: false,
      url: normalizedBase,
      errors: [error instanceof OtherReleaseError ? message : `root reachability failed: ${message}`],
      checkedPaths,
    };
  }
  // The 404 waits of the whole check share the bound of the waits of `/` (getRetrying).
  const retry = { retries, retryDelayMs, budgetMs: (retryDelayMs * retries * (retries - 1)) / 2, waitedMs: 0 };
  const context = {
    fetchImpl,
    normalizedBase,
    rules,
    distDir,
    expectNoindex,
    timeoutMs,
    retry,
    root,
    errors,
    checkedPaths,
  };
  try {
    await checkServedBuild(context);
  } catch (error) {
    if (!(error instanceof RequestFailedError)) throw error;
    errors.push(error.message);
  }
  return { ok: errors.length === 0, url: normalizedBase, errors, checkedPaths };
}

/** What is wrong with the live page `/` (`page`, `html`) by the live list of the release (`list`, the body of release.json). */
function pageErrors(list, page, html) {
  let release;
  try {
    release = JSON.parse(list.toString('utf8'));
  } catch (error) {
    return [`${RELEASE_LIST_PATH}: not JSON (${error instanceof Error ? error.message : String(error)})`];
  }
  const id = releaseOfPage(html);
  if (!id || release?.id !== id) {
    return [`${RELEASE_LIST_PATH}: is of release ${JSON.stringify(release?.id)}, but / ${id ? `is of release ${id}` : 'names no release'}`];
  }
  const listed = Array.isArray(release.files) ? release.files.find((file) => file?.path === '/')?.sha256 : undefined;
  if (listed === undefined) return [`${RELEASE_LIST_PATH}: does not list /`];
  const served = sha256Hex(page);
  return served === listed ? [] : [`/: the page has SHA-256 ${served}, but ${RELEASE_LIST_PATH} lists ${listed}: the host changed it`];
}

/**
 * The checks after `/` answered (`root`, as waitForRoot gives it): its headers, the release's list and service worker,
 * the bundle, the engine files, the public files and the 404 route. Adds what it finds to `errors`; a failed request
 * throws (getUnderDeadline). The GETs of the bundle, the engine files and the public files, and the conditional
 * requests, are asked again on 404 (getRetrying).
 */
async function checkServedBuild(context) {
  const { fetchImpl, normalizedBase, rules, distDir, expectNoindex, timeoutMs, root, errors, checkedPaths } = context;
  const { response: rootResponse, html: rootHtml } = root;

  checkedPaths.push('/');
  const rootExpected = pathHeaders('/', rules);
  assertHeadersMatch('/', rootResponse.headers, rootExpected, errors);
  assertAsksAgain('/', rootResponse.headers, errors);
  if (expectNoindex) {
    const robots = rootResponse.headers.get('X-Robots-Tag') ?? '';
    if (!/\bnoindex\b/i.test(robots)) {
      errors.push(`/: expected X-Robots-Tag containing "noindex" on preview URL, got ${JSON.stringify(robots)}`);
    }
  }
  if (!rootHtml.includes('<div id="app">')) {
    errors.push('/: HTML body does not contain <div id="app">');
  }
  await checkRevalidation304(context, '/', rootResponse.headers.get('ETag'), rootExpected);

  // `/release.json` and `/sw.js` (200 + type + headers + asked for again at every use + the dist's bytes).
  for (const { path, types } of RELEASE_FILES) {
    checkedPaths.push(path);
    const resp = await getUnderDeadline(fetchImpl, normalizedBase, path, undefined, timeoutMs);
    if (resp.status !== 200) {
      errors.push(`${path}: expected HTTP 200, got ${resp.status}`);
      continue;
    }
    const type = resp.headers.get('Content-Type') ?? '';
    if (!types.includes(type.split(';')[0].trim().toLowerCase())) {
      errors.push(`${path}: expected Content-Type ${types.join(' or ')}, got ${JSON.stringify(type)}`);
    }
    assertHeadersMatch(path, resp.headers, pathHeaders(path, rules), errors);
    assertAsksAgain(path, resp.headers, errors);
    if (distDir) {
      const distFile = join(distDir, path.slice(1));
      if (!existsSync(distFile)) errors.push(`${path}: ${distFile} does not exist, so the body cannot be compared`);
      else if (!resp.body.equals(readFileSync(distFile))) errors.push(`${path}: the body is not that of ${distFile}`);
    }
    if (path === RELEASE_LIST_PATH) errors.push(...pageErrors(resp.body, rootResponse.body, rootHtml));
  }

  // 2. The scripts and the style sheets of the page (200 + headers + asked for again at every use + 304 + fallback Wasm
  // discovery).
  const pageFiles = discoverPageFiles(rootHtml);
  let enginePaths = discoverDistEnginePaths(distDir);
  const discovered = new Set();
  let later;
  let unread = 0;
  if (!pageFiles.some((path) => path.endsWith('.js'))) errors.push('/: no module <script src="..."> asset found in HTML');
  for (const path of pageFiles) {
    checkedPaths.push(path);
    const resp = await getRetrying(context, path, undefined);
    if (resp.status !== 200) {
      errors.push(`${path}: expected HTTP 200, got ${resp.status}${afterAttempts(resp)}`);
      unread += 1;
      continue;
    }
    const expected = pathHeaders(path, rules);
    assertHeadersMatch(path, resp.headers, expected, errors);
    assertAsksAgain(path, resp.headers, errors);
    for (const [name] of resp.body.toString('utf8').matchAll(ENGINE_FILENAME_RE)) discovered.add(`/${name}`);
    later ??= ASSET_RE.exec(resp.body.toString('utf8'))?.[0];
    await checkRevalidation304(context, path, resp.headers.get('ETag'), expected);
  }
  if (later === undefined) {
    // Not told of files that did not come: their own error says that.
    if (unread === 0) errors.push('/: its scripts and style sheets name no file of /assets/');
  } else {
    const path = `/${later}`;
    checkedPaths.push(path);
    const resp = await getRetrying(context, path, undefined);
    if (resp.status !== 200) errors.push(`${path}: expected HTTP 200, got ${resp.status}${afterAttempts(resp)}`);
    else {
      assertHeadersMatch(path, resp.headers, pathHeaders(path, rules), errors);
      const caching = resp.headers.get('Cache-Control') ?? '';
      if (!assetsCachingHolds(caching)) {
        errors.push(`${path}: a browser must keep it for at least a day and at most a week, but Cache-Control is ${JSON.stringify(caching)}`);
      }
      await checkRevalidation304(context, path, resp.headers.get('ETag'), pathHeaders(path, rules));
    }
  }
  if (enginePaths.length === 0) enginePaths = [...discovered].sort();

  // 3. Engine files (`/engine/losat-web-{serial,threads}-*.wasm.gzip`: 200 + type + no Content-Encoding +
  // immutable + the module's SHA-256 + 304).
  if (enginePaths.length < 2) {
    errors.push(`expected 2 engine file paths (serial and threads), found ${enginePaths.length}`);
  }
  for (const enginePath of enginePaths) {
    checkedPaths.push(enginePath);
    const resp = await getRetrying(context, enginePath, { 'Accept-Encoding': BROWSER_ACCEPT_ENCODING });
    if (resp.status !== 200) {
      errors.push(`${enginePath}: expected HTTP 200, got ${resp.status}${afterAttempts(resp)}`);
      continue;
    }
    const { 'Content-Type': expectedType, ...engineExpected } = pathHeaders(enginePath, rules);
    const contentType = resp.headers.get('Content-Type') ?? '';
    if (expectedType === undefined) {
      errors.push(`${enginePath}: _headers gives the engine files no Content-Type`);
    } else if (contentType.split(';')[0].trim().toLowerCase() !== expectedType.toLowerCase()) {
      errors.push(`${enginePath}: expected Content-Type ${expectedType}, got ${JSON.stringify(contentType)}`);
    }
    const encoding = resp.headers.get('Content-Encoding');
    if (encoding !== null && encoding.trim().toLowerCase() !== 'identity') {
      errors.push(
        `${enginePath}: served with Content-Encoding ${JSON.stringify(encoding)}: a browser decompresses such a file before the engine loader, which decompresses it itself, so the engine would not load`,
      );
    }
    assertHeadersMatch(enginePath, resp.headers, engineExpected, errors);
    const served = moduleDigest(resp.body);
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
    await checkRevalidation304(context, enginePath, resp.headers.get('ETag'), engineExpected);
  }

  // 4. Required public metadata & license files.
  for (const publicPath of PUBLIC_FILES_TO_CHECK) {
    checkedPaths.push(publicPath);
    const resp = await getRetrying(context, publicPath, undefined);
    if (resp.status !== 200) {
      errors.push(`${publicPath}: expected HTTP 200, got ${resp.status}${afterAttempts(resp)}`);
      continue;
    }
    assertHeadersMatch(publicPath, resp.headers, pathHeaders(publicPath, rules), errors);
    assertAsksAgain(publicPath, resp.headers, errors);
  }

  // Cloudflare may put its own text before that of robots.txt and send its own headers: what counts is that ours is there.
  const robotsPath = '/robots.txt';
  const robotsText = readFileSync(new URL('../app/public/robots.txt', import.meta.url), 'utf8').trim();
  checkedPaths.push(robotsPath);
  // The version before answers 200 too, with Cloudflare's text alone or an older one of ours.
  const holdsOurs = ({ status, body }) => status === 200 && body.toString('utf8').includes(robotsText);
  const robots = await getRetrying(context, robotsPath, undefined, (resp) => !holdsOurs(resp));
  if (robots.status !== 200) {
    errors.push(`${robotsPath}: expected HTTP 200, got ${robots.status}${afterAttempts(robots)}`);
  } else if (!holdsOurs(robots)) {
    errors.push(`${robotsPath}: does not hold the text of web/app/public/robots.txt`);
  }

  // 5. Unknown paths return 404 (confirms `notFoundHandling: "none"`), and no browser may keep the one of a page's file, nor
  // that of a later part longer than a week. A 404 without Cache-Control is not kept: it has nothing that tells a browser how
  // long it holds.
  const probe = '__losat_missing_probe__';
  for (const [missingPath, seconds] of [[`/${probe}`, Infinity], [`${ENTRY_FOLDER}${probe}.js`, 0], [`/assets/${probe}.js`, KEPT_AT_MOST_SECONDS]]) {
    checkedPaths.push(missingPath);
    const kept = ({ headers }) => (headers.has('Cache-Control') ? (keptSeconds(headers.get('Cache-Control')) ?? Infinity) : 0);
    const missingResp = await getRetrying(context, missingPath, undefined, (resp) => resp.status !== 404 || kept(resp) > seconds);
    if (missingResp.status !== 404) {
      errors.push(`${missingPath}: expected HTTP 404, got ${missingResp.status}${afterAttempts(missingResp)}`);
    } else if (kept(missingResp) > seconds) {
      errors.push(`${missingPath}: a browser would keep this 404${seconds === 0 ? '' : ' longer than a week'}: Cache-Control is ${JSON.stringify(missingResp.headers.get('Cache-Control'))}${afterAttempts(missingResp)}`);
    }
  }
}

/** The value of `flag` as a positive integer, or an Error that says what is wrong. */
function positiveInteger(flag, value) {
  const number = Number(value);
  if (value === undefined || !Number.isInteger(number) || number < 1) {
    throw new Error(`${flag} wants a positive integer, got ${JSON.stringify(value)}`);
  }
  return number;
}

function parseCliArgs(argv) {
  const args = {
    url: undefined,
    cfJson: undefined,
    dist: undefined,
    headers: 'web/app/public/_headers',
    expectNoindex: false,
    retries: DEFAULT_RETRIES,
    timeoutMs: 15_000,
  };
  for (let i = 0; i < argv.length; i += 1) {
    const flag = argv[i];
    if (flag === '--url') args.url = argv[++i];
    else if (flag === '--cf-json') args.cfJson = argv[++i];
    else if (flag === '--dist') args.dist = argv[++i];
    else if (flag === '--headers') args.headers = argv[++i];
    else if (flag === '--expect-noindex') args.expectNoindex = true;
    else if (flag === '--retries') args.retries = positiveInteger(flag, argv[++i]);
    else if (flag === '--timeout-ms') args.timeoutMs = Number(argv[++i]);
    else if (flag === '--help' || flag === '-h') {
      console.log(
        'Usage: node web/tools/check_deploy_headers.mjs (--url <url> | --cf-json <preview-json-path>) [--dist <dir>] [--headers <path>] [--expect-noindex]',
      );
      process.exit(0);
    } else {
      throw new Error(`unknown argument: ${flag}`);
    }
  }
  return args;
}

/** The URL to check: `--url`, or that of the preview whose `cf previews deploy` wrote the JSON of `--cf-json`. */
export function resolveTargetUrlFromCli(cli) {
  if (cli.url) {
    const trimmed = String(cli.url).trim().replace(/\/+$/, '');
    if (!/^https?:\/\/\S+$/.test(trimmed)) {
      throw new Error(`invalid --url value: ${JSON.stringify(cli.url)}`);
    }
    return trimmed;
  }
  if (cli.cfJson) {
    const raw = readFileSync(resolve(cli.cfJson), 'utf8');
    return parseCfPreviewJson(raw);
  }
  throw new Error('provide --url <url> or --cf-json <preview-json-path>');
}

if (process.argv[1] && import.meta.url === pathToFileURL(resolve(process.argv[1])).href) {
  let cli;
  let targetUrl;
  try {
    cli = parseCliArgs(process.argv.slice(2));
    targetUrl = resolveTargetUrlFromCli(cli);
  } catch (error) {
    console.error(`ERROR: ${error instanceof Error ? error.message : String(error)}`);
    process.exit(1);
  }

  let result;
  try {
    result = await checkDeployedSite(targetUrl, {
      headersPath: resolve(cli.headers),
      distDir: cli.dist ? resolve(cli.dist) : undefined,
      expectNoindex: cli.expectNoindex,
      retries: cli.retries,
      timeoutMs: cli.timeoutMs,
    });
  } catch (error) {
    console.error(`ERROR: ${error instanceof Error ? error.message : String(error)}`);
    process.exit(1);
  }

  console.log(`Checked ${result.checkedPaths.length} endpoints on ${result.url}`);
  if (!result.ok) {
    for (const error of result.errors) {
      console.error(`ERROR: ${error}`);
    }
    process.exit(1);
  }
  console.log(`OK: all headers, 304 revalidation, release files, engine files (gzip, no Content-Encoding, module SHA-256), and 404 checks passed on ${result.url}`);
}
