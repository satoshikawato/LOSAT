// The list of a release (src/domain/release.ts) of a built site: how it is made (the plugin of release.ts) and how it is
// checked, by the build itself and by web/tools/check_web_dist.mjs, both with releaseErrors. The tools run without
// node_modules, so this module and headers.ts import only Node's own modules and the application's domain.
import { createHash } from 'node:crypto';
import { existsSync, readdirSync, readFileSync, statSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { RELEASE_FORMAT, RELEASE_LIST_PATH, RELEASE_META, SERVICE_WORKER_PATH, type HeaderRule, type Release, type ReleaseFile } from '../src/domain/release.ts';
import { headerRuleErrors, parseHeadersFile } from './headers.ts';

const INDEX = 'index.html';
const LIST = RELEASE_LIST_PATH.slice(1);
const HEADERS = '_headers';
/**
 * What search engines, AI assistants and link previews read (web/app/public). No page loads these files, and a browser that
 * keeps a release must not need them: Cloudflare can add its own text to /robots.txt, whose bytes would then not have the
 * listed SHA-256, and the release would never be complete.
 */
const FOR_CRAWLERS: readonly string[] = ['robots.txt', 'sitemap.xml', 'llms.txt', 'card.png'];
/**
 * The files of a built site that a release does not list: the host's own configuration, which it does not serve and whose
 * rules the release has by themselves, the service worker, which serves every release, the list itself, and the files for
 * crawlers.
 */
export const OUTSIDE_THE_LIST: readonly string[] = [HEADERS, SERVICE_WORKER_PATH.slice(1), LIST, ...FOR_CRAWLERS];

export interface SiteFile {
  readonly abs: string;
  /** Relative to the site's folder, with forward slashes. */
  readonly rel: string;
  readonly size: number;
}

/** Every file under `dir`, sorted by its relative name by code unit, so that the order is the same on every machine. */
export function filesUnder(dir: string): SiteFile[] {
  const walk = (at: string, prefix: string): SiteFile[] =>
    readdirSync(at, { withFileTypes: true }).flatMap((entry) => {
      const abs = join(at, entry.name);
      if (entry.isDirectory()) return walk(abs, `${prefix}${entry.name}/`);
      return entry.isFile() ? [{ abs, rel: `${prefix}${entry.name}`, size: statSync(abs).size }] : [];
    });
  return walk(dir, '').sort((a, b) => byCodeUnit(a.rel, b.rel));
}

function byCodeUnit(a: string, b: string): number {
  return a < b ? -1 : a > b ? 1 : 0;
}

export function sha256Hex(bytes: Uint8Array | string): string {
  return createHash('sha256').update(bytes).digest('hex');
}

/** The path on the site of a file of the build: the host serves index.html at "/". */
export function sitePath(rel: string): string {
  return rel === INDEX ? '/' : `/${rel.split('/').map(encodeURIComponent).join('/')}`;
}

const META = new RegExp(`(<meta name="${RELEASE_META}" content=")([^"]*)(")`);

/** The id of the release that a page belongs to, from its HTML: '' in a page of no release, undefined without the tag. */
export function releaseOfPage(html: string): string | undefined {
  return META.exec(html)?.[2];
}

function withReleaseId(html: string, id: string): string {
  if (!META.test(html)) throw new Error(`${INDEX} has no <meta name="${RELEASE_META}" content="">, which names its release`);
  return html.replace(META, `$1${id}$3`);
}

/** The rules of the site's `_headers`, in its order. */
function headerRules(dist: string): HeaderRule[] {
  const path = join(dist, HEADERS);
  return existsSync(path) ? [...parseHeadersFile(readFileSync(path, 'utf8'))] : [];
}

/**
 * The id of a release: the first 16 hex digits of the SHA-256 of the JSON of its files, in the order of the list and with
 * index.html as it is before the id is put into it (`page`), and of its headers: a site that changes only these, such as
 * its CSP, is another release, or no browser that keeps one would get them.
 */
function releaseId(files: readonly ReleaseFile[], headers: readonly HeaderRule[], page: string): string {
  const bytes = Buffer.from(withReleaseId(page, ''));
  const inId = files.map((file) => (file.path === '/' ? { path: '/', sha256: sha256Hex(bytes), size: bytes.length } : file));
  return sha256Hex(JSON.stringify({ files: inId, headers })).slice(0, 16);
}

/** The files of the built site in `dist` that its release lists, sorted by path. */
function listed(dist: string): ReleaseFile[] {
  return filesUnder(dist)
    .filter((file) => !OUTSIDE_THE_LIST.includes(file.rel))
    .map((file) => ({ path: sitePath(file.rel), sha256: sha256Hex(readFileSync(file.abs)), size: file.size }))
    .sort((a, b) => byCodeUnit(a.path, b.path));
}

/** Puts the release id into index.html of the complete site in `dist`, and writes release.json. */
export function writeRelease(dist: string, version: string): Release {
  const index = join(dist, INDEX);
  const page = readFileSync(index, 'utf8');
  const headers = headerRules(dist);
  const id = releaseId(listed(dist), headers, page);
  writeFileSync(index, withReleaseId(page, id));
  const release: Release = { format: RELEASE_FORMAT, id, version, files: listed(dist), headers };
  writeFileSync(join(dist, LIST), `${JSON.stringify(release, null, 1)}\n`);
  return release;
}

function isObject<T>(value: T): value is T & object {
  return typeof value === 'object' && value !== null;
}

/**
 * What is wrong with the release of the site in `dist` (nothing: []): release.json lists exactly the site's files but
 * those of OUTSIDE_THE_LIST, each with its SHA-256 and size, and the rules of its `_headers`, which a kept page can read
 * (headerRuleErrors), and its id is the one that follows from them and that index.html names.
 */
export function releaseErrors(dist: string): string[] {
  const path = join(dist, LIST);
  if (!existsSync(path)) return [`missing required file in dist: ${LIST}`];
  let parsed: unknown;
  try {
    parsed = JSON.parse(readFileSync(path, 'utf8'));
  } catch (error) {
    return [`${LIST} is not JSON: ${String(error)}`];
  }
  if (!isObject(parsed)) return [`${LIST} holds no list of a release`];
  const release: Partial<Release> = parsed;
  const errors: string[] = [];
  if (release.format !== RELEASE_FORMAT) errors.push(`${LIST} has format ${JSON.stringify(release.format)}, not ${RELEASE_FORMAT}`);
  if (typeof release.version !== 'string' || release.version === '') errors.push(`${LIST} names no engine version`);
  const files = Array.isArray(release.files) ? release.files.filter(isObject) : [];
  if (files.length !== release.files?.length) errors.push(`${LIST} names files that are not a list of files`);
  const found = listed(dist);

  const names = files.map((file) => file.path);
  if (names.some((name, i) => i > 0 && byCodeUnit(names[i - 1]!, name) >= 0)) errors.push(`${LIST} is not sorted by path, or lists a path twice`);
  const onDisk = new Map(found.map((file) => [file.path, file]));
  for (const file of files) {
    const is = onDisk.get(file.path);
    if (is === undefined) errors.push(`${LIST} lists ${file.path}, which the site does not have`);
    else if (is.sha256 !== file.sha256 || is.size !== file.size) {
      errors.push(`${LIST} lists ${file.path} as ${file.size} bytes with SHA-256 ${file.sha256}, but the file has ${is.size} with ${is.sha256}`);
    }
  }
  const inList = new Set(names);
  for (const file of found) if (!inList.has(file.path)) errors.push(`${file.path} is missing from ${LIST}`);
  let headers: HeaderRule[];
  try {
    headers = headerRules(dist);
  } catch (error) {
    return [...errors, `${HEADERS} cannot be read: ${String(error)}`];
  }
  errors.push(...headerRuleErrors(headers));
  if (JSON.stringify(release.headers) !== JSON.stringify(headers)) errors.push(`${LIST} has other headers than ${HEADERS}`);

  const index = join(dist, INDEX);
  if (!existsSync(index)) return errors;
  const page = readFileSync(index, 'utf8');
  const named = releaseOfPage(page);
  if (named === undefined) return [...errors, `${INDEX} has no <meta name="${RELEASE_META}">, which names its release`];
  const id = releaseId(found, headers, page);
  if (release.id !== id) errors.push(`${LIST} has the id ${JSON.stringify(release.id)}, but the site's files and headers give ${id}`);
  if (named !== release.id) errors.push(`${INDEX} names the release ${JSON.stringify(named)}, and ${LIST} ${JSON.stringify(release.id)}`);
  return errors;
}
