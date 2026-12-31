// A release is one build of the site (requirement REQ-17). The build lists its files in /release.json
// (web/app/build/release.ts) and puts its id into index.html, so a page knows the release it belongs to. This module has
// what the build, the checks of a built and of a deployed site (web/tools), the page and the service worker share.
// Node runs it as it is (type stripping), so it imports nothing.

/** The list of a release's files, which the build writes. */
export const RELEASE_LIST_PATH = '/release.json';
/** The service worker: one name for every release, so that a browser that has it finds its next version. */
export const SERVICE_WORKER_PATH = '/sw.js';
/** The name of index.html's `<meta>` that holds the id of its release; empty in a page of no release (`vite dev`). */
export const RELEASE_META = 'losat-release';
/**
 * The format of release.json. A browser stays on its pinned release until that release's page has read the list of a
 * newer one, so this format cannot change for the pages already kept: they would never offer an update again.
 */
export const RELEASE_FORMAT = 1;
/**
 * The folder of the files that index.html itself names, its script and its style sheet (vite.config.ts puts them there).
 * _headers says nothing of their caching, so a browser asks the site for them at every visit. The host gives a missing file
 * the headers of its path: were they immutable, a browser that was once told "not found" would keep that answer, and no code
 * of LOSAT would run to ask again.
 */
export const ENTRY_FOLDER = '/entry/';
/** The folders of Vite's other files and of the engine modules, which _headers marks immutable (tests/unit/headers.test.ts compares the two). */
export const IMMUTABLE_FOLDERS: readonly string[] = ['/assets/', '/engine/'];
/** The folders whose files are named by their content: one name never means two contents. */
const CONTENT_NAMED_FOLDERS: readonly string[] = [ENTRY_FOLDER, ...IMMUTABLE_FOLDERS];

export interface ReleaseFile {
  /** The path on the site: "/assets/…", and "/" for index.html, as the host serves it. */
  readonly path: string;
  /** The SHA-256 of the file's bytes, 64 hex digits. */
  readonly sha256: string;
  /** The file's bytes (not those of a transfer that the host compresses). */
  readonly size: number;
}

/** A rule of the site's response headers (public/_headers): a path, or how it starts before a final "*", and the headers that such paths get. */
export type HeaderRule = readonly [pattern: string, headers: Readonly<Record<string, string>>];

export function matchesPattern(pattern: string, path: string): boolean {
  return pattern.endsWith('*') ? path.startsWith(pattern.slice(0, -1)) : path === pattern;
}

/**
 * The headers that `rules` give `path`: those of every rule that matches it. It reads the part of Cloudflare's rules that
 * a build may use (web/app/build/headers.ts, headerRuleErrors).
 */
export function headersOf(rules: Iterable<HeaderRule>, path: string): Record<string, string> {
  const headers: Record<string, string> = {};
  for (const [pattern, values] of rules) {
    if (matchesPattern(pattern, path)) Object.assign(headers, values);
  }
  return headers;
}

/** What /release.json holds: every file that a page of the release loads or links, and the headers that the site sends with them. */
export interface Release {
  readonly format: typeof RELEASE_FORMAT;
  /** 16 hex digits, which follow from `files` and `headers` (web/app/build/release-list.ts, releaseId). */
  readonly id: string;
  /** The version of the engine (LOSAT/Cargo.toml). */
  readonly version: string;
  /** Sorted by path, by code unit. */
  readonly files: readonly ReleaseFile[];
  /** The rules of the site's `_headers`: a kept file is answered with them, wherever its bytes came from. */
  readonly headers: readonly HeaderRule[];
}

/** Whether the file at `path` is named by its content; "/", the icons and the notices have one name in every release. */
export function isNamedByContent(path: string): boolean {
  return CONTENT_NAMED_FOLDERS.some((folder) => path.startsWith(folder));
}

function isFile(value: unknown): value is ReleaseFile {
  if (typeof value !== 'object' || value === null) return false;
  const { path, sha256, size } = value as Partial<Record<keyof ReleaseFile, unknown>>;
  return (
    typeof path === 'string' &&
    /^\/(?![/\\])/.test(path) &&
    typeof sha256 === 'string' &&
    /^[0-9a-f]{64}$/.test(sha256) &&
    Number.isSafeInteger(size) &&
    (size as number) >= 0
  );
}

function isHeaderRule(value: unknown): value is HeaderRule {
  if (!Array.isArray(value) || value.length !== 2) return false;
  const [pattern, headers] = value as readonly unknown[];
  return typeof pattern === 'string' && typeof headers === 'object' && headers !== null && Object.values(headers).every((each) => typeof each === 'string');
}

/** The release that `value`, the JSON of a release.json, lists; undefined when it is not one, as a login page of a network is not. */
export function parseRelease(value: unknown): Release | undefined {
  if (typeof value !== 'object' || value === null) return undefined;
  const { format, id, version, files, headers } = value as Partial<Record<keyof Release, unknown>>;
  if (format !== RELEASE_FORMAT || typeof version !== 'string') return undefined;
  if (typeof id !== 'string' || !/^[0-9a-f]{16}$/.test(id)) return undefined;
  if (!Array.isArray(files) || !files.every(isFile) || !files.some((file) => file.path === '/')) return undefined;
  if (!Array.isArray(headers) || !headers.every(isHeaderRule)) return undefined;
  return { format, id, version, files, headers };
}
