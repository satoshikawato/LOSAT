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
/** The id of a release: 16 hex digits (`Release.id`). */
export const RELEASE_ID_PATTERN = /^[0-9a-f]{16}$/;
/** The format of release.json. */
export const RELEASE_FORMAT = 1;

export interface ReleaseFile {
  /** The path on the site: "/assets/…", and "/" for index.html, as the host serves it. */
  readonly path: string;
  /** The SHA-256 of the file's bytes, 64 hex digits. */
  readonly sha256: string;
  /** The file's bytes (not those of a transfer that the host compresses). */
  readonly size: number;
}

/** What /release.json holds: every file that a page of the release loads or links. */
export interface Release {
  readonly format: typeof RELEASE_FORMAT;
  /** 16 hex digits, which follow from `files` (web/app/build/release-list.ts, releaseId). */
  readonly id: string;
  /** The version of the engine (LOSAT/Cargo.toml). */
  readonly version: string;
  /** Sorted by path, by code unit. */
  readonly files: readonly ReleaseFile[];
}
