// The releases that this browser keeps, in Cache Storage (requirement REQ-17): one cache for each release, with every
// file of its release.json under the file's path, and a small cache that names the pinned release, the one that a visit
// opens. The page writes them; the service worker only reads them. The pin is not in localStorage, which a service
// worker cannot read.
import { RELEASE_LIST_PATH } from '../../domain/release';

const RELEASE_CACHE_PREFIX = 'losat-release-';
/**
 * The cache of the pin, and the one entry in it: a response whose text is the id of the pinned release (`newPin`). The page
 * asks the service worker for the same path (rules.ts).
 */
export const PIN_CACHE = 'losat-pin';
export const PIN_PATH = '/pin';
/** The header of that response with the time at which the release was pinned, and so the one before it no longer was: ms since 1970. */
export const PINNED_AT = 'Losat-Pinned-At';

export function releaseCacheName(id: string): string {
  return `${RELEASE_CACHE_PREFIX}${id}`;
}

/** The part of CacheStorage that reading the releases takes. */
export type CacheReader = Pick<CacheStorage, 'keys' | 'match'>;

/** The file at `path` in the cache `cacheName`. It opens no cache: `open` would make one that does not exist. */
function cachedIn(caches: CacheReader, cacheName: string, path: string): Promise<Response | undefined> {
  return caches.match(path, { cacheName, ignoreVary: true });
}

/** The file at `path` that this browser keeps of the release `id`. */
export function keptFile(caches: CacheReader, id: string, path: string): Promise<Response | undefined> {
  return cachedIn(caches, releaseCacheName(id), path);
}

/** The ids of the releases that this browser keeps, whole or not. */
export async function keptReleases(caches: CacheReader): Promise<string[]> {
  return (await caches.keys()).filter((name) => name.startsWith(RELEASE_CACHE_PREFIX)).map((name) => name.slice(RELEASE_CACHE_PREFIX.length));
}

/** The kept release.json of the release `id`, which is written after every other file and so marks it whole. */
export function keptList(caches: CacheReader, id: string): Promise<Response | undefined> {
  return keptFile(caches, id, RELEASE_LIST_PATH);
}

export interface Pin {
  readonly id: string;
  /** NaN when it is not known. */
  readonly at: number;
}

/** The entry of the pin's cache that pins the release `id` at the time `at`. */
export function newPin({ id, at }: Pin): Response {
  return new Response(id, { headers: { [PINNED_AT]: String(at) } });
}

/** The pin, also to a release that is not kept whole. */
export async function readPin(caches: CacheReader): Promise<Pin | undefined> {
  const entry = await cachedIn(caches, PIN_CACHE, PIN_PATH);
  return entry === undefined ? undefined : { id: await entry.text(), at: Number.parseInt(entry.headers.get(PINNED_AT) ?? '', 10) };
}

/** The id of the pinned release; undefined without a pin, or when that release is not kept whole. */
export async function pinnedRelease(caches: CacheReader): Promise<string | undefined> {
  const id = (await readPin(caches))?.id;
  return id === undefined || (await keptList(caches, id)) === undefined ? undefined : id;
}

/** The page of the pinned release, if that is kept whole. */
export async function pinnedPage(caches: CacheReader): Promise<Response | undefined> {
  const id = await pinnedRelease(caches);
  return id === undefined ? undefined : keptFile(caches, id, '/');
}

/** The file at `path` in a kept release: the pinned one first, then those that other tabs may still run. */
export async function releaseFile(caches: CacheReader, path: string): Promise<Response | undefined> {
  const pinned = (await readPin(caches))?.id;
  const others = (await keptReleases(caches)).filter((id) => id !== pinned);
  for (const id of pinned === undefined ? others : [pinned, ...others]) {
    const file = await keptFile(caches, id, path);
    if (file !== undefined) return file;
  }
  return undefined;
}
