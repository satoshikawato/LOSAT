// The releases that this browser keeps, in Cache Storage (requirement REQ-17): one cache for each release, with every
// file of its release.json under the file's path, and a small cache that names the pinned release, the one that a visit
// opens. The page writes them; the service worker only reads them. The pin is not in localStorage, which a service
// worker cannot read.
import { RELEASE_LIST_PATH } from '../../domain/release';

const RELEASE_CACHE_PREFIX = 'losat-release-';
/** The cache of the pin, and the one entry in it: a response whose text is the id of the pinned release. */
export const PIN_CACHE = 'losat-pin';
export const PIN_PATH = '/pin';

export function releaseCacheName(id: string): string {
  return `${RELEASE_CACHE_PREFIX}${id}`;
}

/** The part of CacheStorage that reading the releases takes. */
export type CacheReader = Pick<CacheStorage, 'keys' | 'match'>;

/** The file at `path` in the cache `cacheName`. It opens no cache: `open` would make one that does not exist. */
function cachedIn(caches: CacheReader, cacheName: string, path: string): Promise<Response | undefined> {
  return caches.match(path, { cacheName, ignoreVary: true });
}

async function pinnedCache(caches: CacheReader): Promise<string | undefined> {
  const pin = await cachedIn(caches, PIN_CACHE, PIN_PATH);
  return pin === undefined ? undefined : releaseCacheName(await pin.text());
}

/**
 * The page of the pinned release; undefined without a pin, or when that release's cache is not complete. The cache's
 * copy of release.json is written after every other file and so marks it complete.
 */
export async function pinnedPage(caches: CacheReader): Promise<Response | undefined> {
  const cacheName = await pinnedCache(caches);
  if (cacheName === undefined || (await cachedIn(caches, cacheName, RELEASE_LIST_PATH)) === undefined) return undefined;
  return cachedIn(caches, cacheName, '/');
}

/** The file at `path` in a kept release: the pinned one first, then those that other tabs may still run. */
export async function releaseFile(caches: CacheReader, path: string): Promise<Response | undefined> {
  const pinned = await pinnedCache(caches);
  const others = (await caches.keys()).filter((name) => name.startsWith(RELEASE_CACHE_PREFIX) && name !== pinned);
  for (const cacheName of pinned === undefined ? others : [pinned, ...others]) {
    const file = await cachedIn(caches, cacheName, path);
    if (file !== undefined) return file;
  }
  return undefined;
}
