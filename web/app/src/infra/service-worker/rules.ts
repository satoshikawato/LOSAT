// Which cache answers a request of the site (requirement REQ-17). The service worker does nothing else: the page
// downloads a release, checks it, pins it and deletes the old ones.
import { RELEASE_LIST_PATH, SERVICE_WORKER_PATH } from '../../domain/release';
import { PIN_PATH, pinnedPage, pinnedRelease, releaseFile, type CacheReader } from './release-caches';

/** What the rules read of a request. */
export type AskedRequest = Pick<Request, 'method' | 'url' | 'mode' | 'cache'>;

/**
 * What answers a request: the network alone, the page of the pinned release, the id of the pinned release, or a kept
 * release's file at `path`.
 */
export type Rule =
  | { readonly from: 'network' }
  | { readonly from: 'pinned page' }
  | { readonly from: 'pin' }
  | { readonly from: 'releases'; readonly path: string };

const NETWORK: Rule = { from: 'network' };

/** The rule of a request of a page of `origin`. */
export function ruleOf(request: AskedRequest, origin: string): Rule {
  const url = new URL(request.url);
  if (request.method !== 'GET' || url.origin !== origin) return NETWORK;
  // The newest release, and the worker's own next version.
  if (url.pathname === RELEASE_LIST_PATH || url.pathname === SERVICE_WORKER_PATH) return NETWORK;
  // The page asks whether this worker finds what the page kept (infra/browser/release-store.ts, `workerFindsPin`).
  if (url.pathname === PIN_PATH) return { from: 'pin' };
  // A request that asks for no stored answer: so the page downloads the files of another release under names that this
  // one has too (icons, notices).
  if (request.cache === 'no-store' || request.cache === 'reload') return NETWORK;
  if (request.mode === 'navigate' && url.pathname === '/') return { from: 'pinned page' };
  return { from: 'releases', path: url.pathname };
}

/** The kept answer of a rule; undefined when no release has it, which leaves the request to the network. */
export async function keptAnswer(rule: Rule, caches: CacheReader): Promise<Response | undefined> {
  if (rule.from === 'network') return undefined;
  // Without a pinned release an empty answer: the site has none.
  if (rule.from === 'pin') return new Response(await pinnedRelease(caches));
  return rule.from === 'pinned page' ? pinnedPage(caches) : releaseFile(caches, rule.path);
}
