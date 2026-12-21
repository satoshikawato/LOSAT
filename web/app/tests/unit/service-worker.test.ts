// The service worker (src/infra/service-worker/; requirement REQ-17): which cache answers a request, and /sw.js as the
// build makes it, run as a classic script.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { createContext, runInContext } from 'node:vm';
import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { PIN_CACHE, PIN_PATH, releaseCacheName, type CacheReader } from '../../src/infra/service-worker/release-caches';
import { keptAnswer, ruleOf, type AskedRequest } from '../../src/infra/service-worker/rules';
import { buildSite, removeFolders } from './support/release-site';

const ORIGIN = 'https://losat.example';

/** Cache Storage that holds `stored` (cache name: path: text) in the order given, and what was asked of it. */
function fakeCaches(stored: Readonly<Record<string, Readonly<Record<string, string>>>>) {
  const asked: string[] = [];
  const caches: CacheReader = {
    keys: () => Promise.resolve(Object.keys(stored)),
    match: (request, options) => {
      const [name, path] = [options?.cacheName ?? '', String(request)];
      asked.push(`${name} ${path}`);
      const text = stored[name]?.[path];
      return Promise.resolve(text === undefined ? undefined : new Response(text));
    },
  };
  return { caches, asked };
}

const [A, B] = [releaseCacheName('a'.repeat(16)), releaseCacheName('b'.repeat(16))];
const PIN_A = { [PIN_CACHE]: { [PIN_PATH]: 'a'.repeat(16) } };
const PIN_B = { [PIN_CACHE]: { [PIN_PATH]: 'b'.repeat(16) } };
/** The caches of two complete releases, which share one file and differ in another. */
const TWO = {
  [A]: { '/release.json': '{}', '/': 'page a', '/icon.svg': 'icon a', '/assets/shared.js': 'shared', '/assets/a.js': 'a' },
  [B]: { '/release.json': '{}', '/': 'page b', '/icon.svg': 'icon b', '/assets/shared.js': 'shared', '/assets/b.js': 'b' },
};

function request(path: string, more: Partial<AskedRequest> = {}): AskedRequest {
  return { method: 'GET', url: new URL(path, ORIGIN).href, mode: 'cors', cache: 'default', ...more };
}

const visit = (path: string): AskedRequest => request(path, { mode: 'navigate' });

describe('ruleOf', () => {
  it.each<[string, AskedRequest]>([
    ['the list of the newest release', request('/release.json')],
    ['a visit of the list', visit('/release.json')],
    ['the service worker', request('/sw.js?x=1')],
    ['another origin', request('https://eutils.ncbi.nlm.nih.gov/assets/a.js')],
    ['a visit of another origin', visit('https://example.org/')],
    ['another port', request('https://losat.example:8443/')],
    ['another method', request('/', { method: 'HEAD' })],
    ['a post', request('/', { method: 'POST' })],
    ['a request past every cache', request('/icon.svg', { cache: 'no-store' })],
    ['a reload of the page past every cache', request('/', { mode: 'navigate', cache: 'reload' })],
  ])('leaves to the network %s', (_, asked) => {
    expect(ruleOf(asked, ORIGIN)).toEqual({ from: 'network' });
  });

  it('answers a visit of the page with that of the pinned release', () => {
    for (const path of ['/', '/?a=1', '/#results']) expect(ruleOf(visit(path), ORIGIN)).toEqual({ from: 'pinned page' });
  });

  it('answers another file from the releases, by its path', () => {
    expect(ruleOf(request('/assets/a.js?x=1'), ORIGIN)).toEqual({ from: 'releases', path: '/assets/a.js' });
    expect(ruleOf(request('/icons/a%20b.svg', { mode: 'no-cors' }), ORIGIN)).toEqual({ from: 'releases', path: '/icons/a%20b.svg' });
    // A user that opens a licence, and a page's own request of "/", which is no visit.
    expect(ruleOf(visit('/LICENSE.txt'), ORIGIN)).toEqual({ from: 'releases', path: '/LICENSE.txt' });
    expect(ruleOf(request('/'), ORIGIN)).toEqual({ from: 'releases', path: '/' });
  });
});

describe('keptAnswer', () => {
  async function answer(asked: AskedRequest, stored: Parameters<typeof fakeCaches>[0]): Promise<string | undefined> {
    return (await keptAnswer(ruleOf(asked, ORIGIN), fakeCaches(stored).caches))?.text();
  }

  it('gives a visit the page of the pinned release, whichever was kept first', async () => {
    expect(await answer(visit('/'), { ...TWO, ...PIN_A })).toBe('page a');
    expect(await answer(visit('/'), { ...TWO, ...PIN_B })).toBe('page b');
  });

  it('leaves a visit to the network without a pin, without the pinned release, and while that is not complete', async () => {
    expect(await answer(visit('/'), {})).toBeUndefined();
    expect(await answer(visit('/'), TWO)).toBeUndefined();
    expect(await answer(visit('/'), { [B]: TWO[B]!, ...PIN_A })).toBeUndefined();
    expect(await answer(visit('/'), { ...TWO, [A]: { '/': 'page a' }, ...PIN_A })).toBeUndefined();
    expect(await answer(visit('/'), { ...TWO, [A]: { '/release.json': '{}' }, ...PIN_A })).toBeUndefined();
  });

  it('tells the page which pinned release it finds, also past the HTTP cache, and nothing when it finds none', async () => {
    const pin = request(PIN_PATH, { cache: 'no-store' });
    expect(ruleOf(pin, ORIGIN)).toEqual({ from: 'pin' });
    expect(await answer(pin, { ...TWO, ...PIN_B })).toBe('b'.repeat(16));
    expect(await answer(pin, TWO)).toBe('');
    expect(await answer(pin, { [B]: TWO[B]!, ...PIN_A })).toBe('');
  });

  it('gives a file of the pinned release first, else that of another release, which another tab may still run', async () => {
    expect(await answer(request('/icon.svg'), { ...TWO, ...PIN_B })).toBe('icon b');
    expect(await answer(request('/assets/a.js'), { ...TWO, ...PIN_B })).toBe('a');
    expect(await answer(request('/assets/b.js'), TWO)).toBe('b');
    expect(await answer(request('/assets/none.js'), { ...TWO, ...PIN_B })).toBeUndefined();
  });

  it('looks into no cache that is not a release', async () => {
    const { caches, asked } = fakeCaches({ other: { '/icon.svg': 'other' }, ...PIN_A });
    expect(await keptAnswer(ruleOf(request('/icon.svg'), ORIGIN), caches)).toBeUndefined();
    expect(asked.filter((entry) => entry.startsWith('other '))).toEqual([]);
  });

  it('asks nothing of the caches for a request of the network', async () => {
    const { caches, asked } = fakeCaches({ ...TWO, ...PIN_A });
    expect(await keptAnswer(ruleOf(request('/release.json'), ORIGIN), caches)).toBeUndefined();
    expect(asked).toEqual([]);
  });
});

describe('/sw.js', () => {
  let script = '';
  beforeAll(async () => {
    script = readFileSync(join(await buildSite(), 'sw.js'), 'utf8');
  }, 60_000);
  afterEach(removeFolders);

  /** Runs sw.js with the caches given; what its listeners do with an event. */
  function start(caches: CacheReader) {
    const listeners = new Map<string, (event: unknown) => void>();
    const network: string[] = [];
    let claimed = 0;
    const scope: Record<string, unknown> = {
      location: { origin: ORIGIN },
      caches,
      clients: { claim: () => Promise.resolve(void (claimed += 1)) },
      addEventListener: (type: string, listener: (event: unknown) => void) => listeners.set(type, listener),
      fetch: (asked: AskedRequest) => {
        network.push(asked.url);
        return Promise.resolve(new Response('network'));
      },
      URL,
    };
    scope['self'] = scope;
    runInContext(script, createContext(scope));
    return {
      listeners: [...listeners.keys()].sort(),
      network,
      claimed: () => claimed,
      /** The text of the answer to a request; undefined when the worker leaves it to the browser. */
      async ask(asked: AskedRequest): Promise<string | undefined> {
        let answer: Promise<Response> | undefined;
        listeners.get('fetch')!({ request: asked, respondWith: (given: Promise<Response>) => void (answer = given) });
        return (await answer)?.text();
      },
      async activate(): Promise<void> {
        const work: Promise<unknown>[] = [];
        listeners.get('activate')!({ waitUntil: (given: Promise<unknown>) => void work.push(given) });
        await Promise.all(work);
      },
    };
  }

  it('answers from the pinned release, from the network what no release has, and leaves the rest to the browser', async () => {
    const worker = start(fakeCaches({ ...TWO, ...PIN_A }).caches);
    expect(await worker.ask(visit('/'))).toBe('page a');
    expect(await worker.ask(request('/assets/b.js'))).toBe('b');
    expect(worker.network).toEqual([]);
    expect(await worker.ask(request('/assets/none.js'))).toBe('network');
    expect(worker.network).toEqual([`${ORIGIN}/assets/none.js`]);
    expect(await worker.ask(request('/release.json'))).toBeUndefined();
    expect(await worker.ask(request('https://www.ebi.ac.uk/x'))).toBeUndefined();
    expect(worker.network).toHaveLength(1);
  });

  it('opens the site from the network when the browser refuses the storage', async () => {
    const refuse = () => Promise.reject(new DOMException('refused', 'SecurityError'));
    expect(await start({ keys: refuse, match: refuse }).ask(visit('/'))).toBe('network');
  });

  it('claims the open pages when it starts to serve, and does not skip the wait for the old worker', async () => {
    const worker = start(fakeCaches({}).caches);
    expect(worker.listeners).toEqual(['activate', 'fetch']);
    await worker.activate();
    expect(worker.claimed()).toBe(1);
    expect(script).not.toContain('skipWaiting');
  });
});
