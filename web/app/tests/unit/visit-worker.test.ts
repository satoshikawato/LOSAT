// The visit counter (web/visit/worker.ts) with a fake `fetch`. This import also puts the Worker under the type check.
import { afterEach, describe, expect, it, vi } from 'vitest';
import worker, * as workerModule from '../../../visit/worker';
import type { VisitEnv } from '../../../visit/worker';
import { visitBody } from '../../src/domain/analytics';

const SITE = 'https://losat.example';
const RELEASE = '0123456789abcdef';
const CLIENT = '3f2b8c1e-5d4a-4b7c-9e1f-0a2b3c4d5e6f';
const SECRETS: VisitEnv = { GA4_MEASUREMENT_ID: 'G-TEST000000', GA4_API_SECRET: 'test-secret' };

interface Call {
  readonly response: Response;
  /** What the Worker sent, to the fake `fetch`. */
  readonly forwarded: Request[];
  /** What the Worker left to be done after its answer. */
  readonly pending: Promise<unknown>[];
}

/** The Worker's answer to a request of the site; `send` answers what the Worker sends. */
async function call(
  init: RequestInit,
  { env = SECRETS, path = '/api/visit', send = async () => new Response(null, { status: 204 }) }: { env?: VisitEnv; path?: string; send?: () => Promise<Response> } = {},
): Promise<Call> {
  const forwarded: Request[] = [];
  const pending: Promise<unknown>[] = [];
  vi.stubGlobal('fetch', (outgoing: Request) => {
    forwarded.push(outgoing);
    return send();
  });
  const response = await worker.fetch(new Request(`${SITE}${path}`, init), env, { waitUntil: (promise) => pending.push(promise) });
  await Promise.all(pending);
  return { response, forwarded, pending };
}

const headers = (extra: Record<string, string> = {}) => ({ Origin: SITE, 'Content-Type': 'application/json', ...extra });
const post = (body: BodyInit | null, extra: Record<string, string> = {}) => ({ method: 'POST', headers: headers(extra), body });

afterEach(() => {
  vi.unstubAllGlobals();
});

describe('the visit counter', () => {
  it('answers 204 to the exact event and forwards only its two IDs to the Measurement Protocol', async () => {
    const { response, forwarded, pending } = await call(
      post(visitBody(RELEASE, CLIENT), { Cookie: 'a=b', Referer: `${SITE}/?q=x`, 'User-Agent': 'probe', 'CF-Connecting-IP': '192.0.2.1' }),
    );
    expect(response.status).toBe(204);
    expect(response.headers.get('Cache-Control')).toBe('no-store');
    expect(forwarded).toHaveLength(1);
    // The answer does not wait for Google.
    expect(pending).toHaveLength(1);
    const outgoing = forwarded[0]!;
    expect(outgoing.method).toBe('POST');
    const url = new URL(outgoing.url);
    expect(`${url.origin}${url.pathname}`).toBe('https://www.google-analytics.com/mp/collect');
    expect(Object.fromEntries(url.searchParams)).toEqual({ measurement_id: 'G-TEST000000', api_secret: 'test-secret' });
    // Nothing of the visitor's request: the content type, and the Worker's address in place of the visitor's.
    expect(Object.fromEntries(outgoing.headers)).toEqual({ 'cf-connecting-ip': '2a06:98c0:3600::103', 'content-type': 'application/json' });
    expect(await outgoing.json()).toEqual({
      client_id: CLIENT,
      consent: { ad_user_data: 'DENIED', ad_personalization: 'DENIED' },
      events: [{ name: 'app_visit', params: { release_id: RELEASE } }],
    });
  });

  it('accepts a UTF-8 charset on the content type', async () => {
    const { response, forwarded } = await call(post(visitBody(RELEASE, CLIENT), { 'Content-Type': 'application/json; charset=UTF-8' }));
    expect(response.status).toBe(204);
    expect(forwarded).toHaveLength(1);
  });

  it('forwards nothing without both secrets, and still answers 204', async () => {
    for (const env of [{}, { GA4_MEASUREMENT_ID: 'G-TEST000000' }, { GA4_API_SECRET: 'test-secret' }, { GA4_MEASUREMENT_ID: '', GA4_API_SECRET: '' }]) {
      const { response, forwarded } = await call(post(visitBody(RELEASE, CLIENT)), { env });
      expect(response.status, JSON.stringify(env)).toBe(204);
      expect(forwarded).toEqual([]);
    }
  });

  it('answers 405 to other methods and forwards nothing', async () => {
    for (const method of ['GET', 'HEAD', 'PUT', 'DELETE', 'OPTIONS']) {
      const { response, forwarded } = await call({ method, headers: headers() });
      expect(response.status, method).toBe(405);
      expect(response.headers.get('Allow')).toBe('POST');
      expect(forwarded).toEqual([]);
    }
  });

  it('refuses another origin, no origin, another content type, and every body but the exact event, forwarding nothing', async () => {
    const exact = visitBody(RELEASE, CLIENT);
    const refused: [string, RequestInit][] = [
      ['another origin', post(exact, { Origin: 'https://evil.example' })],
      ['an origin of another scheme', post(exact, { Origin: 'http://losat.example' })],
      ['the null origin', post(exact, { Origin: 'null' })],
      ['no origin', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: exact }],
      ['text/plain', post(exact, { 'Content-Type': 'text/plain' })],
      ['a form', post(exact, { 'Content-Type': 'application/x-www-form-urlencoded' })],
      ['another charset', post(exact, { 'Content-Type': 'application/json; charset=latin1' })],
      ['no content type', { method: 'POST', headers: { Origin: SITE }, body: new Blob([exact]) }],
      ['no body', post(null)],
      ['an empty body', post('')],
      ['another key', post(`{"v":1,"release":"${RELEASE}","client":"${CLIENT}","name":"seq1"}`)],
      ['another version', post(`{"v":2,"release":"${RELEASE}","client":"${CLIENT}"}`)],
      ['a bad release ID', post(`{"v":1,"release":"../x","client":"${CLIENT}"}`)],
      ['an upper-case client ID', post(`{"v":1,"release":"${RELEASE}","client":"${CLIENT.toUpperCase()}"}`)],
      ['white space', post(`{ "v":1,"release":"${RELEASE}","client":"${CLIENT}"}`)],
      ['an upper-case release ID', post(`{"v":1,"release":"${RELEASE.toUpperCase()}","client":"${CLIENT}"}`)],
      ['a sequence for a release ID', post(`{"v":1,"release":"ACGT","client":"${CLIENT}"}`)],
      ['more than 512 bytes', post(`${exact}${' '.repeat(600)}`)],
      ['a declared length over 512', post(exact, { 'Content-Length': '513' })],
      ['bytes that are not UTF-8', post(new Uint8Array([0x7b, 0xff, 0x7d]))],
    ];
    for (const [what, init] of refused) {
      const { response, forwarded } = await call(init);
      expect(response.status, what).toBe(400);
      expect(forwarded, what).toEqual([]);
    }
  });

  it('a failing Measurement Protocol request changes nothing for the page', async () => {
    const { response, forwarded, pending } = await call(post(visitBody(RELEASE, CLIENT)), { send: () => Promise.reject(new Error('down')) });
    expect(response.status).toBe(204);
    expect(forwarded).toHaveLength(1);
    await expect(Promise.all(pending)).resolves.toEqual([undefined]);
  });

  it('answers 404 to any other path, and forwards nothing', async () => {
    for (const path of ['/', '/api/visit/', '/api/visits', '/api/other', '/release.json']) {
      const { response, forwarded } = await call(post(visitBody(RELEASE, CLIENT)), { path });
      expect(response.status, path).toBe(404);
      expect(forwarded, path).toEqual([]);
    }
  });

  it('reads the event, whatever the query of its URL', async () => {
    const { response, forwarded } = await call(post(visitBody(RELEASE, CLIENT)), { path: '/api/visit?x=1' });
    expect(response.status).toBe(204);
    expect(forwarded.map((outgoing) => outgoing.url)).toEqual(['https://www.google-analytics.com/mp/collect?measurement_id=G-TEST000000&api_secret=test-secret']);
  });

  // Cloudflare takes every export of a Worker's module for a handler; the runtime refused to start this Worker while the
  // module exported a string ("Incorrect type for map entry ...").
  it('has no export but its handler', () => {
    expect(Object.keys(workerModule)).toEqual(['default']);
  });
});
