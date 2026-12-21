// The visit counter: the Cloudflare Worker that takes LOSAT Web's one usage event (docs/web/analytics.md) and forwards it
// to Google Analytics (the GA4 Measurement Protocol). It is a Worker of its own on one route of the site (wrangler.json),
// deployed by .github/workflows/web-visit-deploy.yml; the site itself (web/deploy) has no code on the server, so a fault
// here can only stop the counting.
//
// It accepts only the exact event that the page sends, from a page of its own origin, and writes the event's two IDs and
// nothing of the visitor's request into what it forwards: no header, address, cookie or referrer. It keeps and logs
// nothing. Without the two secrets, which the maintainer sets in Cloudflare and never in the repository, it forwards
// nothing and still answers 204; wrangler.json does not declare them, because a declared secret that is not set stops a
// deployment.
//
// The default export must stay the only one: Cloudflare takes every export of this module for a handler, and the Worker does
// not start with one that is a string.
import { parseVisitBody, VISIT_BODY_MAX_BYTES, VISIT_PATH, type VisitEvent } from '../app/src/domain/analytics.ts';

/** The Worker's secrets; both are needed to forward. */
export interface VisitEnv {
  readonly GA4_MEASUREMENT_ID?: string;
  readonly GA4_API_SECRET?: string;
}

/** The part of a Worker's context that this Worker uses. */
export interface VisitContext {
  waitUntil(promise: Promise<unknown>): void;
}

const MEASUREMENT_PROTOCOL_URL = 'https://www.google-analytics.com/mp/collect';

/**
 * The address that Cloudflare itself gives for a Worker in place of a visitor's (its documentation of HTTP headers,
 * "CF-Connecting-IP in Worker subrequests"). That page does not say what a host outside Cloudflare gets in this header when
 * the Worker does not set it, only that the Worker can; so the Worker sets it, to keep the visitor's address from Google.
 * Whether that holds on Cloudflare is checked before the site asks anybody (docs/web/analytics.md, "The visitor's address").
 */
const WORKER_ADDRESS = '2a06:98c0:3600::103';

/** The headers of every answer (the site's `_headers` does not reach them): never cached, readable only by the site itself. */
const HEADERS = {
  'Cache-Control': 'no-store',
  'Cross-Origin-Resource-Policy': 'same-origin',
  'X-Content-Type-Options': 'nosniff',
} as const;

const answer = (status: number, extra: Record<string, string> = {}) => new Response(null, { status, headers: { ...HEADERS, ...extra } });

/** `application/json`, with at most a UTF-8 charset parameter. */
function isJson(contentType: string | null): boolean {
  if (contentType === null) return false;
  const [type, ...parameters] = contentType.split(';').map((part) => part.trim().toLowerCase());
  return type === 'application/json' && parameters.every((parameter) => parameter === 'charset=utf-8');
}

/** The body as UTF-8 text, or undefined when it is longer than the limit or not UTF-8. */
async function readBody(request: Request): Promise<string | undefined> {
  const declared = request.headers.get('Content-Length');
  if (declared !== null && !(Number(declared) <= VISIT_BODY_MAX_BYTES)) return undefined;
  if (request.body === null) return '';
  const reader = request.body.getReader();
  const bytes = new Uint8Array(VISIT_BODY_MAX_BYTES);
  let length = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    if (length + value.byteLength > VISIT_BODY_MAX_BYTES) {
      await reader.cancel();
      return undefined;
    }
    bytes.set(value, length);
    length += value.byteLength;
  }
  try {
    return new TextDecoder('utf-8', { fatal: true, ignoreBOM: true }).decode(bytes.subarray(0, length));
  } catch {
    return undefined;
  }
}

/** The Measurement Protocol request of an event: its IDs, no use for advertising, and nothing of the visitor's request. */
function measurementRequest(event: VisitEvent, measurementId: string, apiSecret: string): Request {
  const query = new URLSearchParams({ measurement_id: measurementId, api_secret: apiSecret });
  return new Request(`${MEASUREMENT_PROTOCOL_URL}?${query}`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json', 'CF-Connecting-IP': WORKER_ADDRESS },
    body: JSON.stringify({
      client_id: event.client,
      consent: { ad_user_data: 'DENIED', ad_personalization: 'DENIED' },
      events: [{ name: 'app_visit', params: { release_id: event.release } }],
    }),
  });
}

/** Checks a request and forwards its event. */
async function handleVisit(request: Request, env: VisitEnv, context: VisitContext): Promise<Response> {
  const { origin, pathname } = new URL(request.url);
  if (pathname !== VISIT_PATH) return answer(404);
  if (request.method !== 'POST') return answer(405, { Allow: 'POST' });
  if (request.headers.get('Origin') !== origin) return answer(400);
  if (!isJson(request.headers.get('Content-Type'))) return answer(400);
  const text = await readBody(request);
  const event = text === undefined ? undefined : parseVisitBody(text);
  if (event === undefined) return answer(400);
  const { GA4_MEASUREMENT_ID: measurementId = '', GA4_API_SECRET: apiSecret = '' } = env;
  if (measurementId !== '' && apiSecret !== '') {
    // After the answer; a failure is dropped (no retry, no report).
    context.waitUntil(
      fetch(measurementRequest(event, measurementId, apiSecret)).then(
        () => undefined,
        () => undefined,
      ),
    );
  }
  return answer(204);
}

export default { fetch: handleVisit };
