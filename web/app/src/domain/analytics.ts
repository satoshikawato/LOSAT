// Usage statistics (docs/web/analytics.md): the one event that LOSAT Web sends after consent, and the choice that the
// browser keeps. The page posts the event to its own site, where the visit counter (web/visit/worker.ts) forwards it to
// Google Analytics (the GA4 Measurement Protocol); no page loads a Google script. The event says only that LOSAT Web was opened
// and which release; it never holds research data. The build, the tools of web/tools and the visit counter read this
// module too, as Node runs it.
import { RELEASE_ID_PATTERN } from './release.ts';

/** The path of the site that takes the event: the only one that the visit counter answers. */
export const VISIT_PATH = '/api/visit';
/** The name of index.html's `<meta>` that holds VISIT_PATH, in a build that measures; any other build has no such tag. */
export const ANALYTICS_META = 'losat-analytics';

/** A random client ID, in the form that the Measurement Protocol asks for: two positive numbers joined by a period. */
const CLIENT_ID_PATTERN = /^[1-9][0-9]{0,9}\.[1-9][0-9]{0,9}$/;

/** The client ID of two random 32-bit numbers: each gives a number from 1 to 2^31, and nothing else goes into it. */
export function clientIdOf(random: Uint32Array): string {
  return Array.from(random, (value) => (value >>> 1) + 1).join('.');
}

/** The largest body that the Worker reads, in bytes; the event is under 70. */
export const VISIT_BODY_MAX_BYTES = 512;

/** The event: `{"v":1,"release":<release ID>,"client":<client ID>}`. */
export interface VisitEvent {
  readonly v: 1;
  readonly release: string;
  readonly client: string;
}

/** The body of the event, exactly as the page sends it; throws on an ID that does not match its pattern. */
export function visitBody(release: string, client: string): string {
  if (!RELEASE_ID_PATTERN.test(release)) throw new Error('visit: the release ID is not valid');
  if (!CLIENT_ID_PATTERN.test(client)) throw new Error('visit: the client ID is not valid');
  return JSON.stringify({ v: 1, release, client });
}

/**
 * Reads a body that the Worker received. Only the exact text that `visitBody` writes is an event: other keys, other
 * values, white space, duplicate keys or a different key order are not, so nothing but the two IDs can pass through.
 */
export function parseVisitBody(text: string): VisitEvent | undefined {
  let value: unknown;
  try {
    value = JSON.parse(text);
  } catch {
    return undefined;
  }
  if (typeof value !== 'object' || value === null || Array.isArray(value)) return undefined;
  const { release, client } = value as Record<string, unknown>;
  if (typeof release !== 'string' || typeof client !== 'string') return undefined;
  let canonical: string;
  try {
    canonical = visitBody(release, client);
  } catch {
    return undefined;
  }
  return canonical === text ? Object.freeze({ v: 1, release, client }) : undefined;
}

/** The choice that the browser keeps: consent with the client ID made at consent, or none. */
export type AnalyticsChoice = { readonly consent: 'granted'; readonly client: string } | { readonly consent: 'denied' };

/** The stored form of a choice. */
export function serializeAnalyticsChoice(choice: AnalyticsChoice): string {
  return JSON.stringify(choice.consent === 'granted' ? { v: 1, consent: 'granted', client: choice.client } : { v: 1, consent: 'denied' });
}

/** Reads a stored choice; undefined for none or anything else (the page then asks again). */
export function parseAnalyticsChoice(text: string | null): AnalyticsChoice | undefined {
  if (text === null) return undefined;
  let value: unknown;
  try {
    value = JSON.parse(text);
  } catch {
    return undefined;
  }
  if (typeof value !== 'object' || value === null || Array.isArray(value)) return undefined;
  const stored = value as Record<string, unknown>;
  if (stored['v'] !== 1) return undefined;
  if (stored['consent'] === 'denied') return Object.freeze({ consent: 'denied' });
  if (stored['consent'] === 'granted' && typeof stored['client'] === 'string' && CLIENT_ID_PATTERN.test(stored['client'])) {
    return Object.freeze({ consent: 'granted', client: stored['client'] });
  }
  return undefined;
}
