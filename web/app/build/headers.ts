// Reads the Cloudflare `_headers` file so that the Vite servers and the tests use the
// same response headers as the deployed site (one source of truth).
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { headersOf, matchesPattern, type HeaderRule } from '../src/domain/release.ts';

export const HEADERS_FILE = fileURLToPath(new URL('../public/_headers', import.meta.url));

/** Parses the rules of a Cloudflare `_headers` file into `path pattern -> headers`. */
export function parseHeadersFile(text: string): Map<string, Record<string, string>> {
  const rules = new Map<string, Record<string, string>>();
  let current: Record<string, string> | undefined;
  for (const line of text.split(/\r?\n/)) {
    if (line.trim() === '' || line.trimStart().startsWith('#')) continue;
    if (!/^\s/.test(line)) {
      const pattern = line.trim();
      if (rules.has(pattern)) {
        throw new Error(`duplicate _headers path rule: ${pattern}`);
      }
      current = {};
      rules.set(pattern, current);
      continue;
    }
    const separator = line.indexOf(':');
    if (current === undefined || separator < 0) {
      throw new Error(`malformed _headers line: ${line}`);
    }
    const name = line.slice(0, separator).trim();
    if (Object.keys(current).some((other) => sameHeader(other, name))) throw new Error(`duplicate _headers header in one rule: ${name}`);
    current[name] = line.slice(separator + 1).trim();
  }
  return rules;
}

function sameHeader(a: string, b: string): boolean {
  return a.toLowerCase() === b.toLowerCase();
}

/** Whether some path matches both patterns: one of them then matches how the other starts. */
function overlap(a: string, b: string): boolean {
  return matchesPattern(a, b.replace(/\*$/, '')) || matchesPattern(b, a.replace(/\*$/, ''));
}

/**
 * What of `rules` Cloudflare reads in another way than `headersOf` (nothing: []): a host, a ":placeholder" or a "*"
 * before the end of a pattern, and a header that two rules give one path, whose values Cloudflare joins. A page that a
 * browser keeps reads the rules of every later release with the `headersOf` that it has, so `headersOf` cannot learn them.
 */
export function headerRuleErrors(rules: readonly HeaderRule[]): string[] {
  const errors = rules
    .filter(([pattern]) => !/^\/[^:*]*\*?$/.test(pattern))
    .map(([pattern]) => `_headers has the rule ${pattern}, but a kept page reads only a path, or the start of one before a final "*"`);
  rules.forEach(([pattern, headers], i) => {
    for (const [other, others] of rules.slice(i + 1).filter(([each]) => overlap(pattern, each))) {
      const twice = Object.keys(headers).filter((name) => Object.keys(others).some((each) => sameHeader(name, each)));
      errors.push(...twice.map((name) => `_headers gives ${name} in the rules ${pattern} and ${other}, which match the same paths`));
    }
  });
  return errors;
}

/**
 * How many seconds a browser may keep an answer with this Cache-Control before it asks the site again: Infinity for an
 * immutable one, undefined where it does not say (the browser then decides).
 */
export function keptSeconds(caching: string): number | undefined {
  if (/\bimmutable\b/i.test(caching)) return Infinity;
  if (/\bno-(?:cache|store)\b/i.test(caching)) return 0;
  const seconds = /(?:^|[\s,])max-age=(\d+)/i.exec(caching)?.[1];
  return seconds === undefined ? undefined : Number(seconds);
}

/**
 * The longest time for any file but the engine's: a "not found" gets the headers of its path, so a browser keeps it as long
 * as the file. Only the engine's loader asks past a kept one.
 */
export const KEPT_AT_MOST_SECONDS = 7 * 24 * 60 * 60;
/**
 * The shortest time for a file of /assets/: a tab that has lost its connection, or whose release is no longer the site's,
 * starts its workers from the HTTP cache.
 */
const ASSETS_KEPT_AT_LEAST_SECONDS = 24 * 60 * 60;

/** Whether this Cache-Control lets a browser keep a file of /assets/ long enough, and not too long. */
export function assetsCachingHolds(caching: string): boolean {
  const seconds = keptSeconds(caching);
  return seconds !== undefined && seconds >= ASSETS_KEPT_AT_LEAST_SECONDS && seconds <= KEPT_AT_MOST_SECONDS;
}

/** Headers that apply to every path (`/*`). */
export function siteHeaders(): Record<string, string> {
  const headers = parseHeadersFile(readFileSync(HEADERS_FILE, 'utf8')).get('/*');
  if (headers === undefined) throw new Error('_headers has no "/*" rule');
  return headers;
}

/** The headers of one site path (`headersOf`), by `rules` or else by public/_headers. */
export function pathHeaders(
  path: string,
  rules: Map<string, Record<string, string>> = parseHeadersFile(readFileSync(HEADERS_FILE, 'utf8')),
): Record<string, string> {
  return headersOf(rules, path);
}
