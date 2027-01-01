import { readdirSync, readFileSync, statSync } from 'node:fs';
import { join, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import { assetsCachingHolds, headerRuleErrors, HEADERS_FILE, keptSeconds, parseHeadersFile, pathHeaders, siteHeaders } from '../../build/headers';
import { CONTENT_NAMED_FOLDERS, ENTRY_FOLDER } from '../../src/domain/release';

const PUBLIC_DIR = fileURLToPath(new URL('../../public/', import.meta.url));

describe('_headers', () => {
  it('enables cross-origin isolation for every path', () => {
    const headers = siteHeaders();
    expect(headers['Cross-Origin-Opener-Policy']).toBe('same-origin');
    expect(headers['Cross-Origin-Embedder-Policy']).toBe('require-corp');
    expect(headers['Cross-Origin-Resource-Policy']).toBe('same-origin');
  });

  it('limits every fetch to the site itself, the fetch hosts (docs/web/fetch_design.md) and Google Analytics (docs/web/analytics.md), and allows Wasm compilation', () => {
    const csp = siteHeaders()['Content-Security-Policy'] ?? '';
    for (const directive of [
      "default-src 'self'",
      "script-src 'self' 'wasm-unsafe-eval' https://*.googletagmanager.com;",
      "worker-src 'self'",
      "connect-src 'self' https://eutils.ncbi.nlm.nih.gov https://ftp.ncbi.nlm.nih.gov https://www.ebi.ac.uk https://rest.uniprot.org https://ngdc.cncb.ac.cn https://*.google-analytics.com https://*.analytics.google.com https://*.googletagmanager.com;",
      "img-src 'self' https://*.google-analytics.com https://*.googletagmanager.com;",
      "object-src 'none'",
      "base-uri 'none'",
      "form-action 'none'",
      "frame-ancestors 'none'",
    ]) {
      expect(csp).toContain(directive);
    }
  });

  it('disables unused browser device and payment features via Permissions-Policy', () => {
    expect(siteHeaders()['Permissions-Policy']).toBe(
      'camera=(), microphone=(), geolocation=(), payment=(), usb=()',
    );
  });

  it('lets browsers keep the engine modules for good and what Vite writes into assets/ for a week, and nothing else', () => {
    for (const [path, caching] of [
      ['/engine/losat-web-threads-0123456789abcdef.wasm.gzip', 'public, max-age=31536000, immutable'],
      ['/assets/ResultsPanel-01234567.js', 'public, max-age=604800'],
      ['/assets/inter-latin-400-normal-01234567.woff2', 'public, max-age=604800'],
    ] as const) {
      const headers = pathHeaders(path);
      expect(headers['Cache-Control']).toBe(caching);
      expect(headers['Cross-Origin-Embedder-Policy']).toBe('require-corp');
    }

    // /release.json and /sw.js show a new release: a browser must ask again for them at every use, as Cloudflare says
    // of a file that no rule names. So must it for the script and the style sheet of index.html (ENTRY_FOLDER says why).
    for (const path of [`${ENTRY_FOLDER}index-01234567.js`, `${ENTRY_FOLDER}index-01234567.css`, '/index.html', '/manifest.webmanifest', '/THIRD_PARTY_LICENSES_FONTS.txt', '/release.json', '/sw.js']) {
      const headers = pathHeaders(path);
      expect(headers['Cache-Control']).toBeUndefined();
      expect(headers['Cross-Origin-Embedder-Policy']).toBe('require-corp');
    }
  });

  it('makes a browser ask again for the page at every use, and has Cloudflare send it as it was built', () => {
    expect(pathHeaders('/')['Cache-Control']).toBe('public, max-age=0, must-revalidate, no-transform');
    expect(pathHeaders('/')['Cross-Origin-Embedder-Policy']).toBe('require-corp');
  });

  it('lets browsers keep exactly the folders whose files the page takes as named by their content (a kept release), but that of the files that index.html names', () => {
    const kept = [...parseHeadersFile(readFileSync(HEADERS_FILE, 'utf8'))].filter(([, values]) => values['Cache-Control'] !== undefined && keptSeconds(values['Cache-Control']) !== 0).map(([pattern]) => pattern);
    expect(kept).toEqual(CONTENT_NAMED_FOLDERS.filter((folder) => folder !== ENTRY_FOLDER).map((folder) => `${folder}*`));
  });

  it('reads how long a browser may keep a file, and wants a day to a week for assets/', () => {
    for (const [caching, seconds, holds] of [
      ['public, max-age=604800', 604800, true],
      ['Max-Age=86400', 86400, true],
      ['public, max-age=86399', 86399, false],
      ['public, max-age=604801', 604801, false],
      ['public, max-age=604800, immutable', Infinity, false],
      ['public, max-age=0, must-revalidate', 0, false],
      ['no-cache, max-age=604800', 0, false],
      ['no-store', 0, false],
      ['public, s-maxage=604800', undefined, false],
      ['', undefined, false],
    ] as const) {
      expect([keptSeconds(caching), assetsCachingHolds(caching)], caching).toEqual([seconds, holds]);
    }
  });

  // Record DW-58 (docs/losat_web_gui_plan.md): an engine file is gzip data that the loader decompresses (instance.ts,
  // loadReactor); with Content-Encoding the browser would decompress it first, and the loader would refuse it.
  it('marks no path Content-Encoding, the engine files included', () => {
    for (const [pattern, values] of parseHeadersFile(readFileSync(HEADERS_FILE, 'utf8'))) {
      expect(Object.keys(values).map((name) => name.toLowerCase()), pattern).not.toContain('content-encoding');
    }
  });

  // The engine files' names end in `.gzip` (engineFile, web/packages/losat/build/reactors.ts), which Cloudflare gives no
  // type; this rule is the one owner of their type, in every server that reads it (vite.config.ts, the E2E harness).
  it('types the engine files as gzip data and llms.txt as UTF-8, and nothing else', () => {
    expect(pathHeaders('/engine/losat-web-serial-0123456789abcdef.wasm.gzip')['Content-Type']).toBe('application/gzip');
    expect(pathHeaders('/llms.txt')['Content-Type']).toBe('text/plain; charset=utf-8');
    for (const path of ['/', '/index.html', '/entry/index-01234567.js', '/LICENSE.txt']) {
      expect(pathHeaders(path)['Content-Type'], path).toBeUndefined();
    }
  });

  it('lets browsers keep no file of public/: the build copies them under the same names, so a changed file keeps its URL', () => {
    const files = readdirSync(PUBLIC_DIR, { recursive: true, encoding: 'utf8' })
      .filter((name) => statSync(join(PUBLIC_DIR, name)).isFile())
      .map((name) => `/${name.split(sep).join('/')}`);
    expect(files).toContain('/manifest.webmanifest');
    for (const path of files) {
      expect(pathHeaders(path)['Cache-Control'], path).toBeUndefined();
    }
  });

  it('applies every rule that matches a path: exact paths and prefixes before a final *', () => {
    const rules = parseHeadersFile('/*\n  A: 1\n/x\n  B: 2\n/y/*\n  C: 3\n');
    expect(pathHeaders('/x', rules)).toEqual({ A: '1', B: '2' });
    expect(pathHeaders('/x/z', rules)).toEqual({ A: '1' });
    expect(pathHeaders('/y/z', rules)).toEqual({ A: '1', C: '3' });
  });

  it('finds the rules that Cloudflare reads in another way: a host, a placeholder, a * inside', () => {
    const errorsOf = (...patterns: string[]) => headerRuleErrors(patterns.map((pattern) => [pattern, {}]));
    expect(errorsOf('/*', '/x', '/x/*', '/x*')).toEqual([]);
    for (const pattern of ['https://losat.example/*', '/:page', '/x/*/y', '/x/**']) expect(errorsOf(pattern), pattern).toHaveLength(1);
  });

  it.each<[string, string, boolean]>([
    ['/*', '/x', true],
    ['/x/*', '/*', true],
    ['/x', '/x*', true],
    ['/x', '/y', false],
    ['/x/*', '/y/*', false],
    ['/x', '/x/*', false],
    ['/xy', '/x', false],
  ])('finds a header that two rules give one path, whose values Cloudflare joins: %s and %s', (one, other, same) => {
    const errors = headerRuleErrors([[one, { A: '1', B: '1' }], [other, { a: '2', C: '1' }]]);
    expect(errors).toEqual(same ? [`_headers gives A in the rules ${one} and ${other}, which match the same paths`] : []);
  });

  it('rejects a header line outside any path rule', () => {
    expect(() => parseHeadersFile('  X-Test: 1\n')).toThrow(/malformed/);
  });

  it('rejects duplicate path rules', () => {
    expect(() => parseHeadersFile('/*\n  A: 1\n/*\n  B: 2\n')).toThrow(/duplicate/);
  });
});
