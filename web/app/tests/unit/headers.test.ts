import { describe, expect, it } from 'vitest';
import { parseHeadersFile, pathHeaders, siteHeaders } from '../../build/headers';

describe('_headers', () => {
  it('enables cross-origin isolation for every path', () => {
    const headers = siteHeaders();
    expect(headers['Cross-Origin-Opener-Policy']).toBe('same-origin');
    expect(headers['Cross-Origin-Embedder-Policy']).toBe('require-corp');
    expect(headers['Cross-Origin-Resource-Policy']).toBe('same-origin');
  });

  it('limits every fetch to the site itself and the fetch hosts (docs/web/fetch_design.md), and allows Wasm compilation', () => {
    const csp = siteHeaders()['Content-Security-Policy'] ?? '';
    for (const directive of [
      "default-src 'self'",
      "script-src 'self' 'wasm-unsafe-eval'",
      "worker-src 'self'",
      "connect-src 'self' https://eutils.ncbi.nlm.nih.gov https://ftp.ncbi.nlm.nih.gov https://www.ebi.ac.uk https://rest.uniprot.org https://ngdc.cncb.ac.cn",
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

  it('lets browsers keep immutable engine modules, hashed assets, and static fonts, while HTML and metadata revalidate', () => {
    for (const path of [
      '/engine/losat-web-threads-0123456789abcdef.wasm',
      '/assets/index-01234567.js',
      '/assets/index-01234567.css',
      '/fonts/inter/inter-latin-400-normal.woff2',
    ]) {
      const headers = pathHeaders(path);
      expect(headers['Cache-Control']).toBe('public, max-age=31536000, immutable');
      expect(headers['Cross-Origin-Embedder-Policy']).toBe('require-corp');
    }

    expect(pathHeaders('/')['Cache-Control']).toBeUndefined();
    expect(pathHeaders('/index.html')['Cache-Control']).toBeUndefined();
    expect(pathHeaders('/manifest.webmanifest')['Cache-Control']).toBeUndefined();
  });

  it('applies the rules that match a path in file order: exact paths and prefixes before a final *', () => {
    const rules = parseHeadersFile('/*\n  A: 1\n  B: 1\n/x\n  B: 2\n/y/*\n  C: 3\n');
    expect(pathHeaders('/x', rules)).toEqual({ A: '1', B: '2' });
    expect(pathHeaders('/x/z', rules)).toEqual({ A: '1', B: '1' });
    expect(pathHeaders('/y/z', rules)).toEqual({ A: '1', B: '1', C: '3' });
  });

  it('rejects a header line outside any path rule', () => {
    expect(() => parseHeadersFile('  X-Test: 1\n')).toThrow(/malformed/);
  });

  it('rejects duplicate path rules', () => {
    expect(() => parseHeadersFile('/*\n  A: 1\n/*\n  B: 2\n')).toThrow(/duplicate/);
  });
});
