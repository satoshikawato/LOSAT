// Google Analytics in a build (build/analytics.ts): which builds count visits, and what their page and release say.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { afterAll, afterEach, describe, expect, it, vi } from 'vitest';
import { analyticsTag, analyticsTagError, losatAnalytics } from '../../build/analytics';
import { releaseErrors, releaseOfPage } from '../../build/release-list';
import { buildSite, removeFolders } from './support/release-site';

afterEach(() => vi.unstubAllEnvs());
afterAll(removeFolders);

/** index.html of the small site that a build with LOSAT_WEB_GA_MEASUREMENT_ID = `id` makes; its release must hold. */
async function pageOf(id: string | undefined): Promise<string> {
  vi.stubEnv('LOSAT_WEB_GA_MEASUREMENT_ID', id);
  const dist = await buildSite({}, [losatAnalytics()]);
  expect(releaseErrors(dist)).toEqual([]);
  return readFileSync(join(dist, 'index.html'), 'utf8');
}

describe('Google Analytics in a build', () => {
  it('puts the measurement ID in the head of the page only when the environment variable has one', async () => {
    const counting = await pageOf('G-TEST000000');
    expect(counting.split(analyticsTag('G-TEST000000'))).toHaveLength(2);
    expect(counting.indexOf('losat-analytics')).toBeLessThan(counting.indexOf('</head>'));
    expect(analyticsTagError(counting)).toBeUndefined();
    const plain = await pageOf(undefined);
    expect(plain).not.toContain('losat-analytics');
    expect(analyticsTagError(plain)).toBeUndefined();
    // An unset repository variable of GitHub Actions gives ''.
    expect(await pageOf('')).toBe(plain);
    // The two are two releases: a page that a browser kept without the ID is not the page with it.
    expect(releaseOfPage(counting)).toMatch(/^[0-9a-f]{16}$/);
    expect(releaseOfPage(counting)).not.toBe(releaseOfPage(plain));
  });

  it('fails for any other value', () => {
    for (const id of ['G-', 'g-test000000', 'G-TEST000000 ', ' ', 'UA-12345-6', 'GTM-TEST00', 'G-TEST000000,G-TEST000001', '"><script>', 'true']) {
      expect(() => losatAnalytics(id), id).toThrow(`LOSAT_WEB_GA_MEASUREMENT_ID must be a GA4 measurement ID (G-...), or not set, but it is ${JSON.stringify(id)}`);
    }
  });
});
