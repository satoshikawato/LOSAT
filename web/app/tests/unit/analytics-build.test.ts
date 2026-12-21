// The usage statistics of a build (build/analytics.ts): which builds measure, and what their page and release say.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { afterAll, describe, expect, it } from 'vitest';
import { analyticsTagError, losatAnalytics } from '../../build/analytics';
import { releaseErrors, releaseOfPage } from '../../build/release-list';
import { buildSite, removeFolders } from './support/release-site';

const TAG = '<meta name="losat-analytics" content="/api/visit">';

afterAll(removeFolders);

/** index.html of the small site that a build with LOSAT_WEB_ANALYTICS_ENDPOINT = `endpoint` makes; its release must hold. */
async function pageOf(endpoint: string | undefined): Promise<string> {
  const saved = process.env.LOSAT_WEB_ANALYTICS_ENDPOINT;
  if (endpoint === undefined) delete process.env.LOSAT_WEB_ANALYTICS_ENDPOINT;
  else process.env.LOSAT_WEB_ANALYTICS_ENDPOINT = endpoint;
  try {
    const dist = await buildSite({}, [losatAnalytics()]);
    expect(releaseErrors(dist)).toEqual([]);
    return readFileSync(join(dist, 'index.html'), 'utf8');
  } finally {
    if (saved === undefined) delete process.env.LOSAT_WEB_ANALYTICS_ENDPOINT;
    else process.env.LOSAT_WEB_ANALYTICS_ENDPOINT = saved;
  }
}

describe('the usage statistics of a build', () => {
  it('names the path of the event in the head of the page only when the environment variable does', async () => {
    const measuring = await pageOf('/api/visit');
    expect(measuring.split(TAG)).toHaveLength(2);
    expect(measuring.indexOf(TAG)).toBeLessThan(measuring.indexOf('</head>'));
    expect(analyticsTagError(measuring)).toBeUndefined();
    const plain = await pageOf(undefined);
    expect(plain).not.toContain('losat-analytics');
    expect(analyticsTagError(plain)).toBeUndefined();
    // An unset repository variable of GitHub Actions gives ''.
    expect(await pageOf('')).toBe(plain);
    // The two are two releases: a page that a browser kept without the tag is not the page with it.
    expect(releaseOfPage(measuring)).toMatch(/^[0-9a-f]{16}$/);
    expect(releaseOfPage(measuring)).not.toBe(releaseOfPage(plain));
  });

  it('fails for any other value', () => {
    for (const endpoint of ['/api/visit/', '/api/other', 'api/visit', ' ', '/api/visit ', 'true', 'https://losat.app/api/visit', '//www.google-analytics.com/api/visit']) {
      expect(() => losatAnalytics(endpoint), endpoint).toThrow(`LOSAT_WEB_ANALYTICS_ENDPOINT must be /api/visit, or not set, but it is ${JSON.stringify(endpoint)}`);
    }
  });
});
