// Google Analytics in a build (build/analytics.ts): which builds count visits, and what their page says.
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { build } from 'vite';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { analyticsTag, analyticsTagError, losatAnalytics } from '../../build/analytics';

const folders: string[] = [];
afterEach(() => {
  vi.unstubAllEnvs();
  for (const folder of folders.splice(0)) rmSync(folder, { recursive: true, force: true });
});

/** index.html of a small site that a build with LOSAT_WEB_GA_MEASUREMENT_ID = `id` makes. */
async function pageOf(id: string | undefined): Promise<string> {
  vi.stubEnv('LOSAT_WEB_GA_MEASUREMENT_ID', id);
  const root = mkdtempSync(join(tmpdir(), 'losat-analytics-'));
  folders.push(root);
  writeFileSync(join(root, 'index.html'), '<!doctype html><html lang="en"><head><title>t</title></head><body><script type="module" src="/main.js"></script></body></html>');
  writeFileSync(join(root, 'main.js'), "document.body.append('site');\n");
  await build({ root, configFile: false, logLevel: 'silent', plugins: [losatAnalytics()] });
  return readFileSync(join(root, 'dist/index.html'), 'utf8');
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
    // web-deploy.yml gives '' for a preview.
    expect(await pageOf('')).toBe(plain);
  });

  it('fails for any other value', () => {
    for (const id of ['G-', 'g-test000000', 'G-TEST000000 ', ' ', 'UA-12345-6', 'GTM-TEST00', 'G-TEST000000,G-TEST000001', '"><script>', 'true']) {
      expect(() => losatAnalytics(id), id).toThrow(`LOSAT_WEB_GA_MEASUREMENT_ID must be a GA4 measurement ID (G-...), or not set, but it is ${JSON.stringify(id)}`);
    }
  });
});
