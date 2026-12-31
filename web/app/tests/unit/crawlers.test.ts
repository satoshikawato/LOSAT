// What search engines, AI assistants and link previews read: the head and the <noscript> text of index.html, and
// robots.txt, sitemap.xml, llms.txt and card.png of public/.
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { describe, expect, it } from 'vitest';
import { SITE } from '../../../deploy/site';
import { pngSize } from './support/png';

const read = (path: string): string => readFileSync(resolve(import.meta.dirname, '../..', path), 'utf8');
const html = read('index.html');
const files: Readonly<Record<string, string>> = {
  'index.html': html,
  'robots.txt': read('public/robots.txt'),
  'sitemap.xml': read('public/sitemap.xml'),
  'llms.txt': read('public/llms.txt'),
};
const HOME = `https://${SITE.domain}/`;
/** The other hosts that these files may name. */
const OTHERS = ['github.com', 'satoshikawato.github.io', 'schema.org', 'www.sitemaps.org', 'orcid.org'];

/** The `content` of the `<meta>` whose name or property is `key`. */
function meta(key: string): string | undefined {
  return new RegExp(`<meta (?:name|property)="${key}" content="([^"]*)" />`).exec(html)?.[1];
}

describe('what crawlers read', () => {
  it('names the site by the domain of web/deploy/site.ts, wherever it names it', () => {
    for (const [name, text] of Object.entries(files)) {
      const hosts = [...text.matchAll(/https?:\/\/([\w.-]+)/g)].map((m) => m[1]!).filter((host) => !OTHERS.includes(host));
      expect(new Set(hosts), name).toEqual(new Set([SITE.domain]));
    }
    expect(/<link rel="canonical" href="([^"]*)" \/>/.exec(html)?.[1]).toBe(HOME);
    expect(meta('og:url')).toBe(HOME);
    expect(files['robots.txt']).toContain(`\nSitemap: ${HOME}sitemap.xml\n`);
    expect([...files['sitemap.xml']!.matchAll(/<loc>([^<]*)<\/loc>/g)].map((m) => m[1])).toEqual([HOME]);
  });

  it('the page says what LOSAT is: in its title, its description, its card and without JavaScript', () => {
    expect(/<title>([^<]*)<\/title>/.exec(html)?.[1]).toMatch(/LOSAT.*BLAST|BLAST.*LOSAT/);
    for (const key of ['description', 'og:title', 'og:description', 'og:image:alt']) expect(meta(key), key).toMatch(/\w/);
    expect(/<noscript>([^]*)<\/noscript>/.exec(html)?.[1]).toMatch(/<h1>[^<]*LOSAT[^<]*<\/h1>/);
  });

  it('the structured data is JSON and describes this page', () => {
    const data = JSON.parse(/<script type="application\/ld\+json">([^]*?)<\/script>/.exec(html)![1]!) as Record<string, unknown>;
    expect(data).toMatchObject({ '@context': 'https://schema.org', '@type': 'WebApplication', name: 'LOSAT', url: HOME });
  });

  it("the card's picture is there, of the size that the page says", () => {
    expect(meta('og:image')).toBe(`${HOME}card.png`);
    expect(pngSize('card.png')).toEqual([1200, 630]);
    expect([meta('og:image:width'), meta('og:image:height')]).toEqual(['1200', '630']);
  });
});
