// Google Analytics 4 in a production build (docs/web/analytics.md). Only a build made with the environment variable
// LOSAT_WEB_GA_MEASUREMENT_ID counts visits: its index.html holds the ID in a `<meta>` tag, and the page of any other build
// loads nothing from Google and says nothing of it. The release's id is computed later, from the page with the tag
// (release.ts). web/tools/check_web_dist.mjs reads this module without node_modules, so it takes only types from Vite.
import type { Plugin } from 'vite';
import { ANALYTICS_META, MEASUREMENT_ID } from '../src/domain/analytics.ts';

/** The tag as the build writes it. */
export function analyticsTag(id: string): string {
  return `<meta name="${ANALYTICS_META}" content="${id}">`;
}

/** The plugin. `id`: undefined or '' (as an unset repository variable of GitHub Actions gives) for a build that does not count. */
export function losatAnalytics(id: string | undefined = process.env.LOSAT_WEB_GA_MEASUREMENT_ID): Plugin {
  const counts = id !== undefined && id !== '';
  if (counts && !MEASUREMENT_ID.test(id)) {
    throw new Error(`LOSAT_WEB_GA_MEASUREMENT_ID must be a GA4 measurement ID (G-...), or not set, but it is ${JSON.stringify(id)}`);
  }
  return {
    name: 'losat-analytics',
    apply: 'build',
    transformIndexHtml: () => (counts ? [{ tag: 'meta', attrs: { name: ANALYTICS_META, content: id }, injectTo: 'head' }] : []),
  };
}

/** What is wrong with the tag of a built page (its HTML); undefined for a page with one right tag, or with none. */
export function analyticsTagError(html: string): string | undefined {
  const named = html.split(ANALYTICS_META).length - 1;
  if (named === 0) return undefined;
  const id = new RegExp(`<meta name="${ANALYTICS_META}" content="([^"]*)">`).exec(html)?.[1];
  if (named === 1 && id !== undefined && MEASUREMENT_ID.test(id)) return undefined;
  return `may hold the measurement ID of Google Analytics only once, as ${analyticsTag('G-...')}`;
}
