// The usage statistics of a production build (docs/web/analytics.md). Only a build made with the environment variable
// LOSAT_WEB_ANALYTICS_ENDPOINT measures: its index.html names the path of the event in a `<meta>` tag, and a page without
// the tag shows nothing, makes no ID and sends nothing. The release's id is computed later, from the page with the tag
// (release.ts). web/tools/check_web_dist.mjs reads this module without node_modules, so it takes only types from Vite.
import type { Plugin } from 'vite';
import { ANALYTICS_META, VISIT_PATH } from '../src/domain/analytics.ts';

/** The tag as the build writes it. */
export const ANALYTICS_TAG = `<meta name="${ANALYTICS_META}" content="${VISIT_PATH}">`;

/**
 * The plugin. `endpoint`: undefined or '' (as an unset repository variable of GitHub Actions gives) for a build that does
 * not measure, or VISIT_PATH, the one path that the visit counter answers (web/visit/worker.ts); anything else fails.
 */
export function losatAnalytics(endpoint: string | undefined = process.env.LOSAT_WEB_ANALYTICS_ENDPOINT): Plugin {
  const measures = endpoint !== undefined && endpoint !== '';
  if (measures && endpoint !== VISIT_PATH) {
    throw new Error(`LOSAT_WEB_ANALYTICS_ENDPOINT must be ${VISIT_PATH}, or not set, but it is ${JSON.stringify(endpoint)}`);
  }
  return {
    name: 'losat-analytics',
    apply: 'build',
    transformIndexHtml: () =>
      measures ? [{ tag: 'meta', attrs: { name: ANALYTICS_META, content: VISIT_PATH }, injectTo: 'head' }] : [],
  };
}

/** What is wrong with the usage statistics' tag of a built page (its HTML); undefined for a page with the exact tag, or with none. */
export function analyticsTagError(html: string): string | undefined {
  const named = html.split(ANALYTICS_META).length - 1;
  if (named === 0 || (named === 1 && html.includes(ANALYTICS_TAG))) return undefined;
  return `may name the usage statistics' path only once, as ${ANALYTICS_TAG}`;
}
