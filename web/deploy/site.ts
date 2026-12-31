// The site that LOSAT Web is published to, in one place: cloudflare.config.ts, build.mjs and
// deploy.mjs read it. Whoever publishes a copy of LOSAT Web changes this file, and the repository in two more places:
// ENGINE_REPOSITORY in engine.mjs, and the conditions of the jobs `engine-archive` and `site-from-archive` in
// .github/workflows/web.yml. The domain also stands in what search engines and AI assistants read: web/app/index.html, and
// robots.txt, sitemap.xml and llms.txt in web/app/public (web/app/tests/unit/crawlers.test.ts compares them with this file).

export const SITE = {
  /** The Cloudflare Worker that serves the site. */
  worker: 'losat-web',
  /** The domain of production, a zone of the Cloudflare account that has the Worker. */
  domain: 'losat.app',
  /**
   * The Google Analytics 4 measurement ID (docs/web/analytics.md), which is public: every page of
   * the site holds it. An empty string builds the site without Google Analytics.
   */
  analyticsId: 'G-FNWC5QNDN2',
} as const;
