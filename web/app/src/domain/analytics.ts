// Google Analytics 4 on the published site (docs/web/analytics.md): what the build (build/analytics.ts), the page and the
// checks of a built site (web/tools) share. Node runs it as it is (type stripping), so it imports nothing.

/** The name of index.html's `<meta>` that holds the measurement ID; a page of a build without one has no such tag. */
export const ANALYTICS_META = 'losat-analytics';
/** The ID of a GA4 web data stream. */
export const MEASUREMENT_ID = /^G-[A-Z0-9]{4,20}$/;
