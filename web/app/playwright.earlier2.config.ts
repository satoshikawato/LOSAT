// EARLIER2 scratch config only (never committed): serves the dist built once (EARLIER2_DIST) on port 4657.
import base from './playwright.config';
export default {
  ...base,
  webServer: { ...(base.webServer as object), command: `npx vite preview --port 4657 --strictPort --outDir ${process.env['EARLIER2_DIST']}`, timeout: 300_000 },
};
