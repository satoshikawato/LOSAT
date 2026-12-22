// M1 measurement only (not committed): the e2e config, with the preview server of an existing build (no rebuild per run).
import base from './playwright.config';
import { E2E_ORIGIN, E2E_PORT } from './tests/e2e/support/origin';

export default {
  ...base,
  workers: 1,
  use: { ...base.use, actionTimeout: 30_000 },
  webServer: { command: `npx vite preview --port ${E2E_PORT} --strictPort --outDir ${process.env['M1_DIST'] ?? 'dist'}`, url: E2E_ORIGIN, reuseExistingServer: false, timeout: 120_000 },
};
