// Probe config (WUX-WMFLAKE-P2): the project's config with the built Data worker's counts storage slowed (slow-counts.mjs).
// Copied to web/app/.wux70-probe.config.ts for a run; never committed.
import { defineConfig } from '@playwright/test';
import base from './playwright.config';
import { E2E_PORT } from './tests/e2e/support/origin';

const server = base.webServer as { command: string; url: string; reuseExistingServer: boolean; timeout: number };
export default defineConfig({
  ...base,
  webServer: {
    ...server,
    command: `npm run build && node /home/kawato/losat-baselines/web-ux-20261201/wux70/impl/probe/slow-counts.mjs dist && npx vite preview --port ${E2E_PORT} --strictPort`,
  },
});
