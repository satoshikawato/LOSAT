// Local only (line WUX, PR-2 F1 part c, untracked, deleted at the end): the build of webServer may take longer than
// 180 s on this machine at a load average of 120-220; nothing else changes.
import { defineConfig } from '@playwright/test';
import base from './playwright.config';

export default defineConfig({ ...base, webServer: { ...(base.webServer as object), timeout: 1_200_000 } as never });
