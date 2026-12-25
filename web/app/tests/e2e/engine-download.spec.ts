// The download of the engine's files while it is slow, stands still or gets no answer (line WPUB, WPUB-DLSTALL). Before, a
// file that stopped coming left the form at "Loading the engine…" and a run at "Preparing" without end, and nothing said how
// much of the 18.5 MB had come. The site is the test's own server (support/site.ts): Playwright's `route` gives an answer
// whole, so it cannot stop one in the middle.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { DOWNLOAD_STALL_MS } from '../../../packages/losat/src/infra/reactor/download';
import { formatBytes } from '../../src/ui/format';
import { ENGINE, NO_ENGINE_REASON } from './support/engine';
import { described, paste, submit, waitStatus } from './support/search';
import { DeployedSite, DIST } from './support/site';
import { test as base } from './support/test';

const QUERY = '>q1\nACGTACGTACGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGACTAGC\n';
const SUBJECT = '>s1\nACGTACGTACGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGACTAGC\n';

/** The limit of these tests. Everything else in the workers keeps its time. */
const LIMIT_MS = 3000;
/**
 * In the workers that download, the timer of the limit is LIMIT_MS, by a line that the server puts before their scripts:
 * the page's clock (`page.clock`) does not reach a worker. If it had no effect, the error would come after 90 s, and the
 * tests would end at their time limit.
 */
const SHORTER_LIMIT = `{ const set = self.setTimeout; self.setTimeout = (work, ms, ...rest) => set(work, ms === ${DOWNLOAD_STALL_MS} ? ${LIMIT_MS} : ms, ...rest); }\n`;

const test = base.extend<{ site: DeployedSite }>({
  site: async ({}, use) => {
    const site = new DeployedSite(DIST);
    site.before = (path) => (/^\/assets\/(?:data|module-loader)-worker-[^/]*\.js$/.test(path) ? SHORTER_LIMIT : undefined);
    await site.start();
    await use(site);
    await site.stop();
  },
});
test.skip(ENGINE === undefined, NO_ENGINE_REASON);
test.setTimeout(90_000);

const engineFile = (module: 'serial' | 'threads') => {
  const path = `/${ENGINE![module].path}`;
  return { path, size: readFileSync(join(DIST, path)).length };
};
const form = (page: Page) => page.getByTestId('engine-loading');
const run = (page: Page) => page.getByTestId('run-status-download');
const words = (came: string) => `Downloading the engine: ${came}`;

test('the form and a run say how much of the engine came; a download that stops is asked again and ends', async ({ page, site }) => {
  const serial = engineFile('serial');
  const threads = engineFile('threads');
  site.stalled.add(serial.path);
  site.silent.add(threads.path);
  await page.goto(`${site.origin}/`);
  const half = `${formatBytes(Math.floor(serial.size / 2))} of ${formatBytes(serial.size)}`;
  await expect(form(page)).toHaveText(words(half), { timeout: 20_000 });
  // The next requests are not answered, and the page says that it asked.
  site.silent.add(serial.path);
  await expect(form(page)).toHaveText(words(`${half}, asked again`), { timeout: 20_000 });
  site.stalled.clear();
  site.silent.delete(serial.path);
  await described(page);
  await expect(form(page)).toHaveCount(0);
  // Only the rest, from the last byte that came.
  expect(site.ranges).toContainEqual({ path: serial.path, range: `bytes=${Math.floor(serial.size / 2) - 1}-` });

  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await page.getByTestId('threads').selectOption('2');
  await submit(page);
  const halfThreads = Math.floor(threads.size / 2);
  // With the serial file, where its download for the runs took long enough to be told too.
  await expect(run(page)).toHaveText(new RegExp(`^${words(`(?:no data yet|${formatBytes(serial.size)})`)}(?:, asked again)?$`), { timeout: 20_000 });
  // Each request brings half of what is missing: none of them ends the download.
  site.stalled.add(threads.path);
  site.silent.delete(threads.path);
  await expect(run(page)).toHaveText(new RegExp(`^${words(`(?:${[halfThreads, serial.size + halfThreads].map(formatBytes).join('|')}) of `)}`), { timeout: 20_000 });
  site.stalled.clear();
  await waitStatus(page, 1, 'completed');
});

test('an engine file that never comes ends with its name and the remedy', async ({ page, site }) => {
  const serial = engineFile('serial');
  site.silent.add(serial.path);
  await page.goto(`${site.origin}/`);
  await expect(form(page)).toHaveText(words('no data yet'), { timeout: 20_000 });
  await expect(form(page)).toHaveText(words('no data yet, asked again'), { timeout: 20_000 });
  const failed = `LOSAT could not download its engine file ${serial.path} (no data for ${DOWNLOAD_STALL_MS / 1000} seconds). Reload the page.`;
  await expect(page.getByTestId('losat-unavailable')).toHaveText(failed, { timeout: 30_000 });
  await expect(form(page)).toHaveCount(0);
});
