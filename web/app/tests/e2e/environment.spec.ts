// What a user's browser gets from LOSAT Web on this machine, in a profile on disk (support/profile.ts;
// Playwright's default contexts are private windows, where Firefox and WebKit keep results in memory):
// the page is cross-origin isolated, a search runs on several threads, and its results are kept on disk.
// The facts go into the test's annotation `environment`: docs/web/supported_environments.md is written from
// the results of web.yml's `platforms` and `browser-engine` jobs.
import { arch, cpus, release, totalmem, version } from 'node:os';
import { expect } from '@playwright/test';
import { BUILD_HAS_ENGINE, openApp } from './support/browser';
import { test } from './support/profile';
import { chooseRun, described, fasta, openFiles, program, submit, waitStatus } from './support/search';
import { standInWakeLock } from './support/test';

test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine has no threads: the engine build runs this test');
test.setTimeout(240_000);

test('in a profile on disk, a search runs on several threads and its results are kept on disk', async ({ profile, browser, browserName }) => {
  const { context } = profile;
  if (browserName === 'webkit') await context.addInitScript(standInWakeLock);
  const page = await openApp(context);
  const status = page.getByTestId('storage-status');
  const facts: Record<string, unknown> = {
    system: { platform: process.platform, version: version(), release: release(), arch: arch(), cpus: cpus().length, memoryGiB: Math.round(totalmem() / 2 ** 30) },
    browser: { project: test.info().project.name, name: browserName, version: browser.version() },
    page: await page.evaluate(() => ({
      crossOriginIsolated,
      hardwareConcurrency: navigator.hardwareConcurrency,
      sharedArrayBuffer: typeof SharedArrayBuffer === 'function',
      waitAsync: typeof (Atomics as { waitAsync?: unknown }).waitAsync === 'function',
      folderPicker: 'showDirectoryPicker' in window,
      // The interface: navigator.wakeLock is a stand-in in WebKit.
      wakeLock: 'WakeLock' in window,
    })),
    results: await status.getAttribute('data-backend'),
    storageNote: await status.innerText(),
  };
  try {
    await described(page);
    await program(page, 'blastn');
    await openFiles(page, 'query', [{ name: 'multi_query.fasta', text: fasta('outfmt0/multi_query.fasta') }]);
    await openFiles(page, 'subject', [{ name: 'LC738870.fasta', text: fasta('LC738870.fasta') }]);
    // Threads as the form has it (Auto: half of the processors, at most 8, for inputs of this size), then 4, or as many
    // as the form offers: a list that ends at the processors the browser reports (3 in Chromium on GitHub's macOS runner).
    const most = String(Math.min(4, await page.evaluate(() => navigator.hardwareConcurrency)));
    const runs: Array<{ asked: string; path: string | null; threads: string | null }> = [];
    for (const asked of ['auto', most]) {
      const run = runs.length + 1;
      await page.getByTestId('threads').selectOption(asked);
      await submit(page);
      await waitStatus(page, run, 'completed');
      await chooseRun(page, run);
      await page.getByTestId('results-view-details').click();
      const record = page.getByTestId('run-record');
      runs.push({ asked, path: await record.getAttribute('data-path'), threads: await record.getAttribute('data-threads') });
      facts['searches'] = runs;
      await page.getByTestId('tab-search').click();
    }
    expect(facts['page']).toMatchObject({ crossOriginIsolated: true, sharedArrayBuffer: true });
    expect(runs[1]).toEqual({ asked: most, path: 'threaded', threads: most });
    expect(facts['results']).toBe('opfs');
  } finally {
    // In the results even when a step above failed.
    test.info().annotations.push({ type: 'environment', description: JSON.stringify(facts) });
    console.log(`environment ${JSON.stringify(facts)}`);
  }
});
