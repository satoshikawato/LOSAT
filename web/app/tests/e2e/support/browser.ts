// Helpers for the storage E2E tests: a same-origin probe page that reads OPFS and the Web
// Locks state without starting the application, quota control through the Chrome DevTools
// Protocol, and the in-memory build of the contract harness (tests/e2e/harness).
import { expect, type BrowserContext, type CDPSession, type Page } from '@playwright/test';
import { fileURLToPath } from 'node:url';
import { build } from 'vite';
import { pathHeaders, siteHeaders } from '../../../build/headers';
import { findReactors, losatEngine, type Reactors } from '../../../build/reactors';
import { SESSION_LOCK_PREFIX, TMP_DIRECTORY } from '../../../src/infra/data/session';
import { BUILD_TIMEOUT } from './build-timeout';
import { navigate } from './navigate';
import { E2E_ORIGIN } from './origin';
import { described, paste, showOutput, submit } from './search';
import { test, withStepTime } from './test';

export const ORIGIN = E2E_ORIGIN;

/** Whether the application build has the engine (LOSAT_WEB_REACTORS), or uses the FakeEngine. */
const REACTORS = findReactors();
export const BUILD_HAS_ENGINE = REACTORS !== undefined;

/**
 * Text in the stored outfmt 7 of the BLASTN search of startSearch: the engine's header, or
 * the FakeEngine's marker.
 */
export const OUTFMT7_MARK = BUILD_HAS_ENGINE ? '# BLASTN (LOSAT ' : 'FAKE ENGINE OUTPUT';

/** Opens a page of the site's origin that does not run the application. */
export async function openProbe(context: BrowserContext): Promise<Page> {
  await context.route('**/__probe', (route) =>
    route.fulfill({ status: 200, contentType: 'text/html', body: '<!doctype html><title>probe</title>' }),
  );
  const probe = await context.newPage();
  await navigate(probe, '/__probe');
  return probe;
}

/** The session directories under tmp/ in OPFS, sorted. */
export function sessionDirectories(page: Page): Promise<string[]> {
  return page.evaluate(async (tmpName) => {
    const root = await navigator.storage.getDirectory();
    let tmp: FileSystemDirectoryHandle;
    try {
      tmp = await root.getDirectoryHandle(tmpName);
    } catch {
      return [];
    }
    const names: string[] = [];
    const entries = (tmp as unknown as { entries(): AsyncIterable<[string, FileSystemHandle]> }).entries();
    for await (const [name, handle] of entries) if (handle.kind === 'directory') names.push(name);
    return names.sort();
  }, TMP_DIRECTORY);
}

/** Every file under tmp/<token>/, as sorted relative paths. */
export function sessionFiles(page: Page, token: string): Promise<string[]> {
  return page.evaluate(
    async ({ tmpName, token }) => {
      const root = await navigator.storage.getDirectory();
      const start = await (await root.getDirectoryHandle(tmpName)).getDirectoryHandle(token);
      const paths: string[] = [];
      const walk = async (directory: FileSystemDirectoryHandle, prefix: string): Promise<void> => {
        const entries = (directory as unknown as { entries(): AsyncIterable<[string, FileSystemHandle]> }).entries();
        for await (const [name, handle] of entries) {
          if (handle.kind === 'directory') await walk(handle as FileSystemDirectoryHandle, `${prefix}${name}/`);
          else paths.push(`${prefix}${name}`);
        }
      };
      await walk(start, '');
      return paths.sort();
    },
    { tmpName: TMP_DIRECTORY, token },
  );
}

/** The tokens of the session locks that are held in this origin, sorted. */
export function heldSessionLocks(page: Page): Promise<string[]> {
  return page.evaluate(async (prefix) => {
    const { held = [] } = await navigator.locks.query();
    return held
      .map((lock) => lock.name ?? '')
      .filter((name) => name.startsWith(prefix))
      .map((name) => name.slice(prefix.length))
      .sort();
  }, SESSION_LOCK_PREFIX);
}

const quotaSessions = new WeakMap<Page, CDPSession>();

/**
 * Sets the origin's storage quota in bytes (Chromium), or resets it with null. The
 * override lasts only while its DevTools session is attached, so the session is kept
 * until the reset. OPFS honours it only in a profile on disk (support/profile.ts).
 */
export async function setQuota(page: Page, bytes: number | null): Promise<void> {
  let cdp = quotaSessions.get(page);
  if (cdp === undefined) {
    cdp = await page.context().newCDPSession(page);
    quotaSessions.set(page, cdp);
  }
  if (bytes !== null) {
    await cdp.send('Storage.overrideQuotaForOrigin', { origin: ORIGIN, quotaSize: bytes });
    return;
  }
  await cdp.send('Storage.overrideQuotaForOrigin', { origin: ORIGIN });
  quotaSessions.delete(page);
  await cdp.detach();
}

/**
 * How long a page's storage may take to start (`storageStarted`), from the page's `load` until the page has read its
 * status (`storage-status`) and its start-up cleanup has ended. The Data worker fetches and runs its code, holds its
 * session's lock, opens the site's storage (OPFS) and the session's directory, asks for the storage estimate, and removes
 * the directories of ended sessions; the page asks for the status every 250 ms until the cleanup has ended
 * (coordinator.ts). The application bounds none of these steps (session.ts), so the step has no time of its own to adopt:
 * all but the first are the browser's own storage work, whose time follows the machine's load, and this bound is set
 * above what a loaded machine was seen to take: in Firefox the status came 0.5 to 27 s after the navigation at a local
 * load average of 28-52 (line WUX, 2026-12-09; which build, with the engine or without, is not recorded). In the build
 * without the engine (FakeEngine): the cleanup was done 0.45 to 5.0 s after `load` in Firefox at 47-53 (median 2.5 s, 10
 * new pages; OPFS's root alone up to 2.9 s) and at most 0.3 s after it at 34-39; in Chromium, and in WebKit (whose test
 * contexts keep results in memory), at most 0.35 s after it at 35-53. Playwright's 5 s ran out in Firefox under a load of
 * 44-61, the status not there yet, and in 4 of 9 new pages of a Firefox pinned to one CPU (line WUX, WUX-WMF-OPENAPP,
 * 2026-12-23). It bounds
 * this one step: the mount before it keeps Playwright's 5 s. `storageStarted` adds it to the test's time limit while it
 * waits (withStepTime), so that the test's own limit (Playwright's 30 s in the specs that keep it, as storage.spec.ts and
 * private-window.spec.ts) does not cut it short.
 */
export const STORAGE_START_TIMEOUT = 60_000;

/** Opens the application in a new page of `context` and waits until it has started (`appStarted`). */
export async function openApp(context: BrowserContext): Promise<Page> {
  const page = await context.newPage();
  await navigate(page, '/');
  await appStarted(page);
  return page;
}

/**
 * Waits until the application of `page`, which `navigate` has just opened, has started, in the order of its steps. It
 * has mounted by the page's `load`, which `navigate` waits for (main.ts mounts it as the page's code runs), so that is
 * checked within Playwright's own 5 s; then its storage has started (`storageStarted`). A start that never ends fails at
 * the step that does not come.
 */
export async function appStarted(page: Page): Promise<void> {
  await expect(page.getByTestId('tab-search'), 'the application has mounted').toBeAttached();
  await storageStarted(page);
}

/**
 * Waits until the storage of the application of `page` has started after a page load, and returns where it keeps
 * results (`data-backend`: "opfs", or "memory"). The page has read its status (else "element(s) not found") and the
 * start-up cleanup has ended (else the state it stays in, `pending`), within STORAGE_START_TIMEOUT, which the wait adds
 * to the test's time limit (withStepTime). The cleanup must end `done`: an end `unavailable` (no Web Locks, or the listing of ended
 * sessions or a lock failed: session.ts) fails at once, naming it. The one wait in the e2e tests for the storage's start
 * (tests/unit/e2e-waits.test.ts); a later read of the status (its backend, the sessions it removed) needs no wait.
 */
export async function storageStarted(page: Page): Promise<string | null> {
  const status = page.getByTestId('storage-status');
  await withStepTime(STORAGE_START_TIMEOUT, () =>
    expect(status, 'the storage has started').toHaveAttribute('data-cleanup', /^(?:done|unavailable)$/, {
      timeout: STORAGE_START_TIMEOUT,
    }),
  );
  expect(await status.getAttribute('data-cleanup'), 'the start-up cleanup is done').toBe('done');
  return status.getAttribute('data-backend');
}

/**
 * Pastes a query and a subject and starts a BLASTN search, once the form no longer moves: the
 * describe that comes after the page opens puts "Task Selection" above "Run LOSAT", and each
 * source read grows its card. A click while the button moves is lost (WF1): on CI the press
 * came before the describe and the release after it, in Chromium too, and run 1 never came
 * (storage tests, losat-baselines/web-flaky-20261103/runs).
 */
export async function startSearch(page: Page): Promise<void> {
  await page.getByTestId('tab-search').click();
  await described(page);
  await paste(page, 'query', '>q1\nACGTACGTACGT\n');
  await paste(page, 'subject', '>s1\nACGTACGTACGT\n');
  await submit(page);
}

/** Starts a search and waits until it, run `number`, completes. */
export async function runSearch(page: Page, number: number): Promise<void> {
  await startSearch(page);
  await expect(page.getByTestId(`run-${number}-option`)).toHaveAttribute('data-status', 'completed');
}

/**
 * Shows the outfmt 7 of run `number` (a BLASTN run) in the results tab's Outputs view, and
 * checks that its stored output can be read; the view stays open for its export button.
 */
export async function expectResult(page: Page, number: number): Promise<void> {
  await showOutput(page, number, 7);
  await expect(page.getByTestId('results-run').locator('option:checked')).toHaveText(new RegExp(`^Run ${number} · BLASTN · `));
  await expect(page.getByTestId('result-output')).toContainText(OUTFMT7_MARK);
}

export type HarnessFiles = ReadonlyMap<string, { readonly body: string | Uint8Array; readonly type: string }>;

const TYPES: Readonly<Record<string, string>> = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.map': 'application/json',
};

/**
 * Builds tests/e2e/harness in memory with Vite; the application build is not touched. The
 * harness build has the engine modules of LOSAT_WEB_REACTORS, as the application build does, and
 * the test hooks of the Engine worker (`__LOSAT_TEST_HOOKS__`). `reactors` replaces the modules of
 * LOSAT_WEB_REACTORS (a measurement of another form of the same modules). The hook or test
 * that calls it gets at least `BUILD_TIMEOUT`, or the test's own limit if longer.
 */
export async function buildHarness(reactors: Reactors | undefined = REACTORS): Promise<HarnessFiles> {
  const limit = test.info().timeout;
  test.setTimeout(limit === 0 ? 0 : Math.max(limit, BUILD_TIMEOUT));
  const result = await build({
    root: fileURLToPath(new URL('../harness/', import.meta.url)),
    base: '/__harness/',
    configFile: false,
    publicDir: false,
    logLevel: 'warn',
    plugins: [losatEngine({ reactors })],
    define: { __LOSAT_TEST_HOOKS__: 'true' },
    worker: { format: 'es', plugins: () => [losatEngine({ reactors, emit: false })] },
    build: { write: false, target: 'es2022', minify: false, modulePreload: false },
  });
  const files = new Map<string, { body: string | Uint8Array; type: string }>();
  for (const output of Array.isArray(result) ? result : [result]) {
    if (!('output' in output)) throw new Error('the harness build did not return its output');
    for (const item of output.output) {
      const extension = item.fileName.slice(item.fileName.lastIndexOf('.'));
      files.set(item.fileName, {
        body: item.type === 'chunk' ? item.code : item.source,
        // The engine files (engine/*.wasm.gzip) get the type of their rule in `_headers`, as on the site.
        type: TYPES[extension] ?? pathHeaders(`/${item.fileName}`)['Content-Type'] ?? 'application/octet-stream',
      });
    }
  }
  return files;
}

/** Serves the harness under /__harness/ with the site's response headers. */
export async function serveHarness(context: BrowserContext, files: HarnessFiles): Promise<void> {
  const headers = siteHeaders();
  await context.route('**/__harness/**', async (route) => {
    const path = new URL(route.request().url()).pathname.replace(/^\/__harness\//, '');
    const file = files.get(path === '' ? 'index.html' : path);
    if (file === undefined) {
      await route.fulfill({ status: 404, body: `not in the harness: ${path}` });
      return;
    }
    await route.fulfill({
      status: 200,
      headers: { ...headers, 'Content-Type': file.type },
      body: typeof file.body === 'string' ? file.body : Buffer.from(file.body),
    });
  });
}
