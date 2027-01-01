// An exception in the page's own code that nothing of LOSAT Web caught. Vue catches the one of a render, a patch, a hook, a
// watcher or a handler and writes it to the console (`console.error(error)`): after one in a patch, the part that was being
// updated stays as it was for good, so the page looks alive and shows no more changes. One that Vue does not catch (a
// computed read by a post-flush watcher) ends all updates of the page, and is the window's. A test then fails at whatever it
// waits for next, and Playwright's trace keeps of the first kind only "JSHandle@object" in Firefox ("Error" for a plain Error). LOSAT Web's own code
// writes no errors to the console, so each one is a defect: the `context` fixture (test.ts) and the `profile` fixture
// (profile.ts) fail the test with its words and its places in the built scripts.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { setTimeout as wait } from 'node:timers/promises';
import type { BrowserContext } from '@playwright/test';
import { DIST } from './site';

/** How long the words of the exceptions are waited for once the test has ended: a page that no longer answers gives none. */
const READ_MS = 2_000;

/**
 * WebKit's own notices that Playwright gives as uncaught errors, though nothing threw: of a resize observer (results.spec.ts has a
 * test of it) and of a load that ended, as when the page is left meanwhile ("Fetch API cannot load <url> due to access control
 * checks."; Playwright takes the words before the first colon, that of the address, as the error's name), or broke off behind the
 * service worker ("FetchEvent.respondWith received an error: Load failed"; or only the network library's words, with no name and no
 * place, "Connection terminated unexpectedly"). Where the page does not catch such a load, the words start with "Unhandled Promise
 * Rejection".
 */
const NOTICE = /ResizeObserver loop|^(?:(?:Fetch API|XMLHttpRequest|EventSource) c|C)annot load |^FetchEvent\.respondWith received an error: |^: Connection terminated unexpectedly$/;

/** The exception's words, its stack, and the built script's text around the stack's first places (it has no source map). */
function describe({ name, message, stack = '' }: Pick<Error, 'name' | 'message' | 'stack'>): string {
  // A thrown value that is no Error has no name.
  const words = [name, message].filter((part) => part !== '').join(': ');
  const places = [...stack.matchAll(/https?:\/\/[^/\s]+\/([^\s?:]+\.js):(\d+):(\d+)/g)].slice(0, 3).map(([, path, line, column]) => {
    try {
      const text = readFileSync(join(DIST, path!), 'utf8').split('\n')[Number(line) - 1]!;
      const at = Number(column) - 1;
      return `${path}:${line}:${column}: ${text.slice(Math.max(0, at - 80), at)}<<here>>${text.slice(at, at + 80)}`;
    } catch {
      return `${path}:${line}:${column}: not in the build`;
    }
  });
  // Chromium's stack starts with the words.
  return [...(stack.startsWith(words) ? [] : [words]), stack.trimEnd(), ...places].filter((part) => part !== '').join('\n');
}

/** Reads the exceptions of the pages of `context` from now on; the function given back says them, if there were any. */
export function watchPageErrors(context: BrowserContext): () => Promise<string | undefined> {
  // In the order in which they came, which is not that of the answers.
  const errors: Array<string | undefined> = [];
  const reads: Array<Promise<void>> = [];
  context.on('console', (message) => {
    const [first] = message.type() === 'error' ? message.args() : [];
    if (first === undefined) return;
    const index = errors.push(undefined) - 1;
    // Read as it comes: a page that closes takes its values along.
    reads.push(
      first
        .evaluate((value: unknown) => (value instanceof Error ? { name: value.name, message: value.message, stack: value.stack ?? '' } : undefined))
        .then(
          (error) => void (errors[index] = error && describe(error)),
          () => undefined,
        ),
    );
  });
  context.on('weberror', (webError) => {
    const error = webError.error();
    if (!NOTICE.test(`${error.name}: ${error.message}`)) errors.push(describe(error));
  });
  return async () => {
    await Promise.race([Promise.all(reads), wait(READ_MS, undefined, { ref: false })]);
    const read = errors.filter((error) => error !== undefined);
    if (read.length === 0) return undefined;
    // Those after the first one mostly come from what it left half updated.
    return `the page threw ${read.length} exception${read.length === 1 ? '' : 's'} that LOSAT Web did not catch; it may show no more changes. The first:\n${read[0]}`;
  };
}

/** Fails the test that used `context` in `use` where its pages threw an exception that LOSAT Web did not catch. */
export async function withoutPageErrors(context: BrowserContext, use: () => Promise<void>): Promise<void> {
  const pageErrors = watchPageErrors(context);
  await use();
  const text = await pageErrors();
  if (text !== undefined) throw new Error(text);
}
