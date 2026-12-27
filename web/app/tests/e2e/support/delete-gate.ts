// Holds the Data worker's removal of a saved file while a step looks at the page (review r3 L2 of #2023): a Delete then
// runs for as long as the step needs, as one does in a browser whose storage is slow to answer.
import { expect, type Locator, type Page, type Worker } from '@playwright/test';

/** The BroadcastChannel that holds and releases a removal (holdDeletes, deletes). */
const DELETE_GATE = 'losat-e2e-delete-gate';
/** The script of the Data worker, as the route below serves it. */
const DATA_WORKER = /\/assets\/data-worker-[^/]*\.js(?:\?|$)/;

/**
 * Serves the Data worker with a gate in front of `FileSystemDirectoryHandle.prototype.removeEntry`: while a name is held
 * (deletes(page, 'hold', name)), its removal waits until deletes(page, 'release', name). The saved counts of a taxonomy ID
 * are the folder named by the ID, an Example set's copy the entry named by the set's id. Call it before the page loads, as
 * holdStorage (window-masker-taxid.spec.ts) is. The route serves every page of the context: each page's Data worker holds
 * and releases, and answers with its own name (`losatDeleteGate`), so that deletes waits for the page's own one.
 */
export async function holdDeletes(page: Page): Promise<void> {
  await page.context().route('**/assets/data-worker-*.js', async (route) => {
    const response = await route.fetch();
    const gate =
      `{ const held = new Map(); const gate = crypto.randomUUID(); globalThis.losatDeleteGate = gate; const channel = new BroadcastChannel('${DELETE_GATE}'); ` +
      'channel.onmessage = ({ data }) => { ' +
      "if (data.what === 'hold' && !held.has(data.name)) { let release; const until = new Promise((resolve) => { release = resolve; }); held.set(data.name, { until, release }); } " +
      "else if (data.what === 'release') { held.get(data.name)?.release(); held.delete(data.name); } " +
      'channel.postMessage({ done: data.what, name: data.name, gate }); }; ' +
      "if (typeof FileSystemDirectoryHandle === 'function') { const remove = FileSystemDirectoryHandle.prototype.removeEntry; " +
      'FileSystemDirectoryHandle.prototype.removeEntry = function (name, ...rest) { const hold = held.get(String(name)); ' +
      'return hold ? hold.until.then(() => remove.call(this, name, ...rest)) : remove.call(this, name, ...rest); }; } }\n';
    await route.fulfill({ response, body: gate + (await response.text()) });
  });
}

/**
 * Holds, or releases, the removal of the entry `name` in every Data worker of the context; resolves once the page's own
 * one, which runs the page's Deletes, has done so (review 1 N3 of #2197: with two pages, the first answer could be the
 * other page's worker's).
 */
export async function deletes(page: Page, what: 'hold' | 'release', name: string): Promise<void> {
  const worker: Worker | undefined = page.workers().find((each) => DATA_WORKER.test(each.url()));
  if (worker === undefined) throw new Error('the page has no Data worker yet');
  const gate = await worker.evaluate(() => (globalThis as { losatDeleteGate?: string }).losatDeleteGate);
  if (gate === undefined) throw new Error('the Data worker has no delete gate: call holdDeletes before the page loads');
  await tellGate(page, DELETE_GATE, { what, name }, gate);
}

/**
 * Sends `message` to the gates of the workers that listen on `channelName`; resolves once one has answered it: with
 * `gate`, the one that answers with that name.
 */
export async function tellGate(page: Page, channelName: string, message: { readonly what: string; readonly name: string }, gate?: string): Promise<void> {
  await page.evaluate(
    ([name, sent, own]) =>
      new Promise<void>((resolve) => {
        const channel = new BroadcastChannel(name);
        channel.onmessage = ({ data }: MessageEvent<{ done: string; name: string; gate?: string }>) => {
          if (data.done !== sent.what || data.name !== sent.name || (own !== undefined && data.gate !== own)) return;
          channel.close();
          resolve();
        };
        channel.postMessage(sent);
      }),
    [channelName, message, gate] as const,
  );
}

/**
 * The blank height under a line's rows: the line's height less that of its rows, from its top to its lowest item's
 * bottom. A line that keeps a least height taller than its rows has one (review r4 L2 of #2023). An Example set's words
 * and links are in a child that has no box of its own (`display: contents`) and stands for them.
 */
export function bandBelow(line: Locator): Promise<number> {
  return line.evaluate((element) => {
    const items = [...element.children].flatMap((child) => (getComputedStyle(child).display === 'contents' ? [...child.children] : [child]));
    const box = element.getBoundingClientRect();
    return box.bottom - Math.max(box.top, ...items.map((item) => item.getBoundingClientRect().bottom));
  });
}

/** Whether the line's sentence, its second item, is on a row below the button, its first (items as in bandBelow). */
export function sentenceBelow(line: Locator): Promise<boolean> {
  return line.evaluate((element) => {
    const items = [...element.children].flatMap((child) => (getComputedStyle(child).display === 'contents' ? [...child.children] : [child]));
    const [button, sentence] = items;
    if (!button?.matches('button') || sentence === undefined) throw new Error('the line has no button before its sentence');
    return sentence.getBoundingClientRect().top >= button.getBoundingClientRect().bottom;
  });
}

/**
 * Narrows the page to the widest at which the line's sentence is on the row below its button, and returns that width: the
 * shorter words of the line's next state have the most room beside the button there, however the system draws the font.
 */
export async function narrowUntilBelow(page: Page, line: Locator): Promise<number> {
  let below = 320;
  let beside = 800;
  while (beside - below > 1) {
    const width = Math.floor((below + beside) / 2);
    await page.setViewportSize({ width, height: 844 });
    if (await sentenceBelow(line)) below = width;
    else beside = width;
  }
  await page.setViewportSize({ width: below, height: 844 });
  expect(await sentenceBelow(line), `the sentence is below the button at ${below} px`).toBe(true);
  return below;
}
