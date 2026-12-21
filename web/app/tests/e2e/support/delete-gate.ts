// Holds the Data worker's removal of a saved file while a step looks at the page (review r3 L2 of #2023): a Delete then
// runs for as long as the step needs, as one does in a browser whose storage is slow to answer.
import { expect, type Locator, type Page } from '@playwright/test';

/** The BroadcastChannel that holds and releases a removal (holdDeletes, deletes). */
const DELETE_GATE = 'losat-e2e-delete-gate';

/**
 * Serves the Data worker with a gate in front of `FileSystemDirectoryHandle.prototype.removeEntry`: while a name is held
 * (deletes(page, 'hold', name)), its removal waits until deletes(page, 'release', name). The saved counts of a taxonomy ID
 * are the folder named by the ID, an Example set's copy the entry named by the set's id. Call it before the page loads, as
 * holdStorage (window-masker-taxid.spec.ts) is.
 */
export async function holdDeletes(page: Page): Promise<void> {
  await page.context().route('**/assets/data-worker-*.js', async (route) => {
    const response = await route.fetch();
    const gate =
      `{ const held = new Map(); const channel = new BroadcastChannel('${DELETE_GATE}'); ` +
      'channel.onmessage = ({ data }) => { ' +
      "if (data.what === 'hold' && !held.has(data.name)) { let release; const until = new Promise((resolve) => { release = resolve; }); held.set(data.name, { until, release }); } " +
      "else if (data.what === 'release') { held.get(data.name)?.release(); held.delete(data.name); } " +
      'channel.postMessage({ done: data.what, name: data.name }); }; ' +
      "if (typeof FileSystemDirectoryHandle === 'function') { const remove = FileSystemDirectoryHandle.prototype.removeEntry; " +
      'FileSystemDirectoryHandle.prototype.removeEntry = function (name, ...rest) { const hold = held.get(String(name)); ' +
      'return hold ? hold.until.then(() => remove.call(this, name, ...rest)) : remove.call(this, name, ...rest); }; } }\n';
    await route.fulfill({ response, body: gate + (await response.text()) });
  });
}

/** Holds, or releases, the removal of the entry `name`; resolves once the Data worker has done so. */
export const deletes = (page: Page, what: 'hold' | 'release', name: string): Promise<void> => tellGate(page, DELETE_GATE, { what, name });

/** Sends `message` to the gate of a worker that listens on `channelName`; resolves once the worker has answered it. */
export async function tellGate(page: Page, channelName: string, message: { readonly what: string; readonly name: string }): Promise<void> {
  await page.evaluate(
    ([name, sent]) =>
      new Promise<void>((resolve) => {
        const channel = new BroadcastChannel(name);
        channel.onmessage = ({ data }: MessageEvent<{ done: string; name: string }>) => {
          if (data.done !== sent.what || data.name !== sent.name) return;
          channel.close();
          resolve();
        };
        channel.postMessage(sent);
      }),
    [channelName, message] as const,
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
