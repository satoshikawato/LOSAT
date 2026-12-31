// Holds the Data worker's reads of files while a step looks at the page: the letters of a FASTA file of the results are then
// read for as long as the step needs, as those of a long file are.
import type { Page } from '@playwright/test';
import { tellGate } from './delete-gate';

/** The BroadcastChannel that holds and releases the reads (holdReads, reads). */
const READ_GATE = 'losat-e2e-read-gate';

/**
 * Serves the Data worker with a gate in front of `Blob.prototype.arrayBuffer`, with which it reads files: while it is held
 * (reads(page, 'hold')), a read waits until reads(page, 'release'). Call it before the page loads, as holdDeletes.
 */
export async function holdReads(page: Page): Promise<void> {
  await page.context().route('**/assets/data-worker-*.js', async (route) => {
    const response = await route.fetch();
    const gate =
      `{ let held; const channel = new BroadcastChannel('${READ_GATE}'); ` +
      'channel.onmessage = ({ data }) => { ' +
      "if (data.what === 'hold' && !held) { let release; const until = new Promise((resolve) => { release = resolve; }); held = { until, release }; } " +
      "else if (data.what === 'release') { held?.release(); held = undefined; } " +
      'channel.postMessage({ done: data.what, name: data.name }); }; ' +
      'const read = Blob.prototype.arrayBuffer; ' +
      'Blob.prototype.arrayBuffer = function () { return held ? held.until.then(() => read.call(this)) : read.call(this); }; }\n';
    await route.fulfill({ response, body: gate + (await response.text()) });
  });
}

/** Holds, or releases, the reads; resolves once the Data worker has done so. */
export const reads = (page: Page, what: 'hold' | 'release'): Promise<void> => tellGate(page, READ_GATE, { what, name: 'reads' });
