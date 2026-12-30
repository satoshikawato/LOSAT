// A removed source gives its memory back (SURVEY #15): the Data worker used to keep every
// source and record table until the tab closed, so adding and removing a large input again
// and again made the tab grow without end. The test opens a FASTA of 300,000 records (37 MB)
// and removes it ten times, and compares the JavaScript memory of the page and of the Data worker
// (Chrome DevTools Protocol, once the page has drawn a frame, after a garbage collection) after
// the first round and after the last: over the nine rounds, the page and the Data worker each
// grow by less than a tenth of what one source takes (before the fix: one source a round, the
// Data worker's table and the draft's cached checks). The same file opens again each round, as
// a removed source is brought back. The record table is typed arrays, whose bytes lie outside the
// V8 heap, so the memory read here is the heap in use and the backing storage of the array
// buffers. The records are many and short so that the table is large beside the 1 MB that the
// page's heap grows by in ten rounds whatever the source. Neither figure counts the bytes of a
// Blob (a pasted text, an inflated .gz), so a File kept by mistake is not seen here; the unit
// tests see it.
// Chromium only (the protocol).
import { writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { openSearch, program } from './support/search';

test.skip(({ browserName }) => browserName !== 'chromium', 'the heap is read with the Chrome DevTools Protocol');
test.setTimeout(600_000);

const RECORDS = 300_000;
const LENGTH = 100;
const ROUNDS = 10;
const EVIDENCE = process.env['LOSAT_WEB_EVIDENCE'] || undefined;

/** RECORDS records of LENGTH nucleotides (a fixed pseudo-random sequence). */
function largeFasta(): Buffer {
  const letters = 'ACGT';
  let state = 7;
  const lines: string[] = [];
  for (let i = 0; i < RECORDS; i++) {
    let sequence = '';
    for (let j = 0; j < LENGTH; j++) {
      state = (state * 1_103_515_245 + 12_345) % 2_147_483_648;
      sequence += letters[state >>> 29]!;
    }
    lines.push(`>r${i + 1} record ${i + 1}\n${sequence}\n`);
  }
  return Buffer.from(lines.join(''));
}

interface Memory {
  /** The JavaScript heap and the array buffers of the page and of the Data worker, after a garbage collection. */
  readonly total: number;
  readonly dataWorker: number;
}

type Call = (method: string, params?: object) => Promise<unknown>;

/** Collects the garbage and reads the heap in use and the array buffers of a target (Chrome DevTools Protocol). */
async function memoryUsed(call: Call): Promise<number> {
  await call('HeapProfiler.collectGarbage');
  const { usedSize, backingStorageSize } = (await call('Runtime.getHeapUsage')) as { usedSize: number; backingStorageSize: number };
  return usedSize + backingStorageSize;
}

/**
 * The page's memory and the Data worker's, which a browser session reaches by attaching to the
 * worker's target and passing it messages (Chromium's `measureUserAgentSpecificMemory` is not
 * available in its headless shell).
 */
async function memoryProbe(page: Page): Promise<() => Promise<Memory>> {
  const pageSession = await page.context().newCDPSession(page);
  const browserSession = await page.context().browser()!.newBrowserCDPSession();
  const { targetInfos } = (await browserSession.send('Target.getTargets')) as {
    targetInfos: Array<{ targetId: string; type: string; url: string }>;
  };
  const worker = targetInfos.find((target) => target.type === 'worker' && /data-worker/.test(target.url));
  if (worker === undefined) throw new Error(`no Data worker among ${targetInfos.map((t) => `${t.type} ${t.url}`).join(', ')}`);
  const { sessionId } = (await browserSession.send('Target.attachToTarget', { targetId: worker.targetId, flatten: false })) as {
    sessionId: string;
  };
  let nextId = 1;
  const waiting = new Map<number, (message: { result?: unknown; error?: { message: string } }) => void>();
  browserSession.on('Target.receivedMessageFromTarget', (event: { sessionId: string; message: string }) => {
    if (event.sessionId !== sessionId) return;
    const message = JSON.parse(event.message) as { id?: number; result?: unknown; error?: { message: string } };
    if (message.id !== undefined) waiting.get(message.id)?.(message);
  });
  const workerCall: Call = (method, params = {}) =>
    new Promise((resolve, reject) => {
      const id = nextId++;
      waiting.set(id, (message) => {
        waiting.delete(id);
        if (message.error !== undefined) reject(new Error(`${method}: ${message.error.message}`));
        else resolve(message.result);
      });
      void browserSession.send('Target.sendMessageToTarget', { sessionId, message: JSON.stringify({ id, method, params }) });
    });
  const pageCall: Call = (method, params) => pageSession.send(method as 'Runtime.getHeapUsage', params as never);
  return async () => {
    // The page draws two frames first. The click on Remove starts a CSS transition of the button
    // (styles.css gives buttons transitions of their colours and of the `:active` scale), and
    // Chromium keeps the transition of a removed element in the document's animation timeline until
    // it next updates the animations, in the next frame. Until then the transition holds the removed
    // button, whose Vue click handler holds its card, the card its source and the source its record
    // table (24.3 to 24.8 MB of the page's 29 MB when the table was objects). On CI that frame
    // sometimes came after the heap was read (2 of 41 CI jobs on 2026-11-15/16 failed with the last round 24.8 MB up; in their
    // traces it came 46 to 58 ms after the click in every round that read high, and within the
    // reading in every round that read low).
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    const dataWorker = await memoryUsed(workerCall);
    return { total: (await memoryUsed(pageCall)) + dataWorker, dataWorker };
  };
}

const mb = (bytes: number) => Math.round(bytes / 1e5) / 10;

test('adding and removing a large source ten times does not make the tab grow', async ({ page }) => {
  await openSearch(page);
  expect(await page.evaluate(() => crossOriginIsolated)).toBe(true);
  await program(page, 'blastn');
  const fasta = largeFasta();
  const memory = await memoryProbe(page);
  const rounds: Array<{ round: number; held: Memory; removed: Memory }> = [];
  for (let round = 1; round <= ROUNDS; round++) {
    // Not openFiles: its 30 s wait for the index is too short for this file on a loaded machine.
    await page.getByTestId('query-files').setInputFiles({ name: 'large.fa', mimeType: 'text/plain', buffer: fasta });
    await expect(page.getByTestId('query-source-0')).toHaveAttribute('data-status', 'ready', { timeout: 120_000 });
    await expect(page.getByTestId('query-source-0-summary')).toHaveText('300,000 records · 30,000,000 nt');
    await expect(page.getByTestId('query-source-0-check')).toHaveAttribute('data-check', 'ok', { timeout: 120_000 });
    const held = await memory();
    await page.getByTestId('query-source-0-remove').click();
    await expect(page.locator('[data-testid^="query-source-"][data-status]')).toHaveCount(0);
    rounds.push({ round, held, removed: await memory() });
  }
  const first = rounds[0]!;
  const last = rounds.at(-1)!;
  const table = first.held.total - first.removed.total;
  const growth = last.removed.total - first.removed.total;
  const workerGrowth = last.removed.dataWorker - first.removed.dataWorker;
  const summary = {
    records: RECORDS,
    bytes: fasta.length,
    rounds: rounds.map((r) => ({
      round: r.round,
      heldMB: mb(r.held.total),
      removedMB: mb(r.removed.total),
      dataWorkerHeldMB: mb(r.held.dataWorker),
      dataWorkerRemovedMB: mb(r.removed.dataWorker),
    })),
    oneSourceMB: mb(table),
    growthMB: mb(growth),
    dataWorkerGrowthMB: mb(workerGrowth),
  };
  console.log(JSON.stringify(summary));
  if (EVIDENCE !== undefined) writeFileSync(join(EVIDENCE, 'source-memory-chromium.json'), `${JSON.stringify(summary, null, 2)}\n`);
  expect(table).toBeGreaterThan(5e6);
  expect(growth).toBeLessThan(table / ROUNDS);
  expect(workerGrowth).toBeLessThan(first.held.dataWorker / ROUNDS);
});
