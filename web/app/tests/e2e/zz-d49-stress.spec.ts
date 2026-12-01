// I-D49b reproduction only (ws, never committed): V-BR's pattern of a search of HIGH threads followed by a serial
// search of the next case, repeated PAIRS times in one page, so that the threaded runtime's thread workers are ended
// at the threaded -> serial switch many times per page.
import { expect } from '@playwright/test';
import { test } from './support/test';
import { buildHarness } from './support/browser';
import { ENGINE, NO_ENGINE_REASON } from './support/engine';
import { openHarness, startHarnessServer, type HarnessServer } from './support/harness-server';
import { harnessSearches } from './support/harness-watch';
import { searchOf, vbrCases } from './support/native';

test.skip(ENGINE === undefined, NO_ENGINE_REASON);
test.setTimeout(3_600_000);

const HIGH = Number(process.env['D49_HIGH'] ?? '32');
const PAIRS = Number(process.env['D49_PAIRS'] ?? '40');
const ONLY = (process.env['D49_CASES'] ?? '').split(',').filter((id) => id !== '');
const SKIP = ['multi.megablast', 'dc.default', 'short.default', 'e2e.blastp.fast', 'short.blastp.def', 'pyl.blastx', 'tfast.e2e.def', 'blastx.batches', 'tblastn.batches'];

let isolated: HarnessServer;
test.beforeAll(async () => {
  isolated = await startHarnessServer(await buildHarness());
});
test.afterAll(async () => {
  await isolated?.close();
});

test('d49: threaded then serial, repeated in one page', async ({ context }) => {
  const cases = vbrCases().filter((vbr) => (ONLY.length > 0 ? ONLY.includes(vbr.id) : !SKIP.includes(vbr.id)));
  const page = await openHarness(context, isolated);
  const list = [];
  for (let i = 0; i < PAIRS; i++) {
    const a = cases[i % cases.length]!;
    const b = cases[(i + 1) % cases.length]!;
    list.push({ ...searchOf(a, HIGH), id: `${i}a ${a.id} n=${HIGH}` });
    list.push({ ...searchOf(b, 1), id: `${i}b ${b.id} n=1` });
  }
  const results = await harnessSearches(page, list, { stallMs: 90_000 });
  for (const result of results) expect.soft(result.status, `${result.id}: ${result.record.error ?? ''}`).toBe('completed');
});
