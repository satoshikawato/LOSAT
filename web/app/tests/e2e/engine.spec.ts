// The real engine in the browsers (S09, plan §6.2 V-BR and the S10 contracts): the S10
// contract suites against the adapter's serial reactor and the Engine worker; V-BR,
// searches through the application compared with the native CLI of the same commit and
// with NCBI's frozen bytes (TD-5) at 1 to 32 threads; the retained subject (R1); cancel
// and recovery; renewal of the runtime; and the serial fallback. Every project (Chromium,
// Firefox, WebKit) runs them, on a harness server (support/harness-server.ts). The
// storage-full cases need the Chrome DevTools Protocol to set the quota and run in
// contracts.spec.ts; here they are skipped with that reason.
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { expect, type BrowserContext } from '@playwright/test';
import type { OutputFormat } from 'losat/domain';
import { test } from './support/test';
import { expectedOutcomes, outcomes } from '../contract/contract';
import { RUN_OUTPUT_CASES } from '../contract/run-output.contract';
import type { SearchCase } from './harness/engine';
import { buildHarness, type HarnessFiles } from './support/browser';
import { ENGINE, NO_ENGINE_REASON } from './support/engine';
import { openHarness, REPOSITORY, startHarnessServer, type HarnessServer } from './support/harness-server';
import { harnessSearches, watched } from './support/harness-watch';
import { manifestCase, NATIVE, nativeExpectation, NO_NATIVE_REASON, searchOf, vbrCases, type VbrCase } from './support/native';

test.skip(ENGINE === undefined, NO_ENGINE_REASON);
test.setTimeout(900_000);

/** Where the tests write their records for the gate record (docs/evidence/losat_web_w1). */
const EVIDENCE = process.env['LOSAT_WEB_EVIDENCE'] || undefined;
const FORMATS: readonly OutputFormat[] = [0, 6, 7];
/**
 * The thread counts of V-BR (WA-RS-03). Auto (web/packages/losat/src/infra/engine-worker/policy.ts) and the Threads list
 * choose any count from 1 to 32, and a run's mark is Supported only at a count that was checked
 * (domain/verification.ts). Every case runs on the serial path and on the threaded path at 2, 4,
 * 8, 16 and 32 threads; one case of each program also runs at every other count.
 */
const VBR_THREADS: readonly number[] = [1, 2, 4, 8, 16, 32];
const OTHER_THREADS: readonly number[] = Array.from({ length: 32 }, (_, i) => i + 1).filter((n) => !VBR_THREADS.includes(n));
/**
 * The case of each program that runs at OTHER_THREADS: one whose work the thread count divides
 * (several records, query batches, the threaded module's own reducer).
 */
const EVERY_COUNT_CASES: readonly string[] = ['multi.megablast', 'e2e.blastp.fast', 'blastx.batches', 'tblastn.batches', 'tblastx.threaded-direct'];
/**
 * The defaults of the search form's tasks (WA-RS-03), run in a page of their own: in WebKit 26.5,
 * a page that had run some 95 searches failed the next dc-megablast search with "ran out of
 * memory" (memory.grow refused) at every thread count, which a new page does not.
 */
const TASK_DEFAULT_CASES: readonly string[] = ['multi.megablast', 'dc.default', 'short.default', 'e2e.blastp.fast', 'short.blastp.def', 'pyl.blastx', 'tfast.e2e.def'];

let harness: HarnessFiles;
let isolated: HarnessServer;
let notIsolated: HarnessServer;

/**
 * A TBLASTN search of several query batches (62,500 residues of NZ_CP006932's proteins
 * against 437,500 nt of its genome), as files in a directory of their own: the query is
 * searched in batches of 20,000 residues, all on the run's thread pool. The directory is
 * made by the worker that runs these tests and removed after them.
 */
let batchesDir: string | undefined;
function writeBatchInputs(): Map<string, Uint8Array> {
  batchesDir = mkdtempSync(join(tmpdir(), 'losat-web-batches-'));
  const read = (path: string) => readFileSync(join(REPOSITORY, path), 'utf8');
  let query = '';
  let residues = 0;
  for (const record of read('LOSAT/tests/fasta/NZ_CP006932.faa').split(/^>/m).slice(1)) {
    if (residues >= 62_500) break;
    query += `>${record}`;
    residues += record.split('\n').slice(1).join('').replace(/\s/g, '').length;
  }
  const [header, ...lines] = read('LOSAT/tests/fasta/NZ_CP006932.fasta').split('\n');
  const subject = `${header}\n${lines.join('').slice(0, 437_500).replace(/(.{70})/g, '$1\n')}\n`;
  const files = new Map([
    ['batches_query.faa', new TextEncoder().encode(query)],
    ['batches_subject.fasta', new TextEncoder().encode(subject)],
  ]);
  for (const [name, bytes] of files) writeFileSync(join(batchesDir, name), bytes);
  return files;
}

test.beforeAll(async () => {
  harness = await buildHarness();
  isolated = await startHarnessServer(harness, { extra: writeBatchInputs() });
  notIsolated = await startHarnessServer(harness, { isolated: false });
});

test.afterAll(async () => {
  await isolated?.close();
  await notIsolated?.close();
  if (batchesDir !== undefined) rmSync(batchesDir, { recursive: true, force: true });
});

const failures = (results: ReadonlyArray<{ ok: boolean }>) => results.filter((result) => !result.ok);

function record(name: string, browser: string, value: unknown): void {
  if (EVIDENCE !== undefined) writeFileSync(join(EVIDENCE, `${name}-${browser}.json`), `${JSON.stringify(value, null, 2)}\n`);
}

interface Outputs {
  readonly id: string;
  readonly argv?: readonly string[];
  readonly sha256: Partial<Record<OutputFormat, string>>;
  readonly diagnosticsSha256?: string;
}

/** Compares one search's stored outputs with the native CLI and NCBI's frozen bytes. */
function expectOutputs(vbr: VbrCase, result: Outputs) {
  const native = nativeExpectation(result.argv!, vbr.cwd);
  const frozen: Partial<Record<OutputFormat, boolean>> = {};
  for (const format of FORMATS) {
    expect.soft(result.sha256[format], `${result.id} outfmt ${format} = native CLI`).toBe(native.sha256[format]);
    const fixed = vbr.frozen[format];
    if (fixed === undefined) continue;
    frozen[format] = result.sha256[format] === fixed.sha256;
    expect.soft(result.sha256[format], `${result.id} outfmt ${format} = NCBI frozen`).toBe(fixed.sha256);
  }
  expect.soft(result.diagnosticsSha256, `${result.id} diagnostics = native CLI standard error`).toBe(native.stderrSha256);
  return { native: native.sha256, frozen };
}

test('record scanner contract: the serial reactor', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const results = await page.evaluate(() => window.losatHarness!.engine.recordScanner());
  expect(failures(results)).toEqual([]);
  expect(results.length).toBeGreaterThan(20);
});

/**
 * A search strategy file (kind 3 of `file_begin`; line RG item F2-4) in the browser: the serial
 * reactor imports it as the CLI does, and the report, the tabular formats and the warnings equal
 * the native CLI's of the same commit, whose bytes for these strategies are NCBI's (the import
 * fixtures of LOSAT/tests/fixtures/strategy/import).
 */
const STRATEGY_FIXTURES = 'LOSAT/tests/fixtures/strategy/import/ss';
const EMPTY_SHA256 = 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855';
for (const program of ['blastn', 'blastp', 'blastx', 'tblastn', 'tblastx'] as const) {
  test(`search strategy file (kind 3): ${program} imports its queries and subjects`, async ({ context }) => {
    const file = `${program}.sub.ss`;
    const bytes = Array.from(readFileSync(join(REPOSITORY, STRATEGY_FIXTURES, file)));
    const page = await openHarness(context, isolated);
    const result = await watched(
      page,
      ({ program, file, bytes }) => window.losatHarness!.engine.strategySearch({ program, name: file, strategy: new Uint8Array(bytes), options: [] }),
      { program, file, bytes },
    );
    expect(result.error).toBeUndefined();
    expect(result.kind).toBe('search_strategy');
    expect(result.registerInputs).toBe(true);
    expect(result.queryRecords).toBeGreaterThan(0);
    expect(result.subjectRecords).toBeGreaterThan(0);
    const native = nativeExpectation([program, '-import_search_strategy', file], STRATEGY_FIXTURES);
    for (const format of FORMATS) {
      expect(result.sha256![format], `${program} outfmt ${format} = native CLI`).toBe(native.sha256[format]);
    }
    expect(result.sha256![3] ?? EMPTY_SHA256, `${program} warnings = native CLI standard error`).toBe(native.stderrSha256);
  });
}

test('search strategy file (kind 3): a file that is not a strategy is the CLI\'s error', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const bytes = Array.from(new TextEncoder().encode('not a strategy'));
  const result = await watched(
    page,
    ({ bytes }) => window.losatHarness!.engine.strategySearch({ program: 'blastp', name: 'x.ss', strategy: new Uint8Array(bytes), options: [] }),
    { bytes },
  );
  expect(result.kind).toBe('search_strategy');
  expect(result.error ?? '').toContain('Failed to read search strategy');
});

for (const threads of [1, 4]) {
  test(`engine input contract: the real EngineGateway at ${threads} thread(s)`, async ({ context }) => {
    const page = await openHarness(context, isolated);
    const results = await page.evaluate(
      (n) =>
        window.losatHarness!.engine.engineInput({
          argv: ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-task', 'blastn'],
          query: '>q1 first\nACGTTGCAAGGCTTAACCGGTTAAACCCGGGTTTAAACGTACGTAGC\n>q2\nTAGCTAGGATCCGATCGATTAGCATGCATGCAAATTTGGGCCC\n',
          subject:
            '>s1\nACGTTGCAAGGCTTAACCGGTTAAACCCGGGTTTAAACGTACGTAGCTAGCTAGGATCCGATCGATTAGCATGCATGCAAATTTGGGCCC\n' +
            '>s2 second\nTTTTGGGGCCCCAAAATTTTGGGGCCCCAAAA\n',
          queryRecords: [
            { id: 'q1', length: 47 },
            { id: 'q2', length: 43 },
          ],
          subjectRecords: [
            { id: 's1', length: 90 },
            { id: 's2', length: 32 },
          ],
          threads: n,
        }),
      threads,
    );
    expect(failures(results)).toEqual([]);
    expect(results).toHaveLength(4);
  });
}

test('run output contract: the writer in the Engine worker, the real Data worker (without storage full)', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const { results } = await page.evaluate(() => window.losatHarness!.engine.runOutputEngine());
  // The storage-full case is skipped: this page cannot set the quota. The Data worker refuses the run's commit
  // there, not the Engine worker, which only passes the bytes on (contracts.spec.ts runs it).
  expect(outcomes(results)).toEqual(expectedOutcomes(RUN_OUTPUT_CASES, ['quota']));
});

/** Runs V-BR searches (each case at each of its thread counts), checks them, and returns the record's rows. */
async function vbrSearches(context: BrowserContext, runs: readonly (readonly [VbrCase, number])[]): Promise<unknown[]> {
  const page = await openHarness(context, isolated);
  const list: SearchCase[] = runs.map(([vbr, threads]) => searchOf(vbr, threads));
  const results = await harnessSearches(page, list);
  const rows = [];
  for (const [i, result] of results.entries()) {
    const [vbr, threads] = runs[i]!;
    expect.soft(result.status, `${result.id}: ${result.record.error ?? ''}`).toBe('completed');
    if (result.status !== 'completed') continue;
    expect.soft(result.record.runtimePath, `${result.id} ${result.record.fallbackReason ?? ''}`).toBe(threads === 1 ? 'serial' : 'threaded');
    expect.soft(result.record.threads, result.id).toBe(threads);
    expect.soft(result.hitsMatchRows, `${result.id} HSP records`).toBe(true);
    const compared = expectOutputs(vbr, result);
    rows.push({
      id: result.id,
      argv: result.argv,
      runtimePath: result.record.runtimePath,
      threads: result.record.threads,
      engineBuild: result.record.engineBuild,
      sha256: result.sha256,
      native: compared.native,
      frozenMatch: compared.frozen,
      hits: result.hits,
      elapsedMs: Math.round(result.elapsedMs),
      memory: result.record.memory,
    });
  }
  return rows;
}

test('V-BR: searches through the application give the expected bytes at 1, 2, 4, 8, 16 and 32 threads', async ({ context, browserName }) => {
  test.skip(NATIVE === undefined, NO_NATIVE_REASON);
  const cases = vbrCases().filter((vbr) => !TASK_DEFAULT_CASES.includes(vbr.id));
  const runs = cases.flatMap((vbr) => VBR_THREADS.map((threads) => [vbr, threads] as const));
  record('v-br', browserName, await vbrSearches(context, runs));
});

test('V-BR: the defaults of the tasks give the expected bytes at 1, 2, 4, 8, 16 and 32 threads', async ({ context, browserName }) => {
  test.skip(NATIVE === undefined, NO_NATIVE_REASON);
  const cases = vbrCases().filter((vbr) => TASK_DEFAULT_CASES.includes(vbr.id));
  expect(cases.map((vbr) => vbr.id)).toEqual(TASK_DEFAULT_CASES);
  const runs = cases.flatMap((vbr) => VBR_THREADS.map((threads) => [vbr, threads] as const));
  record('v-br-defaults', browserName, await vbrSearches(context, runs));
});

// One search of each program at every other thread count up to 32, each program in a page of its own.
if (new Set(vbrCases().filter((vbr) => EVERY_COUNT_CASES.includes(vbr.id)).map((vbr) => vbr.program)).size !== 5) throw new Error('EVERY_COUNT_CASES: one case of each program');
for (const id of EVERY_COUNT_CASES) {
  test(`V-BR: ${id} gives the expected bytes at every other thread count up to 32`, async ({ context, browserName }) => {
    test.skip(NATIVE === undefined, NO_NATIVE_REASON);
    const vbr = vbrCases().find((candidate) => candidate.id === id)!;
    record(`v-br-counts-${id}`, browserName, await vbrSearches(context, OTHER_THREADS.map((threads) => [vbr, threads] as const)));
  });
}

test('R1: searches of one subject with other queries and options reuse it and give the expected bytes', async ({ context, browserName }) => {
  test.skip(NATIVE === undefined, NO_NATIVE_REASON);
  const page = await openHarness(context, isolated);
  // The same subject file and dataset revision; the query or the options change.
  const steps: Array<readonly [VbrCase, number, boolean]> = [
    [manifestCase('multi.blastn', ['multi.blastn']), 1, false],
    [manifestCase('multi.megablast', ['multi.megablast']), 1, true],
    [manifestCase('iupac.beyond_table.blastn', ['scoring.beyond_table_iupac.blastn']), 1, true],
    [manifestCase('rna.megablast', ['input.rna.megablast']), 1, true],
    [manifestCase('multi.mts3.blastn', ['multi.mts3.blastn']), 1, true],
    // The threaded module is another instance: it registers the subject once.
    [manifestCase('multi.ws7_e1000.blastn', ['multi.ws7_e1000.blastn']), 4, false],
    [manifestCase('multi.besthit.blastn', ['multi.besthit.blastn']), 4, true],
    // Another program reads the subject on its own.
    [manifestCase('tblastx.multi', ['tblastx.multi.0', 'tblastx.multi.7']), 1, false],
    [manifestCase('tblastx.batch', ['tblastx.batch.0', 'tblastx.batch.7']), 1, true],
    [manifestCase('tblastx.mts1', ['tblastx.mts1.0', 'tblastx.mts1.7']), 4, false],
    [manifestCase('tblastx.thrwin', ['tblastx.thrwin.0']), 4, true],
  ];
  const list = steps.map(([vbr, threads]) => searchOf(vbr, threads));
  const results = await watched(page, (searches) => window.losatHarness!.engine.retention(searches), list, { total: list.length });
  const rows = [];
  for (const [i, result] of results.entries()) {
    const [vbr, threads, retained] = steps[i]!;
    expect.soft(result.error, result.id).toBeUndefined();
    if (result.error !== undefined) continue;
    expect.soft(result.runtime?.subjectRetained, `${result.id} retained`).toBe(retained);
    expect.soft(result.runtime?.threads, result.id).toBe(threads);
    const compared = expectOutputs(vbr, result);
    rows.push({
      id: result.id,
      argv: result.argv,
      retained: result.runtime?.subjectRetained,
      sha256: result.sha256,
      native: compared.native,
      frozenMatch: compared.frozen,
      memory: result.runtime?.memory,
    });
  }
  record('r1', browserName, rows);
});

test('a run of several searches or query batches runs threaded from a new runtime', async ({ context }) => {
  // The first threaded search of a runtime, whose thread workers are one set: the query
  // batches, and the two searches of -num_alignments (outfmt 0 has another hit list size than
  // 6 and 7), all run on the run's one thread pool (with_run_pool).
  const page = await openHarness(context, isolated);
  const batches: VbrCase = {
    id: 'tblastn.query_batches',
    program: 'tblastn',
    options: [],
    cwd: batchesDir!,
    query: 'batches_query.faa',
    subject: 'batches_subject.fasta',
    frozen: {},
  };
  const twoSearches: VbrCase = { ...batches, id: 'tblastn.query_batches.num_alignments', options: ['-num_alignments', '3'] };
  const file = (name: string) => ({ url: `/__extra/${name}`, name });
  for (const vbr of [batches, twoSearches]) {
    const outputs: string[] = [];
    for (const threads of [2, 4]) {
      const search: SearchCase = { ...searchOf(vbr, threads), query: file(vbr.query), subject: file(vbr.subject) };
      // A new application (a session with its own options), so that this is the first search of its runtime.
      const [result] = await harnessSearches(page, [search], { renewal: {} });
      expect(result!.status, result!.record.error).toBe('completed');
      expect(result!.record.runtimePath).toBe('threaded');
      expect(result!.record.threads).toBe(threads);
      outputs.push(JSON.stringify(result!.sha256));
      // The two searches' CLI warnings differ by format (abi_v2.md §8), which nativeExpectation
      // does not take; V-ABI (web/adapter/tests/v_abi.js) compares such runs with the native CLI.
      if (NATIVE !== undefined && vbr === batches) expectOutputs(vbr, result!);
    }
    expect(outputs[1], `${vbr.id}: the same bytes at 2 and 4 threads`).toBe(outputs[0]);
  }
});

test('a search after the engine prepared for it runs in the prepared runtime with the expected bytes', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const vbr = vbrCases()[0]!;
  for (const [threads, afterMs] of [[1, 0], [4, 0], [4, 1500]] as const) {
    const result = await watched(page, ([s, ms]) => window.losatHarness!.engine.preparedSearch(s, ms), [searchOf(vbr, threads), afterMs] as const);
    expect(result.status, result.record.error).toBe('completed');
    expect(result.sha256[0]).toBe(vbr.frozen[0]!.sha256);
    expect(result.record.runtimeGeneration).toBe(1);
    expect(result.record.runtimePath).toBe(threads === 1 ? 'serial' : 'threaded');
    expect(result.record.threads).toBe(threads);
    if (NATIVE !== undefined) expectOutputs(vbr, result);
  }
});

test('a cancelled search ends its runtime; the next search runs in a new one with the expected bytes', async ({ context, browserName }) => {
  const page = await openHarness(context, isolated);
  const next = vbrCases()[0]!;
  const long: SearchCase = {
    id: 'long tblastx',
    program: 'tblastx',
    options: [],
    query: { url: '/__files/LOSAT/tests/fasta/MjeNMV.fasta', name: 'MjeNMV.fasta' },
    subject: { url: '/__files/LOSAT/tests/fasta/MelaMJNV.fasta', name: 'MelaMJNV.fasta' },
    threads: 4,
  };
  const rows = [];
  for (const threads of [1, 4]) {
    const result = await watched(page, ([a, b]) => window.losatHarness!.engine.cancelThenSearch(a, b), [{ ...long, threads }, searchOf(next, threads)] as const);
    expect(result.cancelled.status).toBe('cancelled');
    expect(result.next.status, result.next.record.error).toBe('completed');
    expect(result.next.sha256[0]).toBe(next.frozen[0]!.sha256);
    expect(result.next.record.runtimeGeneration).toBe(2);
    expect(result.next.record.runtimePath).toBe(threads === 1 ? 'serial' : 'threaded');
    // A cancel during a threaded search ends the runtime once the keeper grew its memory.
    expect(result.runtimeEnds).toEqual([threads === 1 ? 'at-once' : 'grown']);
    if (NATIVE !== undefined) expectOutputs(next, result.next);
    rows.push({ threads, cancelMs: Math.round(result.cancelMs), nextPrepareMs: Math.round(result.nextPrepareMs) });
    console.log(`cancel n=${threads}: cancelled in ${Math.round(result.cancelMs)} ms; next search prepared in ${Math.round(result.nextPrepareMs)} ms`);
  }
  record('cancel', browserName, rows);
});

test('an instance that stops during a search ends its runtime', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const vbr = vbrCases()[0]!;
  for (const threads of [1, 4]) {
    const result = await watched(page, (s) => window.losatHarness!.engine.stopDuringSearch(s), searchOf(vbr, threads));
    expect(result.stopped.status).toBe('failed');
    expect(result.stopped.record.error).toContain('a test stopped the engine at its first output');
    // A serial instance is never in use as a threaded one. On 4 threads the engine writes its
    // outputs after its pool's threads have been joined (web/adapter/src/run.rs, with_run_pool),
    // so whether one of them has not yet returned when the Gateway ends the runtime is a matter
    // of timing; the use count decides it either way (instance-use.ts, and the unit tests).
    expect(result.runtimeEnds).toHaveLength(1);
    if (threads === 1) expect(result.runtimeEnds).toEqual(['at-once']);
    else expect(['at-once', 'grown']).toContain(result.runtimeEnds[0]);
  }
});

test('a cancel while the threaded instance warms up ends its runtime once the keeper grew the memory', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const vbr = vbrCases()[0]!;
  const result = await watched(page, (s) => window.losatHarness!.engine.cancelDuringWarmUp(s), searchOf(vbr, 4));
  expect(result.cancelled).toBe('cancelled');
  // A warm-up sends no message, but its calls into the threaded instance are a use of it
  // (instance-use.ts): the Gateway ends the runtime after the keeper's grow, not at once.
  expect(result.runtimeEnds).toEqual(['grown']);
  expect(result.next.status, result.next.record.error).toBe('completed');
  expect(result.next.record.runtimeGeneration).toBe(2);
  expect(result.next.record.runtimePath).toBe('threaded');
  expect(result.next.sha256[0]).toBe(vbr.frozen[0]!.sha256);
});

test('a runtime renewed after every search gives the same bytes and registers the subject again', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const vbr = vbrCases()[1]!;
  // The same subject revision, so that a warm runtime would reuse it (R1); 1, 1, 4, 4
  // threads, so that without renewal the second search of each module reuses it.
  const list: SearchCase[] = [1, 1, 4, 4].map((threads, i) => ({ ...searchOf(vbr, threads), id: `renewed ${i} n=${threads}` }));
  const warm = await watched(page, (cases) => window.losatHarness!.engine.retention(cases), list, { total: list.length });
  expect(warm.map((result) => result.runtime?.subjectRetained)).toEqual([false, true, false, true]);
  expect(warm.map((result) => result.runtime?.runtimeGeneration)).toEqual([1, 1, 1, 1]);
  const renewed = await watched(page, (cases) => window.losatHarness!.engine.retention(cases, { renewal: { maxRuns: 1 } }), list, { total: list.length });
  expect(renewed.map((result) => result.error)).toEqual([undefined, undefined, undefined, undefined]);
  expect(renewed.map((result) => result.runtime?.runtimeGeneration)).toEqual([1, 2, 3, 4]);
  expect(renewed.map((result) => result.runtime?.memory?.instanceRuns)).toEqual([1, 1, 1, 1]);
  expect(renewed.map((result) => result.runtime?.subjectRetained)).toEqual([false, false, false, false]);
  for (const result of [...warm, ...renewed]) {
    expect(result.sha256[0], result.id).toBe(vbr.frozen[0]!.sha256);
    if (NATIVE !== undefined) expectOutputs(vbr, result);
  }
});

test('threaded runtimes started one after another in one page all run threaded: an ended runtime does not keep its shared memory alive', async ({ context }) => {
  const page = await openHarness(context, isolated);
  const vbr = vbrCases()[1]!;
  // More runtimes than one page of WebKit 26.5 (build 2311 of Playwright 1.61.1, Linux) held shared memories of the
  // threaded module at once (15 of 4 GiB): a memory that an ended runtime leaves alive until a
  // thread collects it takes the place of a later one.
  const list: SearchCase[] = Array.from({ length: 32 }, (_, i) => ({ ...searchOf(vbr, 2), id: `runtime ${i + 1} n=2` }));
  const renewed = await watched(page, (cases) => window.losatHarness!.engine.retention(cases, { renewal: { maxRuns: 1 } }), list, { total: list.length });
  expect(renewed.map((result) => `${result.id}: ${result.error ?? result.runtime?.fallbackReason ?? result.runtime?.path}`)).toEqual(
    list.map((search) => `${search.id}: threaded`),
  );
  expect(renewed.map((result) => result.runtime?.runtimeGeneration)).toEqual(list.map((_, i) => i + 1));
  for (const result of renewed) expect(result.sha256[0], result.id).toBe(vbr.frozen[0]!.sha256);
});

test('a search of a list that does not end fails the test at once, with the step of its run and the browser threads', async ({ context }) => {
  // The watch of support/harness-watch.ts (line WQA's D38): the query's request is held, so the search never reaches
  // the queue; the second search never starts.
  const page = await openHarness(context, isolated);
  const vbr = vbrCases().find((candidate) => candidate.id === 'width.blastp')!;
  const search = searchOf(vbr, 1);
  await page.route(`**${search.query.url}`, () => undefined);
  const started = Date.now();
  const error = await harnessSearches(page, [search, searchOf(vbr, 2)], { stallMs: 3_000 }).then(
    () => undefined,
    (thrown: unknown) => thrown,
  );
  expect(error).toBeInstanceOf(Error);
  expect((error as Error).message).toMatch(/^Search 1 of 2, width\.blastp n=1, did not end in \d+\.\d s\nIts run: not queued yet: the harness was fetching its input files\.\nThe page's workers:\n  losat-data #1: started /);
  // The page's renderer is named by its process, id, share of a CPU and state (Chromium's `--type=renderer`, Firefox's
  // content process, WebKit's web process): what names a stalled page's thread (line WQA's D47).
  if (process.platform === 'linux') {
    expect((error as Error).message).toMatch(
      /\nThe browser's \d+ threads over 2 s used \d+\.\d\d CPUs\. Main thread of each process: [^\n]*(?:renderer|Web Content|Isolated Web Co|WPEWebProcess) \(pid \d+\) \d+\.\d\d \([A-Z][^\n]*\. Other busy threads: /,
    );
  }
  expect(Date.now() - started).toBeLessThan(30_000);
});

test('without cross-origin isolation, a threaded search runs on the serial module with the reason', async ({ context }) => {
  const page = await openHarness(context, notIsolated);
  expect(await page.evaluate(() => globalThis.crossOriginIsolated)).toBe(false);
  const vbr = vbrCases()[0]!;
  const [result] = await harnessSearches(page, [searchOf(vbr, 4)]);
  expect(result!.status, result!.record.error).toBe('completed');
  expect(result!.sha256[0]).toBe(vbr.frozen[0]!.sha256);
  expect(result!.record.runtimePath).toBe('serial');
  expect(result!.record.threads).toBe(1);
  expect(result!.record.fallbackReason).toMatch(/not cross-origin isolated/);
});
