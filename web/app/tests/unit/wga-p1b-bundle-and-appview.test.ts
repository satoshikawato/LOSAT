import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { createSSRApp, h } from 'vue';
import { renderToString } from 'vue/server-renderer';
import vue from '@vitejs/plugin-vue';
import { build, type Rollup } from 'vite';
import { describe, expect, it, vi } from 'vitest';
import type { ProgramId, SequenceKind } from 'losat/domain';
import type { ProgramDescription } from 'losat/ports';
import { losatNotices } from '../../build/notices';
import { losatEngine, type Reactors } from '../../build/reactors';
import { losatVerification } from '../../build/verification';
import type { AppState, RunView, ToolRunView } from '../../src/application/coordinator';
import { optionGrammar, ResultsBrowser, type ResultsDeps } from '../../src/application/results';
import { Store } from '../../src/application/store';
import { hspTable } from '../../src/domain/hsp-table';
import type { RunSnapshot } from '../../src/domain/run';
import { optionKey, toolOptionGrammar, toolOptionKey, type VerificationTable } from '../../src/domain/verification';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import type { StorageInfo } from '../../src/ports/data';
import { programForDatabase } from '../../src/ui/AppView.vue';
import StorageStatus, { hasStorageNotice } from '../../src/ui/StorageStatus.vue';

const APP_ROOT = resolve(import.meta.dirname, '../..');

const MOCK_DESCRIPTION: ProgramDescription = {
  program: 'blastn',
  formats: [0, 6, 7],
  parameters: [
    { flag: '-task', help: 'Task', takesValue: true, defaultValue: 'megablast' },
    { flag: '-evalue', help: 'E-value', takesValue: true, defaultValue: '10' },
  ],
};

function makeTable(toolKey = ''): VerificationTable {
  const defaultBlastnKey = optionKey(['blastn', '-query', 'q.fa', '-subject', 's.fa'], optionGrammar(MOCK_DESCRIPTION))!;
  return {
    ncbi: '2.17.0',
    sources: [{ path: 'fixture.tsv', sha256: '0'.repeat(64), optionSets: 1 }],
    programs: {
      blastn: {
        optionSets: {
          [defaultBlastnKey]: [0, 6, 7],
        },
        browser: { formats: [0, 6, 7], paths: ['serial'], threads: [1], browsers: ['Chromium'] },
      },
    },
    tools: {
      windowmasker: {
        optionSets: toolKey === '' ? [] : [toolKey],
      },
    },
  };
}

function makeSnapshot(runId: string, number: number, argv: readonly string[] = ['blastn', '-query', 'q.fa', '-subject', 's.fa']): RunSnapshot {
  const input = (id: string) => ({
    name: `${id}.fa`,
    bytes: new Uint8Array(),
    sha256: '0',
    revisionIds: [],
    records: [{ id, length: 60 }],
  });
  return {
    runId,
    number,
    program: 'blastn',
    argv: [...argv],
    query: input('q1'),
    subject: input('s1'),
    requestedThreads: 1,
    queuedAt: 1000 + number,
  };
}

function makeSearchRun(runId: string, number: number, argv?: readonly string[]): RunView {
  return {
    snapshot: makeSnapshot(runId, number, argv),
    status: 'completed',
    record: { runtimePath: 'serial', threads: 1, messages: 'diagnostics' },
  };
}

function makeToolRun(runId: string, number: number, argv: readonly string[]): ToolRunView {
  return {
    snapshot: {
      kind: 'tool',
      runId,
      number,
      tool: 'windowmasker',
      stage: 'mk_counts',
      argv: [...argv],
      directory: [{ name: 'genome.fa', size: 100, origin: { kind: 'pasted' } }],
      queuedAt: 2000 + number,
    },
    status: 'completed',
    record: { runtimePath: 'serial', exitStatus: 0 },
  };
}

function makeResultsBrowser(
  runs: Store<AppState>,
  verification: ResultsDeps['verification'],
  describeTool?: ResultsDeps['describeTool'],
): ResultsBrowser {
  const out6 = new TextEncoder().encode('q1\ts1\t100.000\t20\t0\t0\t1\t20\t1\t20\t1e-5\t40.0\n');
  const table = hspTable([
    {
      index: 0,
      q_idx: 0,
      s_idx: 0,
      rank: 0,
      raw_score: 40,
      bit_score: 40,
      e_value: 1e-5,
      q_start: 1,
      q_end: 20,
      s_start: 1,
      s_end: 20,
      query_frame: 1,
      subject_frame: 1,
      query_length: 60,
      subject_length: 60,
      out6: [0, out6.length - 1],
      out0: null,
      out0_subject: null,
      round: 0,
    },
  ]);
  return new ResultsBrowser({
    data: {
      readHitTable: async () => table,
      readOutput: async () => out6,
      readOutputRange: async () => new Uint8Array(),
      readDiagnostics: async () => '',
    },
    describe: async () => MOCK_DESCRIPTION,
    ...(describeTool === undefined ? {} : { describeTool }),
    runs,
    verification,
  });
}

describe('P-FE-2: real-engine production bundle diet', () => {
  it('omits FakeEngine, fake-fasta, JSON fixtures, VERIFICATION_TABLE, and async panels from the entry chunk', async () => {
    const dummyWasm = new Uint8Array([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00]);
    const reactors: Reactors = {
      dir: '/mock-reactors',
      serial: {
        bytes: dummyWasm,
        sha256: 'a'.repeat(64),
        artifactSha256: 'a'.repeat(64),
        name: 'engine/losat-web-serial-aaaaaaaaaaaaaaaa.wasm',
      },
      threads: {
        bytes: dummyWasm,
        sha256: 'b'.repeat(64),
        artifactSha256: 'b'.repeat(64),
        name: 'engine/losat-web-threads-bbbbbbbbbbbbbbbb.wasm',
      },
    };
    const notices = losatNotices();
    const prevNodeEnv = process.env['NODE_ENV'];
    process.env['NODE_ENV'] = 'production';
    let built: Rollup.RollupOutput;
    try {
      built = (await build({
        root: APP_ROOT,
        mode: 'production',
        configFile: false,
        logLevel: 'silent',
        plugins: [vue(), losatEngine({ reactors }), losatVerification(), notices.site],
        define: { __LOSAT_TEST_HOOKS__: 'false' },
        worker: { format: 'es', plugins: () => [losatEngine({ reactors, emit: false }), notices.worker()] },
        build: { target: 'es2022', modulePreload: { polyfill: false }, write: false },
      })) as Rollup.RollupOutput;
    } finally {
      if (prevNodeEnv === undefined) delete process.env['NODE_ENV'];
      else process.env['NODE_ENV'] = prevNodeEnv;
    }

    const chunks = built.output.filter((item): item is Rollup.OutputChunk => item.type === 'chunk');
    const entry = chunks.find((chunk) => chunk.isEntry);
    expect(entry).toBeDefined();
    expect(entry!.code.length).toBeLessThan(500_000);

    // Zero fake modules or JSON fixtures in the real-engine main bundle.
    const allModuleIds = chunks.flatMap((chunk) => chunk.moduleIds);
    expect(allModuleIds.filter((id) => /infra\/fake\/|describe\.json|-xmlhelp\.json/.test(id))).toEqual([]);
    expect(entry!.code).not.toContain('FAKE ENGINE OUTPUT');
    expect(entry!.code).not.toContain('FakeScanner');
    expect(entry!.code).not.toContain('FakeInputChecker');

    // Data worker asset also carries zero fake scanner/checker code.
    const dataWorker = built.output.find(
      (item): item is Rollup.OutputAsset => item.type === 'asset' && /assets\/data-worker-.*\.js$/.test(item.fileName),
    );
    expect(dataWorker).toBeDefined();
    const dataWorkerCode = typeof dataWorker!.source === 'string' ? dataWorker!.source : Buffer.from(dataWorker!.source).toString('utf8');
    expect(dataWorkerCode).not.toContain('FakeScanner');
    expect(dataWorkerCode).not.toContain('FakeInputChecker');

    // Support table and secondary panels are split into async chunks, not in the entry chunk.
    const asyncNames = chunks.filter((chunk) => !chunk.isEntry).map((chunk) => chunk.fileName);
    expect(asyncNames.some((name) => name.includes('losat-verification'))).toBe(true);
    expect(asyncNames.some((name) => name.includes('ResultsPanel'))).toBe(true);
    expect(asyncNames.some((name) => name.includes('WindowMaskerPanel'))).toBe(true);
    expect(asyncNames.some((name) => name.includes('MaskingPanel'))).toBe(true);
    expect(asyncNames.some((name) => name.includes('MakeblastdbPanel'))).toBe(true);
    expect(asyncNames.some((name) => name.includes('FormatArchivePanel'))).toBe(true);
    expect(entry!.moduleIds.some((id) => id.includes('losat-verification'))).toBe(false);
    expect(entry!.moduleIds.some((id) => id.endsWith('ResultsPanel.vue'))).toBe(false);
  }, 180_000);
});

function deferredTable() {
  let resolve!: (value: VerificationTable) => void;
  const loader = vi.fn(
    () =>
      new Promise<VerificationTable>((done) => {
        resolve = done;
      }),
  );
  return { loader, resolve: (value: VerificationTable) => resolve(value) };
}

function runsStore(...items: AppState['runs'][number][]): Store<AppState> {
  return new Store<AppState>({ runs: items });
}

describe('P-FE-2: lazy VERIFICATION_TABLE loading in ResultsBrowser', () => {
  it('defers loading until open(), caches the table, and matches synchronous badge output', async () => {
    const table = makeTable();
    const runs = runsStore(makeSearchRun('r1', 1), makeSearchRun('r2', 2));
    const loader = vi.fn(async () => table);

    const lazy = makeResultsBrowser(runs, loader);
    const sync = makeResultsBrowser(runs, table);

    // Construction never invokes the lazy loader.
    expect(loader).not.toHaveBeenCalled();
    expect(lazy.verification).toBeUndefined();

    await lazy.open('r1');
    await sync.open('r1');
    expect(lazy.state.get().phase).toBe('ready');
    expect(loader.mock.calls.length).toBe(1);
    expect(lazy.verification).toBe(table);
    expect(lazy.state.get().loaded?.badge).toBeDefined();
    expect(lazy.state.get().loaded?.badge).toEqual(sync.state.get().loaded?.badge);

    // Subsequent opens reuse the cached table without calling the loader again.
    await lazy.open('r2');
    expect(loader).toHaveBeenCalledTimes(1);
    expect(lazy.state.get()).toMatchObject({ phase: 'ready', runId: 'r2' });
  });

  it('ignores stale open() completions when another run opens while the lazy loader is in flight', async () => {
    const table = makeTable();
    const runs = runsStore(makeSearchRun('r1', 1), makeSearchRun('r2', 2, ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-evalue', '0.5']));
    const deferred = deferredTable();

    const browser = makeResultsBrowser(runs, deferred.loader);
    const first = browser.open('r1');
    const second = browser.open('r2');
    expect(deferred.loader.mock.calls.length).toBe(1);
    deferred.resolve(table);
    await Promise.all([first, second]);

    expect(browser.state.get()).toMatchObject({ phase: 'ready', runId: 'r2' });
    expect(browser.state.get().loaded?.run.snapshot.runId).toBe('r2');
    expect(browser.state.get().loaded?.badge?.label).toBe('Not yet supported');
  });

  it('retries after a transient loader rejection on the next open()', async () => {
    const table = makeTable();
    const runs = runsStore(makeSearchRun('r1', 1));
    let attempts = 0;
    const loader = vi.fn(async () => {
      attempts += 1;
      if (attempts === 1) throw new Error('chunk fetch failed');
      return table;
    });

    const browser = makeResultsBrowser(runs, loader);
    await browser.open('r1');
    expect(browser.state.get().phase).toBe('failed');
    expect(browser.verification).toBeUndefined();

    await browser.open('r1');
    expect(attempts).toBe(2);
    expect(browser.state.get().phase).toBe('ready');
    expect(browser.state.get().loaded?.badge?.label).toBe('Supported');
  });

  it('lazily loads the table for a completed tool run and guards against stale token updates', async () => {
    const argv = ['windowmasker', '-mk_counts', '-in', 'genome.fa', '-unit', '5', '-sformat', 'obinary', '-out', 'c.counts'];
    const description = await new FakeEngine().describeTool('windowmasker');
    const key = toolOptionKey(argv, toolOptionGrammar(description))!;
    const table = makeTable(key);
    const runs = runsStore(makeToolRun('t1', 1, argv), makeToolRun('t2', 2, ['windowmasker', '-mk_counts', '-in', 'genome.fa']));
    const deferred = deferredTable();

    const flush = () => new Promise((resolve) => setTimeout(resolve, 0));
    const browser = makeResultsBrowser(runs, deferred.loader, async () => description);
    await browser.open('t1');
    await flush();
    expect(deferred.loader).toHaveBeenCalledTimes(1);
    expect(browser.state.get().toolBadge).toBeUndefined();
    expect(browser.state.get().phase).not.toBe('failed');

    deferred.resolve(table);
    await flush();
    expect(browser.state.get().toolBadge?.label).toBe('Supported');

    // Switching to another tool run uses the cached table synchronously.
    await browser.open('t2');
    expect(deferred.loader.mock.calls).toHaveLength(1);
    expect(browser.state.get().runId).toBe('t2');
    expect(browser.state.get().toolBadge?.label).toBe('Not yet supported');
  });
});

describe('B-2: programForDatabase preserves compatible search modes', () => {
  const cases: readonly [ProgramId, SequenceKind, ProgramId][] = [
    // Nucleotide databases preserve blastn, tblastn, tblastx and switch protein-DB programs to blastn.
    ['blastn', 'nucleotide', 'blastn'],
    ['tblastn', 'nucleotide', 'tblastn'],
    ['tblastx', 'nucleotide', 'tblastx'],
    ['blastp', 'nucleotide', 'blastn'],
    ['blastx', 'nucleotide', 'blastn'],
    ['psiblast', 'nucleotide', 'blastn'],
    // Protein databases preserve blastp, blastx, psiblast and switch nucleotide-DB programs to blastp.
    ['blastp', 'protein', 'blastp'],
    ['blastx', 'protein', 'blastx'],
    ['psiblast', 'protein', 'psiblast'],
    ['blastn', 'protein', 'blastp'],
    ['tblastn', 'protein', 'blastp'],
    ['tblastx', 'protein', 'blastp'],
  ];

  it.each(cases)('current=%s with %s database -> %s', (current, kind, expected) => {
    expect(programForDatabase(current, kind)).toBe(expected);
  });
});

describe('D-3: AppView landmarks and StorageStatus attachment', () => {
  it('detects whether storage carries a visible warning', () => {
    expect(hasStorageNotice(undefined)).toBe(false);
    expect(hasStorageNotice({ backend: 'opfs', sessionBytes: 0, cleanup: { state: 'done', removedSessions: 0 } })).toBe(false);
    expect(hasStorageNotice({ backend: 'opfs', sessionBytes: 0, cleanup: { state: 'done', removedSessions: 3 } })).toBe(false);
    expect(
      hasStorageNotice({
        backend: 'memory',
        sessionBytes: 0,
        fallbackReason: 'OPFS is unavailable',
        cleanup: { state: 'done', removedSessions: 0 },
      }),
    ).toBe(true);
    expect(
      hasStorageNotice({
        backend: 'opfs',
        sessionBytes: 0,
        cleanup: { state: 'unavailable', reason: 'Web Locks unavailable' },
      }),
    ).toBe(true);
  });

  it('renders data-testid="storage-status" and its data-* attributes for both quiet OPFS and warning states', async () => {
    const quiet: StorageInfo = { backend: 'opfs', sessionBytes: 0, cleanup: { state: 'done', removedSessions: 2 } };
    const quietHtml = await renderToString(createSSRApp({ render: () => h(StorageStatus, { storage: quiet }) }));
    expect(quietHtml).toContain('data-testid="storage-status"');
    expect(quietHtml).toContain('data-backend="opfs"');
    expect(quietHtml).toContain('data-cleanup="done"');
    expect(quietHtml).toContain('data-removed-sessions="2"');
    expect(quietHtml).not.toContain('data-testid="storage-memory-note"');
    expect(quietHtml).not.toContain('data-testid="storage-cleanup-note"');

    const warned: StorageInfo = {
      backend: 'memory',
      sessionBytes: 0,
      fallbackReason: 'private window blocks OPFS',
      cleanup: { state: 'unavailable', reason: 'locks disabled' },
    };
    const warnedHtml = await renderToString(createSSRApp({ render: () => h(StorageStatus, { storage: warned }) }));
    expect(warnedHtml).toContain('data-testid="storage-status"');
    expect(warnedHtml).toContain('data-backend="memory"');
    expect(warnedHtml).toContain('data-testid="storage-memory-note"');
    expect(warnedHtml).toContain('data-testid="storage-cleanup-note"');
  });

  it('wraps top notices in a named region landmark and renders aside.notes only when a storage notice exists', () => {
    const appView = readFileSync(resolve(APP_ROOT, 'src/ui/AppView.vue'), 'utf8');
    expect(appView).toContain('role="region" aria-label="System notices"');
    expect(appView).toContain('<aside v-if="storageNoticeVisible" class="notes" aria-label="Storage notices">');
    expect(appView).toContain('<div v-else hidden>');
    expect(appView).toContain('defineAsyncComponent');
    expect(appView).toContain("visitedTools.has('windowmasker')");
    expect(appView).toContain("visitedTools.has('masking')");
    expect(appView).toContain("visitedTools.has('makeblastdb')");
    expect(appView).toContain("visitedTools.has('blast_formatter')");
  });
});
