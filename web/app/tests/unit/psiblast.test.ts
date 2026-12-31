import { describe, expect, it, vi } from 'vitest';
import { sha256Hex } from 'losat';
import type { EngineRunRequest, RunOutputSink } from 'losat/ports';
import type { Attention, AttentionState } from '../../src/application/attention';
import { Coordinator } from '../../src/application/coordinator';
import type { CountsLoader, CountsState } from '../../src/application/counts';
import { isToolRun } from '../../src/application/run-kept';
import { holdsInputs, SearchDraft } from '../../src/application/draft';
import type { EngineDownloads } from '../../src/application/engine-downloads';
import type { ExampleLoader, ExamplesState } from '../../src/application/examples';
import { ResultsBrowser } from '../../src/application/results';
import type { SearchSettingsFiles, SearchSettingsState } from '../../src/application/search-settings';
import { Store } from '../../src/application/store';
import type { SubjectDatabase } from '../../src/application/subject-database';
import { buildArgv } from '../../src/domain/argv';
import { assembleSearchDirectory } from '../../src/domain/blast-db';
import { hspTable } from '../../src/domain/hsp-table';
import { MODE_TABS, modeTabOf, programById, querySourcesOf } from '../../src/domain/programs';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import SearchPanel from '../../src/ui/SearchPanel.vue';
import { runEnd } from './support/run-end';
import { NodeInflater } from './support/node-inflater';
import { inputValue, renderHtml } from './support/ssr';

function makeHarness() {
  const store = new MemoryBlockStore();
  let token = 0;
  const data = new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    inflater: new NodeInflater(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const engine = new FakeEngine();
  const seenRequests: EngineRunRequest[] = [];
  const wrappedEngine = Object.assign(Object.create(Object.getPrototypeOf(engine)), engine, {
    run: (request: EngineRunRequest, output: RunOutputSink, onPhase: (phase: 'preparing' | 'running' | 'finalizing') => void) => {
      seenRequests.push(request);
      return engine.run(request, output, onPhase);
    },
  }) as FakeEngine;
  let idCounter = 1;
  const coordinator = new Coordinator({
    engine: wrappedEngine,
    data,
    downloader: { save: () => undefined },
    now: () => 1_764_100_000_000,
    newRunId: () => `run-${idCounter++}`,
    digest: sha256Hex,
  });
  const draft = new SearchDraft({
    engine: wrappedEngine,
    data,
    enqueueAll: (requests) => coordinator.enqueueAll(requests),
    runInput: (revisionIds) => coordinator.runInput(revisionIds),
    digest: sha256Hex,
    fetcher: { fetch: async () => ({ ok: false, reason: 'not-found' }) },
    now: () => 1_764_100_000_000,
    debounceMs: 0,
  });
  const results = new ResultsBrowser({
    data,
    alignments: (runId, alignments) => coordinator.alignments(runId, alignments),
    describe: (p) => wrappedEngine.describe(p),
    runs: coordinator.state,
  });
  return { draft, coordinator, results, seenRequests };
}

/** Submits and waits for the run to end: the submit resolves when the run is accepted, not when it is done. */
async function submitFileQuery(draft: SearchDraft, coordinator: Coordinator, seenRequests: EngineRunRequest[]): Promise<string> {
  await draft.idle();
  const submitted = await draft.submit();
  expect(submitted.ok, submitted.ok ? '' : submitted.message).toBe(true);
  const runId = submitted.runIds![0]!;
  await runEnd(coordinator, runId);
  expect(seenRequests[0]!.query).toBeUndefined();
  return runId;
}

/** The props of a Search panel drawn for this draft, with nothing saved, fetched or kept awake. */
function searchPanelProps(draft: SearchDraft): Record<string, unknown> {
  const attentionState: AttentionState = { keepAwake: false, wakeLock: 'unsupported', handheld: false, active: false, busy: false, selfTest: false, workOpen: false };
  return {
    draft,
    settings: { state: new Store<SearchSettingsState>({ busy: false }) } as unknown as SearchSettingsFiles,
    examples: { state: new Store<ExamplesState>({ saved: {}, deleting: {} }), refresh: () => undefined } as unknown as ExampleLoader,
    counts: { state: new Store<CountsState>({ saved: {}, saving: {}, inTab: {}, deleting: {}, list: [], listRead: { state: 'ready' } }) } as unknown as CountsLoader,
    subjectDatabase: { state: new Store({ phase: 'idle' }) } as unknown as SubjectDatabase,
    engineDownloads: new Store({}),
    shown: true,
    attention: { state: new Store<AttentionState>(attentionState), setKeepAwake: () => undefined } as unknown as Attention,
    attentionState,
  };
}

describe('psiblast & tblastn -in_pssm domain, draft, coordinator, and results', () => {
  it('exposes expected query sources per program, keeps 5 mode tabs with psiblast under blastp, and builds -in_pssm / -in_msa argv cleanly', () => {
    expect(MODE_TABS.map((p) => p.id)).toEqual(['blastn', 'blastp', 'blastx', 'tblastn', 'tblastx']);
    expect(modeTabOf('psiblast')).toBe('blastp');
    expect(modeTabOf('blastp')).toBe('blastp');
    expect(querySourcesOf('psiblast')).toEqual(['fasta', 'msa', 'pssm']);
    expect(querySourcesOf('tblastn')).toEqual(['fasta', 'pssm']);
    expect(querySourcesOf('blastp')).toEqual(['fasta']);
    expect(programById('psiblast').label).toBe('PSIBLAST');

    const pssmArgv = buildArgv({
      program: 'tblastn',
      queryFile: { flag: '-in_pssm', name: 'seed.asn' },
      subjectName: 'genome.fna',
      parameters: [['-evalue', '1e-3']],
    });
    expect(pssmArgv).toEqual(['tblastn', '-in_pssm', 'seed.asn', '-subject', 'genome.fna', '-evalue', '1e-3']);

    for (const [prog, flag, name] of [
      ['psiblast', '-in_pssm', 'x.asn'],
      ['psiblast', '-in_msa', 'x.aln'],
      ['tblastn', '-in_pssm', 'x.asn'],
    ] as const) {
      expect(() =>
        buildArgv({ program: prog, queryName: 'q.fa', subjectName: 's.fa', parameters: [], extra: [flag, name] }),
      ).toThrow(`${flag} is set in the form: Query`);
    }
  });

  it('mounts queryFile into run directory and stores queryLength/round in HspTable', () => {
    const pssm = new File(['PssmWithParameters ::= {}'], 'seed.asn');
    const assembled = assembleSearchDirectory({ queryFile: pssm });
    expect(assembled.files.map((f) => f.name)).toEqual(['seed.asn']);

    const table = hspTable([
      {
        index: 0,
        q_idx: 0,
        s_idx: 0,
        rank: 0,
        raw_score: 120,
        bit_score: 55.2,
        e_value: 1e-10,
        q_start: 1,
        q_end: 80,
        s_start: 5,
        s_end: 84,
        query_frame: null,
        subject_frame: null,
        query_length: 142,
        subject_length: 300,
        out6: [0, 40],
        out0: null,
        out0_subject: null,
        round: 2,
      },
    ]);
    expect(table.queryLength[0]).toBe(142);
    expect(table.round[0]).toBe(2);
  });

  it('submits psiblast with -in_msa, -num_iterations, -out_pssm, -out_ascii_pssm in the order of the form and opens query-file results cleanly', async () => {
    const { draft, coordinator, results, seenRequests } = makeHarness();
    draft.setProgram('psiblast');
    draft.setQuerySource('msa');
    const msa = new File(['CLUSTAL W\n\ns1 MKTAYIAKQRQISFVKSHFSRQ\ns2 MKTAYIAKQRQISFVKSHFSRQ\n'], 'align.aln');
    draft.setQueryFile(msa);
    draft.setMsaMasterIdx('2');
    draft.setPaste('subject', '>s1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ\n');
    draft.setField('-max_hsps', '3');
    draft.setField('-num_iterations', '2');
    draft.setField('-out_pssm', 'out.asn');
    draft.setField('-out_ascii_pssm', 'out.ascii');
    draft.setField('-save_pssm_after_last_round', true);
    draft.setField('-comp_based_stats', '0');
    draft.setField('-evalue', '1e-4');
    expect(holdsInputs(draft.state.get())).toBe(true);
    const runId = await submitFileQuery(draft, coordinator, seenRequests);
    // The command line lists the form's options in the form's order: -num_iterations after the
    // General and Scoring options and before the other PSI-BLAST options, also with Iterations
    // drawn in Task Selection (B-6).
    expect(seenRequests[0]!.argv).toEqual([
      'psiblast',
      '-in_msa',
      'align.aln',
      '-subject',
      expect.stringMatching(/\.subject\.fa$/),
      '-evalue',
      '1e-4',
      '-comp_based_stats',
      '0',
      '-num_iterations',
      '2',
      '-out_pssm',
      'out.asn',
      '-out_ascii_pssm',
      'out.ascii',
      '-save_pssm_after_last_round',
      '-max_hsps',
      '3',
      '-msa_master_idx',
      '2',
    ]);

    const run = coordinator.state.get().runs.find((r) => r.snapshot.runId === runId);
    expect(run?.status).toBe('completed');
    expect(seenRequests).toHaveLength(1);
    expect(seenRequests[0]!.files?.map((f) => f.name)).toEqual(['align.aln']);
    if (run && !isToolRun(run)) {
      expect(run.snapshot.queryFile).toEqual({ flag: '-in_msa', name: 'align.aln', size: msa.size, sha256: await sha256Hex(new Uint8Array(await msa.arrayBuffer())) });
      expect(run.record.runFiles?.map((f) => [f.name, f.option])).toEqual([
        ['out.asn', 'out_pssm'],
        ['out.ascii', 'out_ascii_pssm'],
      ]);
    }

    await results.open(runId);
    expect(results.state.get().phase, results.state.get().message).toBe('ready');
    expect(results.state.get().queries).toHaveLength(1);
    expect(results.state.get().queries[0]!.length).toBe(120);
    expect(results.state.get().subjects.length).toBeGreaterThan(0);
  });

  it('switches between blastp tasks and psiblast via selectProteinAlgorithm', () => {
    const { draft } = makeHarness();
    draft.setProgram('blastp');
    draft.selectProteinAlgorithm('psiblast');
    expect(draft.state.get().program).toBe('psiblast');
    draft.selectProteinAlgorithm('blastp-fast');
    expect(draft.state.get().program).toBe('blastp');
    expect(draft.state.get().values.blastp['-task']).toBe('blastp-fast');
  });

  it("shows beside Run LOSAT how much came of the Data worker's engine file, not the Engine worker's, and nothing while the tab is hidden", async () => {
    const { draft } = makeHarness();
    const line = async (engineDownloads: EngineDownloads, shown = true) =>
      /data-testid="engine-loading"[^>]*>.*?<\/p>/s.exec(await renderHtml(SearchPanel, { ...searchPanelProps(draft), engineDownloads: new Store(engineDownloads), shown }))?.[0];
    expect(await line({ data: { bytes: 0 } })).toContain('Downloading the engine: no data yet');
    expect(await line({ engine: { bytes: 0 } })).toBeUndefined();
    expect(await line({ data: { bytes: 0 } }, false)).toBeUndefined();
  });

  it('shows Iterations (-num_iterations) once, in Task Selection under the Algorithm radios, and not in Algorithm parameters or its count (B-6)', async () => {
    const { draft } = makeHarness();
    draft.setProgram('psiblast');
    await vi.waitFor(() => expect(draft.state.get().description?.program).toBe('psiblast'));
    const render = () => renderHtml(SearchPanel, searchPanelProps(draft));
    const taskSelection = (html: string) => /<fieldset\b[^>]*data-testid="program-selection"[^>]*>[\s\S]*?<\/fieldset>/.exec(html)![0];
    const iterationsRows = (html: string) => html.match(/data-testid="param-num_iterations"/g)?.length ?? 0;

    // Shown at once, after the Algorithm radios, while Algorithm parameters is closed.
    let html = await render();
    const selection = taskSelection(html);
    expect(selection.indexOf('data-testid="param-task-psiblast"')).toBeLessThan(selection.indexOf('data-testid="param-num_iterations"'));
    expect(inputValue(selection, 'param-num_iterations')).toBe('1');
    expect(/<button\b[^>]*data-testid="algorithm-parameters-toggle"[^>]*>/.exec(html)![0]).toContain('aria-expanded="false"');
    expect(html).not.toContain('data-testid="parameter-form"');
    expect(iterationsRows(html)).toBe(1);

    // Set, its row is marked; Algorithm parameters counts no change and stays closed.
    draft.setField('-num_iterations', '3');
    html = await render();
    expect(inputValue(taskSelection(html), 'param-num_iterations')).toBe('3');
    expect(taskSelection(html)).toContain('changed-mark');
    expect(html).not.toContain('data-testid="algorithm-parameters-changed"');
    expect(html).not.toContain('data-testid="parameter-form"');
    expect(draft.parameters()).toContainEqual(['-num_iterations', '3']);

    // With an Algorithm parameter set, Algorithm parameters is open with "(1 changed)", its PSI-BLAST Parameters without Iterations.
    draft.setField('-evalue', '1e-4');
    html = await render();
    expect(html).toContain('data-testid="parameter-form"');
    expect(html).toContain('(1 changed)');
    expect(html).toContain('data-testid="param-inclusion_ethresh"');
    expect(iterationsRows(html)).toBe(1);
  });

  it('lets no settings be saved or loaded while an "Edit Search" reads or asks', async () => {
    const { draft } = makeHarness();
    draft.setProgram('psiblast');
    await vi.waitFor(() => expect(draft.state.get().description?.program).toBe('psiblast'));
    draft.setField('-evalue', '1e-4');
    const off = async (state: SearchSettingsState) => {
      const html = await renderHtml(SearchPanel, { ...searchPanelProps(draft), settings: { state: new Store(state) } });
      return ['settings-save', 'settings-load'].map((id) => new RegExp(`<button\\b[^>]*data-testid="${id}"[^>]*>`).exec(html)![0].includes('aria-disabled="true"'));
    };
    expect(await off({ busy: false })).toEqual([false, false]);
    expect(await off({ busy: false, asking: true })).toEqual([true, true]);
  });

  it('takes the PHI pattern file (-phi_pattern) in Task Selection, asks for it while its box is checked, reads it from the run directory, and refuses it in Additional options', async () => {
    const { draft, coordinator, seenRequests } = makeHarness();
    draft.setProgram('psiblast');
    await vi.waitFor(() => expect(draft.state.get().description?.program).toBe('psiblast'));
    const render = () => renderHtml(SearchPanel, searchPanelProps(draft));
    const taskSelection = (html: string) => /<fieldset\b[^>]*data-testid="program-selection"[^>]*>[\s\S]*?<\/fieldset>/.exec(html)![0];
    const pattern = new File(['ID  PLOOP\nPA  [AG]-x(4)-G-K-[ST]\n'], 'ploop.pat');

    // The row follows Iterations under the Algorithm radios, with its box unchecked; Algorithm parameters stays closed.
    let html = await render();
    const selection = taskSelection(html);
    expect(selection.indexOf('data-testid="param-num_iterations"')).toBeLessThan(selection.indexOf('data-testid="param-phi_pattern"'));
    expect(html).not.toContain('data-testid="parameter-form"');
    expect(draft.parameters().some(([flag]) => flag === '-phi_pattern')).toBe(false);
    // Checked, it asks for the file beside the box; "Make counts…" makes WindowMasker counts only.
    draft.setField('-phi_pattern', true);
    html = await render();
    expect(taskSelection(html)).toContain('Choose the PHI pattern file.');
    expect(taskSelection(html)).toContain('data-testid="param-phi_pattern-choose"');
    expect(html).not.toContain('make-counts');
    // Chosen, it shows the file and is marked as changed.
    draft.setFile('-phi_pattern', pattern);
    html = await render();
    expect(taskSelection(html)).toContain('PHI pattern file: ploop.pat');
    expect(taskSelection(html)).toContain('changed-mark');

    // Checked without a file, the run does not start.
    draft.setField('-phi_pattern', true);
    draft.setPaste('query', '>q\nMKTAYIAKQRQISFVKSHFSRQAGRVELVTGPMFAGKSTYLKNIYQQENGG\n');
    draft.setPaste('subject', '>s1\nTNIGKIHLVIGPMFAGKSSTIIKIYQKKIKMQKRCVFIKHVKDNRYGCELTE\n');
    await draft.idle();
    expect(draft.readiness()).toBe('Choose the PHI pattern file.');
    expect(await draft.submit()).toEqual({ ok: false, message: 'Choose the PHI pattern file.' });
    expect(draft.parameters().some(([flag]) => flag === '-phi_pattern')).toBe(false);

    // With the file, the argv names it, and the run's directory holds it under that name.
    draft.setFile('-phi_pattern', pattern);
    expect(draft.readiness()).toBeUndefined();
    expect(draft.parameters()).toContainEqual(['-phi_pattern', 'ploop.pat']);
    // "Additional options" refuses the option that the form sets.
    draft.setExtra('-phi_pattern other.pat');
    expect(() => draft.extraWords()).toThrow('-phi_pattern is set in the form: PHI pattern');
    draft.setExtra('');
    await draft.idle();
    const submitted = await draft.submit();
    expect(submitted.ok, submitted.ok ? '' : submitted.message).toBe(true);
    await runEnd(coordinator, submitted.runIds![0]!);
    expect(seenRequests[0]!.argv.slice(5)).toEqual(['-phi_pattern', 'ploop.pat']);
    expect(seenRequests[0]!.files).toEqual([{ name: 'ploop.pat', file: pattern }]);

    // A name with backslashes is the path that the run's directory gives it; unchecked, the file is let go.
    draft.setFile('-phi_pattern', new File(['PA  G-K-[ST]\n'], 'pat\\ploop.pat'));
    expect(draft.parameters()).toContainEqual(['-phi_pattern', 'pat/ploop.pat']);
    draft.setFile('-phi_pattern', undefined);
    expect(draft.parameters().some(([flag]) => flag === '-phi_pattern')).toBe(false);
    expect(draft.state.get().files.psiblast['-phi_pattern']).toBeUndefined();
  });

  it('resets incompatible querySource when switching programs and supports tblastn -in_pssm', async () => {
    const { draft, coordinator, seenRequests } = makeHarness();
    draft.setProgram('psiblast');
    draft.setQuerySource('msa');
    expect(draft.state.get().querySource).toBe('msa');
    draft.setProgram('tblastn');
    expect(draft.state.get().querySource).toBe('fasta');

    draft.setQuerySource('pssm');
    draft.setQueryFile(new File(['PssmWithParameters ::= {}'], 'query.asn'));
    draft.setPaste('subject', '>nt1\nATGAAAACCGCTTATATTGCTAAACAACGTCAAATTAGCTTTGTTAAAAGCCATTTTTCTCGTCAACTG\n');
    await submitFileQuery(draft, coordinator, seenRequests);
    expect(seenRequests[0]!.argv.slice(0, 3)).toEqual(['tblastn', '-in_pssm', 'query.asn']);
    expect(coordinator.state.get().runs[0]!.status).toBe('completed');
  });
});
