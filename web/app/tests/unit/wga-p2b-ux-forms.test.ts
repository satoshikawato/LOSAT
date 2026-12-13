// Unit tests for WGA-P2B form & results UX fixes (B-1, B-4, B-6, B-7):
// - B-1: Clearing a text/number input in all 4 tool drafts keeps '' instead of deleting the key,
//        so ParameterField stays empty while typing a replacement instead of snapping back to fallback.
// - B-4: ResultsPanel run selector includes non-empty Job Title while keeping empty-title labels unchanged.
// - B-6: SearchPanel surfaces PSI-BLAST `-num_iterations` in Task Selection without duplicating it inside
//        Algorithm parameters.
// - B-7: ResultFilters applies only on form submit / Filter / Reset, never on input blur (`@change`).
import { readFileSync } from 'node:fs';
import { createSSRApp } from 'vue';
import { renderToString } from 'vue/server-renderer';
import { describe, expect, it, vi } from 'vitest';
import type { ToolEngine } from 'losat/ports';
import type { Attention, AttentionState } from '../../src/application/attention';
import { BlastFormatterDraft } from '../../src/application/blast-formatter-draft';
import type { AnyRunView, Coordinator, EnqueueAllResult, RunView } from '../../src/application/coordinator';
import type { CountsLoader, CountsState } from '../../src/application/counts';
import { SearchDraft } from '../../src/application/draft';
import type { ExampleLoader, ExamplesState } from '../../src/application/examples';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { MaskingDraft } from '../../src/application/masking-draft';
import type { ResultsBrowser, ResultsState } from '../../src/application/results';
import { Store } from '../../src/application/store';
import type { SubjectDatabase } from '../../src/application/subject-database';
import { ToolDraft } from '../../src/application/tool-draft';
import { writtenValue } from '../../src/domain/parameters';
import type { ParameterField as FieldSpec } from '../../src/domain/programs';
import type { RunRecord, RunSnapshot } from '../../src/domain/run';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeScanner } from '../../src/infra/fake/fake-fasta';
import {
  blastFormatterFormModel,
  makeblastdbFormModel,
  maskingFormModel,
  windowMaskerFormModel,
  type FormModel,
} from '../../src/ui/form-model';
import ParameterField from '../../src/ui/ParameterField.vue';
import ResultFilters from '../../src/ui/ResultFilters.vue';
import ResultsPanel from '../../src/ui/ResultsPanel.vue';
import SearchPanel from '../../src/ui/SearchPanel.vue';

function makeToolEngine() {
  const fake = new FakeEngine();
  const validateTool = vi.fn((...args: Parameters<ToolEngine['validateTool']>) => fake.validateTool(args[0]));
  return {
    describeTool: (tool: string) => fake.describeTool(tool),
    validateTool,
    start: (argv: readonly string[]) => fake.start(argv),
  };
}

function makeDataService(): DataService {
  return new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: { open: async () => undefined },
    checker: new FakeInputChecker(),
    digest: async () => '0'.repeat(64),
    newToken: () => crypto.randomUUID(),
  });
}

async function renderField(model: FormModel, field: FieldSpec): Promise<string> {
  return renderToString(createSSRApp(ParameterField, { model, field }));
}

function inputAttrs(html: string, testid: string): string {
  const match = new RegExp(`<input\\b[^>]*data-testid="${testid}"[^>]*>`).exec(html);
  expect(match, `expected <input data-testid="${testid}"> in ${html}`).not.toBeNull();
  return match![0];
}

function inputValue(html: string, testid: string): string {
  const tag = inputAttrs(html, testid);
  const withEquals = /\bvalue="([^"]*)"/.exec(tag);
  if (withEquals !== null) return withEquals[1]!;
  if (/\bvalue(?:\s|>)/.test(tag)) return '';
  throw new Error(`expected value attribute on ${tag}`);
}

// --- B-1: Tools Backspace Default-Snap Fix ---

describe('B-1: Tool drafts preserve empty string on Backspace without snapping back to default', () => {
  it('MaskingDraft (DustMasker -window default 64): Backspace to empty stays empty, typing 32 yields 32, reset restores 64', async () => {
    const engine = makeToolEngine();
    const data = makeDataService();
    const draft = new MaskingDraft({
      engine,
      data,
      enqueueToolAll: async (): Promise<EnqueueAllResult> => ({ ok: true, runIds: ['r1'] }),
      debounceMs: 0,
    });
    draft.ensureLoaded();
    await vi.waitFor(() => expect(draft.state.get().description).toBeDefined());

    const field: FieldSpec = { flag: '-window', label: '', kind: 'text', inputMode: 'numeric' };

    // Initial state: undefined in draft -> shows engine default '64', not changed, omitted from argv.
    let html = await renderField(maskingFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'ms-param-window')).toContain('value="64"');
    expect(inputAttrs(html, 'ms-param-window')).toContain('placeholder="64"');
    expect(html).not.toContain('changed-mark');
    expect(draft.previewArgv()).not.toContain('-window');

    // User backspaces '64' -> '6' -> ''
    draft.setField('-window', '6');
    html = await renderField(maskingFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'ms-param-window')).toContain('value="6"');

    draft.setField('-window', '');
    expect(draft.state.get().values.dustmasker['-window']).toBe('');
    html = await renderField(maskingFormModel(draft, draft.state.get()), field);
    expect(inputValue(html, 'ms-param-window')).toBe('');
    expect(inputAttrs(html, 'ms-param-window')).toContain('placeholder="64"');
    expect(html).not.toContain('changed-mark');
    expect(draft.previewArgv()).not.toContain('-window');

    // User types '32' -> produces '32' (NOT '6432')
    draft.setField('-window', '32');
    html = await renderField(maskingFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'ms-param-window')).toContain('value="32"');
    expect(html).toContain('changed-mark');
    expect(draft.previewArgv()).toContain('-window');
    expect(draft.previewArgv()).toContain('32');

    // Reset deletes the key so ParameterField displays default '64' again.
    draft.resetOptions();
    expect(draft.state.get().values.dustmasker['-window']).toBeUndefined();
    html = await renderField(maskingFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'ms-param-window')).toContain('value="64"');
    expect(html).not.toContain('changed-mark');
    expect(draft.previewArgv()).not.toContain('-window');

    // Flag false still deletes key cleanly, and empty -infmt preserves FASTA mode.
    draft.setField('-parse_seqids', true);
    expect(draft.state.get().values.dustmasker['-parse_seqids']).toBe(true);
    draft.setField('-parse_seqids', false);
    expect(draft.state.get().values.dustmasker['-parse_seqids']).toBeUndefined();
    draft.setField('-infmt', '');
    expect(draft.usesFastaBox()).toBe(true);
  });

  it('ToolDraft (WindowMasker -mem default 1536): Backspace to empty stays empty, typing 512 yields 512, -sformat empty keeps default out name', async () => {
    const engine = makeToolEngine();
    const data = makeDataService();
    const draft = new ToolDraft({
      engine,
      data,
      enqueueToolAll: async (): Promise<EnqueueAllResult> => ({ ok: true, runIds: ['r1'] }),
      debounceMs: 0,
    });
    draft.ensureLoaded();
    await vi.waitFor(() => expect(draft.state.get().description).toBeDefined());

    const field: FieldSpec = { flag: '-mem', label: '', kind: 'text', inputMode: 'numeric' };

    let html = await renderField(windowMaskerFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'wm-param-mem')).toContain('value="1536"');
    expect(draft.previewArgv()).not.toContain('-mem');

    draft.setField('-mem', '');
    expect(draft.state.get().values.mk_counts['-mem']).toBe('');
    html = await renderField(windowMaskerFormModel(draft, draft.state.get()), field);
    expect(inputValue(html, 'wm-param-mem')).toBe('');
    expect(inputAttrs(html, 'wm-param-mem')).toContain('placeholder="1536"');
    expect(html).not.toContain('changed-mark');
    expect(draft.previewArgv()).not.toContain('-mem');

    draft.setField('-mem', '512');
    html = await renderField(windowMaskerFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'wm-param-mem')).toContain('value="512"');
    expect(html).toContain('changed-mark');
    expect(draft.previewArgv()).toContain('-mem');
    expect(draft.previewArgv()).toContain('512');

    // -sformat reset to '' still updates outNames back to wmasker.ascii.
    draft.setField('-sformat', 'obinary');
    expect(draft.state.get().outNames.mk_counts).toBe('wmasker.obinary');
    draft.setField('-sformat', '');
    expect(draft.state.get().outNames.mk_counts).toBe('wmasker.ascii');
    expect(draft.previewArgv()).not.toContain('-sformat');

    draft.resetOptions();
    expect(draft.state.get().values.mk_counts['-mem']).toBeUndefined();
    html = await renderField(windowMaskerFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'wm-param-mem')).toContain('value="1536"');
  });

  it('MakeblastdbDraft (-max_file_sz default 3GB): Backspace to empty stays empty, typing 1GB yields 1GB, reset restores 3GB', async () => {
    const engine = makeToolEngine();
    const draft = new MakeblastdbDraft({
      engine,
      enqueueToolAll: async (): Promise<EnqueueAllResult> => ({ ok: true, runIds: ['r1'] }),
      debounceMs: 0,
    });
    draft.ensureLoaded();
    await vi.waitFor(() => expect(draft.state.get().description).toBeDefined());

    const field: FieldSpec = { flag: '-max_file_sz', label: '', kind: 'text' };

    let html = await renderField(makeblastdbFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'mk-param-max_file_sz')).toContain('value="3GB"');
    expect(draft.previewArgv()).not.toContain('-max_file_sz');

    draft.setField('-max_file_sz', '');
    expect(draft.state.get().values['-max_file_sz']).toBe('');
    html = await renderField(makeblastdbFormModel(draft, draft.state.get()), field);
    expect(inputValue(html, 'mk-param-max_file_sz')).toBe('');
    expect(inputAttrs(html, 'mk-param-max_file_sz')).toContain('placeholder="3GB"');
    expect(html).not.toContain('changed-mark');
    expect(draft.previewArgv()).not.toContain('-max_file_sz');

    draft.setField('-max_file_sz', '1GB');
    html = await renderField(makeblastdbFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'mk-param-max_file_sz')).toContain('value="1GB"');
    expect(html).toContain('changed-mark');
    expect(draft.previewArgv()).toContain('-max_file_sz');
    expect(draft.previewArgv()).toContain('1GB');

    draft.resetOptions();
    expect(draft.state.get().values['-max_file_sz']).toBeUndefined();
    html = await renderField(makeblastdbFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'mk-param-max_file_sz')).toContain('value="3GB"');
  });

  it('BlastFormatterDraft (-line_length with default 60): Backspace to empty stays empty, typing 32 yields 32, reset restores 60', async () => {
    const baseEngine = makeToolEngine();
    const engine = {
      ...baseEngine,
      describeTool: async (tool: string) => {
        const desc = await baseEngine.describeTool(tool);
        return {
          ...desc,
          parameters: desc.parameters.map((param) =>
            param.flag === '-line_length' ? { ...param, defaultValue: '60' } : param,
          ),
        };
      },
    };
    const draft = new BlastFormatterDraft({
      engine,
      enqueueToolAll: async (): Promise<EnqueueAllResult> => ({ ok: true, runIds: ['r1'] }),
      getSessionArchiveFile: async (_id, name) => new File([''], name),
      debounceMs: 0,
    });
    draft.ensureLoaded();
    await vi.waitFor(() => expect(draft.state.get().description).toBeDefined());

    const field: FieldSpec = { flag: '-line_length', label: '', kind: 'text', inputMode: 'numeric' };

    let html = await renderField(blastFormatterFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'bf-param-line_length')).toContain('value="60"');
    expect(draft.previewArgv()).not.toContain('-line_length');

    draft.setField('-line_length', '');
    expect(draft.state.get().values['-line_length']).toBe('');
    html = await renderField(blastFormatterFormModel(draft, draft.state.get()), field);
    expect(inputValue(html, 'bf-param-line_length')).toBe('');
    expect(inputAttrs(html, 'bf-param-line_length')).toContain('placeholder="60"');
    expect(html).not.toContain('changed-mark');
    expect(writtenValue(field, '', { defaultValue: '60' })).toBeUndefined();
    expect(draft.previewArgv()).not.toContain('-line_length');

    draft.setField('-line_length', '32');
    html = await renderField(blastFormatterFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'bf-param-line_length')).toContain('value="32"');
    expect(html).toContain('changed-mark');
    expect(draft.previewArgv()).toContain('-line_length');
    expect(draft.previewArgv()).toContain('32');

    draft.resetOptions();
    expect(draft.state.get().values['-line_length']).toBeUndefined();
    html = await renderField(blastFormatterFormModel(draft, draft.state.get()), field);
    expect(inputAttrs(html, 'bf-param-line_length')).toContain('value="60"');
  });
});

// --- B-4: ResultsPanel Run selector includes Job Title ---

describe('B-4: ResultsPanel runLabel includes non-empty Job Title and keeps untitled runs unchanged', () => {
  function makeSearchRun(number: number, options: { readonly title?: string; readonly status?: RunView['status'] } = {}): RunView {
    const emptyBytes = new Uint8Array(0);
    const snapshot: RunSnapshot = {
      runId: `run-${number}`,
      number,
      program: 'blastn',
      argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa'],
      query: { revisionIds: ['qrev'], name: 'q.fa', bytes: emptyBytes, records: [{ id: 'q1', length: 12 }], sha256: '0'.repeat(64) },
      subject: { revisionIds: ['srev'], name: 's.fa', bytes: emptyBytes, records: [{ id: 's1', length: 12 }], sha256: '0'.repeat(64) },
      requestedThreads: 1,
      queuedAt: 1_700_000_000_000 + number * 1000,
      ...(options.title === undefined ? {} : { title: options.title }),
    };
    const record: RunRecord = {};
    return { snapshot, record, status: options.status ?? 'completed' };
  }

  function optionText(html: string, testid: string): string {
    const match = new RegExp(`<option\\b[^>]*data-testid="${testid}"[^>]*>([^<]*)</option>`).exec(html);
    expect(match, `expected <option data-testid="${testid}"> in HTML`).not.toBeNull();
    return match![1]!.trim();
  }

  it('renders Job Title in run options when set, omits it when empty or whitespace-only', async () => {
    const runs: readonly AnyRunView[] = [
      makeSearchRun(1),
      makeSearchRun(2, { title: 'Strict E-value 1e-10' }),
      makeSearchRun(3, { title: '   ' }),
      makeSearchRun(4, { title: 'Live compare', status: 'running' }),
    ];
    const resultsState = new Store<ResultsState>({
      phase: 'none',
      filters: {},
      subjectSort: { key: 'order', descending: false },
      hspSort: { key: 'rank', descending: false },
      queries: [],
      rounds: [],
      subjects: [],
      hidden: { subjects: 0, hsps: 0 },
      atSubjectLimit: false,
      outfmt0Subjects: 0,
      hsps: [],
      ranges: [],
      headings: new Map(),
    });
    const fakeResults = {
      state: resultsState,
      open: vi.fn(async () => undefined),
      setFilters: vi.fn(),
      selectRound: vi.fn(),
    } as unknown as ResultsBrowser;
    const fakeCoordinator = {} as Coordinator;

    const html = await renderToString(
      createSSRApp(ResultsPanel, {
        coordinator: fakeCoordinator,
        results: fakeResults,
        runs,
      }),
    );

    expect(optionText(html, 'run-1-option')).toBe('Run 1 · BLASTN · q.fa vs s.fa');
    expect(optionText(html, 'run-2-option')).toBe('Run 2 · Strict E-value 1e-10 · BLASTN · q.fa vs s.fa');
    expect(optionText(html, 'run-3-option')).toBe('Run 3 · BLASTN · q.fa vs s.fa');
    expect(optionText(html, 'run-4-option')).toBe('Run 4 · Live compare · BLASTN · q.fa vs s.fa (running)');
  });
});

// --- B-6: SearchPanel surfaces PSI-BLAST -num_iterations in Task Selection ---

describe('B-6: SearchPanel surfaces PSI-BLAST -num_iterations inside Task Selection', () => {
  async function renderSearchPanel(draft: SearchDraft): Promise<string> {
    const examples = {
      state: new Store<ExamplesState>({ saved: {} }),
      refresh: () => undefined,
    } as unknown as ExampleLoader;
    const counts = {
      state: new Store<CountsState>({ saved: {}, saving: {}, inTab: {}, list: [] }),
    } as unknown as CountsLoader;
    const subjectDatabase = {
      state: new Store({ phase: 'idle' }),
    } as unknown as SubjectDatabase;
    const attentionState: AttentionState = {
      keepAwake: false,
      wakeLock: 'unsupported',
      handheld: false,
      active: false,
      busy: false,
    };
    const attention = {
      state: new Store<AttentionState>(attentionState),
      setKeepAwake: vi.fn(),
    } as unknown as Attention;

    return renderToString(
      createSSRApp(SearchPanel, {
        draft,
        examples,
        counts,
        subjectDatabase,
        attention,
        attentionState,
      }),
    );
  }

  it('shows -num_iterations immediately in Task Selection when PSI-BLAST is selected and avoids duplicating it in Algorithm parameters', async () => {
    const engine = new FakeEngine();
    const data = makeDataService();
    const draft = new SearchDraft({
      engine,
      data,
      enqueueAll: async () => ({ ok: true, runIds: [] }),
      fetcher: { fetch: async () => ({ ok: false, reason: 'not-found' }) },
      now: () => 0,
      debounceMs: 0,
    });
    draft.setProgram('psiblast');
    await vi.waitFor(() => expect(draft.state.get().description?.program).toBe('psiblast'));

    // Algorithm parameters starts collapsed, yet param-num_iterations is visible inside Task Selection.
    let html = await renderSearchPanel(draft);
    expect(html).toContain('aria-expanded="false"');
    expect(html).not.toContain('data-testid="parameter-form"');
    expect(inputAttrs(html, 'param-num_iterations')).toContain('value="1"');

    // Changing -num_iterations updates the input and does NOT falsely mark Algorithm parameters as changed.
    draft.setField('-num_iterations', '3');
    html = await renderSearchPanel(draft);
    expect(inputAttrs(html, 'param-num_iterations')).toContain('value="3"');
    expect(html).not.toContain('data-testid="algorithm-parameters-changed"');
    expect(html).toContain('aria-expanded="false"');

    // When an Algorithm parameter (-evalue) changes, Algorithm parameters starts open with count (1 changed)
    // and renders PSI-BLAST Parameters (-out_pssm) WITHOUT duplicating param-num_iterations.
    draft.setField('-evalue', '1e-4');
    html = await renderSearchPanel(draft);
    expect(html).toContain('aria-expanded="true"');
    expect(html).toContain('data-testid="parameter-form"');
    expect(html).toContain('data-testid="param-out_pssm"');
    expect(html).toContain('(1 changed)');
    const matches = html.match(/data-testid="param-num_iterations"/g) ?? [];
    expect(matches).toHaveLength(1);
  });
});

// --- B-7: ResultFilters does not apply on blur / @change ---

describe('B-7: ResultFilters applies only on submit or Reset, not on input blur (@change)', () => {
  it('omits @change bindings on filter inputs while keeping form submit and Reset click', async () => {
    const source = readFileSync(new URL('../../src/ui/ResultFilters.vue', import.meta.url), 'utf8');
    const templateMatch = /<template>([\s\S]*?)<\/template>/.exec(source);
    expect(templateMatch).not.toBeNull();
    const template = templateMatch![1]!;

    // Form submits via apply, Reset clicks clear, and none of the three inputs trigger @change on blur.
    expect(template).toContain('@submit.prevent="apply"');
    expect(template).toContain('data-testid="filter-clear" @click="clear"');
    for (const testid of ['filter-evalue', 'filter-bits', 'filter-subject']) {
      const inputMatch = new RegExp(`<input\\b[^>]*data-testid="${testid}"[^>]*>`).exec(template);
      expect(inputMatch, `expected input ${testid}`).not.toBeNull();
      expect(inputMatch![0]).not.toMatch(/@change|v-on:change/);
    }

    // Renders existing filters cleanly into the three boxes.
    const fakeResults = { setFilters: vi.fn() } as unknown as ResultsBrowser;
    const html = await renderToString(
      createSSRApp(ResultFilters, {
        results: fakeResults,
        filters: { maxEValue: 1e-5, minBitScore: 50, subjectText: 's1' },
      }),
    );
    expect(inputAttrs(html, 'filter-evalue')).toContain('value="0.00001"');
    expect(inputAttrs(html, 'filter-bits')).toContain('value="50"');
    expect(inputAttrs(html, 'filter-subject')).toContain('value="s1"');
    expect(fakeResults.setFilters).not.toHaveBeenCalled();
  });
});
