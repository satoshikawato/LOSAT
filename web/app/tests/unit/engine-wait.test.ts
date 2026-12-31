// The line beside Run LOSAT while a form waits for the engine (ui/useEngineWait.ts, EngineWait.vue): which worker's
// download each form shows, that a hidden panel says nothing, and that a screen reader is told once of a wait. The runs of
// the page in tests/e2e/engine-download.spec.ts show the line itself.
import { defineComponent, nextTick, shallowReactive } from 'vue';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { BlastFormatterDraft } from '../../src/application/blast-formatter-draft';
import type { EngineDownloads } from '../../src/application/engine-downloads';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { MaskingDraft } from '../../src/application/masking-draft';
import { Store } from '../../src/application/store';
import { ToolDraft } from '../../src/application/tool-draft';
import type { DataGateway } from '../../src/ports/data';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { told } from '../../src/ui/announcer';
import FormatArchivePanel from '../../src/ui/FormatArchivePanel.vue';
import MakeblastdbPanel from '../../src/ui/MakeblastdbPanel.vue';
import MaskingPanel from '../../src/ui/MaskingPanel.vue';
import { useEngineWait } from '../../src/ui/useEngineWait';
import WindowMaskerPanel from '../../src/ui/WindowMaskerPanel.vue';
import { runSetup } from './support/component-setup';
import { renderHtml } from './support/ssr';

const DATA = { bytes: 4_200_000, total: 9_800_000 };
const DATA_WORDS = 'Downloading the engine: 4.2\u00A0MB of 9.8\u00A0MB';
const ENGINE = { bytes: 0 };
const ENGINE_WORDS = 'Downloading the engine: no data yet';
const LOADING = 'Loading the engine…';

beforeEach(() => {
  vi.useFakeTimers();
  told.status.value = { key: 0, text: '' };
});
afterEach(() => {
  stop();
  vi.useRealTimers();
});
let stop: () => void = () => undefined;

/** A form's line; `at` changes what the form is given, `words` reads the line, and `tellings` counts what a screen reader was told. */
function line(form: 'search' | 'tool', at: { shown?: boolean; describing?: boolean } = {}, engineDownloads?: Store<EngineDownloads>) {
  const now = shallowReactive({ shown: true, describing: false, ...at });
  const component = defineComponent({
    props: { shown: Boolean, engineDownloads: Object },
    setup: (props) => ({ words: useEngineWait(form, props as { shown: boolean; engineDownloads?: Store<EngineDownloads> }, () => now.describing) }),
  });
  const mounted = runSetup<{ readonly words: string | undefined }>(component, () => ({ shown: now.shown, engineDownloads }));
  stop = mounted.stop;
  return { now, words: () => mounted.state.words, tellings: () => told.status.value.key };
}

describe('the line of a form that waits for the engine', () => {
  it("shows the Data worker's download in every form, and the Engine worker's in a tool's only, after the other", async () => {
    for (const [form, engineOnly] of [['search', undefined], ['tool', ENGINE_WORDS]] as const) {
      const downloads = new Store<EngineDownloads>({});
      const { words } = line(form, {}, downloads);
      expect(words(), form).toBeUndefined();
      downloads.set({ engine: ENGINE });
      expect(words(), form).toBe(engineOnly);
      downloads.set({ data: DATA, engine: ENGINE });
      expect(words(), form).toBe(DATA_WORDS);
      downloads.set({ data: undefined, engine: undefined });
      expect(words(), form).toBeUndefined();
      await nextTick();
      stop();
    }
  });

  it('says that the engine loads once the describe has waited 0.4 s, then how much came', async () => {
    const downloads = new Store<EngineDownloads>({});
    const { now, words } = line('search', { describing: true }, downloads);
    vi.advanceTimersByTime(399);
    expect(words()).toBeUndefined();
    vi.advanceTimersByTime(1);
    expect(words()).toBe(LOADING);
    downloads.set({ data: DATA });
    expect(words()).toBe(DATA_WORDS);
    downloads.set({});
    expect(words()).toBe(LOADING);
    now.describing = false;
    await nextTick();
    expect(words()).toBeUndefined();
    // The next describe waits its own 0.4 s.
    now.describing = true;
    await nextTick();
    vi.advanceTimersByTime(399);
    expect(words()).toBeUndefined();
  });

  it('says nothing in a hidden panel, whose wait begins when it is shown', async () => {
    const downloads = new Store<EngineDownloads>({ data: DATA });
    const { now, words, tellings } = line('tool', { shown: false, describing: true }, downloads);
    await vi.advanceTimersByTimeAsync(1000);
    expect(words()).toBeUndefined();
    downloads.set({});
    expect(tellings()).toBe(0);
    now.shown = true;
    await nextTick();
    expect(words()).toBeUndefined();
    await vi.advanceTimersByTimeAsync(400);
    expect(words()).toBe(LOADING);
    expect(tellings()).toBe(1);
  });

  it('is told to a screen reader once, not again when the bytes change or the last of them came', async () => {
    const downloads = new Store<EngineDownloads>({});
    const { now, tellings } = line('search', { describing: true }, downloads);
    await vi.advanceTimersByTimeAsync(400);
    expect(told.status.value).toEqual({ key: 1, text: LOADING });
    for (const change of [{ data: ENGINE }, { data: DATA }, {}]) {
      downloads.set(change);
      await vi.advanceTimersByTimeAsync(10);
    }
    expect(tellings()).toBe(1);
    now.describing = false;
    await vi.advanceTimersByTimeAsync(10);
    // A later download, as of a press after one that failed.
    downloads.set({ data: ENGINE });
    await vi.advanceTimersByTimeAsync(10);
    expect(told.status.value).toEqual({ key: 2, text: 'Downloading the engine' });
  });

  it('still says that the engine loads in a panel that is given no downloads', async () => {
    const { words } = line('tool', { describing: true });
    await vi.advanceTimersByTimeAsync(400);
    expect(words()).toBe(LOADING);
  });
});

describe('the tool tabs', () => {
  const engine = new FakeEngine();
  const common = { engine, enqueueToolAll: () => Promise.resolve({ ok: true as const, runIds: [] }) };
  const data = {} as DataGateway;
  const coordinator = { state: new Store({ runs: [] }), sessionMadeCounts: () => [], sessionArchives: () => [] };
  const counts = { state: new Store({ list: [], listRead: { state: 'ready' } }) };
  const noArchive = () => Promise.reject(new Error('no archive'));
  it.each([
    ['WindowMasker', WindowMaskerPanel, { draft: new ToolDraft({ ...common, data }), coordinator, counts }],
    ['Masking', MaskingPanel, { draft: new MaskingDraft({ ...common, data }) }],
    ['makeblastdb', MakeblastdbPanel, { draft: new MakeblastdbDraft(common), coordinator }],
    ['Format Archive', FormatArchivePanel, { draft: new BlastFormatterDraft({ ...common, getSessionArchiveFile: noArchive, getSessionArchiveReads: () => ({ files: [] }) }), coordinator }],
  ])('%s shows the line once, beside its first Run LOSAT and as no status region, and not while it is hidden', async (_name, panel, props) => {
    const engineDownloads = new Store<EngineDownloads>({ engine: ENGINE });
    const html = await renderHtml(panel, { ...props, shown: true, engineDownloads });
    expect(html.split('data-testid="engine-loading"')).toHaveLength(2);
    // The row that shows the command, and the line after it.
    expect(html).toMatch(new RegExp(`-command"(?:(?!</p>).)*</p>(?:<!--.*?-->)*<p class="muted elapsed" data-testid="engine-loading">(?:(?!</p>).)*${ENGINE_WORDS}</p>`, 's'));
    expect(await renderHtml(panel, { ...props, shown: false, engineDownloads })).not.toContain('engine-loading');
  });
});
