// The "Download" of hit sequences (ui/FastaDownload.vue) as it is drawn and pressed.
// In the band of the shown subject (AlignmentsView, `listIn`) the open list goes into the band, after
// the buttons' row. The band can leave the page and come back: Vue writes null into its template ref when it leaves, and the
// Download drawn with the new band gets that null until the new band is in the page. The list still opens in the band.
// The last item of the list, the file with flanks, is a form: its button and Enter in a box of its lengths submit it.
import { readFileSync } from 'node:fs';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { compile, createRenderer, defineComponent, nextTick, ref, shallowRef, ssrContextKey, type Component } from 'vue';
import { compileScript, parse } from 'vue/compiler-sfc';
import type { ResultsBrowser, ResultsState } from '../../src/application/results';
import type { DescribeOptions, ExtractOptions } from '../../src/application/sequence-files';
import { told } from '../../src/ui/announcer';
import FastaDownload from '../../src/ui/FastaDownload.vue';
import type { FastaFiles, FlankTexts } from '../../src/ui/fasta-files';

beforeEach(() => {
  focused = undefined;
  for (const kind of ['status', 'alert'] as const) told[kind].value = { key: told[kind].value.key, text: '' };
  vi.stubGlobal('document', { addEventListener: () => {}, removeEventListener: () => {} });
});
afterEach(() => {
  vi.unstubAllGlobals();
  vi.restoreAllMocks();
});

// A test renderer of Vue's own (the tests run in Node, with no document): its elements keep their tag, props and text,
// and its tree changes only as Vue renders.
interface Node {
  tag: string;
  /** The text that is the whole content of an element (no text in the middle of others). */
  text?: string;
  props: Record<string, unknown>;
  children: Node[];
  parent: Node | null;
  focus(): void;
}
/** The test ID of what was given the focus last. */
let focused: unknown;
function node(tag: string): Node {
  const made: Node = { tag, props: {}, children: [], parent: null, focus: () => (focused = made.props['data-testid']) };
  return made;
}
function detach(child: Node): void {
  const siblings = child.parent?.children;
  if (siblings !== undefined) siblings.splice(siblings.indexOf(child), 1);
  child.parent = null;
}
const renderer = createRenderer<Node, Node>({
  createElement: node,
  createText: () => node('#text'),
  createComment: () => node('#comment'),
  setText: () => undefined,
  setElementText: (element, text) => {
    element.children = [];
    element.text = text.trim();
  },
  insert: (child, parent, anchor) => {
    detach(child);
    const at = anchor === null || anchor === undefined ? -1 : parent.children.indexOf(anchor);
    parent.children.splice(at < 0 ? parent.children.length : at, 0, child);
    child.parent = parent;
  },
  remove: detach,
  parentNode: (child) => child.parent,
  nextSibling: (child) => child.parent?.children[child.parent.children.indexOf(child) + 1] ?? null,
  patchProp: (element, key, _previous, next) => {
    element.props[key] = next;
  },
});
function find(root: Node, testid: string): Node | undefined {
  if (root.props['data-testid'] === testid) return root;
  for (const child of root.children) {
    const found = find(child, testid);
    if (found !== undefined) return found;
  }
  return undefined;
}

// Vite compiles components for the server renderer in the unit tests: FastaDownload's template, as its file has it, is
// compiled here for this renderer as Vite compiles it for the page (its bindings from its `<script setup>`), with its
// own setup.
const { descriptor } = parse(readFileSync(new URL('../../src/ui/FastaDownload.vue', import.meta.url), 'utf8'));
const render = compile(descriptor.template!.content, { prefixIdentifiers: true, bindingMetadata: compileScript(descriptor, { id: 'download' }).bindings! });
const Download = { ...(FastaDownload as object), ssrRender: undefined, render } as Component;

/** AlignmentsView's band, in the page while `shown`; what Vue warns of, and what threw. */
function band() {
  const shown = ref(true);
  const files = { state: shallowRef({}), flanks: shallowRef({ left: '100', right: '100' }) } as unknown as FastaFiles;
  const Band = defineComponent({
    components: { FastaDownload: Download },
    setup: () => ({ shown, buttons: ref<Node>(), files, results: {} as ResultsBrowser, state: {} as ResultsState }),
    render: compile(`<div v-if="shown" data-testid="band"><div ref="buttons" data-testid="box"><div data-testid="row">
      <FastaDownload :results="results" :state="state" :files="files" place="run-1/0/0/subject 2" :s-idxs="[2]" :list-in="buttons" testid="download" />
    </div></div></div>`),
  });
  // Vue's own warnings (an app's warnHandler would change them: Vue throws on a null in its message).
  const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
  const warned = () => warn.mock.calls.map((args) => String(args[0]));
  const thrown: string[] = [];
  const app = renderer.createApp(Band);
  app.config.errorHandler = (error) => thrown.push(String(error));
  // Their setup registers the module with the server renderer's context.
  app.provide(ssrContextKey, {});
  const root = node('#root');
  app.mount(root);
  return { shown, root, warned, thrown, stop: () => app.unmount() };
}

/** Where the list is after a click on Download: its box and the elements before it there, or nowhere. */
async function openedIn(root: Node): Promise<string> {
  const button = find(root, 'download');
  if (button === undefined) return 'no Download';
  (button.props.onClick as (event: unknown) => void)({});
  await nextTick();
  const list = find(root, 'download-menu');
  if (list === undefined) return 'nowhere';
  const box = list.parent!;
  const before = box.children.slice(0, box.children.indexOf(list)).filter((child) => !child.tag.startsWith('#'));
  return `${String(box.props['data-testid'])}, after ${before.map((child) => String(child.props['data-testid'])).join(' ')}`;
}

describe('FastaDownload in the band of the shown subject', () => {
  it('opens its list in the box of the buttons, after their row, and again after the box left the page and came back', async () => {
    const { shown, root, warned, thrown, stop } = band();
    await nextTick();
    expect(await openedIn(root)).toBe('box, after row');
    expect(await openedIn(root)).toBe('nowhere');
    shown.value = false;
    await nextTick();
    expect(find(root, 'band')).toBeUndefined();
    shown.value = true;
    await nextTick();
    await nextTick();
    expect({ opened: await openedIn(root), warned: warned(), thrown }).toEqual({ opened: 'box, after row', warned: [], thrown: [] });
    stop();
  });
});

/** Two places with a "Download" (the Descriptions and the Alignments), their boxes of the lengths, and the files asked. */
function twoPlaces(unit: 'nt' | 'aa' = 'nt') {
  const asked: { readonly place: string; readonly options: ExtractOptions }[] = [];
  const described: { readonly place: string; readonly options: DescribeOptions }[] = [];
  const files = {
    state: shallowRef({}),
    flanks: shallowRef<FlankTexts>({ left: '100', right: '100' }),
    extract: (place: string, options: ExtractOptions) => void asked.push({ place, options }),
    describe: (place: string, options: DescribeOptions) => void described.push({ place, options }),
  } as unknown as FastaFiles;
  // The subjects' HSPs, and what a file takes of each.
  const results = {
    hspIdsOfSubjects: (sIdxs: readonly number[], occurrence?: number) => sIdxs.map((sIdx) => `HSP of ${sIdx} in ${occurrence ?? 'all'}`),
    hitSources: (ids: readonly string[]) => ids.map((id) => `source: ${id}`),
    descriptions: (sIdxs: readonly number[], occurrence?: number) => `rows of ${sIdxs.join(' ')} in ${occurrence ?? 'all'}`,
  } as unknown as ResultsBrowser;
  const snapshot = { number: 3, program: 'tblastn', queuedAt: Date.UTC(2026, 11, 30, 1, 2, 3) };
  const state = { loaded: { run: { snapshot }, units: { query: 'aa', subject: unit } } } as unknown as ResultsState;
  const Page = defineComponent({
    components: { FastaDownload: Download },
    setup: () => ({ files, results, state }),
    render: compile(`<div>
      <FastaDownload :results="results" :state="state" :files="files" place="table" :s-idxs="[4, 1]" :occurrence="2" descriptions testid="table" />
      <FastaDownload :results="results" :state="state" :files="files" place="subject" :s-idxs="[1]" testid="subject" />
    </div>`),
  });
  const app = renderer.createApp(Page);
  app.provide(ssrContextKey, {});
  const root = node('#root');
  app.mount(root);
  const part = (testid: string) => {
    const found = find(root, testid);
    if (found === undefined) throw new Error(`no ${testid} on the page`);
    return found;
  };
  const press = async (testid: string) => {
    (part(testid).props.onClick as (event: unknown) => void)({});
    await nextTick();
  };
  const type = async (testid: string, value: string) => {
    (part(testid).props.onInput as (event: unknown) => void)({ target: { value } });
    await nextTick();
  };
  /** What the item's button does, and Enter in a box of the form: the browser submits the form that they are in. */
  const submit = async (testid: string) => {
    let form: Node | null = part(testid);
    while (form !== null && form.tag !== 'form') form = form.parent;
    const event = { preventDefault: vi.fn() };
    (form!.props.onSubmit as (event: unknown) => void)(event);
    // The page is not left for the form's address.
    expect(event.preventDefault).toHaveBeenCalledTimes(1);
    await nextTick();
  };
  const isOpen = (testid: string) => find(root, `${testid}-menu`) !== undefined;
  const lengths = (testid: string) => ['left', 'right'].map((side) => part(`${testid}-flank-${side}`).props.value);
  return { files, asked, described, part, press, type, submit, isOpen, lengths, has: (testid: string) => find(root, testid) !== undefined, stop: () => app.unmount() };
}
const PREFIX = 'losat-run3-tblastn-20261230T010203Z';

describe("the Descriptions' own table", () => {
  it('is the last item of the list above the Descriptions alone, asked with the marked subjects in their order and the pattern occurrence', async () => {
    const page = twoPlaces();
    await page.press('table');
    await page.press('subject');
    const items = (testid: string) => {
      const found: string[] = [];
      const walk = (at: Node): void => {
        if (at.tag === 'button') found.push(at.text ?? '');
        at.children.forEach(walk);
      };
      walk(page.part(`${testid}-menu`));
      return found;
    };
    const fasta = ['FASTA (complete sequence)', 'FASTA (aligned sequences)', 'FASTA (aligned and flanking sequences)'];
    expect([items('table'), items('subject')]).toEqual([[...fasta, 'Descriptions Table (CSV)'], fasta]);
    await page.press('table-descriptions');
    expect(page.described).toEqual([{ place: 'table', options: { source: 'rows of 4 1 in 2', fileName: `${PREFIX}.descriptions.csv` } }]);
    expect([page.asked, page.isOpen('table'), focused]).toEqual([[], false, 'table']);
    page.stop();
  });
});

describe('the file with flanks', () => {
  it('is asked with the lengths in its boxes, every HSP of the subjects and a file name of its own, by its button and by Enter in a box', async () => {
    const page = twoPlaces();
    await page.press('table');
    expect(page.lengths('table')).toEqual(['100', '100']);
    expect(page.part('table-flanking').props).toMatchObject({ type: 'submit' });
    await page.submit('table-flanking');
    const sources = ['source: HSP of 4 in 2', 'source: HSP of 1 in 2'];
    const file = (left: number, right: number) => ({ place: 'table', options: { sources, region: { kind: 'flanked', flanks: { left, right } }, fileName: `${PREFIX}.flanking.fa` } });
    expect(page.asked).toEqual([file(100, 100)]);
    // The list closes with the choice, and the focus stays on its button.
    expect([page.isOpen('table'), focused]).toEqual([false, 'table']);

    await page.press('table');
    await page.type('table-flank-left', ' 25 ');
    await page.type('table-flank-right', '');
    expect(page.has('table-flank-error')).toBe(false);
    await page.submit('table-flank-right');
    expect(page.asked).toEqual([file(100, 100), file(25, 0)]);
    page.stop();
  });

  it("leaves NCBI's files as they are, whatever its boxes say", async () => {
    const page = twoPlaces();
    await page.press('subject');
    await page.type('subject-flank-left', 'x');
    await page.press('subject-aligned');
    await page.press('subject');
    await page.press('subject-complete');
    const sources = ['source: HSP of 1 in all'];
    expect(page.asked).toEqual([
      { place: 'subject', options: { sources, region: { kind: 'hit' }, fileName: `${PREFIX}.aligned.fa` } },
      { place: 'subject', options: { sources, region: { kind: 'whole' }, fileName: `${PREFIX}.sequences.fa` } },
    ]);
    page.stop();
  });

  it('has one pair of lengths for every place, kept while the lists are closed, in the letters of the subject', async () => {
    const page = twoPlaces();
    await page.press('table');
    await page.type('table-flank-left', '7');
    await page.press('table');
    expect(page.isOpen('table')).toBe(false);
    await page.press('subject');
    expect(page.lengths('subject')).toEqual(['7', '100']);
    await page.type('subject-flank-right', '8');
    await page.submit('subject-flank-right');
    expect(page.asked.map(({ options }) => options.region)).toEqual([{ kind: 'flanked', flanks: { left: 7, right: 8 } }]);
    await page.press('table');
    expect(page.lengths('table')).toEqual(['7', '8']);
    page.stop();
    for (const unit of ['nt', 'aa'] as const) {
      const other = twoPlaces(unit);
      await other.press('table');
      const boxes = other.part('table-flank-right').parent!.parent!;
      expect(boxes.children.at(-1)!.text).toBe(unit);
      other.stop();
    }
  });

  it('names its boxes by the file that they are for, and describes each by its unit', async () => {
    const page = twoPlaces('aa');
    await page.press('table');
    const boxes = page.part('table-flank-left').parent!.parent!;
    expect(boxes.props).toMatchObject({ role: 'group', 'aria-labelledby': page.part('table-flanking').props.id });
    const unit = boxes.children.at(-1)!;
    expect(unit.text).toBe('aa');
    for (const side of ['left', 'right']) expect(page.part(`table-flank-${side}`).props['aria-describedby']).toBe(unit.props.id);
    page.stop();
  });

  it('tells what is wrong once, also with the lists of both places open', async () => {
    const page = twoPlaces();
    await page.press('table');
    await page.press('subject');
    expect([page.isOpen('table'), page.isOpen('subject')]).toEqual([true, true]);
    await page.type('subject-flank-left', 'x');
    await nextTick();
    expect(told.alert.value.text).toBe('A flank is a whole number, 0 or more.');
    page.stop();
  });

  it.each([
    ['left', '-1', 'A flank is a whole number, 0 or more.'],
    ['right', '1.5', 'A flank is a whole number, 0 or more.'],
    ['right', '1000000000000001', 'A flank is at most 1,000,000,000,000,000.'],
  ] as const)('is not asked with a wrong length (%s "%s"), by its button or by Enter, and says why at its box', async (side, text, reason) => {
    const page = twoPlaces();
    const other = side === 'left' ? 'right' : 'left';
    await page.press('table');
    expect(page.part('table-flanking').props['aria-disabled']).toBeUndefined();
    await page.type(`table-flank-${side}`, text);
    await nextTick();
    const error = page.part('table-flank-error');
    expect(error.text).toBe(reason);
    expect(told.alert.value.text).toBe(reason);
    expect(page.part(`table-flank-${side}`).props).toMatchObject({ 'aria-invalid': 'true', 'aria-describedby': expect.stringMatching(new RegExp(` ${String(error.props.id)}$`)) });
    expect(page.part('table-flanking').props['aria-describedby']).toBe(error.props.id);
    expect(page.part(`table-flank-${other}`).props['aria-invalid']).toBeUndefined();
    expect(page.part('table-flanking').props['aria-disabled']).toBe(true);
    await page.submit('table-flanking');
    await page.submit(`table-flank-${side}`);
    expect(page.asked).toEqual([]);
    // The list stays open for the correction.
    expect(page.isOpen('table')).toBe(true);
    await page.type(`table-flank-${side}`, '3');
    expect(page.has('table-flank-error')).toBe(false);
    expect(page.part(`table-flank-${side}`).props['aria-invalid']).toBeFalsy();
    expect(page.part('table-flanking').props['aria-describedby']).toBeUndefined();
    await page.submit(`table-flank-${side}`);
    expect(page.asked.map(({ options }) => options.region)).toEqual([{ kind: 'flanked', flanks: { left: 100, right: 100, [side]: 3 } }]);
    page.stop();
  });
});
