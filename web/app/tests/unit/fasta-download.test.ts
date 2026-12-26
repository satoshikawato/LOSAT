// NCBI's "Download" of hit sequences in the band of the shown subject (ui/FastaDownload.vue in AlignmentsView's box of
// its buttons, `listIn`): the open list goes into that box, after the buttons' row. The box can leave the page and come
// back: Vue writes null into its template ref when it leaves, and the Download drawn with the new box gets that null
// until the new box is in the page. The list still opens in the box.
import { readFileSync } from 'node:fs';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { compile, createRenderer, defineComponent, nextTick, ref, shallowRef, ssrContextKey, type Component } from 'vue';
import { compileScript, parse } from 'vue/compiler-sfc';
import type { ResultsBrowser, ResultsState } from '../../src/application/results';
import FastaDownload from '../../src/ui/FastaDownload.vue';
import type { FastaFiles } from '../../src/ui/fasta-files';

beforeEach(() => vi.stubGlobal('document', { addEventListener: () => {}, removeEventListener: () => {} }));
afterEach(() => {
  vi.unstubAllGlobals();
  vi.restoreAllMocks();
});

// A test renderer of Vue's own (the tests run in Node, with no document): its elements keep their tag and props, and
// its tree changes only as Vue renders.
interface Node {
  tag: string;
  props: Record<string, unknown>;
  children: Node[];
  parent: Node | null;
}
const node = (tag: string): Node => ({ tag, props: {}, children: [], parent: null });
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
  setElementText: (element) => {
    element.children = [];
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

/** AlignmentsView's band, whose box of its buttons is in the page while `shown`; what Vue warns of, and what threw. */
function band() {
  const shown = ref(true);
  const files = { state: shallowRef({}) } as unknown as FastaFiles;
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
