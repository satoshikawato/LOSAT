// Runs the `<script setup>` of a component in Node, where there is no DOM: its watchers and lifecycle hooks run as in the
// page, its template does not (support/ssr.ts draws that). A test calls what the template's events call, and gives the
// template's refs stand-ins.
import { createRenderer, h, ssrContextKey, type Component, type VNode } from 'vue';

interface Box {
  readonly children: unknown[];
}
const { createApp } = createRenderer<Box, Box>({
  insert: () => {},
  remove: () => {},
  createElement: () => ({ children: [] }),
  createText: () => ({ children: [] }),
  createComment: () => ({ children: [] }),
  setText: () => {},
  setElementText: () => {},
  parentNode: () => null,
  nextSibling: () => null,
  patchProp: () => {},
});

/**
 * The bindings of a component's setup (its refs unwrapped; a ref is set by assignment), mounted with the props that
 * `props` gives, which are followed when they change. `State` names the bindings that the test uses.
 */
export function runSetup<State extends object>(component: Component, props: () => Record<string, unknown>): { readonly state: State; readonly stop: () => void } {
  const undrawn = { ...(component as object), ssrRender: undefined, render: () => null } as Component;
  let mounted: VNode | undefined;
  const app = createApp({ render: () => (mounted = h(undrawn, props())) });
  // Vite compiles components for the server renderer in the unit tests: their setup registers the module there.
  app.provide(ssrContextKey, {});
  app.mount({ children: [] });
  const instance = mounted?.component as unknown as { readonly setupState: State } | null | undefined;
  if (instance == null) throw new Error('the component was not mounted');
  return { state: instance.setupState, stop: () => app.unmount() };
}
