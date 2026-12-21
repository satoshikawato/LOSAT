// The engine modules of this build (build/reactors.ts); null in a build without them.
declare module 'virtual:losat-engine' {
  import type { EngineAssets } from 'losat';
  export const ENGINE_ASSETS: EngineAssets | null;
}
// The FakeEngine of a build without the engine modules (build/reactors.ts); null in a build with them.
declare module 'virtual:losat-fake-engine' {
  import type { EngineGateway, ToolEngine } from 'losat/ports';
  export const createFakeEngine: ((options?: { readonly phaseDelayMs?: number }) => EngineGateway & ToolEngine) | null;
}
// The Data worker's fake readers of a build without the engine modules (build/reactors.ts); null in a build with them.
declare module 'virtual:losat-fake-data' {
  import type { InputChecker, RecordScanner } from 'losat/ports';
  export const createFakeDataParts: (() => { readonly scanner: RecordScanner; readonly checker: InputChecker; readonly letters: import('./ports/letters').RecordLetterReader }) | null;
}
