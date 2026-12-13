// Build-time engine flags and development-only fake factories (build/reactors.ts).
// Real-engine builds emit null factories and never import src/infra/fake/*.
declare module 'virtual:losat-engine' {
  export const HAS_ENGINE_ASSETS: boolean;
}

declare module 'virtual:losat-fake-engine' {
  import type { EngineGateway, ToolEngine } from 'losat/ports';
  export const createFakeEngine: ((options?: { readonly phaseDelayMs?: number }) => EngineGateway & ToolEngine) | null;
}

declare module 'virtual:losat-fake-data' {
  import type { InputChecker, RecordScanner } from 'losat/ports';
  export const createFakeDataParts: (() => { readonly scanner: RecordScanner; readonly checker: InputChecker }) | null;
}
