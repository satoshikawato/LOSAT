// How much came of the engine file while it downloads, for the forms that wait for it (ui/useEngineWait.ts). Two workers
// download the same file, each for its own work: the Data worker describes the programs and the tools and checks a
// search's words, and the Engine worker checks a tool's words. The composition root keeps the one store of both.
import type { EngineDownloadProgress } from 'losat/ports';

/** Each is undefined while that worker downloads nothing. */
export interface EngineDownloads {
  /** The Data worker's: every form waits for it. */
  readonly data?: EngineDownloadProgress | undefined;
  /** The Engine worker's serial module: the forms of the tools wait for it too. */
  readonly engine?: EngineDownloadProgress | undefined;
}
