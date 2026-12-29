// Loads an engine module for the Gateway (gateway.ts, `load`) in a worker of its own (module-loader-worker.ts): the fetch,
// the SHA-256 check and the compile run off the page's main thread, and the page gets the compiled module, which it posts to
// each Engine worker that needs it. Loaded on the main thread, a module kept that thread busy in WebKit for 0.7-1.3 s (the
// serial one) and 0.9-1.2 s (the threaded one), and the page did not answer meanwhile; loaded in a worker, 0.2-0.5 s, the
// time WebKit's main thread takes to hand the file's bytes to the worker (line NP WW4k, 2026-11-29, WW/ww4k/probe). Each
// module has a loader worker of its own: on one page served from the machine itself, one worker loading both made both
// ready later in Chromium and WebKit than two (probe 5). A loader starts when its module is asked for, after a loader that is
// still starting, and ends with its answer.
import { isUnread } from '../../domain/unread.js';
import { UnavailableError, type EngineDownloadProgress } from '../../ports/engine.js';
import type { ReactorAsset } from '../reactor/assets.js';
import type { LoaderAnswer, LoaderCommand, ModuleSource } from './protocol.js';

type OnProgress = (progress: EngineDownloadProgress) => void;

/** Settles when the script of the loader that was started last runs or cannot; undefined when no loader is starting. */
let starting: Promise<void> | undefined;

/**
 * Loads `asset` in a new loader worker, which ends with its answer: the compiled module; the asset itself where the browser
 * cannot post a compiled module, or the page cannot read the posted one (it was checked, and the Engine worker fetches and
 * compiles it); or the loader's error, an UnavailableError again where it was one (a file that could not be downloaded or is
 * not this release's). A loader whose script cannot be loaded fails with `notStarted`, as an UnavailableError; a
 * `createWorker` that throws fails with its own error. `onProgress` is told how much of the file came while it downloads.
 *
 * Loaders start one after the other: each once the script of the one before it runs. In WebKit the second of two workers that
 * start together from one script has no service worker (`navigator.serviceWorker.controller` is null in it), and its requests
 * go to the network. LOSAT Web, kept for use without one, then could not load the second of two modules asked for together: a
 * search on several threads waited for a network that did not answer (offline.spec.ts, Playwright's WebKit, 2026-12-21).
 */
export async function loadInWorker(asset: ReactorAsset, notStarted: string, onProgress?: OnProgress, createWorker: () => Worker = startLoader): Promise<ModuleSource> {
  const before = starting;
  let settle!: () => void;
  const mine = new Promise<void>((resolve) => (settle = resolve));
  starting = mine;
  const started = (): void => {
    if (starting === mine) starting = undefined;
    settle();
  };
  if (before !== undefined) await before;
  try {
    return await answerOf(createWorker(), asset, notStarted, started, onProgress);
  } finally {
    // Also where the script could not be loaded: it holds no other loader back.
    started();
  }
}

/** What `worker` answers to `asset`; `started` is called when its script runs. */
function answerOf(worker: Worker, asset: ReactorAsset, notStarted: string, started: () => void, onProgress: OnProgress | undefined): Promise<ModuleSource> {
  return new Promise<ModuleSource>((resolve, reject) => {
    const end = (): void => {
      worker.onmessage = null;
      worker.onerror = null;
      worker.onmessageerror = null;
      worker.terminate();
    };
    const unread = () => {
      end();
      // Mostly the loaded module, whose file the loader checked first: as for `checked`, the Engine worker fetches and
      // compiles it. A progress message can be lost too, and which one it was cannot be told: a loader left running
      // could have sent its answer already, so the Engine worker downloads the file, without telling how much came.
      resolve({ asset });
    };
    worker.onmessage = (event: MessageEvent<LoaderAnswer | null>) => {
      const answer = event.data;
      if (isUnread(answer)) return unread();
      if (answer.type === 'started') return started();
      if (answer.type === 'progress') return onProgress?.(answer.progress);
      end();
      if (answer.type === 'loaded') resolve({ module: answer.module, artifact: answer.artifact });
      else if (answer.type === 'checked') resolve({ asset });
      else reject(answer.name === 'UnavailableError' ? new UnavailableError(answer.message) : new Error(answer.message));
    };
    worker.onerror = (event) => {
      event.preventDefault();
      end();
      // A script that could not be loaded: an error event without a message (gateway.ts, startGeneration).
      reject(new UnavailableError(notStarted));
    };
    worker.onmessageerror = unread;
    const command: LoaderCommand = { asset };
    worker.postMessage(command);
  });
}

function startLoader(): Worker {
  return new Worker(new URL('./module-loader-worker.js', import.meta.url), { type: 'module', name: 'losat-loader' });
}
