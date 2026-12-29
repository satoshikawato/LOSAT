// Loads an engine module for the Gateway (gateway.ts, `load`) in a worker of its own (module-loader-worker.ts): the fetch,
// the SHA-256 check and the compile run off the page's main thread, and the page gets the compiled module, which it posts to
// each Engine worker that needs it. Loaded on the main thread, a module kept that thread busy in WebKit for 0.7-1.3 s (the
// serial one) and 0.9-1.2 s (the threaded one), and the page did not answer meanwhile; loaded in a worker, 0.2-0.5 s, the
// time WebKit's main thread takes to hand the file's bytes to the worker (line NP WW4k, 2026-11-29, WW/ww4k/probe). Each
// module has a loader worker of its own: on one page served from the machine itself, one worker loading both made both
// ready later in Chromium and WebKit than two (probe 5). A loader starts when its module is asked for, after a loader that is
// still starting, and ends with its answer.
import { isUnread } from '../../domain/unread.js';
import { UnavailableError } from '../../ports/engine.js';
import type { ReactorAsset } from '../reactor/assets.js';
import { startInTurn } from '../worker-start.js';
import type { LoaderAnswer, LoaderCommand, ModuleSource } from './protocol.js';

/**
 * Loads `asset` in a new loader worker, which ends with its answer: the compiled module; the asset itself where the browser
 * cannot post a compiled module, or the page cannot read the posted one (it was checked, and the Engine worker fetches and
 * compiles it); or the loader's error, an UnavailableError again where it was one (a file that could not be downloaded or is
 * not this release's). A loader whose script cannot be loaded fails with `notStarted`, as an UnavailableError; a
 * `createWorker` that throws fails with its own error.
 *
 * Loaders start one after the other (startInTurn).
 */
export function loadInWorker(asset: ReactorAsset, notStarted: string, createWorker: () => Worker = startLoader): Promise<ModuleSource> {
  return startInTurn((started) => answerOf(createWorker(), asset, notStarted, started));
}

/** What `worker` answers to `asset`; `started` is called when its script runs. */
function answerOf(worker: Worker, asset: ReactorAsset, notStarted: string, started: () => void): Promise<ModuleSource> {
  return new Promise<ModuleSource>((resolve, reject) => {
    const end = (): void => {
      worker.onmessage = null;
      worker.onerror = null;
      worker.onmessageerror = null;
      worker.terminate();
    };
    const unread = () => {
      end();
      // Only the loaded module can fail to be read here, and the loader checked its file first: as for `checked`, the
      // Engine worker fetches and compiles it.
      resolve({ asset });
    };
    worker.onmessage = (event: MessageEvent<LoaderAnswer | null>) => {
      const answer = event.data;
      if (isUnread(answer)) return unread();
      if (answer.type === 'started') return started();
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
