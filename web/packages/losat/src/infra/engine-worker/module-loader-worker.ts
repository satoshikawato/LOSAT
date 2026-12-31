// The worker of the module loader (module-loader.ts): fetches, checks and compiles one engine module (loadReactor) off the
// page's main thread and posts it to the page.
import { failureText } from '../../domain/failure.js';
import { isUnread } from '../../domain/unread.js';
import { loadReactor } from '../reactor/instance.js';
import type { LoaderAnswer, LoaderCommand } from './protocol.js';

const scope = self as unknown as {
  onmessage: ((event: MessageEvent<LoaderCommand | null>) => void) | null;
  onmessageerror: (() => void) | null;
  postMessage(message: LoaderAnswer): void;
};

// A command that this worker cannot read: the Engine worker fetches, checks and compiles the module.
const unread = (): void => scope.postMessage({ type: 'checked' });
scope.onmessageerror = unread;
scope.onmessage = (event) => (isUnread(event.data) ? unread() : void answer(event.data));
scope.postMessage({ type: 'started' });

async function answer(command: LoaderCommand): Promise<void> {
  let loaded: Awaited<ReturnType<typeof loadReactor>>;
  try {
    loaded = await loadReactor(command.asset, { onProgress: (progress) => scope.postMessage({ type: 'progress', progress }) });
  } catch (error) {
    // An error that crosses a worker keeps its name only (ports/engine.ts, isUnavailable): the page rebuilds it.
    const thrown = failureText(error);
    scope.postMessage({ type: 'failed', name: thrown.name, message: thrown.message });
    return;
  }
  try {
    scope.postMessage({ type: 'loaded', module: loaded.module, artifact: loaded.artifact });
  } catch {
    // A browser that cannot post a compiled module: the module was checked, and the Engine worker fetches and compiles it.
    scope.postMessage({ type: 'checked' });
  }
}
