// The module loader (line NP WW4k, 2026-11-29): the Gateway's default loader fetches, checks and compiles an engine module in
// a worker of its own, off the page's main thread, and gets the compiled module, the asset (a browser that cannot post a
// compiled module) or the loader's error with its meaning (an UnavailableError stays one). With a fake loader worker; the
// real one runs in the browsers (web/app/tests/e2e).
import { describe, expect, it, vi } from 'vitest';
import { isUnavailable, type EngineDownloadProgress } from '../src/ports/engine.ts';
import { loadInWorker } from '../src/infra/engine-worker/module-loader.ts';
import type { LoaderAnswer, LoaderCommand } from '../src/infra/engine-worker/protocol.ts';
import type { ReactorAsset } from '../src/infra/reactor/assets.ts';
import { DOWNLOAD_STALL_MS } from '../src/infra/reactor/download.ts';

const ASSET: ReactorAsset = { url: '/engine/losat-web-serial-0123.wasm.gzip', sha256: 'a'.repeat(64), size: 8, artifactSha256: 'b'.repeat(64) };
const NOT_STARTED = 'LOSAT could not start the part that runs searches';

class FakeLoader {
  readonly posted: LoaderCommand[] = [];
  terminated = false;
  onmessage: ((event: MessageEvent<LoaderAnswer>) => void) | null = null;
  onerror: ((event: ErrorEvent) => void) | null = null;
  onmessageerror: (() => void) | null = null;

  postMessage(command: LoaderCommand): void {
    this.posted.push(command);
  }

  terminate(): void {
    this.terminated = true;
  }

  answer(answer: LoaderAnswer): void {
    this.onmessage?.({ data: answer } as MessageEvent<LoaderAnswer>);
  }
}

function start(onProgress?: (progress: EngineDownloadProgress) => void): { loader: FakeLoader; loading: Promise<unknown> } {
  const loader = new FakeLoader();
  const loading = loadInWorker(ASSET, NOT_STARTED, onProgress, () => loader as unknown as Worker);
  return { loader, loading };
}

/** Lets every promise that can settle now settle. */
const settled = () => new Promise((resolve) => setTimeout(resolve, 0));

describe('the module loader', () => {
  it('asks its worker for the asset and gives the compiled module, then ends the worker', async () => {
    const { loader, loading } = start();
    expect(loader.posted).toEqual([{ asset: ASSET }]);
    expect(loader.terminated).toBe(false);
    const module = {} as WebAssembly.Module;
    const artifact = { memory: { minimum: 1 } } as never;
    loader.answer({ type: 'loaded', module, artifact });
    const source = (await loading) as { module: unknown; artifact: unknown };
    expect(source.module).toBe(module);
    expect(source.artifact).toBe(artifact);
    expect(loader.terminated).toBe(true);
    expect(loader.onmessage).toBeNull();
  });

  it('tells how much of the file came, and waits for the answer', async () => {
    const told: EngineDownloadProgress[] = [];
    const { loader, loading } = start((progress) => told.push(progress));
    loader.answer({ type: 'started' });
    loader.answer({ type: 'progress', progress: { bytes: 3, total: 8 } });
    loader.answer({ type: 'progress', progress: { bytes: 5, total: 8 } });
    expect(told).toEqual([{ bytes: 3, total: 8 }, { bytes: 5, total: 8 }]);
    expect(loader.terminated).toBe(false);
    loader.answer({ type: 'checked' });
    await expect(loading).resolves.toEqual({ asset: ASSET });
  });

  it('gives the asset when the worker checked the module but cannot post it (the Engine worker compiles it)', async () => {
    const { loader, loading } = start();
    loader.answer({ type: 'checked' });
    await expect(loading).resolves.toEqual({ asset: ASSET });
    expect(loader.terminated).toBe(true);
  });

  it.each([
    ['WebKit', (loader: FakeLoader) => loader.onmessageerror?.()],
    ['Chromium', (loader: FakeLoader) => loader.answer(null as unknown as LoaderAnswer)],
  ])('gives the asset when the page cannot read the posted module, as %s says it (the loader checked it; the Engine worker compiles it)', async (_browser, lose) => {
    const { loader, loading } = start();
    lose(loader);
    await expect(loading).resolves.toEqual({ asset: ASSET });
    expect(loader.terminated).toBe(true);
    expect(loader.onmessageerror).toBeNull();
  });

  it('fails with an UnavailableError where the worker failed with one, with its message', async () => {
    const { loader, loading } = start();
    const message = `LOSAT could not download its engine file ${ASSET.url} (network error)`;
    loader.answer({ type: 'failed', name: 'UnavailableError', message });
    const error = await loading.then(
      () => undefined,
      (thrown: unknown) => thrown,
    );
    expect(isUnavailable(error)).toBe(true);
    expect((error as Error).message).toBe(message);
    expect(loader.terminated).toBe(true);
  });

  it('fails with a plain error where the worker failed with another one', async () => {
    const { loader, loading } = start();
    loader.answer({ type: 'failed', name: 'CompileError', message: 'WebAssembly.compileStreaming(): expected magic word' });
    const error = await loading.then(
      () => undefined,
      (thrown: unknown) => thrown,
    );
    expect(error).toBeInstanceOf(Error);
    expect(isUnavailable(error)).toBe(false);
    expect((error as Error).message).toBe('WebAssembly.compileStreaming(): expected magic word');
  });

  it('fails with what could not start when the worker cannot be loaded, and ends it', async () => {
    const { loader, loading } = start();
    let prevented = false;
    loader.onerror?.({ message: '', preventDefault: () => (prevented = true) } as unknown as ErrorEvent);
    const error = await loading.then(
      () => undefined,
      (thrown: unknown) => thrown,
    );
    expect(isUnavailable(error)).toBe(true);
    expect((error as Error).message).toBe(NOT_STARTED);
    expect(prevented).toBe(true);
    expect(loader.terminated).toBe(true);
  });

  it('starts a loader only once the script of the one before it runs, and at once when none is starting', async () => {
    const first = start();
    const second = new FakeLoader();
    const third = new FakeLoader();
    const created: string[] = [];
    const next = (name: string, loader: FakeLoader) =>
      loadInWorker(ASSET, NOT_STARTED, undefined, () => {
        created.push(name);
        return loader as unknown as Worker;
      });
    const loading = [next('second', second), next('third', third)];
    await settled();
    expect(created).toEqual([]);
    // The first one still loads its module.
    first.loader.answer({ type: 'started' });
    await settled();
    expect(created).toEqual(['second']);
    expect(first.loader.terminated).toBe(false);
    expect(second.posted).toEqual([{ asset: ASSET }]);
    // A script that cannot be loaded holds no other loader back.
    second.onerror?.({ preventDefault: () => undefined } as unknown as ErrorEvent);
    await expect(loading[0]).rejects.toThrow(NOT_STARTED);
    await settled();
    expect(created).toEqual(['second', 'third']);
    third.answer({ type: 'started' });
    third.answer({ type: 'checked' });
    await expect(loading[1]).resolves.toEqual({ asset: ASSET });
    first.loader.answer({ type: 'checked' });
    await expect(first.loading).resolves.toEqual({ asset: ASSET });
    const last = start();
    expect(last.loader.posted).toEqual([{ asset: ASSET }]);
    last.loader.answer({ type: 'checked' });
    await last.loading;
  });

  it('ends a loader whose script does not run in time, as one that cannot be loaded, and starts the next', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      const first = start();
      const failure = first.loading.catch((error: unknown) => error);
      const second = start();
      await vi.advanceTimersByTimeAsync(DOWNLOAD_STALL_MS - 1);
      expect(first.loader.terminated).toBe(false);
      await vi.advanceTimersByTimeAsync(1);
      expect(first.loader.terminated).toBe(true);
      expect(isUnavailable(await failure)).toBe(true);
      expect(await failure).toMatchObject({ message: NOT_STARTED });
      expect(second.loader.posted).toEqual([{ asset: ASSET }]);
      // A loader whose script runs has no limit here: its download has one of its own.
      second.loader.answer({ type: 'started' });
      await vi.advanceTimersByTimeAsync(10 * DOWNLOAD_STALL_MS);
      expect(second.loader.terminated).toBe(false);
      second.loader.answer({ type: 'checked' });
      await expect(second.loading).resolves.toEqual({ asset: ASSET });
    } finally {
      vi.useRealTimers();
    }
  });

  it('holds no loader back when the worker of the one before it cannot be created', async () => {
    const refused = loadInWorker(ASSET, NOT_STARTED, undefined, () => {
      throw new DOMException('refused', 'SecurityError');
    });
    const { loader, loading } = start();
    await expect(refused).rejects.toThrow('refused');
    await settled();
    loader.answer({ type: 'checked' });
    await expect(loading).resolves.toEqual({ asset: ASSET });
  });

  it('fails with the reason when its worker cannot be created', async () => {
    const refused = new DOMException('refused', 'SecurityError');
    await expect(
      loadInWorker(ASSET, NOT_STARTED, undefined, () => {
        throw refused;
      }),
    ).rejects.toBe(refused);
  });
});
