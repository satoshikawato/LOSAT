// The module loader's worker (module-loader-worker.ts, line NP WW4k): it answers with the compiled module, with `checked`
// where the browser cannot post a compiled module, and with the error's name and message where the load failed, so that
// the page can tell an UnavailableError (module-loader.ts). With a stubbed worker scope and loadReactor.
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { UnavailableError } from '../src/ports/engine.ts';
import type { LoaderAnswer, LoaderCommand } from '../src/infra/engine-worker/protocol.ts';
import type { ReactorAsset } from '../src/infra/reactor/assets.ts';
import type { LoadOptions } from '../src/infra/reactor/download.ts';

const loadReactor = vi.hoisted(() => vi.fn());
vi.mock('../src/infra/reactor/instance.ts', () => ({ loadReactor }));

const ASSET: ReactorAsset = { url: '/engine/losat-web-serial-0123.wasm.gzip', sha256: 'a'.repeat(64), size: 8, artifactSha256: 'b'.repeat(64) };

const scope = {
  posted: [] as LoaderAnswer[],
  refuse: 0,
  onmessage: null as ((event: MessageEvent<LoaderCommand | null>) => void) | null,
  onmessageerror: null as (() => void) | null,
  postMessage(message: LoaderAnswer): void {
    if (this.refuse > 0) {
      this.refuse -= 1;
      throw new DOMException('WebAssembly.Module could not be cloned.', 'DataCloneError');
    }
    this.posted.push(message);
  },
};

async function ask(): Promise<LoaderAnswer> {
  scope.onmessage?.({ data: { asset: ASSET } } as MessageEvent<LoaderCommand>);
  await vi.waitFor(() => expect(scope.posted).toHaveLength(1));
  return scope.posted[0] as LoaderAnswer;
}

describe("the module loader's worker", () => {
  beforeAll(async () => {
    vi.stubGlobal('self', scope);
    await import('../src/infra/engine-worker/module-loader-worker.ts');
    // Before any command: the page then starts the next loader (module-loader.ts).
    expect(scope.posted).toEqual([{ type: 'started' }]);
  });
  afterAll(() => vi.unstubAllGlobals());
  beforeEach(() => {
    scope.posted.length = 0;
    scope.refuse = 0;
    loadReactor.mockReset();
  });

  it('loads the asset it is asked for and posts the compiled module', async () => {
    const module = {} as WebAssembly.Module;
    const artifact = { memory: { minimum: 1 } };
    loadReactor.mockResolvedValue({ module, artifact });
    const answer = await ask();
    expect(loadReactor).toHaveBeenCalledWith(ASSET, { onProgress: expect.any(Function) as unknown });
    expect(answer).toEqual({ type: 'loaded', module, artifact });
  });

  it('posts how much of the file came, before its answer', async () => {
    loadReactor.mockImplementation(async (_: ReactorAsset, { onProgress }: LoadOptions) => {
      onProgress!({ bytes: 3, total: 8 });
      return { module: {}, artifact: {} };
    });
    scope.onmessage?.({ data: { asset: ASSET } } as MessageEvent<LoaderCommand>);
    await vi.waitFor(() => expect(scope.posted).toHaveLength(2));
    expect(scope.posted[0]).toEqual({ type: 'progress', progress: { bytes: 3, total: 8 } });
    expect(scope.posted[1]).toMatchObject({ type: 'loaded' });
  });

  it('answers `checked` when the browser cannot post the compiled module', async () => {
    loadReactor.mockResolvedValue({ module: {} as WebAssembly.Module, artifact: {} });
    scope.refuse = 1;
    expect(await ask()).toEqual({ type: 'checked' });
  });

  it('answers `checked` to a command that it cannot read, as either event', () => {
    scope.onmessageerror?.();
    scope.onmessage?.({ data: null } as MessageEvent<null>);
    expect(scope.posted).toEqual([{ type: 'checked' }, { type: 'checked' }]);
    expect(loadReactor).not.toHaveBeenCalled();
  });

  it("posts a failed load's name and message, so that an UnavailableError stays one on the page", async () => {
    loadReactor.mockRejectedValue(new UnavailableError(`LOSAT could not download its engine file ${ASSET.url} (network error)`));
    expect(await ask()).toEqual({
      type: 'failed',
      name: 'UnavailableError',
      message: `LOSAT could not download its engine file ${ASSET.url} (network error)`,
    });
  });

  it('posts a thrown value that is not an Error as a plain error with its text', async () => {
    loadReactor.mockRejectedValue('no module');
    expect(await ask()).toEqual({ type: 'failed', name: 'Error', message: 'no module' });
  });
});
