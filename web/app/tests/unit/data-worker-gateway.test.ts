// The page's side of the Data worker (data-worker/gateway.ts): the worker's messages beside its answers.
import { afterEach, expect, it, vi } from 'vitest';
import type { EngineDownloadPost } from '../../src/infra/data-worker/methods';
import { startDataWorker } from '../../src/infra/data-worker/gateway';

afterEach(() => vi.unstubAllGlobals());

it('hands on how much came of the engine file, and that the load has ended, apart from the answers', async () => {
  let worker!: EventTarget & { readonly posted: { readonly id: number; readonly method: string }[] };
  vi.stubGlobal('Worker', class extends EventTarget {
    readonly posted: { readonly id: number; readonly method: string }[] = [];
    constructor() {
      super();
      // eslint-disable-next-line @typescript-eslint/no-this-alias -- the test posts as the worker
      worker = this;
    }
    postMessage(message: { readonly id: number; readonly method: string }) {
      this.posted.push(message);
    }
  });
  const send = (data: unknown) => worker.dispatchEvent(new MessageEvent('message', { data }));
  const told = vi.fn();
  const data = startDataWorker(undefined, told);
  const answer = data.storageInfo();
  send({ type: 'engine-download', progress: { bytes: 3, total: 8 } } satisfies EngineDownloadPost);
  send({ type: 'engine-download', progress: undefined } satisfies EngineDownloadPost);
  expect(told.mock.calls).toEqual([[{ bytes: 3, total: 8 }], [undefined]]);
  const call = worker.posted.find(({ method }) => method === 'storageInfo')!;
  send({ id: call.id, ok: true, value: { usage: 1 } });
  await expect(answer).resolves.toEqual({ usage: 1 });
  expect(told).toHaveBeenCalledTimes(2);

  // A message that cannot be read may be the end of a download: its words go.
  send({ type: 'engine-download', progress: { bytes: 3, total: 8 } } satisfies EngineDownloadPost);
  send(null);
  worker.dispatchEvent(new MessageEvent('messageerror'));
  expect(told.mock.calls.slice(2)).toEqual([[{ bytes: 3, total: 8 }], [undefined], [undefined]]);
});
