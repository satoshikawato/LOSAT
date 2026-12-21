// The part of the self-test that loads when the user starts it (composition.ts), in a module of its own because
// application/ takes no implementation: the package's receiver of a run's outputs, its digest and its choice of threads,
// for application/self-test-run.ts, which brings the records and the table of the expected outputs.
import { ENGINE_ASSETS } from 'virtual:losat-engine';
import { AUTO_MANY_THREADS_FROM_BYTES, chooseThreads, RunOutputReceiver, sha256Hex } from 'losat';
import type { SelfTestRun } from './application/self-test';
import { FAKE_ENGINE, selfTestRun, type SelfTestParts } from './application/self-test-run';

export function makeSelfTestRun(engine: SelfTestParts['engine'], data: SelfTestParts['data']): SelfTestRun {
  return selfTestRun({
    engine,
    data,
    // The threads that Auto gives a large search here (the examples are so small that Auto itself takes one), and one.
    threads: [...new Set([chooseThreads('auto', AUTO_MANY_THREADS_FROM_BYTES, navigator.hardwareConcurrency), 1])],
    receive: (onChunk, onDiscard) => new RunOutputReceiver(onChunk, onDiscard),
    digest: sha256Hex,
    newRunId: () => crypto.randomUUID(),
    now: () => performance.now(),
    ...(ENGINE_ASSETS === null ? { unavailable: FAKE_ENGINE } : {}),
  });
}
