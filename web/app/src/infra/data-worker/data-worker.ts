// The Data worker (plan §3.1): it owns the sources, the record tables, the run registry
// and the temporary storage of one working session, and it outlives Engine workers. It also
// keeps the saved copies of Example sets (OPFS examples/, line WF-2).
// Only this worker uses OPFS synchronous access handles. It holds its own instance of the
// serial reactor, separate from the Engine worker's, for the engine's describe/start/validate/strategyInputs
// (web/packages/losat/src/infra/reactor/control.ts), its name rule of compressed files and its reader of the letters of
// records (letters.ts there); each index scan (scanner.ts) and each inflation of a compressed source or a downloaded Example
// set (inflater.ts) runs on an instance of its own, dropped at its end, and the checks of inputs run in workers that take one
// after another (worker-checker.ts). This module is the worker's composition root.
import { ENGINE_ASSETS } from 'virtual:losat-engine';
import { createFakeDataParts } from 'virtual:losat-fake-data';
import {
  instantiateSerial,
  loadReactor,
  reactorControl,
  ReactorInflater,
  ReactorLetterReader,
  ReactorScanner,
  reopening,
  sha256Hex,
  WorkerInputChecker,
  type EngineControl,
  type ReactorAbi,
  type SourceChecker,
  type ToolControl,
} from 'losat';
import type { EngineDownloadProgress, FileInflater, RecordLetterReader, RecordScanner, WholeFileInflater } from 'losat/ports';
import { opfsCountsStore } from '../data/counts-store';
import { opfsExampleStore } from '../data/example-store';
import { inflateFile } from '../data/inflate';
import { opfsAccess } from '../data/opfs-block-store';
import { beginDataSession, type SessionLocks } from '../data/session';
import { workerComparing } from './comparing';
import { workerHashing } from './hashing';
import type { EngineDownloadPost } from './methods';
import type { RpcEndpoint } from './rpc';
import { serveDataWorker } from './serve';
import { sessionParts } from './session-parts';

const token = crypto.randomUUID();
const locks = 'locks' in navigator ? (navigator.locks as unknown as SessionLocks) : undefined;

let scanner: RecordScanner;
let inflater: FileInflater;
let whole: WholeFileInflater;
let checker: SourceChecker;
let letters: RecordLetterReader;
let control: EngineControl & ToolControl;
if (ENGINE_ASSETS === null) {
  // A build without the engine (build/reactors.ts): the development build's fakes. Without the
  // engine's decoders every source is read as it is, whatever its name, and a downloaded Example
  // set that is compressed cannot be read. createFakeDataParts is null exactly when ENGINE_ASSETS is not
  // (build/reactors.ts).
  const fake = createFakeDataParts!();
  scanner = fake.scanner;
  inflater = { open: async () => undefined };
  whole = { inflateFile: () => Promise.reject(new Error('this build has no engine')) };
  checker = fake.checker;
  letters = fake.letters;
  control = {
    describe: () => Promise.reject(new Error('this build has no engine')),
    describeTool: () => Promise.reject(new Error('this build has no engine')),
    start: () => Promise.reject(new Error('this build has no engine')),
    validate: () => Promise.reject(new Error('this build has no engine')),
    strategyInputs: () => Promise.reject(new Error('this build has no engine')),
  };
} else {
  const serial = ENGINE_ASSETS.serial;
  let compiled: Promise<WebAssembly.Module> | undefined;
  const module = () => {
    if (compiled === undefined) {
      const tell = (progress?: EngineDownloadProgress) => {
        const post: EngineDownloadPost = { type: 'engine-download', progress };
        self.postMessage(post);
      };
      const loading = loadReactor(serial, { onProgress: tell })
        .then((reactor) => reactor.module)
        .finally(tell);
      compiled = loading;
      loading.then(
        // A worker for the first check starts now: later the site may be gone, or hold another release. Not where this
        // worker holds no lock: a check's worker would hold none either, and none is kept so (worker-checker.ts). Those of the
        // readings that look whether files changed start for the same reason.
        () => void session.lock.then((lock) => {
          if (lock !== undefined) checks.prepare();
          workerComparing.prepare();
        }),
        // A module that failed to load is loaded again by the next use.
        () => {
          if (compiled === loading) compiled = undefined;
        },
      );
    }
    return compiled;
  };
  const instantiate = async (): Promise<ReactorAbi> => (await instantiateSerial(await module())).abi;
  // The shared instance serves the control calls, the name rule and the reader of letters. An inflation and a scan take
  // an instance of their own, from the same compiled module, and let it go at their end: what they grew in the linear
  // memory (a zstd window of up to 128 MiB; the records) cannot shrink, and goes with it. The checks of inputs run on
  // those of their workers, as the one call of the engine for a check can last a minute, in which its thread answers nothing.
  const reactor: () => Promise<ReactorAbi> = reopening(instantiate);
  scanner = new ReactorScanner(instantiate);
  const reactorInflater = new ReactorInflater(reactor, instantiate);
  inflater = reactorInflater;
  // A downloaded Example set takes the path of a source (inflate.ts), on an instance of its own.
  whole = { inflateFile: (file, maxBytes) => inflateFile(file, reactorInflater, maxBytes) };
  const checks = new WorkerInputChecker(module);
  checker = checks;
  letters = new ReactorLetterReader(reactor);
  // A call with the file of -conffile or of -import_search_strategy takes an instance of its own, as an inflation does.
  control = reactorControl(reactor, instantiate);
}

// The session's storage opens in the background (session.ts): a source is read once the session's lock is known, which
// the page watches to learn that this worker ended, and the calls that need the storage, the saved Example sets or the
// saved counts wait for them (serve.ts, DATA_WORKER_NEEDS in methods.ts). The stores of saved copies open once the
// session has reached the storage, before the check of its own directory (session-parts.ts, saved-store.ts).
const session = beginDataSession({ token, locks, opfs: opfsAccess });
const parts = sessionParts(
  session,
  { scanner, inflater, checker, letters, compare: workerComparing.compare, compareFirst: workerComparing.compareFirst, digest: sha256Hex, newToken: () => crypto.randomUUID(), estimate: estimateStorage },
  {
    examples: () => opfsExampleStore(heldLocks()),
    counts: (kept) => opfsCountsStore(heldLocks(), kept, workerHashing, estimateStorage),
  },
);

/** The session's Web Locks, which a session that reached the storage holds (savedStore opens a store only then). */
function heldLocks(): SessionLocks {
  if (locks === undefined) throw new Error('this browser has no Web Locks API');
  return locks;
}

serveDataWorker(self as unknown as RpcEndpoint, { ...parts, whole, control });

async function estimateStorage(): Promise<{ usage: number; quota: number } | undefined> {
  if (typeof navigator.storage?.estimate !== 'function') return undefined;
  const { usage, quota } = await navigator.storage.estimate();
  return usage === undefined || quota === undefined ? undefined : { usage, quota };
}
