// The Data worker (plan §3.1): it owns the sources, the record tables, the run registry
// and the temporary storage of one working session, and it outlives Engine workers. It also
// keeps the saved copies of Example sets (OPFS examples/, line WF-2).
// Only this worker uses OPFS synchronous access handles. It holds its own instance of the
// serial reactor, separate from the Engine worker's, for the index scan, the input check and the
// engine's describe/start/validate (web/packages/losat/src/infra/reactor/control.ts); the inflation of compressed sources
// and of downloaded Example sets (the package's src/infra/reactor/inflater.ts) runs on an instance of its own
// for each file, dropped at its end. This module is the worker's composition root.
import { ENGINE_ASSETS } from 'virtual:losat-engine';
import {
  instantiateSerial,
  loadReactor,
  reactorControl,
  ReactorInflater,
  ReactorInputChecker,
  ReactorScanner,
  reopening,
  sha256Hex,
  type EngineControl,
  type ReactorAbi,
  type ToolControl,
} from 'losat';
import type { FileInflater, InputChecker, RecordScanner, WholeFileInflater } from 'losat/ports';
import type { CountsStore } from '../../ports/counts';
import type { ExampleStore } from '../../ports/example';
import { DataService } from '../data/data-service';
import { opfsCountsStore } from '../data/counts-store';
import { opfsExampleStore } from '../data/example-store';
import { inflateFile } from '../data/inflate';
import { opfsAccess } from '../data/opfs-block-store';
import { savedStore } from '../data/saved-store';
import { beginDataSession, type SessionLocks } from '../data/session';
import { FakeInputChecker, FakeScanner } from '../fake/fake-fasta';
import { COUNTS_STORE_LOOKUPS, COUNTS_STORE_METHODS, EXAMPLE_STORE_LOOKUPS, EXAMPLE_STORE_METHODS } from './methods';
import type { RpcEndpoint } from './rpc';
import { serveDataWorker } from './serve';

const token = crypto.randomUUID();
const locks = 'locks' in navigator ? (navigator.locks as unknown as SessionLocks) : undefined;

let scanner: RecordScanner;
let inflater: FileInflater;
let whole: WholeFileInflater;
let checker: InputChecker;
let control: EngineControl & ToolControl;
if (ENGINE_ASSETS === null) {
  // A build without the engine (build/reactors.ts): the development build's fakes. Without the
  // engine's decoders every source is read as it is, whatever its name, and a downloaded Example
  // set that is compressed cannot be read.
  scanner = new FakeScanner();
  inflater = { open: async () => undefined };
  whole = { inflateFile: () => Promise.reject(new Error('this build has no engine')) };
  checker = new FakeInputChecker();
  control = {
    describe: () => Promise.reject(new Error('this build has no engine')),
    describeTool: () => Promise.reject(new Error('this build has no engine')),
    start: () => Promise.reject(new Error('this build has no engine')),
    validate: () => Promise.reject(new Error('this build has no engine')),
  };
} else {
  const serial = ENGINE_ASSETS.serial;
  let compiled: Promise<WebAssembly.Module> | undefined;
  const module = () => {
    if (compiled === undefined) {
      const loading = loadReactor(serial).then((reactor) => reactor.module);
      compiled = loading;
      // A module that failed to load is loaded again by the next use.
      loading.catch(() => {
        if (compiled === loading) compiled = undefined;
      });
    }
    return compiled;
  };
  const instantiate = async (): Promise<ReactorAbi> => (await instantiateSerial(await module())).abi;
  // The shared instance serves the scanner, the checker and the control calls. An inflation takes
  // an instance of its own, from the same compiled module, and lets it go at its end: what it grew
  // in the linear memory (a zstd window of up to 128 MiB) cannot shrink, and goes with it.
  const reactor: () => Promise<ReactorAbi> = reopening(instantiate);
  scanner = new ReactorScanner(reactor);
  const reactorInflater = new ReactorInflater(reactor, instantiate);
  inflater = reactorInflater;
  // A downloaded Example set takes the path of a source (inflate.ts), on an instance of its own.
  whole = { inflateFile: (file, maxBytes) => inflateFile(file, reactorInflater, maxBytes) };
  checker = new ReactorInputChecker(reactor);
  // A validation with the registry file of -conffile takes an instance of its own, as an inflation does.
  control = reactorControl(reactor, instantiate);
}

// The session's storage opens in the background (session.ts): a source is read once the session's lock is known, which
// the page watches to learn that this worker ended, and the calls that need the storage, the saved Example sets or the
// saved counts wait for them (serve.ts, DATA_WORKER_NEEDS in methods.ts). The stores of saved copies open once the
// session has reached the storage, before the check of its own directory (saved-store.ts).
const { lock, reached, session: started } = beginDataSession({ token, locks, opfs: opfsAccess });
const data = new DataService({
  session: started,
  scanner,
  inflater,
  checker,
  digest: sha256Hex,
  newToken: () => crypto.randomUUID(),
  estimate: estimateStorage,
});

/** The session's Web Locks, which a session that reached the storage holds (savedStore opens a store only then). */
function heldLocks(): SessionLocks {
  if (locks === undefined) throw new Error('this browser has no Web Locks API');
  return locks;
}
const session = { reached, session: started };

/**
 * Saved Example sets last only where the session's data does (OPFS, under Web Locks); elsewhere
 * nothing is kept and each tab downloads again.
 */
const noExamples: ExampleStore = {
  readExample: async () => undefined,
  saveExample: async () => undefined,
  deleteExample: async () => undefined,
};
const examples: Promise<ExampleStore> = savedStore(
  session,
  (): Promise<ExampleStore> => opfsExampleStore(heldLocks()),
  noExamples,
  EXAMPLE_STORE_METHODS,
  EXAMPLE_STORE_LOOKUPS,
);

/** Saved WindowMasker counts last where the saved Example sets do; elsewhere each tab keeps its own download. */
const noCounts: CountsStore = {
  readCounts: async () => undefined,
  listCounts: async () => [],
  beginCounts: async () => undefined,
  appendCounts: async () => undefined,
  finishCounts: () => Promise.reject(new Error('this browser keeps no counts')),
  closeCounts: async () => undefined,
  deleteCounts: async () => undefined,
};
const counts: Promise<CountsStore> = savedStore(
  session,
  (): Promise<CountsStore> => opfsCountsStore(heldLocks(), estimateStorage),
  noCounts,
  COUNTS_STORE_METHODS,
  COUNTS_STORE_LOOKUPS,
);

serveDataWorker(self as unknown as RpcEndpoint, {
  data,
  lock,
  examples,
  counts,
  whole,
  control,
});

async function estimateStorage(): Promise<{ usage: number; quota: number } | undefined> {
  if (typeof navigator.storage?.estimate !== 'function') return undefined;
  const { usage, quota } = await navigator.storage.estimate();
  return usage === undefined || quota === undefined ? undefined : { usage, quota };
}
