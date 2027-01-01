// The services of the page that the tests of its application layer share: the data layer, the run coordinator and the search
// form. Each is built from fakes that are enough for a test that reads none of them; a test gives what it checks itself (its
// engine, a store, the clock, a downloader that records, …). The types are the constructors' own, so a service that gets a
// new required dependency is completed here and not in every test.
import { sha256Hex } from 'losat';
import { Coordinator, type CoordinatorDeps } from '../../../src/application/coordinator';
import { SearchDraft, type DraftDeps } from '../../../src/application/draft';
import { DataService, type DataServiceDeps } from '../../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../../src/infra/fake/fake-fasta';
import { FakeAccessionFetcher } from '../../../src/infra/fake/fake-fetcher';
import type { BlockStore } from '../../../src/infra/data/block-store';
import { NodeInflater } from './node-inflater';

/** `<prefix>-1`, `<prefix>-2`, …: tokens or run ids. */
export function numbered(prefix: string): () => string {
  let n = 0;
  return () => `${prefix}-${++n}`;
}

/** The data layer over `store` (a new one in memory), with the fake readers of FASTA; its tokens are `token-1`, `token-2`, …. */
export function testData({ store = new MemoryBlockStore(), ...overrides }: Partial<DataServiceDeps> & { readonly store?: BlockStore } = {}): DataService {
  return new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: numbered('token'),
    ...overrides,
  });
}

/** The run coordinator of `engine` and `data`: its runs are `run-1`, `run-2`, …, its clock stands at 0 and it saves no file. */
export function testCoordinator(deps: Pick<CoordinatorDeps, 'engine' | 'data'> & Partial<CoordinatorDeps>): Coordinator {
  return new Coordinator({
    downloader: { save: () => undefined },
    now: () => 0,
    newRunId: numbered('run'),
    digest: sha256Hex,
    ...deps,
  });
}

/**
 * The search form on `engine` and `data`, which finds no accession and waits for no quiet. Its runs go to `coordinator`, as the
 * page's do; without one, each search is taken and none runs.
 */
export function testDraft({
  coordinator,
  ...deps
}: Pick<DraftDeps, 'engine' | 'data'> & Partial<DraftDeps> & { readonly coordinator?: Pick<Coordinator, 'enqueueAll' | 'runInput'> }): SearchDraft {
  return new SearchDraft({
    enqueueAll:
      coordinator === undefined
        ? async (requests) => ({ ok: true, runIds: requests.map((_, i) => `r${i}`) })
        : (requests, signal) => coordinator.enqueueAll(requests, signal),
    runInput: (revisionIds) => (coordinator === undefined ? deps.data.buildRunInput(revisionIds) : coordinator.runInput(revisionIds)),
    digest: sha256Hex,
    fetcher: new FakeAccessionFetcher(),
    now: () => 0,
    debounceMs: 0,
    ...deps,
  });
}
