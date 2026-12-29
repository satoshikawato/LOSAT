// How often a page asks a server that does not give the engine file (line WPUB, WPUB-DLSTALL): one press of Run LOSAT
// waits for one failed download, and then says so; a failure by itself downloads nothing again. A download asks three
// times before it fails and can take 90 s, and a press of a tool tab waited for up to four of them one after the other.
import { describe, expect, it } from 'vitest';
import { reactorControl, ReactorInputChecker, ReactorScanner, reopening, sha256Hex, UnavailableError, WasmEngine, type EngineControl, type ToolControl } from 'losat';
import type { EnqueueAllResult } from '../../src/application/coordinator';
import { withRemedy } from '../../src/application/availability';
import { SearchDraft } from '../../src/application/draft';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeLetterReader } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { settle } from './support/wait';
import { servedBlockDigests } from './support/hashing';

const FAILURE = 'LOSAT could not download its engine file /engine/losat-web-serial-0123.wasm.gzip (network error)';
const REFUSED = { ok: false, message: withRemedy(FAILURE) };

/** Lets the forms' work go on until all of it waits for a download (their pauses are 0 ms here). */
async function quiet(): Promise<void> {
  for (let i = 0; i < 20; i++) await settle();
}

/** Downloads of the engine file, each failing when the test says so; what waits for one shares it (data-worker.ts, gateway.ts). */
function deadServer() {
  const server = { downloads: 0, fail: (): void => undefined };
  let running: Promise<never> | undefined;
  const download = (): Promise<never> =>
    (running ??= new Promise<never>((_, reject) => {
      server.downloads++;
      server.fail = () => {
        running = undefined;
        reject(new UnavailableError(FAILURE));
      };
    }));
  /** Ends the downloads until none is asked for any more; how many there were so far. */
  const failAll = async (): Promise<number> => {
    for (await quiet(); running !== undefined; await quiet()) server.fail();
    return server.downloads;
  };
  return { server, download, failAll };
}

function dataControl(open: () => Promise<never>): EngineControl & ToolControl {
  return reactorControl(reopening(open), open);
}

function makeblastdb(control: EngineControl & ToolControl, loadModule: () => Promise<never>) {
  const engine = new WasmEngine({ assets: undefined as never, control, loadModule });
  return new MakeblastdbDraft({
    engine,
    // As the coordinator, which checks the argv of a run once more before the queue takes it.
    enqueueToolAll: async ([request]): Promise<EnqueueAllResult> => {
      await engine.validateTool(request!.argv);
      return { ok: true, runIds: ['run'] };
    },
    debounceMs: 0,
  });
}

function search(open: () => Promise<never>) {
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new ReactorScanner(open),
    inflater: new NodeInflater(),
    checker: new ReactorInputChecker(open),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    blockDigests: servedBlockDigests,
    newToken: () => crypto.randomUUID(),
  });
  return new SearchDraft({
    engine: { ...dataControl(open), prepare: () => undefined },
    data,
    runInput: (revisionIds) => data.buildRunInput(revisionIds),
    digest: sha256Hex,
    enqueueAll: async (): Promise<EnqueueAllResult> => ({ ok: true, runIds: ['run'] }),
    fetcher: new FakeAccessionFetcher(),
    now: () => 0,
    debounceMs: 0,
  });
}

describe('the downloads that a server without the engine file is asked for', () => {
  const forms = {
    'a tool tab, whose options and words the Data worker reads': (download: () => Promise<never>) => {
      const draft = makeblastdb(dataControl(download), download);
      draft.ensureLoaded();
      return draft;
    },
    'a tool tab, whose check the Engine worker runs': (download: () => Promise<never>) => {
      const fake = new FakeEngine();
      const control = { describe: fake.describe.bind(fake), describeTool: fake.describeTool.bind(fake), start: fake.start.bind(fake), validate: fake.validate.bind(fake) };
      const draft = makeblastdb(control, download);
      draft.ensureLoaded();
      return draft;
    },
    'the Search tab': search,
  };
  for (const [name, make] of Object.entries(forms)) {
    /** The form opened and, once it waits for the download, filled and edited one change after the other. */
    const edited = async () => {
      const { server, download, failAll } = deadServer();
      const draft = make(download);
      await quiet();
      const changes =
        draft instanceof SearchDraft
          ? [
              () => draft.setPaste('query', '>q\nAC'),
              () => draft.setPaste('query', '>q\nACGT\n'),
              () => draft.setPaste('subject', '>s\nACGT\n'),
              () => draft.setProgram('blastp'),
              () => draft.setProgram('blastx'),
              () => draft.setExtra('-searchsp 70'),
              () => draft.setExtra('-searchsp 80'),
            ]
          : [
              () => draft.setFastaPaste('>a\nACGT\n'),
              () => draft.setField('-dbtype', 'nucl'),
              () => draft.setField('-out', 'db'),
              () => draft.setExtra('-blastdb_version 4'),
              () => draft.setExtra('-blastdb_version 5'),
            ];
      for (const change of changes) {
        change();
        await quiet();
      }
      expect(server.downloads).toBe(1);
      return { draft, failAll };
    };

    it(`${name}: none after it for a form filled and edited while it runs, and one for a press during it`, async () => {
      const { failAll } = await edited();
      expect(await failAll()).toBe(1);
      const other = await edited();
      const pressed = other.draft.submit();
      expect(await other.failAll()).toBe(1);
      expect(await pressed).toEqual(REFUSED);
      const again = other.draft.submit();
      expect(await other.failAll()).toBe(2);
      expect(await again).toEqual(REFUSED);
    });

    it(`${name}: none after it for a form with nothing typed`, async () => {
      const { server, download, failAll } = deadServer();
      make(download);
      await quiet();
      const first = server.downloads;
      expect(await failAll()).toBe(first);
    });

    const filled = async () => {
      const { server, download, failAll } = deadServer();
      const draft = make(download);
      if (draft instanceof SearchDraft) {
        draft.setPaste('query', '>q\nACGT\n');
        draft.setPaste('subject', '>s\nACGT\n');
      } else {
        draft.setFastaPaste('>a\nACGT\n');
        draft.setField('-dbtype', 'nucl');
        draft.setField('-out', 'db');
      }
      await quiet();
      return { server, draft, failAll };
    };

    it(`${name}: one, also when Run is pressed while it runs, none by itself, and one for each later press`, async () => {
      const { server, draft, failAll } = await filled();
      const counts = [server.downloads];
      const pressed = draft.submit();
      counts.push(await failAll());
      expect(await pressed).toEqual(REFUSED);
      const again = draft.submit();
      counts.push(await failAll());
      expect(await again).toEqual(REFUSED);
      expect(counts).toEqual([1, 1, 2]);
    });

    it(`${name}: none after it that nobody asked for`, async () => {
      const { failAll } = await filled();
      expect(await failAll()).toBe(1);
    });
  }

  it('the Search tab: none for a press that only says to fetch the accession', async () => {
    const { server, download, failAll } = deadServer();
    const draft = search(download);
    draft.setPaste('query', 'NR_074540.1');
    draft.setPaste('subject', '>s\nACGT\n');
    await failAll();
    const before = server.downloads;
    expect(await draft.submit()).toEqual({ ok: false, message: 'Fetch the query accession first.' });
    expect(server.downloads).toBe(before);
  });
});
