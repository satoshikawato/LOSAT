// One search form for the tests of settings files and "Edit Search" (line WPUB, S15B): the draft with the data layer, the
// coordinator (so that its runs are the real snapshots) and SearchSettingsFiles, on the fake engine.
import { sha256Hex } from 'losat';
import type { InputRole, RegistryFile, StrategyFile } from 'losat/domain';
import type { EngineRunRequest, StartResult, ValidationResult } from 'losat/ports';
import { expect } from 'vitest';
import { Coordinator } from '../../../src/application/coordinator';
import { SearchDraft, type DraftSource } from '../../../src/application/draft';
import { isToolRun } from '../../../src/application/run-kept';
import { SearchSettingsFiles } from '../../../src/application/search-settings';
import type { RunSnapshot } from '../../../src/domain/run';
import { DataService } from '../../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../../src/infra/fake/fake-fasta';
import type { DatabaseMemory, DatabaseSlot, RememberedDatabase } from '../../../src/ports/db-memory';
import { NodeInflater } from './node-inflater';
import { runEnd } from './run-end';
import { servedBlockDigests } from './hashing';

export interface SettingsFormOptions {
  /** `file`: the file of the argv's -conffile or -import_search_strategy that the form gives the engine, if it does. */
  readonly validate?: (argv: readonly string[], file?: { readonly name: string; readonly file: Blob }) => ValidationResult | undefined;
  readonly start?: (argv: readonly string[]) => StartResult | undefined;
  readonly maxThreads?: number;
  /** The taxonomy ID whose WindowMasker counts are being downloaded. */
  readonly downloading?: () => number | undefined;
  /** Whether a part of a stopped download is saved; a promise while the download reads it back. */
  readonly savedPart?: () => boolean | Promise<boolean>;
}

export function settingsForm(options: SettingsFormOptions = {}) {
  let token = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    blockDigests: servedBlockDigests,
    newToken: () => `token-${++token}`,
  });
  const engine = new FakeEngine();
  const validated: Array<readonly string[]> = [];
  const validate = engine.validate.bind(engine);
  engine.validate = async (argv: readonly string[], registry?: RegistryFile, strategy?: StrategyFile) => {
    validated.push(argv);
    return options.validate?.(argv, registry ?? strategy) ?? validate(argv);
  };
  const start = engine.start.bind(engine);
  engine.start = async (argv) => options.start?.(argv ?? []) ?? start(argv);
  const engineRuns: EngineRunRequest[] = [];
  const run = engine.run.bind(engine);
  engine.run = (request, output, onPhase) => {
    engineRuns.push(request);
    return run(request, output, onPhase);
  };
  let id = 0;
  const coordinator = new Coordinator({
    engine,
    data,
    downloader: { save: () => undefined },
    now: () => 1_700_000_000_000,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
  });
  const remembered: Partial<Record<DatabaseSlot, RememberedDatabase>> = {};
  const databaseMemory: DatabaseMemory = {
    read: (slot) => remembered[slot],
    write: (slot, value) => {
      if (value === undefined) delete remembered[slot];
      else remembered[slot] = value;
    },
  };
  const draft = new SearchDraft({
    engine,
    data,
    enqueueAll: (requests) => coordinator.enqueueAll(requests),
    runInput: (revisionIds) => coordinator.runInput(revisionIds),
    digest: sha256Hex,
    fetcher: new FakeAccessionFetcher(),
    databaseMemory,
    now: () => 0,
    debounceMs: 0,
  });
  const saved: Array<{ readonly name: string; readonly bytes: Uint8Array; readonly mime: string }> = [];
  const files = new SearchSettingsFiles({
    draft,
    runs: () => coordinator.state.get().runs.flatMap((run) => (isToolRun(run) ? [] : [run])),
    downloader: { save: (name, bytes, mime) => void saved.push({ name, bytes, mime }) },
    maxThreads: () => options.maxThreads ?? 8,
    counts: { downloading: () => options.downloading?.(), savedPart: async () => (await options.savedPart?.()) ?? false },
  });

  /** "Save settings": the file that the browser saves. */
  const save = (): File => {
    files.save();
    expect(files.state.get().message).toBeUndefined();
    const { name, bytes, mime } = saved.at(-1)!;
    return new File([bytes as Uint8Array<ArrayBuffer>], name, { type: mime });
  };
  /** "Run LOSAT": the snapshots of the runs that it starts, once they have ended. */
  const search = async (): Promise<readonly RunSnapshot[]> => {
    const submitted = await draft.submit();
    if (!submitted.ok) throw new Error(submitted.message);
    const runs: RunSnapshot[] = [];
    for (const runId of submitted.runIds!) {
      const run = await runEnd(coordinator, runId);
      if (isToolRun(run)) throw new Error('expected a search');
      runs.push(run.snapshot);
    }
    return runs;
  };
  const sources = (role: InputRole): readonly DraftSource[] => draft.state.get()[role].sources;
  return { draft, data, engine, coordinator, files, saved, save, search, sources, validated, engineRuns, remembered };
}

export type SettingsForm = ReturnType<typeof settingsForm>;

/** A file with a path, as a folder picker gives it. */
export function folderFile(path: string, content: BlobPart = 'data', lastModified = 1_764_100_000_000): File {
  const file = new File([content], path.slice(path.lastIndexOf('/') + 1), { lastModified });
  Object.defineProperty(file, 'webkitRelativePath', { value: path, configurable: true });
  return file;
}

export const fasta = (name: string, text: string): File => new File([text], name, { type: 'text/plain' });
