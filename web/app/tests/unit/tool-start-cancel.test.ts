// Cancel at "Starting…" in the Tools forms (ToolDraftCore.cancelSubmit, ui/ToolRunBar.vue): each wait between a press of
// "Run LOSAT" and the run in the queue ends with it, also one for a file on a share that does not answer, and so does the check of
// a file that the form lets go. tests/e2e/dead-share-tools.spec.ts shows it on the page.
import { gzipSync } from 'node:zlib';
import { sha256Hex } from 'losat';
import type { DirectoryFile } from 'losat/domain';
import type { ToolValidateOptions } from 'losat/ports';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { BlastFormatterDraft } from '../../src/application/blast-formatter-draft';
import { Coordinator, type CoordinatorDeps, type ToolRequest } from '../../src/application/coordinator';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { MaskingDraft } from '../../src/application/masking-draft';
import { SessionFiles } from '../../src/application/session-files';
import { ToolDraft } from '../../src/application/tool-draft';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { DiskFile } from './support/disk-file';
import { NodeInflater } from './support/node-inflater';
import { runEnd } from './support/run-end';
import { settle, until } from './support/wait';

const FASTA = '>s\nACGTACGTACGT\n';
const CANCELLED = { ok: false, message: 'The start of the run was cancelled.' };

afterEach(() => vi.restoreAllMocks());

/** A reading that is no file's (the saved counts, an output of a run): as DiskFile's `dead`, `reads` and `answer`. */
class Reading {
  dead = false;
  reads = 0;
  private readonly waiting: Array<() => void> = [];
  answer(): void {
    this.dead = false;
    for (const read of this.waiting.splice(0)) read();
  }
  async file(name: string): Promise<File> {
    this.reads += 1;
    if (this.dead) await new Promise<void>((resolve) => this.waiting.push(resolve));
    return new File(['x'], name);
  }
}

/**
 * The four forms on one page: an engine whose check reads the start of `-in` (not that of Make counts, as LOSAT's) and of the
 * files of the run, one queue, the session's files.
 */
function page(locks?: CoordinatorDeps['countsLocks']) {
  let token = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `t-${++token}`,
  });
  const dropped: string[] = [];
  const sessionFiles = new SessionFiles((each) => void dropped.push(each));
  const checks: Array<{ readonly argv: readonly string[]; readonly signal: AbortSignal | undefined }> = [];
  const fake = new FakeEngine();
  const engine = Object.assign(Object.create(fake) as FakeEngine, {
    validateTool: async (argv: readonly string[], { directory = [], signal }: ToolValidateOptions = {}) => {
      checks.push({ argv, signal });
      const unread = argv.includes('-mk_counts') ? argv[argv.indexOf('-in') + 1] : undefined;
      for (const { name, file } of directory as readonly DirectoryFile[]) if (name !== unread) await file.slice(0, 1).arrayBuffer();
      return fake.validateTool(argv);
    },
  });
  let id = 0;
  const coordinator = new Coordinator({
    engine,
    data,
    downloader: { save: () => undefined },
    now: () => 10_000,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
    sessionFiles,
    ...(locks === undefined ? {} : { countsLocks: locks }),
  });
  const saved = new Reading();
  const made = new Reading();
  const deps = {
    engine,
    sessionFiles,
    enqueueToolAll: (requests: readonly ToolRequest[], signal: AbortSignal) => coordinator.enqueueToolAll(requests, undefined, signal),
    isBusy: () => coordinator.isBusy(),
    debounceMs: 0,
  };
  return {
    engine,
    coordinator,
    checks,
    dropped,
    saved,
    made,
    windowmasker: new ToolDraft({
      ...deps,
      data: {
        inflateToSessionFile: (file, signal) => data.inflateToSessionFile(file, signal),
        dropSessionFile: (each) => data.dropSessionFile(each),
        getToolOutputFile: (_runId, _key, name) => made.file(name),
      },
      readSavedCounts: () => saved.file('9606.counts'),
    }),
    masking: new MaskingDraft({ ...deps, data }),
    makeblastdb: new MakeblastdbDraft(deps),
    formatter: new BlastFormatterDraft({
      ...deps,
      getSessionArchiveFile: (_runId, name) => made.file(name),
      getSessionArchiveReads: () => ({ files: [] }),
    }),
  };
}
type Page = ReturnType<typeof page>;
type Draft = Page['windowmasker'] | Page['masking'] | Page['makeblastdb'] | Page['formatter'];

/** Opens FASTA files in the Input block and waits until they are read. */
async function open(draft: Page['windowmasker'] | Page['masking'], ...files: File[]): Promise<void> {
  draft.addFastaFiles(files);
  await until(() => draft.state.get().fastaFiles.every((entry) => entry.status === 'ready'));
}
const removeFasta = (draft: Page['windowmasker'] | Page['masking'], name: string) =>
  draft.removeFastaFile(draft.state.get().fastaFiles.find((entry) => entry.name === name)!.key);
const conffile = (disk: DiskFile, draft: Page['makeblastdb'] | Page['formatter']) => draft.addRunFiles([disk]);
const removeConffile = (draft: Page['makeblastdb'] | Page['formatter']) => draft.removeRunFile(draft.state.get().runFiles[0]!.key);

interface Case {
  readonly wait: string;
  readonly draft: (page: Page) => Draft;
  /** Fills the form; the file or reading named stops answering after it. */
  readonly fill: (page: Page, disk: DiskFile) => void | Promise<void>;
  readonly source?: (page: Page) => Reading;
  /** Whether the check reads it, so that it is read (again) with any change of the form. */
  readonly check?: true;
  /** Takes the file out of the form, which can run without it. */
  readonly letGo: (page: Page) => void | Promise<void>;
}

const CASES: readonly Case[] = [
  {
    wait: "WindowMasker: the check of Mask, which reads the input's start",
    draft: ({ windowmasker }) => windowmasker,
    fill: ({ windowmasker }, disk) => {
      windowmasker.setStage('mask');
      windowmasker.setUstatFile(new File(['x'], 'c.counts'));
      return open(windowmasker, disk, new File([FASTA], 'b.fa')).then(() => windowmasker.setFastaMode('separate'));
    },
    check: true,
    letGo: ({ windowmasker }) => removeFasta(windowmasker, 'share'),
  },
  {
    wait: "Masking: the check, which reads the input's start",
    draft: ({ masking }) => masking,
    fill: ({ masking }, disk) => open(masking, disk, new File([FASTA], 'b.fa')).then(() => masking.setFastaMode('separate')),
    check: true,
    letGo: ({ masking }) => removeFasta(masking, 'share'),
  },
  {
    wait: 'makeblastdb: the check, which reads a -conffile file',
    draft: ({ makeblastdb }) => makeblastdb,
    fill: ({ makeblastdb }, disk) => {
      makeblastdb.setField('-dbtype', 'nucl');
      makeblastdb.setField('-out', 'db');
      makeblastdb.setFastaPaste(FASTA);
      conffile(disk, makeblastdb);
    },
    check: true,
    letGo: ({ makeblastdb }) => removeConffile(makeblastdb),
  },
  {
    wait: 'Format Archive: the check, which reads a -conffile file',
    draft: ({ formatter }) => formatter,
    fill: ({ formatter }, disk) => {
      formatter.setArchivePaste('Blast4-archive ::= {}');
      conffile(disk, formatter);
    },
    check: true,
    letGo: ({ formatter }) => removeConffile(formatter),
  },
  {
    wait: 'WindowMasker: the last byte of each file of several combined',
    draft: ({ windowmasker }) => windowmasker,
    fill: ({ windowmasker }, disk) => open(windowmasker, disk, new File([FASTA], 'b.fa')),
    letGo: ({ windowmasker }) => removeFasta(windowmasker, 'share'),
  },
  {
    wait: 'Masking: the last byte of each file of several combined',
    draft: ({ masking }) => masking,
    fill: ({ masking }, disk) => open(masking, disk, new File([FASTA], 'b.fa')),
    letGo: ({ masking }) => removeFasta(masking, 'share'),
  },
  {
    wait: 'WindowMasker: saved counts',
    draft: ({ windowmasker }) => windowmasker,
    fill: ({ windowmasker }) => {
      windowmasker.setStage('mask');
      windowmasker.setFastaPaste(FASTA);
      windowmasker.setUstatSaved(9606, 1);
    },
    source: ({ saved }) => saved,
    letGo: ({ windowmasker }) => windowmasker.setUstatFile(new File(['x'], 'c.counts')),
  },
  {
    wait: 'WindowMasker: counts of a run of this session, to convert',
    draft: ({ windowmasker }) => windowmasker,
    fill: ({ windowmasker }) => {
      windowmasker.setStage('convert');
      windowmasker.setConvertSession('r', 1, 'k', 'c.counts', 1);
    },
    source: ({ made }) => made,
    letGo: ({ windowmasker }) => windowmasker.setConvertFile(new File(['x'], 'c.counts')),
  },
  {
    wait: 'Format Archive: the archive of a search of this session',
    draft: ({ formatter }) => formatter,
    fill: ({ formatter }) => formatter.useSessionArchive({ runId: 'r', runNumber: 1, name: 'a.asn' } as Parameters<Page['formatter']['useSessionArchive']>[0]),
    source: ({ made }) => made,
    letGo: ({ formatter }) => formatter.setArchivePaste('Blast4-archive ::= {}'),
  },
];

/** The form without what a press and the check change. */
const shown = (draft: Draft): object => ({ ...draft.state.get(), submitting: undefined, validation: undefined });

/** Fills the form, lets the file stop answering, presses "Run LOSAT" and waits until the press reads it. */
async function pressOnDead(each: Case) {
  const all = page();
  const draft = each.draft(all);
  draft.ensureLoaded();
  await until(() => draft.state.get().description !== undefined);
  const disk = new DiskFile(FASTA, 'share');
  await each.fill(all, disk);
  await until(() => draft.state.get().validation.state === 'ok');
  const source = each.source?.(all) ?? disk;
  source.dead = true;
  const { reads } = source;
  // The check reads the file again after a change of the form.
  if (each.check === true) draft.setExtra(' ');
  const form = shown(draft);
  const press = draft.submit();
  await until(() => source.reads > reads);
  await settle();
  expect(draft.state.get().submitting).toBe(true);
  return { ...all, all, draft, source, form, press };
}

describe('each wait of a press', () => {
  it.each(CASES)('ends with Cancel, the next press works, and a late answer changes nothing ($wait)', async (each) => {
    const { all, draft, source, form, press, coordinator } = await pressOnDead(each);
    draft.cancelSubmit();
    expect(await press).toEqual(CANCELLED);
    expect(shown(draft)).toEqual(form);
    expect(draft.state.get()).toMatchObject({ submitting: false });
    expect(draft.state.get().message).toBeUndefined();
    // The file still does not answer, and the form has let it go.
    await each.letGo(all);
    const next = await draft.submit();
    expect(next.ok).toBe(true);
    expect((await runEnd(coordinator, next.runIds![0]!)).status).toBe('completed');
    const after = draft.state.get();
    source.answer();
    await settle();
    expect(draft.state.get()).toBe(after);
    expect(coordinator.state.get().runs).toHaveLength(1);
  });

  it.each(CASES)('ends with Cancel, and the same form runs once the file answers ($wait)', async (each) => {
    const { draft, source, press, coordinator } = await pressOnDead(each);
    draft.cancelSubmit();
    expect(await press).toEqual(CANCELLED);
    const after = draft.state.get();
    source.answer();
    await settle();
    expect(draft.state.get()).toBe(after);
    expect(coordinator.state.get().runs).toEqual([]);
    const next = await draft.submit();
    expect(next.ok).toBe(true);
    expect(draft.state.get().validation, 'the press asked the check that the Cancel ended').toEqual({ state: 'ok' });
    expect((await runEnd(coordinator, next.runIds![0]!)).status).toBe('completed');
  });

  it.each([1, 2])('ends with Cancel where the queue checks the run, %i times in a row, and no run comes when the file answers', async (times) => {
    const { makeblastdb: draft, checks, coordinator } = page();
    const disk = new DiskFile(FASTA, 'share');
    draft.setField('-dbtype', 'nucl');
    draft.setField('-out', 'db');
    draft.setFastaPaste(FASTA);
    conffile(disk, draft);
    await until(() => draft.state.get().validation.state === 'ok');
    disk.dead = true;
    for (let time = 0; time < times; time++) {
      const asked = checks.length;
      const press = draft.submit();
      await until(() => checks.length > asked);
      await settle();
      draft.cancelSubmit();
      expect(checks.at(-1)!.signal!.aborted, 'the engine is free again').toBe(true);
      expect(await press).toEqual(CANCELLED);
      expect(draft.state.get().validation, 'the form was checked').toEqual({ state: 'ok' });
    }
    disk.answer();
    await settle();
    expect(coordinator.state.get().runs).toEqual([]);
    expect((await draft.submit()).ok).toBe(true);
  });

  it('ends with Cancel where the engine file of the words does not come, and a late one neither says anything nor holds a file', async () => {
    const { windowmasker: draft, engine, dropped, coordinator } = page();
    vi.spyOn(coordinator, 'isBusy').mockReturnValue(true);
    await open(draft, new File([gzipSync(FASTA)], 'z.fa.gz'));
    let come!: () => void;
    const { start } = engine;
    vi.spyOn(engine, 'start').mockImplementation(async (argv) => {
      await new Promise<void>((resolve) => (come = resolve));
      return start.call(engine, argv);
    });
    draft.setExtra('-dust T');
    draft.addFastaFiles([new DiskFile(FASTA, 'later')]);
    const press = draft.submit();
    await settle();
    draft.cancelSubmit();
    expect(await press).toEqual(CANCELLED);
    come();
    await settle();
    expect(draft.state.get().message).toBeUndefined();
    removeFasta(draft, 'z.fa');
    expect(dropped).toHaveLength(1);
  });
});

it('Cancel lets the session files of the press go, once, and a late answer holds them no more', async () => {
  const { windowmasker, dropped } = page();
  const disk = new DiskFile(FASTA, 'share');
  await open(windowmasker, disk, new File([gzipSync(FASTA)], 'z.fa.gz'), new File([FASTA], 'c.fa'));
  await until(() => windowmasker.state.get().validation.state === 'ok');
  const { sessionToken } = windowmasker.state.get().fastaFiles.find((entry) => entry.name === 'z.fa')!;
  expect(sessionToken).toBeDefined();
  disk.dead = true;
  const { reads } = disk;
  const press = windowmasker.submit();
  await until(() => disk.reads > reads);
  // The press holds what the form lets go meanwhile.
  removeFasta(windowmasker, 'z.fa');
  await settle();
  expect(dropped).toEqual([]);
  windowmasker.cancelSubmit();
  expect(await press).toEqual(CANCELLED);
  expect(dropped).toEqual([sessionToken]);
  const later = vi.spyOn(File.prototype, 'slice');
  disk.answer();
  await settle();
  expect(dropped).toEqual([sessionToken]);
  expect(later, 'a cancelled press reads no further file').not.toHaveBeenCalled();
});

it('Cancel lets the session files go also when the file that answers late was the last to be read', async () => {
  const { windowmasker, dropped } = page();
  const disk = new DiskFile(FASTA, 'share');
  await open(windowmasker, disk, new File([gzipSync(FASTA)], 'z.fa.gz'));
  await until(() => windowmasker.state.get().validation.state === 'ok');
  disk.dead = true;
  const { reads } = disk;
  const press = windowmasker.submit();
  await until(() => disk.reads > reads);
  windowmasker.cancelSubmit();
  await press;
  disk.answer();
  await settle();
  removeFasta(windowmasker, 'z.fa');
  expect(dropped).toHaveLength(1);
});

describe('the check of the form', () => {
  /** A form of WindowMasker's Mask with one FASTA file whose check does not end. */
  async function checking() {
    const all = page();
    const disk = new DiskFile(FASTA, 'share');
    all.windowmasker.setStage('mask');
    all.windowmasker.setUstatFile(new File(['x'], 'c.counts'));
    await open(all.windowmasker, disk);
    await until(() => all.windowmasker.state.get().validation.state === 'ok');
    disk.dead = true;
    const before = all.checks.length;
    all.windowmasker.setOutName('a');
    await until(() => all.checks.length > before);
    return { ...all, draft: all.windowmasker, signal: all.checks.at(-1)!.signal! };
  }

  it('ends when the form lets go of a file that it reads, with no press, and goes on when anything else changes', async () => {
    const { draft, signal, checks } = await checking();
    const asked = checks.length;
    draft.setOutName('b');
    draft.addFastaFiles([new File([FASTA], 'b.fa')]);
    await until(() => draft.state.get().fastaFiles.every((entry) => entry.status === 'ready'));
    await settle();
    expect(signal.aborted).toBe(false);
    expect(checks).toHaveLength(asked);
    removeFasta(draft, 'share');
    expect(signal.aborted).toBe(true);
    await until(() => draft.state.get().validation.state === 'ok');
    expect(checks.length).toBeGreaterThan(asked);
  });

  it.each(CASES.filter((each) => each.check === true))('ends when the file is removed, with no press, and says nothing of it ($wait)', async (each) => {
    const all = page();
    const draft = each.draft(all);
    const disk = new DiskFile(FASTA, 'share');
    await each.fill(all, disk);
    await until(() => draft.state.get().validation.state === 'ok');
    disk.dead = true;
    const { reads } = disk;
    draft.setExtra(' ');
    await until(() => disk.reads > reads);
    const { signal } = all.checks.at(-1)!;
    const states: string[] = [];
    draft.state.subscribe(() => states.push(draft.state.get().validation.state));
    await each.letGo(all);
    expect(signal!.aborted).toBe(true);
    await until(() => draft.state.get().validation.state === 'ok');
    expect(states).not.toContain('invalid');
  });

  it('of Make counts, which reads no input, goes on when an input is removed', async () => {
    const { windowmasker: draft, checks, engine } = page();
    let answer!: () => void;
    const { validateTool } = engine;
    vi.spyOn(engine, 'validateTool').mockImplementation(async (argv, options) => {
      const verdict = await validateTool.call(engine, argv, options);
      await new Promise<void>((resolve) => (answer = resolve));
      return verdict;
    });
    await open(draft, new File([FASTA], 'a.fa'), new File([FASTA], 'b.fa'));
    await until(() => checks.length > 0);
    await settle();
    removeFasta(draft, 'b.fa');
    expect(checks[0]!.signal!.aborted).toBe(false);
    answer();
    await until(() => checks.length > 1);
    await settle();
    answer();
    await until(() => draft.state.get().validation.state === 'ok');
  });

  it('that waits for another one does not follow a Cancel: nobody asks the engine to read the file again', async () => {
    const { draft, checks } = await checking();
    draft.setOutName('b');
    await settle();
    const press = draft.submit();
    await settle();
    const asked = checks.length;
    draft.cancelSubmit();
    await press;
    await settle();
    expect(checks).toHaveLength(asked);
  });

  it('ends when the form no longer reads the FASTA input', async () => {
    const { draft, signal } = await checking();
    draft.setStage('convert');
    expect(signal.aborted).toBe(true);
    await until(() => draft.state.get().validation.state === 'ok');
  });

  it('ends with a Cancel, so that the engine is free for the other forms, and is asked again by the next press only', async () => {
    const { draft, signal, checks } = await checking();
    const press = draft.submit();
    await settle();
    draft.cancelSubmit();
    expect(signal.aborted).toBe(true);
    expect(await press).toEqual(CANCELLED);
    expect(draft.state.get().validation).toEqual({ state: 'idle' });
    const asked = checks.length;
    await settle();
    expect(checks).toHaveLength(asked);
    const next = draft.submit();
    await until(() => checks.length > asked);
    draft.cancelSubmit();
    expect(await next).toEqual(CANCELLED);
  });

  it('stays as it is when a Cancel ends a later wait', async () => {
    const { draft, press, checks } = await pressOnDead(CASES[4]!);
    const asked = checks.length;
    const { validation } = draft.state.get();
    draft.cancelSubmit();
    await press;
    expect(draft.state.get().validation).toBe(validation);
    void draft.submit();
    await settle();
    expect(checks).toHaveLength(asked);
    draft.cancelSubmit();
  });
});

it('Cancel outside a start does nothing', async () => {
  const { windowmasker } = page();
  const { state } = windowmasker;
  const before = state.get();
  windowmasker.cancelSubmit();
  expect(state.get()).toBe(before);
});

describe('the queue', () => {
  const request: ToolRequest = { tool: 'dustmasker', stage: 'mask', argv: ['dustmasker', '-in', 'share'], directory: [{ name: 'share', file: new DiskFile(FASTA, 'share'), origin: { kind: 'picked' } }] };
  const dead = () => {
    const disk = new DiskFile(FASTA, 'share');
    disk.dead = true;
    return { disk, request: { ...request, directory: [{ ...request.directory[0]!, file: disk }] } };
  };

  it("ends its own check of a tool's run with the signal, and the next one takes its turn", async () => {
    const { coordinator, checks } = page();
    const { disk, request: waiting } = dead();
    const stop = new AbortController();
    const first = coordinator.enqueueToolAll([waiting], undefined, stop.signal);
    const second = coordinator.enqueueToolAll([request]);
    await until(() => disk.reads > 0);
    expect(checks[0]!.signal).toBe(stop.signal);
    stop.abort();
    await expect(first).rejects.toBe(stop.signal.reason);
    expect((await second).ok).toBe(true);
    disk.answer();
    await settle();
    expect(coordinator.state.get().runs).toHaveLength(1);
  });

  it('queues no run that was cancelled while it waited for its turn', async () => {
    const { coordinator, checks } = page();
    const { disk, request: waiting } = dead();
    const first = coordinator.enqueueToolAll([waiting]);
    const stop = new AbortController();
    const second = coordinator.enqueueToolAll([request], undefined, stop.signal).catch((error: unknown) => error);
    await until(() => disk.reads > 0);
    stop.abort();
    disk.answer();
    expect((await first).ok).toBe(true);
    expect(await second).toBe(stop.signal.reason);
    expect(checks.filter(({ signal }) => signal === stop.signal), 'the cancelled one asks no check').toEqual([]);
    expect(coordinator.state.get().runs).toHaveLength(1);
  });

  it('lets go of the saved counts that a cancelled run took', async () => {
    const release = vi.fn();
    let take!: () => void;
    const holdShared = vi.fn(() => new Promise<() => void>((resolve) => (take = () => resolve(release))));
    const { coordinator } = page({ holdShared } as unknown as CoordinatorDeps['countsLocks']);
    const stop = new AbortController();
    const counts: ToolRequest = { ...request, directory: [{ name: 'c', file: new File(['x'], 'c'), origin: { kind: 'saved', taxid: 9606 } }] };
    const enqueued = coordinator.enqueueToolAll([counts], undefined, stop.signal);
    await until(() => holdShared.mock.calls.length > 0);
    stop.abort();
    await expect(enqueued).rejects.toBe(stop.signal.reason);
    take();
    await until(() => release.mock.calls.length > 0);
    expect(release).toHaveBeenCalledTimes(1);
    expect(coordinator.state.get().runs).toEqual([]);
  });
});
