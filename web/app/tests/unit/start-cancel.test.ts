// Cancel at "Starting…" (SearchDraft.cancelSubmit, ui/StartCancel.vue): a file on a share that does not answer keeps neither the
// start of its search nor any later one waiting. tests/e2e/dead-share.spec.ts shows it on the page.
import type { StartResult } from 'losat/ports';
import { nextTick, shallowReactive } from 'vue';
import { afterEach, expect, it, vi } from 'vitest';
import { InputTooLargeError } from '../../src/ports/data';
import { told } from '../../src/ui/announcer';
import StartCancel from '../../src/ui/StartCancel.vue';
import { runSetup } from './support/component-setup';
import { DiskFile } from './support/disk-file';
import { runEnd } from './support/run-end';
import { folderFile, settingsForm, type SettingsForm } from './support/settings-form';
import { settle, until } from './support/wait';

afterEach(() => {
  vi.useRealTimers();
  vi.unstubAllGlobals();
  vi.restoreAllMocks();
});

const Q = '>q\nMKVLAAGIVGLLLAAACSSQ\n';
const S = '>s\nMKVLAAGIVGLLLAAACSSQ\n';

const named = (conffile: string | null, prints: 'version' | null = null): StartResult => ({ ok: true, start: { conffile, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints, database: false } });

async function form(): Promise<SettingsForm> {
  const form = settingsForm({
    // The engine reads the -conffile file at each validation, and says at the start its name, and that a run prints the version
    // (the fake one does neither).
    start: (argv) => {
      const prints = argv.includes('-version') ? 'version' : null;
      return argv.includes('-conffile') ? named('share.ini', prints) : prints === null ? undefined : named(null, prints);
    },
    validate: async (_argv, file) => {
      await file?.file.arrayBuffer();
      return { ok: true, dataLoaders: true, parseDeflines: false };
    },
  });
  form.draft.setProgram('psiblast');
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  await form.draft.idle();
  return form;
}

const subject = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setPaste('subject', '');
    draft.addFiles('subject', [disk]);
  },
  letGo: ({ draft, sources }: SettingsForm) => {
    draft.removeSource('subject', sources('subject')[0]!.key);
    draft.setPaste('subject', S);
  },
});
const pssm = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setQuerySource('pssm');
    draft.setQueryFile(disk);
  },
  letGo: ({ draft }: SettingsForm) => draft.setQuerySource('fasta'),
});
const strategy = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setExtra('-import_search_strategy s.ss');
    draft.setStrategy(disk);
  },
  letGo: ({ draft }: SettingsForm) => {
    draft.setExtra('');
    draft.setStrategy(undefined);
  },
});
const conffile = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setExtra('-conffile share.ini');
    draft.setConffile(disk);
  },
  letGo: ({ draft }: SettingsForm) => draft.setExtra(''),
});
const list = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    void draft.setSubjectDatabaseFiles(['pin', 'phr', 'psq'].map((each) => folderFile(`db/nr.${each}`)));
    draft.setDatabaseFilterFile('-seqidlist', disk);
  },
  letGo: ({ draft }: SettingsForm) => {
    draft.setDatabaseFilterFile('-seqidlist', undefined);
    draft.setSubjectSource('fasta');
  },
});
const strategyOfVersion = (disk: DiskFile) => ({
  ...strategy(disk),
  choose: ({ draft }: SettingsForm) => {
    draft.setExtra('-version -import_search_strategy s.ss');
    draft.setStrategy(disk);
  },
  letGo: ({ draft }: SettingsForm) => draft.setExtra(''),
});
const conffileOfVersion = (disk: DiskFile) => ({
  ...conffile(disk),
  choose: ({ draft }: SettingsForm) => {
    draft.setExtra('-version -conffile share.ini');
    draft.setConffile(disk);
  },
});

it.each([
  ['a FASTA file, dead at its first search', subject, false],
  ['a FASTA file, dead when it is chosen', subject, true],
  ['a PSSM, dead at the search', pssm, false],
  ['a list, dead at the search', list, false],
  ['a search strategy file, dead when it is chosen', strategy, true],
  ['a search strategy file beside the word -version, dead when it is chosen', strategyOfVersion, true],
  ['a -conffile file, dead at the search', conffile, false],
  ['a -conffile file, dead when it is chosen', conffile, true],
  ['a -conffile file beside the word -version, dead at the press', conffileOfVersion, false],
] as const)('Cancel ends the start of a search with %s, makes no run, and the next search starts', async (_name, input, atChoice) => {
  const it = await form();
  const { draft, coordinator } = it;
  const disk = new DiskFile(S, 'share');
  const { choose, letGo } = input(disk);
  disk.dead = atChoice;
  choose(it);
  if (!atChoice) await draft.idle();
  disk.dead = true;
  const started = draft.submit();
  await settle();
  expect(draft.state.get().submitting).toBe(true);
  draft.cancelSubmit();
  expect(await started).toMatchObject({ ok: false });
  expect(draft.state.get()).toMatchObject({ submitting: false });
  expect(draft.state.get().message).toBeUndefined();
  expect(coordinator.state.get().runs).toEqual([]);
  letGo(it);
  const next = await draft.submit();
  expect(next).toMatchObject({ ok: true });
  expect(await runEnd(coordinator, next.runIds![0]!)).toMatchObject({ status: 'completed', snapshot: { number: 1 } });
});

/** What `work` gives; the test fails where it does not end. */
async function ended<T>(work: Promise<T>): Promise<T> {
  let done = false;
  const end = () => (done = true);
  work.then(end, end);
  await until(() => done);
  return work;
}
const dead = (name: string, path?: string): DiskFile => {
  const disk = new DiskFile(S, name);
  disk.dead = true;
  if (path !== undefined) Object.defineProperty(disk, 'webkitRelativePath', { value: path });
  return disk;
};
const strategyFile = ({ draft }: SettingsForm) => {
  draft.setExtra('-import_search_strategy s.ss');
  draft.setStrategy(dead('s.ss'));
};
const databaseFolder = ({ draft }: SettingsForm) => void draft.setSubjectDatabaseFiles([dead('db.pal', 'db/db.pal')]);
/** A form of BLASTN, whose option for a repeats database has a folder on a disk that does not answer. */
const repeatsFolder = ({ draft }: SettingsForm) => {
  draft.setProgram('blastn');
  draft.setPaste('query', '>q\nACGTACGTACGTACGT\n');
  draft.setPaste('subject', '>s\nACGTACGTACGTACGT\n');
  void draft.setFilteringDbFiles([dead('db.nal', 'db/db.nal')]);
};
const largeFile = async ({ draft, data }: SettingsForm) => {
  draft.setPaste('subject', '');
  vi.spyOn(data, 'addSource').mockRejectedValueOnce(new InputTooLargeError());
  const reads = vi.spyOn(data, 'previewFile').mockImplementation(() => new Promise(() => undefined));
  draft.addFiles('subject', [dead('large.fa')]);
  await until(() => reads.mock.calls.length > 0);
};
const deadCheck = async ({ draft, data }: SettingsForm) => {
  draft.setPaste('subject', '');
  const checks = vi.spyOn(data, 'checkInput').mockImplementationOnce(() => new Promise(() => undefined));
  draft.addFiles('subject', [new File([S], 'share.fa')]);
  await until(() => checks.mock.calls.length > 0);
};
/** A file whose source, or whose records, the Data worker does not give: one that waits there for the place of another file. */
const waitingCall = (call: 'addSource' | 'indexSource') => async ({ draft, data }: SettingsForm) => {
  draft.setPaste('subject', '');
  const calls = vi.spyOn(data, call as 'addSource').mockImplementationOnce(() => new Promise(() => undefined));
  draft.addFiles('subject', [new File([S], 'share.fa')]);
  await until(() => calls.mock.calls.length > 0);
};
const pasted = ({ draft, sources }: SettingsForm) => {
  draft.removeSource('subject', sources('subject')[0]!.key);
  draft.setPaste('subject', S);
};

const NOT_TAKEN: ReadonlyArray<readonly [string, (it: SettingsForm) => unknown, (it: SettingsForm) => void]> = [
  ['a search strategy file whose words are deleted', strategyFile, ({ draft }) => draft.setExtra('')],
  ['a search strategy file of another program', strategyFile, ({ draft }) => draft.setProgram('blastp')],
  ['a database folder under FASTA sequences', databaseFolder, ({ draft }) => draft.setSubjectSource('fasta')],
  ['a database folder before an Example', databaseFolder, ({ draft }) => draft.useExample('e' as never, Q, new File([S], 'e.fa'))],
  ['a repeats database of another program', repeatsFolder, ({ draft }) => (draft.setProgram('blastp'), draft.setPaste('query', Q), draft.setPaste('subject', S))],
  ['a query FASTA under a PSSM', ({ draft }) => (draft.setPaste('query', ''), draft.addFiles('query', [dead('q.fa')])), ({ draft }) => (draft.setQuerySource('pssm'), draft.setQueryFile(new File(['pssm'], 'q.pssm')))],
  ['a query FASTA beside the word -version', ({ draft }) => (draft.setPaste('query', ''), draft.addFiles('query', [dead('q.fa')])), ({ draft }) => draft.setExtra('-version')],
  // The form lets go of these, which ends their reading.
  ['a database folder that is cleared', databaseFolder, ({ draft }) => (draft.clearSubjectDatabase(), draft.setSubjectSource('fasta'), draft.setSubjectSource('database'), draft.setSubjectSource('fasta'))],
  ['a repeats database, and "Restore default search parameters"', repeatsFolder, ({ draft }) => draft.resetFields(['-filtering_db'])],
  ['a FASTA file too large to search that is removed', largeFile, pasted],
  ['a FASTA file whose check does not end and that is removed', deadCheck, pasted],
  ['a FASTA file that is not added yet and that is removed', waitingCall('addSource'), pasted],
  ['a FASTA file whose records are not read yet and that is removed', waitingCall('indexSource'), pasted],
  ['a search strategy file in whose place another one is chosen', strategyFile, ({ draft }) => draft.setStrategy(new File(['x'], 's.ss'))],
];

it.each(NOT_TAKEN)('a file that does not answer and that the search does not take holds no search: %s', async (_name, choose, leave) => {
  const it = await form();
  await choose(it);
  await settle();
  leave(it);
  expect(await ended(it.draft.submit())).toMatchObject({ ok: true });
});

it.each(NOT_TAKEN.slice(0, 7))('a start that waits goes on once the search takes the file no more: %s', async (_name, choose, leave) => {
  const it = await form();
  choose(it);
  await settle();
  const started = it.draft.submit();
  await settle();
  expect(it.draft.state.get().submitting).toBe(true);
  leave(it);
  expect(await ended(started)).toMatchObject({ ok: true });
});

it.each([
  ['a database folder', databaseFolder, ({ draft }: SettingsForm) => draft.clearSubjectDatabase(), ({ draft }: SettingsForm) => draft.state.get().database.scanning],
  ['a repeats database', repeatsFolder, ({ draft }: SettingsForm) => draft.clearFilteringDb(), ({ draft }: SettingsForm) => draft.state.get().filteringDb.scanning],
] as const)('a start that waits for %s ends once that is cleared, and asks for one', async (_name, choose, clear, scanning) => {
  const it = await form();
  choose(it);
  await settle();
  expect(scanning(it)).toBe('folder');
  const started = it.draft.submit();
  await settle();
  clear(it);
  expect(await ended(started)).toMatchObject({ ok: false, message: expect.stringMatching(/^Choose /) as string });
});

it('the check of the options answers once the words name a dead search strategy file no more', async () => {
  const it = await form();
  strategyFile(it);
  await until(() => it.draft.state.get().validation.state === 'checking');
  it.draft.setExtra('');
  await until(() => it.draft.state.get().validation.state === 'ok');
});

it('a repeats database whose folder answers after "Restore default search parameters" does not come back', async () => {
  const it = await form();
  it.draft.setProgram('blastn');
  const file = new DiskFile('TITLE r\nDBLIST r1\n', 'db.nal');
  Object.defineProperty(file, 'webkitRelativePath', { value: 'db/db.nal' });
  let answer!: () => void;
  const read = file.arrayBuffer.bind(file);
  file.arrayBuffer = () => new Promise((resolve) => (answer = () => resolve(read())));
  void it.draft.setFilteringDbFiles([file]);
  await settle();
  it.draft.resetFields(['-filtering_db']);
  answer();
  await settle();
  expect(it.draft.state.get().filteringDb).toEqual({});
  expect(it.draft.state.get().values.blastn['-filtering_db']).toBeUndefined();
});

it('a FASTA file too large to search that is removed ends the reading of its first lines', async () => {
  const it = await form();
  await largeFile(it);
  const signal = vi.mocked(it.data.previewFile).mock.calls[0]![2]!;
  expect(signal.aborted).toBe(false);
  pasted(it);
  expect(signal.aborted).toBe(true);
});

it('the source of a FASTA file that comes after the file was removed is dropped', async () => {
  const it = await form();
  const { draft, data, sources } = it;
  draft.setPaste('subject', '');
  const source = await data.addSource(new File([S], 'share.fa'));
  let answer!: () => void;
  const adds = vi.spyOn(data, 'addSource').mockImplementationOnce(() => new Promise((resolve) => (answer = () => resolve(source))));
  draft.addFiles('subject', [new File([S], 'share.fa')]);
  await until(() => adds.mock.calls.length > 0);
  draft.removeSource('subject', sources('subject')[0]!.key);
  await settle();
  const drops = vi.spyOn(data, 'dropSource');
  answer();
  await settle();
  expect(drops).toHaveBeenCalledWith(source.sourceId);
});

it('settings that are put into the form wait for a database folder that they name, not for a FASTA file', async () => {
  const it = await form();
  const { draft } = it;
  draft.addFiles('subject', [dead('s.fa')]);
  databaseFolder(it);
  void draft.applySettings({ program: 'blastp', options: ['-db', 'db/db'], threads: 1 }, { maxThreads: 8, downloading: () => undefined });
  await settle();
  expect(draft.state.get().program).toBe('psiblast');
  draft.clearSubjectDatabase();
  await until(() => draft.state.get().program === 'blastp');
});

it('a -conffile file that can be read no more, on a disk that then does not answer, holds no check of the options once it is let go', async () => {
  const disk = new DiskFile('[BLAST]\n', 'share.ini');
  const { draft } = settingsForm({
    start: (argv) => (argv.includes('-conffile') ? named('share.ini') : undefined),
    validate: (argv) => {
      if (!argv.includes('-conffile')) return { ok: true, dataLoaders: true, parseDeflines: false };
      disk.dead = true;
      throw Object.assign(new Error('The object can not be found here.'), { name: 'FileReadError' });
    },
  });
  draft.setProgram('psiblast');
  draft.setExtra('-import_search_strategy s.ss -conffile share.ini');
  draft.setStrategy(new File(['x'], 's.ss'));
  draft.setConffile(disk);
  await until(() => disk.reads > 0);
  expect(draft.state.get().validation.state).toBe('checking');
  draft.setExtra('');
  await until(() => draft.state.get().validation.state === 'ok');
});

it('a start that was cancelled keeps no source of the form once its file has answered', async () => {
  const it = await form();
  const { draft, data, sources } = it;
  const disk = new DiskFile(S, 'share.fa');
  disk.dead = true;
  draft.setPaste('subject', '');
  draft.addFiles('subject', [disk]);
  const started = draft.submit();
  await settle();
  draft.cancelSubmit();
  await started;
  disk.answer();
  await draft.idle();
  await settle();
  const { key, sourceId } = sources('subject')[0]!;
  const drops = vi.spyOn(data, 'dropSource');
  draft.removeSource('subject', key);
  await settle();
  expect(drops).toHaveBeenCalledWith(sourceId);
});

it('a start that was cancelled does not remember the database again that was cleared since, once its PSSM has answered', async () => {
  const it = await form();
  const { draft, remembered } = it;
  const disk = new DiskFile('pssm', 'q.pssm');
  draft.setQuerySource('pssm');
  draft.setQueryFile(disk);
  await draft.setSubjectDatabaseFiles([folderFile('db/nr.pin'), folderFile('db/nr.phr'), folderFile('db/nr.psq')]);
  await draft.idle();
  disk.dead = true;
  const started = draft.submit();
  await until(() => disk.reads > 0);
  draft.cancelSubmit();
  await started;
  draft.clearSubjectDatabase();
  expect(remembered).toEqual({});
  disk.answer();
  await settle();
  await settle();
  expect(remembered).toEqual({});
});

it('a search that is cancelled while it waits for the turn of another one asks the engine nothing', async () => {
  const { coordinator, engine } = await form();
  const request = { program: 'blastp', query: { text: Q }, subject: { text: S }, parameters: [], requestedThreads: 1 } as const;
  const [first, second] = [new AbortController(), new AbortController()];
  const starts = vi.spyOn(engine, 'start');
  const waiting = [
    coordinator.enqueueAll([{ ...request, extra: ['-conffile', 'share.ini'], conffile: dead('share.ini') }], first.signal),
    coordinator.enqueueAll([request], second.signal),
  ];
  await until(() => starts.mock.calls.length > 0);
  second.abort(new Error('second'));
  first.abort(new Error('first'));
  expect((await Promise.allSettled(waiting)).map((end) => end.status === 'rejected' && (end.reason as Error).message)).toEqual(['first', 'second']);
  await settle();
  expect(starts).toHaveBeenCalledTimes(1);
});

/** A start that is cancelled while an input, the query or then the subject, is still being read: `answer` ends that reading. */
async function cancelledStart(read: 'query' | 'subject' = 'query') {
  const it = await form();
  const { draft, data } = it;
  draft.setPaste('subject', '');
  draft.addFiles('subject', [new File([S], 'share.fa')]);
  await draft.idle();
  const build = data.buildRunInput.bind(data);
  let answer: (() => Promise<unknown>) | undefined;
  const reads = vi.spyOn(data, 'buildRunInput');
  if (read === 'subject') reads.mockImplementationOnce(build);
  reads.mockImplementationOnce(
    (ids) =>
      new Promise((resolve) => {
        answer = () => {
          const built = build(ids);
          resolve(built);
          return built;
        };
      }),
  );
  const started = draft.submit();
  await vi.waitFor(() => expect(answer).toBeDefined());
  draft.cancelSubmit();
  await started;
  return { ...it, reads, answer: answer! };
}

it.each([
  ['query', 1],
  ['subject', 2],
] as const)('a disk that gives the %s after the Cancel starts nothing, and no other input is read', async (input, read) => {
  const { coordinator, reads, answer } = await cancelledStart(input);
  await answer();
  await settle();
  expect(reads).toHaveBeenCalledTimes(read);
  expect(coordinator.state.get().runs).toEqual([]);
});

it('the next press reads the same files anew, while the reading of the first one never ends', async () => {
  const { draft, coordinator, reads } = await cancelledStart();
  const next = await draft.submit();
  expect((await runEnd(coordinator, next.runIds![0]!)).status).toBe('completed');
  expect(reads).toHaveBeenCalledTimes(3);
});

it('a disk that fails after the Cancel takes nothing from the next search with the same files', async () => {
  const it = await form();
  const { draft, coordinator, data } = it;
  const build = data.buildRunInput.bind(data);
  let fail: ((error: Error) => void) | undefined;
  const reads = vi.spyOn(data, 'buildRunInput').mockImplementationOnce(() => new Promise((_, reject) => (fail = reject)));
  const started = draft.submit();
  await vi.waitFor(() => expect(fail).toBeDefined());
  draft.cancelSubmit();
  await started;
  reads.mockImplementation(build);
  const search = async () => expect((await runEnd(coordinator, (await draft.submit()).runIds![0]!)).status).toBe('completed');
  await search();
  fail!(new Error('the share is gone'));
  await settle();
  const before = reads.mock.calls.length;
  await search();
  expect(reads).toHaveBeenCalledTimes(before);
});

it('a second "Run LOSAT" with the same files reads no byte of them again', async () => {
  const it = await form();
  const { draft, coordinator } = it;
  const files = [new DiskFile(Q, 'q.fa'), new DiskFile(S, 's.fa'), new DiskFile('strategy', 's.ss')] as const;
  draft.setPaste('query', '');
  draft.setPaste('subject', '');
  draft.addFiles('query', [files[0]]);
  draft.addFiles('subject', [files[1]]);
  draft.setExtra('-import_search_strategy s.ss');
  draft.setStrategy(files[2]);
  const search = async () => expect((await runEnd(coordinator, (await draft.submit()).runIds![0]!)).status).toBe('completed');
  await search();
  const read = files.map(({ reads }) => reads);
  expect(read.every((reads) => reads > 0)).toBe(true);
  await search();
  await settle();
  expect(files.map(({ reads }) => reads)).toEqual(read);
});

it('a -conffile file is read once for changes of other options while its disk does not answer, and again for a file chosen anew', async () => {
  const { draft } = await form();
  const disk = new DiskFile('[BLAST]\n', 'share.ini');
  const reads = vi.spyOn(disk, 'arrayBuffer');
  disk.dead = true;
  draft.setExtra('-conffile share.ini');
  draft.setConffile(disk);
  await settle();
  draft.setField('-evalue', '1');
  await settle();
  draft.setExtra('-conffile share.ini -qcov_hsp_perc 10');
  await settle();
  expect(draft.state.get().validation).toEqual({ state: 'checking' });
  expect(reads).toHaveBeenCalledTimes(1);
  for (const name of ['l', 'lo', 'loc.ini']) {
    draft.setExtra(`-conffile ${name}`);
    await settle();
  }
  expect(reads, 'while its name is typed').toHaveBeenCalledTimes(1);
  draft.setConffile(new DiskFile('[BLAST]\n', 'local.ini'));
  await draft.idle();
  expect(draft.state.get().validation).toEqual({ state: 'ok' });
});

it('the check of the options beside -version answers once another search strategy file is chosen in place of a dead one', async () => {
  const { draft } = await form();
  draft.setExtra('-version -import_search_strategy s.ss');
  draft.setStrategy(dead('s.ss'));
  await settle();
  expect(draft.state.get().validation.state).toBe('checking');
  draft.setStrategy(new File(['x'], 's.ss'));
  await until(() => draft.state.get().validation.state === 'ok');
});

it('a validation without a -conffile file is waited for when one is chosen meanwhile: only that file can take for ever', async () => {
  const validate = vi.fn(() => new Promise<never>(() => undefined));
  const { draft } = settingsForm({ validate });
  await vi.waitFor(() => expect(validate).toHaveBeenCalled());
  draft.setExtra('-conffile share.ini');
  draft.setConffile(new File(['[BLAST]\n'], 'share.ini'));
  await settle();
  await settle();
  expect(validate).toHaveBeenCalledTimes(1);
});

it('Cancel comes once the start has lasted 0.4 s, and goes with it', async () => {
  vi.useFakeTimers();
  vi.stubGlobal('document', { activeElement: null });
  const now = shallowReactive({ starting: true });
  const { state, stop } = runSetup<{ readonly waited: boolean }>(StartCancel, () => ({ starting: now.starting }));
  vi.advanceTimersByTime(399);
  await nextTick();
  expect(state.waited).toBe(false);
  vi.advanceTimersByTime(1);
  await nextTick();
  expect(state.waited).toBe(true);
  await nextTick();
  expect(told.status.value.text).toBe('Starting…');
  now.starting = false;
  await nextTick();
  expect(state.waited).toBe(false);
  // One that ends sooner leaves nothing that comes later.
  now.starting = true;
  await nextTick();
  vi.advanceTimersByTime(200);
  now.starting = false;
  await nextTick();
  vi.advanceTimersByTime(400);
  expect(state.waited).toBe(false);
  stop();
});
