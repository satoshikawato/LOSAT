// Cancel beside "Load settings…" (SearchSettingsFiles.cancelLoad, ui/FileWait.vue): a settings file, or a file that it names, on
// a share that does not answer keeps no button of the form off. tests/e2e/dead-share.spec.ts shows it on the page.
import { nextTick, shallowReactive } from 'vue';
import type { ProgramId } from 'losat/domain';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import type { RunSnapshot } from '../../src/domain/run';
import { SETTINGS_FORMAT, SETTINGS_SCHEMA } from '../../src/domain/settings-file';
import { told } from '../../src/ui/announcer';
import FileWait from '../../src/ui/FileWait.vue';
import { runSetup } from './support/component-setup';
import { DiskFile } from './support/disk-file';
import { fasta, folderFile, settingsForm, type SettingsForm } from './support/settings-form';
import { hasSettled, settle, until } from './support/wait';

afterEach(() => {
  vi.useRealTimers();
  vi.unstubAllGlobals();
  vi.restoreAllMocks();
});

const DNA = '>r1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n';
const settingsText = (options: readonly string[], program: ProgramId = 'blastn') =>
  JSON.stringify({ format: SETTINGS_FORMAT, schema: SETTINGS_SCHEMA, program, options, threads: 'auto' });
const settingsFile = (options: readonly string[], program?: ProgramId) => new File([settingsText(options, program)], 'mine.json');
/** The file, whose reading ends at `answer`. */
function held<T extends File>(file: T): { readonly file: T; readonly answer: () => void } {
  const read = file.arrayBuffer.bind(file);
  let answer!: () => void;
  const gate = new Promise<void>((resolve) => (answer = resolve));
  Object.defineProperty(file, 'arrayBuffer', { value: () => gate.then(read) });
  return { file, answer };
}

let form: SettingsForm;
beforeEach(async () => {
  form = settingsForm();
  form.draft.setProgram('blastn');
  form.draft.addFiles('query', [fasta('q.fa', DNA)]);
  form.draft.addFiles('subject', [fasta('s.fa', DNA)]);
  form.draft.setField('-evalue', '3');
  form.draft.setTitle('mine');
  await form.draft.idle();
});
const files = () => form.files.state.get();

/** Each begins a "Load settings" that waits, and gives what ends that wait late. */
const WAITS: ReadonlyArray<readonly [string, () => { readonly load: Promise<void>; readonly answer: () => void }]> = [
  [
    'the settings file itself',
    () => {
      const { file, answer } = held(settingsFile(['-evalue', '1']));
      return { load: form.files.load(file), answer };
    },
  ],
  [
    'a database folder that the file names',
    () => {
      const { file, answer } = held(folderFile('dbs/all.nal', 'TITLE all\nDBLIST a\n'));
      void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin'), file]);
      form.draft.setSubjectSource('fasta');
      return { load: form.files.load(settingsFile(['-db', 'dbs/a', '-evalue', '1'])), answer };
    },
  ],
  [
    'a repeats database that the file names',
    () => {
      const { file, answer } = held(folderFile('dbs/all.nal', 'TITLE all\nDBLIST a\n'));
      void form.draft.setFilteringDbFiles([folderFile('dbs/a.nin'), file]);
      return { load: form.files.load(settingsFile(['-filtering_db', 'dbs/a', '-evalue', '1'])), answer };
    },
  ],
  [
    'a search strategy file that the file names',
    () => {
      const { file, answer } = held(new File(['x'], 's.ss'));
      form.draft.setStrategy(file);
      return { load: form.files.load(settingsFile(['-import_search_strategy', 's.ss', '-evalue', '1'])), answer };
    },
  ],
  [
    "the engine, for the program's options",
    () => {
      let answer!: () => void;
      const gate = new Promise<void>((resolve) => (answer = resolve));
      const describe = form.engine.describe.bind(form.engine);
      vi.spyOn(form.engine, 'describe').mockImplementation((program) => (program === 'tblastx' ? gate.then(() => describe(program)) : describe(program)));
      return { load: form.files.load(settingsFile(['-evalue', '1'], 'tblastx')), answer };
    },
  ],
];

it.each(WAITS)('Cancel ends the wait for %s with the form as it was and no message, also once the disk answers', async (_name, begin) => {
  const { load, answer } = begin();
  await settle();
  await settle();
  expect(files()).toEqual({ busy: true, reading: true });
  form.files.cancelLoad();
  await settle();
  expect(files()).toEqual({ busy: false });
  await load;
  answer();
  await settle();
  await form.draft.idle();
  expect(files()).toEqual({ busy: false });
  const { program, values, extra, subjectSource, title, message } = form.draft.state.get();
  expect({ program, evalue: values.blastn['-evalue'], extra: extra.blastn, subjectSource, title, message }).toEqual({ program: 'blastn', evalue: '3', extra: '', subjectSource: 'fasta', title: 'mine' });
});

it.each(WAITS)('after a Cancel of the wait for %s another settings file is loaded, and the buttons work', async (_name, begin) => {
  const { load, answer } = begin();
  await settle();
  form.files.cancelLoad();
  await load;
  form.draft.setStrategy(undefined);
  const next = hasSettled(form.files.load(settingsFile(['-evalue', '2'])));
  await until(() => !files().busy);
  expect(await next()).toBe(true);
  expect(files().message).toMatchObject({ kind: 'info', text: 'Loaded mine.json.' });
  expect(form.draft.settings()).toMatchObject({ program: 'blastn', options: ['-evalue', '2'] });
  form.save();
  // A search asks the engine, too: it waits for its answers.
  answer();
  const [run] = await form.search();
  form.draft.setField('-evalue', '9');
  expect(await form.files.edit(run as RunSnapshot)).toBe(true);
  expect(form.draft.settings().options).toEqual(['-evalue', '2']);
});

it('Cancel ends a "Load settings" that waits for a search that is being started, and not that start', async () => {
  form.draft.setExtra('-import_search_strategy s.ss');
  form.draft.setStrategy(held(new File(['x'], 's.ss')).file);
  const started = form.draft.submit();
  await settle();
  const load = form.files.load(settingsFile(['-evalue', '1']));
  await settle();
  expect(files()).toEqual({ busy: true, reading: true });
  form.files.cancelLoad();
  await load;
  expect(files()).toEqual({ busy: false });
  expect(form.draft.state.get().submitting).toBe(true);
  form.draft.cancelSubmit();
  await started;
});

it('"Run LOSAT" that waits for the settings searches with the form as it was once they are cancelled', async () => {
  form.draft.setStrategy(held(new File(['x'], 's.ss')).file);
  const load = form.files.load(settingsFile(['-import_search_strategy', 's.ss', '-evalue', '1']));
  await settle();
  const search = form.search();
  await settle();
  expect(form.draft.state.get().submitting).toBe(true);
  form.files.cancelLoad();
  await load;
  const [run] = await search;
  expect(run!.argv.join(' ')).toContain('-evalue 3');
});

it('there is nothing to cancel once the form is filled, though a subrange still waits for its FASTA', async () => {
  let answer!: () => void;
  const gate = new Promise<void>((resolve) => (answer = resolve));
  const add = form.data.addSource.bind(form.data);
  vi.spyOn(form.data, 'addSource').mockImplementationOnce((...args) => gate.then(() => add(...args)));
  form.draft.removeSource('query', form.sources('query')[0]!.key);
  form.draft.addFiles('query', [fasta('q3.fa', DNA)]);
  const load = form.files.load(settingsFile(['-evalue', '1', '-query_loc', '3-9']));
  await until(() => files().reading === undefined);
  expect(files()).toEqual({ busy: true });
  expect(form.draft.state.get().values.blastn['-evalue']).toBe('1');
  form.files.cancelLoad();
  await settle();
  expect(files()).toEqual({ busy: true });
  answer();
  await load;
  expect(files()).toMatchObject({ busy: false, message: { kind: 'info', text: 'Loaded mine.json.' } });
  expect(form.draft.settings().options).toEqual(['-evalue', '1', '-query_loc', '3-9']);
});

it('"Load settings" without a subrange ends beside a -conffile file on a share that does not answer', async () => {
  form = settingsForm({
    start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'c.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
    validate: async (_argv, file) => (await file?.file.arrayBuffer(), { ok: true, dataLoaders: true, parseDeflines: false }),
  });
  form.draft.addFiles('query', [fasta('q.fa', DNA)]);
  await form.draft.idle();
  form.draft.setExtra('-conffile c.ini');
  form.draft.setConffile(held(new File(['[BLAST]\n'], 'c.ini')).file);
  await settle();
  await form.files.load(settingsFile(['-evalue', '1', '-conffile', 'c.ini']));
  expect(form.draft.state.get().values.blastn['-evalue']).toBe('1');
  expect(files()).toMatchObject({ busy: false });
});

it('"Load settings" without a subrange waits for no FASTA file on such a share, with one until the file is removed', async () => {
  const { file } = held(fasta('dead.fa', DNA));
  form.data.addSource = ((add) => (given: File, ...rest: never[]) => (given === file ? new Promise(() => undefined) : add(given, ...rest)))(form.data.addSource.bind(form.data)) as never;
  form.draft.addFiles('query', [file]);
  await form.files.load(settingsFile(['-evalue', '1']));
  expect(files()).toMatchObject({ busy: false, message: { kind: 'info' } });
  const load = form.files.load(settingsFile(['-evalue', '2', '-query_loc', '3-9']));
  const isDone = hasSettled(load);
  await settle();
  expect([await isDone(), files()]).toEqual([false, { busy: true }]);
  form.draft.removeSource('query', form.sources('query')[1]!.key);
  await load;
  expect(files()).toMatchObject({ busy: false, message: { kind: 'info', text: 'Loaded mine.json.' } });
  expect(form.draft.settings().options).toEqual(['-evalue', '2', '-query_loc', '3-9']);
});

it('settings without a subrange take away that of an input which is being read again as they come', async () => {
  form = settingsForm({ validate: (argv) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }) });
  form.draft.addFiles('query', [fasta('q.fa', DNA)]);
  form.draft.addFiles('subject', [fasta('s.fa', DNA)]);
  await form.draft.idle();
  form.draft.setRegion('query', { start: '3', stop: '9' });
  let answer!: () => void;
  const gate = new Promise<void>((resolve) => (answer = resolve));
  const index = form.data.indexSource.bind(form.data);
  vi.spyOn(form.data, 'indexSource').mockImplementation((...args) => gate.then(() => index(...args)));
  form.draft.setExtra('-parse_deflines');
  await until(() => form.sources('query')[0]!.status === 'indexing');
  const load = form.files.load(settingsFile(['-evalue', '1', '-parse_deflines']));
  await settle();
  answer();
  await load;
  await form.draft.idle();
  expect(form.sources('query')[0]!.status).toBe('ready');
  expect(form.draft.region('query')).toBeUndefined();
});

it.each([
  ['the subject, for a subrange of the query', ['-query_loc', '3-9'], (): void => undefined],
  [
    'sequences beside the database that is chosen, of which one had a subrange',
    ['-db', 'dbs/a'],
    () => {
      form.draft.setRegion('subject', { start: '3', stop: '9' });
      void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin')]);
      form.draft.setSubjectSource('database');
    },
  ],
] as const)('"Load settings" does not wait for a dead FASTA file of %s', async (_name, options, prepare) => {
  prepare();
  await form.draft.idle();
  form.data.addSource = () => new Promise(() => undefined);
  form.draft.addFiles('subject', [fasta('dead.fa', DNA)]);
  const isDone = hasSettled(form.files.load(settingsFile(['-evalue', '1', ...options])));
  await settle();
  await settle();
  expect(await isDone()).toBe(true);
  expect(files()).toMatchObject({ busy: false, message: { kind: 'info' } });
  expect(form.draft.settings().options.join(' ')).toContain(options.join(' '));
});

it('"Load settings" does not wait for a search strategy file that the settings do not name', async () => {
  form.draft.setStrategy(held(new File(['x'], 's.ss')).file);
  const isDone = hasSettled(form.files.load(settingsFile(['-evalue', '1'])));
  await settle();
  expect(await isDone()).toBe(true);
});

it('"Load settings" waits for a database that an option of the form -db=name names', async () => {
  const { file, answer } = held(folderFile('dbs/all.nal', 'TITLE all\nDBLIST a\n'));
  void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin'), folderFile('dbs/b.nin'), file]);
  const load = form.files.load(settingsFile(['-db=dbs/b', '-evalue', '1']));
  await settle();
  expect(files()).toEqual({ busy: true, reading: true });
  answer();
  await load;
  expect(form.draft.state.get().database.selected).toBe('dbs/b');
});

it('a settings file that is refused, or cannot be read, leaves nothing to cancel, and says why', async () => {
  await form.files.load(new File(['no settings'], 'mine.json'));
  expect(files()).toMatchObject({ busy: false, message: { kind: 'error' } });
  expect(files().reading).toBeUndefined();
  const gone = new DiskFile('x', 'gone.json');
  gone.refuse = true;
  await form.files.load(gone);
  expect(files()).toMatchObject({ busy: false, message: { kind: 'error', text: expect.stringContaining('gone.json was not loaded: ') as string } });
  expect(files().reading).toBeUndefined();
});

it('the Cancel of "Load settings" tells its own words, after 0.4 s', async () => {
  vi.useFakeTimers();
  vi.stubGlobal('document', { activeElement: null });
  const now = shallowReactive({ starting: true });
  const { stop } = runSetup(FileWait, () => ({ reading: now.starting, says: 'Loading settings…', testid: 'settings' }));
  vi.advanceTimersByTime(400);
  await nextTick();
  await nextTick();
  expect(told.status.value.text).toBe('Loading settings…');
  stop();
});
