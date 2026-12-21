// "Edit Search" (line WPUB, S15B): which file and which database of the form are those of the run (domain/run-file.ts). A run
// keeps no file that the user chose for an option, only what tells it from another one of its name.
import { describe, expect, it } from 'vitest';
import { chosenFor } from '../../src/application/draft';
import type { RunSnapshot } from '../../src/domain/run';
import { fasta, folderFile, settingsForm, type SettingsForm, type SettingsFormOptions } from './support/settings-form';

const Q = '>q1\nACGTACGTACGTACGTACGTACGTACGT\n';
const S = '>s1\nTTGGCCAATTGGCCAATTGGCCAATTGG\n';
const T = 1_764_100_000_000;
const message = (form: SettingsForm) => form.files.state.get().message;

/** "Edit Search", with "Replace" where it asks: the text of its question. */
async function edit(form: SettingsForm, run: RunSnapshot): Promise<string | undefined> {
  let asked: string | undefined;
  const stop = form.files.state.subscribe(({ question }) => {
    if (question === undefined) return;
    stop();
    asked = question.text;
    queueMicrotask(() => form.files.answer(true));
  });
  expect(await form.files.edit(run)).toBe(true);
  stop();
  return asked;
}

/** "Run LOSAT", once the form is read: the run. */
async function search(form: SettingsForm, title: string): Promise<RunSnapshot> {
  form.draft.setTitle(title);
  await form.draft.idle();
  const runs = await form.search();
  expect(runs).toHaveLength(1);
  return runs[0]!;
}

function nucleotide(options?: SettingsFormOptions): SettingsForm {
  const form = settingsForm(options);
  form.draft.addFiles('query', [fasta('q.fasta', Q)]);
  form.draft.addFiles('subject', [fasta('s.fasta', S)]);
  return form;
}

function profile(source: 'pssm' | 'msa'): SettingsForm {
  const form = settingsForm();
  form.draft.setProgram('psiblast');
  form.draft.addFiles('subject', [fasta('s.fasta', '>s\nMKVLAAGIVG\n')]);
  form.draft.setQuerySource(source);
  return form;
}

interface FileOption {
  readonly flag: string;
  readonly form: () => SettingsForm | Promise<SettingsForm>;
  readonly choose: (form: SettingsForm, file: File) => void;
  readonly read: (run: RunSnapshot) => string | undefined;
  /** What the message of "Edit Search" says of the file that has to be chosen again. */
  readonly asks: { readonly text: string; readonly notApplied: readonly string[] };
}

const queryFile = (flag: string, source: 'pssm' | 'msa'): FileOption => ({
  flag,
  form: () => profile(source),
  choose: (form, file) => form.draft.setQueryFile(file),
  read: (run) => run.queryFile?.sha256,
  asks: { text: 'Loaded Run 1. Choose the query file my.txt again.', notApplied: [] },
});
const option = (flag: string): FileOption['asks'] => ({ text: 'Loaded Run 1.', notApplied: [`${flag} my.txt (choose the file)`] });

const FILES: readonly FileOption[] = [
  queryFile('-in_pssm', 'pssm'),
  queryFile('-in_msa', 'msa'),
  {
    flag: '-conffile',
    form: () => {
      const form = nucleotide({
        validate: (argv) => (argv.includes('-conffile') ? { ok: true, dataLoaders: true, parseDeflines: false } : undefined),
        start: (argv) =>
          argv.includes('-conffile')
            ? { ok: true, start: { conffile: 'my.txt', logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }
            : undefined,
      });
      form.draft.setExtra('-conffile my.txt');
      return form;
    },
    choose: (form, file) => form.draft.setConffile(file),
    read: (run) => run.conffile?.sha256,
    asks: option('-conffile'),
  },
  {
    flag: '-import_search_strategy',
    form: () => {
      const form = nucleotide();
      form.draft.setExtra('-import_search_strategy my.txt');
      return form;
    },
    choose: (form, file) => form.draft.setStrategy(file),
    read: (run) => run.strategy?.sha256,
    asks: option('-import_search_strategy'),
  },
  {
    flag: '-taxidlist',
    form: async () => {
      const form = nucleotide();
      await form.draft.setSubjectDatabaseFiles([folderFile('mydb/nt.nin')]);
      return form;
    },
    choose: (form, file) => form.draft.setDatabaseFilterFile('-taxidlist', file),
    read: (run) => run.database?.filterFiles?.[0]?.sha256,
    asks: option('-taxidlist'),
  },
];

/** The file that the form has for the option. */
const chosen = (form: SettingsForm, flag: string) => chosenFor(form.draft.state.get())[flag];

describe.each(FILES)('Edit Search of a run with $flag', ({ flag, form: opened, choose, read, asks }) => {
  const file = (text: string, lastModified = T) => new File([text], 'my.txt', { lastModified });

  it('asks for its file where the form has another one of that name, size and time', async () => {
    const form = await opened();
    choose(form, file('9606'));
    const run = await search(form, 'first');
    choose(form, file('9598'));
    const second = await search(form, 'second');
    expect(read(second)).not.toBe(read(run));

    // Both files were searched, so nothing is lost.
    expect(await edit(form, run)).toBeUndefined();
    expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
    expect(chosen(form, flag)).toBeUndefined();

    // Chosen, it is not asked for any more, and the search is the run's.
    choose(form, file('9606'));
    expect(chosen(form, flag)).toBeInstanceOf(File);
    form.files.given(asks.notApplied.length === 0 ? ['query'] : [], [flag]);
    expect(message(form)).toBeUndefined();
    expect(read(await search(form, 'third'))).toBe(read(run));
  });

  it('keeps a copy of its file, which has another time', async () => {
    const form = await opened();
    choose(form, file('9606'));
    const run = await search(form, 'first');
    const copy = file('9606', T + 86_400_000);
    choose(form, copy);
    await form.draft.idle();
    expect(await edit(form, run)).toBeUndefined();
    expect(message(form)).toBeUndefined();
    expect(chosen(form, flag)).toBe(copy);
  });

  it('asks for its file where the form has it under another name', async () => {
    const form = await opened();
    choose(form, file('9606'));
    const run = await search(form, 'first');
    choose(form, new File(['9606'], 'other.txt', { lastModified: T }));
    await search(form, 'second');
    expect(await edit(form, run)).toBeUndefined();
    expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
  });

  it('asks for its file where the one of the form cannot be read any more', async () => {
    const form = await opened();
    const mine = file('9606');
    choose(form, mine);
    const run = await search(form, 'first');
    mine.arrayBuffer = () => Promise.reject(new Error('The requested file could not be read'));
    await edit(form, run);
    expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
    expect(chosen(form, flag)).toBeUndefined();
  });
});

it.each<'pssm' | 'msa'>(['pssm', 'msa'])('Edit Search asks before it lets a %s go that no run has read, though one read another of its name and size', async (source) => {
  const form = profile(source);
  form.draft.setQueryFile(new File(['1111'], 'first.txt', { lastModified: T }));
  const run = await search(form, 'first');
  form.draft.setQueryFile(new File(['2222'], 'other.txt', { lastModified: T }));
  await search(form, 'second');
  form.draft.setQueryFile(new File(['3333'], 'other.txt', { lastModified: T }));
  await form.draft.idle();
  expect(await edit(form, run)).toBe('The query (other.txt) in the form has not been searched. This cannot be undone.');
});

interface DatabaseOption {
  readonly flag: string;
  readonly choose: (form: SettingsForm, files: File[]) => Promise<void>;
  readonly asks: { readonly text: string; readonly notApplied: readonly string[] };
}

const DATABASES: readonly DatabaseOption[] = [
  {
    flag: '-db',
    choose: (form, files) => form.draft.setSubjectDatabaseFiles(files),
    asks: { text: 'Loaded Run 1. Choose the database mydb/nt again.', notApplied: [] },
  },
  {
    flag: '-filtering_db',
    choose: async (form, files) => {
      form.draft.setFilteringDbEnabled(true);
      await form.draft.setFilteringDbFiles(files);
    },
    asks: { text: 'Loaded Run 1.', notApplied: ['-filtering_db mydb/nt (choose the database)'] },
  },
];

describe.each(DATABASES)('Edit Search of a run with $flag', ({ flag, choose, asks }) => {
  const files = (time = T, bytes = 'data', folder = 'mydb') => [folderFile(`${folder}/nt.nin`, 'data'), folderFile(`${folder}/nt.nsq`, bytes, time)];

  it('keeps the same files, chosen again', async () => {
    const form = nucleotide();
    await choose(form, files());
    const run = await search(form, 'first');
    await choose(form, files());
    await form.draft.idle();
    const mine = chosen(form, flag);
    expect(await edit(form, run)).toBeUndefined();
    expect(message(form)).toBeUndefined();
    expect(chosen(form, flag)).toBe(mine);
  });

  it.each<[string, () => File[]]>([
    ['one of its files was made anew with the same size', () => files(T + 1000)],
    ['one of its files has another size', () => files(T, 'more data')],
    ['it is in another folder', () => files(T, 'data', 'copy')],
    ['it has one file more', () => [...files(), folderFile('mydb/nt.nhr')]],
    ['it has one file less', () => files().slice(0, 1)],
  ])('asks for the database of the run where %s', async (_, others) => {
    const form = nucleotide();
    await choose(form, files());
    const run = await search(form, 'first');
    await choose(form, others());
    await form.draft.idle();
    // The database of the form has not been searched, as far as anyone can tell.
    const question = await edit(form, run);
    if (flag === '-db') expect(question).toMatch(/^The subject \(database (mydb|copy)\/nt\) in the form has not been searched\./);
    expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
    expect(chosen(form, flag)).toBeUndefined();
    await choose(form, files());
    expect(chosen(form, flag)).toBeDefined();
    form.files.given(asks.notApplied.length === 0 ? ['subject'] : [], [flag]);
    expect(message(form)).toBeUndefined();
    expect((await search(form, 'second')).argv).toEqual(run.argv);
  });
});

it('Edit Search tells a database that a makeblastdb run made by that run', async () => {
  const form = nucleotide();
  const made = (runNumber: number, lastModified: number) =>
    form.draft.useMadeDatabase({ kind: 'nucleotide', files: [new File(['data'], 'db.nin', { lastModified })], names: ['db.nin'], runNumber });
  await made(7, T);
  const run = await search(form, 'first');
  // The number of the run decides, not the time that the store gives its files.
  await made(7, T + 1000);
  await form.draft.idle();
  expect(await edit(form, run)).toBeUndefined();
  expect(message(form)).toBeUndefined();
  expect(form.draft.state.get().database).toMatchObject({ selected: 'db', madeBy: 7 });
  // By another run, the same names, sizes and times are another database.
  await made(8, T);
  await form.draft.idle();
  await edit(form, run);
  expect(message(form)!.text).toBe('Loaded Run 1. Choose the database db (made by run 7) again.');
  expect(form.draft.state.get().database.selected).toBeUndefined();
});
