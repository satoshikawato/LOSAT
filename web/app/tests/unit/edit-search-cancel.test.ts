// "Edit Search" beside files on a share that does not answer (SearchSettingsFiles.cancelEdit, SearchDraft.inputsFor): Cancel ends the
// wait, so does taking the file out of the form, and a file that the decision does not need is not waited for.
// tests/e2e/dead-share.spec.ts shows it on the page.
import type { StartResult } from 'losat/ports';
import { expect, it } from 'vitest';
import type { RunSnapshot } from '../../src/domain/run';
import { DiskFile } from './support/disk-file';
import { fasta, folderFile, settingsForm, type SettingsForm } from './support/settings-form';
import { hasSettled, settle, until } from './support/wait';

const Q = '>q1\nACGTACGTACGTACGTACGTACGTACGT\n';
const S = '>s1\nTTGGCCAATTGGCCAATTGGCCAATTGG\n';
const word = (argv: readonly string[], flag: string) => (argv.includes(flag) ? argv[argv.indexOf(flag) + 1]! : null);

/** A form of a BLASTN search of `Q` against `S`, whose engine names the -conffile file that it reads. */
async function made(subject: File = fasta('s.fa', S)): Promise<SettingsForm> {
  const form = settingsForm({
    start: (argv): StartResult => ({
      ok: true,
      start: { conffile: word(argv, '-conffile'), logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: argv.includes('-db') },
    }),
    validate: async (_argv, file) => (await file?.file.arrayBuffer(), { ok: true, dataLoaders: true, parseDeflines: false }),
  });
  form.engine.strategyInputs = (async () => ({ ok: true, inputs: { program: 'blastn' } })) as never;
  form.draft.addFiles('query', [fasta('q.fa', Q)]);
  form.draft.addFiles('subject', [subject]);
  form.draft.setField('-evalue', '3');
  await form.draft.idle();
  return form;
}
const disk = (text: string, name: string, path?: string): DiskFile => {
  const file = new DiskFile(text, name);
  if (path !== undefined) Object.defineProperty(file, 'webkitRelativePath', { value: path });
  return file;
};
const goes = (file: DiskFile): DiskFile => {
  file.dead = true;
  return file;
};
const search = async (form: SettingsForm): Promise<RunSnapshot> => (await form.search())[0]!;
const removeAll = ({ draft, sources }: SettingsForm, role: 'query' | 'subject') => {
  for (const { key } of sources(role)) draft.removeSource(role, key);
};
const settings = ({ files }: SettingsForm) => files.state.get();
/** Several macrotasks: what is not held by a dead file has ended. */
const pause = async () => {
  for (let i = 0; i < 20; i++) await settle();
};

interface Held {
  readonly form: SettingsForm;
  readonly run: RunSnapshot;
  readonly file: DiskFile;
  /** Takes the file out of the form, as the user does. */
  readonly letGo: () => void;
  /** The message of the run in the form after that; none where nothing of it is left out. */
  readonly after?: string;
}

/** A run, and a form that has a file for it on a share that does not answer any more. */
const HELD: ReadonlyArray<readonly [string, () => Promise<Held>]> = [
  [
    'a FASTA file that the run searched',
    async () => {
      const file = disk(S, 'share.fa');
      const form = await made(file);
      const run = await search(form);
      goes(file);
      return { form, run, file, letGo: () => removeAll(form, 'subject') };
    },
  ],
  [
    'a FASTA file that is still being read',
    async () => {
      const form = await made();
      const run = await search(form);
      const file = goes(disk(S, 'share.fa'));
      removeAll(form, 'subject');
      form.draft.addFiles('subject', [file]);
      return { form, run, file, letGo: () => removeAll(form, 'subject') };
    },
  ],
  [
    'a FASTA file that a run searched under another name',
    async () => {
      const form = await made();
      const run = await search(form);
      const file = disk(S, 'share.fa');
      removeAll(form, 'subject');
      form.draft.addFiles('subject', [file, fasta('more.fa', Q)]);
      await form.draft.idle();
      goes(file);
      // The other file has not been searched: it goes too, so that no question is asked.
      return { form, run, file, letGo: () => removeAll(form, 'subject') };
    },
  ],
  [
    'a PSSM file',
    async () => {
      const form = await made();
      form.draft.setProgram('psiblast');
      form.draft.setField('-evalue', '3');
      const file = disk('pssm', 'share.asn');
      form.draft.setQuerySource('pssm');
      form.draft.setQueryFile(file);
      await form.draft.idle();
      const run = await search(form);
      goes(file);
      return { form, run, file, letGo: () => form.draft.setQueryFile(undefined), after: 'Loaded Run 1. Choose the query file share.asn again.' };
    },
  ],
  [
    'a -conffile file, which goes with its words',
    async () => {
      const form = await made();
      const file = disk('[BLAST]\n', 'share.ini');
      form.draft.setExtra('-conffile share.ini');
      form.draft.setConffile(file);
      await form.draft.idle();
      const run = await search(form);
      goes(file);
      return { form, run, file, letGo: () => form.draft.setExtra(''), after: 'Loaded Run 1.' };
    },
  ],
  [
    'the counts file of -window_masker_db',
    async () => {
      const form = await made();
      const file = disk('counts', 'share.obinary');
      form.draft.setFile('-window_masker_db', file);
      await form.draft.idle();
      const run = await search(form);
      goes(file);
      return { form, run, file, letGo: () => form.draft.setFile('-window_masker_db', undefined), after: 'Loaded Run 1.' };
    },
  ],
  [
    'a search strategy file, which goes with its words',
    async () => {
      const form = await made();
      const run = await search(form);
      const file = goes(disk('strategy', 'share.ss'));
      form.draft.setExtra('-import_search_strategy share.ss');
      form.draft.setStrategy(file);
      return { form, run, file, letGo: () => form.draft.setExtra('') };
    },
  ],
  [
    'the folder of a database, for a run of a database',
    async () => {
      const form = await made();
      void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin')]);
      form.draft.setSubjectSource('database');
      await form.draft.idle();
      const run = await search(form);
      const file = goes(disk('TITLE all\nDBLIST a\n', 'all.nal', 'dbs/all.nal'));
      void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin'), file]);
      return { form, run, file, letGo: () => form.draft.clearSubjectDatabase(), after: 'Loaded Run 1. Choose the database dbs/a again.' };
    },
  ],
  [
    'the folder of the repeats database of the run',
    async () => {
      const form = await made();
      void form.draft.setFilteringDbFiles([folderFile('dbs/a.nin')]);
      form.draft.setField('-filtering_db', 'dbs/a');
      await form.draft.idle();
      const run = await search(form);
      const file = goes(disk('TITLE all\nDBLIST a\n', 'all.nal', 'dbs/all.nal'));
      void form.draft.setFilteringDbFiles([folderFile('dbs/a.nin'), file]);
      return { form, run, file, letGo: () => form.draft.clearFilteringDb(), after: 'Loaded Run 1.' };
    },
  ],
  [
    'a list of the database',
    async () => {
      const form = await made();
      void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin')]);
      form.draft.setSubjectSource('database');
      const file = disk('9606\n', 'share.txt');
      form.draft.setDatabaseFilterFile('-taxidlist', file);
      await form.draft.idle();
      const run = await search(form);
      goes(file);
      return { form, run, file, letGo: () => form.draft.setDatabaseFilterFile('-taxidlist', undefined), after: 'Loaded Run 1.' };
    },
  ],
];

it.each(HELD)('Cancel ends an "Edit Search" that waits for %s: no message, the form as it was, and a second press works', async (_name, begin) => {
  const { form, run, file } = await begin();
  form.draft.setField('-evalue', '9');
  await settle();
  const editing = form.files.edit(run);
  const isDone = hasSettled(editing);
  await pause();
  expect([await isDone(), settings(form)]).toEqual([false, { busy: false, asking: true }]);
  const before = form.draft.state.get();
  form.files.cancelEdit();
  expect(await editing).toBe(false);
  await pause();
  expect(settings(form)).toEqual({ busy: false });
  expect(form.draft.state.get()).toBe(before);
  // What the disk answers later changes nothing, and begins no reading for the press that was cancelled.
  const again = form.files.edit(run);
  await pause();
  expect(settings(form)).toEqual({ busy: false, asking: true });
  file.answer();
  await until(() => settings(form).asking !== true || settings(form).question !== undefined);
  if (settings(form).question !== undefined) form.files.answer(true);
  expect(await again).toBe(true);
  expect(form.draft.state.get().values[run.program]['-evalue']).toBe('3');
});

it.each(HELD)('an "Edit Search" that waits for %s goes on once the form lets it go', async (_name, begin) => {
  const { form, run, letGo, after } = await begin();
  const editing = form.files.edit(run);
  const isDone = hasSettled(editing);
  await pause();
  expect(await isDone()).toBe(false);
  letGo();
  expect(await editing).toBe(true);
  expect(settings(form).message?.text).toBe(after);
  expect(settings(form).question).toBeUndefined();
});

it('a late answer of the disk changes nothing after Cancel, and is not followed by another reading', async () => {
  const [query, subject] = [disk(Q, 'q-share.fa'), disk(S, 's-share.fa')];
  const form = await made(subject);
  removeAll(form, 'query');
  form.draft.addFiles('query', [query]);
  await form.draft.idle();
  const run = await search(form);
  goes(query);
  const editing = form.files.edit(run);
  await pause();
  form.files.cancelEdit();
  await editing;
  const [before, reads] = [form.draft.state.get(), subject.reads];
  query.answer();
  await pause();
  expect(form.draft.state.get()).toBe(before);
  expect(settings(form)).toEqual({ busy: false });
  expect(subject.reads).toBe(reads);
});

it('begins no reading of a file that was taken out of the form while it read another one', async () => {
  const [query, subject] = [disk(Q, 'q-share.fa'), disk(S, 's-share.fa')];
  const form = await made(subject);
  removeAll(form, 'query');
  form.draft.addFiles('query', [query]);
  await form.draft.idle();
  const run = await search(form);
  goes(query);
  const editing = form.files.edit(run);
  await pause();
  const { reads } = subject;
  removeAll(form, 'subject');
  query.answer();
  expect(await editing).toBe(true);
  expect(subject.reads).toBe(reads);
});

it('waits for no file that is larger than every input of a run beside one that is not', async () => {
  const form = await made();
  const run = await search(form);
  const [small, large] = [goes(disk(S, 'small.fa')), goes(disk(`>l\n${'ACGT'.repeat(40_000)}\n`, 'large.fa'))];
  removeAll(form, 'subject');
  form.draft.addFiles('subject', [small, large]);
  const editing = form.files.edit(run);
  await pause();
  expect(settings(form)).toEqual({ busy: false, asking: true });
  small.answer();
  await until(() => settings(form).question !== undefined);
  expect(settings(form).question!.text).toContain('large.fa');
  form.files.answer(true);
  expect(await editing).toBe(true);
});

it('waits for the check of options that changed while it waited for a file, which can have the file read again', async () => {
  const form = await made();
  const run = await search(form);
  const file = goes(disk(S, 'share.fa'));
  removeAll(form, 'subject');
  form.draft.addFiles('subject', [file]);
  const editing = form.files.edit(run);
  await pause();
  const conffile = goes(disk('[BLAST]\n', 'share.ini'));
  form.draft.setExtra('-conffile share.ini');
  form.draft.setConffile(conffile);
  await pause();
  file.answer();
  await pause();
  expect(settings(form)).toEqual({ busy: false, asking: true });
  form.draft.setExtra('');
  expect(await editing).toBe(true);
});

it('of joined files on such a share each ends its reading as it is removed, and "Edit Search" asks about the form as it is then', async () => {
  const [one, two] = [disk('>a\nACGTACGTAC\n', 'one.fa'), disk('>b\nGGCCGGCCGG\n', 'two.fa')];
  const form = await made(one);
  form.draft.addFiles('subject', [two]);
  await form.draft.idle();
  const run = await search(form);
  // Chosen anew, so that only their text tells that a run had them.
  removeAll(form, 'subject');
  const again = [disk(one.now, 'one.fa'), disk(two.now, 'two.fa')];
  form.draft.addFiles('subject', [...again, fasta('new.fa', '>n\nCATGCATGCATG\n')]);
  await form.draft.idle();
  again.forEach(goes);
  const editing = form.files.edit(run);
  const isDone = hasSettled(editing);
  await pause();
  form.draft.removeSource('subject', form.sources('subject')[0]!.key);
  await pause();
  expect([await isDone(), settings(form).question]).toEqual([false, undefined]);
  form.draft.removeSource('subject', form.sources('subject')[0]!.key);
  await until(() => settings(form).question !== undefined);
  expect(settings(form).question!.text).toBe('The subject (new.fa) in the form has not been searched. This cannot be undone.');
  form.files.answer(false);
  expect(await editing).toBe(false);
});

it.each([
  ['the file of the run', '[BLAST]\n', undefined],
  ['another file', '[NCBI]\n', ['-conffile share.ini (choose the file)']],
])('looks at %s that is chosen in the place of a -conffile file that it waits for, and reads the others once', async (_name, text, notApplied) => {
  const form = await made();
  const file = disk('[BLAST]\n', 'share.ini');
  const pattern = disk('PA   G-K.\n', 'other.txt');
  form.draft.setProgram('psiblast');
  form.draft.setExtra('-conffile share.ini');
  form.draft.setConffile(file);
  form.draft.setFile('-phi_pattern', pattern);
  await form.draft.idle();
  const run = await search(form);
  goes(file);
  const reads = pattern.reads;
  const editing = form.files.edit(run);
  await pause();
  const other = new File([text], 'share.ini');
  form.draft.setConffile(other);
  expect(await editing).toBe(true);
  expect(settings(form).message?.notApplied).toEqual(notApplied);
  expect(form.draft.state.get().conffiles.psiblast).toBe(notApplied === undefined ? other : undefined);
  expect(pattern.reads).toBe(reads + 1);
});

it('gives the counts of the run from the file that is chosen in the place of the one that it waits for', async () => {
  const form = await made();
  const file = disk('counts', 'c.obinary');
  form.draft.setFile('-window_masker_db', file);
  await form.draft.idle();
  const run = await search(form);
  goes(file);
  const editing = form.files.edit(run);
  await pause();
  const other = new File(['counts'], 'c.obinary');
  form.draft.setFile('-window_masker_db', other);
  expect(await editing).toBe(true);
  expect(settings(form).message).toBeUndefined();
  expect(form.draft.state.get().files.blastn['-window_masker_db']).toBe(other);
});

const NOT_NEEDED: ReadonlyArray<readonly [string, (form: SettingsForm) => void]> = [
  ['a database folder, for a run of sequences', ({ draft }) => void (draft.setSubjectDatabaseFiles([goes(disk('x', 'all.nal', 'dbs/all.nal'))]), draft.setSubjectSource('fasta'))],
  ['a repeats folder that the run has not', ({ draft }) => void draft.setFilteringDbFiles([goes(disk('x', 'all.nal', 'dbs/all.nal'))])],
  ["a search strategy file that the form's words do not name", ({ draft }) => draft.setStrategy(goes(disk('x', 's.ss')))],
  [
    'the search strategy file of another program',
    ({ draft }) => {
      draft.setProgram('tblastx');
      draft.setExtra('-import_search_strategy s.ss');
      draft.setStrategy(goes(disk('x', 's.ss')));
      draft.setProgram('blastn');
    },
  ],
  [
    'a -conffile file that the run has not',
    ({ draft }) => {
      draft.setExtra('-conffile share.ini');
      draft.setConffile(goes(disk('x', 'share.ini')));
    },
  ],
  ['a PSSM file, for a run of sequences', ({ draft }) => draft.setQueryFile(goes(disk('x', 'share.asn')))],
];

it.each(NOT_NEEDED)('"Edit Search" does not wait for %s', async (_name, choose) => {
  const form = await made();
  const run = await search(form);
  form.draft.setField('-evalue', '9');
  choose(form);
  await settle();
  const editing = form.files.edit(run);
  const isDone = hasSettled(editing);
  await pause();
  expect(await isDone()).toBe(true);
  expect(form.draft.state.get().values.blastn['-evalue']).toBe('3');
});

it('gives a run back its search strategy file beside one that the words no longer name and that does not answer', async () => {
  const form = await made();
  form.draft.setExtra('-import_search_strategy s.ss');
  form.draft.setStrategy(new File(['strategy'], 's.ss'));
  await form.draft.idle();
  const run = await search(form);
  const copy = form.draft.state.get().strategies.blastn;
  form.draft.setStrategy(goes(disk('other', 's.ss')));
  form.draft.setExtra('');
  const editing = form.files.edit(run);
  const isDone = hasSettled(editing);
  await pause();
  expect(await isDone()).toBe(true);
  expect(form.draft.state.get().strategies.blastn).toBe(copy);
  expect(settings(form).message).toBeUndefined();
  // The form does not have the file that does not answer any more: neither a search nor the next "Edit Search" waits for it.
  const started = hasSettled(form.draft.submit());
  await pause();
  expect(await started()).toBe(true);
  const again = hasSettled(form.files.edit(run));
  await pause();
  expect(await again()).toBe(true);
});

it.each([true, false])('waits for a search strategy file that is chosen while it reads another file (one that the form has read: %s), and asks about it once', async (isRead) => {
  const file = disk(S, 'share.fa');
  const form = await made(isRead ? file : fasta('s.fa', S));
  const run = await search(form);
  goes(file);
  if (!isRead) {
    removeAll(form, 'subject');
    form.draft.addFiles('subject', [file]);
  }
  const editing = form.files.edit(run);
  await pause();
  const strategy = goes(disk('strategy', 's.ss'));
  form.draft.setExtra('-import_search_strategy s.ss');
  form.draft.setStrategy(strategy);
  file.answer();
  await pause();
  expect(settings(form)).toEqual({ busy: false, asking: true });
  strategy.answer();
  await until(() => settings(form).question !== undefined);
  form.files.answer(true);
  expect(await editing).toBe(true);
});

it('waits for a database folder that is chosen while it waits for the query of a run of a database', async () => {
  const form = await made();
  void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin')]);
  form.draft.setSubjectSource('database');
  await form.draft.idle();
  const run = await search(form);
  const query = goes(disk(Q, 'share.fa'));
  removeAll(form, 'query');
  form.draft.addFiles('query', [query]);
  const editing = form.files.edit(run);
  await pause();
  const folder = goes(disk('TITLE all\nDBLIST a\n', 'all.nal', 'dbs/all.nal'));
  void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin'), folder]);
  query.answer();
  await pause();
  expect(settings(form)).toEqual({ busy: false, asking: true });
  folder.answer();
  // Another folder than that of the run: it is asked about.
  await until(() => settings(form).question !== undefined);
  expect(settings(form).question!.title).toBe('Replace the subject with that of Run 1?');
  form.files.answer(true);
  expect(await editing).toBe(true);
});

it('does not wait for a file that was taken out of the form while it read another one, also where a search is being started with it', async () => {
  const [query, subject] = [disk(Q, 'q-share.fa'), disk(S, 's-share.fa')];
  const form = await made();
  const run = await search(form);
  for (const [role, file] of [['query', query], ['subject', subject]] as const) {
    removeAll(form, role);
    form.draft.addFiles(role, [file]);
  }
  await form.draft.idle();
  [query, subject].forEach(goes);
  const editing = form.files.edit(run);
  // The search that is started keeps the sources of its files until it has ended.
  const started = form.draft.submit();
  await pause();
  expect(settings(form)).toEqual({ busy: false, asking: true });
  removeAll(form, 'subject');
  query.answer();
  await pause();
  expect(settings(form).asking).toBeUndefined();
  form.draft.cancelSubmit();
  await started;
  expect(await editing).toBe(true);
});

it('Cancel answers no question, and a press that has ended leaves nothing to cancel', async () => {
  const form = await made();
  const run = await search(form);
  removeAll(form, 'query');
  form.draft.addFiles('query', [fasta('new.fa', '>n\nCATGCATGCATG\n')]);
  await form.draft.idle();
  const editing = form.files.edit(run);
  await until(() => settings(form).question !== undefined);
  form.files.answer(true);
  expect(await editing).toBe(true);
  const before = settings(form);
  form.files.cancelEdit();
  await settle();
  expect(settings(form)).toBe(before);
});

it('the run of a printed version waits for its -conffile file until Cancel, which begins no other reading', async () => {
  const form = await made();
  const file = disk('[BLAST]\n', 'share.ini');
  form.draft.setExtra('-conffile share.ini');
  form.draft.setConffile(file);
  await form.draft.idle();
  const run = { ...(await search(form)), prints: 'version' as const };
  goes(file);
  const editing = form.files.edit(run);
  await pause();
  form.files.cancelEdit();
  expect(await editing).toBe(false);
  expect(settings(form)).toEqual({ busy: false });
});
