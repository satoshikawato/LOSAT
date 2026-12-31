// "Edit Search" (line WPUB, S15B): a run's program, options, threads, Job Title and inputs back in the form. The search that the
// form then starts reads the same bytes with the same options. What a run does not keep (a PSSM, an alignment, a database) stays
// where the form has it, and is asked for where it does not.
import { gzipSync } from 'node:zlib';
import { UnavailableError } from 'losat/ports';
import { describe, expect, it, vi } from 'vitest';
import { shellWords } from '../../src/domain/argv';
import type { ReplaceQuestion } from '../../src/application/search-settings';
import type { RunSnapshot } from '../../src/domain/run';
import { DiskFile } from './support/disk-file';
import { fasta, folderFile, settingsForm, type SettingsForm } from './support/settings-form';
import { settle, until } from './support/wait';

const Q = '>q1\nACGTACGTACGTACGTACGTACGTACGT\n';
const S = '>s1\nTTGGCCAATTGGCCAATTGGCCAATTGG\n';
const TWO = '>a\nACGTACGTAC\n>b\nGGCCGGCCGG\n';
const text = (bytes: Uint8Array) => new TextDecoder().decode(bytes);
const names = (form: SettingsForm, role: 'query' | 'subject') => form.sources(role).map((source) => source.name);
const message = (form: SettingsForm) => form.files.state.get().message;

async function searched(options?: Parameters<typeof settingsForm>[0]) {
  const form = settingsForm(options);
  form.draft.addFiles('query', [fasta('q.fasta', Q)]);
  form.draft.addFiles('subject', [fasta('s.fasta', S)]);
  form.draft.setField('-evalue', '1e-5');
  form.draft.setTitle('first');
  form.draft.setThreads(2);
  await form.draft.idle();
  const [run] = await form.search();
  return { form, run: run! };
}

/** Takes everything out of the role and gives it the files. */
function replace(form: SettingsForm, role: 'query' | 'subject', ...files: File[]): void {
  for (const source of form.sources(role)) form.draft.removeSource(role, source.key);
  form.draft.addFiles(role, files);
}

/** Chooses a folder with a database for the subject. */
const pick = (form: SettingsForm, folder: string, name: string, bytes = 'data') =>
  form.draft.setSubjectDatabaseFiles([folderFile(`${folder}/${name}.nin`, bytes)]);

/** "Edit Search" of a run in a form with an input that no run has searched, and "Replace": the question. */
async function editAndReplace(form: SettingsForm, run: RunSnapshot): Promise<string | undefined> {
  const editing = form.files.edit(run);
  const question = await asked(form);
  form.files.answer(true);
  expect(await editing).toBe(true);
  expect(form.files.state.get().question).toBeUndefined();
  return question.text;
}

/** The question of an "Edit Search" that is on its way. */
function asked(form: SettingsForm): Promise<ReplaceQuestion> {
  return new Promise((resolve) => {
    const stop = form.files.state.subscribe(({ question }) => {
      if (question === undefined) return;
      stop();
      resolve(question);
    });
  });
}

/** "Run LOSAT" starts no search, and says what it waits for. */
async function refused(form: SettingsForm): Promise<string> {
  await form.draft.idle();
  const { runs } = form.coordinator.state.get();
  const submitted = await form.draft.submit();
  expect(submitted.ok).toBe(false);
  expect(form.coordinator.state.get().runs).toEqual(runs);
  return submitted.ok ? '' : submitted.message;
}

/** The search that "Run LOSAT" starts is the run's. */
async function searchesAs(form: SettingsForm, run: RunSnapshot): Promise<void> {
  await form.draft.idle();
  expect(form.draft.readiness()).toBeUndefined();
  const [again, ...more] = await form.search();
  expect(more).toEqual([]);
  expect(again!.argv).toEqual(run.argv);
  expect(again!.database).toEqual(run.database);
}

describe('Edit Search of a run with FASTA', () => {
  it('gives the conditions back, and leaves the inputs that the form still has', async () => {
    const { form, run } = await searched();
    const keys = [form.sources('query')[0]!.key, form.sources('subject')[0]!.key];
    form.draft.setTitle('second');
    form.draft.setThreads('auto');
    form.draft.setField('-evalue', '3');
    form.draft.setExtra('-dbsize 5');
    form.draft.setRegion('query', { start: '2', stop: '9' });
    form.draft.setProgram('tblastx');
    await form.draft.idle();
    expect(await form.files.edit(run)).toBe(true);
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get()).toMatchObject({ program: 'blastn', title: 'first', threads: 2, extra: { blastn: '' } });
    expect([form.sources('query')[0]!.key, form.sources('subject')[0]!.key]).toEqual(keys);
    const [again] = await form.search();
    expect(again!.argv).toEqual(run.argv);
    expect(again!.title).toBe('first');
    expect([again!.query.sha256, again!.subject.sha256]).toEqual([run.query.sha256, run.subject.sha256]);
  });

  it('puts the bytes that the run read in the place of another input, under the name that the run shows', async () => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('q.fasta', '>q1\nACGTACGTACGTACGTACGTACGTAAAA\n'));
    replace(form, 'subject', fasta('t.fasta', '>t\nACGT\n'), fasta('u.fasta', '>u\nACGT\n'));
    form.draft.setMode('subject', 'separate');
    await form.draft.idle();
    await editAndReplace(form, run);
    expect(message(form)).toBeUndefined();
    expect([names(form, 'query'), names(form, 'subject')]).toEqual([['q.fasta'], ['s.fasta']]);
    expect(await form.sources('query')[0]!.file.text()).toBe(Q);
    const [again, ...more] = await form.search();
    expect(more).toEqual([]);
    expect(again!.argv).toEqual(run.argv);
    expect([again!.query.sha256, again!.subject.sha256]).toEqual([run.query.sha256, run.subject.sha256]);
  });

  it('asks for the FASTA that a session file only names, unless the form has it', async () => {
    const { form, run } = await searched();
    const named: RunSnapshot = { ...run, query: { ...run.query, bytes: new Uint8Array(), revisionIds: [], notHeld: { size: Q.length } } };
    const form2 = settingsForm();
    form2.draft.addFiles('query', [fasta('q.fasta', Q)]);
    await form2.files.edit(named);
    // The query is the run's by its SHA-256, and the subject comes from the run.
    expect(message(form2)).toBeUndefined();
    await searchesAs(form2, run);

    replace(form, 'query', fasta('other.fasta', TWO));
    await form.draft.idle();
    await form.search();
    await form.files.edit(named);
    expect(names(form, 'query')).toEqual([]);
    const waits = { kind: 'partial', text: 'Loaded Run 1. Choose the query q.fasta again.' };
    expect(message(form)).toMatchObject(waits);
    // The form searches FASTA for the query, but has none (SearchPanel tells the roles that have their input).
    form.files.given(['query'], []);
    expect(message(form)).toMatchObject(waits);
    replace(form, 'query', fasta('q.fasta', Q));
    form.files.given(['query'], []);
    expect(message(form)).toBeUndefined();
    await searchesAs(form, run);
  });

  it('gives the inputs back to a form that has none', async () => {
    const { form, run } = await searched();
    replace(form, 'query');
    replace(form, 'subject');
    form.draft.setSubjectSource('database');
    await form.draft.idle();
    expect(await form.files.edit(run)).toBe(true);
    expect(form.draft.state.get().subjectSource).toBe('fasta');
    expect([names(form, 'query'), names(form, 'subject')]).toEqual([['q.fasta'], ['s.fasta']]);
    expect(form.draft.readiness()).toBeUndefined();
  });

  it('keeps a pasted text that is still the same, and gives back one that was changed', async () => {
    const form = settingsForm();
    form.draft.setPaste('query', Q);
    form.draft.setPaste('subject', S);
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setPaste('subject', '>x\nACGT\n');
    await form.draft.idle();
    await editAndReplace(form, run!);
    expect(form.sources('query')[0]).toMatchObject({ origin: 'paste', status: 'ready' });
    expect(form.sources('subject')).toHaveLength(1);
    expect(names(form, 'subject')).toEqual([run!.subject.name]);
    expect(await form.sources('subject')[0]!.file.text()).toBe(S);
    const [again] = await form.search();
    expect(again!.subject.sha256).toBe(run!.subject.sha256);
  });

  it('leaves out the records that the run left out', async () => {
    const form = settingsForm();
    form.draft.addFiles('query', [fasta('two.fa', TWO)]);
    form.draft.addFiles('subject', [fasta('s.fasta', S)]);
    await form.draft.idle();
    form.draft.setIncluded('query', form.sources('query')[0]!.key, [0], false);
    await form.draft.idle();
    const [run] = await form.search();
    expect(text(run!.query.bytes)).toBe('>b\nGGCCGGCCGG\n');
    // The form still leaves the same record out: nothing changes.
    await form.files.edit(run!);
    expect(form.sources('query')[0]).toMatchObject({ name: 'two.fa', excluded: [0] });
    // It reads all of them now: the run's own records come, with no record to leave out.
    form.draft.setIncluded('query', form.sources('query')[0]!.key, [0], true);
    await form.draft.idle();
    await editAndReplace(form, run!);
    expect(form.sources('query')).toHaveLength(1);
    expect(form.sources('query')[0]).toMatchObject({ name: run!.query.name, excluded: [] });
    const [again] = await form.search();
    expect(again!.query.sha256).toBe(run!.query.sha256);
  });

  it('gives a compressed file back as the text that the run read, under the name without the suffix', async () => {
    const form = settingsForm();
    form.draft.addFiles('query', [new File([gzipSync(Q)], 'q.fa.gz')]);
    form.draft.addFiles('subject', [fasta('s.fasta', S)]);
    await form.draft.idle();
    const given = form.sources('query')[0]!;
    const [run] = await form.search();
    await form.files.edit(run!);
    expect(form.sources('query').map(({ key, file }) => [key, file.name])).toEqual([[given.key, 'q.fa.gz']]);
    replace(form, 'query', fasta('other.fa', '>o\nACGT\n'));
    await form.draft.idle();
    await editAndReplace(form, run!);
    expect(form.sources('query').map(({ file, status }) => [file.name, status])).toEqual([['q.fa', 'ready']]);
    const [again] = await form.search();
    expect(again!.query.sha256).toBe(run!.query.sha256);
  });

  it('gives one run of several separate searches its own input, and keeps all the files for a run of all of them', async () => {
    const form = settingsForm();
    form.draft.addFiles('query', [fasta('q.fasta', Q)]);
    form.draft.addFiles('subject', [fasta('s.fasta', S), fasta('t.fasta', '>t\nACGTACGT\n')]);
    form.draft.setMode('subject', 'combined');
    await form.draft.idle();
    const [together] = await form.search();
    form.draft.setMode('subject', 'separate');
    await form.draft.idle();
    const [first, second] = await form.search();
    expect([first!.subject.name, second!.subject.name]).toEqual(['s.fasta', 't.fasta']);

    // The run of both files: they are combined again.
    await form.files.edit(together!);
    expect(names(form, 'subject')).toEqual(['s.fasta', 't.fasta']);
    expect(form.draft.state.get().subject.mode).toBe('combined');
    const [again, ...more] = await form.search();
    expect(more).toEqual([]);
    expect(again!.subject.sha256).toBe(together!.subject.sha256);
    // The form would search both, one by one or together, and the second run searched t.fasta.
    for (const mode of ['separate', 'combined'] as const) {
      replace(form, 'subject', fasta('s.fasta', S), fasta('t.fasta', '>t\nACGTACGT\n'));
      form.draft.setMode('subject', mode);
      await form.draft.idle();
      expect(await form.files.edit(second!)).toBe(true);
      expect(names(form, 'subject')).toEqual(['t.fasta']);
      const runs = await form.search();
      expect(runs.map(({ subject }) => subject.sha256)).toEqual([second!.subject.sha256]);
    }
  });

  it('has only the input of a run of a group after a file was added to the group, and asks about that file', async () => {
    const form = settingsForm();
    form.draft.addFiles('query', [fasta('q.fasta', Q)]);
    form.draft.addFiles('subject', [fasta('s.fna', S), fasta('t.fna', '>t\nACGTACGT\n')]);
    form.draft.setMode('subject', 'separate');
    await form.draft.idle();
    const [, second] = await form.search();
    form.draft.addFiles('subject', [fasta('new.fna', TWO)]);
    await form.draft.idle();
    expect(await editAndReplace(form, second!)).toBe('The subject (new.fna) in the form has not been searched. This cannot be undone.');
    expect(names(form, 'subject')).toEqual(['t.fna']);
    expect(form.draft.runCount()).toBe(1);
    const [again, ...more] = await form.search();
    expect(more).toEqual([]);
    expect(again!.argv).toEqual(second!.argv);
    expect(again!.subject.sha256).toBe(second!.subject.sha256);
  });

  it('puts the subranges on the records of the input that it gives back, read as the options read it', async () => {
    const options = {
      validate: (argv: readonly string[]) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }) as const,
    };
    const form = settingsForm(options);
    form.draft.addFiles('query', [fasta('q.fasta', '>lcl|q1 a title\nACGTACGTACGTACGTACGT\n')]);
    form.draft.addFiles('subject', [fasta('s.fasta', S)]);
    form.draft.setExtra('-parse_deflines');
    await form.draft.idle();
    form.draft.setRegion('query', { start: '3', stop: '12' });
    form.draft.setRegion('subject', { start: '1', stop: '20' });
    await form.draft.idle();
    const [run] = await form.search();
    expect(run!.argv).toEqual(expect.arrayContaining(['-query_loc', '3-12', '-subject_loc', '1-20', '-parse_deflines']));
    for (const change of [
      () => form.draft.setExtra(''),
      () => replace(form, 'query', fasta('other.fa', S)),
      () => form.draft.setRegion('subject', undefined),
    ]) {
      change();
      await form.draft.idle();
      expect(await form.files.edit(run!)).toBe(true);
      expect(message(form)).toBeUndefined();
      const [again] = await form.search();
      expect(again!.argv).toEqual(run!.argv);
      expect(again!.query.sha256).toBe(run!.query.sha256);
    }
  });

  it('leaves a file that the user opens in the place of the input it gives back, without the subrange of the run', async () => {
    const { form } = await searched();
    form.draft.setRegion('query', { start: '3', stop: '12' });
    form.draft.setRegion('subject', { start: '1', stop: '20' });
    await form.draft.idle();
    const [run] = await form.search();
    replace(form, 'query');
    await form.draft.idle();
    // The form has the run's query, which is being read.
    const stop = form.draft.state.subscribe(() => {
      if (names(form, 'query')[0] !== 'q.fasta') return;
      stop();
      queueMicrotask(() => replace(form, 'query', fasta('mine.fa', '>m\nGGGGCCCCGGGGCCCCGGGG\n')));
    });
    expect(await form.files.edit(run!)).toBe(true);
    expect(message(form)).toMatchObject({ text: 'Loaded Run 2.', notApplied: ['-query_loc 3-12 (the query was changed meanwhile)'] });
    expect(names(form, 'query')).toEqual(['mine.fa']);
    expect([form.draft.region('query'), form.draft.region('subject')]).toEqual([undefined, { start: '1', stop: '20' }]);
  });

  it('keeps the words of Additional options as they were typed, also those that print the help', async () => {
    const { form } = await searched({
      validate: (argv) => (argv.includes('-help') ? { ok: true, dataLoaders: true, parseDeflines: false } : undefined),
      start: (argv) =>
        argv.includes('-help')
          ? { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: 'help', database: false } }
          : undefined,
    });
    form.draft.setExtra(`-outfmt "7 qseqid" -export_search_strategy 'a b.asn' -dbsize=100`);
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setExtra('-help');
    await form.draft.idle();
    const [help] = await form.search();
    form.draft.setExtra('');
    await form.files.edit(run!);
    expect(form.draft.state.get().extra.blastn).toBe(shellWords(['-outfmt', '7 qseqid', '-export_search_strategy', 'a b.asn', '-dbsize=100']));
    const before = names(form, 'query');
    await form.files.edit(help!);
    expect(form.draft.state.get().extra.blastn).toBe('-help');
    // It read no input, so the form keeps its own.
    expect(names(form, 'query')).toEqual(before);
    expect(message(form)).toBeUndefined();
  });

  it('takes away what would keep the run from being searched: a file that cannot be read, accessions that are not fetched', async () => {
    const { form, run } = await searched();
    form.draft.addFiles('query', [new File([new Uint8Array([0x1f, 0x8b, 8, 0, 1])], 'broken.fa.gz')]);
    form.draft.setPaste('subject', 'NC_000932.1\n');
    await form.draft.idle();
    expect(form.sources('query').map((source) => source.status)).toEqual(['ready', 'failed']);
    expect(form.draft.readiness()).toBeDefined();
    expect(await editAndReplace(form, run)).toBe(
      'The query (broken.fa.gz) and the subject (1 accession) in the form have not been searched. This cannot be undone.',
    );
    expect(form.draft.readiness()).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run.argv);
    expect([again!.query.sha256, again!.subject.sha256]).toEqual([run.query.sha256, run.subject.sha256]);
  });

  it("takes away a file after the one that the reader of the run ended with an error, which the run did not read", async () => {
    const form = settingsForm();
    form.draft.addFiles('query', [fasta('bad.fa', '>a\nACGTACGTACGT\n>b\n$$$$\n')]);
    form.draft.addFiles('subject', [fasta('s.fasta', S)]);
    await form.draft.idle();
    form.draft.setRegion('query', { start: '3', stop: '12' });
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.addFiles('query', [fasta('after.fa', TWO)]);
    await form.draft.idle();
    expect(await editAndReplace(form, run!)).toBe('The query (after.fa) in the form has not been searched. This cannot be undone.');
    expect(names(form, 'query')).toEqual(['bad.fa']);
    expect(message(form)).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);
    expect(again!.query.sha256).toBe(run!.query.sha256);
  });

  it('waits for an input that is still being read', async () => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('q.fasta', Q));
    expect(form.sources('query')[0]!.status).toBe('indexing');
    const { key } = form.sources('query')[0]!;
    await form.files.edit(run);
    expect(form.sources('query').map((source) => [source.key, source.status])).toEqual([[key, 'ready']]);
    expect(form.draft.readiness()).toBeUndefined();
  });

  it('starts the search that is on its way into the form when Run LOSAT is pressed', async () => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('other.fa', S));
    form.draft.setField('-evalue', '3');
    await form.draft.idle();
    // The form comes into view before it is filled.
    const [again] = await new Promise<readonly RunSnapshot[]>((resolve, reject) => {
      void form.files.edit(run, () => void form.search().then(resolve, reject));
    });
    expect(again!.argv).toEqual(run.argv);
    expect(again!.query.sha256).toBe(run.query.sha256);
  });

  it('leaves the search that Run LOSAT started while the inputs were compared as the form had it', async () => {
    const { form, run } = await searched();
    form.draft.setField('-evalue', '3');
    form.draft.setTitle('mine');
    await form.draft.idle();
    // The comparison reads the query, and ends while the engine still checks the options of the search.
    let compared!: () => void;
    let checked!: () => void;
    const comparing = new Promise<void>((resolve) => (compared = resolve));
    const checking = new Promise<void>((resolve) => (checked = resolve));
    const { buildRunInput } = form.data;
    form.data.buildRunInput = async (of) => {
      form.data.buildRunInput = buildRunInput;
      await comparing;
      return buildRunInput.call(form.data, of);
    };
    const { validate } = form.engine;
    form.engine.validate = async (...asked) => {
      await checking;
      return validate(...asked);
    };
    let shown!: () => void;
    const loading = new Promise<void>((resolve) => (shown = resolve));
    const editing = form.files.edit(run, shown);
    form.draft.setField('-evalue', '4');
    const mine = form.search();
    compared();
    await loading;
    checked();
    const [started] = await mine;
    expect(started).toMatchObject({ title: 'mine', argv: expect.arrayContaining(['-evalue', '4']) });
    expect(await editing).toBe(true);
    expect(form.draft.state.get()).toMatchObject({ title: 'first', values: { blastn: { '-evalue': '1e-5' } } });
    await searchesAs(form, run);
  });
});

describe('Edit Search of a run with a file that a run does not keep', () => {
  it('keeps the database that the form still has, with the filters of the run', async () => {
    const { form } = await searched();
    await pick(form, 'mydb', 'nt');
    const list = new File(['9606'], 'taxa.txt');
    form.draft.setDatabaseFilterFile('-taxidlist', list);
    form.draft.setDatabaseFilter('-db_soft_mask', '11');
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setDatabaseFilter('-db_soft_mask', '');
    form.draft.setSubjectSource('fasta');
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);
    expect(again!.database).toEqual(run!.database);
  });

  it('asks for the database that the form does not have, and lets another one go', async () => {
    const { form } = await searched();
    await pick(form, 'mydb', 'nt');
    form.draft.setDatabaseFilter('-taxids', '9606');
    await form.draft.idle();
    const [run] = await form.search();
    // Another folder, and a folder of the same name with other files.
    for (const other of [() => pick(form, 'other', 'nt'), () => pick(form, 'mydb', 'nt', 'other data')]) {
      await other();
      await form.draft.idle();
      expect(await editAndReplace(form, run!)).toMatch(/^The subject \(database (other|mydb)\/nt\) in the form has not been searched\./);
      expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 2. Choose the database mydb/nt again.', notApplied: [] });
      const { database, subjectSource } = form.draft.state.get();
      expect(subjectSource).toBe('database');
      expect(database.selected).toBeUndefined();
      expect(database.remembered).toEqual({ name: 'mydb/nt', folder: 'mydb' });
      expect(form.draft.readiness()).toBeDefined();
      expect(await refused(form)).toBe('Choose the folder again.');
    }
    // Chosen again, the search is the run's.
    await pick(form, 'mydb', 'nt');
    await form.draft.idle();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);
  });

  it('keeps the database that a makeblastdb run made, and names that run where the form does not have it', async () => {
    const { form } = await searched();
    const made = { kind: 'nucleotide', files: [new File(['data'], 'db.nin')], names: ['run7/db.nin'], runNumber: 7 } as const;
    await form.draft.useMadeDatabase(made);
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setSubjectSource('fasta');
    await form.files.edit(run!);
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get().database).toMatchObject({ selected: 'run7/db', madeBy: 7 });
    await pick(form, 'mydb', 'nt');
    await editAndReplace(form, run!);
    expect(message(form)!.text).toBe('Loaded Run 2. Choose the database run7/db (made by run 7) again.');
    expect(form.draft.state.get().database.selected).toBeUndefined();
    // No folder of the disk has it, so the form names none to choose, now or after a reload.
    expect(form.draft.state.get().database.remembered).toBeUndefined();
    expect(form.remembered.subject).toBeUndefined();
  });

  it('keeps the search strategy file of the run, and puts it back where the form has another', async () => {
    // The engine's words of a file that it is not given (run-start.spec.ts).
    const missing = 'Argument "import_search_strategy". File is not accessible:  `s.asn\'';
    const { form } = await searched({
      validate: (argv, file) => (argv.includes('-import_search_strategy') && file?.name !== 's.asn' ? { ok: false, message: missing } : undefined),
    });
    form.draft.setExtra('-import_search_strategy s.asn');
    form.draft.setStrategy(new File(['Blast4-request'], 'chosen.asn'));
    await form.draft.idle();
    const [run] = await form.search();
    expect(run!.strategy).toMatchObject({ name: 's.asn', fileName: 'chosen.asn' });
    form.draft.setExtra('');
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);
    expect(again!.strategy).toEqual(run!.strategy);
    // Another one, which no search has used, goes only after a question.
    form.draft.setStrategy(new File(['another strategy'], 'chosen.asn'));
    await form.draft.idle();
    expect(await editAndReplace(form, run!)).toBe('The search strategy file (chosen.asn) in the form has not been searched. This cannot be undone.');
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get().strategies.blastn?.name).toBe('chosen.asn');
    await searchesAs(form, run!);
  });

  it('keeps the registry file of the run, and asks for it where the form has another', async () => {
    const missing = 'Critical: (106.23) Registry file "my.ini" not found, aborting.';
    const { form } = await searched({
      validate: (argv, file) => {
        if (!argv.includes('-conffile')) return undefined;
        return file?.name === 'my.ini' ? { ok: true, dataLoaders: true, parseDeflines: false } : { ok: false, message: missing };
      },
      start: (argv) =>
        argv.includes('-conffile')
          ? { ok: true, start: { conffile: 'my.ini', logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }
          : undefined,
    });
    form.draft.setExtra('-conffile my.ini');
    form.draft.setConffile(new File(['[BLAST]\n'], 'chosen.ini'));
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setExtra('');
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);
    expect(again!.conffile).toEqual(run!.conffile);
    form.draft.setConffile(new File(['[NCBI]\nx=1\n'], 'chosen.ini'));
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toMatchObject({ kind: 'partial', notApplied: ['-conffile my.ini (choose the file chosen.ini)'] });
    expect(form.draft.state.get().extra.blastn).toBe('-conffile my.ini');
    expect(form.draft.state.get().conffiles.blastn).toBeUndefined();
    expect(await refused(form)).toBe(missing);
    form.draft.setConffile(new File(['[BLAST]\n'], 'chosen.ini'));
    await searchesAs(form, run!);
  });

  it('goes back from a database to the FASTA of the run', async () => {
    const { form, run } = await searched();
    await pick(form, 'mydb', 'nt');
    await form.draft.idle();
    await form.files.edit(run);
    expect(form.draft.state.get().subjectSource).toBe('fasta');
    const [again] = await form.search();
    expect(again!.argv).toEqual(run.argv);
  });

  it('keeps the PSSM that the form still has, and asks for one that it does not have', async () => {
    const form = settingsForm();
    form.draft.setProgram('psiblast');
    form.draft.addFiles('subject', [fasta('s.fasta', '>s\nMKVLAAGIVG\n')]);
    form.draft.setQuerySource('pssm');
    form.draft.setQueryFile(new File(['pssm 1'], 'my profile.asn'));
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setQuerySource('fasta');
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);

    // Of the same name and another size.
    form.draft.setQueryFile(new File(['another pssm'], 'my profile.asn'));
    await form.draft.idle();
    expect(await editAndReplace(form, run!)).toBe('The query (my profile.asn) in the form has not been searched. This cannot be undone.');
    expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 1. Choose the query file my profile.asn again.', notApplied: [] });
    expect(form.draft.state.get()).toMatchObject({ querySource: 'pssm', queryFile: {} });
    expect(form.draft.state.get().queryFile.file).toBeUndefined();
    expect(form.draft.readiness()).toBeDefined();
    expect(await refused(form)).toBe('Choose a PSSM checkpoint file (-in_pssm).');

    // Chosen, it is not asked for any more; the other role was not asked for.
    form.files.given(['subject'], []);
    expect(message(form)).toBeDefined();
    form.files.given(['query', 'subject'], []);
    expect(message(form)).toBeUndefined();
  });

  it('keeps an alignment with its master sequence', async () => {
    const form = settingsForm();
    form.draft.setProgram('psiblast');
    form.draft.addFiles('subject', [fasta('s.fasta', '>s\nMKVLAAGIVG\n')]);
    form.draft.setQuerySource('msa');
    form.draft.setQueryFile(new File(['msa'], 'family.aln'));
    form.draft.setIgnoreMsaMaster(true);
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setIgnoreMsaMaster(false);
    form.draft.setMsaMasterIdx('2');
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get().queryFile).toMatchObject({ ignoreMsaMaster: true, msaMasterIdx: '' });
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);
  });

  it('gives the counts file of the run back, and names a repeats database that the form does not have', async () => {
    const { form } = await searched();
    form.draft.setFile('-window_masker_db', new File(['counts'], 'my.obinary'));
    await form.draft.setFilteringDbFiles([folderFile('rep/rep.nin')]);
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setRepeats('off');
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run!.argv);

    // The option of the run is on, and "Run LOSAT" waits for its database.
    form.draft.setFilteringDbEnabled(false);
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 2.', notApplied: ['-filtering_db rep/rep (choose the database)'] });
    expect(form.draft.state.get().filteringDb).toEqual({ remembered: { name: 'rep/rep', folder: 'rep' } });
    expect(form.remembered.filtering).toEqual({ name: 'rep/rep', folder: 'rep' });
    expect(form.draft.readiness()).toBeDefined();
    expect(await refused(form)).toBe('Choose the folder again.');
    await form.draft.setFilteringDbFiles([folderFile('rep/rep.nin')]);
    await searchesAs(form, run!);

    // Or the box is cleared: a search without the option.
    form.draft.setFilteringDbEnabled(false);
    await form.files.edit(run!);
    form.draft.setFilteringDbEnabled(false);
    await form.draft.idle();
    expect(form.draft.readiness()).toBeUndefined();
    expect((await form.search())[0]!.argv).not.toContain('-filtering_db');
  });

  it('keeps the counts file of the form that is the one that a run of a session file names', async () => {
    const { form } = await searched();
    const counts = new File(['counts'], 'my.obinary', { lastModified: 5 });
    form.draft.setFile('-window_masker_db', counts);
    await form.draft.idle();
    const [run] = await form.search();
    const { file, ...windowMasker } = run!.windowMasker!;
    expect(file).toBe(counts);
    await form.files.edit({ ...run!, windowMasker });
    expect(message(form)).toBeUndefined();
    form.draft.setFile('-window_masker_db', undefined);
    await form.files.edit({ ...run!, windowMasker });
    expect(message(form)).toMatchObject({ kind: 'partial' });
    expect(form.draft.state.get().files.blastn['-window_masker_db']).toBeUndefined();
  });

  it('waits for the repeats database of a makeblastdb run without naming a folder of the disk', async () => {
    const { form } = await searched();
    form.draft.setFilteringDbEnabled(true);
    await form.draft.setFilteringDbFiles([folderFile('rep/rep.nin')]);
    await form.draft.idle();
    const [run] = await form.search();
    const made = { ...run!, filteringDb: { ...run!.filteringDb!, madeBy: 7 } } as RunSnapshot;
    form.draft.setFilteringDbEnabled(false);
    await form.files.edit(made);
    expect(form.draft.state.get().filteringDb.remembered).toBeUndefined();
    expect(form.draft.state.get().values.blastn['-filtering_db']).toBe(true);
    expect(await refused(form)).toBe('Choose a repeats database folder or files.');
  });

  it('waits for a filter list file that the form does not have, until it is chosen or removed', async () => {
    const { form } = await searched();
    await pick(form, 'mydb', 'nt');
    const list = new File(['9606'], 'taxa.txt');
    form.draft.setDatabaseFilterFile('-taxidlist', list);
    form.draft.setDatabaseFilter('-db_soft_mask', '11');
    await form.draft.idle();
    const [run] = await form.search();
    const { filterFilesAsked: none } = form.draft.state.get().database;
    expect(none ?? {}).toEqual({});
    const editAgain = async (): Promise<void> => {
      form.draft.setDatabaseFilterFile('-taxidlist', new File(['9598'], 'taxa.txt'));
      await form.draft.idle();
      expect(await form.files.edit(run!)).toBe(true);
      expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 2.', notApplied: ['-taxidlist taxa.txt (choose the file)'] });
      form.files.given([], ['-seqidlist']);
      expect(message(form)).toBeDefined();
      expect(form.draft.state.get().database).toMatchObject({ filterFiles: {}, filterFilesAsked: { '-taxidlist': 'taxa.txt' } });
      expect(form.draft.readiness()).toBe('Choose the file taxa.txt again (-taxidlist).');
      expect(await refused(form)).toBe('Choose the file taxa.txt again (-taxidlist).');
    };
    await editAgain();
    // The settings that are saved meanwhile say that the file is not in them.
    form.files.save();
    expect(message(form)).toMatchObject({ kind: 'partial', notApplied: ['-taxidlist taxa.txt (no file chosen)'], saved: true });
    // Another choice of the database keeps the question, and a search of the form's FASTA does not wait.
    await pick(form, 'mydb', 'nt');
    await form.draft.idle();
    expect(form.draft.readiness()).toBe('Choose the file taxa.txt again (-taxidlist).');
    form.draft.setSubjectSource('fasta');
    await form.draft.idle();
    expect(form.draft.readiness()).toBeUndefined();
    form.draft.setSubjectSource('database');
    form.draft.setDatabaseFilterFile('-taxidlist', list);
    await searchesAs(form, run!);

    // "Remove" lets the file go: a search of the whole database.
    await editAgain();
    form.draft.setDatabaseFilterFile('-taxidlist', undefined);
    await form.draft.idle();
    expect(form.draft.readiness()).toBeUndefined();
    const [whole] = await form.search();
    expect(whole!.argv).not.toContain('-taxidlist');
    expect(whole!.argv).toEqual(expect.arrayContaining(['-db_soft_mask', '11']));

    // The next run of "Edit Search" that has no such file asks for none.
    await editAgain();
    expect(await form.files.edit(whole!)).toBe(true);
    expect(message(form)).toBeUndefined();
    await searchesAs(form, whole!);
  });

  it('does not wait for a list file of an option that the program does not have', async () => {
    const form = settingsForm();
    form.draft.setProgram('blastp');
    form.draft.addFiles('query', [fasta('q.fasta', '>q\nMKVLAAGIVG\n')]);
    await form.draft.setSubjectDatabaseFiles([folderFile('mydb/nr.pin'), folderFile('mydb/nt.nin')]);
    form.draft.setDatabaseFilterFile('-negative_ipglist', new File(['1'], 'ipg.txt'));
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setDatabaseFilterFile('-negative_ipglist', undefined);
    await form.draft.idle();
    await form.files.edit(run!);
    expect(await refused(form)).toBe('Choose the file ipg.txt again (-negative_ipglist).');
    form.draft.setProgram('blastn');
    await form.draft.idle();
    form.draft.selectSubjectDatabase('mydb/nt');
    await form.draft.idle();
    expect(form.draft.readiness()).toBeUndefined();
    form.files.save();
    expect(message(form)).toBeUndefined();
  });
});

describe('the question of Edit Search', () => {
  const PASTED = '>new\nTTTTACGTACGT\n';

  it('leaves everything as it is on Cancel, and loads the run on Replace', async () => {
    const { form, run } = await searched();
    form.draft.setProgram('tblastx');
    replace(form, 'query');
    form.draft.setPaste('query', PASTED);
    form.draft.setTitle('not started');
    form.draft.setField('-evalue', '3');
    await form.files.load(new File(['no settings'], 'mine.json'));
    await form.draft.idle();
    const [draft, files] = [form.draft.state.get(), form.files.state.get()];
    let shown = 0;
    const editing = form.files.edit(run, () => shown++);
    expect(await asked(form)).toEqual({
      title: 'Replace the query with that of Run 1?',
      text: 'The query (1 pasted sequence) in the form has not been searched. This cannot be undone.',
    });
    // One question at a time.
    expect(await form.files.edit(run)).toBe(false);
    expect(shown).toBe(0);
    form.files.answer(false);
    expect(await editing).toBe(false);
    await form.draft.idle();
    expect(shown).toBe(0);
    expect(form.draft.state.get()).toBe(draft);
    expect(form.files.state.get()).toEqual(files);

    const again = form.files.edit(run, () => shown++);
    await asked(form);
    form.files.answer(true);
    expect(await again).toBe(true);
    expect(shown).toBe(1);
    expect(form.draft.state.get()).toMatchObject({ program: 'blastn', title: 'first' });
    expect(names(form, 'query')).toEqual(['q.fasta']);
  });

  it('stays until it is answered where the database that an earlier message asks for arrives meanwhile', async () => {
    const { form, run } = await searched();
    await pick(form, 'mydb', 'nt');
    await form.draft.idle();
    const [withDatabase] = await form.search();
    form.draft.clearSubjectDatabase();
    await form.files.edit(withDatabase!);
    expect(message(form)?.text).toBe('Loaded Run 2. Choose the database mydb/nt again.');
    form.draft.setPaste('query', PASTED);
    const editing = form.files.edit(run);
    const question = await asked(form);
    form.files.given(['subject'], []);
    expect(message(form)).toBeUndefined();
    expect(form.files.state.get().question).toEqual(question);
    form.files.answer(false);
    expect(await editing).toBe(false);
    expect(form.files.state.get()).toEqual({ busy: false });
    // The next press asks again.
    expect(await editAndReplace(form, run)).toBe(question.text);
  });

  it('names what no run has searched, and nothing else', async () => {
    const { form, run } = await searched();
    const text = async (): Promise<string> => {
      await form.draft.idle();
      const editing = form.files.edit(run);
      const question = await asked(form);
      form.files.answer(false);
      await editing;
      return question.text;
    };
    // A second file beside the one that was searched.
    form.draft.addFiles('query', [fasta('more.fa', TWO)]);
    expect(await text()).toBe('The query (more.fa) in the form has not been searched. This cannot be undone.');
    form.draft.setPaste('query', TWO);
    expect(await text()).toBe('The query (2 pasted sequences and more.fa) in the form has not been searched. This cannot be undone.');
    form.draft.addFiles('query', [fasta('b.fa', TWO), fasta('c.fa', TWO), fasta('d.fa', TWO)]);
    form.draft.setPaste('query', 'NC_000932.1\nNC_000933.1\n');
    form.draft.setPaste('subject', 'ACGTACGT');
    expect(await text()).toBe(
      'The query (2 accessions, more.fa, b.fa and 2 more) and the subject (1 pasted sequence) in the form have not been searched. This cannot be undone.',
    );
    // An input that the form keeps under another source is there too.
    replace(form, 'query', fasta('q.fasta', Q));
    form.draft.setPaste('query', '');
    form.draft.setSubjectSource('database');
    expect(await text()).toBe('The subject (1 pasted sequence) in the form has not been searched. This cannot be undone.');
  });

  it.each<[string, (form: SettingsForm) => void]>([
    ['nothing in the form', (form) => (replace(form, 'query'), replace(form, 'subject'))],
    ['blank lines', (form) => (replace(form, 'query'), form.draft.setPaste('query', ' \n\n'))],
    ['the inputs of the run under a program that reads them with another reader', (form) => form.draft.setProgram('blastp')],
    ['the same text in another place', (form) => (replace(form, 'query'), replace(form, 'subject', fasta('again.fa', Q)), form.draft.setPaste('query', S))],
  ])('is not asked for %s', async (_, change) => {
    const { form, run } = await searched();
    // The run is not the one whose inputs the form has.
    replace(form, 'query', fasta('two.fa', TWO));
    replace(form, 'subject', fasta('two.fa', TWO));
    await form.draft.idle();
    const [second] = await form.search();
    await form.files.edit(run);
    change(form);
    await form.draft.idle();
    expect(await form.files.edit(second!)).toBe(true);
    expect(await form.sources('query')[0]!.file.text()).toBe(TWO);
  });

  it.each<[string, (form: SettingsForm) => void]>([
    ['that is still being read', (form) => replace(form, 'query', fasta('q.fasta', Q))],
    [
      'while the inputs are compared',
      (form) => {
        const { buildRunInput } = form.data;
        form.data.buildRunInput = (of) => {
          form.data.buildRunInput = buildRunInput;
          replace(form, 'query', fasta('q.fasta', Q));
          return buildRunInput.call(form.data, of);
        };
      },
    ],
  ])('is not asked for a file opened again %s', async (_, open) => {
    const { form } = await searched();
    replace(form, 'query', fasta('two.fa', TWO));
    await form.draft.idle();
    const [second] = await form.search();
    open(form);
    expect(await form.files.edit(second!)).toBe(true);
    expect(names(form, 'query')).toEqual(['two.fa']);
  });

  it('is not asked for inputs that were searched together, one by one, or with records left out', async () => {
    const { form, run } = await searched();
    const change = async (...changes: ReadonlyArray<() => void>) => {
      for (const make of changes) make();
      await form.draft.idle();
    };
    await change(() => replace(form, 'subject', fasta('two.fa', TWO), new File([gzipSync('>z\nGGGGCCCC\n')], 'z.fa.gz')));
    await form.search();
    await change(() => form.draft.setMode('subject', 'separate'));
    expect(await form.files.edit(run)).toBe(true);
    expect(names(form, 'subject')).toEqual(['s.fasta']);

    // The compressed file opened again, and a file of which a record is left out: no run read them as they are now.
    await change(() => replace(form, 'subject', new File([gzipSync('>z\nGGGGCCCC\n')], 'z.fa.gz')));
    const [alone] = await form.search();
    expect(alone!.subject.records.count).toBe(1);
    await change(
      () => replace(form, 'subject', new File([gzipSync('>z\nGGGGCCCC\n')], 'z.fa.gz'), fasta('three.fa', `${TWO}>c\nAAAACCCC\n`)),
      () => form.draft.setMode('subject', 'separate'),
    );
    await change(() => form.draft.setIncluded('subject', form.sources('subject')[1]!.key, [1], false));
    expect(await form.search()).toHaveLength(2);
    expect(await form.files.edit(run)).toBe(true);
    expect(names(form, 'subject')).toEqual(['s.fasta']);
  });

  it('is not asked for a database or a query file that was searched', async () => {
    const { form, run } = await searched();
    const runs: RunSnapshot[] = [];
    for (const folder of ['one', 'another']) {
      await pick(form, folder, 'nt', folder);
      await form.draft.idle();
      runs.push(...(await form.search()));
    }
    expect(await form.files.edit(runs[0]!)).toBe(true);
    expect(message(form)!.text).toBe('Loaded Run 2. Choose the database one/nt again.');
    // The run with FASTA leaves the database that the form holds.
    await pick(form, 'third', 'nt', 'third');
    expect(await form.files.edit(run)).toBe(true);
    expect(form.draft.state.get().database.selected).toBe('third/nt');
  });

  /** A file that changed on the disk after it was opened: the browser reads no byte of it any more. */
  function changedOnDisk(form: SettingsForm, role: 'query' | 'subject'): void {
    const { sourceId } = form.sources(role)[0]!;
    const { previewSource, buildRunInput, reviseDataset } = form.data;
    const gone = new Error('The requested file could not be read');
    const ids = new Set([form.sources(role)[0]!.base!.revisionId]);
    form.data.previewSource = (id, bytes) => (id === sourceId ? Promise.reject(gone) : previewSource.call(form.data, id, bytes));
    form.data.buildRunInput = (of) => (of.some((id) => ids.has(id)) ? Promise.reject(gone) : buildRunInput.call(form.data, of));
    form.data.reviseDataset = async (id, excluded) => {
      const revision = await reviseDataset.call(form.data, id, excluded);
      if (ids.has(id)) ids.add(revision.revisionId);
      return revision;
    };
  }

  /** A file that changed on the disk after it was opened, in a browser that reads it as it is now (Firefox). */
  function readsAs(form: SettingsForm, role: 'query' | 'subject', now: string): void {
    const { sources } = form.data as unknown as { readonly sources: Map<string, { readonly text: { file: File } }> };
    const { sourceId, name } = form.sources(role)[0]!;
    sources.get(sourceId!)!.text.file = fasta(name, now);
  }

  it('gives the run its own bytes back where a file of the form that was searched cannot be read any more', async () => {
    const { form, run } = await searched();
    // The same name, ID and length as the query of Run 1.
    replace(form, 'query', fasta('q.fasta', '>q1\nACGTACGTACGTACGTACGTACGTAAAA\n'));
    form.draft.setTitle('second');
    await form.draft.idle();
    const [second] = await form.search();
    changedOnDisk(form, 'query');
    // Run 1 read another text, and Run 2 the file itself, which the search that the form starts could not read.
    for (const of of [run, second!]) {
      expect(await form.files.edit(of)).toBe(true);
      expect(message(form)).toBeUndefined();
      const [again] = await form.search();
      expect(again!.argv).toEqual(of.argv);
      expect(again!.title).toBe(of.title);
      expect(again!.query.sha256).toBe(of.query.sha256);
    }
  });

  it('gives the run its own query back where the browser reads a file that changed on the disk as it is now', async () => {
    const { form, run } = await searched();
    // The same name, ID and length as the query of Run 1.
    replace(form, 'query', fasta('q.fasta', '>q1\nACGTACGTACGTACGTACGTACGTAAAA\n'));
    form.draft.setTitle('second');
    await form.draft.idle();
    const [second] = await form.search();
    // The edit is undone. Firefox does not refuse a file that changed after it was opened: LOSAT tells it by its bytes, and the
    // form gets those of the run, as its options can make the form read its files again.
    readsAs(form, 'query', Q);
    const { key } = form.sources('query')[0]!;
    for (const of of [second!, run]) {
      expect(await form.files.edit(of)).toBe(true);
      expect(message(form)).toBeUndefined();
      const kept = form.sources('query').map((source) => source.key === key);
      const [again] = await form.search();
      expect(again!.title).toBe(of.title);
      expect(text(again!.query.bytes)).toBe(text(of.query.bytes));
      expect(kept).toEqual([false]);
    }
  });

  it('gives the run its own query back where records were added at the end of a file with a record left out', async () => {
    const { form } = await searched();
    const file = new DiskFile('>q1\nACGTACGTACGTACGTACGTACGTAAAA\n>q2\nACGT\n', 'q.fasta');
    replace(form, 'query', file);
    await form.draft.idle();
    const { key } = form.sources('query')[0]!;
    form.draft.setIncluded('query', key, [1], false);
    await form.draft.idle();
    const [second] = await form.search();
    // The records that the run searched are read as they were, in parts that a browser cuts at the size of the choice (DiskFile).
    vi.spyOn(file, 'arrayBuffer').mockImplementation(() => file.slice(0, file.size).arrayBuffer());
    file.now = `${file.now as string}>q3\nACGT\n`;
    expect(await form.files.edit(second!)).toBe(true);
    expect(form.sources('query').map((source) => source.key === key)).toEqual([false]);
    const [again] = await form.search();
    expect(again!.query.sha256).toBe(second!.query.sha256);
  });

  it('gives a file that the run read and that cannot be read any more back from the run', async () => {
    const { form, run } = await searched();
    changedOnDisk(form, 'query');
    const { key } = form.sources('query')[0]!;
    expect(await form.files.edit(run)).toBe(true);
    expect(form.sources('query')[0]).toMatchObject({ name: 'q.fasta', status: 'ready' });
    expect(form.sources('query')[0]!.key).not.toBe(key);
    const [again] = await form.search();
    expect(again!.query.sha256).toBe(run.query.sha256);
  });

  it('is asked for a file that cannot be read any more and that no run has searched', async () => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('other.fasta', '>o\nACGTACGTACGTACGTACGTACGTACGT\n'));
    await form.draft.idle();
    changedOnDisk(form, 'query');
    expect(await editAndReplace(form, run)).toBe('The query (other.fasta) in the form has not been searched. This cannot be undone.');
    expect(message(form)).toBeUndefined();
    expect(names(form, 'query')).toEqual(['q.fasta']);
  });

  it('is not taken for the empty input of a run where the form leaves every record out', async () => {
    const { form } = await searched();
    replace(form, 'query', fasta('empty.fasta', ''));
    await form.draft.idle();
    const [run] = await form.search();
    replace(form, 'query', fasta('q.fasta', Q));
    await form.draft.idle();
    const [source] = form.sources('query');
    form.draft.setIncluded('query', source!.key, Array.from({ length: source!.base!.records.count }, (_, i) => i), false);
    await form.draft.idle();
    await form.files.edit(run!);
    expect(names(form, 'query')).toEqual(['empty.fasta']);
  });

  it.each<[string, readonly string[]]>([
    ['the first', ['a.fasta', 'b.fasta']],
    ['the last', ['b.fasta', 'a.fasta']],
  ])('is not asked for two files that were searched together with every record of %s left out', async (_, order) => {
    const { form } = await searched();
    replace(form, 'query', ...order.map((name) => fasta(name, name === 'a.fasta' ? '>a\nACGTACGTACGTACGTACGTACGTAAAA\n' : Q)));
    form.draft.setMode('query', 'combined');
    await form.draft.idle();
    const left = form.sources('query').find(({ name }) => name === 'a.fasta')!;
    form.draft.setIncluded('query', left.key, [0], false);
    await form.draft.idle();
    const [run] = await form.search();
    const sources = form.sources('query');
    let questions = 0;
    const stop = form.files.state.subscribe(({ question }) => {
      if (question === undefined) return;
      questions += 1;
      queueMicrotask(() => form.files.answer(true));
    });
    expect(await form.files.edit(run!)).toBe(true);
    stop();
    expect(questions).toBe(0);
    expect(message(form)).toBeUndefined();
    expect(form.sources('query')).toEqual(sources);
    expect((await form.search())[0]!.query.sha256).toBe(run!.query.sha256);
  });

  it('leaves the form as it is where a part of LOSAT fails while the inputs are compared, and says so until LOSAT answers', async () => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('q.fasta', '>q1\nACGTACGTACGTACGTACGTACGTAAAA\n'));
    form.draft.setTitle('second');
    await form.draft.idle();
    const before = form.draft.state.get();
    const buildRunInput = form.data.buildRunInput;
    form.data.buildRunInput = () => Promise.reject(new UnavailableError('the worker stopped'));
    let shown = 0;
    expect(await form.files.edit(run, () => shown++)).toBe(false);
    expect(shown).toBe(1);
    const said = { kind: 'error', from: 'run', text: 'the worker stopped. Reload the page.', notApplied: [], unavailable: true };
    expect(message(form)).toEqual(said);
    // As after Run LOSAT, the form's check is what LOSAT is asked again; nothing else of the form changed.
    const { validation, unavailable, ...now } = form.draft.state.get();
    const { validation: checked, unavailable: none, ...was } = before;
    expect([validation, unavailable, checked.state, none]).toEqual([
      { state: 'unavailable', message: 'the worker stopped' },
      { check: { message: 'the worker stopped', asked: false } },
      'ok',
      undefined,
    ]);
    expect(now).toEqual(was);
    // The form changes, and LOSAT does not answer yet: the message stays.
    form.draft.setTitle('third');
    expect(message(form)).toEqual(said);

    form.data.buildRunInput = buildRunInput;
    await form.draft.askAgain();
    expect(form.draft.state.get().unavailable).toBeUndefined();
    expect(message(form)).toBeUndefined();
  });

  it('leaves the form as it is where the program of the run cannot be described', async () => {
    const { form, run } = await searched();
    form.draft.setProgram('tblastx');
    replace(form, 'query', fasta('two.fa', TWO));
    await form.draft.idle();
    await form.search();
    const inputs = await form.draft.inputsFor(run, [run], new AbortController().signal);
    const before = form.draft.state.get();
    const settings = { program: 'blastp', options: [], threads: 1 } as const;
    form.engine.describe = () => Promise.reject(new Error('no answer'));
    await expect(form.draft.applySettings(settings, { maxThreads: 8, downloading: () => undefined, run, inputs })).rejects.toThrow('no answer');
    expect(form.draft.state.get()).toMatchObject({ program: 'tblastx', title: before.title });
    expect(names(form, 'query')).toEqual(['two.fa']);
  });

  /** The file, whose reading ends at `answer`. */
  const held = <T extends File>(file: T): { readonly file: T; readonly answer: () => void } => {
    const read = file.arrayBuffer.bind(file);
    let answer!: () => void;
    const gate = new Promise<void>((resolve) => (answer = resolve));
    Object.defineProperty(file, 'arrayBuffer', { value: () => gate.then(read) });
    return { file, answer };
  };
  const folder = (form: SettingsForm) => {
    const { file, answer } = held(folderFile('dbs/all.nal', 'TITLE all\nDBLIST a\n'));
    void form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin'), file]);
    return answer;
  };
  const strategy = (form: SettingsForm) => {
    const { file, answer } = held(new File(['x'], 's.ss'));
    form.draft.setStrategy(file);
    return answer;
  };

  it.each([
    ['a database folder', folder],
    ['a search strategy file whose option is not in the words', strategy],
    [
      'the search strategy file of another program',
      (form: SettingsForm) => {
        form.draft.setProgram('tblastx');
        const answer = strategy(form);
        form.draft.setProgram('blastn');
        return answer;
      },
    ],
  ] as const)('takes the run where %s, which the run does not replace, is read while the question is open', async (_name, choose) => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('two.fa', TWO));
    await form.draft.idle();
    const answer = choose(form);
    form.draft.setSubjectSource('fasta');
    const editing = form.files.edit(run);
    await asked(form);
    const before = form.draft.state.get();
    answer();
    await until(() => form.draft.state.get().database !== before.database || form.draft.state.get().strategies !== before.strategies);
    form.files.answer(true);
    expect([await editing, message(form)?.text]).toEqual([true, undefined]);
    expect(names(form, 'query')).toEqual(['q.fasta']);
  });

  it('takes a run of a database where a search strategy file that names another one of the folder is read while the question is open', async () => {
    const form = settingsForm({
      start: (argv) => ({ ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: argv.includes('-db') } }),
      validate: () => ({ ok: true, dataLoaders: true, parseDeflines: false }),
    });
    form.engine.strategyInputs = (async () => ({ ok: true, inputs: { program: 'blastn', database: 'dbs/b' } })) as never;
    form.draft.setPaste('query', PASTED);
    void form.draft.setSubjectDatabaseFiles(['a', 'b'].flatMap((db) => ['nin', 'nhr', 'nsq'].map((ending) => folderFile(`dbs/${db}.${ending}`))));
    form.draft.setSubjectSource('database');
    await form.draft.idle();
    const [run] = await form.search();
    const { file, answer } = held(new File(['x'], 's.ss'));
    form.draft.setExtra('-import_search_strategy s.ss');
    form.draft.setStrategy(file);
    await settle();
    const editing = form.files.edit(run!);
    await asked(form);
    const selected = () => form.draft.state.get().database.selected;
    expect(selected()).toBe('dbs/a');
    answer();
    await until(() => selected() === 'dbs/b');
    form.files.answer(true);
    expect([await editing, message(form)?.text, selected()]).toEqual([true, undefined, 'dbs/a']);
  });

  it('leaves the form as it is where the user selected another database while the question was open', async () => {
    const form = settingsForm();
    form.draft.setPaste('query', PASTED);
    void form.draft.setSubjectDatabaseFiles(['a', 'b'].flatMap((db) => ['nin', 'nhr', 'nsq'].map((ending) => folderFile(`dbs/${db}.${ending}`))));
    form.draft.setSubjectSource('database');
    await form.draft.idle();
    const [run] = await form.search();
    form.draft.setPaste('query', `${PASTED}>new\nACGTTTTTACGT\n`);
    await form.draft.idle();
    const editing = form.files.edit(run!);
    await asked(form);
    form.draft.selectSubjectDatabase('dbs/b');
    form.files.answer(true);
    expect(await editing).toBe(false);
    expect(form.draft.state.get().database.selected).toBe('dbs/b');
  });

  it.each([
    ['another search strategy file', strategy, (form: SettingsForm) => form.draft.setStrategy(new File(['y'], 't.ss'))],
    ['another subject', () => () => undefined, (form: SettingsForm) => replace(form, 'subject', fasta('two.fa', TWO))],
  ] as const)('leaves the form as it is where %s was chosen while the question was open', async (_name, choose, change) => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('two.fa', TWO));
    await form.draft.idle();
    choose(form)();
    await form.draft.idle();
    const editing = form.files.edit(run);
    await asked(form);
    change(form);
    form.files.answer(true);
    expect(await editing).toBe(false);
    expect(message(form)!.text).toBe('Run 1 was not loaded: the query, the subject or the search strategy file in the form changed meanwhile');
  });

  it('leaves the form as it is where its inputs changed while the question was open', async () => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('two.fa', TWO));
    form.draft.setField('-evalue', '3');
    await form.draft.idle();
    const editing = form.files.edit(run);
    await asked(form);
    form.draft.setPaste('query', PASTED);
    form.files.answer(true);
    expect(await editing).toBe(false);
    expect(message(form)!.text).toBe('Run 1 was not loaded: the query, the subject or the search strategy file in the form changed meanwhile');
    await form.draft.idle();
    expect(names(form, 'query')).toEqual(['query.fa', 'two.fa']);
    expect(form.draft.state.get().values.blastn['-evalue']).toBe('3');
  });

  it('asks about the records of a pasted text that no run has searched, also those that are left out', async () => {
    const { form, run } = await searched();
    const paste = async (...left: number[]) => {
      replace(form, 'query');
      form.draft.setPaste('query', `${TWO}>c\nTTTTACGT\n`);
      await form.draft.idle();
      form.draft.setIncluded('query', 'paste', left, false);
      await form.draft.idle();
    };
    await paste(1, 2);
    await form.search();
    expect(await editAndReplace(form, run)).toBe('The query (2 pasted sequences) in the form has not been searched. This cannot be undone.');
    await paste(0, 1);
    await form.search();
    expect(await editAndReplace(form, run)).toBe('The query (1 pasted sequence) in the form has not been searched. This cannot be undone.');
    // Every record has been in a run by now, in one or another.
    await paste(0, 2);
    await form.search();
    await paste();
    expect(await form.files.edit(run)).toBe(true);
    expect(names(form, 'query')).toEqual(['q.fasta']);
  });

  it('reads no file whose records have other lengths than those of the runs', async () => {
    const { form, run } = await searched();
    replace(form, 'query', fasta('other.fa', '>o\nACGTACGTACGTACGTACGTACGTACG\n'));
    await form.draft.idle();
    let reads = 0;
    const { buildRunInput } = form.data;
    // The subject is the run's, which is read to see it.
    const query = form.sources('query')[0]!.base!.revisionId;
    form.data.buildRunInput = (ids) => ((reads += ids.includes(query) ? 1 : 0), buildRunInput.call(form.data, ids));
    const editing = form.files.edit(run);
    await asked(form);
    expect(reads).toBe(0);
    form.files.answer(false);
    await editing;
  });
});
