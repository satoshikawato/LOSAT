// "Edit Search" (line WPUB, S15B): a run's program, options, threads, Job Title and inputs back in the form. The search that the
// form then starts reads the same bytes with the same options. What a run does not keep (a PSSM, an alignment, a database) stays
// where the form has it, and is asked for where it does not.
import { gzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { shellWords } from '../../src/domain/argv';
import { fasta, folderFile, settingsForm, type SettingsForm } from './support/settings-form';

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
    expect(await form.files.edit(run)).toBe(true);
    expect(message(form)).toBeUndefined();
    expect([names(form, 'query'), names(form, 'subject')]).toEqual([['q.fasta'], ['s.fasta']]);
    expect(await form.sources('query')[0]!.file.text()).toBe(Q);
    const [again, ...more] = await form.search();
    expect(more).toEqual([]);
    expect(again!.argv).toEqual(run.argv);
    expect([again!.query.sha256, again!.subject.sha256]).toEqual([run.query.sha256, run.subject.sha256]);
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
    await form.files.edit(run!);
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
    await form.files.edit(run!);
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
    replace(form, 'query', fasta('other.fa', S));
    await form.draft.idle();
    await form.files.edit(run!);
    expect(form.sources('query').map(({ file, status }) => [file.name, status])).toEqual([['q.fa', 'ready']]);
    const [again] = await form.search();
    expect(again!.query.sha256).toBe(run!.query.sha256);
  });

  it('gives one run of several separate searches its own input, and all the files again to a run of all of them', async () => {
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

    // The form still searches t.fasta by itself: it stays as it is, with the others of the group.
    await form.files.edit(second!);
    expect(names(form, 'subject')).toEqual(['s.fasta', 't.fasta']);
    expect(form.draft.state.get().subject.mode).toBe('separate');
    // The run of both files: they are combined again.
    await form.files.edit(together!);
    expect(names(form, 'subject')).toEqual(['s.fasta', 't.fasta']);
    expect(form.draft.state.get().subject.mode).toBe('combined');
    const [again, ...more] = await form.search();
    expect(more).toEqual([]);
    expect(again!.subject.sha256).toBe(together!.subject.sha256);
    // The form searches both together now, which is not what the second run searched.
    await form.files.edit(second!);
    expect(names(form, 'subject')).toEqual(['t.fasta']);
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
      () => replace(form, 'query', fasta('two.fa', TWO)),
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
    await form.files.edit(run);
    expect(form.draft.readiness()).toBeUndefined();
    const [again] = await form.search();
    expect(again!.argv).toEqual(run.argv);
    expect([again!.query.sha256, again!.subject.sha256]).toEqual([run.query.sha256, run.subject.sha256]);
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
    replace(form, 'query', fasta('other.fa', TWO));
    form.draft.setField('-evalue', '3');
    await form.draft.idle();
    const editing = form.files.edit(run);
    const [again] = await form.search();
    expect(await editing).toBe(true);
    expect(again!.argv).toEqual(run.argv);
    expect(again!.query.sha256).toBe(run.query.sha256);
  });
});

describe('Edit Search of a run with a file that a run does not keep', () => {
  const pick = (form: SettingsForm, folder: string, name: string, bytes = 'data') =>
    form.draft.setSubjectDatabaseFiles([folderFile(`${folder}/${name}.nin`, bytes)]);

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
      expect(await form.files.edit(run!)).toBe(true);
      expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 2. Choose the database mydb/nt again.', notApplied: [] });
      const { database, subjectSource } = form.draft.state.get();
      expect(subjectSource).toBe('database');
      expect(database.selected).toBeUndefined();
      expect(database.remembered).toEqual({ name: 'mydb/nt', folder: 'mydb' });
      expect(form.draft.readiness()).toBeDefined();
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
    await form.files.edit(run!);
    expect(message(form)!.text).toBe('Loaded Run 2. Choose the database run7/db (made by run 7) again.');
    expect(form.draft.state.get().database.selected).toBeUndefined();
    // No folder of the disk has it, so the form names none to choose, now or after a reload.
    expect(form.draft.state.get().database.remembered).toBeUndefined();
    expect(form.remembered.subject).toBeUndefined();
  });

  it('keeps the search strategy file of the run, and asks for it where the form has another', async () => {
    const { form } = await searched({});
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
    form.draft.setStrategy(new File(['another strategy'], 'chosen.asn'));
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toMatchObject({ kind: 'partial', notApplied: ['-import_search_strategy s.asn (choose the file)'] });
    expect(form.draft.state.get().extra.blastn).toBe('-import_search_strategy s.asn');
    expect(form.draft.state.get().strategies.blastn).toBeUndefined();
  });

  it('keeps the registry file of the run, and asks for it where the form has another', async () => {
    const { form } = await searched({
      validate: (argv) => (argv.includes('-conffile') ? { ok: true, dataLoaders: true, parseDeflines: false } : undefined),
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
    expect(message(form)).toMatchObject({ kind: 'partial', notApplied: ['-conffile my.ini (choose the file)'] });
    expect(form.draft.state.get().extra.blastn).toBe('-conffile my.ini');
    expect(form.draft.state.get().conffiles.blastn).toBeUndefined();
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
    await form.files.edit(run!);
    expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 1. Choose the query file my profile.asn again.', notApplied: [] });
    expect(form.draft.state.get()).toMatchObject({ querySource: 'pssm', queryFile: {} });
    expect(form.draft.state.get().queryFile.file).toBeUndefined();
    expect(form.draft.readiness()).toBeDefined();

    // Chosen, it is not asked for any more; the other role was not asked for.
    form.files.given(['subject']);
    expect(message(form)).toBeDefined();
    form.files.given(['query', 'subject']);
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

    form.draft.setFilteringDbEnabled(false);
    await form.draft.idle();
    await form.files.edit(run!);
    expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 2.', notApplied: ['-filtering_db rep/rep (choose the database)'] });
  });
});
