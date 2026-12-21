// "Load settings" with a file that this page did not write, or that asks for what the form does not have (line WPUB, S15B):
// what is applied, what is not and in which words, and the form as it was where the file is refused.
import { describe, expect, it } from 'vitest';
import type { ProgramId } from 'losat/domain';
import { SETTINGS_FORMAT, SETTINGS_MAX_BYTES, SETTINGS_SCHEMA } from '../../src/domain/settings-file';
import { fasta, folderFile, settingsForm, type SettingsForm } from './support/settings-form';

const DNA = '>r1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n';

const settingsFile = (program: ProgramId, options: readonly string[], threads: number | 'auto' = 'auto') =>
  new File([JSON.stringify({ format: SETTINGS_FORMAT, schema: SETTINGS_SCHEMA, program, options, threads })], 'mine.json');

async function blastnForm(options?: Parameters<typeof settingsForm>[0]): Promise<SettingsForm> {
  const form = settingsForm(options);
  form.draft.addFiles('query', [fasta('q.fasta', DNA)]);
  form.draft.addFiles('subject', [fasta('s.fasta', DNA)]);
  await form.draft.idle();
  return form;
}

const message = (form: SettingsForm) => form.files.state.get().message;

describe('a settings file with options that the form does not take', () => {
  it('applies the others and names each one left out with the reason', async () => {
    const form = await blastnForm();
    await form.files.load(
      settingsFile('blastn', [
        ...['-evalue', '1e-5', '-lcase_masking', '-dbsize', '100', '-outfmt', '6 std qlen'],
        ...['stray', '-num_threads', '4', '-query', 'other.fa', '-out=x.txt', '-mt_mode', '1', '-foo', 'bar', '-remote'],
        ...['-ungapped=true', '-gapopen=', '-dust', ' ', '-evalue', '7', '-in_pssm', 'p.asn', '-msa_master_idx', '1'],
        ...['-query_loc', '5-', '-subject_loc', '10-400', '-word_size'],
      ]),
    );
    expect(message(form)).toEqual({
      kind: 'partial',
      from: 'file',
      text: 'Loaded mine.json.',
      notApplied: [
        'stray (not an option)',
        '-num_threads 4 (managed by LOSAT)',
        '-query other.fa (managed by LOSAT)',
        '-out=x.txt (managed by LOSAT)',
        '-mt_mode 1 (managed by LOSAT)',
        '-foo bar (not an option of BLASTN)',
        '-remote (not an option of BLASTN)',
        '-ungapped=true (it takes no value)',
        '-gapopen= (it has no value)',
        "-dust ' ' (it has no value)",
        '-evalue 7 (given more than once)',
        '-in_pssm p.asn (not an option of BLASTN)',
        '-msa_master_idx 1 (not an option of BLASTN)',
        '-query_loc 5- (not a start and a stop)',
        '-word_size (it has no value)',
        expect.stringMatching(/^-subject_loc 10-400 \(.*40.*\)$/),
      ],
    });
    expect(form.draft.settings()).toEqual({
      program: 'blastn',
      options: ['-evalue', '1e-5', '-lcase_masking', '-dbsize', '100', '-outfmt', '6 std qlen'],
      threads: 'auto',
    });
    // The search starts with what was applied, and the inputs are the form's own.
    const [run] = await form.search();
    expect(run!.query.name).toBe('q.fasta');
  });

  it('changes the program, also to one that this page has not shown yet', async () => {
    const form = await blastnForm();
    await form.files.load(settingsFile('psiblast', ['-num_iterations', '3', '-in_msa', 'family.aln']));
    expect(form.draft.state.get()).toMatchObject({ program: 'psiblast', querySource: 'msa', values: { psiblast: { '-num_iterations': '3' } } });
    expect(message(form)).toMatchObject({ kind: 'partial', notApplied: ['-in_msa family.aln (choose the file)'] });
    await form.files.load(settingsFile('blastx', ['-query_gencode', '11']));
    expect(form.draft.state.get().program).toBe('blastx');
    expect(form.draft.settings()).toEqual({ program: 'blastx', options: ['-query_gencode', '11'], threads: 'auto' });
  });

  it('counts the ones after the twentieth', async () => {
    const form = await blastnForm();
    await form.files.load(settingsFile('blastn', Array.from({ length: 25 }, (_, i) => `word${i}`)));
    const { notApplied } = message(form)!;
    expect(notApplied).toHaveLength(21);
    expect(notApplied.slice(-2)).toEqual(['word19 (not an option)', 'and 5 more']);
  });

  it('cuts a long one', async () => {
    const form = await blastnForm();
    await form.files.load(settingsFile('blastn', ['-foo', 'x'.repeat(9_000), '-query_loc', `1-${'9'.repeat(9_000)}`]));
    expect(message(form)!.notApplied).toEqual([
      `-foo ${'x'.repeat(52)}... (not an option of BLASTN)`,
      expect.stringMatching(/^-query_loc 1-9{44}\.\.\. \(.*\)$/),
    ]);
  });

  it('keeps the query and the subject of the form, also where the options need others', async () => {
    const form = settingsForm();
    form.draft.setProgram('psiblast');
    form.draft.setPaste('query', '>p\nMKVLAAGIVG\n');
    form.draft.setPaste('subject', '>s\nMKVLAAGIVG\n');
    form.draft.setQueryFile(new File(['pssm'], 'my.asn'));
    await form.draft.setSubjectDatabaseFiles([folderFile('mydb/nr.pin')]);
    form.draft.setSubjectSource('fasta');
    await form.draft.idle();
    const before = form.draft.state.get();
    for (const [program, options] of [
      ['psiblast', ['-in_msa', 'other.aln', '-db', 'other']],
      ['blastn', ['-db', 'other']],
      ['psiblast', []],
    ] as const) {
      await form.files.load(settingsFile(program, options));
      const { query, subject, queryFile, database } = form.draft.state.get();
      expect([query.paste, subject.paste, queryFile.file, database.discovery]).toEqual([
        before.query.paste,
        before.subject.paste,
        before.queryFile.file,
        before.database.discovery,
      ]);
    }
  });

  it('uses Auto for more threads than this browser offers', async () => {
    const form = await blastnForm({ maxThreads: 4 });
    await form.files.load(settingsFile('blastn', [], 16));
    expect(form.draft.state.get().threads).toBe('auto');
    expect(message(form)).toMatchObject({ kind: 'partial', notApplied: ['16 threads (this browser has 4)'] });
    await form.files.load(settingsFile('blastn', [], 4));
    expect(form.draft.state.get().threads).toBe(4);
    expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
  });

  it('leaves a subrange out where the input is not one sequence, and takes the one of the form away', async () => {
    const form = await blastnForm();
    form.draft.setRegion('query', { start: '2', stop: '9' });
    form.draft.addFiles('subject', [fasta('t.fasta', DNA)]);
    await form.draft.idle();
    await form.files.load(settingsFile('blastn', ['-subject_loc', '3-9']));
    expect(message(form)!.notApplied).toEqual(['-subject_loc 3-9 (the subject is not one sequence)']);
    expect(form.draft.settings().options).toEqual([]);
  });

  it('takes a value that looks like an option, and quotes the words of Additional options', async () => {
    const form = await blastnForm();
    await form.files.load(settingsFile('blastn', ['-penalty', '-4', '-reward', '1', '-export_search_strategy', `it's "mine"`, '-xdrop_gap', '-3']));
    expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
    expect(form.draft.settings().options).toEqual(expect.arrayContaining(['-penalty', '-4']));
    expect(form.draft.settings().options.slice(-4)).toEqual(['-export_search_strategy', `it's "mine"`, '-xdrop_gap', '-3']);
  });

  it.each([
    // A value that is the program's default is not written: true for BLASTN's -soft_masking and TBLASTX's -sum_stats.
    ['blastn', '-soft_masking', 'F', 'false', ['-soft_masking', 'false']],
    ['blastn', '-soft_masking', 'T', 'true', []],
    ['tblastn', '-soft_masking', 'T', 'true', ['-soft_masking', 'true']],
    ['tblastn', '-soft_masking', 'no', 'false', []],
    ['tblastx', '-sum_stats', 'T', 'true', []],
    ['tblastx', '-sum_stats', 'Yes', 'true', []],
    ['tblastx', '-sum_stats', '0', 'false', ['-sum_stats', 'false']],
  ] as const)('shows %s %s %s as the form writes it', async (program, flag, written, shown, options) => {
    const form = await blastnForm();
    await form.files.load(settingsFile(program, [flag, written]));
    expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
    // The box is on where the value, or the default in its place, is 'true' (ParameterField).
    expect(form.draft.state.get().values[program][flag]).toBe(shown);
    expect(form.draft.settings().options).toEqual(options);
  });

  it('keeps the option of a registry file, and asks for the file under its name', async () => {
    const registryOf = (argv: readonly string[]) => argv[argv.indexOf('-conffile') + 1]!;
    const options = {
      // As the engine does: -conffile is no option of `describe`, and the start names its file.
      validate: (argv: readonly string[]) => (argv.includes('-conffile') ? ({ ok: true, dataLoaders: true, parseDeflines: false } as const) : undefined),
      start: (argv: readonly string[]) =>
        argv.includes('-conffile')
          ? ({
              ok: true,
              start: { conffile: registryOf(argv), logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false },
            } as const)
          : undefined,
    };
    const form = await blastnForm(options);
    form.draft.setExtra('-conffile my.ncbirc');
    await form.draft.idle();
    form.draft.setConffile(new File(['[BLAST]\n'], 'my.ncbirc'));
    await form.draft.idle();
    const file = form.save();
    await form.files.load(file);
    expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
    expect(form.draft.state.get().conffiles.blastn?.name).toBe('my.ncbirc');

    // A form with another registry file: that one is not the settings' file.
    const other = await blastnForm(options);
    other.draft.setExtra('-conffile other.ini');
    other.draft.setConffile(new File(['[NCBI]\n'], 'other.ini'));
    await other.draft.idle();
    await other.files.load(file);
    expect(message(other)).toMatchObject({ kind: 'partial', notApplied: ['-conffile my.ncbirc (choose the file)'] });
    expect(other.draft.state.get()).toMatchObject({ extra: { blastn: '-conffile my.ncbirc' }, conffiles: {}, start: { conffile: 'my.ncbirc' } });
    expect(other.draft.state.get().conffiles.blastn).toBeUndefined();
  });

  it('keeps the option of a search strategy file, and asks for the file under its name', async () => {
    const form = await blastnForm();
    form.draft.setExtra('-import_search_strategy saved.asn');
    form.draft.setStrategy(new File(['Blast4-request'], 'chosen.asn'));
    await form.draft.idle();
    const file = form.save();
    await form.files.load(file);
    expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
    expect(form.draft.state.get().strategies.blastn?.name).toBe('chosen.asn');

    // A form with another strategy file: that one is not the settings' file.
    const other = await blastnForm();
    other.draft.setExtra('-import_search_strategy other.asn');
    other.draft.setStrategy(new File(['Blast4-request'], 'other.asn'));
    await other.draft.idle();
    await other.files.load(file);
    expect(message(other)).toMatchObject({ kind: 'partial', notApplied: ['-import_search_strategy saved.asn (choose the file)'] });
    expect(other.draft.state.get().extra.blastn).toBe('-import_search_strategy saved.asn');
    expect(other.draft.state.get().strategies.blastn).toBeUndefined();

    // PSI-BLAST has no such option.
    await other.files.load(settingsFile('psiblast', ['-import_search_strategy', 'saved.asn']));
    expect(message(other)!.notApplied).toEqual(['-import_search_strategy saved.asn (not an option of PSIBLAST)']);
  });

  it('selects the database of the file among those of the folder that the form holds', async () => {
    const form = await blastnForm();
    await form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin'), folderFile('dbs/b.nin')]);
    form.draft.selectSubjectDatabase('dbs/a');
    form.draft.setDatabaseFilter('-taxids', '9606');
    await form.files.load(settingsFile('blastn', ['-db', 'dbs/b', '-db_soft_mask', '11']));
    expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
    expect(form.draft.state.get().database).toMatchObject({ selected: 'dbs/b', filterValues: { '-db_soft_mask': '11' } });
    expect(form.draft.state.get().database.filterValues).not.toHaveProperty('-taxids');
    await form.files.load(settingsFile('blastn', ['-db', 'dbs/a dbs/b']));
    expect(message(form)!.notApplied).toEqual(["-db 'dbs/a dbs/b' (choose the database)"]);
  });

  it('waits for the folders that the form is reading, and selects the databases of the file there', async () => {
    const form = await blastnForm();
    // The alias file of a folder is read while the settings come.
    const alias = folderFile('dbs/all.nal');
    let read!: () => void;
    const reading = new Promise<void>((resolve) => (read = resolve));
    Object.defineProperty(alias, 'arrayBuffer', { value: () => reading.then(() => new TextEncoder().encode('TITLE all\nDBLIST a b\n').buffer) });
    const picked = [
      form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin'), folderFile('dbs/b.nin'), alias]),
      form.draft.setFilteringDbFiles([folderFile('dbs/a.nin'), folderFile('dbs/b.nin'), alias]),
    ];
    const loading = form.files.load(settingsFile('blastn', ['-db', 'dbs/b', '-filtering_db', 'dbs/b']));
    await new Promise((resolve) => setTimeout(resolve, 20));
    expect(form.files.state.get().busy).toBe(true);
    expect(form.draft.state.get().database.scanning).toBeDefined();
    read();
    await Promise.all([...picked, loading]);
    expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
    expect(form.draft.state.get()).toMatchObject({ database: { selected: 'dbs/b' }, filteringDb: { selected: 'dbs/b' } });
  });
});

describe('a settings file that is refused', () => {
  it('leaves the form as it was and says why, and the next good file takes the message away', async () => {
    const form = await blastnForm();
    form.draft.setField('-evalue', '1');
    form.draft.setTitle('mine');
    await form.draft.idle();
    const before = form.draft.state.get();
    await form.files.load(new File(['>q1\nACGT\n'], 'seq.fa'));
    expect(message(form)).toEqual({
      kind: 'error',
      from: 'file',
      text: 'seq.fa was not loaded. It is not a LOSAT Web settings file: it is not JSON.',
      notApplied: [],
    });
    // A large file is not read at all.
    const large = new File(['x'], 'large.json');
    Object.defineProperty(large, 'size', { value: SETTINGS_MAX_BYTES + 1 });
    large.arrayBuffer = () => Promise.reject(new Error('it was read'));
    await form.files.load(large);
    expect(message(form)!.text).toBe('large.json was not loaded. It has 1048577 bytes; a settings file has at most 1048576 (1 MiB).');
    const gone = new File(['{}'], 'gone.json');
    gone.arrayBuffer = () => Promise.reject(new Error('The file could not be found.'));
    await form.files.load(gone);
    expect(message(form)).toMatchObject({ kind: 'error', text: 'gone.json was not loaded: The file could not be found.' });
    expect(form.draft.state.get()).toBe(before);
    await form.files.load(settingsFile('blastn', []));
    expect(message(form)).toMatchObject({ kind: 'info', text: 'Loaded mine.json.' });
    form.files.dismiss();
    expect(message(form)).toBeUndefined();
  });

  it('changes nothing where the engine cannot describe the program', async () => {
    const form = await blastnForm();
    const before = form.draft.state.get();
    form.engine.describe = () => Promise.reject(new Error('no engine'));
    await form.files.load(settingsFile('tblastx', ['-evalue', '1']));
    expect(message(form)).toMatchObject({ kind: 'error', from: 'file' });
    expect(message(form)!.text).toContain('no engine');
    expect(form.draft.state.get().program).toBe('blastn');
    expect(form.draft.state.get().values).toEqual(before.values);
  });

  it('says why the settings cannot be saved, and saves nothing', async () => {
    const form = await blastnForm();
    form.draft.setExtra('-outfmt "6');
    form.files.save();
    expect(form.saved).toEqual([]);
    expect(message(form)).toEqual({
      kind: 'error',
      from: 'file',
      text: 'The settings could not be saved: Additional options: a quote (") is not closed',
      notApplied: [],
    });
  });

  it('names what it leaves out of the file, as no search can use it yet', async () => {
    const form = await blastnForm();
    form.draft.setField('-evalue', '1e-5');
    form.draft.setRegion('query', { start: '10', stop: '400' });
    form.draft.setSubjectSource('database');
    form.draft.setDatabaseMask('soft');
    form.draft.setFilteringDbEnabled(true);
    form.draft.setRepeats('file');
    await form.draft.idle();
    const saved = async (): Promise<string[]> => {
      form.files.save();
      return (JSON.parse(new TextDecoder().decode(form.saved.at(-1)!.bytes)) as { options: string[] }).options;
    };
    expect(await saved()).toEqual(['-evalue', '1e-5']);
    const name = form.saved[0]!.name;
    expect(message(form)).toEqual({
      kind: 'partial',
      from: 'file',
      text: `Saved ${name}.`,
      notApplied: [
        '-db (no database chosen)',
        '-db_soft_mask (no algorithm ID or name)',
        '-window_masker_db (no file chosen)',
        '-filtering_db (no database chosen)',
        '-query_loc 10-400 (The stop must be between 1 and 40, the length of the record)',
      ],
      saved: true,
    });

    // Complete, each of them is in the file and nothing is named.
    form.draft.setRegion('query', { start: '10', stop: '40' });
    await form.draft.setSubjectDatabaseFiles([folderFile('dbs/a.nin')]);
    form.draft.setDatabaseMaskAlgorithm('11');
    await form.draft.setFilteringDbFiles([folderFile('rep/rep.nin')]);
    form.draft.setFile('-window_masker_db', new File(['counts'], 'my.obinary'));
    await form.draft.idle();
    const options = await saved();
    expect(message(form)).toBeUndefined();
    expect(options.slice(0, 2)).toEqual(['-db', 'dbs/a']);
    for (const [flag, value] of [['-db_soft_mask', '11'], ['-filtering_db', 'rep/rep'], ['-window_masker_db', 'my.obinary'], ['-query_loc', '10-40']] as const)
      expect(options[options.indexOf(flag) + 1]).toBe(value);
  });

  it('names a query file that is not chosen, and nothing that the search would not use', async () => {
    const form = await blastnForm();
    const left = (): readonly string[] | undefined => {
      form.files.save();
      return message(form)?.notApplied;
    };
    form.draft.setRegion('subject', { start: '', stop: '9' });
    form.draft.setFilteringDbEnabled(true);
    form.draft.setSubjectSource('database');
    form.draft.setDatabaseMask('hard');
    await form.draft.idle();
    expect(left()).toEqual(['-db (no database chosen)', '-db_hard_mask (no algorithm ID or name)', '-filtering_db (no database chosen)']);
    form.draft.setSubjectSource('fasta');
    expect(left()).toEqual(['-filtering_db (no database chosen)', '-subject_loc -9 (Enter both the start and the stop)']);
    form.draft.setProgram('psiblast');
    form.draft.setQuerySource('pssm');
    await form.draft.idle();
    expect(left()).toEqual(['-in_pssm (no file chosen)']);
    form.draft.setQuerySource('msa');
    expect(left()).toEqual(['-in_msa (no file chosen)']);
    form.draft.setQueryFile(new File(['msa'], 'family.aln'));
    expect(left()).toBeUndefined();
  });

  it('reads one file at a time', async () => {
    const form = await blastnForm();
    const first = form.files.load(settingsFile('blastn', ['-evalue', '1']));
    expect(form.files.state.get().busy).toBe(true);
    await form.files.load(settingsFile('blastn', ['-evalue', '2']));
    await first;
    expect(form.files.state.get().busy).toBe(false);
    expect(form.draft.settings().options).toEqual(['-evalue', '1']);
  });
});
