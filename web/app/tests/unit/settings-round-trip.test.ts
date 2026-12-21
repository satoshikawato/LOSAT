// "Save settings" and "Load settings" (line WPUB, S15B): the search that a form starts after it loaded the settings that another
// form saved has the command line of the search that the other form starts, for every program and every option of the form.
import { describe, expect, it } from 'vitest';
import type { ProgramId } from 'losat/domain';
import type { ProgramDescription } from 'losat/ports';
import { describedSections, knownDefault, writtenValue, type ParameterField } from '../../src/domain/parameters';
import { PROGRAMS, programById, sequenceKind } from '../../src/domain/programs';
import { fasta, folderFile, settingsForm, type SettingsForm } from './support/settings-form';

const DNA = '>r1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n';
const PROTEIN = '>r1\nMKVLAAGIVGLCAKAYLERWHEAFQNDSTPMKVLAAGIVG\n';

/** Chooses the program and gives it one record for each side that reads FASTA. */
async function withInputs(form: SettingsForm, program: ProgramId): Promise<void> {
  form.draft.setProgram(program);
  await form.draft.idle();
  for (const role of ['query', 'subject'] as const) {
    form.draft.addFiles(role, [fasta(`${role}.fasta`, sequenceKind(programById(program), role) === 'protein' ? PROTEIN : DNA)]);
  }
  await form.draft.idle();
}

/** A value of the field other than the engine's default, or undefined for a field that is set in another way. */
function anotherValue(field: ParameterField, description: ProgramDescription): string | true | undefined {
  const option = description.parameters.find((parameter) => parameter.flag === field.flag)!;
  switch (field.kind) {
    case 'flag':
      return true;
    case 'boolean':
      // Some defaults are the form's own knowledge (-sum_stats), not the engine's description.
      return writtenValue(field, 'true', knownDefault(programById(description.program), field.flag, {}, description.parameters)) === undefined ? 'false' : 'true';
    case 'choice':
    case 'radio':
      return (field.choices ?? option.choices ?? []).find((choice) => choice !== option.defaultValue);
    case 'gencode':
      return '11';
    case 'filter':
      return '15 40 1.5';
    case 'text':
      return '23';
    default:
      return undefined;
  }
}

/** Loads the settings that `from` saved into a new form with the same inputs. */
async function loadedCopy(from: SettingsForm, program: ProgramId, prepare: (form: SettingsForm) => Promise<void> = async () => undefined) {
  const file = from.save();
  const form = settingsForm();
  await withInputs(form, program);
  await prepare(form);
  await form.files.load(file);
  return { form, file };
}

describe('settings saved by one form and loaded by another', () => {
  it.each(PROGRAMS.map((program) => program.id))('gives %s the same command line with every option of the form', async (program) => {
    const form = settingsForm();
    await withInputs(form, program);
    const description = form.draft.state.get().description!;
    const set: string[] = [];
    for (const section of describedSections(programById(program), description.parameters)) {
      for (const field of section.fields) {
        const value = anotherValue(field, description);
        if (value === undefined) continue;
        form.draft.setField(field.flag, value);
        set.push(field.flag);
      }
    }
    form.draft.setThreads(3);
    form.draft.setRegion('query', { start: '2', stop: '30' });
    form.draft.setRegion('subject', { start: '3', stop: '31' });
    form.draft.setExtra(`-outfmt "7 qseqid sseqid" -dbsize=1000000 -show_gis -export_search_strategy 'my strategy.asn'`);
    await form.draft.idle();

    const { form: copy } = await loadedCopy(form, program);
    expect(copy.files.state.get()).toEqual({
      busy: false,
      message: { kind: 'info', from: 'file', text: `Loaded losat-settings-${program}.json.`, notApplied: [] },
    });
    expect(copy.draft.settings()).toEqual(form.draft.settings());
    const [run] = await form.search();
    const [again] = await copy.search();
    expect(again!.argv).toEqual(run!.argv);
    expect(again!.requestedThreads).toBe(3);
    // Every option that was set is in the command line, so none of them was lost on both sides.
    for (const flag of [...set, '-query_loc', '-subject_loc']) expect(run!.argv, flag).toContain(flag);
    expect(run!.argv.slice(-6)).toEqual(['-outfmt', '7 qseqid sseqid', '-dbsize=1000000', '-show_gis', '-export_search_strategy', 'my strategy.asn']);
  });

  // -template_type is written at its default because -template_length is chosen (the engine takes the two together); the counts
  // file and the repeats database are files, which the settings name and the other form has.
  it('keeps the options that the form writes together, and the counts and repeats that both forms have', async () => {
    const counts = new File(['counts'], 'my counts.obinary');
    const repeats = [folderFile('my repeats/rep.nin'), folderFile('my repeats/rep.nhr')];
    const prepare = async (form: SettingsForm) => {
      form.draft.setFile('-window_masker_db', counts);
      await form.draft.setFilteringDbFiles(repeats);
      await form.draft.idle();
    };
    const form = settingsForm();
    await withInputs(form, 'blastn');
    await prepare(form);
    form.draft.setField('-template_length', '21');
    await form.draft.idle();
    const { form: copy } = await loadedCopy(form, 'blastn', prepare);
    expect(copy.files.state.get().message).toMatchObject({ kind: 'info', notApplied: [] });
    const [run] = await form.search();
    const [again] = await copy.search();
    expect(run!.argv).toEqual(expect.arrayContaining(['-template_length', '21', '-template_type', 'coding', '-window_masker_db', 'my counts.obinary', '-filtering_db', '"my repeats/rep"']));
    expect(again!.argv).toEqual(run!.argv);
    expect(copy.engineRuns[0]!.files?.map((f) => f.name).sort()).toEqual(form.engineRuns[0]!.files?.map((f) => f.name).sort());

    // A form without them has the other options, and says which files to choose.
    const { form: bare } = await loadedCopy(form, 'blastn');
    expect(bare.files.state.get().message).toEqual({
      kind: 'partial',
      from: 'file',
      text: 'Loaded losat-settings-blastn.json.',
      notApplied: ["-window_masker_db 'my counts.obinary' (choose the file)", `-filtering_db '"my repeats/rep"' (choose the database)`],
    });
    expect(bare.draft.settings().options).toEqual(['-template_length', '21', '-template_type', 'coding']);
    expect(bare.draft.readiness()).toBeUndefined();
  });

  it('keeps the taxonomy ID of the species-specific repeats', async () => {
    const form = settingsForm();
    await withInputs(form, 'blastn');
    form.draft.setRepeats('taxid');
    form.draft.setTaxid('9606');
    const { form: copy } = await loadedCopy(form, 'blastn');
    expect(copy.draft.settings().options).toEqual(['-window_masker_taxid', '9606']);
  });

  it.each(PROGRAMS.map((program) => program.id))('keeps the database of %s with its filters', async (program) => {
    const protein = sequenceKind(programById(program), 'subject') === 'protein';
    const database = [folderFile(protein ? 'my db/nr.pin' : 'my db/nt.nin')];
    const list = new File(['9606'], 'my taxa.txt');
    const prepare = async (form: SettingsForm) => {
      await form.draft.setSubjectDatabaseFiles(database);
      form.draft.setDatabaseFilterFile('-negative_seqidlist', list);
    };
    const form = settingsForm();
    await withInputs(form, program);
    await prepare(form);
    form.draft.setDatabaseFilter('-taxids', '9606,10090');
    form.draft.setDatabaseFilter('-no_taxid_expansion', true);
    // -parse_deflines too: an option of "Additional options" stays beside those of the database.
    form.draft.setExtra('-parse_deflines');
    await form.draft.idle();

    const { form: copy, file } = await loadedCopy(form, program, prepare);
    expect(copy.files.state.get().message).toMatchObject({ kind: 'info', notApplied: [] });
    const [run] = await form.search();
    const [again] = await copy.search();
    expect(run!.argv).toEqual(expect.arrayContaining(['-db', '-taxids', '9606,10090', '-no_taxid_expansion', '-negative_seqidlist', 'my taxa.txt', '-parse_deflines']));
    expect(again!.argv).toEqual(run!.argv);
    expect(again!.database).toEqual(run!.database);

    // A form that searched FASTA asks for the database and the list, and has the rest of the search.
    const { form: bare } = await loadedCopy(form, program);
    expect(bare.draft.state.get()).toMatchObject({
      subjectSource: 'database',
      database: { filterValues: { '-taxids': '9606,10090', '-no_taxid_expansion': true }, filterFiles: {} },
      extra: { [program]: '-parse_deflines' },
    });
    expect(bare.files.state.get().message).toMatchObject({
      kind: 'partial',
      notApplied: [`-db '"my db/${protein ? 'nr' : 'nt'}"' (choose the database)`, "-negative_seqidlist 'my taxa.txt' (choose the file)"],
    });
    // No sequences and no FASTA names in the file; the database's name is all that it has of it.
    expect(await file.text()).not.toContain('query.fasta');
  });

  it.each([
    ['psiblast', 'pssm', '-in_pssm', 'my profile.asn'],
    ['psiblast', 'msa', '-in_msa', 'family.aln'],
    ['tblastn', 'pssm', '-in_pssm', 'my profile.asn'],
  ] as const)('keeps the query of %s from a file (%s)', async (program, source, flag, name) => {
    const chosen = new File(['1 2 3'], name);
    const prepare = async (form: SettingsForm) => {
      form.draft.setQuerySource(source);
      form.draft.setQueryFile(chosen);
      await form.draft.idle();
    };
    const form = settingsForm();
    await withInputs(form, program);
    await prepare(form);
    if (source === 'msa') form.draft.setMsaMasterIdx('2');
    form.draft.setField('-evalue', '0.5');
    form.draft.setRegion('subject', { start: '3', stop: '31' });
    const { form: copy } = await loadedCopy(form, program, prepare);
    expect(copy.files.state.get().message).toMatchObject({ kind: 'info', notApplied: [] });
    const [run] = await form.search();
    const [again] = await copy.search();
    expect(run!.argv.slice(1, 3)).toEqual([flag, name]);
    expect(run!.argv).toEqual(expect.arrayContaining(['-evalue', '0.5', '-subject_loc', '3-31', ...(source === 'msa' ? ['-msa_master_idx', '2'] : [])]));
    expect(again!.argv).toEqual(run!.argv);

    const { form: bare } = await loadedCopy(form, program);
    expect(bare.draft.state.get().querySource).toBe(source);
    expect(bare.files.state.get().message).toMatchObject({ kind: 'partial', notApplied: [`${flag} ${name.includes(' ') ? `'${name}'` : name} (choose the file)`] });
  });

  it('puts the options that the settings do not have back to their defaults, and leaves the inputs and the other programs as they are', async () => {
    const form = settingsForm();
    await withInputs(form, 'blastn');
    const file = form.save();
    const other = settingsForm();
    await withInputs(other, 'blastn');
    other.draft.setTitle('my search');
    other.draft.setField('-evalue', '1');
    other.draft.setField('-task', 'blastn');
    other.draft.setExtra('-show_gis');
    other.draft.setThreads(2);
    other.draft.setRegion('query', { start: '2', stop: '5' });
    other.draft.setProgram('tblastx');
    other.draft.setField('-evalue', '2');
    await other.draft.idle();
    const before = other.sources('query').map((source) => source.file);
    await other.files.load(file);
    expect(other.draft.settings()).toEqual({ program: 'blastn', options: [], threads: 'auto' });
    expect(other.draft.state.get()).toMatchObject({ program: 'blastn', title: 'my search', values: { tblastx: { '-evalue': '2' } } });
    expect(other.sources('query').map((source) => source.file)).toEqual(before);
  });
});
