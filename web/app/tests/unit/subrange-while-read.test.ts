// The subrange fields while the inputs are read: what "Load settings" and "Edit Search" put into them, and what the user types
// meanwhile. A search that is started takes what the fields show at the press.
import { describe, expect, it } from 'vitest';
import type { DatasetRecord } from '../../src/domain/dataset';
import type { RegionText } from '../../src/domain/region';
import InputPanel from '../../src/ui/InputPanel.vue';
import RegionPicker from '../../src/ui/RegionPicker.vue';
import { settingsForm, type SettingsForm } from './support/settings-form';
import { renderHtml } from './support/ssr';
import { until } from './support/wait';

const record = (id: string, letters = 400) => `>${id}\n${'ACGT'.repeat(letters / 4)}\n`;
const fasta = (name: string, text: string) => new File([text], name);
const settings = (...options: string[]) =>
  new File([JSON.stringify({ format: 'LOSAT Web search settings', schema: 1, program: 'blastn', threads: 'auto', options })], 's.json');

/** BLASTN with a query and a subject of 400 letters that are read, and a hold on the readings that follow. */
async function openForm() {
  const form = settingsForm({ validate: (argv) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }) });
  form.draft.setPaste('query', record('q1'));
  form.draft.setPaste('subject', record('s1'));
  await form.draft.idle();
  const gates: Array<{ readonly role: string; readonly open: () => void; readonly fail: () => void }> = [];
  const index = form.data.indexSource.bind(form.data);
  let held = false;
  form.data.indexSource = async (...call) => {
    if (held) await new Promise<void>((open, no) => gates.push({ role: call[1].role, open, fail: () => no(new Error('cannot be read')) }));
    return index(...call);
  };
  return {
    form,
    gates,
    hold: () => (held = true),
    /** Lets the held readings go: those of `role`, or all, and holds none any more. */
    release: (role?: string) => {
      if (role === undefined) held = false;
      for (const gate of [...gates]) {
        if (role !== undefined && gate.role !== role) continue;
        gates.splice(gates.indexOf(gate), 1);
        gate.open();
      }
    },
  };
}
const shown = ({ draft }: SettingsForm) => draft.region('query');
const type = ({ draft }: SettingsForm, change: Partial<RegionText>) => draft.setRegion('query', { start: '', stop: '', ...draft.region('query'), ...change });
const searchedWith = async (form: SettingsForm) => (await form.search())[0]!.argv.join(' ');

describe('the subrange fields while settings come into the form', () => {
  it.each([
    ['without a subrange', [], undefined],
    ['with one', ['-query_loc', '20-40'], { start: '20', stop: '40' }],
  ] as const)('"Load settings" of a file %s shows it at once, and keeps what is typed until the inputs are read', async (_name, options, first) => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setRegion('query', { start: '2', stop: '8' });
    hold();
    const load = form.files.load(settings('-parse_deflines', '-subject_loc', '5-390', ...options));
    await until(() => gates.length === 2);
    expect([shown(form), form.draft.region('subject')]).toEqual([first, { start: '5', stop: '390' }]);
    type(form, { start: '10' });
    type(form, { stop: '300' });
    const search = searchedWith(form);
    release();
    await load;
    const argv = await search;
    expect(argv).toContain('-query_loc 10-300');
    expect(argv).toContain('-subject_loc 5-390');
    expect(shown(form)).toEqual({ start: '10', stop: '300' });
  });

  it('puts the subrange of a run on its input as soon as that is read, while the other still is', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setRegion('query', { start: '20', stop: '40' });
    const [run] = await form.search();
    form.draft.setPaste('query', '');
    form.draft.setPaste('subject', '');
    await form.draft.idle();
    hold();
    const edit = form.files.edit(run!);
    await until(() => gates.length === 2);
    release('query');
    await until(() => form.sources('query')[0]!.status === 'ready');
    expect(shown(form)).toEqual({ start: '20', stop: '40' });
    type(form, { stop: '50' });
    release();
    expect(await edit).toBe(true);
    expect(shown(form)).toEqual({ start: '20', stop: '50' });
  });

  it('refuses a search that was started on a subrange that the record turns out to be too short for', async () => {
    const { form, gates, hold, release } = await openForm();
    hold();
    const load = form.files.load(settings('-parse_deflines', '-query_loc', '20-900'));
    await until(() => gates.length === 2);
    const pressed = form.draft.submit();
    release();
    await load;
    expect(await pressed).toEqual({ ok: false, message: 'Query region: The stop must be between 1 and 400, the length of the record.' });
    expect(shown(form)).toEqual({ start: '20', stop: '900' });
  });

  it('refuses a search that was started on a subrange, once, where the input turns out to be several records', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setPaste('query', '');
    hold();
    form.draft.addFiles('query', [fasta('two.fa', record('a1') + record('a2'))]);
    await until(() => gates.length === 1);
    const load = form.files.load(settings('-query_loc', '20-40'));
    await until(() => form.draft.state.get().query.settingsRegion !== undefined);
    const pressed = form.draft.submit();
    release();
    await load;
    expect(await pressed).toEqual({ ok: false, message: 'The search was not started: -query_loc 20-40 was not applied (the query is not one sequence).' });
    expect(await searchedWith(form)).not.toContain('-query_loc');
  });

  it('searches what the user made of the input after the settings were in the form', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setPaste('query', '');
    hold();
    form.draft.addFiles('query', [fasta('two.fa', record('a1') + record('a2'))]);
    form.draft.addFiles('subject', [fasta('big.fa', record('big'))]);
    await until(() => gates.length === 2);
    const load = form.files.load(settings('-query_loc', '20-40'));
    await until(() => form.draft.state.get().query.settingsRegion !== undefined);
    const search = searchedWith(form);
    release('query');
    await load;
    form.draft.setIncluded('query', form.sources('query')[0]!.key, [1], false);
    type(form, { start: '30', stop: '60' });
    release();
    expect(await search).toContain('-query_loc 30-60');
  });

  it('leaves nothing of the settings behind where a role has no single record', async () => {
    const { form } = await openForm();
    form.draft.setRegion('query', { start: '2', stop: '8' });
    form.draft.addFiles('query', [fasta('b.fa', record('b1'))]);
    await form.draft.idle();
    await form.files.load(settings('-query_loc', '20-40'));
    expect(form.files.state.get().message?.notApplied).toEqual(['-query_loc 20-40 (the query is not one sequence)']);
    form.draft.removeSource('query', form.sources('query')[1]!.key);
    expect(shown(form)).toEqual({ start: '2', stop: '8' });
  });

  it('shows the subrange of a run on no other text', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setRegion('query', { start: '20', stop: '40' });
    const [run] = await form.search();
    form.draft.setPaste('subject', '');
    await form.draft.idle();
    hold();
    const edit = form.files.edit(run!);
    await until(() => gates.length === 1);
    form.draft.setPaste('query', record('new'));
    await until(() => gates.length === 2);
    gates[1]!.open();
    await until(() => form.sources('query')[0]!.status === 'ready');
    expect([form.draft.regionRecord('query')?.id, shown(form)]).toEqual(['new', undefined]);
    release();
    await edit;
  });

  it('go to no program that reads the other kind of sequence, which keeps its own', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setProgram('blastp');
    await form.draft.idle();
    form.draft.setRegion('query', { start: '5', stop: '30' });
    form.draft.setProgram('blastn');
    await form.draft.idle();
    hold();
    const load = form.files.load(settings('-parse_deflines', '-query_loc', '20-40'));
    await until(() => gates.length === 2);
    expect(shown(form)).toEqual({ start: '20', stop: '40' });
    form.draft.setProgram('blastp');
    expect([form.draft.regionRecord('query')?.id, shown(form)]).toEqual(['q1', { start: '5', stop: '30' }]);
    release();
    await load;
    await form.draft.idle();
    expect(shown(form)).toEqual({ start: '5', stop: '30' });
    expect(form.files.state.get().message?.notApplied).toEqual(['-query_loc 20-40 (the program was changed meanwhile)']);
  });

  it('are named as not applied also where one is typed for the other program', async () => {
    const { form, gates, hold, release } = await openForm();
    hold();
    const load = form.files.load(settings('-parse_deflines', '-query_loc', '20-40'));
    await until(() => gates.length === 2);
    form.draft.setProgram('blastp');
    release();
    await until(() => form.draft.readRecord('query') !== undefined || form.draft.regionRecord('query') !== undefined);
    type(form, { start: '1', stop: '100' });
    await load;
    expect(shown(form)).toEqual({ start: '1', stop: '100' });
    expect(form.files.state.get().message?.notApplied).toEqual(['-query_loc 20-40 (the program was changed meanwhile)']);
  });
});

describe('the subrange fields while a second file is read', () => {
  it('go at once when it is read for the first time, as its number of records is not known', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setRegion('query', { start: '10', stop: '300' });
    hold();
    form.draft.addFiles('query', [fasta('b.fa', record('b1', 40))]);
    expect([form.draft.regionRecord('query'), form.draft.notInSettings()]).toEqual([undefined, ['-query_loc 10-300 (the query is still being read)']]);
    await until(() => gates.length === 1);
    const search = searchedWith(form);
    release();
    expect(await search).not.toContain('-query_loc');
    form.draft.removeSource('query', form.sources('query')[1]!.key);
    expect(shown(form)).toEqual({ start: '10', stop: '300' });
  });

  it('go while a file that could not be read is read again, and "Save settings" names the subrange', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setRegion('query', { start: '10', stop: '300' });
    hold();
    form.draft.addFiles('query', [fasta('b.fa', record('b1', 40))]);
    await until(() => gates.length === 1);
    gates.splice(0)[0]!.fail();
    await until(() => form.sources('query')[1]!.status === 'failed');
    expect([shown(form), form.draft.notInSettings()]).toEqual([{ start: '10', stop: '300' }, []]);
    form.draft.setExtra('-parse_deflines');
    await until(() => gates.length === 3);
    expect(form.draft.regionRecord('query')).toBeUndefined();
    expect(form.draft.settings().options).not.toContain('-query_loc');
    expect(form.draft.notInSettings()).toEqual(['-query_loc 10-300 (the query is still being read)']);
    release();
    await form.draft.idle();
    // Two records now: the subrange is of none, and there is nothing to name.
    expect(form.draft.notInSettings()).toEqual([]);
  });

  it.each([
    ['none', undefined, []],
    ['one', { start: '10', stop: '300' }, ['-query_loc 10-300 (the query is still being read)']],
  ] as const)('"Save settings" names no old subrange of the file that could not be read, beside a file with %s', async (_name, own, named) => {
    const { form, gates, hold, release } = await openForm();
    form.draft.setPaste('query', '');
    form.draft.addFiles('query', [fasta('b.fa', record('b1', 40))]);
    await form.draft.idle();
    form.draft.setRegion('query', { start: '5', stop: '9' });
    hold();
    form.draft.setExtra('-parse_deflines');
    await until(() => gates.length === 2);
    gates.find(({ role }) => role === 'query')!.fail();
    gates.splice(gates.findIndex(({ role }) => role === 'query'), 1);
    release();
    await until(() => form.sources('query')[0]!.status === 'failed');
    form.draft.addFiles('query', [fasta('a.fa', record('a1'))]);
    await form.draft.idle();
    if (own !== undefined) form.draft.setRegion('query', own);
    hold();
    form.draft.setExtra('');
    await until(() => gates.length > 0);
    expect(form.draft.regionRecord('query')).toBeUndefined();
    expect(form.draft.notInSettings()).toEqual(named);
    release();
    await form.draft.idle();
  });

  it('names nothing as still being read where the reading found no record', async () => {
    const { form } = await openForm();
    form.draft.setRegion('query', { start: '10', stop: '300' });
    const index = form.data.indexSource.bind(form.data);
    form.data.indexSource = async (...call) => {
      const read = await index(...call);
      return { ...read, records: Object.assign(Object.create(Object.getPrototypeOf(read.records) as object), read.records, { count: 0 }) as typeof read.records };
    };
    form.draft.setExtra('-parse_deflines');
    await form.draft.idle();
    expect([form.sources('query')[0]!.status, form.draft.notInSettings()]).toEqual(['ready', []]);
  });

  it('stay away when it is known to have several records, and is read again', async () => {
    const { form, gates, hold, release } = await openForm();
    form.draft.addFiles('query', [fasta('b.fa', record('b1', 40) + record('b2', 40))]);
    await form.draft.idle();
    // Only the pasted record is left while the file's are left out.
    const { key } = form.sources('query')[1]!;
    form.draft.setIncluded('query', key, [0, 1], false);
    expect(form.draft.regionRecord('query')?.id).toBe('q1');
    form.draft.setIncluded('query', key, [0, 1], true);
    await form.draft.idle();
    hold();
    form.draft.setExtra('-parse_deflines');
    await until(() => gates.length === 3);
    expect(form.draft.regionRecord('query')).toBeUndefined();
    release();
    await form.draft.idle();
  });
});

it('refuses no subrange by the length of an earlier reading', async () => {
  const html = (reading: boolean) =>
    renderHtml(RegionPicker, {
      draft: {},
      role: 'query',
      title: 'Query subrange',
      record: { id: 'p1', length: 84 } as DatasetRecord,
      reading,
      region: { start: '1', stop: '120' },
      unit: 'aa',
    });
  expect(await html(false)).toContain('The stop must be between 1 and 84');
  expect(await html(false)).toContain('aria-invalid="true"');
  expect(await html(true)).not.toMatch(/must be between|aria-invalid="true"/);
});

it('refuses none in the query panel either while the query is read', async () => {
  const { form, gates, hold, release } = await openForm();
  form.draft.setRegion('query', { start: '1', stop: '900' });
  const subjectDatabase = { state: { get: () => ({}), subscribe: () => () => undefined } };
  const html = () => renderHtml(InputPanel, { draft: form.draft, state: form.draft.state.get(), role: 'query', subjectDatabase });
  expect(await html()).toContain('must be between');
  hold();
  form.draft.setExtra('-parse_deflines');
  await until(() => gates.length === 2);
  expect(await html()).not.toContain('must be between');
  release();
  await form.draft.idle();
});
