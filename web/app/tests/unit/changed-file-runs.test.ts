// Runs and "Make database" of files on a disk that does not answer, or that changed where only one reading tells it.
import { gzipSync } from 'node:zlib';
import { afterEach, expect, it, vi } from 'vitest';
import { subjectForDatabase } from '../../src/application/draft';
import { SubjectDatabase } from '../../src/application/subject-database';
import { uncheckedFilesMessage } from '../../src/domain/chosen-file';
import { InputMemoryError } from '../../src/ports/data';
import type { SearchSettingsState } from '../../src/application/search-settings';
import { DiskFile } from './support/disk-file';
import { runEnd } from './support/run-end';
import { settingsForm, type SettingsForm } from './support/settings-form';
import { settle } from './support/wait';

afterEach(() => vi.restoreAllMocks());

const Q = '>q\nACGTACGTACGTACGTACGTACGTACGT\n';
const S = '>s\nACGTACGTACGTACGTACGTACGTACGT\n';
const press = async (form: SettingsForm) => {
  const result = await form.draft.submit();
  if (!result.ok) throw new Error(result.message);
  return result.runIds!.at(-1)!;
};
const status = (form: SettingsForm, runId: string) => form.coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!.status;

/** The time limits that the page sets (`AbortSignal.timeout`), which pass only when the test says so. */
function timeLimits(): Array<{ readonly ms: number; readonly pass: () => void }> {
  const limits: Array<{ readonly ms: number; readonly pass: () => void }> = [];
  vi.spyOn(AbortSignal, 'timeout').mockImplementation((ms) => {
    const limit = new AbortController();
    limits.push({ ms, pass: () => limit.abort(new DOMException('The operation timed out.', 'TimeoutError')) });
    return limit.signal;
  });
  return limits;
}

/** Passes the limits of the readings that go on. */
const pass = (limits: ReturnType<typeof timeLimits>) => limits.forEach((limit) => limit.pass());

/** What the form says after "Edit Search". */
const message = (form: SettingsForm): SearchSettingsState['message'] => form.files.state.get().message;

it('a disk that does not answer holds no later search of the session once its run is cancelled', async () => {
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(S, 'share.fa');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  await runEnd(form.coordinator, await press(form));
  share.hold = new Promise(() => undefined);
  const hung = await press(form);
  await vi.waitFor(() => expect(share.streams).toBe(1));
  form.coordinator.cancel(hung);
  form.draft.removeSource('subject', form.sources('subject')[0]!.key);
  form.draft.addFiles('subject', [new File([S], 'local.fa')]);
  await form.draft.idle();
  const next = await press(form);
  await vi.waitFor(() => expect(status(form, next)).toBe('completed'), { timeout: 2000 });
});

it.each([
  ['a .gz', gzipSync(S), 'share.fa.gz', [], 'The file share.fa.gz could not be read in time, so the subject is now the text that Run 1 searched. To use the file, remove that text and choose it again.'],
  ['one of two joined files', S, 'share.fa', [new File([S.replace('>s', '>t')], 't.fa')], 'The files share.fa and t.fa could not be read in time, so the subject is now the text that Run 1 searched. To use the files, remove that text and choose them again.'],
] as const)('Edit Search gives back the text of the run, and says so, when its file lies on a disk that does not answer: %s', async (_name, content, name, others, said) => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(content, name);
  form.draft.addFiles('subject', [share, ...others]);
  form.draft.setMode('subject', 'combined');
  await form.draft.idle();
  const [run] = await form.search();
  const before = share.streams;
  share.hold = new Promise(() => undefined);
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(share.streams).toBe(before + 1));
  pass(limits);
  expect(await editing).toBe(true);
  await form.draft.idle();
  // A byte of each of several files, the text, and the files.
  expect(limits).toHaveLength(others.length === 0 ? 2 : 4);
  expect(message(form)).toEqual({ kind: 'info', from: 'run', text: `Loaded Run 1. ${said}`, notApplied: [] });
  // The reading that nobody waits for has ended: it keeps no place from the next one.
  await vi.waitFor(() => expect([share.streams, share.stopped]).toEqual([before + 1, 1]));
  expect(form.sources('subject').map(({ inMemory, status }) => [inMemory, status])).toEqual([[true, 'ready']]);
  share.hold = undefined;
  const again = await press(form);
  expect(await runEnd(form.coordinator, again)).toMatchObject({ status: 'completed', snapshot: { subject: { sha256: run!.subject.sha256 } } });
  // The sentence goes with the text that it is about.
  form.files.given(['subject'], []);
  expect(message(form)).toBeDefined();
  form.draft.removeSource('subject', form.sources('subject')[0]!.key);
  form.files.given([], []);
  expect(message(form)).toBeUndefined();
});

it('Edit Search keeps the file of a slow disk, with the record that is left out of it, and gives a large file more time', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const file = new DiskFile(gzipSync(`${S}>t\nACGTACGTACGTACGTACGTACGTTTTT\n`), 's.fa.gz');
  form.draft.addFiles('subject', [file]);
  await form.draft.idle();
  form.draft.setIncluded('subject', form.sources('subject')[0]!.key, [1], false);
  await form.draft.idle();
  const [run] = await form.search();
  const before = file.streams;
  let answer = (): void => undefined;
  file.hold = new Promise((resolve) => (answer = resolve));
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(file.streams).toBe(before + 1));
  await settle();
  answer();
  expect(await editing).toBe(true);
  expect(form.sources('subject').map((source) => [source.file, source.base?.records.count, source.excluded])).toEqual([[file, 2, [1]]]);
  expect(message(form)).toBeUndefined();

  // 5 MB, 0.1 s at 50 MB/s.
  const large = new File([`>l\n${'ACGT'.repeat(1_250_000)}\n`], 'l.fa');
  form.draft.removeSource('subject', form.sources('subject')[0]!.key);
  form.draft.addFiles('subject', [large, new File([S], 's.fa')]);
  form.draft.setMode('subject', 'combined');
  await form.draft.idle();
  const [second] = await form.search();
  expect(await form.files.edit(second!)).toBe(true);
  // Each reading of all the bytes has its own, the text and the files; before them a byte of each of several files.
  const both = 15_000 + Math.ceil((large.size + S.length) / 50_000);
  expect(limits.map(({ ms }) => ms)).toEqual([15_001, 15_001, 15_001, 15_001, both, both]);
});

it('Edit Search asks before a file goes that may hold what no run searched, when its disk does not answer', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  await form.draft.idle();
  const [first] = await form.search();
  const text = `${S}>t\nACGTACGTAC\n`;
  form.draft.setPaste('subject', text);
  await form.draft.idle();
  await form.search();
  // The text of the second run, in a file.
  form.draft.setPaste('subject', '');
  const share = new DiskFile(text, 'share.fa');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  share.hold = new Promise(() => undefined);
  const editing = form.files.edit(first!);
  await vi.waitFor(() => expect(share.streams).toBe(1));
  pass(limits);
  await vi.waitFor(() => expect(form.files.state.get().question).toBeDefined());
  expect(form.files.state.get().question).toEqual({
    title: 'Replace the subject with that of Run 1?',
    text: 'The file share.fa could not be read in time to know whether a run searched it. This cannot be undone.',
  });
  form.files.answer(false);
  expect(await editing).toBe(false);
  expect(form.sources('subject').map(({ file }) => file)).toEqual([share]);
  // Read in time, it is known as the text of the second run.
  share.hold = undefined;
  expect(await form.files.edit(first!)).toBe(true);
});

it('Edit Search asks about an input that was not searched and a file that was not read in time, each with what is known of it', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  await form.draft.idle();
  const [first] = await form.search();
  const text = `${S}>t\nACGTACGTAC\n`;
  form.draft.setPaste('subject', text);
  await form.draft.idle();
  await form.search();
  form.draft.setPaste('query', '>new\nACGTTTTTACGTACGTTTTTACGT\n');
  form.draft.setPaste('subject', '');
  const share = new DiskFile(text, 'share.fa');
  form.draft.addFiles('subject', [share, new File(['>n\nACGTACG\n'], 'n.fa')]);
  await form.draft.idle();
  share.hold = new Promise(() => undefined);
  const editing = form.files.edit(first!);
  await vi.waitFor(() => expect(share.streams).toBe(1));
  pass(limits);
  await vi.waitFor(() => expect(form.files.state.get().question).toBeDefined());
  expect(form.files.state.get().question).toEqual({
    title: 'Replace the query and the subject with those of Run 1?',
    text: 'The query (1 pasted sequence) and the subject (n.fa) in the form have not been searched. The file share.fa could not be read in time to know whether a run searched it. This cannot be undone.',
  });
  form.files.answer(false);
  expect(await editing).toBe(false);
});

it.each([
  ['the reading of a .gz', gzipSync(S), 'share.fa.gz'],
  ['the text of a file', S, 'share.fa'],
] as const)('Cancel ends an Edit Search that waits for %s, and leaves the form as it is', async (_name, content, name) => {
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(content, name);
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  const [run] = await form.search();
  const before = form.draft.state.get();
  const build = form.data.buildRunInput.bind(form.data);
  const reads = vi.spyOn(form.data, 'buildRunInput').mockImplementation((ids) => (name.endsWith('.gz') ? build(ids) : new Promise(() => undefined)));
  share.hold = new Promise(() => undefined);
  const show = vi.fn();
  const editing = form.files.edit(run!, show);
  await settle();
  expect(form.files.state.get()).toEqual({ busy: false, asking: true });
  form.files.cancelEdit();
  expect(await editing).toBe(false);
  await settle();
  expect(form.files.state.get()).toEqual({ busy: false });
  expect(show).not.toHaveBeenCalled();
  expect(form.draft.state.get()).toBe(before);
  // The next one starts anew.
  reads.mockRestore();
  share.hold = undefined;
  expect(await form.files.edit(run!, show)).toBe(true);
  expect(show).toHaveBeenCalledOnce();
  expect(form.sources('subject').map(({ file }) => file)).toEqual([share]);
});

it.each([
  ['the file of the run', false],
  ['the same file, chosen again, of which nothing is known then', true],
] as const)('Edit Search gives back the text of the run when the disk of one FASTA file does not answer: %s', async (_name, again) => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(S, 'share.fa');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  const [run] = await form.search();
  if (again) {
    form.draft.removeSource('subject', form.sources('subject')[0]!.key);
    form.draft.addFiles('subject', [share]);
    await form.draft.idle();
  }
  share.dead = true;
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(limits).toHaveLength(1));
  limits[0]!.pass();
  if (again) {
    await vi.waitFor(() => expect(form.files.state.get().question?.text).toBe('The file share.fa could not be read in time to know whether a run searched it. This cannot be undone.'));
    form.files.answer(true);
  }
  expect(await editing).toBe(true);
  const said = ' The file share.fa could not be read in time, so the subject is now the text that Run 1 searched. To use the file, remove that text and choose it again.';
  expect(message(form)?.text).toBe(again ? undefined : `Loaded Run 1.${said}`);
  await form.draft.idle();
  expect(form.sources('subject').map(({ inMemory, status }) => [inMemory, status])).toEqual([[true, 'ready']]);
  // The file has had its time once.
  expect(limits.map(({ ms }) => ms)).toEqual([15_001]);
});

it('Edit Search says that the text of the run takes the place of a file that another run searched and that was not read in time', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  form.draft.addFiles('subject', [new DiskFile(S, 'share.fa')]);
  await form.draft.idle();
  const [first] = await form.search();
  form.draft.removeSource('subject', form.sources('subject')[0]!.key);
  const share = new DiskFile(S, 'share.fa');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  await form.search();
  share.dead = true;
  const editing = form.files.edit(first!);
  await vi.waitFor(() => expect(limits).toHaveLength(1));
  pass(limits);
  expect(await editing).toBe(true);
  expect(message(form)?.text).toBe(
    'Loaded Run 1. The file share.fa could not be read in time, so the subject is now the text that Run 1 searched. To use the file, remove that text and choose it again.',
  );
  expect(form.sources('subject').map(({ inMemory }) => inMemory)).toEqual([true]);
});

it('Edit Search asks after one limit about joined files, chosen again, of which several lie on a share that does not answer', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const files = ['a', 'b', 'c', 'd'].map((id) => new DiskFile(S.replace('>s', `>${id}`), `${id}.fa`));
  form.draft.addFiles('subject', files);
  form.draft.setMode('subject', 'combined');
  await form.draft.idle();
  const [run] = await form.search();
  for (const { key } of form.sources('subject')) form.draft.removeSource('subject', key);
  form.draft.addFiles('subject', files);
  await form.draft.idle();
  for (const file of files.slice(0, 3)) file.dead = true;
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(limits).toHaveLength(4));
  pass(limits);
  await vi.waitFor(() => expect(form.files.state.get().question).toBeDefined());
  expect(form.files.state.get().question!.text).toBe('The files a.fa, b.fa and c.fa could not be read in time to know whether a run searched them. This cannot be undone.');
  // The text and the file of the one that answers.
  expect(limits).toHaveLength(6);
  form.files.answer(false);
  expect(await editing).toBe(false);
});

it('Edit Search asks after one limit about files side by side where the run has another input', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  await form.draft.idle();
  const [run] = await form.search();
  form.draft.setPaste('subject', '');
  const files = ['a', 'b', 'c'].map((id) => new DiskFile(S.replace('>s', `>${id}`), `${id}.fa`));
  form.draft.addFiles('subject', files);
  await form.draft.idle();
  for (const file of files) file.dead = true;
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(limits).toHaveLength(3));
  pass(limits);
  await vi.waitFor(() => expect(form.files.state.get().question).toBeDefined());
  form.files.answer(false);
  expect(await editing).toBe(false);
  expect(limits).toHaveLength(3);
});

it.each([
  ['a FASTA file that is removed', (form: SettingsForm) => form.draft.removeSource('subject', form.sources('subject')[0]!.key)],
  ['a FASTA file in whose place another comes', (form: SettingsForm) => {
    form.draft.removeSource('subject', form.sources('subject')[0]!.key);
    form.draft.addFiles('subject', [new File([S], 'local.fa')]);
  }],
] as const)('Edit Search does not wait any more for %s', async (_name, change) => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(gzipSync(S), 'share.fa.gz');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  const [run] = await form.search();
  const [streams, stopped] = [share.streams, share.stopped];
  share.dead = true;
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(share.streams).toBe(streams + 1));
  change(form);
  expect(await editing).toBe(true);
  await vi.waitFor(() => expect(share.stopped).toBe(stopped + 1));
  expect(message(form)).toBeUndefined();
  expect(limits.every(({ ms }) => ms === 15_001)).toBe(true);
});

it.each([1, 2])('Edit Search does not begin to wait for %i files that were removed while it read another one', async (count) => {
  const limits = timeLimits();
  const form = settingsForm();
  const query = new DiskFile(gzipSync(Q), 'q.fa.gz');
  const shares = ['a', 'b'].slice(0, count).map((id) => new DiskFile(S.replace('>s', `>${id}`), `${id}.fa`));
  form.draft.addFiles('query', [query]);
  form.draft.addFiles('subject', shares);
  form.draft.setMode('subject', 'combined');
  await form.draft.idle();
  const [run] = await form.search();
  const { streams } = query;
  let answer = (): void => undefined;
  query.hold = new Promise((resolve) => (answer = resolve));
  for (const share of shares) share.dead = true;
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(query.streams).toBe(streams + 1));
  for (const { key } of form.sources('subject')) form.draft.removeSource('subject', key);
  answer();
  expect(await editing).toBe(true);
  expect(limits.length).toBeGreaterThan(0);
  expect(form.sources('query').map(({ file }) => file)).toEqual([query]);
});

it('Edit Search gives back the search strategy file that was removed while it read another file', async () => {
  const form = await strategyForm(new File(['x'], 's.ss'));
  const query = new DiskFile(gzipSync(Q), 'q.fa.gz');
  form.draft.setPaste('query', '');
  form.draft.addFiles('query', [query]);
  await form.draft.idle();
  const [run] = await form.search();
  const { streams } = query;
  let answer = (): void => undefined;
  query.hold = new Promise((resolve) => (answer = resolve));
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(query.streams).toBe(streams + 1));
  form.draft.setStrategy(undefined);
  answer();
  expect(await editing).toBe(true);
  expect(message(form)).toBeUndefined();
  expect(form.draft.state.get().strategies.blastn?.name).toBe('s.ss');
});

it('Edit Search does not wait any more for a -conffile file in whose place another comes, on such a share too', async () => {
  const limits = timeLimits();
  const form = settingsForm({
    validate: () => ({ ok: true, dataLoaders: true, parseDeflines: false }),
    start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'c.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
  });
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  form.draft.setExtra('-conffile c.ini');
  const file = new DiskFile('[BLAST]\n', 'c.ini');
  form.draft.setConffile(file);
  await form.draft.idle();
  const [run] = await form.search();
  file.dead = true;
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(limits).toHaveLength(1));
  const other = new DiskFile('[OTHER]\n', 'c.ini');
  other.dead = true;
  form.draft.setConffile(other);
  expect(await editing).toBe(true);
  expect(message(form)).toMatchObject({ text: 'Loaded Run 1.', notApplied: ['-conffile c.ini (choose the file)'] });
});

it('Edit Search does not wait any more for a search strategy file in whose place another comes', async () => {
  timeLimits();
  const file = new DiskFile('x', 's.ss');
  const form = await strategyForm(file);
  const [run] = await form.search();
  const { streams } = file;
  file.hold = new Promise(() => undefined);
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(file.streams).toBe(streams + 1));
  form.draft.setStrategy(new File(['y'], 's.ss'));
  await vi.waitFor(() => expect(form.files.state.get().question?.text).toBe('The search strategy file (s.ss) in the form has not been searched. This cannot be undone.'));
  form.files.answer(true);
  expect(await editing).toBe(true);
});

it('Edit Search does not wait a second time for a late file when an input of the form was changed meanwhile', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(S, 'share.fa');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  const [run] = await form.search();
  share.dead = true;
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(limits).toHaveLength(1));
  form.draft.setPaste('query', '>new\nACGTTTTTTTACGT\n');
  pass(limits);
  await vi.waitFor(() => expect(form.files.state.get().question).toBeDefined());
  expect(form.files.state.get().question!.text).toBe('The query (1 pasted sequence) in the form has not been searched. This cannot be undone.');
  expect(limits).toHaveLength(1);
  form.files.answer(true);
  expect(await editing).toBe(true);
  expect(message(form)?.text).toContain('The file share.fa could not be read in time');
});

it('Edit Search asks for a PSSM and a -conffile file again, each in its time, when their disk does not answer', async () => {
  const limits = timeLimits();
  const form = settingsForm({
    validate: () => ({ ok: true, dataLoaders: true, parseDeflines: false }),
    start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'c.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
  });
  form.draft.setProgram('psiblast');
  form.draft.addFiles('subject', [new File(['>s\nMKVLAAGIVG\n'], 's.fasta')]);
  form.draft.setQuerySource('pssm');
  const [pssm, conffile] = [new DiskFile('pssm', 'p.asn'), new DiskFile('[BLAST]\n', 'c.ini')];
  form.draft.setQueryFile(pssm);
  form.draft.setExtra('-conffile c.ini');
  form.draft.setConffile(conffile);
  await form.draft.idle();
  const [run] = await form.search();
  [pssm.dead, conffile.dead] = [true, true];
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(limits).toHaveLength(1));
  limits[0]!.pass();
  // The second is that of the subject, which answers.
  await vi.waitFor(() => expect(limits).toHaveLength(3));
  limits[2]!.pass();
  await vi.waitFor(() => expect(form.files.state.get().question).toBeDefined());
  expect(form.files.state.get().question).toEqual({
    title: 'Replace the query with that of Run 1?',
    text: 'The file p.asn could not be read in time to know whether a run searched it. This cannot be undone.',
  });
  form.files.answer(true);
  expect(await editing).toBe(true);
  expect(message(form)).toMatchObject({ text: 'Loaded Run 1. Choose the query file p.asn again.', notApplied: ['-conffile c.ini (choose the file)'] });
  expect(limits).toHaveLength(3);
});

it('Edit Search keeps a file that was not read in time where the run only names its input', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(gzipSync(S), 'share.fa.gz');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  const [run] = await form.search();
  const before = share.streams;
  share.hold = new Promise(() => undefined);
  const editing = form.files.edit({ ...run!, subject: { ...run!.subject, bytes: new Uint8Array(), revisionIds: [], notHeld: { size: S.length } } });
  await vi.waitFor(() => expect(share.streams).toBe(before + 1));
  pass(limits);
  expect(await editing).toBe(true);
  expect(form.sources('subject').map(({ file }) => file)).toEqual([share]);
  expect(message(form)).toBeUndefined();
});

it('Edit Search tells a file that was not searched from one of the same name that was not read in time', async () => {
  const limits = timeLimits();
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  await form.draft.idle();
  const [first] = await form.search();
  const text = `${S}>t\nACGTACGTAC\n`;
  form.draft.setPaste('subject', text);
  await form.draft.idle();
  await form.search();
  form.draft.setPaste('subject', '');
  const share = new DiskFile(text, 's.fa');
  form.draft.addFiles('subject', [share, new File(['>n\nACGTACG\n'], 's.fa')]);
  await form.draft.idle();
  share.hold = new Promise(() => undefined);
  const editing = form.files.edit(first!);
  await vi.waitFor(() => expect(share.streams).toBe(1));
  pass(limits);
  await vi.waitFor(() => expect(form.files.state.get().question).toBeDefined());
  expect(form.files.state.get().question!.text).toBe(
    'The subject (s.fa) in the form has not been searched. The file s.fa could not be read in time to know whether a run searched it. This cannot be undone.',
  );
  form.files.answer(false);
  expect(await editing).toBe(false);
});

it('Cancel of an Edit Search ends its reading, and none begins again for a form that changed meanwhile', async () => {
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(gzipSync(S), 'share.fa.gz');
  form.draft.addFiles('subject', [share]);
  await form.draft.idle();
  const [run] = await form.search();
  const [before, stopped] = [share.streams, share.stopped];
  share.hold = new Promise(() => undefined);
  const builds = vi.spyOn(form.data, 'buildRunInput');
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(share.streams).toBe(before + 1));
  form.draft.setPaste('query', `${Q}>new\nACGTTTTT\n`);
  form.files.cancelEdit();
  expect(await editing).toBe(false);
  await vi.waitFor(() => expect(share.stopped).toBe(stopped + 1));
  const built = builds.mock.calls.length;
  await form.draft.idle();
  await settle();
  expect([share.streams, builds.mock.calls.length]).toEqual([before + 1, built]);
});

it('Cancel of an Edit Search that reads the query begins no reading of the subject', async () => {
  const form = settingsForm();
  const [query, subject] = [new DiskFile(gzipSync(Q), 'q.fa.gz'), new DiskFile(gzipSync(S), 's.fa.gz')];
  form.draft.addFiles('query', [query]);
  form.draft.addFiles('subject', [subject]);
  await form.draft.idle();
  const [run] = await form.search();
  query.hold = new Promise(() => undefined);
  const [queries, subjects] = [query.streams, subject.streams];
  const builds = vi.spyOn(form.data, 'buildRunInput');
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(query.streams).toBe(queries + 1));
  form.files.cancelEdit();
  expect(await editing).toBe(false);
  await settle();
  expect([subject.streams, builds.mock.calls.length]).toEqual([subjects, 1]);
  // What was read until then is no answer.
  const stop = new AbortController();
  const asked = form.draft.inputsFor(run!, [run!], stop.signal);
  await vi.waitFor(() => expect(query.streams).toBe(queries + 2));
  stop.abort(new Error('stopped'));
  await expect(asked).rejects.toThrow('stopped');
});

/** A form that searches with the search strategy file `file`, whose words the fake engine takes. */
async function strategyForm(file: File): Promise<SettingsForm> {
  const form = settingsForm({ validate: () => ({ ok: true }) as never });
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  form.draft.setExtra('-import_search_strategy s.ss');
  form.draft.setStrategy(file);
  await form.draft.idle();
  return form;
}

it.each([
  [
    'a FASTA file that was searched',
    async (share: DiskFile) => {
      const form = settingsForm();
      form.draft.setPaste('query', Q);
      form.draft.addFiles('subject', [share]);
      await form.draft.idle();
      await runEnd(form.coordinator, await press(form));
      return form;
    },
    (form: SettingsForm) => {
      form.draft.removeSource('subject', form.sources('subject')[0]!.key);
      form.draft.setPaste('subject', S);
    },
  ],
  [
    'a search strategy file',
    strategyForm,
    (form: SettingsForm) => {
      form.draft.setExtra('');
      form.draft.setStrategy(undefined);
    },
  ],
] as const)('on a share that does not answer, a search with %s starts at once and waits at its end, until Cancel', async (_name, open, letGo) => {
  const share = new DiskFile(S, 'share');
  const form = await open(share);
  share.hold = new Promise(() => undefined);
  const hung = await press(form);
  await vi.waitFor(() => expect(form.coordinator.state.get().runs.at(-1)!.record).toMatchObject({ fileWait: { from: expect.any(Number) as number } }));
  expect(share.streams).toBe(1);
  form.coordinator.cancel(hung);
  expect((await runEnd(form.coordinator, hung)).status).toBe('cancelled');
  await vi.waitFor(() => expect(share.stopped).toBe(1));
  letGo(form);
  await form.draft.idle();
  expect((await runEnd(form.coordinator, await press(form))).status).toBe('completed');
});

it('a search strategy file is compared with the disk beside its run: one failed reading says nothing, two are told, a changed file ends the run', async () => {
  const disk = new DiskFile('strategy text', 's.ss');
  const form = await strategyForm(disk);
  disk.busy = 1;
  const kept = await runEnd(form.coordinator, await press(form));
  expect([kept.status, kept.record.uncheckedFiles, disk.streams]).toEqual(['completed', undefined, 2]);
  disk.busy = 2;
  const unread = await runEnd(form.coordinator, await press(form));
  expect([unread.status, unread.record.uncheckedFiles]).toEqual(['completed', ['s.ss']]);
  for (const change of [() => (disk.now = 'strategy texts'), () => ((disk.now = 'Strategy text'), undefined), () => (disk.refuse = true)]) {
    change();
    const ended = await runEnd(form.coordinator, await press(form));
    expect([ended.status, ended.record.error]).toEqual(['failed', 'The file s.ss was changed, moved or deleted after it was chosen. Choose it again.']);
  }
  // The searches of one press share the reading.
  Object.assign(disk, { refuse: false, now: 'strategy text' });
  form.draft.addFiles('subject', [new File([S], 't.fa')]);
  form.draft.setMode('subject', 'separate');
  await form.draft.idle();
  const before = disk.streams;
  const group = await form.draft.submit();
  expect(group.runIds).toHaveLength(2);
  for (const runId of group.runIds!) expect((await runEnd(form.coordinator, runId)).status).toBe('completed');
  expect(disk.streams).toBe(before + 1);
});

it('Edit Search gives back the copy of a search strategy file that was not read in time, and says so, and that of a changed one', async () => {
  const limits = timeLimits();
  const disk = new DiskFile('strategy text', 's.ss');
  const form = await strategyForm(disk);
  const [run] = await form.search();
  const copy = form.draft.state.get().strategies.blastn;
  // The one on the disk stays the user's.
  expect(await form.files.edit(run!)).toBe(true);
  expect(message(form)).toBeUndefined();
  const before = disk.streams;
  await form.search();
  expect(disk.streams).toBe(before + 1);
  disk.hold = new Promise(() => undefined);
  const editing = form.files.edit(run!);
  await vi.waitFor(() => expect(disk.streams).toBe(before + 2));
  limits.at(-1)!.pass();
  expect(await editing).toBe(true);
  expect(message(form)).toEqual({
    kind: 'info',
    from: 'run',
    text: 'Loaded Run 1. The file s.ss could not be read in time, so the search strategy file is now the copy that Run 1 searched. To use the file on the disk, choose it again.',
    notApplied: [],
  });
  expect(form.draft.state.get().strategies.blastn).toBe(copy);
  // No later search asks that disk.
  await form.search();
  expect(disk.streams).toBe(before + 2);
  form.files.given([], []);
  expect(message(form)).toBeDefined();
  disk.hold = undefined;
  form.draft.setStrategy(disk);
  form.files.given([], []);
  expect(message(form)).toBeUndefined();
  await form.draft.idle();
  disk.now = 'another text!';
  expect(await form.files.edit(run!)).toBe(true);
  expect(message(form)).toBeUndefined();
  expect((await form.search()).at(-1)!.strategy).toEqual(run!.strategy);
});

it.each([
  ['at once after the press', false],
  ['while its run is checked', true],
] as const)('"Make database" goes on when the program changes to another one of the same kind %s', async (_name, checked) => {
  const form = settingsForm();
  form.draft.setProgram('blastp');
  form.draft.addFiles('subject', [new File(['>p1\nMKVLAAGIVGLLLAAACSSQ\n>p2\nMKVLAAGIVGLLL\n'], 's.fa')]);
  await form.draft.idle();
  form.draft.setIncluded('subject', form.sources('subject')[0]!.key, [1], false);
  await form.draft.idle();
  const validate = form.engine.validateTool!.bind(form.engine);
  const check = form.data.checkInput.bind(form.data);
  const gate = () => {
    let open!: () => void;
    const opened = new Promise<void>((resolve) => (open = resolve));
    return { open, opened };
  };
  const [run, input] = [gate(), gate()];
  const validates = vi.fn(async (argv: readonly string[]) => (await run.opened, validate(argv)));
  form.engine.validateTool = validates;
  vi.spyOn(form.data, 'checkInput').mockImplementation(async (reader, ids) => (await input.opened, check(reader, ids)));
  const { draft, coordinator, engine } = form;
  const service = new SubjectDatabase({
    draft,
    runs: coordinator.state,
    describeTool: (tool) => engine.describeTool(tool),
    enqueueTool: (request, onQueued, wanted) => coordinator.enqueueTool(request, onQueued, wanted),
    cancel: (runId) => coordinator.cancel(runId),
    madeDatabase: (runId) => coordinator.madeDatabase(runId),
    readToolOutputPreview: (runId, key, max) => coordinator.readToolOutputPreview(runId, key, max),
  });
  const making = service.make();
  if (checked) await vi.waitFor(() => expect(validates).toHaveBeenCalled());
  draft.setProgram('psiblast');
  // Offered to nobody while it is checked, and still there.
  expect(subjectForDatabase(draft.state.get())).toBeUndefined();
  run.open();
  await settle();
  input.open();
  expect(await making).toBe(true);
  expect(coordinator.state.get().runs.map(({ status }) => status)).toEqual(['completed']);
  expect(draft.state.get()).toMatchObject({ program: 'psiblast', subjectSource: 'database', database: { madeBy: 1 } });
});

it('an empty file after another one that got records after it was chosen', async () => {
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const late = new DiskFile('', 'late.fa');
  form.draft.addFiles('subject', [new File([S], 'a.fa'), late]);
  form.draft.setMode('subject', 'combined');
  await form.draft.idle();
  late.now = '>new\nACGTACGTACGT\n';
  expect(await runEnd(form.coordinator, await press(form))).toMatchObject({ status: 'failed' });
});

it('"Make database" of a file that was read whole but had no memory for its records, edited at the same size', async () => {
  const form = settingsForm();
  const file = new DiskFile(S, 's.fa');
  const index = form.data.indexSource.bind(form.data);
  form.data.indexSource = async (...args) => {
    await index(...args);
    throw new InputMemoryError();
  };
  form.draft.addFiles('subject', [file]);
  await form.draft.idle();
  file.now = S.replace('ACGT', 'TTTT');
  const { blocks } = await form.draft.subjectDatabaseInput(subjectForDatabase(form.draft.state.get())!);
  await expect(form.data.compareFile(file, blocks!)).rejects.toThrow('was changed');
});

it('a file that there was no memory for is read once for its marks, also when another program has the form read it again', async () => {
  const form = settingsForm();
  const added = vi.spyOn(form.data, 'addSource').mockRejectedValue(new InputMemoryError());
  const file = new DiskFile(S, 's.fa');
  form.draft.addFiles('subject', [file]);
  await form.draft.idle();
  const reads = added.mock.calls.length;
  form.draft.setProgram('blastp');
  await form.draft.idle();
  expect(added.mock.calls.length).toBeGreaterThan(reads);
  await vi.waitFor(() => expect(file.streams).toBe(1));
  await form.draft.subjectDatabaseInput(subjectForDatabase(form.draft.state.get())!);
  expect(file.streams).toBe(1);
});

it('a search keeps its results, and its record names the file, when the file cannot be read again; one failed reading says nothing', async () => {
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const file = new DiskFile(S, 's.fa');
  form.draft.addFiles('subject', [file]);
  await form.draft.idle();
  await runEnd(form.coordinator, await press(form));
  const record = (runId: string) => form.coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!.record;
  for (const [busy, unchecked] of [[1, undefined], [2, ['s.fa']]] as const) {
    file.busy = busy;
    const runId = await press(form);
    expect(await runEnd(form.coordinator, runId)).toMatchObject({ status: 'completed' });
    expect(record(runId).uncheckedFiles).toEqual(unchecked);
  }
  // The text that was pasted is not read again.
  expect(file.streams).toBe(4);
});

it('names the files that could not be checked in one sentence', () => {
  expect(uncheckedFilesMessage(['a.fa'])).toBe('The file a.fa could not be checked for changes.');
  expect(uncheckedFilesMessage(['a.fa', 'b.fa', 'c.fa'])).toBe('The files a.fa, b.fa and c.fa could not be checked for changes.');
});
