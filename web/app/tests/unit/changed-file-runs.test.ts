// Runs and "Make database" of files on a disk that does not answer, or that changed where only one reading tells it.
import { gzipSync } from 'node:zlib';
import { afterEach, expect, it, vi } from 'vitest';
import { subjectForDatabase } from '../../src/application/draft';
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
  limits[0]!.pass();
  expect(await editing).toBe(true);
  await form.draft.idle();
  expect(limits).toHaveLength(1);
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
  expect(limits.map(({ ms }) => ms)).toEqual([15_001, 15_000 + Math.ceil((large.size + S.length) / 50_000)]);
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
  limits[0]!.pass();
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
  limits[0]!.pass();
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
  ['the text of a file, which no time limit ends', S, 'share.fa'],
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
  limits[0]!.pass();
  expect(await editing).toBe(true);
  expect(form.sources('subject').map(({ file }) => file)).toEqual([share]);
  expect(message(form)).toBeUndefined();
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
