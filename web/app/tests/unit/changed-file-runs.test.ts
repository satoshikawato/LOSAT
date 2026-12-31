// Runs and "Make database" of files on a disk that does not answer, or that changed where only one reading tells it.
import { gzipSync } from 'node:zlib';
import { expect, it, vi } from 'vitest';
import { subjectForDatabase } from '../../src/application/draft';
import { uncheckedFilesMessage } from '../../src/domain/chosen-file';
import { InputMemoryError } from '../../src/ports/data';
import { DiskFile } from './support/disk-file';
import { runEnd } from './support/run-end';
import { settingsForm, type SettingsForm } from './support/settings-form';

const Q = '>q\nACGTACGTACGTACGTACGTACGTACGT\n';
const S = '>s\nACGTACGTACGTACGTACGTACGTACGT\n';
const press = async (form: SettingsForm) => {
  const result = await form.draft.submit();
  if (!result.ok) throw new Error(result.message);
  return result.runIds!.at(-1)!;
};
const status = (form: SettingsForm, runId: string) => form.coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!.status;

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
  ['a .gz', gzipSync(S), 'share.fa.gz', []],
  ['one of two joined files', S, 'share.fa', [new File([S.replace('>s', '>t')], 't.fa')]],
] as const)('Edit Search gives back the text of the run when its file lies on a disk that does not answer: %s', async (_name, content, name, others) => {
  const form = settingsForm();
  form.draft.setPaste('query', Q);
  const share = new DiskFile(content, name);
  form.draft.addFiles('subject', [share, ...others]);
  form.draft.setMode('subject', 'combined');
  await form.draft.idle();
  const [run] = await form.search();
  const before = share.streams;
  share.hold = new Promise(() => undefined);
  await form.files.edit(run!);
  await form.draft.idle();
  // The reading that nobody waits for has ended: it keeps no place from the next one.
  await vi.waitFor(() => expect([share.streams, share.stopped]).toEqual([before + 1, 1]));
  expect(form.sources('subject').map(({ inMemory, status }) => [inMemory, status])).toEqual([[true, 'ready']]);
  share.hold = undefined;
  const again = await press(form);
  expect(await runEnd(form.coordinator, again)).toMatchObject({ status: 'completed', snapshot: { subject: { sha256: run!.subject.sha256 } } });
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
