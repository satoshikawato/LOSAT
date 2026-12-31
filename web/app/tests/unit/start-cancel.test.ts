// Cancel at "Starting…" (SearchDraft.cancelSubmit, ui/StartCancel.vue): a file on a share that does not answer keeps neither the
// start of its search nor any later one waiting. tests/e2e/changed-file.spec.ts shows it on the page.
import { nextTick, shallowReactive } from 'vue';
import { afterEach, expect, it, vi } from 'vitest';
import StartCancel from '../../src/ui/StartCancel.vue';
import { runSetup } from './support/component-setup';
import { DiskFile } from './support/disk-file';
import { runEnd } from './support/run-end';
import { settingsForm, type SettingsForm } from './support/settings-form';
import { settle } from './support/wait';

afterEach(() => {
  vi.useRealTimers();
  vi.unstubAllGlobals();
});

const Q = '>q\nMKVLAAGIVGLLLAAACSSQ\n';
const S = '>s\nMKVLAAGIVGLLLAAACSSQ\n';

async function form(): Promise<SettingsForm> {
  const form = settingsForm({ validate: () => ({ ok: true }) as never });
  form.draft.setProgram('psiblast');
  form.draft.setPaste('query', Q);
  form.draft.setPaste('subject', S);
  await form.draft.idle();
  return form;
}

const subject = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setPaste('subject', '');
    draft.addFiles('subject', [disk]);
  },
  letGo: ({ draft, sources }: SettingsForm) => {
    draft.removeSource('subject', sources('subject')[0]!.key);
    draft.setPaste('subject', S);
  },
});
const pssm = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setQuerySource('pssm');
    draft.setQueryFile(disk);
  },
  letGo: ({ draft }: SettingsForm) => draft.setQuerySource('fasta'),
});
const strategy = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setExtra('-import_search_strategy s.ss');
    draft.setStrategy(disk);
  },
  letGo: ({ draft }: SettingsForm) => {
    draft.setExtra('');
    draft.setStrategy(undefined);
  },
});

it.each([
  ['a FASTA file, dead at its first search', subject, false],
  ['a FASTA file, dead when it is chosen', subject, true],
  ['a PSSM, dead at the search', pssm, false],
  ['a search strategy file, dead when it is chosen', strategy, true],
] as const)('Cancel ends the start of a search with %s, makes no run, and the next search starts', async (_name, input, atChoice) => {
  const it = await form();
  const { draft, coordinator } = it;
  const disk = new DiskFile(S, 'share');
  const { choose, letGo } = input(disk);
  disk.dead = atChoice;
  choose(it);
  if (!atChoice) await draft.idle();
  disk.dead = true;
  const started = draft.submit();
  await settle();
  expect(draft.state.get().submitting).toBe(true);
  draft.cancelSubmit();
  expect(await started).toMatchObject({ ok: false });
  expect(draft.state.get()).toMatchObject({ submitting: false });
  expect(draft.state.get().message).toBeUndefined();
  expect(coordinator.state.get().runs).toEqual([]);
  letGo(it);
  const next = await draft.submit();
  expect(next).toMatchObject({ ok: true });
  expect(await runEnd(coordinator, next.runIds![0]!)).toMatchObject({ status: 'completed', snapshot: { number: 1 } });
});

it('a disk that answers after the Cancel starts nothing, and the file is searched at the next press', async () => {
  const { draft, data, coordinator } = await form();
  draft.setPaste('subject', '');
  draft.addFiles('subject', [new File([S], 'share.fa')]);
  await draft.idle();
  const build = data.buildRunInput.bind(data);
  let answer = (): void => undefined;
  const reads = vi.spyOn(data, 'buildRunInput').mockImplementationOnce((ids) => new Promise((resolve) => (answer = () => resolve(build(ids)))));
  const started = draft.submit();
  await vi.waitFor(() => expect(reads).toHaveBeenCalled());
  draft.cancelSubmit();
  await started;
  answer();
  await settle();
  expect(coordinator.state.get().runs).toEqual([]);
  const next = await draft.submit();
  expect((await runEnd(coordinator, next.runIds![0]!)).status).toBe('completed');
  // The query of the first start, then both of the second: nothing of the first went on.
  expect(reads).toHaveBeenCalledTimes(3);
});

it('Cancel comes once the start has lasted 0.4 s, and goes with it', async () => {
  vi.useFakeTimers();
  vi.stubGlobal('document', { activeElement: null });
  const now = shallowReactive({ starting: true });
  const { state, stop } = runSetup<{ readonly waited: boolean }>(StartCancel, () => ({ starting: now.starting }));
  vi.advanceTimersByTime(399);
  await nextTick();
  expect(state.waited).toBe(false);
  vi.advanceTimersByTime(1);
  await nextTick();
  expect(state.waited).toBe(true);
  now.starting = false;
  await nextTick();
  expect(state.waited).toBe(false);
  stop();
});
