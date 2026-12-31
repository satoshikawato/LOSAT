// Cancel at "Starting…" (SearchDraft.cancelSubmit, ui/StartCancel.vue): a file on a share that does not answer keeps neither the
// start of its search nor any later one waiting. tests/e2e/changed-file.spec.ts shows it on the page.
import type { StartResult } from 'losat/ports';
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

const named = (conffile: string): StartResult => ({ ok: true, start: { conffile, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } });

async function form(): Promise<SettingsForm> {
  const form = settingsForm({
    // The engine reads the -conffile file at each validation, and says its name at the start (the fake one does neither).
    start: (argv) => (argv.includes('-conffile') ? named('share.ini') : undefined),
    validate: async (_argv, file) => {
      await file?.file.arrayBuffer();
      return { ok: true, dataLoaders: true, parseDeflines: false };
    },
  });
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
const conffile = (disk: DiskFile) => ({
  choose: ({ draft }: SettingsForm) => {
    draft.setExtra('-conffile share.ini');
    draft.setConffile(disk);
  },
  letGo: ({ draft }: SettingsForm) => draft.setExtra(''),
});

it.each([
  ['a FASTA file, dead at its first search', subject, false],
  ['a FASTA file, dead when it is chosen', subject, true],
  ['a PSSM, dead at the search', pssm, false],
  ['a search strategy file, dead when it is chosen', strategy, true],
  ['a -conffile file, dead at the search', conffile, false],
  ['a -conffile file, dead when it is chosen', conffile, true],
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

/** A start that is cancelled while an input, the query or then the subject, is still being read: `answer` ends that reading. */
async function cancelledStart(read: 'query' | 'subject' = 'query') {
  const it = await form();
  const { draft, data } = it;
  draft.setPaste('subject', '');
  draft.addFiles('subject', [new File([S], 'share.fa')]);
  await draft.idle();
  const build = data.buildRunInput.bind(data);
  let answer: (() => Promise<unknown>) | undefined;
  const reads = vi.spyOn(data, 'buildRunInput');
  if (read === 'subject') reads.mockImplementationOnce(build);
  reads.mockImplementationOnce(
    (ids) =>
      new Promise((resolve) => {
        answer = () => {
          const built = build(ids);
          resolve(built);
          return built;
        };
      }),
  );
  const started = draft.submit();
  await vi.waitFor(() => expect(answer).toBeDefined());
  draft.cancelSubmit();
  await started;
  return { ...it, reads, answer: answer! };
}

it.each([
  ['query', 1],
  ['subject', 2],
] as const)('a disk that gives the %s after the Cancel starts nothing, and no other input is read', async (input, read) => {
  const { coordinator, reads, answer } = await cancelledStart(input);
  await answer();
  await settle();
  expect(reads).toHaveBeenCalledTimes(read);
  expect(coordinator.state.get().runs).toEqual([]);
});

it('the next press reads the same files anew, while the reading of the first one never ends', async () => {
  const { draft, coordinator, reads } = await cancelledStart();
  const next = await draft.submit();
  expect((await runEnd(coordinator, next.runIds![0]!)).status).toBe('completed');
  expect(reads).toHaveBeenCalledTimes(3);
});

it('a -conffile file is read once for changes of other options while its disk does not answer, and again for a file chosen anew', async () => {
  const { draft } = await form();
  const disk = new DiskFile('[BLAST]\n', 'share.ini');
  const reads = vi.spyOn(disk, 'arrayBuffer');
  disk.dead = true;
  draft.setExtra('-conffile share.ini');
  draft.setConffile(disk);
  await settle();
  draft.setField('-evalue', '1');
  await settle();
  draft.setExtra('-conffile share.ini -qcov_hsp_perc 10');
  await settle();
  expect(draft.state.get().validation).toEqual({ state: 'checking' });
  expect(reads).toHaveBeenCalledTimes(1);
  draft.setConffile(new DiskFile('[BLAST]\n', 'local.ini'));
  await draft.idle();
  expect(draft.state.get().validation).toEqual({ state: 'ok' });
});

it('a validation without a -conffile file is waited for when the program changes: only that file can take for ever', async () => {
  const validate = vi.fn(() => new Promise<never>(() => undefined));
  const { draft } = settingsForm({ validate });
  await vi.waitFor(() => expect(validate).toHaveBeenCalled());
  draft.setProgram('tblastx');
  await settle();
  await settle();
  expect(validate).toHaveBeenCalledTimes(1);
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
