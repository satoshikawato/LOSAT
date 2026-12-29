import { describe, expect, it, vi } from 'vitest';
import { sha256Hex, UnavailableError } from 'losat';
import type { StartResult } from 'losat/ports';
import { ArgvAnswers } from '../../src/application/argv-answer';
import type { EnqueueAllResult, ToolRequest } from '../../src/application/coordinator';
import { SearchDraft } from '../../src/application/draft';
import { MaskingDraft } from '../../src/application/masking-draft';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { until } from './support/wait';
import { servedBlockDigests } from './support/hashing';

function makeData() {
  let token = 0;
  return new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    blockDigests: servedBlockDigests,
    newToken: () => `t-${++token}`,
  });
}

function makeRecordingEngine() {
  const fake = new FakeEngine();
  const asked: string[] = [];
  const engine = {
    describe: fake.describe.bind(fake),
    validate: fake.validate.bind(fake),
    prepare: () => undefined,
    describeTool: fake.describeTool.bind(fake),
    validateTool: fake.validateTool.bind(fake),
    start: (argv: readonly string[]): Promise<StartResult> => {
      asked.push(JSON.stringify(argv));
      return fake.start(argv);
    },
  };
  return { engine, asked, answers: new ArgvAnswers(engine) };
}

// Line WQA WSR-B2, 2026-12-01: the engine's start of an argv is asked once, and every form of the page reads that answer.
describe('ArgvAnswers', () => {
  it('asks the engine start once per argv for the search draft and a tool draft that share it', async () => {
    const { engine, asked, answers } = makeRecordingEngine();
    const data = makeData();
    const search = new SearchDraft({
      engine,
      answers,
      data,
      enqueueAll: async (requests): Promise<EnqueueAllResult> => ({ ok: true, runIds: requests.map((_, i) => `s${i}`) }),
      runInput: (revisionIds) => data.buildRunInput(revisionIds),
      digest: sha256Hex,
      fetcher: new FakeAccessionFetcher(),
      now: () => 0,
      debounceMs: 0,
    });
    const queued: ToolRequest[] = [];
    const masking = new MaskingDraft({
      engine,
      answers,
      data,
      enqueueToolAll: async (requests): Promise<EnqueueAllResult> => {
        queued.push(...requests);
        return { ok: true, runIds: requests.map((_, i) => `t${i}`) };
      },
      debounceMs: 0,
    });
    // The search: its count of runs (`askStart`, at once on an edit) and its check (after the pause) read one start.
    search.setPaste('query', '>q\nACGT\n');
    search.setPaste('subject', '>s\nACGT\n');
    search.setExtra('-outfmt 6');
    await search.idle();
    expect(['ok', 'invalid']).toContain(search.state.get().validation.state);
    expect(asked.some((argv) => argv.includes('"-outfmt","6"'))).toBe(true);
    // A tool: its count, its check and its press read one start of the tool and the words of Additional options.
    masking.ensureLoaded();
    masking.setFastaPaste('>q\nACGT\n');
    masking.setExtra('-version');
    await vi.waitFor(() => expect(['ok', 'invalid']).toContain(masking.state.get().validation.state));
    expect(masking.runCount()).toBe(1);
    expect((await masking.submit()).ok).toBe(true);
    expect(queued).toMatchObject([{ tool: 'dustmasker', argv: ['dustmasker', '-version'], prints: 'version' }]);
    expect(asked.filter((argv) => argv === JSON.stringify(['dustmasker', '-version']))).toHaveLength(1);
    // No argv was asked twice.
    expect(asked.length).toBeGreaterThan(2);
    expect(new Set(asked).size).toBe(asked.length);
  });

  // Review of WSR-B2 (F4): the answer that a form shows stays, however many other argvs the page asks (the search asks at each
  // change of its words); before, the oldest of 257 went, and an unchanged form read its words as pending (one run) until a change.
  it('keeps the answer that a form shows, however many other argvs are asked', async () => {
    const setup = makeRecordingEngine();
    const masking = new MaskingDraft({
      engine: setup.engine,
      answers: setup.answers,
      data: makeData(),
      enqueueToolAll: async (requests): Promise<EnqueueAllResult> => ({ ok: true, runIds: requests.map((_, i) => `t${i}`) }),
      debounceMs: 0,
    });
    masking.ensureLoaded();
    await until(() => masking.state.get().description?.tool === 'dustmasker');
    masking.addFastaFiles([new File(['>a\nACGT\n'], 'a.fa'), new File(['>b\nACGT\n'], 'b.fa')]);
    await until(() => masking.state.get().fastaFiles.length === 2 && masking.state.get().fastaFiles.every((entry) => entry.status === 'ready'));
    masking.setFastaMode('separate');
    masking.setExtra('-level 30');
    await masking.runValidationNow();
    // The engine answered that the words run: one run per input.
    expect(masking.runCount()).toBe(2);
    for (let i = 0; i < 300; i++) await setup.answers.start(['blastn', '-evalue', String(i)]);
    expect(setup.answers.known(['blastn', '-evalue', '0'])).toBeUndefined();
    expect(masking.runCount()).toBe(2);
    expect(setup.asked.filter((argv) => argv === JSON.stringify(['dustmasker', '-level', '30']))).toHaveLength(1);
  });

  it('keeps no failed ask: the next read asks the engine again', async () => {
    let fail = true;
    const asked: Array<readonly string[]> = [];
    const answers = new ArgvAnswers({
      start: async (argv) => {
        asked.push(argv);
        if (fail) throw new UnavailableError('the engine could not be loaded');
        return { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: 'help', database: false } };
      },
    });
    await expect(answers.start(['dustmasker', '-help'])).rejects.toThrow('could not be loaded');
    expect(answers.printsOf(['dustmasker', '-help'])).toBeUndefined();
    fail = false;
    await expect(answers.start(['dustmasker', '-help'])).resolves.toMatchObject({ ok: true });
    expect(answers.printsOf(['dustmasker', '-help'])).toBe('help');
    await answers.start(['dustmasker', '-help']);
    expect(asked).toHaveLength(2);
  });
});
