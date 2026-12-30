// What the page says when a part of LOSAT could not be loaded or stopped (line WQA's sweep, D1 and D2, 2026-11-19):
// an engine file that could not be downloaded made every input card say "This input cannot be read: Failed to fetch",
// refused Run LOSAT for the pasted query, and said nothing for the page. The search form tells such a failure from an
// unreadable input, and the page says it once with the remedy (application/availability.ts).
import { describe, expect, it } from 'vitest';
import { sha256Hex, UnavailableError } from 'losat';
import { isFileReadError, isUnavailable, type ProgramDescription, type StartResult } from 'losat/ports';
import { Availability, failureSentence, question, unavailableAfter, unavailableOf, withRemedy } from '../../src/application/availability';
import type { EnqueueAllResult } from '../../src/application/coordinator';
import { SearchDraft, type DraftSource } from '../../src/application/draft';
import { ExampleLoader } from '../../src/application/examples';
import { MaskingDraft } from '../../src/application/masking-draft';
import { ToolDraft } from '../../src/application/tool-draft';
import { exampleById } from '../../src/domain/examples';
import type { ToolId } from '../../src/domain/tools';
import { SMALL_EXAMPLES } from '../../src/domain/small-examples';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeFileDownloader, MemoryExampleStore } from '../../src/infra/fake/fake-examples';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { newRuns } from './support/runs';
import { settle } from './support/wait';

const SERIAL = 'LOSAT could not download its engine file /engine/losat-web-serial-0123.wasm.gzip (network error)';

/** Holds the answers of the calls made while it is on, until `release` (a request in flight). */
function newGate() {
  const gate = {
    on: false,
    held: [] as Array<() => void>,
    release(): void {
      gate.on = false;
      for (const go of gate.held.splice(0)) go();
    },
  };
  return gate;
}

/**
 * A search form whose Data worker cannot load the engine's serial module: every call that needs it fails so, while its
 * flag in `fail` is set when it is made (a test clears it when the module downloads). With `gate`, an index made while
 * the gate is on answers only at its release; so do a describe and a validation (start) with their flag in `hold`.
 * `onQueued` is called as the queue takes a run.
 */
function setup(
  fail: { describe?: boolean; index?: boolean; check?: boolean; validate?: boolean } = {},
  gate = newGate(),
  hold: { describe?: boolean; start?: boolean } = {},
  onQueued = (): void => undefined,
) {
  let token = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const unavailable = () => Promise.reject(new UnavailableError(SERIAL));
  const calls = { index: 0 };
  /** The answer of a call made now: at the gate's release while it is on (`held` too). */
  const gated = <T>(answer: () => Promise<T>, held = true): Promise<T> =>
    gate.on && held ? new Promise<void>((resolve) => gate.held.push(resolve)).then(answer) : answer();
  const indexSource = data.indexSource.bind(data);
  data.indexSource = (...args) => {
    calls.index++;
    const failing = fail.index === true;
    return gated(() => (failing ? unavailable() : indexSource(...args)));
  };
  const checkInput = data.checkInput.bind(data);
  data.checkInput = (...args) => (fail.check === true ? unavailable() : checkInput(...args));
  const fake = new FakeEngine();
  const engine = {
    describe: (program: ProgramDescription['program']) => {
      const failing = fail.describe === true;
      return gated(() => (failing ? unavailable() : fake.describe(program)), hold.describe === true);
    },
    start: (): Promise<StartResult> => {
      const failing = fail.validate === true;
      return gated(async () => {
        if (failing) throw new UnavailableError(SERIAL);
        return { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } };
      }, hold.start === true);
    },
    validate: async () => ({ ok: true, dataLoaders: true, parseDeflines: false }) as const,
    prepare: () => undefined,
  };
  const draft = new SearchDraft({
    engine,
    data,
    enqueueAll: async (batch): Promise<EnqueueAllResult> => {
      onQueued();
      return { ok: true, runIds: batch.map((_, i) => `r${i}`) };
    },
    runInput: (revisionIds) => data.buildRunInput(revisionIds),
    digest: sha256Hex,
    fetcher: new FakeAccessionFetcher(),
    now: () => 0,
    debounceMs: 0,
  });
  return { draft, calls };
}

const sourceOf = (draft: SearchDraft, role: 'query' | 'subject'): DraftSource => draft.state.get()[role].sources[0]!;

const later = (ms: number) => new Promise<void>((resolve) => setTimeout(resolve, ms));

/** Waits until `condition` holds. */
async function until(condition: () => boolean): Promise<void> {
  for (let i = 0; i < 200 && !condition(); i++) await later(1);
  expect(condition()).toBe(true);
}

describe('a part of LOSAT that is unavailable, in the search form', () => {
  it('an input that could not be read for it is not the input\'s fault, and Run LOSAT says what the page says', async () => {
    const { draft } = setup({ index: true });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', 'ACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', error: SERIAL, unavailable: true });
    expect(unavailableOf(draft.state.get())).toBe(SERIAL);
    const result = await draft.submit();
    expect(result).toEqual({ ok: false, message: `${SERIAL}. Reload the page.` });
    expect(draft.readiness()).toBe(`${SERIAL}. Reload the page.`);
  });

  it('an input that the engine cannot read is still the input\'s', async () => {
    const { draft } = setup();
    // A record over 2147483647 letters, which LOSAT refuses.
    draft.setPaste('query', '>q\n>?2147483647\nA\n');
    await draft.idle();
    expect(sourceOf(draft, 'query').status).toBe('failed');
    expect('unavailable' in sourceOf(draft, 'query')).toBe(false);
    expect(unavailableOf(draft.state.get())).toBeUndefined();
  });

  it('a describe, a check and a validation that failed for it are no verdicts, and the form finds the part unavailable', async () => {
    const described = setup({ describe: true });
    await described.draft.idle();
    expect(described.draft.state.get()).toMatchObject({ descriptionError: SERIAL, descriptionUnavailable: true });
    expect(unavailableOf(described.draft.state.get())).toBe(SERIAL);

    const checked = setup({ check: true });
    checked.draft.setPaste('query', '>q\nACGT\n');
    await checked.draft.idle();
    expect(sourceOf(checked.draft, 'query').check).toEqual({ state: 'error', message: SERIAL, unavailable: true });
    expect(unavailableOf(checked.draft.state.get())).toBe(SERIAL);

    const validated = setup({ validate: true });
    validated.draft.setPaste('query', '>q\nACGT\n');
    validated.draft.setPaste('subject', '>s\nACGT\n');
    await validated.draft.idle();
    // Not a refusal of the options, which the form would show beside Run LOSAT.
    expect(validated.draft.state.get().validation).toEqual({ state: 'unavailable', message: SERIAL });
    expect(unavailableOf(validated.draft.state.get())).toBe(SERIAL);
  });

  it('the page says the form\'s failure, then the Data worker\'s for good', async () => {
    const { draft } = setup({ index: true });
    let end: (error: Error) => void = () => undefined;
    const availability = new Availability({ draft, dataWorkerEnded: new Promise((resolve) => (end = resolve)) });
    expect(availability.state.get()).toEqual({});
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    expect(availability.state.get()).toEqual({ problem: SERIAL });
    draft.removeSource('query', 'paste');
    expect(availability.state.get()).toEqual({});
    end(new UnavailableError('The part of LOSAT that keeps the results stopped'));
    await Promise.resolve();
    expect(availability.state.get()).toEqual({ problem: 'The part of LOSAT that keeps the results stopped' });
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    expect(availability.state.get()).toEqual({ problem: 'The part of LOSAT that keeps the results stopped' });
  });
});

// The second review of line WQA's D1 and D2, M1 (2026-11-19): an engine file that failed to download once is downloaded
// again by the next call, but the options were asked only at load and when the mode changed. One network error at load
// left "Not read." on the options and "Reload the page; the results of this session are then lost." on the page for the
// whole session, also after a search completed, and the Examples were refused.
describe('a part of LOSAT that could not be loaded and then can', () => {
  const never = new Promise<Error>(() => undefined);

  it('the options are read again once the engine answers, and the page no longer says that LOSAT is unavailable', async () => {
    const fail = { describe: true, validate: true };
    const { draft } = setup(fail);
    const availability = new Availability({ draft, dataWorkerEnded: never });
    await draft.idle();
    expect(availability.state.get()).toEqual({ problem: SERIAL });
    fail.describe = false;
    fail.validate = false;
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    expect(draft.state.get().description?.program).toBe('blastn');
    expect(draft.state.get()).not.toHaveProperty('descriptionError');
    expect(draft.state.get()).not.toHaveProperty('descriptionUnavailable');
    expect(availability.state.get()).toEqual({});
  });

  it('a validation that the engine answers is enough', async () => {
    const fail = { describe: true };
    const { draft } = setup(fail);
    await draft.idle();
    expect(unavailableOf(draft.state.get())).toBe(SERIAL);
    fail.describe = false;
    draft.setExtra('-qcov_hsp_perc 50');
    await draft.idle();
    expect(draft.state.get().validation.state).toBe('ok');
    expect(draft.state.get().description?.program).toBe('blastn');
    expect(unavailableOf(draft.state.get())).toBeUndefined();
  });

  it('inputs that could not be read or checked for it are read and checked again', async () => {
    const fail = { index: true, check: false };
    const { draft } = setup(fail);
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', unavailable: true });
    fail.index = false;
    fail.check = true;
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'query').status).toBe('ready');
    expect(sourceOf(draft, 'subject').check).toEqual({ state: 'error', message: SERIAL, unavailable: true });
    fail.check = false;
    draft.setPaste('query', '>q2\nACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'subject').check?.state).toBe('ok');
    expect(unavailableOf(draft.state.get())).toBeUndefined();
  });

  // The third review of D1 and D2, L1 (2026-11-19): no test failed when the answers to the options and to a check no
  // longer asked again; the form then left the inputs "Not read." and Run LOSAT refused.
  it('an answer to the options reads again the inputs that could not be read for it', async () => {
    const fail = { describe: true, validate: true, index: true };
    const { draft } = setup(fail);
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    fail.describe = false;
    fail.validate = false;
    fail.index = false;
    // A validation asks the options again (askOptionsAgain); their answer asks the rest.
    draft.setExtra('-qcov_hsp_perc 50');
    await draft.idle();
    expect(sourceOf(draft, 'query').status).toBe('ready');
    expect(unavailableOf(draft.state.get())).toBeUndefined();
  });

  it('an answer to a check reads again the inputs that could not be read for it', async () => {
    const fail = { check: true, index: false };
    const { draft } = setup(fail);
    draft.setPaste('query', '>q1\nACGT\n>q2\nACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'query').check).toEqual({ state: 'error', message: SERIAL, unavailable: true });
    fail.index = true;
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'failed', unavailable: true });
    fail.check = false;
    fail.index = false;
    // Only a check asks the engine: a record of the query is left out.
    draft.setIncluded('query', 'paste', [1], false);
    await draft.idle();
    expect(sourceOf(draft, 'query').check?.state).toBe('ok');
    expect(sourceOf(draft, 'subject').status).toBe('ready');
    expect(unavailableOf(draft.state.get())).toBeUndefined();
  });

  it('an input that still cannot be read for it is not read again after each validation', async () => {
    const { draft, calls } = setup({ index: true });
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    const reads = calls.index;
    draft.setExtra('-qcov_hsp_perc 50');
    await draft.idle();
    draft.setExtra('-qcov_hsp_perc 60');
    await draft.idle();
    expect(calls.index).toBe(reads);
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', unavailable: true });
  });
});

// The third review of D1 and D2, M1 (2026-11-19): Run LOSAT and the Examples decided on what the form had found, and
// asked nothing: with the inputs pasted while the engine file could not be downloaded, they were refused with "Reload
// the page" also once it could, though one more request would have read them.
describe('Run LOSAT and the Examples ask the engine again before they refuse', () => {
  const never = new Promise<Error>(() => undefined);

  /** Both inputs pasted while the engine file could not be downloaded. */
  async function pastedWhileUnavailable() {
    const fail = { describe: true, validate: true, index: true };
    const { draft, calls } = setup(fail);
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    expect(unavailableOf(draft.state.get())).toBe(SERIAL);
    return { fail, draft, calls, reads: calls.index };
  }

  const back = (fail: { describe: boolean; validate: boolean; index: boolean }) => {
    fail.describe = false;
    fail.validate = false;
    fail.index = false;
  };

  it('Run LOSAT reads the inputs again and starts the search once the engine file downloads', async () => {
    const { fail, draft, calls, reads } = await pastedWhileUnavailable();
    back(fail);
    expect(await draft.submit()).toEqual({ ok: true, runIds: ['r0'] });
    expect(calls.index).toBe(reads + 2);
    expect(unavailableOf(draft.state.get())).toBeUndefined();
  });

  it('Run LOSAT says what the page says when the engine still cannot answer, having asked once', async () => {
    const { draft, calls, reads } = await pastedWhileUnavailable();
    expect(await draft.submit()).toEqual({ ok: false, message: `${SERIAL}. Reload the page.` });
    expect(calls.index).toBe(reads + 2);
  });

  it('the problem that an Example decides on is the one after the form asked again', async () => {
    const { fail, draft, calls, reads } = await pastedWhileUnavailable();
    const availability = new Availability({ draft, dataWorkerEnded: never });
    expect(await availability.recheck()).toBe(SERIAL);
    expect(calls.index).toBe(reads + 2);
    back(fail);
    expect(await availability.recheck()).toBeUndefined();
    expect(sourceOf(draft, 'query').status).toBe('ready');
    expect(draft.state.get().description?.program).toBe('blastn');
  });

  // The fourth review, M1 (2026-11-19): an Example waited for all of the form's work (draft.idle), a large index too.
  it('the problem that an Example decides on waits for what the form asked again, not for the rest of its work', async () => {
    const fail = { describe: true, validate: true };
    const gate = newGate();
    const { draft } = setup(fail, gate);
    const availability = new Availability({ draft, dataWorkerEnded: never });
    await draft.idle();
    expect(availability.state.get()).toEqual({ problem: SERIAL });
    // An input is being read meanwhile (its answer is held), and its validation failed too.
    gate.on = true;
    draft.setPaste('query', '>q\nACGT\n');
    await until(() => gate.held.length === 1 && draft.state.get().validation.state === 'unavailable');
    fail.describe = false;
    fail.validate = false;
    expect(availability.state.get()).toEqual({ problem: SERIAL });
    const answer = await Promise.race([availability.recheck(), later(100).then(() => 'waited for the read')]);
    expect(answer).toBeUndefined();
    gate.release();
    await draft.idle();
    expect(sourceOf(draft, 'query').status).toBe('ready');
  });

  // A question in flight at the press, which fails after it, is not asked again by that press (line WPUB, 2026-12-29; the
  // fourth review of 2026-11-19, L1, asked it once more): the download has asked three times then, and the press says so.
  it('Run LOSAT asks nothing twice that was in flight at the press and failed after it, and the next press succeeds', async () => {
    const fail = { index: true };
    const gate = newGate();
    const { draft, calls } = setup(fail, gate);
    gate.on = true;
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await until(() => gate.held.length === 2);
    // The connection is back; the two reads made before still fail.
    fail.index = false;
    const pressed = draft.submit();
    await later(5);
    gate.release();
    expect(await pressed).toEqual({ ok: false, message: `${SERIAL}. Reload the page.` });
    expect(calls.index).toBe(2);
    expect(await draft.submit()).toEqual({ ok: true, runIds: ['r0'] });
    expect(calls.index).toBe(4);
  });

  // The fifth review, M1 (2026-11-19): what the form asked again read as asked while on its way (the options described,
  // the inputs indexing, the validation checking), so a second press awaited nothing: refused at once with "Reload the
  // page", which stayed once the answers came; or, while nothing read as unavailable, downloaded at once.
  describe('an Example pressed while the form asks the engine again', () => {
    const SIXTEEN_S = exampleById('refseq-16s-bacteria');
    const ITS = exampleById('refseq-its-fungi');
    const SET = '>NR_102783.2 Bacillus subtilis 16S\nACGTACGTAC\n';

    /** Both inputs pasted while the engine file could not be downloaded (the options too, with `options`); then it is on its way. */
    async function onItsWay(options: boolean) {
      const fail = { describe: options, validate: true, index: true };
      const gate = newGate();
      const { draft } = setup(fail, gate, { describe: true, start: true });
      const availability = new Availability({ draft, dataWorkerEnded: never });
      const downloader = new FakeFileDownloader({ [SIXTEEN_S.url]: SET, [ITS.url]: SET });
      const store = new MemoryExampleStore({ persistent: true, now: () => Date.UTC(2026, 10, 19) });
      const examples = new ExampleLoader({ bundled: async () => SMALL_EXAMPLES, downloader, store, draft, availability });
      draft.setPaste('query', '>q\nACGT\n');
      draft.setPaste('subject', '>s\nACGT\n');
      await draft.idle();
      expect(availability.state.get()).toEqual({ problem: SERIAL });
      back(fail);
      gate.on = true;
      const requested = () => downloader.requests.map((request) => request.url);
      const settle = async () => {
        await examples.idle();
        await draft.idle();
      };
      return { draft, gate, availability, examples, requested, settle };
    }

    /** The first press, once the questions that it asked again no longer read as unavailable. */
    async function pressed(probe: Awaited<ReturnType<typeof onItsWay>>): Promise<void> {
      probe.examples.load(SIXTEEN_S.id);
      await until(() => probe.gate.held.length > 0 && probe.draft.state.get().validation.state !== 'unavailable');
    }

    for (const options of [true, false]) {
      const at = options ? 'the options too could not be read' : 'the options were read';
      it(`waits at Cancel and the same set again for the answers on their way, and loads the set (${at})`, async () => {
        const probe = await onItsWay(options);
        await pressed(probe);
        probe.examples.cancel();
        probe.examples.load(SIXTEEN_S.id);
        await later(5);
        expect(probe.examples.state.get().load).toEqual({ id: SIXTEEN_S.id, progress: { state: 'asking' } });
        expect(probe.requested()).toEqual([]);
        probe.gate.release();
        await probe.settle();
        expect(probe.availability.state.get()).toEqual({});
        expect(probe.examples.state.get().load).toBeUndefined();
        expect(probe.examples.state.get().loaded?.id).toBe(SIXTEEN_S.id);
        expect(probe.requested()).toEqual([SIXTEEN_S.url]);
      });

      it(`waits at the other set for the answers on their way, and loads it (${at})`, async () => {
        const probe = await onItsWay(options);
        await pressed(probe);
        probe.examples.load(ITS.id);
        await later(5);
        expect(probe.examples.state.get().load).toEqual({ id: ITS.id, progress: { state: 'asking' } });
        expect(probe.requested()).toEqual([]);
        probe.gate.release();
        await probe.settle();
        expect(probe.examples.state.get().loaded?.id).toBe(ITS.id);
        expect(probe.requested()).toEqual([ITS.url]);
      });

      it(`waits while Run LOSAT asks again, and then loads the set (${at})`, async () => {
        const probe = await onItsWay(options);
        const run = probe.draft.submit();
        await until(() => probe.gate.held.length > 0 && probe.draft.state.get().validation.state !== 'unavailable');
        probe.examples.load(SIXTEEN_S.id);
        await later(5);
        expect(probe.examples.state.get().load).toEqual({ id: SIXTEEN_S.id, progress: { state: 'asking' } });
        expect(probe.requested()).toEqual([]);
        probe.gate.release();
        expect((await run).ok).toBe(true);
        await probe.settle();
        expect(probe.examples.state.get().loaded?.id).toBe(SIXTEEN_S.id);
        expect(probe.requested()).toEqual([SIXTEEN_S.url]);
      });
    }

    it.each([false, true])('comes into the form after the search that Run LOSAT is starting has taken it, unless it was cancelled (cancelled: %s)', async (cancelled) => {
      const gate = newGate();
      const queued: string[] = [];
      const { draft } = setup({}, gate, {}, () => void queued.push(draft.state.get().query.paste));
      const downloader = new FakeFileDownloader({ [SIXTEEN_S.url]: SET });
      const store = new MemoryExampleStore({ persistent: true, now: () => Date.UTC(2026, 11, 30) });
      const examples = new ExampleLoader({ bundled: async () => SMALL_EXAMPLES, downloader, store, draft });
      gate.on = true;
      draft.setPaste('query', '>q\nACGT\n');
      draft.setPaste('subject', '>s\nACGT\n');
      const run = draft.submit();
      await until(() => gate.held.length === 2);
      examples.load(SIXTEEN_S.id);
      await until(() => examples.state.get().saved[SIXTEEN_S.id] != null);
      // The set is there and could go into the form; the inputs that Run LOSAT reads are still those of the press.
      await later(20);
      expect(draft.state.get().query.paste).toBe('>q\nACGT\n');
      if (cancelled) examples.cancel();
      gate.release();
      expect((await run).ok).toBe(true);
      expect(queued).toEqual(['>q\nACGT\n']);
      await examples.idle();
      await draft.idle();
      expect(examples.state.get().loaded?.id).toBe(cancelled ? undefined : SIXTEEN_S.id);
      expect(draft.state.get().query.paste === '>q\nACGT\n').toBe(cancelled);
    });

    it('waits for the options that a validation asked again', async () => {
      const fail = { describe: true };
      const gate = newGate();
      const { draft } = setup(fail, gate, { describe: true });
      const availability = new Availability({ draft, dataWorkerEnded: never });
      draft.setPaste('query', '>q\nACGT\n');
      draft.setPaste('subject', '>s\nACGT\n');
      await draft.idle();
      expect(availability.state.get()).toEqual({ problem: SERIAL });
      expect(draft.state.get().validation.state).toBe('ok');
      fail.describe = false;
      gate.on = true;
      // A validation that the engine answers (of an edit) asks the options again.
      draft.setField('-evalue', '1');
      await until(() => gate.held.length === 1 && draft.state.get().validation.state === 'ok');
      const answer = Promise.race([availability.recheck(), later(50).then(() => 'did not wait')]);
      expect(await answer).toBe('did not wait');
      const rechecked = availability.recheck();
      gate.release();
      expect(await rechecked).toBeUndefined();
    });
  });

  // The fifth review, L2 (2026-11-19): a row refused with "Reload the page" kept it once Run LOSAT brought LOSAT back.
  it('an Example refused while the engine could not answer says nothing once Run LOSAT brought LOSAT back', async () => {
    const { fail, draft } = await pastedWhileUnavailable();
    const availability = new Availability({ draft, dataWorkerEnded: never });
    const downloader = new FakeFileDownloader({});
    const examples = new ExampleLoader({ bundled: async () => SMALL_EXAMPLES, downloader, store: new MemoryExampleStore({ persistent: true, now: () => 0 }), draft, availability });
    examples.load('refseq-16s-bacteria');
    await examples.idle();
    expect(examples.state.get().load).toEqual({
      id: 'refseq-16s-bacteria',
      progress: { state: 'failed', message: `${SERIAL}. Reload the page.`, unavailable: true },
    });
    back(fail);
    expect(await draft.submit()).toEqual({ ok: true, runIds: ['r0'] });
    expect(availability.state.get()).toEqual({});
    expect(examples.state.get().load).toBeUndefined();
    expect(downloader.requests).toEqual([]);
  });

  /**
   * The search form, WindowMasker's and Masking's, whose questions fail while `fail.tools` (the search form's: its flags) is
   * set, and the queue's runs: the engine starts each that a press makes. `worker` is the Engine worker, which checks the
   * tools' words: `busy` while the queue holds a job, and what is asked while its `gate` is on is answered at the release.
   */
  function forms(fail: { describe?: boolean; validate?: boolean; tools?: boolean }) {
    const fake = new FakeEngine();
    const asked = { windowmasker: 0, masking: 0 };
    const runs = newRuns();
    const worker = { busy: false, gate: newGate() };
    const deps = (tab: keyof typeof asked) => {
      const guarded = <T>(answer: () => Promise<T>): Promise<T> => {
        asked[tab]++;
        return fail.tools === true ? Promise.reject(new UnavailableError(SERIAL)) : answer();
      };
      return {
        engine: {
          describeTool: (tool: ToolId) => guarded(() => fake.describeTool(tool)),
          start: (argv: readonly string[]) => fake.start(argv),
          validateTool: async (argv: readonly string[]) => {
            if (worker.gate.on) await new Promise<void>((resolve) => worker.gate.held.push(resolve));
            return guarded(() => fake.validateTool(argv));
          },
        },
        data: {
          inflateToSessionFile: async (file: File) => ({ name: file.name, size: file.size, file }),
          dropSessionFile: async () => undefined,
          getToolOutputFile: () => Promise.reject(new Error('no run here')),
        },
        enqueueToolAll: async (): Promise<EnqueueAllResult> => {
          if (fail.tools === true) return { ok: false, reason: 'unavailable', message: withRemedy(SERIAL), problem: SERIAL };
          runs.run();
          return { ok: true, runIds: ['run'] };
        },
        isBusy: () => worker.busy,
        hasStarted: () => worker.busy && runs.hasStarted(),
        debounceMs: 0,
      };
    };
    const { draft } = setup(fail, newGate(), {}, runs.run);
    const tools = [new ToolDraft(deps('windowmasker')), new MaskingDraft(deps('masking'))] as const;
    return { draft, tools, asked, runs, worker, availability: new Availability({ draft, tools, runs: runs.state, dataWorkerEnded: never }) };
  }

  /** Those forms, once Search and Masking can run and WindowMasker's check found LOSAT unavailable, which now works again. */
  async function windowMaskerUnavailable() {
    const fail = { validate: false, tools: false };
    const all = forms(fail);
    const { draft, tools: [windowMasker, masking], availability } = all;
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    masking.setFastaPaste('>q\nACGT\n');
    await draft.idle();
    await until(() => masking.state.get().validation.state === 'ok');
    fail.tools = true;
    windowMasker.setFastaPaste('>q\nACGT\n');
    await until(() => windowMasker.state.get().validation.state === 'unavailable');
    fail.tools = false;
    expect([unavailableOf(draft.state.get()), windowMasker.unavailable(), masking.unavailable()]).toEqual([undefined, SERIAL, undefined]);
    expect(availability.state.get()).toEqual({ problem: SERIAL });
    return { ...all, fail, windowMasker, masking };
  }

  // The page said "Reload the page" after a run of a tool, though a reload loses the run's results: only the search form's
  // answers asked the tools again, never a tool's the search form (line WPUB, 2026-12-21).
  it('once a press of a tool finds that LOSAT works, the other forms ask again, and the page no longer says to reload', async () => {
    const fail = { describe: true, validate: true, tools: true };
    const { draft, tools, availability } = forms(fail);
    for (const tool of tools) tool.ensureLoaded();
    await draft.idle();
    await settle();
    const [windowMasker, masking] = tools;
    expect([unavailableOf(draft.state.get()), windowMasker.unavailable(), masking.unavailable()]).toEqual([SERIAL, SERIAL, SERIAL]);
    expect(availability.state.get()).toEqual({ problem: SERIAL });

    fail.describe = fail.validate = fail.tools = false;
    masking.setFastaPaste('>q\nACGT\n');
    expect(await masking.submit()).toEqual({ ok: true, runIds: ['run'] });
    // The press read its options again too, as Search's does.
    expect(masking.state.get().description?.tool).toBe('dustmasker');
    await draft.idle();
    await settle();
    expect(draft.state.get().description?.program).toBe('blastn');
    expect(windowMasker.unavailable()).toBeUndefined();
    expect(availability.state.get()).toEqual({});
  });

  // "Reload the page" stayed above the results of a search that completed: the form that ran had no problem, so no answer of
  // its own made WindowMasker ask again (line WPUB's second review, finding 1, 2026-12-21).
  for (const [what, run] of [
    ['a search', ({ draft }) => draft.submit()],
    ['a run of Masking', ({ masking }) => masking.submit()],
    ['a run that no form made (Make database)', ({ runs }) => runs.run()],
    ['the self-test', ({ runs }) => runs.selfTest()],
  ] as const satisfies ReadonlyArray<readonly [string, (all: Awaited<ReturnType<typeof windowMaskerUnavailable>>) => unknown]>) {
    it(`once the engine started ${what}, a form that still has a problem asks again, and the page no longer says to reload`, async () => {
      const all = await windowMaskerUnavailable();
      await run(all);
      await until(() => all.windowMasker.state.get().validation.state === 'ok');
      expect(all.windowMasker.unavailable()).toBeUndefined();
      expect(all.availability.state.get()).toEqual({});
    });
  }

  it('the changes of a run that the engine started before ask nothing; the answer to a change of a form and the next run do', async () => {
    const { draft, windowMasker, masking, fail, asked, runs, availability } = await windowMaskerUnavailable();
    runs.run();
    await until(() => windowMasker.state.get().validation.state === 'ok');
    fail.tools = true;
    windowMasker.setFastaPaste('>q\nACGTACGT\n');
    masking.setFastaPaste('>q\nACGTACGT\n');
    await until(() => [windowMasker, masking].every((form) => form.state.get().validation.state === 'unavailable'));
    const before = { ...asked };
    runs.becomes('finalizing');
    runs.becomes('completed');
    await later(20);
    expect(asked).toEqual(before);
    expect(availability.state.get()).toEqual({ problem: SERIAL });

    fail.tools = false;
    masking.setFastaPaste('>q\nACGT\n');
    await until(() => windowMasker.state.get().validation.state === 'ok');
    await draft.idle();
    expect(availability.state.get()).toEqual({});

    // LOSAT is away once more, and only the second run says that it works again.
    fail.tools = true;
    windowMasker.setFastaPaste('>q\nACGTACGT\n');
    await until(() => windowMasker.state.get().validation.state === 'unavailable');
    fail.tools = false;
    runs.run();
    await until(() => windowMasker.state.get().validation.state === 'ok');
    expect(availability.state.get()).toEqual({});
  });

  it('the searches of a self-test after its first and its end ask nothing; the next self-test does', async () => {
    const { windowMasker, fail, asked, runs } = await windowMaskerUnavailable();
    runs.selfTest();
    await until(() => windowMasker.state.get().validation.state === 'ok');
    fail.tools = true;
    windowMasker.setFastaPaste('>q\nACGTACGT\n');
    await until(() => windowMasker.state.get().validation.state === 'unavailable');
    const before = asked.windowmasker;
    runs.state.set({ ...runs.state.get() });
    runs.selfTestEnds();
    await later(20);
    expect(asked.windowmasker).toBe(before);
    fail.tools = false;
    runs.selfTest();
    await until(() => windowMasker.state.get().validation.state === 'ok');
  });

  // The queue checks a search on the Data worker, and a tool's run behind another not at all; the run needs the Engine worker's
  // own download of the engine file. "Reload the page" went as the queue took the run, and came back as the run failed (line
  // WPUB's third review, finding 1, 2026-12-21).
  it('a run that the engine cannot start, as its file still does not download, changes nothing that the page says', async () => {
    const { windowMasker, worker, runs, fail, asked, availability } = await windowMaskerUnavailable();
    fail.tools = true;
    const said: unknown[] = [];
    availability.state.subscribe((state) => said.push(state));
    const before = asked.windowmasker;
    runs.take();
    worker.busy = worker.gate.on = true;
    // An edit and an Example ask during that run: their checks wait for it.
    windowMasker.setFastaPaste('>q\nACGTACGT\n');
    await until(() => worker.gate.held.length === 1);
    let answer: string | undefined = 'none yet';
    const rechecked = availability.recheck().then((problem) => (answer = problem));
    await later(20);
    expect(answer).toBe('none yet');
    expect(said).toEqual([]);

    runs.becomes('failed');
    worker.busy = false;
    worker.gate.release();
    await rechecked;
    expect(answer).toBe(SERIAL);
    expect(windowMasker.state.get().validation).toEqual({ state: 'unavailable', message: SERIAL });
    // The edit's check alone: the failed run asked nothing.
    expect(asked.windowmasker - before).toBe(1);
    expect(said).toEqual([]);
  });

  it('a check asked before the engine started the run in front of it leaves nothing open once the run starts', async () => {
    const { windowMasker, worker, runs, availability } = await windowMaskerUnavailable();
    runs.take();
    worker.busy = worker.gate.on = true;
    windowMasker.setFastaPaste('>q\nACGTACGT\n');
    await until(() => worker.gate.held.length === 1);
    const rechecked = availability.recheck();
    await settle();
    expect(availability.state.get()).toEqual({ problem: SERIAL });

    runs.becomes('running');
    expect(await rechecked).toBeUndefined();
    expect(windowMasker.state.get().validation).toEqual({ state: 'checking' });
    expect(availability.state.get()).toEqual({});
    worker.busy = false;
    worker.gate.release();
    await until(() => windowMasker.state.get().validation.state === 'ok');
  });

  // An Example pressed then was refused with "Reload the page", though the check answered a moment later.
  it('the problem that an Example decides on waits for the check that a change of a tool asked again', async () => {
    const { windowMasker, worker, availability } = await windowMaskerUnavailable();
    worker.gate.on = true;
    windowMasker.setFastaPaste('>q\nACGTACGT\n');
    await until(() => worker.gate.held.length === 1);
    expect(availability.state.get()).toEqual({ problem: SERIAL });
    const rechecked = availability.recheck();
    await settle();
    worker.gate.release();
    expect(await rechecked).toBeUndefined();
  });

  // The Engine worker answers the check at the end of the run, which may take hours; the run itself shows that LOSAT works.
  for (const [when, starts] of [
    ['asked during a run', false],
    ['asked as the engine started the run', true],
  ] as const) {
    it(`the problem that an Example decides on does not wait for a check behind a run (${when})`, async () => {
      const all = await windowMaskerUnavailable();
      all.worker.busy = all.worker.gate.on = true;
      if (starts) all.runs.run();
      else all.runs.hasStarted = () => true;
      let answer: string | undefined = 'none yet';
      void all.availability.recheck().then((problem) => (answer = problem));
      await until(() => answer !== 'none yet');
      expect(answer).toBeUndefined();
      await until(() => all.worker.gate.held.length > 0);
      expect(all.windowMasker.state.get().validation).toEqual({ state: 'checking' });
      expect(all.availability.state.get()).toEqual({});
      all.worker.busy = false;
      all.worker.gate.release();
      await until(() => all.windowMasker.state.get().validation.state === 'ok');
    });
  }

  // A form that is asked again keeps its problem until it is answered; if it did not, each form asked again would read as one
  // that works, and the forms would ask each other without end.
  it('while LOSAT stays unavailable, a form that asks again makes no other form ask, and the page goes on saying to reload', async () => {
    // The options are read, and each check fails.
    const fail = { validate: false, tools: false };
    const { draft, tools, asked, availability } = forms(fail);
    for (const tool of tools) tool.ensureLoaded();
    await draft.idle();
    await settle();
    fail.validate = fail.tools = true;
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    for (const tool of tools) tool.setFastaPaste('>q\nACGT\n');
    await draft.idle();
    await later(20);
    expect(availability.state.get()).toEqual({ problem: SERIAL });
    const before = { ...asked };
    const said: unknown[] = [];
    availability.state.subscribe((state) => said.push(state));
    expect(await tools[1].submit()).toEqual({ ok: false, message: withRemedy(SERIAL) });
    tools[1].setField('-window', '10');
    await later(50);
    // The press's check and the change's.
    expect(asked.masking - before.masking).toBe(2);
    expect(asked.windowmasker - before.windowmasker).toBe(0);
    expect(said).toEqual([]);

    // An Example asks every form: each once.
    expect(await availability.recheck()).toBe(SERIAL);
    await later(50);
    expect(asked.masking - before.masking).toBe(3);
    expect(asked.windowmasker - before.windowmasker).toBe(1);
    expect(said).toEqual([]);
  });

  it('a question that LOSAT could not answer keeps its reason while it is asked again, until it is answered or no longer asked', () => {
    const failed = unavailableAfter(undefined, [question('options', false), question('check', false, SERIAL)]);
    expect(failed).toEqual({ check: { message: SERIAL, asked: false } });
    expect(unavailableOf({ unavailable: failed })).toBe(SERIAL);
    const asked = unavailableAfter(failed, [question('options', true), question('check', true)]);
    expect(asked).toEqual({ check: { message: SERIAL, asked: true } });
    // Another reason than before is the one that stands.
    expect(unavailableAfter(asked, [question('check', false, 'HTTP 503')])).toEqual({ check: { message: 'HTTP 503', asked: false } });
    expect(unavailableAfter(asked, [question('check', false)])).toBeUndefined();
    expect(unavailableAfter(asked, [question('options', true)])).toBeUndefined();
  });

  it('a Data worker that ended is not asked again', async () => {
    const STOPPED = 'The part of LOSAT that keeps the results stopped';
    const { draft, calls } = setup({ index: true });
    let end: (error: Error) => void = () => undefined;
    const availability = new Availability({ draft, dataWorkerEnded: new Promise((resolve) => (end = resolve)) });
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    end(new UnavailableError(STOPPED));
    await Promise.resolve();
    const reads = calls.index;
    expect(await availability.recheck()).toBe(STOPPED);
    expect(calls.index).toBe(reads);
  });
});

describe('the remedy', () => {
  it('ends the message as a sentence, and says what a reload loses', () => {
    expect(withRemedy(SERIAL)).toBe(`${SERIAL}. Reload the page.`);
    expect(withRemedy('The part of LOSAT that keeps the results stopped.', false)).toBe('The part of LOSAT that keeps the results stopped. Reload the page.');
    expect(withRemedy('The part of LOSAT that keeps the results stopped.', true)).toBe(
      'The part of LOSAT that keeps the results stopped. Reload the page; the results of this session are then lost.',
    );
  });

  it('comes after a first step that costs nothing, when there is one', () => {
    expect(withRemedy('It could not be loaded', false, 'Press it again.')).toBe(
      'It could not be loaded. Press it again. If that does not help, reload the page.',
    );
    expect(withRemedy('It could not be loaded', true, 'Press it again.')).toBe(
      'It could not be loaded. Press it again. If that does not help, reload the page; the results of this session are then lost.',
    );
  });

  it('is given only for a part of LOSAT that is unavailable, also after the error crossed a worker', () => {
    const crossed = new Error(SERIAL);
    crossed.name = 'UnavailableError';
    expect(failureSentence(crossed)).toBe(`${SERIAL}. Reload the page.`);
    expect(failureSentence(new Error('LOSAT engine error: x'))).toBe('LOSAT engine error: x');
  });

  it('never throws, for a reason whose name or message cannot be read (the words of a failed run)', () => {
    const { proxy, revoke } = Proxy.revocable({}, {});
    revoke();
    const nameThrows = Object.defineProperty(new Error('kept words'), 'name', {
      get: () => {
        throw new Error('getter');
      },
    });
    expect(failureSentence(proxy)).toBe('an error without a message');
    expect(failureSentence(nameThrows)).toBe('kept words');
    for (const reason of [proxy, nameThrows]) {
      expect(isUnavailable(reason)).toBe(false);
      expect(isFileReadError(reason)).toBe(false);
    }
  });
});

// The code of the Results tab and of the tool tabs loads apart from the page's first code (AppView): a part that could
// not be loaded is said on the page, and refuses nothing else.
describe('a part of the page whose code could not be loaded', () => {
  const never = new Promise<Error>(() => undefined);

  it('is said once, until it loads, apart from what of LOSAT is unavailable', async () => {
    const { draft } = setup({ index: true });
    const availability = new Availability({ draft, dataWorkerEnded: never });
    availability.partMissing('The makeblastdb tab');
    availability.partMissing('The Results tab');
    availability.partMissing('The makeblastdb tab');
    expect(availability.state.get()).toEqual({ missingPart: 'The makeblastdb tab could not be loaded.' });
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    // An Example reads `problem` only: a missing tab does not refuse it.
    expect(availability.state.get()).toEqual({ problem: SERIAL, missingPart: 'The makeblastdb tab could not be loaded.' });
    draft.removeSource('query', 'paste');
    availability.partLoaded('The makeblastdb tab');
    expect(availability.state.get()).toEqual({ missingPart: 'The Results tab could not be loaded.' });
    availability.partLoaded('The Results tab');
    expect(availability.state.get()).toEqual({});
  });
});
