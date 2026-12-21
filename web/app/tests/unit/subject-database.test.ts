// `Make database` on the Subject FASTA (line WUX, WUX-1b, 2026-12-01): the makeblastdb request is the command line's
// (`makeblastdb -in <what -subject reads> -dbtype prot|nucl`, `-out` only when makeblastdb needs it), one database of a
// Combined subject and none in Separate, the hand-over of "Use as Database (-db)" only for the subject it was made of, and
// Cancel, Remove and a failed run leaving the form as it was.
import { gunzipSync, gzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import type { ProgramId } from 'losat/domain';
import type { ToolRunOptions, ToolRunResult } from 'losat/ports';
import { Coordinator, type ToolRequest } from '../../src/application/coordinator';
import { SearchDraft, subjectForDatabase } from '../../src/application/draft';
import { changedFileMessage } from '../../src/domain/chosen-file';
import { SUBJECT_DB_NAME, SubjectDatabase } from '../../src/application/subject-database';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { DiskFile } from './support/disk-file';
import { NodeInflater } from './support/node-inflater';
import { runEnd } from './support/run-end';
import { until } from './support/wait';

const PROTEIN = '>p1 first\nMKVLAAGIVGLLLAAACSSQ\n>p2 second\nMSTNPKPQRKTKRNTNRRPQ\n>p3 third\nMADEEKLPPGWEKRMSRSSG\n';
const NUCLEOTIDE = '>n1\nACGTACGTACGTACGTACGTACGT\n>n2\nGGGCCCAAATTTGGGCCCAAATTT\n';

/** makeblastdb ends with status 1 and these words on its standard error (or none). */
class FailingMakeblastdb extends FakeEngine {
  constructor(private readonly stderr: string) {
    super();
  }

  override async runTool(argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
    if (argv[0] !== 'makeblastdb') return super.runTool(argv, options);
    const bytes = new TextEncoder().encode(this.stderr);
    if (options.sinks?.onStderr !== undefined && bytes.length > 0) await options.sinks.onStderr(bytes);
    return { status: 1, stdout: new Blob([]), stderr: new Blob(options.sinks?.onStderr === undefined ? [bytes] : []), files: [] };
  }
}

function setup(engine: FakeEngine = new FakeEngine(), maxInputBytes?: number, readChunkBytes?: number) {
  let token = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
    ...(maxInputBytes === undefined ? {} : { maxInputBytes }),
    ...(readChunkBytes === undefined ? {} : { readChunkBytes }),
  });
  let id = 0;
  const coordinator = new Coordinator({
    engine,
    data,
    downloader: { save: () => undefined },
    now: () => 1_700_000_000_000,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
  });
  const draft = new SearchDraft({
    engine,
    data,
    enqueueAll: (requests) => coordinator.enqueueAll(requests),
    fetcher: { fetch: async () => ({ ok: false, reason: 'not-found' }) },
    now: () => 0,
    debounceMs: 0,
  });
  const requests: ToolRequest[] = [];
  /** Called when `Make database` hands its request to the coordinator, before the coordinator answers. */
  const hooks: { onEnqueue?: () => void } = {};
  let draftSubs = 0;
  let runSubs = 0;
  const draftState = {
    get: () => draft.state.get(),
    subscribe: (listener: Parameters<typeof draft.state.subscribe>[0]) => {
      draftSubs += 1;
      const stop = draft.state.subscribe(listener);
      return () => {
        draftSubs -= 1;
        stop();
      };
    },
  };
  const runState = {
    get: () => coordinator.state.get(),
    subscribe: (listener: Parameters<typeof coordinator.state.subscribe>[0]) => {
      runSubs += 1;
      const stop = coordinator.state.subscribe(listener);
      return () => {
        runSubs -= 1;
        stop();
      };
    },
  };
  const service = new SubjectDatabase({
    draft: {
      state: draftState as unknown as SearchDraft['state'],
      subjectDatabaseInput: (subject) => draft.subjectDatabaseInput(subject),
      setSubjectDatabaseFiles: (files, names, options) => draft.setSubjectDatabaseFiles(files, names, options),
    },
    runs: runState,
    describeTool: (tool) => engine.describeTool(tool),
    enqueueTool: (request) => {
      requests.push(request);
      const queued = coordinator.enqueueTool(request);
      hooks.onEnqueue?.();
      return queued;
    },
    cancel: (runId) => coordinator.cancel(runId),
    madeDatabase: (runId) => coordinator.madeDatabase(runId),
    readToolOutputPreview: (runId, key, maxBytes) => coordinator.readToolOutputPreview(runId, key, maxBytes),
  });
  const activeSubs = () => ({ draft: draftSubs, runs: runSubs });
  return { draft, data, coordinator, service, requests, hooks, activeSubs };
}

/** The subject of `program` from `inputs` (pasted text or files), read and accepted. */
async function subjectOf(ctx: ReturnType<typeof setup>, program: ProgramId, inputs: string | readonly File[]): Promise<void> {
  ctx.draft.setProgram(program);
  if (typeof inputs === 'string') ctx.draft.setPaste('subject', inputs);
  else ctx.draft.addFiles('subject', inputs);
  await ctx.draft.idle();
  await until(() => ctx.draft.state.get().subject.sources.every((source) => source.check?.state === 'ok'));
}

const textOf = async (blob: Blob) => new TextDecoder().decode(new Uint8Array(await blob.arrayBuffer()));
const runOf = (ctx: ReturnType<typeof setup>, runId: string) => ctx.coordinator.state.get().runs.find((run) => run.snapshot.runId === runId);
/** The run of the request that `Make database` queued last. */
const lastRunId = (ctx: ReturnType<typeof setup>) => ctx.coordinator.state.get().runs.at(-1)!.snapshot.runId;
const offerOf = (ctx: ReturnType<typeof setup>) => subjectForDatabase(ctx.draft.state.get());
const expectNoSubs = (ctx: ReturnType<typeof setup>) => expect(ctx.activeSubs()).toEqual({ draft: 0, runs: 0 });
const expectIdle = (ctx: ReturnType<typeof setup>) => expect(ctx.service.state.get()).toEqual({ status: 'idle' });
const expectFasta = (ctx: ReturnType<typeof setup>) => expect(ctx.draft.state.get().subjectSource).toBe('fasta');
const expectIdleFasta = (ctx: ReturnType<typeof setup>) => {
  expectIdle(ctx);
  expectFasta(ctx);
  expectNoSubs(ctx);
};

describe('Make database: the makeblastdb request', () => {
  it.each([
    ['blastp', PROTEIN, 'prot'],
    ['blastx', PROTEIN, 'prot'],
    ['psiblast', PROTEIN, 'prot'],
    ['blastn', NUCLEOTIDE, 'nucl'],
    ['tblastn', NUCLEOTIDE, 'nucl'],
    ['tblastx', NUCLEOTIDE, 'nucl'],
  ] as const)('%s: makeblastdb -in subject.fa -dbtype %s for pasted text, as -subject reads it', async (program, text, dbtype) => {
    const ctx = setup();
    await subjectOf(ctx, program, text);
    expect(await ctx.service.make()).toBe(true);
    const request = ctx.requests[0]!;
    expect(request.argv).toEqual(['makeblastdb', '-in', 'subject.fa', '-dbtype', dbtype]);
    expect(request.directory).toHaveLength(1);
    expect(request.directory[0]!.name).toBe('subject.fa');
    expect(request.directory[0]!.origin).toEqual({ kind: 'pasted' });
    expect(await textOf(request.directory[0]!.file)).toBe(text);
  });

  it("passes the user's file as given under its own name, a .gz too, and adds -out only when the name holds a space", async () => {
    const plain = new File([PROTEIN], 'pdbaa', { type: 'text/plain' });
    const ctx = setup();
    await subjectOf(ctx, 'blastp', [plain]);
    await ctx.service.make();
    expect(ctx.requests[0]!.argv).toEqual(['makeblastdb', '-in', 'pdbaa', '-dbtype', 'prot']);
    expect(ctx.requests[0]!.directory).toEqual([{ name: 'pdbaa', file: plain, asRead: { file: plain, sourceId: expect.any(String), blocks: expect.anything() }, origin: { kind: 'picked' } }]);
    expect(await textOf(ctx.requests[0]!.directory[0]!.file)).toBe(PROTEIN);

    const gz = new File([gzipSync(PROTEIN)], 'prot.fa.gz');
    const zipped = setup();
    await subjectOf(zipped, 'blastp', [gz]);
    await zipped.service.make();
    expect(zipped.requests[0]!.argv).toEqual(['makeblastdb', '-in', 'prot.fa.gz', '-dbtype', 'prot']);
    const given = zipped.requests[0]!.directory[0]!.file;
    expect([(given as File).name, gunzipSync(new Uint8Array(await given.arrayBuffer())).toString()]).toEqual(['prot.fa.gz', PROTEIN]);

    const spaced = new File([PROTEIN], 'my prot.fa', { type: 'text/plain' });
    const named = setup();
    await subjectOf(named, 'blastp', [spaced]);
    await named.service.make();
    expect(named.requests[0]!.argv).toEqual(['makeblastdb', '-in', '"my prot.fa"', '-dbtype', 'prot', '-out', SUBJECT_DB_NAME]);
    expect(named.draft.state.get().database.selected).toBe(`run1/${SUBJECT_DB_NAME}`);
  });

  // WPUB-BIGFA (2026-12-21): a subject of more FASTA text than one input may hold; makeblastdb reads the file in place.
  it('makes a database of the file itself when it is too large to be searched as FASTA, and puts it into the Database field', async () => {
    for (const given of [new File([gzipSync(PROTEIN)], 'prot.fa.gz'), new File([PROTEIN], 'prot.fa')]) {
      const ctx = setup(new FakeEngine(), PROTEIN.length - 1);
      ctx.draft.setProgram('blastp');
      ctx.draft.addFiles('subject', [given]);
      await ctx.draft.idle();
      expect(ctx.draft.state.get().subject.sources[0]).toMatchObject({ status: 'failed', tooLarge: true, name: given.name });
      const { sourceId } = ctx.draft.state.get().subject.sources[0]!;
      expect(sourceId).toBeDefined();
      expect(offerOf(ctx)).toEqual({ kind: 'protein', sources: [{ key: 'file-1', sourceId, excluded: [] }] });
      expect(await ctx.service.make()).toBe(true);
      expect(ctx.requests[0]!.argv).toEqual(['makeblastdb', '-in', given.name, '-dbtype', 'prot']);
      // The page reads none of it at the press: beside the run, its source's reader reads it again (Firefox cuts its parts at the
      // size of the choice), and keeps that it was found changed.
      expect(ctx.requests[0]!.directory).toEqual([{ name: given.name, file: given, asRead: { file: given, sourceId }, origin: { kind: 'picked' } }]);
      expect(ctx.draft.state.get().subjectSource).toBe('database');
      expectNoSubs(ctx);
      // Not beside another input: one database is not made of both.
      ctx.draft.setSubjectSource('fasta');
      ctx.draft.addFiles('subject', [new File(['>s\nM\n'], 'small.fa')]);
      await ctx.draft.idle();
      expect(offerOf(ctx)).toBeUndefined();
    }
  });

  // Such a file is refused by makeblastdb too ("Input doesn't start with a defline or comment around line 1").
  it('offers no database of a file that is too large and does not start as FASTA, and says what it is', async () => {
    const FASTQ = '@r1\nACGT\n+\nIIII\n';
    for (const [text, lead] of [
      [FASTQ, { format: 'FASTQ' }],
      [`\uFEFF${PROTEIN}`, { mark: 'UTF-8' }],
    ] as const) {
      for (const given of [new File([text], 'reads.txt'), new File([gzipSync(text)], 'reads.txt.gz')]) {
        const ctx = setup(new FakeEngine(), 4);
        ctx.draft.addFiles('subject', [given]);
        await ctx.draft.idle();
        expect(ctx.draft.state.get().subject.sources[0]).toMatchObject({
          status: 'failed',
          tooLarge: true,
          lead,
          error: 'This input holds more than 2.1\u00A0GB of text, the most that the browser can search as FASTA.',
        });
        expect(offerOf(ctx)).toBeUndefined();
        expect(await ctx.service.make()).toBe(false);
        expect(ctx.requests).toEqual([]);
      }
    }
  });

  it('says where the database is made of several files that hold more together than one input may', async () => {
    const ctx = setup(new FakeEngine(), PROTEIN.length + 1);
    ctx.draft.setProgram('blastp');
    ctx.draft.addFiles('subject', [new File([PROTEIN], 'a.fa'), new File([PROTEIN], 'b.fa')]);
    await ctx.draft.idle();
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.service.state.get()).toMatchObject({
      status: 'failed',
      message:
        'These inputs together hold more than 2.1\u00A0GB of text, the most that the browser can search as FASTA. ' +
        'Make it in Tools > makeblastdb, then choose Use as Database (-db).',
    });
    expect(ctx.requests).toEqual([]);
  });

  it('makes one database of a Combined subject from the bytes -subject reads (subject.fa, no -out), and offers none in Separate', async () => {
    const ctx = setup();
    const a = new File(['>a1\nMKVLAAGIVGLLLAAACSSQ\n'], 'a.fa', { type: 'text/plain' });
    const b = new File(['>b1\nMSTNPKPQRKTKRNTNRRPQ\n>b2\nMADEEKLPPGWEKRMSRSSG\n'], 'b.fa', { type: 'text/plain' });
    await subjectOf(ctx, 'blastp', [a, b]);
    ctx.draft.setMode('subject', 'separate');
    expect(subjectForDatabase(ctx.draft.state.get())).toBeUndefined();
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.requests).toHaveLength(0);

    ctx.draft.setMode('subject', 'combined');
    expect(subjectForDatabase(ctx.draft.state.get())?.sources.map((source) => source.key)).toHaveLength(2);
    expect(await ctx.service.make()).toBe(true);
    const request = ctx.requests[0]!;
    expect(request.argv).toEqual(['makeblastdb', '-in', 'subject.fa', '-dbtype', 'prot']);
    expect(request.directory[0]!.origin).toEqual({ kind: 'combined', parts: ['a.fa (1 record)', 'b.fa (2 records)'] });
    expect(await textOf(request.directory[0]!.file)).toBe('>a1\nMKVLAAGIVGLLLAAACSSQ\n>b1\nMSTNPKPQRKTKRNTNRRPQ\n>b2\nMADEEKLPPGWEKRMSRSSG\n');
  });

  it('leaves out the records that the subject leaves out, as -subject does', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', PROTEIN);
    const key = ctx.draft.state.get().subject.sources[0]!.key;
    ctx.draft.setIncluded('subject', key, [1], false);
    await ctx.draft.idle();
    await ctx.service.make();
    const request = ctx.requests[0]!;
    expect(request.argv).toEqual(['makeblastdb', '-in', 'subject.fa', '-dbtype', 'prot']);
    expect(request.directory[0]!.origin).toEqual({ kind: 'combined', parts: ['pasted text without p2 (2 of 3 records)'] });
    expect(await textOf(request.directory[0]!.file)).toBe('>p1 first\nMKVLAAGIVGLLLAAACSSQ\n>p3 third\nMADEEKLPPGWEKRMSRSSG\n');

    // A .gz file with a record left out passes its uncompressed included bytes as subject.fa, not .gz.
    const gz = new File([gzipSync(PROTEIN)], 'prot.fa.gz');
    const gzExcl = setup();
    await subjectOf(gzExcl, 'blastp', [gz]);
    gzExcl.draft.setIncluded('subject', gzExcl.draft.state.get().subject.sources[0]!.key, [1], false);
    await gzExcl.draft.idle();
    expect(await gzExcl.service.make()).toBe(true);
    expect(gzExcl.requests[0]!.argv).toEqual(['makeblastdb', '-in', 'subject.fa', '-dbtype', 'prot']);
    expect(await textOf(gzExcl.requests[0]!.directory[0]!.file)).toBe('>p1 first\nMKVLAAGIVGLLLAAACSSQ\n>p3 third\nMADEEKLPPGWEKRMSRSSG\n');
  });

  it('offers nothing for empty, refused, reader-error, cannot-follow, or database-mode subjects', async () => {
    const ctx = setup();
    ctx.draft.setProgram('blastp');
    expect(offerOf(ctx)).toBeUndefined();

    // Empty FASTA (defline only, no residues): noSequenceOf is 'none'.
    ctx.draft.setPaste('subject', '>empty\n');
    await ctx.draft.idle();
    expect(offerOf(ctx)).toBeUndefined();

    // Accepted subject, then every record excluded: no offer.
    await subjectOf(ctx, 'blastp', PROTEIN);
    const key = ctx.draft.state.get().subject.sources[0]!.key;
    ctx.draft.setIncluded('subject', key, [0, 1, 2], false);
    await ctx.draft.idle();
    expect(offerOf(ctx)).toBeUndefined();

    // Restoring records offers again; switching Subject to Database hides it.
    ctx.draft.setIncluded('subject', key, [0], true);
    await ctx.draft.idle();
    expect(offerOf(ctx)).toBeDefined();
    ctx.draft.setSubjectSource('database');
    expect(offerOf(ctx)).toBeUndefined();

    // Combined subject where the second input starts without a defline (cannotFollow): no offer.
    const badCombo = setup();
    await subjectOf(badCombo, 'blastp', [
      new File(['>a1\nMKVLAAGIVGLLLAAACSSQ\n'], 'a.fa', { type: 'text/plain' }),
      new File(['MSTNPKPQRKTKRNTNRRPQ\n'], 'bare.fa', { type: 'text/plain' }),
    ]);
    badCombo.draft.setMode('subject', 'combined');
    expect(offerOf(badCombo)).toBeUndefined();
  });
});

describe('Make database: the hand-over', () => {
  it('puts the database into the Database field when the run completes, keeps the FASTA, and a search sends -db with the run named', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastx', PROTEIN);
    const sources = ctx.draft.state.get().subject.sources;
    const made = ctx.service.make();
    expect(ctx.service.state.get().status).toBe('making');
    expect(await made).toBe(true);
    let state = ctx.draft.state.get();
    // The program stays: BLASTX keeps BLASTX.
    expect(state.program).toBe('blastx');
    expect(state.subjectSource).toBe('database');
    expect(state.database.selected).toBe('run1/subject.fa');
    expect(state.database.madeBy).toBe(1);
    expect(state.subject.sources).toBe(sources);
    expectIdle(ctx);
    expectNoSubs(ctx);

    // A search with the made database: -db, no -subject; its Run details name the run that made the database.
    ctx.draft.setPaste('query', '>q1\nACGTACGTACGTACGTACGTACGTACGTACGT\n');
    await ctx.draft.idle();
    const submitted = await ctx.draft.submit();
    expect(submitted.ok).toBe(true);
    const search = await runEnd(ctx.coordinator, submitted.runIds![0]!);
    expect(search.snapshot.argv).toEqual(expect.arrayContaining(['-db', 'run1/subject.fa']));
    expect(search.snapshot.argv).not.toContain('-subject');
    expect(search.snapshot.kind !== 'tool' && search.snapshot.database?.madeBy).toBe(1);

    // "FASTA sequences" brings the card back as it was, with the button.
    ctx.draft.setSubjectSource('fasta');
    state = ctx.draft.state.get();
    expect(state.subject.sources).toBe(sources);
    expect(subjectForDatabase(state)).toBeDefined();
  });

  it('switches nothing when the subject changed while the run made the database; the run completes in Results', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', PROTEIN);
    const made = ctx.service.make();
    ctx.draft.setIncluded('subject', ctx.draft.state.get().subject.sources[0]!.key, [0], false);
    expect(await made).toBe(false);
    expect(runOf(ctx, lastRunId(ctx))?.status).toBe('completed');
    expectIdleFasta(ctx);

    // A change of the subject's molecule type is a change too (BLASTP to TBLASTN).
    const kind = setup();
    await subjectOf(kind, 'blastp', PROTEIN);
    const other = kind.service.make();
    kind.draft.setProgram('tblastn');
    expect(await other).toBe(false);
    expectIdleFasta(kind);

    // Switching Subject to Database while making leaves the user's choice untouched.
    const switched = setup();
    await subjectOf(switched, 'blastp', PROTEIN);
    const dbSwitch = switched.service.make();
    switched.draft.setSubjectSource('database');
    expect(await dbSwitch).toBe(false);
    expect(switched.draft.state.get().database.selected).toBeUndefined();
    expectNoSubs(switched);

    // Adding another input while making does not switch either.
    const added = setup();
    await subjectOf(added, 'blastp', [new File([PROTEIN], 'a.fa', { type: 'text/plain' })]);
    const more = added.service.make();
    added.draft.addFiles('subject', [new File([PROTEIN], 'b.fa', { type: 'text/plain' })]);
    expect(await more).toBe(false);
    expectIdleFasta(added);
  });

  it('Cancel ends the run, before or after it is queued, and leaves the form as it was', async () => {
    const ctx = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(ctx, 'blastp', PROTEIN);
    const made = ctx.service.make();
    await until(() => {
      const state = ctx.service.state.get();
      return state.status === 'making' && state.runId !== undefined;
    });
    const runId = lastRunId(ctx);
    ctx.service.cancel();
    expect(await made).toBe(false);
    expect((await runEnd(ctx.coordinator, runId)).status).toBe('cancelled');
    expectIdleFasta(ctx);

    // Cancel before the request is made: nothing is queued.
    const early = ctx.service.make();
    ctx.service.cancel();
    expect(await early).toBe(false);
    expect(ctx.requests).toHaveLength(1);

    // Cancel while the coordinator queues the request: the run is cancelled once it is queued.
    ctx.hooks.onEnqueue = () => ctx.service.cancel();
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.requests).toHaveLength(2);
    await until(() => lastRunId(ctx) !== runId);
    expect((await runEnd(ctx.coordinator, lastRunId(ctx))).status).toBe('cancelled');
    expectIdleFasta(ctx);
  });

  it('superseding make() before enqueue finishes does not enqueue a stale run', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', PROTEIN);
    const first = ctx.service.make();
    const second = ctx.service.make();
    expect(await first).toBe(false);
    expect(await second).toBe(true);
    expect(ctx.requests).toHaveLength(1);
    expectNoSubs(ctx);
  });

  it('Remove on the input cancels the run', async () => {
    const ctx = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(ctx, 'blastp', PROTEIN);
    const made = ctx.service.make();
    await until(() => {
      const state = ctx.service.state.get();
      return state.status === 'making' && state.runId !== undefined;
    });
    const runId = lastRunId(ctx);
    ctx.draft.removeSource('subject', ctx.draft.state.get().subject.sources[0]!.key);
    expect(await made).toBe(false);
    expect((await runEnd(ctx.coordinator, runId)).status).toBe('cancelled');
    expectIdleFasta(ctx);
  });

  it('says which run it waits for while another runs', async () => {
    const ctx = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(ctx, 'blastp', PROTEIN);
    const first = await ctx.coordinator.enqueueTool({
      tool: 'makeblastdb',
      stage: 'build',
      argv: ['makeblastdb', '-in', 'other.fa', '-dbtype', 'prot'],
      directory: [{ name: 'other.fa', file: new Blob([PROTEIN]), origin: { kind: 'pasted' } }],
    });
    const made = ctx.service.make();
    await until(() => {
      const state = ctx.service.state.get();
      return state.status === 'making' && state.waitingFor === 1;
    });
    expect(await made).toBe(true);
    expect(runOf(ctx, first.runId!)?.status).toBe('completed');
    expect(ctx.draft.state.get().database.selected).toBe('run2/subject.fa');
  });
});

describe('Make database: a failed run', () => {
  it("says makeblastdb's first line of its standard error, and offers the button again", async () => {
    const ctx = setup(new FailingMakeblastdb('\n  \nLOSAT options error: subject.fa does not match input format type\nsecond line\n'));
    await subjectOf(ctx, 'blastp', PROTEIN);
    expect(await ctx.service.make()).toBe(false);
    const state = ctx.service.state.get();
    expect(state).toMatchObject({ status: 'failed', message: 'LOSAT options error: subject.fa does not match input format type' });
    expectFasta(ctx);
    expect(offerOf(ctx)).toBeDefined();
    expectNoSubs(ctx);
  });

  it("says the run's error when makeblastdb wrote nothing to its standard error", async () => {
    const ctx = setup(new FailingMakeblastdb(''));
    await subjectOf(ctx, 'blastp', PROTEIN);
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: 'Exit status 1' });
    expectNoSubs(ctx);
  });

  it.each([
    ['the same names, lengths and size', (text: string) => text.replace('MKVLAAG', 'MSTNPKP')],
    ['one more record', (text: string) => `${text}>p4\nMKVLAAG\n`],
  ])('makes none of a file that changed on the disk: %s', async (_, edit) => {
    for (const [name, content, changed] of [
      ['prots.fa', PROTEIN, edit(PROTEIN)],
      ['prots.fa.gz', gzipSync(PROTEIN), gzipSync(edit(PROTEIN))],
    ] as const) {
      const ctx = setup();
      const file = new DiskFile(content, name);
      await subjectOf(ctx, 'blastp', [file]);
      file.now = changed;
      expect(await ctx.service.make()).toBe(false);
      expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage(name, 'card') });
      expect(ctx.requests).toHaveLength(0);
      expectFasta(ctx);
      expectNoSubs(ctx);
    }
  });

  it('makes none of a file that changes while its run waits, and says so on the card', async () => {
    const ctx = setup();
    const file = new DiskFile(PROTEIN, 'prots.fa');
    await subjectOf(ctx, 'blastp', [file]);
    ctx.hooks.onEnqueue = () => (file.now = `${PROTEIN}>p4\nMKVLAAG\n`);
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('prots.fa', 'card') });
    expect(runOf(ctx, lastRunId(ctx))).toMatchObject({ status: 'failed', record: { error: changedFileMessage('prots.fa', 'card') } });
    expectFasta(ctx);
    expectNoSubs(ctx);
  });

  it('makes none of a file too large to search that grows while its run waits (Firefox), and says so on the card', async () => {
    const ctx = setup(new FakeEngine(), PROTEIN.length - 1);
    const file = new DiskFile(PROTEIN, 'prots.fa');
    ctx.draft.setProgram('blastp');
    ctx.draft.addFiles('subject', [file]);
    await ctx.draft.idle();
    expect(ctx.draft.state.get().subject.sources[0]).toMatchObject({ tooLarge: true });
    ctx.hooks.onEnqueue = () => (file.now = `${PROTEIN}>p4\nMKVLAAG\n`);
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('prots.fa', 'card') });
    expect(runOf(ctx, lastRunId(ctx))).toMatchObject({ status: 'failed', record: { error: changedFileMessage('prots.fa', 'card') } });
    expectFasta(ctx);
    expectNoSubs(ctx);
  });

  // A file found changed stays refused until it is chosen again, in every browser: the one too large to search too, whose
  // source the page keeps for that.
  type Content = string | Uint8Array;
  it.each([
    ['grows, and its length is put back (Firefox)', (file: DiskFile, grown: Content) => (file.now = grown), (file: DiskFile, content: Content) => (file.now = content)],
    ['is refused by the browser, then read again (Chromium, WebKit)', (file: DiskFile) => (file.refuse = 'all'), (file: DiskFile) => (file.refuse = 'no')],
  ])('makes none of a file too large to search that %s, until it is chosen again', async (_, change, undo) => {
    for (const [name, content, grown] of [
      ['prots.fa', PROTEIN, `${PROTEIN}>p4\nMKVLAAG\n`],
      ['prots.fa.gz', gzipSync(PROTEIN), gzipSync(`${PROTEIN}>p4\nMKVLAAG\n`)],
    ] as const) {
      const ctx = setup(new FakeEngine(), PROTEIN.length - 1);
      const file = new DiskFile(content, name);
      ctx.draft.setProgram('blastp');
      ctx.draft.addFiles('subject', [file]);
      await ctx.draft.idle();
      expect(ctx.draft.state.get().subject.sources[0]).toMatchObject({ tooLarge: true });
      change(file, grown);
      expect(await ctx.service.make()).toBe(false);
      undo(file, content);
      expect(await ctx.service.make()).toBe(false);
      expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage(name, 'card') });
      // Chosen again, it is a new file: its database is made.
      ctx.draft.removeSource('subject', ctx.draft.state.get().subject.sources[0]!.key);
      ctx.draft.addFiles('subject', [new DiskFile(content, name)]);
      await ctx.draft.idle();
      expect(await ctx.service.make()).toBe(true);
      expectNoSubs(ctx);
    }
  });

  it('makes none of a file with a record left out that grew on the disk (Firefox cuts its blocks at the size of the choice)', async () => {
    const ctx = setup(new FakeEngine(), undefined, 16);
    const file = new DiskFile(PROTEIN, 'prots.fa');
    await subjectOf(ctx, 'blastp', [file]);
    ctx.draft.setIncluded('subject', ctx.draft.state.get().subject.sources[0]!.key, [1], false);
    await ctx.draft.idle();
    file.now = `${PROTEIN}>p4\nMKVLAAG\n`;
    expect(await ctx.service.make()).toBe(false);
    // subject.fa holds the records that were read, and the file is read whole beside the run.
    expect(await textOf(ctx.requests[0]!.directory[0]!.file)).toBe('>p1 first\nMKVLAAGIVGLLLAAACSSQ\n>p3 third\nMADEEKLPPGWEKRMSRSSG\n');
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('prots.fa', 'card') });
    expect(runOf(ctx, lastRunId(ctx))).toMatchObject({ status: 'failed', record: { error: changedFileMessage('prots.fa', 'card') } });
    expectFasta(ctx);
    expectNoSubs(ctx);
  });

  it('refuses a file name containing a double quote before enqueuing', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', [new File([PROTEIN], 'bad"name.fa', { type: 'text/plain' })]);
    expect(await ctx.service.make()).toBe(false);
    const state = ctx.service.state.get();
    expect(state.status).toBe('failed');
    expect(state.status === 'failed' && state.message).toContain('cannot be in -in');
    expect(ctx.requests).toHaveLength(0);
    expectFasta(ctx);
    expectNoSubs(ctx);
  });
});

describe('SearchDraft.subjectDatabaseInput', () => {
  it('refuses a subject that is no longer the one offered', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', PROTEIN);
    const offer = subjectForDatabase(ctx.draft.state.get())!;
    ctx.draft.setIncluded('subject', offer.sources[0]!.key, [2], false);
    await expect(ctx.draft.subjectDatabaseInput(offer)).rejects.toThrow('the subject changed');
  });

  it('holds the sources while it reads them: a Remove meanwhile does not take the bytes away', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', PROTEIN);
    const offer = subjectForDatabase(ctx.draft.state.get())!;
    const input = ctx.draft.subjectDatabaseInput(offer);
    ctx.draft.removeSource('subject', offer.sources[0]!.key);
    const { name, file } = await input;
    expect(name).toBe('subject.fa');
    expect(await textOf(file)).toBe(PROTEIN);
  });
});
