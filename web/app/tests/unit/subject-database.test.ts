// `Make database` on the Subject FASTA (line WUX, WUX-1b, 2026-12-01): the makeblastdb request is the command line's
// (`makeblastdb -in <what -subject reads> -dbtype prot|nucl`, `-out` only when makeblastdb needs it), one database of a
// Combined subject and none in Separate, the hand-over of "Use as Database (-db)" only for the subject it was made of, and
// Cancel, Remove and a failed run leaving the form as it was.
import { gzipSync } from 'node:zlib';
import { describe, expect, it, vi } from 'vitest';
import { blockMark, EngineStoppedError, sha256Hex } from 'losat';
import type { ProgramId } from 'losat/domain';
import { RunFileChangedError, type InputChecker, type ToolRunOptions, type ToolRunResult } from 'losat/ports';
import { Coordinator, type ToolRequest } from '../../src/application/coordinator';
import { SearchDraft, subjectForDatabase } from '../../src/application/draft';
import { SUBJECT_DB_NAME, SubjectDatabase } from '../../src/application/subject-database';
import { changedFileMessage } from '../../src/domain/chosen-file';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { htmlShownText } from '../../src/domain/outfmt0-html';
import MakeDatabase from '../../src/ui/MakeDatabase.vue';
import { makeDatabaseWaiting } from '../../src/ui/run-phase';
import { DiskFile } from './support/disk-file';
import { NodeInflater } from './support/node-inflater';
import { runEnd } from './support/run-end';
import { renderHtml } from './support/ssr';
import { settle, until } from './support/wait';

const PROTEIN = '>p1 first\nMKVLAAGIVGLLLAAACSSQ\n>p2 second\nMSTNPKPQRKTKRNTNRRPQ\n>p3 third\nMADEEKLPPGWEKRMSRSSG\n';
const NUCLEOTIDE = '>n1\nACGTACGTACGTACGTACGTACGT\n>n2\nGGGCCCAAATTTGGGCCCAAATTT\n';

/** blast_formatter (an output made from a run's archive) waits until the test lets it go. */
class HeldFormatter extends FakeEngine {
  release!: () => void;
  private readonly held = new Promise<void>((resolve) => (this.release = resolve));

  override async runTool(argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
    if (argv[0] === 'blast_formatter') await this.held;
    return super.runTool(argv, options);
  }
}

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

function setup(engine: FakeEngine = new FakeEngine(), maxInputBytes?: number, checker: InputChecker = new FakeInputChecker()) {
  let token = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker,
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
    ...(maxInputBytes === undefined ? {} : { maxInputBytes }),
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
    runInput: (revisionIds) => coordinator.runInput(revisionIds),
    digest: sha256Hex,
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
      subjectDatabaseInput: (subject, onReading) => draft.subjectDatabaseInput(subject, onReading),
      setSubjectDatabaseFiles: (files, names, options) => draft.setSubjectDatabaseFiles(files, names, options),
    },
    runs: runState,
    describeTool: (tool) => engine.describeTool(tool),
    enqueueTool: (request, onQueued, wanted) => {
      requests.push(request);
      const queued = coordinator.enqueueTool(request, onQueued, wanted);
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

/** The user's file in the request, with the mark of its one block (DataService: a .gz that was unpacked has blocks of 1 MiB). */
const chosen = async (file: File, blockMiB = 8) => ({
  name: file.name,
  file,
  blocks: { blockBytes: blockMiB * 1024 * 1024, marks: [blockMark(new Uint8Array(await file.arrayBuffer()))] },
  origin: { kind: 'picked' },
});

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
/** What MakeDatabase.vue says that the job waits for (makeDatabaseWaiting), from the state that the job gives the page. */
const waitingWords = (ctx: ReturnType<typeof setup>) => {
  const job = ctx.service.state.get();
  return job.status === 'making' ? makeDatabaseWaiting(job, ctx.service.runs.get()) : undefined;
};
/**
 * Every line that MakeDatabase.vue shows while the job makes its database, from the press on, in order and once each time it
 * changes: what it waits for, else "Making the database". Read as the page reads it: after a change of the job or of the
 * coordinator's state, once the step that made it has ended (Vue updates the page in a microtask).
 */
function linesShown(ctx: ReturnType<typeof setup>): { readonly lines: readonly string[]; readonly stop: () => void } {
  const lines: string[] = [];
  let due = false;
  const read = () => {
    due = false;
    if (ctx.service.state.get().status !== 'making') return;
    const line = waitingWords(ctx) ?? 'Making the database';
    if (lines.at(-1) !== line) lines.push(line);
  };
  const look = () => {
    if (due) return;
    due = true;
    queueMicrotask(read);
  };
  const stops = [ctx.service.state.subscribe(look), ctx.coordinator.state.subscribe(look)];
  return { lines, stop: () => stops.forEach((stop) => stop()) };
}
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
    expect(ctx.requests[0]!.directory).toEqual([await chosen(plain)]);

    const gz = new File([gzipSync(PROTEIN)], 'prot.fa.gz');
    const zipped = setup();
    await subjectOf(zipped, 'blastp', [gz]);
    await zipped.service.make();
    expect(zipped.requests[0]!.argv).toEqual(['makeblastdb', '-in', 'prot.fa.gz', '-dbtype', 'prot']);
    expect(zipped.requests[0]!.directory[0]!.file).toBe(gz);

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
      expect(offerOf(ctx)).toEqual({ kind: 'protein', sources: [{ key: 'file-1', excludedKeys: new Set() }] });
      expect(await ctx.service.make()).toBe(true);
      expect(ctx.requests[0]!.argv).toEqual(['makeblastdb', '-in', given.name, '-dbtype', 'prot']);
      expect(ctx.requests[0]!.directory).toEqual([await chosen(given)]);
      expect(ctx.draft.state.get().subjectSource).toBe('database');
      expectNoSubs(ctx);
      // Not beside another input: one database is not made of both.
      ctx.draft.setSubjectSource('fasta');
      ctx.draft.addFiles('subject', [new File(['>s\nM\n'], 'small.fa')]);
      await ctx.draft.idle();
      expect(offerOf(ctx)).toBeUndefined();
    }
  });

  // The records of such a subject were read, but the engine cannot hold them to search them: makeblastdb needs far less.
  it('makes a database of a subject whose check ran out of memory: of the file itself, or of the records left in', async () => {
    for (const [given, blockMiB] of [
      [new File([PROTEIN], 'prot.fa'), 8],
      [new File([gzipSync(PROTEIN)], 'prot.fa.gz'), 1],
    ] as const) {
      const ctx = setup(new FakeEngine(), undefined, { check: () => Promise.reject(new EngineStoppedError('full', { outOfMemory: true })) });
      ctx.draft.setProgram('blastp');
      ctx.draft.addFiles('subject', [given]);
      await ctx.draft.idle();
      expect(ctx.draft.state.get().subject.sources[0]).toMatchObject({ status: 'ready', check: { state: 'error', tooLarge: true } });
      expect(offerOf(ctx)).toMatchObject({ kind: 'protein', sources: [{ key: 'file-1', excludedKeys: new Set() }] });
      expect(await ctx.service.make()).toBe(true);
      expect(ctx.requests[0]!.directory).toEqual([await chosen(given, blockMiB)]);
      expect(ctx.draft.state.get().subjectSource).toBe('database');
      ctx.draft.setSubjectSource('fasta');
      ctx.draft.setIncluded('subject', 'file-1', [0], false);
      await ctx.draft.idle();
      expect(await ctx.service.make()).toBe(true);
      expect(await ctx.requests[1]!.directory![0]!.file.text()).toBe(PROTEIN.slice(PROTEIN.indexOf('>p2')));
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
    const ctx = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(ctx, 'blastp', PROTEIN);
    const made = ctx.service.make();
    await until(() => 'runId' in ctx.service.state.get());
    ctx.draft.setIncluded('subject', ctx.draft.state.get().subject.sources[0]!.key, [0], false);
    expect(await made).toBe(false);
    expect(runOf(ctx, lastRunId(ctx))?.status).toBe('completed');
    expectIdleFasta(ctx);

    // A change of the subject's molecule type is a change too (BLASTP to TBLASTN).
    const kind = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(kind, 'blastp', PROTEIN);
    const other = kind.service.make();
    await until(() => 'runId' in kind.service.state.get());
    kind.draft.setProgram('tblastn');
    expect(await other).toBe(false);
    expectIdleFasta(kind);

    // Switching Subject to Database while making leaves the user's choice untouched.
    const switched = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(switched, 'blastp', PROTEIN);
    const dbSwitch = switched.service.make();
    await until(() => 'runId' in switched.service.state.get());
    switched.draft.setSubjectSource('database');
    expect(await dbSwitch).toBe(false);
    expect(switched.draft.state.get().database.selected).toBeUndefined();
    expectNoSubs(switched);

    // Adding another input while making does not switch either.
    const added = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(added, 'blastp', [new File([PROTEIN], 'a.fa', { type: 'text/plain' })]);
    const more = added.service.make();
    await until(() => 'runId' in added.service.state.get());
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

    // Cancel while the coordinator checks the request: no run is queued.
    ctx.hooks.onEnqueue = () => ctx.service.cancel();
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.requests).toHaveLength(2);
    await settle();
    expect(lastRunId(ctx)).toBe(runId);
    expectIdleFasta(ctx);
  });

  it('leaves no run behind when the form offers another subject before the run is queued', async () => {
    const changes: ReadonlyArray<(ctx: ReturnType<typeof setup>) => void> = [
      (ctx) => ctx.draft.setProgram('tblastn'),
      (ctx) => ctx.draft.addFiles('subject', [new File([PROTEIN], 'b.fa')]),
      (ctx) => ctx.draft.setSubjectSource('database'),
      (ctx) => ctx.draft.setIncluded('subject', 'file-1', [0], false),
      (ctx) => ctx.draft.setPaste('subject', '>new\nMKVL\n'),
    ];
    for (const change of changes) {
      // While the input is read, and while the coordinator checks the request.
      for (const requests of [0, 1]) {
        const ctx = setup();
        await subjectOf(ctx, 'blastp', change === changes.at(-1) ? PROTEIN : [new File([`${PROTEIN}>b\nMKVL\n`], 'a.fa')]);
        if (requests === 1) ctx.hooks.onEnqueue = () => change(ctx);
        const making = ctx.service.make();
        if (requests === 0) change(ctx);
        expect(await making).toBe(false);
        await settle();
        expect(ctx.coordinator.state.get().runs).toEqual([]);
        expect(ctx.requests).toHaveLength(requests);
        expectIdle(ctx);
      }
    }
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

  it('superseding make() while the coordinator queues the request leaves nothing of the first job watching the runs', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', PROTEIN);
    let second: Promise<boolean> | undefined;
    // The second press comes after the first job has handed its request over and before the coordinator queues it: the first
    // job is replaced before its run gets an id.
    ctx.hooks.onEnqueue = () => {
      delete ctx.hooks.onEnqueue;
      second = ctx.service.make();
    };
    const first = ctx.service.make();
    expect(await first).toBe(false);
    expect(await second).toBe(true);
    expect(ctx.requests).toHaveLength(2);
    // The first job had no run yet, and gets none.
    expect(ctx.coordinator.state.get().runs).toHaveLength(1);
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

  it('says only that it makes the database while nothing else has the engine, never that it waits for its own run', async () => {
    const ctx = setup(new FakeEngine({ phaseDelayMs: 20 }));
    await subjectOf(ctx, 'blastp', PROTEIN);
    const shown = linesShown(ctx);
    expect(await ctx.service.make()).toBe(true);
    shown.stop();
    expect(shown.lines).toEqual(['Making the database']);
    expect(ctx.draft.state.get().database.selected).toBe('run1/subject.fa');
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
    const shown = linesShown(ctx);
    const made = ctx.service.make();
    await until(() => {
      const state = ctx.service.state.get();
      return state.status === 'making' && state.queued === true;
    });
    // From the press, also while the job reads the subject before its run is queued.
    expect(shown.lines).toEqual(['Waiting for run 1']);
    expect(await made).toBe(true);
    shown.stop();
    expect(runOf(ctx, first.runId!)?.status).toBe('completed');
    expect(ctx.draft.state.get().database.selected).toBe('run2/subject.fa');
  });

  it('says that it waits for the self-test while the self-test has the engine, and makes the database when it has ended', async () => {
    const ctx = setup();
    await subjectOf(ctx, 'blastp', PROTEIN);
    let end!: () => void;
    const ended = new Promise<void>((resolve) => (end = resolve));
    const selfTest = ctx.coordinator.withEngine(new AbortController(), async (onStart) => {
      onStart();
      await ended;
    });
    const shown = linesShown(ctx);
    const made = ctx.service.make();
    await until(() => {
      const state = ctx.service.state.get();
      return state.status === 'making' && state.runId !== undefined;
    });
    // Before, only a run ahead was looked for: none is, so the page said "Making the database…" while the self-test searched.
    expect(ctx.service.state.get()).toMatchObject({ status: 'making', queued: true });
    // From the press: the words came only once the run was queued, after "Making the database…" while the job read the subject.
    expect(shown.lines).toEqual(['Waiting for the self-test']);
    shown.stop();
    end();
    expect(await selfTest).toBe(true);
    expect(await made).toBe(true);
    expect(ctx.service.state.get()).toEqual({ status: 'idle' });
    expect(ctx.draft.state.get().database.selected).toBe('run1/subject.fa');
  });

  it("says that it waits for an output being made from a run's archive, and makes the database when the output is made", async () => {
    const engine = new HeldFormatter();
    const ctx = setup(engine);
    const search = (await ctx.coordinator.enqueue({ program: 'blastp', query: { text: '>q\nMKVLAAGIVGLLLAAACSSQ\n' }, subject: { text: '>s\nMKVLAAGIVGLLLAAACSSQ\n' }, parameters: [], requestedThreads: 'auto' })).runId!;
    expect((await runEnd(ctx.coordinator, search)).status).toBe('completed');
    const output = ctx.coordinator.format(search, '5');
    await until(() => (ctx.coordinator.state.get().formats ?? []).some((job) => job.startedAt !== undefined));
    await subjectOf(ctx, 'blastp', PROTEIN);
    const shown = linesShown(ctx);
    const made = ctx.service.make();
    await until(() => {
      const state = ctx.service.state.get();
      return state.status === 'making' && state.runId !== undefined;
    });
    // Before, only a run ahead was looked for: none is, so the page said "Making the database…" while the output was made.
    expect(ctx.service.state.get()).toMatchObject({ status: 'making', queued: true });
    expect(shown.lines).toEqual(['Waiting for outfmt 5 of run 1']);
    shown.stop();
    engine.release();
    expect((await output).kind).toBe('made');
    expect(await made).toBe(true);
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

  it('gives the subject that was searched, built once, of which no database is made once one of its files changed on the disk', async () => {
    const ctx = setup();
    const file = new DiskFile('>z\nMKVLAAGI\n', 'b.fa');
    ctx.draft.setPaste('query', PROTEIN);
    await subjectOf(ctx, 'blastp', [new File([PROTEIN], 'a.fa'), file]);
    expect(await ctx.draft.submit()).toMatchObject({ ok: true });
    ctx.data.buildRunInput = () => Promise.reject(new Error('The requested file could not be read'));
    const input = () => ctx.draft.subjectDatabaseInput(subjectForDatabase(ctx.draft.state.get())!);
    const made = await input();
    expect(made.name).toBe('subject.fa');
    expect(await textOf(made.file)).toBe(`${PROTEIN}>z\nMKVLAAGI\n`);
    file.now = '>z\nMKVLAAGI\n>y\nMKV\n';
    expect(made.madeOf).toHaveLength(2);
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('b.fa', 'card') });
  });
});

describe('a FASTA file that changes on the disk after it was chosen', () => {
  const EDITS = { edited: PROTEIN.replace('MKVLAAG', 'GGGLAAG'), longer: `${PROTEIN}>p4\nMKV\n`, shorter: '>p1 first\nMKV\n' };

  it.each(Object.entries(EDITS))('gives no results of a second "Run LOSAT" either (%s), and does again once it is as it was', async (_, text) => {
    const ctx = setup();
    const file = new DiskFile(PROTEIN, 's.fa');
    ctx.draft.setPaste('query', PROTEIN);
    await subjectOf(ctx, 'blastp', [file]);
    const built = vi.spyOn(ctx.data, 'buildRunInput');
    expect(await ctx.draft.submit()).toMatchObject({ ok: true });
    file.now = text;
    expect(await ctx.draft.submit()).toMatchObject({ ok: true });
    const refused = await runEnd(ctx.coordinator, lastRunId(ctx));
    expect(refused).toMatchObject({ status: 'failed', record: { error: `Subject FASTA: ${changedFileMessage('s.fa', 'card')}` } });
    expect('result' in refused).toBe(false);
    file.now = PROTEIN;
    expect(await ctx.draft.submit()).toMatchObject({ ok: true });
    expect(await runEnd(ctx.coordinator, lastRunId(ctx))).toMatchObject({ status: 'completed' });
    // Its bytes are built once for the session: the later presses read the file to compare it.
    expect(built).toHaveBeenCalledTimes(2);
  });

  it.each([
    ['with a record left out', false],
    ['beside another file', true],
  ])('gives no results of its first "Run LOSAT" either where records were added at its end: %s', async (_, beside) => {
    const ctx = setup();
    const file = new DiskFile(PROTEIN, 's.fa');
    ctx.draft.setPaste('query', PROTEIN);
    await subjectOf(ctx, 'blastp', beside ? [file, new File([PROTEIN], 't.fa')] : [file]);
    if (!beside) ctx.draft.setIncluded('subject', ctx.draft.state.get().subject.sources[0]!.key, [1], false);
    // Read in parts, which a browser cuts at the size of the choice (DiskFile).
    vi.spyOn(file, 'arrayBuffer').mockImplementation(() => file.slice(0, file.size).arrayBuffer());
    file.now = EDITS.longer;
    expect(await ctx.draft.submit()).toMatchObject({ ok: true });
    expect(await runEnd(ctx.coordinator, lastRunId(ctx))).toMatchObject({ status: 'failed', record: { error: `Subject FASTA: ${changedFileMessage('s.fa', 'card')}` } });
  });

  it('is read again once for all the searches of a press', async () => {
    const ctx = setup();
    ctx.draft.setMode('query', 'separate');
    ctx.draft.addFiles('query', [new File([PROTEIN], 'a.fa'), new File([PROTEIN], 'b.fa')]);
    await subjectOf(ctx, 'blastp', [new DiskFile(PROTEIN, 's.fa')]);
    const first = await ctx.draft.submit();
    expect(first).toMatchObject({ ok: true, runIds: { length: 2 } });
    const read = vi.spyOn(ctx.data, 'unchanged');
    expect(await ctx.draft.submit()).toMatchObject({ ok: true });
    // The two queries and the subject.
    expect(read).toHaveBeenCalledTimes(3);
  });

  it.each(Object.entries(EDITS))('is made no database of (%s)', async (_, text) => {
    const ctx = setup();
    const file = new DiskFile(PROTEIN, 's.fa');
    await subjectOf(ctx, 'blastp', [file]);
    file.now = text;
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('s.fa', 'card') });
    file.now = PROTEIN;
    expect(await ctx.service.make()).toBe(true);
    expect(ctx.requests[0]!.directory[0]!.blocks?.marks).toEqual([blockMark(new TextEncoder().encode(PROTEIN))]);
  });

  it('is read beside the run that makes a database of it: Cancel ends the reading, and one that fails twice stands in the record', async () => {
    const ctx = setup();
    const file = new DiskFile(PROTEIN, 's.fa');
    await subjectOf(ctx, 'blastp', [file]);
    file.hold = new Promise(() => undefined);
    const making = ctx.service.make();
    await vi.waitFor(() => expect(file.streams).toBe(1));
    expect(lastRunId(ctx)).toBeDefined();
    ctx.service.cancel();
    expect(await making).toBe(false);
    await vi.waitFor(() => expect(file.stopped).toBe(1));
    file.hold = undefined;
    file.busy = 2;
    expect(await ctx.service.make()).toBe(true);
    expect(await runEnd(ctx.coordinator, lastRunId(ctx))).toMatchObject({ status: 'completed', record: { uncheckedFiles: ['s.fa'] } });
  });

  it('is read beside the run only once the engine has started that, so that letters added while the run waits are found', async () => {
    const ctx = setup();
    const file = new DiskFile(PROTEIN, 's.fa');
    await subjectOf(ctx, 'blastp', [file]);
    let end!: () => void;
    const held = ctx.coordinator.withEngine(new AbortController(), () => new Promise<void>((resolve) => (end = resolve)));
    const making = ctx.service.make();
    await until(() => 'queued' in ctx.service.state.get());
    await settle();
    expect(file.streams).toBe(0);
    file.now = `${PROTEIN}>added\nMKVL\n`;
    end();
    await held;
    expect(await making).toBe(false);
    expect(file.streams).toBe(1);
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('s.fa', 'card') });
  });

  describe('that is too large to be searched', () => {
    /** The form with `file` as its subject, too large for a search; `ctx.draft` is idle while the file is still read. */
    const largeOf = async (file: DiskFile) => {
      const ctx = setup(new FakeEngine(), PROTEIN.length - 1);
      ctx.draft.setProgram('blastp');
      ctx.draft.addFiles('subject', [file]);
      await ctx.draft.idle();
      return ctx;
    };

    it('is read once when it is chosen, and an edit from then on is found', async () => {
      const file = new DiskFile(PROTEIN, 's.fa');
      const ctx = await largeOf(file);
      await vi.waitFor(() => expect(file.streams).toBe(1));
      await settle();
      // Neither another program nor a press reads it for its marks again: the second reading is the one beside the run.
      ctx.draft.setProgram('blastn');
      ctx.draft.setProgram('blastp');
      await ctx.draft.idle();
      expect(await ctx.service.make()).toBe(true);
      expect(file.streams).toBe(2);
      ctx.draft.setSubjectSource('fasta');
      file.now = PROTEIN.replace('>p2', '>P2');
      expect(await ctx.service.make()).toBe(false);
      expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('s.fa', 'card') });
    });

    it('has "Make database" wait for the rest of that reading, before its run: Cancel ends the wait, the next press goes on with the reading', async () => {
      const file = new DiskFile(PROTEIN, 's.fa');
      let answer = (): void => undefined;
      file.hold = new Promise((resolve) => (answer = resolve));
      const ctx = await largeOf(file);
      const cancelled = ctx.service.make();
      await until(() => 'reading' in ctx.service.state.get());
      ctx.service.cancel();
      expect(await cancelled).toBe(false);
      expectIdleFasta(ctx);
      const making = ctx.service.make();
      await until(() => 'reading' in ctx.service.state.get());
      expect(ctx.coordinator.state.get().runs).toEqual([]);
      expect(file.streams).toBe(1);
      const card = await renderHtml(MakeDatabase, { subjectDatabase: ctx.service, offer: offerOf(ctx), testid: 'make-db' });
      expect(htmlShownText(card).replace(/\s+/g, ' ')).toMatch(/Reading the file… ?Cancel/);
      answer();
      expect(await making).toBe(true);
      expect(ctx.requests).toHaveLength(1);
      expect(ctx.requests[0]!.directory).toEqual([await chosen(file)]);
    });

    it('leaves no run behind when another program is chosen while it is read; back at the first one, the job goes on', async () => {
      for (const back of [false, true]) {
        const file = new DiskFile(PROTEIN, 's.fa');
        let answer = (): void => undefined;
        file.hold = new Promise((resolve) => (answer = resolve));
        const ctx = await largeOf(file);
        const making = ctx.service.make();
        await until(() => 'reading' in ctx.service.state.get());
        ctx.draft.setProgram('blastn');
        if (back) ctx.draft.setProgram('blastp');
        answer();
        expect(await making).toBe(back);
        expect(ctx.coordinator.state.get().runs).toHaveLength(back ? 1 : 0);
        expectIdle(ctx);
      }
      // Nor does the page say of the other subject that the file could not be used.
      const longer = new DiskFile(PROTEIN, 's.fa');
      longer.now = `${PROTEIN}>added\nMKVL\n`;
      const changed = await largeOf(longer);
      const making = changed.service.make();
      changed.draft.setProgram('blastn');
      expect(await making).toBe(false);
      expectIdle(changed);
    });

    it('is not read for marks that nobody can use: a query, and a file that is no FASTA', async () => {
      for (const [role, text] of [
        ['query', PROTEIN],
        ['subject', `@r1\n${'ACGT'.repeat(50)}\n+\n${'IIII'.repeat(50)}\n`],
      ] as const) {
        const ctx = setup(new FakeEngine(), PROTEIN.length - 1);
        const file = new DiskFile(text, 's.fa');
        ctx.draft.addFiles(role, [file]);
        await ctx.draft.idle();
        await settle();
        expect(ctx.draft.state.get()[role].sources[0]).toMatchObject({ status: 'failed', tooLarge: true });
        expect(file.streams).toBe(0);
      }
    });

    it('is read again at the press when the reading at the choice failed, however it failed', async () => {
      for (const fail of ['a busy disk', 'a lost message'] as const) {
        const ctx = setup(new FakeEngine(), PROTEIN.length - 1);
        const file = new DiskFile(PROTEIN, 's.fa');
        const given = vi.spyOn(ctx.data, 'fileAsRead');
        if (fail === 'a busy disk') file.busy = 2;
        else given.mockRejectedValueOnce(new Error('the message was lost'));
        ctx.draft.setProgram('blastp');
        ctx.draft.addFiles('subject', [file]);
        await ctx.draft.idle();
        expect(given).toHaveBeenCalledTimes(1);
        await Promise.allSettled(given.mock.results.map(({ value }) => value as Promise<unknown>));
        await settle();
        expect(await ctx.service.make()).toBe(true);
        expect(given).toHaveBeenCalledTimes(2);
        expect((await runEnd(ctx.coordinator, lastRunId(ctx))).record.uncheckedFiles).toBeUndefined();
      }
    });

    it('is read no more once it is removed', async () => {
      const file = new DiskFile(PROTEIN, 's.fa');
      file.hold = new Promise(() => undefined);
      const ctx = await largeOf(file);
      await vi.waitFor(() => expect(file.streams).toBe(1));
      const making = ctx.service.make();
      ctx.draft.removeSource('subject', 'file-1');
      expect(await making).toBe(false);
      await vi.waitFor(() => expect(file.stopped).toBe(1));
      expectIdle(ctx);
    });

    it('is told at the press when it changed while it was read, and named in the record when it could not be read', async () => {
      const longer = new DiskFile(PROTEIN, 's.fa');
      longer.now = `${PROTEIN}>added\nMKVL\n`;
      const changed = await largeOf(longer);
      expect(await changed.service.make()).toBe(false);
      expect(changed.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('s.fa', 'card') });
      // Nor is it made later, of other text that is as long as the file was.
      longer.now = PROTEIN.replace('>p2', '>P2');
      expect(await changed.service.make()).toBe(false);
      expect(changed.requests).toEqual([]);

      const file = new DiskFile(PROTEIN, 's.fa');
      // The reading at the choice, and that of the press.
      file.busy = 4;
      const ctx = await largeOf(file);
      await vi.waitFor(() => expect(file.busy).toBe(2));
      await settle();
      expect(await ctx.service.make()).toBe(true);
      expect(await runEnd(ctx.coordinator, lastRunId(ctx))).toMatchObject({ status: 'completed', record: { uncheckedFiles: ['s.fa'] } });
      // The next press reads it again.
      ctx.draft.setSubjectSource('fasta');
      expect(await ctx.service.make()).toBe(true);
      expect((await runEnd(ctx.coordinator, lastRunId(ctx))).record.uncheckedFiles).toBeUndefined();
    });
  });

  it('that is text which the page holds (an Example, the input that Edit Search gave back) is not read again', async () => {
    const ctx = setup();
    const file = new DiskFile(PROTEIN, 'example.fa');
    ctx.draft.setProgram('blastp');
    ctx.draft.addFiles('subject', [file], true);
    await ctx.draft.idle();
    expect(await ctx.service.make()).toBe(true);
    expect(ctx.requests[0]!.directory).toEqual([{ name: 'example.fa', file, origin: { kind: 'picked' } }]);
    expect(file.streams).toBe(0);
  });

  it.each(['validateTool', 'runTool'] as const)('is made no database of where the engine finds it changed (%s)', async (call) => {
    const engine = new FakeEngine();
    const ctx = setup(engine);
    await subjectOf(ctx, 'blastp', [new DiskFile(PROTEIN, 's.fa')]);
    const given = vi.spyOn(engine, call).mockRejectedValue(new RunFileChangedError('s.fa'));
    expect(await ctx.service.make()).toBe(false);
    expect(ctx.service.state.get()).toMatchObject({ status: 'failed', message: changedFileMessage('s.fa', 'card') });
    expect(given.mock.calls[0]![1]).toMatchObject({ directory: [{ name: 's.fa', blocks: { marks: [blockMark(new TextEncoder().encode(PROTEIN))] } }] });
  });
});
