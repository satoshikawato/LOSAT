import { gzipSync, zstdCompressSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import { recordKeyList, type InputRole, type RegistryFile, type StrategyFile } from 'losat/domain';
import type { EnginePrepareHint, StartResult, ValidationResult } from 'losat/ports';
import { Coordinator, type EnqueueAllResult, type RunView, type SearchRequest } from '../../src/application/coordinator';
import { isToolRun } from '../../src/application/run-kept';
import { registryName } from '../../src/application/conffile';
import { cannotFollow, noSequenceOf, queryEndBefore, SearchDraft, tooLargeText, type DraftSource } from '../../src/application/draft';
import { recordTableOf, tableRecord, type RecordTable } from '../../src/domain/dataset';
import { fastaParser, programById } from '../../src/domain/programs';
import { InputMemoryError, InputTooLargeError } from '../../src/ports/data';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { runEnd } from './support/run-end';
import { until } from './support/wait';

const rows = (t: RecordTable) => Array.from({ length: t.count }, (_, i) => tableRecord(t, i));

function setup(
  options: {
    validate?: (argv: readonly string[], registry?: RegistryFile, strategy?: StrategyFile) => ValidationResult | Promise<ValidationResult>;
    /** The engine's start of an argv; by default none of its files and no dry run. */
    start?: (argv: readonly string[]) => StartResult;
    useCoordinator?: boolean;
    checkInput?: DataService['checkInput'];
    fetcher?: FakeAccessionFetcher;
  } = {},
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
  const checks: string[] = [];
  const checkInput = data.checkInput.bind(data);
  data.checkInput = async (reader, revisionIds) => {
    checks.push(`${reader.program}|${reader.role}|${revisionIds.join(',')}`);
    return (options.checkInput ?? checkInput)(reader, revisionIds);
  };
  const fake = new FakeEngine();
  const validated: Array<readonly string[]> = [];
  /** The registry file that each validation was given (undefined for none). */
  const registries: Array<RegistryFile | undefined> = [];
  const prepared: EnginePrepareHint[] = [];
  const engine = {
    describe: fake.describe.bind(fake),
    start: async (argv: readonly string[]): Promise<StartResult> =>
      options.start?.(argv) ?? { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } },
    validate: async (argv: readonly string[], registry?: RegistryFile, strategy?: StrategyFile): Promise<ValidationResult> => {
      validated.push(argv);
      registries.push(registry);
      return (await options.validate?.(argv, registry, strategy)) ?? { ok: true, dataLoaders: true, parseDeflines: false };
    },
    strategyInputs: fake.strategyInputs.bind(fake),
    prepare: (hint: EnginePrepareHint) => void prepared.push(hint),
  };
  const dropped: string[] = [];
  const dropSource = data.dropSource.bind(data);
  data.dropSource = async (sourceId) => {
    dropped.push(sourceId);
    return dropSource(sourceId);
  };
  let id = 0;
  const coordinator = new Coordinator({
    engine: { ...engine, run: fake.run.bind(fake), cancel: fake.cancel.bind(fake) },
    data,
    downloader: { save: () => undefined },
    now: () => 0,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
  });
  const requests: SearchRequest[][] = [];
  const draft = new SearchDraft({
    engine,
    data,
    enqueueAll: async (batch): Promise<EnqueueAllResult> => {
      requests.push([...batch]);
      return options.useCoordinator ? coordinator.enqueueAll(batch) : { ok: true, runIds: batch.map((_, i) => `r${i}`) };
    },
    runInput: (revisionIds) => coordinator.runInput(revisionIds),
    digest: sha256Hex,
    fetcher: options.fetcher ?? new FakeAccessionFetcher(),
    now: () => 0,
    debounceMs: 0,
  });
  /** What the data layer holds: its sources, and the sources of its revisions. */
  const held = () => {
    const inner = data as unknown as { sources: Map<string, File>; revisions: Map<string, { sourceId: string }> };
    return {
      sources: [...inner.sources.keys()].sort(),
      revisionSources: [...new Set([...inner.revisions.values()].map((revision) => revision.sourceId))].sort(),
    };
  };
  return { draft, data, requests, validated, registries, prepared, coordinator, checks, dropped, held };
}

const file = (name: string, text: string) => new File([text], name, { type: 'text/plain' });
const sourceOf = (draft: SearchDraft, role: InputRole, index = 0): DraftSource => draft.state.get()[role].sources[index]!;
const datasetOf = (request: SearchRequest, role: InputRole) => {
  const input = request[role];
  if (input === undefined || !('dataset' in input)) throw new Error('expected a dataset input');
  return input.dataset;
};

describe('SearchDraft inputs', () => {
  it('indexes pasted text and checks it with the engine', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>q1\nACGT\n>q2\nGGCC\n');
    await draft.idle();
    const source = sourceOf(draft, 'query');
    expect(source).toMatchObject({ origin: 'paste', name: 'query.fa', status: 'ready', excluded: [] });
    expect(rows(source.base!.records).map((r) => r.id)).toEqual(['q1', 'q2']);
    expect(source.check).toEqual({ state: 'ok', records: 2 });
    // The verdict that is kept for the selection holds the number of the records, not their IDs and lengths.
    const { verdicts } = draft as unknown as { verdicts: Map<string, Promise<unknown>> };
    expect(await Promise.all(verdicts.values())).toEqual([{ ok: true, records: 2 }]);
    expect(source.head).toBe('>q1\nACGT\n>q2\nGGCC\n');
  });

  // WPUB-BIGFA (2026-12-21): a 9.4 GB .fna.gz stayed on "Reading the records…" with no share, went on being inflated after it
  // was removed, and one of 2.5 GB ended with the browser's words on a file that cannot be read.
  it('shows the share of a compressed file from its first range, and stops reading one that is removed or read anew', async () => {
    const { draft, data } = setup();
    const adds: Array<{ readonly program: string; readonly onRead: (read: number, size: number) => void; readonly signal: AbortSignal; end(): void }> = [];
    const addSource = data.addSource.bind(data);
    data.addSource = (given, reader, onRead, signal) =>
      new Promise((resolve, reject) => {
        signal!.addEventListener('abort', () => reject(signal!.reason as Error));
        adds.push({ program: reader!.program, onRead: onRead!, signal: signal!, end: () => resolve(addSource(given, reader)) });
      });
    const packed = new File([gzipSync('>a\nACGT\n>b\nGG\n')], 'a.fa.gz');
    draft.addFiles('query', [packed]);
    await until(() => adds.length === 1);
    expect(sourceOf(draft, 'query').readPercent).toBeUndefined();
    adds[0]!.onRead(1, 1000);
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'indexing', name: 'a.fa.gz', size: packed.size, readPercent: 0 });
    adds[0]!.onRead(1000, 1000);
    expect(sourceOf(draft, 'query').readPercent).toBe(99);
    // A program that reads the query with another reader kind starts the file anew, and ends the reading before.
    draft.setProgram('blastp');
    await until(() => adds.length === 2);
    expect(adds.map((add) => [add.program, add.signal.aborted])).toEqual([['blastn', true], ['blastp', false]]);
    expect(sourceOf(draft, 'query').readPercent).toBeUndefined();
    adds[1]!.end();
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', name: 'a.fa', size: 14, head: '>a\nACGT\n>b\nGG\n' });
    // Once it is read, another program scans the inflated file.
    draft.setProgram('blastn');
    await draft.idle();
    expect(sourceOf(draft, 'query').status).toBe('ready');
    expect(adds).toHaveLength(2);

    draft.addFiles('subject', [packed]);
    await until(() => adds.length === 3);
    draft.removeSource('subject', sourceOf(draft, 'subject').key);
    expect(adds[2]!.signal.aborted).toBe(true);
    await draft.idle();
    expect(draft.state.get().subject.sources).toEqual([]);
  });

  it('says that an input holds more than the browser can search as FASTA, and what to do, and does not read it again', async () => {
    const { draft, data } = setup();
    let adds = 0;
    data.addSource = async () => {
      adds++;
      throw new InputTooLargeError();
    };
    const SAID = 'This input holds more than 2.1\u00A0GB of text, the most that the browser can search as FASTA.';
    draft.addFiles('query', [file('q.fa', '>a\nACGT\n')]);
    draft.addFiles('subject', [file('s.fa', '>a\nACGT\n')]);
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', tooLarge: true, error: SAID });
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'failed', tooLarge: true, error: SAID });
    expect(tooLargeText(draft.state.get(), 'subject', sourceOf(draft, 'subject'))).toBe(`${SAID} Make a BLAST database of it to search it.`);
    expect(await draft.submit()).toEqual({ ok: false, message: `Query (file q.fa): ${SAID} Split it into smaller files.` });
    draft.setProgram('blastp');
    await draft.idle();
    expect(adds).toBe(2);
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'failed', tooLarge: true, parser: 2 });
  });

  // Line WUX (2026-12-01): the card of a large input (NCBI pdbaa, 100.9 MB) said "Reading the records…" with no change for
  // the whole read. It now shows how much of the source the scan has taken, and nothing once the read has ended: read,
  // failed, or superseded by a newer read of the source (another reader kind, a reader changed while it was read, or a
  // new pasted text).
  it('shows the share of a source that the scan has taken while it is read, and none once the read has ended', async () => {
    const { draft, data } = setup();
    const indexSource = data.indexSource.bind(data);
    const reads: Array<{
      readonly program: string;
      readonly role: InputRole;
      readonly onRead: (read: number, size: number) => void;
      end(error?: Error): void;
    }> = [];
    data.indexSource = (sourceId, reader, onRead) =>
      new Promise((resolve, reject) => {
        reads.push({
          program: reader.program,
          role: reader.role,
          onRead: onRead!,
          end: (error) => (error === undefined ? resolve(indexSource(sourceId, reader)) : reject(error)),
        });
      });
    const percent = (role: InputRole, index = 0) => sourceOf(draft, role, index).readPercent;

    draft.addFiles('query', [file('a.fa', '>a\nACGT\n')]);
    await until(() => reads.length === 1);
    expect(sourceOf(draft, 'query').status).toBe('indexing');
    expect(percent('query')).toBeUndefined();
    reads[0]!.onRead(1, 3);
    expect(percent('query')).toBe(33);
    reads[0]!.onRead(3, 3);
    // The last range is scanned, but the records are not on the page yet.
    expect(percent('query')).toBe(99);
    reads[0]!.end();
    await draft.idle();
    expect(sourceOf(draft, 'query').status).toBe('ready');
    expect(percent('query')).toBeUndefined();
    reads[0]!.onRead(2, 3);
    expect(percent('query')).toBeUndefined();

    // A read that fails.
    draft.addFiles('query', [file('b.fa', '>b\nACGT\n')]);
    await until(() => reads.length === 2);
    reads[1]!.onRead(1, 2);
    expect(percent('query', 1)).toBe(50);
    reads[1]!.end(new Error('the reader stopped'));
    await draft.idle();
    expect(sourceOf(draft, 'query', 1)).toMatchObject({ status: 'failed', error: 'the reader stopped' });
    expect(percent('query', 1)).toBeUndefined();
    draft.removeSource('query', sourceOf(draft, 'query', 1).key);

    // Another program reads the subject with the other reader kind: the new read starts from nothing, and the first
    // read's share no longer shows.
    draft.addFiles('subject', [file('s.fa', '>s\nACGT\n')]);
    await until(() => reads.length === 3);
    reads[2]!.onRead(1, 4);
    expect(percent('subject')).toBe(25);
    draft.setProgram('blastx');
    await until(() => reads.length === 4);
    expect(reads[3]).toMatchObject({ program: 'blastx', role: 'subject' });
    expect(percent('subject')).toBeUndefined();
    reads[2]!.onRead(3, 4);
    expect(percent('subject')).toBeUndefined();
    reads[3]!.onRead(2, 4);
    expect(percent('subject')).toBe(50);
    reads[2]!.end();
    reads[3]!.end();
    await draft.idle();
    expect(sourceOf(draft, 'subject').status).toBe('ready');
    expect(percent('subject')).toBeUndefined();

    // The program changes while a pasted text is read, to one that reads the query with the same reader kind: the text
    // is read again once the first read ends, and the second read starts from nothing.
    draft.setPaste('query', '>p\nACGT\n');
    await until(() => reads.length === 5);
    reads[4]!.onRead(2, 2);
    expect(percent('query')).toBe(99);
    draft.setProgram('tblastx');
    await until(() => reads.length === 6);
    expect(reads[5]).toMatchObject({ program: 'tblastx', role: 'subject' });
    expect(percent('query')).toBe(99);
    reads[4]!.end();
    await until(() => reads.length === 7);
    expect(reads[6]).toMatchObject({ program: 'tblastx', role: 'query' });
    expect(percent('query')).toBeUndefined();
    reads[6]!.onRead(1, 2);
    expect(percent('query')).toBe(50);

    // A newer pasted text supersedes the read of the older one.
    draft.setPaste('query', '>p\nACGTA\n');
    expect(percent('query')).toBeUndefined();
    await until(() => reads.length === 8);
    reads[6]!.onRead(2, 2);
    expect(percent('query')).toBeUndefined();
    for (const read of reads.slice(5)) read.end();
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', origin: 'paste' });
    expect(percent('query')).toBeUndefined();
  });

  // Line WQA's sweep, D4 (2026-11-19): an input without residues is read and run as the command line
  // runs it, and is told apart from one with a sequence, and (D4 review) from one whose records with
  // residues are left out. A source whose records are all left out is not one (runs leave it out), nor
  // is one with an empty record among others.
  it('tells an input that holds no sequence, which the engine reads and runs take as they are', async () => {
    const { draft } = setup();
    const cases: ReadonlyArray<readonly [string, string, 'none' | undefined]> = [
      ['empty.fa', '', 'none'],
      ['blank.fa', '  \n\t\n', 'none'],
      ['defline.fa', '>empty record\n', 'none'],
      ['deflines.fa', '>a\n>b\n\n', 'none'],
      ['mixed.fa', '>a\nACGT\n>empty record\n>b\nGGCC\n', undefined],
      ['plain.fa', '>a\nACGT\n', undefined],
    ];
    draft.addFiles('subject', cases.map(([name, text]) => file(name, text)));
    await draft.idle();
    cases.forEach(([name, , none], index) => {
      const source = sourceOf(draft, 'subject', index);
      expect(source.name).toBe(name);
      expect(source.check).toMatchObject({ state: 'ok' });
      expect(noSequenceOf(source), name).toBe(none);
    });
    // What runs take decides: the records with residues left out, the rest holds none, though the input
    // has a sequence; every record left out, runs leave the source out. Deflines alone, one of them left
    // out, still have no sequence at all.
    const mixed = sourceOf(draft, 'subject', 4);
    draft.setIncluded('subject', mixed.key, [0, 2], false);
    await draft.idle();
    expect(noSequenceOf(sourceOf(draft, 'subject', 4))).toBe('excluded');
    draft.setIncluded('subject', mixed.key, [1], false);
    await draft.idle();
    expect(noSequenceOf(sourceOf(draft, 'subject', 4))).toBeUndefined();
    draft.setIncluded('subject', mixed.key, [0], true);
    await draft.idle();
    expect(noSequenceOf(sourceOf(draft, 'subject', 4))).toBeUndefined();
    const deflines = sourceOf(draft, 'subject', 3);
    draft.setIncluded('subject', deflines.key, [0], false);
    await draft.idle();
    expect(noSequenceOf(sourceOf(draft, 'subject', 3))).toBe('none');
    // The run is not refused: the command line runs these inputs.
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    expect(draft.readiness()).toBeUndefined();
  });

  it('replaces the paste source when the text changes, and removes it when the text is emptied', async () => {
    const { draft } = setup();
    draft.setPaste('subject', '>s1\nACGT\n');
    await draft.idle();
    draft.setPaste('subject', '>s2\nACGT\n');
    await draft.idle();
    expect(draft.state.get().subject.sources).toHaveLength(1);
    expect(tableRecord(sourceOf(draft, 'subject').base!.records, 0).id).toBe('s2');
    draft.setPaste('subject', '');
    await draft.idle();
    expect(draft.state.get().subject.sources).toHaveLength(0);
  });

  it('reads a text without a defline as one record without a title, and adds a defline on request', async () => {
    const { draft } = setup();
    draft.setPaste('query', 'ACGTACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', parser: 1 });
    expect(rows(sourceOf(draft, 'query').base!.records).map((r) => [r.id, r.header_offset, r.sequence_offset, r.length])).toEqual([['', 0, 0, 8]]);
    draft.addDefline('query');
    await draft.idle();
    expect(draft.state.get().query.paste).toBe('>pasted_query\nACGTACGT\n');
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready' });
  });

  it('names a byte order mark of a text that cannot be read, and removes it on request (WA-IN-05)', async () => {
    const { draft } = setup();
    draft.setPaste('query', '\uFEFF>q1\nACGT\n');
    await draft.idle();
    // The reader's error ends the records before the first: a run ends with it, as the command line
    // does, so the check warns (line WQA's D10, 2026-11-19).
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', lead: { mark: 'UTF-8' } });
    expect(sourceOf(draft, 'query').base!.records.count).toBe(0);
    expect(sourceOf(draft, 'query').base?.readerError?.message).toContain("doesn't look like plausible data");
    expect(sourceOf(draft, 'query').check).toMatchObject({ state: 'ok', records: 0, readerError: expect.stringContaining('LOSAT query error: FASTA input: Near line 1') });
    expect(draft.readiness()).toMatch(/^Add the subject/);
    draft.removeByteOrderMark('query');
    await draft.idle();
    expect(draft.state.get().query.paste).toBe('>q1\nACGT\n');
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', check: { state: 'ok', records: 1 } });
    expect(sourceOf(draft, 'query').lead).toBeUndefined();
  });

  it('reads a GenBank file as FASTA text, as the command line does, and names its format through a mode change (WA-IN-04)', async () => {
    const { draft } = setup();
    draft.addFiles('query', [file('x.gb', 'LOCUS       X 8 bp DNA\nORIGIN\n        1 acgtacgt\n//\n')]);
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', lead: { format: 'GenBank' } });
    expect(sourceOf(draft, 'query').base!.records.count).toBe(1);
    draft.setProgram('blastp');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ parser: 2, lead: { format: 'GenBank' } });
    draft.setProgram('blastn');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ parser: 1, status: 'ready', lead: { format: 'GenBank' } });
  });

  it('names the format of a compressed file from its inflated bytes', async () => {
    const { draft } = setup();
    draft.addFiles('query', [new File([gzipSync('LOCUS       X 8 bp DNA\nORIGIN\n        1 acgtacgt\n//\n')], 'x.gb.gz')]);
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ name: 'x.gb', status: 'ready', lead: { format: 'GenBank' } });
  });

  it('shows the engine refusal of a record and maps it to the record table; excluding it passes the check', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>a\nACGT\n>b\nACGT!ACGT\n>c\nACGT\n');
    await draft.idle();
    const refused = sourceOf(draft, 'query').check;
    expect(refused).toMatchObject({ state: 'refused', record: 1 });
    expect(refused?.state === 'refused' && refused.message).toContain('query record 2 (b)');
    draft.setIncluded('query', 'paste', [1], false);
    await draft.idle();
    expect(sourceOf(draft, 'query').check).toEqual({ state: 'ok', records: 2 });
  });

  it('leaves out and includes the records of its table only, whatever other index it is given', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>a\nACGT\n>b\nACGT\n>c\nACGT\n');
    await draft.idle();
    draft.setIncluded('query', 'paste', [3, -1, 0.5, Number.NaN, 1], false);
    expect(sourceOf(draft, 'query').excluded).toEqual([1]);
    draft.setIncluded('query', 'paste', [3, 1], true);
    expect(sourceOf(draft, 'query').excluded).toEqual([]);
    await draft.idle();
    expect(sourceOf(draft, 'query').check).toEqual({ state: 'ok', records: 3 });
  });

  it('gives a region to the only record of all sources of the role together', async () => {
    const { draft } = setup();
    draft.addFiles('query', [file('a.fa', '>a1\nACGTACGT\n'), file('b.fa', '>b1\nACGTACGT\n')]);
    await draft.idle();
    expect(draft.regionRecord('query')).toBeUndefined();
    draft.setRegion('query', { start: '2', stop: '4' });
    expect(draft.parameters()).toEqual([]);
    // One record is left with the record of either file left out.
    const [a, b] = draft.state.get().query.sources;
    draft.setIncluded('query', a!.key, [0], false);
    expect(draft.regionRecord('query')?.id).toBe('b1');
    draft.setIncluded('query', a!.key, [0], true);
    draft.setIncluded('query', b!.key, [0], false);
    expect(draft.regionRecord('query')?.id).toBe('a1');
    draft.setRegion('query', { start: '2', stop: '4' });
    expect(draft.parameters()).toEqual([['-query_loc', '2-4']]);
  });

  it('names a record left out by its place where another record has its ID or it has none', async () => {
    const { draft, requests } = setup();
    draft.setPaste('query', '>r1\nACGT\n>r1\nGGCC\n>\nACGT\n>r4\nACGT\n>r5\nACGT\n');
    draft.setPaste('subject', '>s\nACGTACGT\n');
    await draft.idle();
    draft.setIncluded('query', 'paste', [1, 2, 3], false);
    expect(await draft.submit()).toMatchObject({ ok: true });
    expect(datasetOf(requests[0]![0]!, 'query').from).toEqual([{ name: 'pasted text', records: 2, leftOut: ['r1 (#2)', 'record 3', 'r4'], leftOutCount: 3 }]);
  });

  it('maps a refused record among the included records only', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>a\nACGT\n>b\nACGT\n>c\nACGT!ACGT\n');
    await draft.idle();
    draft.setIncluded('query', 'paste', [0], false);
    await draft.idle();
    // The engine read b and c (record 2 of its input is c, index 2 in the table).
    expect(sourceOf(draft, 'query').check).toMatchObject({ state: 'refused', record: 2 });
  });

  it('checks the inputs again for another program, and reads them again when it reads the role with another kind', async () => {
    const { draft, checks } = setup();
    draft.setPaste('query', '>a\nMKLV\n');
    // A record over 2147483647 letters, which LOSAT refuses: the subject cannot be read (gap lines and data
    // lines that are not plausible are read since line WQA's D13 and D10).
    draft.setPaste('subject', '>s\nAC\n>?2147483647\nAC\n');
    await draft.idle();
    const revision = sourceOf(draft, 'query').base!.revisionId;
    expect(tableRecord(sourceOf(draft, 'query').base!.records, 0).length).toBe(3);
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'failed', parser: 1 });
    // BLASTX reads its query as BLASTN does (kind 1): the query is checked again, not read again.
    // Its subject is protein (kind 2): the subject is read again, the failed one too.
    draft.setProgram('blastx');
    await draft.idle();
    expect(sourceOf(draft, 'query').base!.revisionId).toBe(revision);
    expect(sourceOf(draft, 'query').check).toEqual({ state: 'ok', records: 1 });
    expect(checks.at(-1)).toMatch(/^blastx\|query\|/);
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'failed', parser: 2 });
    // BLASTP reads its query with the protein flags (kind 2): read again.
    draft.setProgram('blastp');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', parser: 2 });
    expect(sourceOf(draft, 'query').base!.revisionId).not.toBe(revision);
    expect(tableRecord(sourceOf(draft, 'query').base!.records, 0).length).toBe(4);
  });

  // Line WQA's D16 (Owner Q2=B): exclusions survive mode changes across reader kinds, while each
  // reader keeps its own subrange (nucleotide vs protein coordinates).
  it('keeps the records left out across a mode change, and keeps the region for each kind (D16, WA-IN-01)', async () => {
    const { draft, data } = setup();
    const added: string[] = [];
    const indexed: string[] = [];
    const addSource = data.addSource.bind(data);
    const indexSource = data.indexSource.bind(data);
    data.addSource = async (f) => {
      added.push(f.name);
      return addSource(f);
    };
    data.indexSource = async (sourceId, parser) => {
      indexed.push(`${sourceId}|${parser}`);
      return indexSource(sourceId, parser);
    };
    draft.setPaste('query', '>a\nACGTACGTAC\n>b\nACGTACGTAC\n>c\nACGTACGTAC\n');
    draft.addFiles('subject', [file('s.fa', '>s1\nACGTACGTACGTACGT\n>s2\nACGTACGTAC\n')]);
    await draft.idle();
    draft.setIncluded('query', 'paste', [1], false);
    draft.setIncluded('query', 'paste', [2], false);
    await draft.idle();
    draft.setRegion('query', { start: '2', stop: '8' });
    draft.setIncluded('subject', sourceOf(draft, 'subject').key, [1], false);
    await draft.idle();
    const revision = sourceOf(draft, 'query').base!.revisionId;
    expect(draft.parameters()).toEqual([['-query_loc', '2-8']]);
    const readOnce = indexed.length;

    draft.setProgram('blastp');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', parser: 2, excluded: [1, 2] });
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'ready', parser: 2, excluded: [1] });
    // The other kind's table is not the region's record.
    expect(draft.region('query')).toBeUndefined();

    draft.setProgram('blastn');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', parser: 1, excluded: [1, 2] });
    expect(sourceOf(draft, 'query').base!.revisionId).toBe(revision);
    expect(sourceOf(draft, 'query').check).toEqual({ state: 'ok', records: 1 });
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'ready', parser: 1, excluded: [1] });
    expect(draft.region('query')).toEqual({ start: '2', stop: '8' });
    expect(draft.parameters()).toEqual([['-query_loc', '2-8']]);
    // Each source is added once and read once for each kind: the way back reads nothing.
    expect([...added].sort()).toEqual(['query.fa', 's.fa']);
    expect(indexed.length).toBe(readOnce + 2);

    draft.setProgram('blastp');
    draft.setProgram('blastn');
    await draft.idle();
    expect(indexed.length).toBe(readOnce + 2);
    expect(sourceOf(draft, 'query').excluded).toEqual([1, 2]);
  });

  // Line WQA's D16 (Owner Q2=B): exclusions edited after a mode switch persist when switching back,
  // duplicate/untitled records stay distinct, newly parsed records enter as included, and
  // clearing/replacing/removing sources leaves no stale exclusions.
  it('persists exclusion changes across mode switches, admits only newly parsed records, and leaks nothing on replace (D16)', async () => {
    const { draft } = setup();
    const excludedOf = (role: 'query' | 'subject', index = 0) => sourceOf(draft, role, index).excluded;
    draft.setPaste('query', '>a\nMKLV\n>b\nMKLV\n>c\nMKLV\n');
    await draft.idle();
    draft.setIncluded('query', 'paste', [0], false);
    draft.setProgram('blastp');
    await draft.idle();
    expect(excludedOf('query')).toEqual([0]);
    // Exclude c and re-include a under BLASTP: switching across all other modes keeps that selection.
    draft.setIncluded('query', 'paste', [2], false);
    draft.setIncluded('query', 'paste', [0], true);
    await draft.idle();
    for (const mode of ['blastn', 'tblastx', 'blastx', 'tblastn'] as const) {
      draft.setProgram(mode);
      await draft.idle();
      expect(excludedOf('query')).toEqual([2]);
    }

    // Newly parsed records under another reader: under kind 1 (nucleotide), r1 has only protein-only
    // letters before an invalid line, so kind 1 stops at r1 with readerError (only r0 parsed).
    // Under kind 2 (protein), r1 stores 6 residues before that line, so r0, r1 and r2 are parsed.
    draft.setProgram('blastn');
    draft.setPaste('query', '>r0\nACGT\n>r1\nEFFILP\n@@@@@@\n>r2\nACGT\n');
    await draft.idle();
    expect(rows(sourceOf(draft, 'query').base!.records).map((r) => r.id)).toEqual(['r0']);
    draft.setIncluded('query', 'paste', [0], false);
    await draft.idle();
    expect(excludedOf('query')).toEqual([0]);

    draft.setProgram('blastp');
    await draft.idle();
    expect(rows(sourceOf(draft, 'query').base!.records).map((r) => r.id)).toEqual(['r0', 'r1', 'r2']);
    // r0 stays excluded; r1 and r2 are new to the protein reader and enter as included.
    expect(excludedOf('query')).toEqual([0]);
    // Exclude r2 in BLASTP, switch to BLASTN (r2 not in kind-1 table), then back to BLASTP: r2 stays excluded.
    draft.setIncluded('query', 'paste', [2], false);
    await draft.idle();
    draft.setProgram('blastn');
    await draft.idle();
    expect(excludedOf('query')).toEqual([0]);
    draft.setProgram('blastp');
    await draft.idle();
    expect(excludedOf('query')).toEqual([0, 2]);

    // Duplicate IDs and untitled records: excluding only the first does not exclude the second.
    const dupFasta = '>dup\nACGT\n>dup\nGGCC\n';
    draft.setProgram('blastn');
    draft.setPaste('query', `${dupFasta}>\nACGT\n>\nTTAA\n`);
    await draft.idle();
    draft.setIncluded('query', 'paste', [0, 3], false);
    draft.setProgram('blastp');
    await draft.idle();
    expect(excludedOf('query')).toEqual([0, 3]);

    // Replacing paste, clearing paste, and removing/re-adding a file leak no stale exclusions.
    draft.setPaste('query', dupFasta);
    await draft.idle();
    expect(excludedOf('query')).toEqual([]);
    draft.setIncluded('query', 'paste', [0], false);
    draft.setPaste('query', '');
    await draft.idle();
    draft.setPaste('query', dupFasta);
    await draft.idle();
    expect(excludedOf('query')).toHaveLength(0);

    const sample = file('sample.fa', '>x\nACGT\n>y\nGGCC\n');
    draft.addFiles('subject', [sample]);
    await draft.idle();
    const firstKey = sourceOf(draft, 'subject').key;
    draft.setIncluded('subject', firstKey, [0], false);
    // Adding a second file with identical content gets no exclusions from the first.
    draft.addFiles('subject', [file('other.fa', '>x\nACGT\n>y\nGGCC\n')]);
    await draft.idle();
    expect([excludedOf('subject', 0), excludedOf('subject', 1)]).toEqual([[0], []]);
    // Removing and re-adding the first file clears its exclusions.
    draft.removeSource('subject', firstKey);
    draft.addFiles('subject', [sample]);
    await draft.idle();
    expect(excludedOf('subject', 1)).toEqual([]);
  });

  it('does not let the read of a kind that was left replace the table that the way back restored', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>a\nMKLV\n>b\nMKLV\n>c\nMKLV\n');
    await draft.idle();
    const revision = sourceOf(draft, 'query').base!.revisionId;
    draft.setIncluded('query', 'paste', [0], false);
    // BLASTP starts to read the source, and BLASTN is chosen again before that read ends.
    draft.setProgram('blastp');
    draft.setProgram('blastn');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', parser: 1, excluded: [0] });
    expect(sourceOf(draft, 'query').base!.revisionId).toBe(revision);
    expect(sourceOf(draft, 'query').base!.parser).toBe(1);
  });

  it('keeps each source of a role and its exclusions through the round trip, and a source removed on the way stays removed', async () => {
    const { draft, requests } = setup();
    draft.setPaste('query', '>q\nACGT\n>r\nACGT\n');
    draft.addFiles('query', [file('a.fa', '>a1\nACGT\n>a2\nACGT\n'), file('b.fa', '>b1\nACGT\n>b2\nACGT\n>b3\nACGT\n')]);
    draft.addFiles('subject', [file('s.fa', '>s\nACGTACGTACGT\n')]);
    await draft.idle();
    const [paste, a, b] = draft.state.get().query.sources;
    draft.setIncluded('query', paste!.key, [0], false);
    draft.setIncluded('query', a!.key, [1], false);
    draft.setIncluded('query', b!.key, [0, 2], false);
    await draft.idle();
    const revisions = draft.state.get().query.sources.map((source) => source.base!.revisionId);

    draft.setProgram('blastp');
    await draft.idle();
    expect(draft.state.get().query.sources.map((source) => source.excluded)).toEqual([[0], [1], [0, 2]]);
    draft.removeSource('query', a!.key);
    await draft.idle();

    draft.setProgram('blastn');
    await draft.idle();
    const back = draft.state.get().query.sources;
    expect(back.map((source) => [source.key, source.status, source.excluded])).toEqual([
      [paste!.key, 'ready', [0]],
      [b!.key, 'ready', [0, 2]],
    ]);
    expect(back.map((source) => source.base!.revisionId)).toEqual([revisions[0], revisions[2]]);
    // The sources are searched together, as they were left.
    expect(await draft.submit()).toMatchObject({ ok: true });
    expect(datasetOf(requests[0]![0]!, 'query').revisionIds).toHaveLength(2);
  });

  it('keeps a region through a mode that reads the role with the other kind, also when a region was drawn there', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>a\nACGTACGTACGTAC\n>b\nACGTACGTACGTAC\n>c\nACGTACGTACGTAC\n');
    await draft.idle();
    draft.setIncluded('query', 'paste', [1, 2], false);
    await draft.idle();
    draft.setRegion('query', { start: '2', stop: '12' });

    draft.setProgram('blastp');
    await draft.idle();
    expect(draft.region('query')).toBeUndefined();
    // One record there as well (another table, so another record): its own region.
    draft.setIncluded('query', 'paste', [1, 2], false);
    await draft.idle();
    draft.setRegion('query', { start: '3', stop: '9' });
    expect(draft.parameters()).toEqual([['-query_loc', '3-9']]);

    draft.setProgram('blastn');
    await draft.idle();
    expect(draft.region('query')).toEqual({ start: '2', stop: '12' });
    expect(draft.parameters()).toEqual([['-query_loc', '2-12']]);
    draft.setProgram('blastp');
    await draft.idle();
    expect(draft.region('query')).toEqual({ start: '3', stop: '9' });
    // Cleared there, it stays set in the other kind.
    draft.setRegion('query', undefined);
    draft.setProgram('blastn');
    await draft.idle();
    expect(draft.region('query')).toEqual({ start: '2', stop: '12' });
  });

  // Line WQA's D13 (c) and D16, 2026-11-20: the engine's reader refuses a first line that may be a Seq-id in the CLI's
  // words with the data loaders on, and reads it as data with `[BLAST] DATA_LOADERS=none` of -conffile, as the CLI does.
  // The validation says which; the draft reads a refused source again, and checks the others again, with that reader.
  it("reads and checks the sources with the data loaders of the argv's registry, as the CLI reads them", async () => {
    const { draft, data } = setup({
      start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'nol.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
      validate: (argv, registry) => ({ ok: true, dataLoaders: !(argv.includes('-conffile') && registry !== undefined), parseDeflines: false }),
    });
    const readers: string[] = [];
    const indexSource = data.indexSource.bind(data);
    const seqId = (program: string) =>
      `the first line of the query ("2HHB") is not a defline and may be a sequence identifier that NCBI BLAST+ fetches through a data loader (from GenBank or a BLAST database), which is not supported by LOSAT's ${program.toUpperCase()} (start the query with a '>' defline, or set DATA_LOADERS=none in the [BLAST] section of .ncbirc)`;
    const checks: string[] = [];
    const checkInput = data.checkInput.bind(data);
    data.checkInput = async (reader, revisionIds) => {
      checks.push(`${reader.program}|${reader.role}|${reader.dataLoaders}`);
      return checkInput(reader, revisionIds);
    };
    data.indexSource = async (sourceId, reader) => {
      readers.push(`${reader.program}|${reader.role}|${reader.dataLoaders}`);
      // The engine's reader with the loaders on refuses the first line (the FakeScanner does not take Seq-ids).
      if (reader.dataLoaders) throw new Error(seqId(reader.program));
      return indexSource(sourceId, reader);
    };
    draft.setPaste('query', '2HHB\nMKLV\n');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', error: seqId('blastn') });
    // Another program: the refusal names it, so the source is read again with its reader.
    draft.setProgram('tblastx');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', error: seqId('tblastx') });
    expect(readers).toEqual(['blastn|query|true', 'tblastx|query|true']);
    draft.setExtra('-conffile nol.ini');
    draft.setConffile(file('nol.ini', '[BLAST]\nDATA_LOADERS=none\n'));
    await draft.idle();
    expect(draft.state.get().dataLoaders).toBe(false);
    expect(sourceOf(draft, 'query').status).toBe('ready');
    expect(readers.at(-1)).toBe('tblastx|query|false');
    expect(checks.at(-1)).toBe('tblastx|query|false');
    // Without the file, the loaders are on again: the table read with them off is checked again with them on.
    draft.setExtra('');
    await draft.idle();
    expect(draft.state.get().dataLoaders).toBe(true);
    expect(checks.at(-1)).toBe('tblastx|query|true');
  });

  // line WQA's D13 round 3, L1, 2026-11-20: the engine gives the data loaders of the registry of -conffile also when it
  // refuses another option of the argv, and the draft reads the inputs with them: the card does not ask for
  // DATA_LOADERS=none that the chosen file already sets while the argv is invalid.
  it('reads the sources with the data loaders of the registry while another option is refused', async () => {
    const { draft, data } = setup({
      start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'nol.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
      validate: (argv, registry) => {
        const dataLoaders = !(argv.includes('-conffile') && registry !== undefined);
        return argv.includes('-unknown_option') ? { ok: false, message: 'Unexpected extra argument: -unknown_option', dataLoaders, parseDeflines: false } : { ok: true, dataLoaders, parseDeflines: false };
      },
    });
    const readers: string[] = [];
    const indexSource = data.indexSource.bind(data);
    data.indexSource = async (sourceId, reader) => {
      readers.push(`${reader.program}|${reader.dataLoaders}`);
      if (reader.dataLoaders) throw new Error('the first line of the query ("2HHB") is not a defline and may be a sequence identifier');
      return indexSource(sourceId, reader);
    };
    draft.setPaste('query', '2HHB\nMKLV\n');
    draft.setExtra('-conffile nol.ini -unknown_option');
    draft.setConffile(file('nol.ini', '[BLAST]\nDATA_LOADERS=none\n'));
    await draft.idle();
    expect(draft.state.get().validation.state).toBe('invalid');
    expect(draft.state.get().dataLoaders).toBe(false);
    expect(sourceOf(draft, 'query').status).toBe('ready');
    expect(readers.at(-1)).toBe('blastn|false');
  });

  // An index that is running when the reader changes ends with the old reader's records or refusal; the input is read
  // again with the reader in force, whatever the order (line WQA's D13 round 2, M1, 2026-11-20; the review's probe).
  describe('an index that is running when its reader changes reads the input again with the reader in force', () => {
    const seqId = (program: string) =>
      `the first line of the query ("2HHB") is not a defline and may be a sequence identifier that NCBI BLAST+ fetches through a data loader (from GenBank or a BLAST database), which is not supported by LOSAT's ${program.toUpperCase()} (start the query with a '>' defline, or set DATA_LOADERS=none in the [BLAST] section of .ncbirc)`;
    const until = async (condition: () => boolean): Promise<void> => {
      for (let i = 0; i < 400 && !condition(); i++) await new Promise((resolve) => setTimeout(resolve, 5));
      expect(condition()).toBe(true);
    };

    it('-conffile turns the data loaders off while a refused first line is read with them on', async () => {
      const { draft, data } = setup({
        start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'nol.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
        validate: (argv, registry) => ({ ok: true, dataLoaders: !(argv.includes('-conffile') && registry !== undefined), parseDeflines: false }),
      });
      const readers: string[] = [];
      let release!: () => void;
      const gate = new Promise<void>((resolve) => (release = resolve));
      const indexSource = data.indexSource.bind(data);
      data.indexSource = async (sourceId, reader) => {
        readers.push(`${reader.program}|${reader.dataLoaders}`);
        // A large input: the reader with the loaders on takes a while, then refuses the first line.
        if (reader.dataLoaders) {
          await gate;
          throw new Error(seqId(reader.program));
        }
        return indexSource(sourceId, reader);
      };
      draft.setPaste('query', '2HHB\nMKLV\n');
      await until(() => readers.length === 1);
      draft.setExtra('-conffile nol.ini');
      draft.setConffile(file('nol.ini', '[BLAST]\nDATA_LOADERS=none\n'));
      await until(() => draft.state.get().dataLoaders === false);
      release();
      await draft.idle();
      expect(readers).toEqual(['blastn|true', 'blastn|false']);
      expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', name: 'query.fa' });
      expect(sourceOf(draft, 'query').error).toBeUndefined();
    });

    it('the program changes while the input is read', async () => {
      const { draft, data } = setup();
      const readers: string[] = [];
      let release!: () => void;
      const gate = new Promise<void>((resolve) => (release = resolve));
      data.indexSource = async (_sourceId, reader) => {
        readers.push(`${reader.program}|${reader.dataLoaders}`);
        if (reader.program === 'blastn') await gate;
        throw new Error(seqId(reader.program));
      };
      draft.setPaste('query', '2HHB\nACGT\n');
      await until(() => readers.length === 1);
      draft.setProgram('tblastx');
      await new Promise((resolve) => setTimeout(resolve, 5));
      release();
      await draft.idle();
      expect(readers).toEqual(['blastn|true', 'tblastx|true']);
      expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', error: seqId('tblastx') });
    });

    it('records read with the loaders off, ending after they turned on again, are read again (and refused)', async () => {
      const { draft, data } = setup({
        start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'nol.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
        validate: (argv, registry) => ({ ok: true, dataLoaders: !(argv.includes('-conffile') && registry !== undefined), parseDeflines: false }),
      });
      draft.setExtra('-conffile nol.ini');
      draft.setConffile(file('nol.ini', '[BLAST]\nDATA_LOADERS=none\n'));
      await draft.idle();
      expect(draft.state.get().dataLoaders).toBe(false);
      const readers: string[] = [];
      let release!: () => void;
      const gate = new Promise<void>((resolve) => (release = resolve));
      const indexSource = data.indexSource.bind(data);
      data.indexSource = async (sourceId, reader) => {
        readers.push(`${reader.program}|${reader.dataLoaders}`);
        if (reader.dataLoaders) throw new Error(seqId(reader.program));
        await gate;
        return indexSource(sourceId, reader);
      };
      draft.setPaste('query', '2HHB\nMKLV\n');
      await until(() => readers.length === 1);
      draft.setExtra('');
      await until(() => draft.state.get().dataLoaders);
      release();
      await draft.idle();
      expect(readers).toEqual(['blastn|false', 'blastn|true']);
      expect(sourceOf(draft, 'query')).toMatchObject({ status: 'failed', error: seqId('blastn') });
    });

    it('-parse_deflines clears cached tables and rescans every ready source, and restarts an in-flight scan', async () => {
      const { draft, data } = setup({
        validate: (argv) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }),
      });
      const scans: string[] = [];
      const indexSource = data.indexSource.bind(data);
      data.indexSource = async (sourceId, reader) => {
        scans.push(`${reader.program}|${reader.role}|${reader.parseDeflines}`);
        return indexSource(sourceId, reader);
      };
      draft.setPaste('query', '>q1\nACGT\n');
      draft.setPaste('subject', '>sp|P99995.1|NAME_W\nACGT\n');
      await draft.idle();
      expect(draft.state.get().parseDeflines).toBe(false);
      expect(scans).toEqual(['blastn|query|false', 'blastn|subject|false']);
      // Turning -parse_deflines on must bypass cached tables even though the parser kind stays the same.
      draft.setExtra('-parse_deflines');
      await draft.idle();
      expect(draft.state.get().parseDeflines).toBe(true);
      expect(scans).toEqual(['blastn|query|false', 'blastn|subject|false', 'blastn|query|true', 'blastn|subject|true']);
      // Turning it off rescans back to parseDeflines=false rather than reusing stale cached tables.
      draft.setExtra('');
      await draft.idle();
      expect(draft.state.get().parseDeflines).toBe(false);
      expect(scans).toEqual([
        'blastn|query|false',
        'blastn|subject|false',
        'blastn|query|true',
        'blastn|subject|true',
        'blastn|query|false',
        'blastn|subject|false',
      ]);
      // In-flight scan started with parseDeflines=false must re-run when -parse_deflines turns on mid-scan.
      let release!: () => void;
      const gate = new Promise<void>((resolve) => (release = resolve));
      const inflight: string[] = [];
      data.indexSource = async (sourceId, reader) => {
        inflight.push(`${reader.role}|${reader.parseDeflines}`);
        if (reader.role === 'subject' && !reader.parseDeflines) await gate;
        return indexSource(sourceId, reader);
      };
      draft.setPaste('subject', '>sp|P99995.1|NAME_W\nACGTACGT\n');
      await until(() => inflight.length === 1);
      draft.setExtra('-parse_deflines');
      await until(() => draft.state.get().parseDeflines === true);
      release();
      await draft.idle();
      expect(inflight).toEqual(['subject|false', 'query|true', 'subject|true']);
    });

    it('keeps a region while -parse_deflines, set or cleared, reads its record again, also by a change of the program', async () => {
      const { draft, requests } = setup({
        validate: (argv) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }),
      });
      draft.setPaste('query', '>q1\nACGTACGTAC\n');
      draft.addFiles('subject', [file('s.fa', '>s1\nACGTACGTACGTACGT\n>s1\nACGTACGTAC\n')]);
      await draft.idle();
      draft.setIncluded('subject', sourceOf(draft, 'subject').key, [0], false);
      await draft.idle();
      const revision = sourceOf(draft, 'query').base!.revisionId;
      // The option is typed first: the region is set on the table that its check then drops.
      draft.setExtra('-parse_deflines');
      draft.setRegion('query', { start: '2', stop: '8' });
      draft.setRegion('subject', { start: '3', stop: '9' });
      const both = [['-query_loc', '2-8'], ['-subject_loc', '3-9']];
      await draft.idle();
      expect(draft.state.get().parseDeflines).toBe(true);
      expect(sourceOf(draft, 'query').base!.revisionId).not.toBe(revision);
      expect(draft.parameters()).toEqual(both);
      // TBLASTX reads the same kind and has no -parse_deflines in its options.
      draft.setProgram('tblastx');
      await draft.idle();
      expect(draft.state.get().parseDeflines).toBe(false);
      expect(draft.parameters()).toEqual(both);
      draft.setProgram('blastn');
      await draft.idle();
      expect(draft.state.get().parseDeflines).toBe(true);
      expect(draft.parameters()).toEqual(both);
      expect(await draft.submit()).toMatchObject({ ok: true });
      expect(requests[0]![0]!.parameters).toEqual(both);
      // The other record of the file, of the same ID, and a text pasted anew with the same first line, have no region.
      draft.setIncluded('subject', sourceOf(draft, 'subject').key, [0], true);
      draft.setIncluded('subject', sourceOf(draft, 'subject').key, [1], false);
      draft.setPaste('query', '>q1\nTTTTTTTTTT\n');
      await draft.idle();
      expect([draft.region('query'), draft.region('subject')]).toEqual([undefined, undefined]);
    });

    it('says that Save settings leaves a region out while its record is read again', async () => {
      const { draft, data } = setup({
        validate: (argv) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }),
      });
      draft.setPaste('query', '>q1\nACGTACGTAC\n');
      draft.addFiles('subject', [file('s.fa', '>s1\nACGTACGTACGTACGT\n>s1\nACGTACGTAC\n')]);
      await draft.idle();
      const subject = sourceOf(draft, 'subject').key;
      draft.setIncluded('subject', subject, [1], false);
      draft.setRegion('subject', { start: '1', stop: '4' });
      draft.setIncluded('subject', subject, [1], true);
      draft.setIncluded('subject', subject, [0], false);
      draft.setRegion('query', { start: '2', stop: '8' });
      draft.setRegion('subject', { start: '3', stop: '9' });
      await draft.idle();
      expect(draft.notInSettings()).toEqual([]);
      let release!: () => void;
      const gate = new Promise<void>((resolve) => (release = resolve));
      const indexSource = data.indexSource.bind(data);
      data.indexSource = async (sourceId, reader) => {
        await gate;
        return indexSource(sourceId, reader);
      };
      draft.setExtra('-parse_deflines');
      await until(() => sourceOf(draft, 'subject').status === 'indexing');
      expect(draft.settings().options).toEqual(['-parse_deflines']);
      // Of the file, the region of the record that is left out is not named.
      expect(draft.notInSettings()).toEqual(['-query_loc 2-8 (the query is still being read)', '-subject_loc 3-9 (the subject is still being read)']);
      release();
      await draft.idle();
      expect(draft.notInSettings()).toEqual([]);
      expect(draft.settings().options).toEqual(expect.arrayContaining(['-query_loc', '2-8', '-subject_loc', '3-9']));
      // A reading that fails has no record either; with another input that gives a record, the region is not in force.
      data.indexSource = async (sourceId, reader) => {
        if (sourceId === sourceOf(draft, 'query').sourceId || sourceId === sourceOf(draft, 'subject').sourceId) throw new Error('changed on the disk');
        return indexSource(sourceId, reader);
      };
      draft.setExtra('');
      await draft.idle();
      expect(draft.notInSettings()).toEqual(['-query_loc 2-8 (the query could not be read)', '-subject_loc 3-9 (the subject could not be read)']);
      draft.addFiles('subject', [file('t.fa', '>t1\nACGTACGTAC\n')]);
      await draft.idle();
      expect(draft.notInSettings()).toEqual(['-query_loc 2-8 (the query could not be read)']);
    });

    describe('a region while the sequences are read again', () => {
      const parses = (argv: readonly string[]): ValidationResult => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') });
      const status = (draft: SearchDraft, index = 0) => sourceOf(draft, 'query', index).status;

      /** Holds each reading of `data` from now on: `release(n)` lets the n-th go; `change` replaces what a reading gives. */
      function holdReadings(data: DataService) {
        const gates: Array<() => void> = [];
        const indexSource = data.indexSource.bind(data);
        const change: { reading?: (read: typeof indexSource, ...call: Parameters<typeof indexSource>) => ReturnType<typeof indexSource> } = {};
        data.indexSource = async (...call) => {
          await new Promise<void>((resolve) => gates.push(resolve));
          return change.reading === undefined ? indexSource(...call) : change.reading(indexSource, ...call);
        };
        return { gates, change, release: (n: number) => gates[n]!() };
      }

      it('takes what is typed, and the search started meanwhile waits for the reading and uses it', async () => {
        const { draft, data, requests } = setup({ validate: parses });
        draft.setPaste('query', `>q1\n${'ACGT'.repeat(100)}\n`);
        draft.setPaste('subject', '>s1\nACGTACGTAC\n');
        await draft.idle();
        const { gates, release } = holdReadings(data);
        draft.setExtra('-parse_deflines');
        draft.setRegion('query', { start: '1', stop: '' });
        await until(() => gates.length === 2);
        expect(status(draft)).toBe('indexing');
        expect(draft.regionRecord('query')).toMatchObject({ id: 'q1', length: 400 });
        expect(draft.region('query')).toEqual({ start: '1', stop: '' });
        for (const [start, stop] of [['10', ''], ['10', '3'], ['10', '30'], ['10', '300']] as const) {
          draft.setRegion('query', { start, stop });
          expect(draft.region('query')).toEqual({ start, stop });
        }
        // The argv has it once the record is read.
        expect(draft.parameters()).toEqual([]);
        const submitted = draft.submit();
        await new Promise((resolve) => setTimeout(resolve, 5));
        expect(requests).toEqual([]);
        release(0);
        release(1);
        expect(await submitted).toMatchObject({ ok: true });
        expect(requests[0]![0]!.parameters).toEqual([['-query_loc', '10-300']]);
        expect(sourceOf(draft, 'query')).not.toHaveProperty('lastRead');
      });

      it('stays when another reading takes the place of one that runs, by the option cleared or by a program of the other kind', async () => {
        const { draft, data } = setup({ validate: parses });
        draft.setPaste('query', '>q1\nACGTACGTAC\n');
        await draft.idle();
        const { gates, release } = holdReadings(data);
        draft.setExtra('-parse_deflines');
        await until(() => gates.length === 1);
        draft.setRegion('query', { start: '2', stop: '8' });
        draft.setExtra('');
        await until(() => gates.length === 2);
        expect(draft.regionRecord('query')?.id).toBe('q1');
        expect(draft.region('query')).toEqual({ start: '2', stop: '8' });
        // BLASTP reads other records: their region is another one, and is typed as it is read.
        draft.setProgram('blastp');
        expect(status(draft)).toBe('indexing');
        expect(draft.regionRecord('query')?.id).toBe('q1');
        expect(draft.region('query')).toBeUndefined();
        draft.setRegion('query', { start: '3', stop: '9' });
        await until(() => gates.length === 3);
        for (const n of [0, 1, 2]) release(n);
        await draft.idle();
        expect(draft.parameters()).toEqual([['-query_loc', '3-9']]);
      });

      it('goes when there is no single record any more', async () => {
        const { draft, data } = setup({ validate: parses });
        draft.setPaste('query', '>q1\nACGTACGTAC\n');
        draft.setPaste('subject', '>s1\nACGTACGTAC\n>s2\nACGTACGTAC\n');
        await draft.idle();
        const { gates, change, release } = holdReadings(data);
        // The reading finds more records.
        change.reading = (read, _id, ...rest) => read(sourceOf(draft, 'subject').sourceId!, ...rest);
        draft.setExtra('-parse_deflines');
        await until(() => gates.length === 2);
        expect(draft.regionRecord('subject')).toBeUndefined();
        draft.setRegion('query', { start: '2', stop: '8' });
        release(0);
        release(1);
        await draft.idle();
        expect([draft.regionRecord('query'), draft.region('query'), draft.parameters()]).toEqual([undefined, undefined, []]);
        // It cannot read the input.
        delete change.reading;
        draft.setExtra('');
        await until(() => gates.length === 4);
        release(2);
        release(3);
        await draft.idle();
        expect(draft.region('query')).toEqual({ start: '2', stop: '8' });
        change.reading = () => Promise.reject(new Error('changed on the disk'));
        draft.setExtra('-parse_deflines');
        await until(() => gates.length === 6);
        expect(draft.regionRecord('query')?.id).toBe('q1');
        release(4);
        release(5);
        await draft.idle();
        expect(status(draft)).toBe('failed');
        expect(draft.regionRecord('query')).toBeUndefined();
        // Another text in the box is another source from its first letter.
        delete change.reading;
        draft.setPaste('query', '>q1\nACGTACGTAC\n');
        expect(draft.regionRecord('query')).toBeUndefined();
      });

      it('is of no record while one of two files is read again and the other is read', async () => {
        const { draft, data } = setup({ validate: parses });
        draft.addFiles('query', [file('a.fa', '>a1\nACGTACGTAC\n'), file('b.fa', '>b1\nACGTACGTAC\n')]);
        await draft.idle();
        // The first record has a region from when it was the only one.
        const other = sourceOf(draft, 'query', 1).key;
        draft.setIncluded('query', other, [0], false);
        draft.setRegion('query', { start: '2', stop: '8' });
        draft.setIncluded('query', other, [0], true);
        await draft.idle();
        const { gates, release } = holdReadings(data);
        draft.setExtra('-parse_deflines');
        await until(() => gates.length === 2);
        expect(draft.notInSettings()).toEqual([]);
        release(0);
        await until(() => status(draft) === 'ready');
        expect(status(draft, 1)).toBe('indexing');
        expect(draft.regionRecord('query')).toBeUndefined();
        release(1);
        await draft.idle();
        expect(draft.regionRecord('query')).toBeUndefined();
      });
    });

    it('keeps parseDeflines and triggers no rescan when a mid-edit argv fails to parse (Finding 3)', async () => {
      const { draft, data } = setup({
        validate: (argv) => {
          if (argv.includes('-evalue') && argv[argv.indexOf('-evalue') + 1] === undefined) {
            return { ok: false, message: 'Argument "-evalue". Value is missing', dataLoaders: true };
          }
          return { ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') };
        },
      });
      const scans: string[] = [];
      const origIndex = data.indexSource.bind(data);
      data.indexSource = async (id, reader) => {
        scans.push(`${reader.role}|${reader.parseDeflines}`);
        return origIndex(id, reader);
      };
      draft.setPaste('query', '>q1\nACGT\n>q2\nACGT\n>q3\nACGT\n');
      draft.setExtra('-parse_deflines');
      await draft.idle();
      draft.setIncluded('query', sourceOf(draft, 'query').key, [0, 2], false);
      expect([draft.state.get().parseDeflines, sourceOf(draft, 'query').excluded]).toEqual([true, [0, 2]]);
      const scansBefore = scans.length;
      // Typing an incomplete option makes validation omit parseDeflines: no rescan, exclusions stay.
      draft.setExtra('-parse_deflines -evalue');
      await draft.idle();
      expect([draft.state.get().validation.state, draft.state.get().parseDeflines, scans.length, sourceOf(draft, 'query').excluded]).toEqual([
        'invalid',
        true,
        scansBefore,
        [0, 2],
      ]);
    });

    it('keeps exclusions in excludedKeys across -parse_deflines changes (Finding 4)', async () => {
      const { draft, data } = setup({
        validate: (argv) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }),
      });
      const baseIndex = data.indexSource.bind(data);
      data.indexSource = async (sourceId, reader) => {
        const rev = await baseIndex(sourceId, reader);
        if (reader.role === 'subject' && reader.parseDeflines) {
          // Simulate a subject where record 0 (`>sp|P99995.1|X`) changes length under -parse_deflines
          // and record 3 disappears past a reader stop, while records 1 and 2 keep their offsets/lengths.
          return {
            ...rev,
            records: recordTableOf(rows(rev.records).slice(0, 3).map((rec, i) => (i === 0 ? { ...rec, length: rec.length + 10 } : rec))),
          };
        }
        return rev;
      };
      // Source without other-molecule records: 2 exclusions survive adding and removing -parse_deflines.
      draft.setPaste('query', '>q1\nACGT\n>q2\nCCCC\n>q3\nGGGG\n');
      // Source with an other-molecule record whose length changes and a trailing record that disappears
      // under -parse_deflines (s3 leaves the table and comes back excluded, per line WQA D16).
      draft.setPaste('subject', '>sp|P99995.1|X\nACGT\n>s1\nCCCC\n>s2\nGGGG\n>s3\nTTTT\n');
      await draft.idle();
      draft.setIncluded('query', sourceOf(draft, 'query').key, [0, 1], false);
      draft.setIncluded('subject', sourceOf(draft, 'subject').key, [1, 3], false);
      expect([sourceOf(draft, 'query').excluded, sourceOf(draft, 'subject').excluded]).toEqual([
        [0, 1],
        [1, 3],
      ]);

      for (const [extra, wantPd, wantSubj] of [
        ['-parse_deflines', true, [1]],
        ['', false, [1, 3]],
      ] as const) {
        draft.setExtra(extra);
        await draft.idle();
        expect([draft.state.get().parseDeflines, sourceOf(draft, 'query').excluded, sourceOf(draft, 'subject').excluded]).toEqual([
          wantPd,
          [0, 1],
          wantSubj,
        ]);
      }
    });

    it('keeps the key of a record absent from the current table across a -parse_deflines change (D16 + X7-5)', async () => {
      const { draft } = setup({
        validate: (argv) => ({ ok: true, dataLoaders: true, parseDeflines: argv.includes('-parse_deflines') }),
      });
      const ids = () => rows(sourceOf(draft, 'query').base!.records).map((r) => r.id);
      const excluded = () => sourceOf(draft, 'query').excluded;
      draft.setPaste('query', '>r0\nACGT\n>r1\nEFFILP\n@@@@@@\n>r2\nACGT\n');
      await draft.idle();
      draft.setProgram('blastp');
      await draft.idle();
      expect(ids()).toEqual(['r0', 'r1', 'r2']);
      draft.setIncluded('query', 'paste', [2], false);
      await draft.idle();
      draft.setProgram('blastn');
      await draft.idle();
      expect(ids()).toEqual(['r0']);
      draft.setIncluded('query', 'paste', [0], false);
      await draft.idle();
      expect(excluded()).toEqual([0]);
      // Control without the toggle: back to blastp keeps r0 and r2.
      draft.setProgram('blastp');
      await draft.idle();
      const control = [...excluded()];
      draft.setProgram('blastn');
      await draft.idle();
      draft.setExtra('-parse_deflines');
      await draft.idle();
      expect([draft.state.get().parseDeflines, excluded()]).toEqual([true, [0]]);
      draft.setProgram('blastp');
      await draft.idle();
      expect({ control, afterToggle: excluded() }).toEqual({ control: [0, 2], afterToggle: [0, 2] });
    });
  });

  it('reads a text pasted just before a program change once, with the new kind', async () => {
    const { draft, data } = setup();
    const kinds: number[] = [];
    const indexSource = data.indexSource.bind(data);
    data.indexSource = async (sourceId, reader) => {
      kinds.push(fastaParser(programById(reader.program), reader.role));
      return indexSource(sourceId, reader);
    };
    draft.setPaste('query', '>a\nMKLV\n>b\nMKLV\n');
    draft.setProgram('blastp');
    await draft.idle();
    expect(kinds).toEqual([2]);
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', parser: 2 });
  });
});

describe('SearchDraft gives the data layer back the sources it no longer shows (SURVEY #15)', () => {
  /** The data layer's sources of the form's cards (a source that cannot be read keeps none). */
  const shown = (draft: SearchDraft) =>
    (['query', 'subject'] as const)
      .flatMap((role) => draft.state.get()[role].sources.flatMap((source) => (source.sourceId === undefined ? [] : [source.sourceId])))
      .sort();
  const internals = (draft: SearchDraft) =>
    draft as unknown as { verdicts: Map<string, unknown>; revisions: Map<string, unknown>; sourceRevisions: Map<string, unknown> };

  it('drops a removed file, a cleared paste and a replaced paste, with their record tables and the draft caches', async () => {
    const { draft, held, dropped } = setup();
    draft.setPaste('query', '>q1\nACGT\n>q2\nACGT\n');
    draft.addFiles('subject', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    await draft.idle();
    draft.setIncluded('query', 'paste', [1], false);
    await draft.idle();
    expect(held()).toEqual({ sources: shown(draft), revisionSources: shown(draft) });
    expect(internals(draft).verdicts.size).toBeGreaterThan(0);
    const [paste, a] = [sourceOf(draft, 'query').sourceId!, sourceOf(draft, 'subject', 0).sourceId!];

    draft.removeSource('subject', 'file-1');
    draft.setPaste('query', '>q3\nACGT\n');
    await draft.idle();
    expect(dropped).toEqual([a, paste]);
    expect(held()).toEqual({ sources: shown(draft), revisionSources: shown(draft) });

    draft.setPaste('query', '');
    draft.removeSource('subject', 'file-2');
    await draft.idle();
    expect(held()).toEqual({ sources: [], revisionSources: [] });
    expect([internals(draft).verdicts.size, internals(draft).revisions.size, internals(draft).sourceRevisions.size]).toEqual([0, 0, 0]);
  });

  it('drops the sources of indexes that a newer text superseded, and of a source that cannot be read', async () => {
    const { draft, held } = setup({});
    // Each pause in typing indexes the text; the older indexes are still running.
    draft.setPaste('query', '>q\nA\n');
    await draft.idle();
    for (const text of ['>q\nAC\n', '>q\nACG\n', '>q\nACGT\n']) draft.setPaste('query', text);
    await draft.idle();
    draft.addFiles('subject', [file('bad.fa', '>s\nACGT\n>?2147483647\nAC\n')]);
    await draft.idle();
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'failed' });
    expect(held()).toEqual({ sources: shown(draft), revisionSources: shown(draft) });
    expect(shown(draft)).toHaveLength(1);
  });

  it('keeps a source through modes that read it with the other kind, both of its tables', async () => {
    const { draft, held, dropped } = setup();
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    const sourceId = sourceOf(draft, 'query').sourceId;
    draft.setProgram('blastp');
    await draft.idle();
    draft.setProgram('blastn');
    await draft.idle();
    expect(sourceOf(draft, 'query')).toMatchObject({ sourceId, status: 'ready', parser: 1 });
    expect(dropped).toEqual([]);
    expect(held().sources).toEqual([sourceId]);
  });

  it('lets a run keep its inputs in its snapshot: the sources go with the form, also one removed while the run is started', async () => {
    const { draft, held, dropped, coordinator, data } = setup({ useCoordinator: true });
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('subject', [file('s.fa', '>s\nACGTACGT\n')]);
    await draft.idle();
    const query = sourceOf(draft, 'query').sourceId!;
    const subject = sourceOf(draft, 'subject').sourceId!;
    // Removed while the search is started, between the snapshots of the query and of the subject.
    const build = data.buildRunInput.bind(data);
    let calls = 0;
    data.buildRunInput = async (revisionIds) => {
      if (++calls === 1) draft.removeSource('subject', 'file-1');
      return build(revisionIds);
    };
    expect(await draft.submit()).toMatchObject({ ok: true });
    expect(calls).toBe(2);
    // "Run LOSAT" held the removed subject until the run had its input.
    expect(dropped).toEqual([subject]);
    draft.setPaste('query', '');
    await draft.idle();
    expect(dropped).toEqual([subject, query]);
    expect(held()).toEqual({ sources: [], revisionSources: [] });
    const run = coordinator.state.get().runs[0]!;
    if (run.snapshot.kind === 'tool') throw new Error('expected search run');
    expect(new TextDecoder().decode(run.snapshot.subject.bytes)).toBe('>s\nACGTACGT\n');
    expect(recordKeyList(run.snapshot.subject.records)).toEqual([{ id: 's', length: 8 }]);
    await runEnd(coordinator, run.snapshot.runId);
    expect(await coordinator.readOutput(run.snapshot.runId, 6)).toContain('q\ts\t');
  });

  it('reads a file again after its source was dropped', async () => {
    const { draft, held } = setup();
    const same = file('s.fa', '>s\nACGT\n');
    draft.addFiles('subject', [same]);
    await draft.idle();
    draft.removeSource('subject', 'file-1');
    await draft.idle();
    expect(held().sources).toEqual([]);
    draft.addFiles('subject', [same]);
    await draft.idle();
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'ready', check: { state: 'ok', records: 1 } });
    expect(held().sources).toEqual(shown(draft));
  });

  it('drops the sources that an Example replaces', async () => {
    const { draft, held } = setup();
    draft.addFiles('subject', [file('s.fa', '>s\nACGT\n')]);
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    draft.useExample('refseq-16s-bacteria' as never, '>e\nACGT\n', file('bacteria.fna', '>b\nACGT\n'));
    await draft.idle();
    expect(held()).toEqual({ sources: shown(draft), revisionSources: shown(draft) });
    expect(shown(draft)).toHaveLength(2);
  });
});

describe('SearchDraft accessions (line WF-1)', () => {
  const NR = '>NR_074540.1 Bacillus cereus 16S\nACGTACGT\n';
  const AB = '>AB000001.1 Rhizoctonia solani\nGGCCAATT\n';

  it('keeps a box of accessions without a source until it is fetched, then reads the FASTA written into it', async () => {
    const fetcher = new FakeAccessionFetcher({ 'NR_074540.1': NR, 'AB000001.1': AB });
    const { draft } = setup({ fetcher });
    draft.setFetchSource('ncbi');
    draft.setPaste('query', 'nr_074540.1\n\nAB000001.1\n');
    await draft.idle();
    expect(draft.state.get().query.sources).toHaveLength(0);
    expect(draft.accessions('query')).toEqual(['NR_074540.1', 'AB000001.1']);
    expect(draft.readiness()).toBe('Fetch the query accessions first.');
    expect(fetcher.requests).toHaveLength(0);
    draft.fetchAccessions('query');
    await draft.idle();
    expect(fetcher.requests.map((r) => [r.source, r.kind, r.accession])).toEqual([
      ['ncbi', 'nucleotide', 'NR_074540.1'],
      ['ncbi', 'nucleotide', 'AB000001.1'],
    ]);
    expect(draft.state.get().query.paste).toBe(NR + AB);
    expect(draft.state.get().query.fetch).toBeUndefined();
    expect(rows(sourceOf(draft, 'query').base!.records).map((r) => r.id)).toEqual(['NR_074540.1', 'AB000001.1']);
  });

  it('asks the chosen source for the kind the program reads, and keeps the choice', async () => {
    const fetcher = new FakeAccessionFetcher({ P12345: '>sp|P12345|AATM_RABIT\nMALLHS\n' });
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    draft.setFetchSource('ebi');
    draft.setPaste('subject', 'P12345');
    draft.fetchAccessions('subject');
    await draft.idle();
    expect(fetcher.requests.map((r) => [r.source, r.kind, r.accession])).toEqual([['ebi', 'protein', 'P12345']]);
    expect(draft.state.get().fetchSource).toBe('ebi');
    expect(draft.state.get().subject.paste).toBe('>sp|P12345|AATM_RABIT\nMALLHS\n');
  });

  it('says why a fetch failed, leaves the box as it was, and asks EBI nothing it cannot serve', async () => {
    const fetcher = new FakeAccessionFetcher({ 'AB000001.1': AB, 'ZZ000001.1': { ok: false, reason: 'refused', status: 429 } });
    const { draft } = setup({ fetcher });
    draft.setFetchSource('ncbi');
    draft.setPaste('query', 'AB000001.1\nAB999999.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(draft.state.get().query.fetch).toEqual({ state: 'failed', message: 'NCBI has no nucleotide record AB999999.1.' });
    expect(draft.state.get().query.paste).toBe('AB000001.1\nAB999999.1');
    draft.setFetchSource('ebi');
    expect(draft.state.get().query.fetch).toBeUndefined();
    draft.setPaste('query', 'NR_074540.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(draft.state.get().query.fetch).toEqual({
      state: 'failed',
      message: 'EBI (ENA) has no RefSeq records: fetch NR_074540.1 from NCBI or CNCB.',
    });
    draft.setFetchSource('cncb');
    draft.setPaste('query', 'ZZ000001.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(draft.state.get().query.fetch).toEqual({
      state: 'failed',
      message: 'CNCB asks to wait (too many requests): fetch again in a moment.',
    });
    expect(fetcher.requests.map((r) => [r.source, r.accession])).toEqual([
      ['ncbi', 'AB000001.1'],
      ['ncbi', 'AB999999.1'],
      ['cncb', 'ZZ000001.1'],
    ]);
  });

  it('asks EBI nothing when one accession of the box is not for it', async () => {
    const fetcher = new FakeAccessionFetcher({ 'AB000001.1': AB });
    const { draft } = setup({ fetcher });
    draft.setFetchSource('ebi');
    draft.setPaste('query', 'AB000001.1\nNR_074540.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(fetcher.requests).toHaveLength(0);
    expect(draft.state.get().query.fetch).toMatchObject({ state: 'failed', message: expect.stringContaining('NR_074540.1') });
  });

  it('runs no search of accessions: Run neither fetches nor waits for a running fetch', async () => {
    const fetcher = new FakeAccessionFetcher({ 'NR_074540.1': NR });
    const { draft, requests } = setup({ fetcher });
    draft.setFetchSource('ncbi');
    draft.setPaste('subject', '>s\nACGT\n');
    fetcher.hold();
    draft.setPaste('query', 'NR_074540.1');
    draft.fetchAccessions('query');
    expect(await draft.submit()).toEqual({ ok: false, message: 'The query accession is still being fetched.' });
    fetcher.release();
    await draft.idle();
    expect(requests).toHaveLength(0);
    expect(draft.state.get().query.paste).toBe(NR);
  });

  it('drops a running fetch when the box is edited, and limits the fetched text', async () => {
    const fetcher = new FakeAccessionFetcher({ 'NR_074540.1': NR, 'NC_000001.11': `>NC_000001.11\n${'A'.repeat(10_000_001)}\n` });
    const { draft } = setup({ fetcher });
    draft.setFetchSource('ncbi');
    fetcher.hold();
    draft.setPaste('query', 'NR_074540.1');
    draft.fetchAccessions('query');
    await Promise.resolve();
    expect(draft.state.get().query.fetch).toEqual({ state: 'fetching', source: 'ncbi', done: 0, total: 1 });
    draft.setPaste('query', '>mine\nACGT\n');
    fetcher.release();
    await draft.idle();
    expect(draft.state.get().query.paste).toBe('>mine\nACGT\n');
    expect(draft.state.get().query.fetch).toBeUndefined();
    draft.setPaste('query', 'NC_000001.11');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(draft.state.get().query.fetch).toMatchObject({ state: 'failed', message: expect.stringContaining('larger than 10\u00a0MB') });
  });
});

describe('SearchDraft accessions from the fastest source (line WF-3)', () => {
  const AB = '>AB000001.1 Rhizoctonia solani\nGGCCAATT\n';
  const NR = '>NR_074540.1 Bacillus cereus 16S\nACGTACGT\n';
  const PROBE = '>MH011443.1 Homo sapiens TP53 (TP53) gene, exon 5 and partial cds\nTGGGTTGATT\n';
  const nucleotideProbes = { 'MH011443.1': PROBE };
  const asked = (fetcher: FakeAccessionFetcher) => fetcher.requests.map((r) => [r.source, r.accession, r.fresh ?? false]);

  it('races the sources with a fixed record on the first fetch, sends the accessions to the first that answers, and keeps the order', async () => {
    const fetcher = new FakeAccessionFetcher({ ...nucleotideProbes, 'AB000001.1': AB, 'NR_074540.1': NR });
    const { draft } = setup({ fetcher });
    expect(draft.state.get().fetchSource).toBe('fastest');
    fetcher.hold();
    draft.setPaste('query', 'AB000001.1');
    draft.fetchAccessions('query');
    await Promise.resolve();
    expect(draft.state.get().query.fetch).toEqual({ state: 'racing' });
    expect(draft.readiness()).toBe('The query accession is still being fetched.');
    // The race asks for its own record, never the user's accession, and not from the browser's cache.
    expect(asked(fetcher)).toEqual([
      ['ncbi', 'MH011443.1', true],
      ['ebi', 'MH011443.1', true],
      ['cncb', 'MH011443.1', true],
    ]);
    fetcher.release('ebi');
    await draft.idle();
    expect(draft.state.get().query.paste).toBe(AB);
    expect(asked(fetcher).slice(3)).toEqual([['ebi', 'AB000001.1', false]]);
    expect(draft.state.get().race.nucleotide?.answered.map((entry) => entry.source)).toEqual(['ebi']);
    fetcher.release('cncb');
    fetcher.release('ncbi');
    await draft.raceIdle();
    expect(draft.state.get().race.nucleotide).toEqual({
      answered: [
        { source: 'ebi', ms: 0 },
        { source: 'cncb', ms: 0 },
        { source: 'ncbi', ms: 0 },
      ],
      failed: [],
    });
    // The order stays: no race again, and a RefSeq accession goes to the first source that has it.
    draft.setPaste('subject', 'AB000001.1');
    draft.fetchAccessions('subject');
    draft.setPaste('query', 'NR_074540.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(asked(fetcher).slice(4)).toEqual([
      ['ebi', 'AB000001.1', false],
      ['cncb', 'NR_074540.1', false],
    ]);
    expect(draft.state.get().query.paste).toBe(NR);
  });

  it('races each kind once, with its own record, and keeps a chosen source', async () => {
    const fetcher = new FakeAccessionFetcher({
      'ncbi:NP_414542.1': '>NP_414542.1 thr operon leader peptide\nMKRISTTITTTITITTGNGAG\n',
      'ebi:P0AD86': '>sp|P0AD86|LPT_ECOLI thr operon leader peptide\nMKRISTTITTTITITTGNGAG\n',
      P12345: '>sp|P12345|AATM_RABIT\nMALLHS\n',
    });
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    draft.setPaste('subject', 'P12345');
    draft.fetchAccessions('subject');
    await draft.idle();
    await draft.raceIdle();
    expect(asked(fetcher)).toEqual([
      ['ncbi', 'NP_414542.1', true],
      ['ebi', 'P0AD86', true],
      ['cncb', 'NP_414542.1', true],
      ['ncbi', 'P12345', false],
    ]);
    expect(draft.state.get().race.protein).toEqual({
      answered: [
        { source: 'ncbi', ms: 0 },
        { source: 'ebi', ms: 0 },
      ],
      failed: ['cncb'],
    });
    expect(draft.state.get().race.nucleotide).toBeUndefined();
    draft.setFetchSource('cncb');
    draft.setPaste('subject', 'WP_000001.1');
    draft.fetchAccessions('subject');
    await draft.idle();
    expect(asked(fetcher).slice(4)).toEqual([['cncb', 'WP_000001.1', false]]);
    expect(draft.state.get().fetchSource).toBe('cncb');
  });

  it('goes to NCBI when no source that serves the accessions answered, and races again after a race without answers', async () => {
    const fetcher = new FakeAccessionFetcher({
      'ebi:MH011443.1': PROBE,
      'NR_074540.1': NR,
      'AB000001.1': AB,
    });
    const { draft } = setup({ fetcher });
    fetcher.hold('ebi');
    // EBI has no RefSeq records: its answer would not count for this box.
    draft.setPaste('query', 'NR_074540.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(asked(fetcher).slice(3)).toEqual([['ncbi', 'NR_074540.1', false]]);
    expect(draft.state.get().race.nucleotide).toEqual({ answered: [], failed: ['ncbi', 'cncb'] });
    fetcher.release('ebi');
    await draft.raceIdle();
    expect(draft.state.get().race.nucleotide?.answered.map((entry) => entry.source)).toEqual(['ebi']);

    const offline = new FakeAccessionFetcher({ 'AB000001.1': AB });
    const second = setup({ fetcher: offline });
    second.draft.setPaste('query', 'AB000001.1');
    second.draft.fetchAccessions('query');
    await second.draft.idle();
    await second.draft.raceIdle();
    expect(second.draft.state.get().race.nucleotide).toBeUndefined();
    expect(second.draft.state.get().query.paste).toBe(AB);
    second.draft.setPaste('subject', 'AB000001.1');
    second.draft.fetchAccessions('subject');
    await second.draft.idle();
    expect(offline.requests.filter((r) => r.fresh === true)).toHaveLength(6);
  });

  it('sends no accession to a source that lacks it: UniProt not to CNCB, GenBase only to CNCB', async () => {
    const fetcher = new FakeAccessionFetcher({
      'NP_414542.1': '>NP_414542.1 thr operon leader peptide\nMKRISTTITTTITITTGNGAG\n',
      'ebi:P0AD86': '>sp|P0AD86|LPT_ECOLI thr operon leader peptide\nMKRISTTITTTITITTGNGAG\n',
      P12345: '>sp|P12345|AATM_RABIT\nMALLHS\n',
      'C_AA004835.1': '>C_AA004835.1 SARS-CoV-2\nACGT\n',
    });
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    fetcher.hold('ncbi', 'ebi');
    draft.setPaste('subject', 'P12345');
    draft.fetchAccessions('subject');
    // CNCB answers first, but it has no UniProt records: the fetch waits for NCBI or EBI.
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(draft.state.get().race.protein?.answered.map((entry) => entry.source)).toEqual(['cncb']);
    expect(draft.state.get().subject.fetch).toEqual({ state: 'racing' });
    fetcher.release('ebi');
    await draft.idle();
    expect(asked(fetcher).slice(3)).toEqual([['ebi', 'P12345', false]]);
    fetcher.release();
    await draft.raceIdle();

    // Only CNCB has GenBase records: no race, and EBI is not asked.
    draft.setProgram('blastn');
    draft.setPaste('query', 'C_AA004835.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(asked(fetcher).slice(4)).toEqual([['cncb', 'C_AA004835.1', false]]);
    expect(draft.state.get().race.nucleotide).toBeUndefined();
    draft.setFetchSource('ebi');
    draft.setPaste('query', 'C_AA004835.1');
    draft.fetchAccessions('query');
    await draft.idle();
    expect(draft.state.get().query.fetch).toEqual({
      state: 'failed',
      message: 'EBI (ENA) has no GenBase records: fetch C_AA004835.1 from CNCB.',
    });

    // No one site has both.
    draft.setFetchSource('fastest');
    draft.setProgram('blastp');
    draft.setPaste('subject', 'C_AA004835.1\nP12345');
    draft.fetchAccessions('subject');
    await draft.idle();
    expect(draft.state.get().subject.fetch).toEqual({
      state: 'failed',
      message: 'No one site has all of these accessions: C_AA004835.1 only from CNCB, P12345 only from NCBI or EBI.',
    });
    expect(asked(fetcher)).toHaveLength(5);
  });

  it('lets the race finish when the box is edited during it, and sends nothing of the box', async () => {
    const fetcher = new FakeAccessionFetcher({ ...nucleotideProbes, 'AB000001.1': AB });
    const { draft } = setup({ fetcher });
    fetcher.hold();
    draft.setPaste('query', 'AB000001.1');
    draft.fetchAccessions('query');
    await Promise.resolve();
    draft.setPaste('query', '>mine\nACGT\n');
    expect(draft.state.get().query.fetch).toBeUndefined();
    fetcher.release();
    await draft.idle();
    await draft.raceIdle();
    expect(asked(fetcher).map(([, accession]) => accession)).toEqual(['MH011443.1', 'MH011443.1', 'MH011443.1']);
    expect(draft.state.get().query.paste).toBe('>mine\nACGT\n');
    expect(draft.state.get().race.nucleotide?.answered).toHaveLength(3);
  });
});

describe('SearchDraft accessions by groups, one site a press (line WF-5)', () => {
  const C1 = '>C_AA004835.1 SARS-CoV-2\nMESLVPGFNE\n';
  // Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
  const C2 = '>C_AA000002.1 other\nMKTAYIAKQR\n';
  const P = '>sp|P12345|AATM_RABIT\nMALLHS\n';
  const records = { 'C_AA004835.1': C1, 'C_AA000002.1': C2, P12345: P };
  const asked = (fetcher: FakeAccessionFetcher) => fetcher.requests.map((r) => [r.source, r.accession]);

  it('sends each group only to the site pressed, holds what came, and writes the box in its order once all have come', async () => {
    const fetcher = new FakeAccessionFetcher(records);
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    draft.setPaste('query', '>q\nMALLHS\n');
    draft.setPaste('subject', 'C_AA004835.1\nP12345\nC_AA000002.1');
    draft.fetchGroup('subject', 0, 'cncb');
    await draft.idle();
    expect(asked(fetcher)).toEqual([
      ['cncb', 'C_AA004835.1'],
      ['cncb', 'C_AA000002.1'],
    ]);
    expect(draft.state.get().subject.fetched).toEqual({ 0: { fasta: C1, source: 'cncb' }, 2: { fasta: C2, source: 'cncb' } });
    expect(draft.state.get().subject.paste).toBe('C_AA004835.1\nP12345\nC_AA000002.1');
    expect(draft.readiness()).toBe('Fetch the subject accessions first.');
    // A site that does not serve the group is not asked.
    draft.fetchGroup('subject', 1, 'cncb');
    await draft.idle();
    expect(fetcher.requests).toHaveLength(2);
    fetcher.hold('ebi');
    draft.fetchGroup('subject', 1, 'ebi');
    await Promise.resolve();
    expect(draft.state.get().subject.fetch).toEqual({ state: 'fetching', source: 'ebi', done: 0, total: 1 });
    expect(draft.readiness()).toBe('The subject accessions are still being fetched.');
    fetcher.release();
    await draft.idle();
    await draft.raceIdle();
    expect(asked(fetcher).slice(2)).toEqual([['ebi', 'P12345']]);
    expect(draft.state.get().subject.paste).toBe(C1 + P + C2);
    expect(draft.state.get().subject.fetched).toBeUndefined();
    expect(draft.state.get().subject.fetch).toBeUndefined();
    expect(rows(sourceOf(draft, 'subject').base!.records).map((r) => r.id)).toEqual(['C_AA004835.1', 'sp|P12345|AATM_RABIT', 'C_AA000002.1']);
    // No race: a group goes to the site pressed.
    expect(fetcher.requests.filter((r) => r.fresh === true)).toHaveLength(0);
    expect(draft.state.get().race).toEqual({});
  });

  it('names the site and the accession of a failed group, keeps the groups that came, and fetches that group again alone', async () => {
    const fetcher = new FakeAccessionFetcher({
      ...records,
      'ncbi:P12345': { ok: false, reason: 'unreachable', detail: 'offline' },
    });
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    draft.setPaste('query', 'C_AA004835.1\nP12345');
    draft.fetchGroup('query', 0, 'cncb');
    await draft.idle();
    draft.fetchGroup('query', 1, 'ncbi');
    await draft.idle();
    expect(draft.state.get().query.fetch).toEqual({ state: 'failed', message: 'P12345: NCBI could not be reached (offline).' });
    expect(draft.state.get().query.fetched).toEqual({ 0: { fasta: C1, source: 'cncb' } });
    // Another choice clears the message, not what came.
    draft.clearFetchFailure('query');
    expect(draft.state.get().query.fetch).toBeUndefined();
    expect(draft.state.get().query.fetched).toEqual({ 0: { fasta: C1, source: 'cncb' } });
    draft.fetchGroup('query', 1, 'ebi');
    await draft.idle();
    expect(asked(fetcher)).toEqual([
      ['cncb', 'C_AA004835.1'],
      ['ncbi', 'P12345'],
      ['ebi', 'P12345'],
    ]);
    expect(draft.state.get().query.paste).toBe(C1 + P);
  });

  it('drops what came when the box is edited or the mode reads the other kind, and counts the whole box against the limit', async () => {
    const fetcher = new FakeAccessionFetcher({ ...records, 'C_AA000003.1': `>C_AA000003.1\n${'M'.repeat(10_000_000 - C1.length)}\n` });
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    draft.setPaste('subject', 'C_AA004835.1\nP12345');
    draft.fetchGroup('subject', 0, 'cncb');
    await draft.idle();
    draft.setPaste('subject', 'C_AA004835.1\nP12345\n');
    expect(draft.state.get().subject.fetched).toBeUndefined();
    draft.fetchGroup('subject', 0, 'cncb');
    await draft.idle();
    expect(draft.state.get().subject.fetched).toEqual({ 0: { fasta: C1, source: 'cncb' } });
    // BLASTN's subject is nucleotide: there CNCB serves both, and the box has no groups.
    draft.setProgram('blastn');
    expect(draft.state.get().subject.fetched).toBeUndefined();
    draft.fetchGroup('subject', 0, 'cncb');
    await draft.idle();
    expect(fetcher.requests).toHaveLength(2);

    draft.setProgram('blastp');
    draft.setPaste('subject', 'C_AA004835.1\nP12345\nC_AA000003.1');
    draft.fetchGroup('subject', 1, 'ncbi');
    await draft.idle();
    draft.fetchGroup('subject', 0, 'cncb');
    await draft.idle();
    expect(draft.state.get().subject.fetch).toMatchObject({ state: 'failed', message: expect.stringContaining('larger than 10\u00a0MB') });
    expect(draft.state.get().subject.fetched).toEqual({ 1: { fasta: P, source: 'ncbi' } });
  });

  it('writes nothing of a group whose fetch an edit or a mode of the other kind stopped', async () => {
    const fetcher = new FakeAccessionFetcher(records);
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    draft.setPaste('subject', 'C_AA004835.1\nP12345');
    fetcher.hold();
    draft.fetchGroup('subject', 0, 'cncb');
    await Promise.resolve();
    draft.setPaste('subject', 'C_AA004835.1\nP12345\n');
    fetcher.release();
    await draft.idle();
    expect(draft.state.get().subject.fetched).toBeUndefined();
    expect(draft.state.get().subject.fetch).toBeUndefined();
    expect(draft.state.get().subject.paste).toBe('C_AA004835.1\nP12345\n');
    fetcher.hold();
    draft.fetchGroup('subject', 1, 'ncbi');
    await Promise.resolve();
    draft.setProgram('blastn');
    fetcher.release();
    await draft.idle();
    expect(draft.state.get().subject.fetched).toBeUndefined();
    expect(draft.state.get().subject.fetch).toBeUndefined();
  });

  it('fetches a box that one site serves whole with the one Fetch, not by groups', async () => {
    const fetcher = new FakeAccessionFetcher(records);
    const { draft } = setup({ fetcher });
    draft.setProgram('blastp');
    draft.setPaste('subject', 'C_AA004835.1\nC_AA000002.1');
    draft.fetchGroup('subject', 0, 'cncb');
    await draft.idle();
    expect(fetcher.requests).toHaveLength(0);
  });
});

describe('SearchDraft submit', () => {
  it('refuses to queue without inputs, with every record excluded, or with a refused input', async () => {
    const { draft, requests } = setup();
    expect(await draft.submit()).toEqual({ ok: false, message: 'Add the query sequences: paste them or open FASTA files.' });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT!ACGT\n');
    await draft.idle();
    const refused = await draft.submit();
    expect(refused.ok).toBe(false);
    expect(!refused.ok && refused.message).toMatch(/^Subject \(pasted\): subject record 1 \(s\) has/);
    draft.setIncluded('subject', 'paste', [0], false);
    expect(await draft.submit()).toEqual({ ok: false, message: 'Every subject record is excluded.' });
    expect(requests).toHaveLength(0);
    expect(draft.state.get().message).toEqual({ kind: 'error', text: 'Every subject record is excluded.' });
  });

  it("queues BLASTX with the regions of its nucleotide query and protein subject (DW-39)", async () => {
    const { draft, requests } = setup();
    draft.setPaste('query', '>q\nACGTACGTAC\n');
    draft.setPaste('subject', '>s\nMKLVMKLV\n');
    await draft.idle();
    draft.setProgram('blastx');
    await draft.idle();
    expect(draft.regionRecord('query')?.id).toBe('q');
    expect(draft.regionRecord('subject')?.id).toBe('s');
    draft.setRegion('query', { start: '2', stop: '8' });
    draft.setRegion('subject', { start: '3', stop: '8' });
    expect(draft.parameters()).toEqual([
      ['-query_loc', '2-8'],
      ['-subject_loc', '3-8'],
    ]);
    // The subject's region is checked against its residues, the query's against its bases.
    draft.setRegion('subject', { start: '3', stop: '9' });
    expect(await draft.submit()).toEqual({
      ok: false,
      message: 'Subject region: The stop must be between 1 and 8, the length of the record.',
    });
    draft.setRegion('subject', undefined);
    draft.setRegion('query', { start: '2', stop: '10' });
    expect(await draft.submit()).toMatchObject({ ok: true });
    expect(requests.at(-1)![0]!).toMatchObject({ program: 'blastx', parameters: [['-query_loc', '2-10']] });
  });

  // Line WQA's D21, 2026-11-23 (S3-3, and F1/F2 of the review of D20): the card shows the plain name and the inflated size, but the
  // run's argv names the file as the user gave it, where the command line writes the name (outfmt 0 and 7's `Input:` line, SAM's
  // command line) and the command shown can be typed.
  it("opens a file named .gz under its plain name and inflated size, and names it in the argv as the user gave it", async () => {
    const { draft, requests } = setup();
    draft.addFiles('subject', [new File([gzipSync('>a\nACGT\n')], 'x.fa.gz')]);
    draft.addFiles('query', [new File([zstdCompressSync('>q\nACGT\n')], 'Q.FA.ZST')]);
    await draft.idle();
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'ready', name: 'x.fa', size: 8, inflatedFrom: 'x.fa.gz' });
    expect(draft.inputName('subject')).toBe('x.fa.gz');
    expect(draft.inputName('query')).toBe('Q.FA.ZST');
    expect(await draft.submit()).toMatchObject({ ok: true });
    const [request] = requests[0]!;
    expect(datasetOf(request!, 'subject')).toMatchObject({ name: 'x.fa.gz', plainName: 'x.fa' });
    expect(datasetOf(request!, 'query')).toMatchObject({ name: 'Q.FA.ZST', plainName: 'Q.FA' });
  });

  it('gives no name to several files searched together or to pasted text: the run names them (DECISIONS 44)', async () => {
    const { draft, requests } = setup();
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('subject', [file('a.fa', '>a\nACGT\n'), new File([gzipSync('>b\nACGT\n')], 'b.fa.gz')]);
    await draft.idle();
    expect(await draft.submit()).toMatchObject({ ok: true });
    const [request] = requests[0]!;
    expect(datasetOf(request!, 'query').name).toBeUndefined();
    expect(datasetOf(request!, 'subject').name).toBeUndefined();
    expect(datasetOf(request!, 'query').from).toEqual([{ name: 'pasted text', records: 1, leftOut: [], leftOutCount: 0 }]);
    expect(datasetOf(request!, 'subject').from).toHaveLength(2);
  });

  // Line WQA's D20, S3-2, 2026-11-23: the button's count is the number of runs that Run LOSAT starts (one `inputGroups`).
  it("counts one run for every help or version word whatever the inputs, as Run LOSAT starts one", async () => {
    const kinds = {
      '-h': 'help',
      '-help': 'help',
      '-help-full': 'help',
      '-xmlhelp': 'help',
      '-version': 'version',
      '-version-full': 'version',
      '-version-full-xml': 'version',
      '-version-full-json': 'version',
    } as const;
    const { draft, requests, coordinator } = setup({
      useCoordinator: true,
      start: (argv) => {
        const word = argv.find((w) => w in kinds) as keyof typeof kinds | undefined;
        return { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: word === undefined ? null : kinds[word], database: false } };
      },
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    draft.setMode('query', 'separate');
    expect(draft.runCount()).toBe(2);
    expect(draft.printsKind()).toBeNull();
    for (const [word, kind] of Object.entries(kinds)) {
      draft.setExtra(word);
      await draft.idle();
      expect(draft.runCount(), word).toBe(1);
      expect(draft.printsKind(), word).toBe(kind);
      const before = requests.length;
      const result = await draft.submit();
      expect(result, word).toMatchObject({ ok: true });
      expect(requests.length, word).toBe(before + 1);
      expect(requests.at(-1), word).toHaveLength(1);
      const runId = (result as { runIds: readonly string[] }).runIds[0]!;
      expect(coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!.snapshot.prints, word).toBe(kind);
    }
    draft.setExtra('');
    await draft.idle();
    expect(draft.runCount()).toBe(2);
    expect(draft.printsKind()).toBeNull();
  });

  // Line WQA's D20 round 4: the page reads the engine's latest answer; an edit that leaves the print word (a file added, another
  // option edited) does not set it aside, so the line and the run count do not flip to a search and back.
  it('keeps the print of the last answer across an edit that leaves the print word', async () => {
    const { draft } = setup({
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false },
      }),
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    draft.setMode('query', 'separate');
    draft.setExtra('-version');
    await draft.idle();
    expect(draft.printsKind()).toBe('version');
    expect(draft.runCount()).toBe(1);
    // An edit that leaves the word: nothing flips before the engine answers.
    draft.setExtra('-version -outfmt 17');
    draft.addFiles('query', [file('c.fa', '>c\nACGT\n')]);
    expect(draft.printsKind()).toBe('version');
    expect(draft.runCount()).toBe(1);
    await draft.idle();
    expect(draft.printsKind()).toBe('version');
    expect(draft.runCount()).toBe(1);
    // The word goes: the answer changes with the engine's.
    draft.setExtra('');
    await draft.idle();
    expect(draft.printsKind()).toBeNull();
    expect(draft.runCount()).toBe(3);
  });

  // Line WQA's D33 (S4-8): between an edit of the Additional options and the engine's answer for its words, the count is not that
  // of the older argv: it names no number (one run), then the answer's.
  it('does not show the run count of an older argv between a print word and its answer', async () => {
    const { draft } = setup({
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false },
      }),
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    draft.setMode('query', 'separate');
    await draft.idle();
    expect(draft.runCount()).toBe(2);
    // A word that prints: no window with the old count 2.
    draft.setExtra('-version');
    expect(draft.runCount()).toBe(1);
    await draft.idle();
    expect(draft.runCount()).toBe(1);
    expect(draft.printsKind()).toBe('version');
    // The word taken out: the older answer's 1 does not stand either; the count of the search comes with the answer.
    draft.setExtra('');
    expect(draft.runCount()).toBe(1);
    await draft.idle();
    expect(draft.runCount()).toBe(2);
    // A word that does not print: the same, then 2.
    draft.setExtra('-outfmt 17');
    expect(draft.runCount()).toBe(1);
    await draft.idle();
    expect(draft.runCount()).toBe(2);
    // An edit that leaves the extra words (another input) keeps the count of the answer.
    draft.addFiles('query', [file('c.fa', '>c\nACGT\n')]);
    await draft.idle();
    expect(draft.runCount()).toBe(3);
  });

  // Line WQA's D33 R1 (M1): the engine's start is asked at once on an edit of the words, not after the form's pause and the
  // validation, so the blank of the count lasts a round trip; typing a word that does not print never blanks a longer time.
  it('asks the engine start for the typed words at once, and one at a time', async () => {
    const asked: string[][] = [];
    const { draft } = setup({
      start: (argv) => {
        asked.push([...argv]);
        return { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false } };
      },
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setMode('query', 'separate');
    await draft.idle();
    const before = asked.length;
    draft.setExtra('-outfmt 17');
    expect(draft.runCount()).toBe(1);
    // A round trip (a microtask turn of the fake engine), not the form's pause.
    await Promise.resolve();
    await Promise.resolve();
    await Promise.resolve();
    expect(asked.length).toBeGreaterThan(before);
    expect(asked.at(-1)).toContain('-outfmt');
    expect(draft.runCount()).toBe(2);
    await draft.idle();
    expect(draft.runCount()).toBe(2);
  });

  // Line WQA's D33 R1 (M2): while the validation of unchanged words runs ("checking"), the count of an argv that prints stays 1.
  it('keeps the count of a print argv while the validation checks, with the words unchanged', async () => {
    let release: (() => void) | undefined;
    let hold = false;
    const { draft } = setup({
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false },
      }),
      validate: async () => {
        if (hold) await new Promise<void>((resolve) => void (release = resolve));
        return { ok: true, dataLoaders: true, parseDeflines: false };
      },
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setMode('query', 'separate');
    draft.setExtra('-version');
    await draft.idle();
    expect(draft.runCount()).toBe(1);
    hold = true;
    draft.addFiles('query', [file('c.fa', '>c\nACGT\n')]);
    for (let i = 0; i < 50 && draft.state.get().validation.state !== 'checking'; i++) await new Promise((resolve) => setTimeout(resolve, 5));
    expect(draft.state.get().validation.state).toBe('checking');
    expect(draft.runCount()).toBe(1);
    release?.();
    hold = false;
    await draft.idle();
    expect(draft.runCount()).toBe(1);
  });

  // Line WQA's D33 R2 (L-c): the line under Run LOSAT and the button's count read one answer of the engine's start, so they change
  // in one render: the line says the run prints as soon as the count drops to one run for the word, not after the validation.
  it("shows the line's print and the button's count from one answer, before the validation has run", async () => {
    let release: (() => void) | undefined;
    let hold = false;
    const { draft } = setup({
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false },
      }),
      validate: async () => {
        if (hold) await new Promise<void>((resolve) => void (release = resolve));
        return { ok: true, dataLoaders: true, parseDeflines: false };
      },
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setMode('query', 'separate');
    await draft.idle();
    expect([draft.runCount(), draft.shownPrintsKind()]).toEqual([2, null]);
    hold = true;
    // A round trip of the engine's start (a few microtask turns of the fake engine), not the validation's.
    const roundTrip = async () => {
      for (let i = 0; i < 5; i++) await Promise.resolve();
    };
    draft.setExtra('-version');
    await roundTrip();
    // The start has answered for the word; the validation has not (printsKind waits for it): the line reads the count's answer.
    expect(draft.printsKind()).toBeNull();
    expect([draft.runCount(), draft.shownPrintsKind()]).toEqual([1, 'version']);
    release?.();
    hold = false;
    await draft.idle();
    expect([draft.runCount(), draft.shownPrintsKind(), draft.printsKind()]).toEqual([1, 'version', 'version']);
    // Taken out: until the start answers, the button names no count and the line keeps the older answer; then both change.
    hold = true;
    draft.setExtra('');
    expect([draft.runCount(), draft.shownPrintsKind()]).toEqual([1, 'version']);
    await roundTrip();
    expect([draft.runCount(), draft.shownPrintsKind()]).toEqual([2, null]);
    release?.();
    hold = false;
    await draft.idle();
    // Words that cannot be read print nothing, and the count is the inputs'.
    draft.setExtra("-version '");
    expect([draft.runCount(), draft.shownPrintsKind()]).toEqual([2, null]);
  });

  // Line WQA's D33 R3 (M1): words that the argv cannot be built with (a word that the form sets, `--`) start no run and print
  // nothing: the line under Run LOSAT no longer says the version of the words before them, at once and after the check.
  it('shows no print for words that the argv cannot be built with, after -version', async () => {
    const { draft } = setup({
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false },
      }),
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setMode('query', 'separate');
    for (const words of ['-out r.txt', '-mt_mode 1', '-version -out r.txt', '--']) {
      draft.setExtra('-version');
      await draft.idle();
      expect([draft.runCount(), draft.shownPrintsKind(), draft.printsKind()], words).toEqual([1, 'version', 'version']);
      draft.setExtra(words);
      expect([draft.runCount(), draft.shownPrintsKind()], words).toEqual([2, null]);
      await draft.idle();
      expect([draft.runCount(), draft.shownPrintsKind(), draft.printsKind()], words).toEqual([2, null, null]);
      expect(draft.state.get().validation.state, words).toBe('invalid');
    }
  });

  // Line WQA's D33 R1: a press in the gap between the word and the engine's answer starts the one run that prints (the
  // validation settles first), whatever the button said.
  it('starts one run for a print word pressed before the engine has answered', async () => {
    const { draft, requests } = setup({
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false },
      }),
    });
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setMode('query', 'separate');
    await draft.idle();
    draft.setExtra('-version');
    expect(draft.runCount()).toBe(1);
    const result = await draft.submit();
    expect(result).toMatchObject({ ok: true });
    expect(requests.at(-1)).toHaveLength(1);
  });

  // Line WQA's D20 round 4: Run LOSAT reads whether the argv prints after the validation is idle, so a word typed just before
  // the press (a pasted accession is not refused with the accession message) or taken out (the accession check is not
  // skipped) decides as the engine's answer for the argv says.
  it('reads whether the argv prints after the validation has answered, for the accession check', async () => {
    const { draft, requests } = setup({
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-version') ? 'version' : null, database: false },
      }),
    });
    draft.setPaste('query', 'NC_000913.3');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    // Not answered yet for the word just typed: the accession box would be refused if the older answer were read.
    draft.setExtra('-version');
    const typed = await draft.submit();
    expect(typed).toMatchObject({ ok: true });
    expect(requests.at(-1)).toHaveLength(1);
    // And the word taken out just before the press: the accession box is refused again.
    draft.setExtra('');
    const removed = await draft.submit();
    expect(removed.ok).toBe(false);
    expect((removed as { message: string }).message).toMatch(/accession/i);
  });

  // A pin of the current behaviour, not a regression test: runCount() and submit() both read `inputGroups()`, which leaves out a
  // query file whose records are all excluded, so the label and the runs agreed before line WQA's D20 too (the Open case of
  // sweep 3, Firefox seed 31 walk 1).
  it('pins that the count and the runs agree when a query file has no record left in separate mode', async () => {
    const { draft, requests } = setup();
    draft.addFiles('query', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    draft.setMode('query', 'separate');
    expect(draft.runCount()).toBe(2);
    const second = sourceOf(draft, 'query', 1);
    draft.setIncluded('query', second.key, [0], false);
    expect(draft.runCount()).toBe(1);
    expect(await draft.submit()).toMatchObject({ ok: true });
    expect(requests.at(-1)).toHaveLength(1);
    expect(datasetOf(requests.at(-1)![0]!, 'query').name).toBe('a.fa');
  });

  it('runs an empty query, also from an empty .gz or .zst file, as the command line does', async () => {
    for (const empty of [file('e.fa', ''), new File([gzipSync('')], 'e.fa.gz'), new File([zstdCompressSync('')], 'e.fa.zst')]) {
      const { draft, requests } = setup();
      draft.addFiles('query', [empty]);
      draft.addFiles('subject', [file('s.fa', '>s\nACGTACGT\n')]);
      await draft.idle();
      expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', size: 0, check: { state: 'ok', records: 0 } });
      expect(await draft.submit()).toMatchObject({ ok: true });
      expect(requests).toHaveLength(1);
    }
  });

  it('opens a file named .zst under its plain name and inflated size', async () => {
    const { draft } = setup();
    draft.addFiles('subject', [new File([zstdCompressSync('>a\nACGT\n')], 'x.fa.zst')]);
    await draft.idle();
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'ready', name: 'x.fa', size: 8 });
    expect(draft.inputName('subject')).toBe('x.fa.zst');
  });

  it('queues one combined search of all files, made of its parts (the run names it)', async () => {
    const { draft, requests } = setup();
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('subject', [file('a.fa', '>a\nACGT\n'), file('b.fa', '>b\nACGT')]);
    await draft.idle();
    expect(draft.runCount()).toBe(1);
    expect(await draft.submit()).toMatchObject({ ok: true });
    expect(requests).toHaveLength(1);
    const [request] = requests[0]!;
    expect(datasetOf(request!, 'query').name).toBeUndefined();
    expect(datasetOf(request!, 'subject')).toEqual({
      revisionIds: [sourceOf(draft, 'subject', 0).base!.revisionId, sourceOf(draft, 'subject', 1).base!.revisionId],
      from: [
        { name: 'a.fa', records: 1, leftOut: [], leftOutCount: 0 },
        { name: 'b.fa', records: 1, leftOut: [], leftOutCount: 0 },
      ],
    });
    expect(datasetOf(request!, 'query').from).toEqual([{ name: 'pasted text', records: 1, leftOut: [], leftOutCount: 0 }]);
    expect(draft.state.get().message).toBeUndefined();
  });

  // Line WQA's D22 (2026-11-23): the argv named the user's file whose bytes the run did not search.
  it('makes a file with records left out a made input: no name of the user\'s, and says which records it leaves out', async () => {
    const { draft, requests } = setup();
    draft.addFiles('query', [file('q.fa', '>r1\nACGTACGT\n>r2\nACGTACGT\n>r3\nACGTACGT\n')]);
    draft.addFiles('subject', [new File([zstdCompressSync('>s1\nACGT\n>s2\nACGT\n')], 's.fa.zst')]);
    await draft.idle();
    // Nothing left out: the user's file as given, with nothing made of it.
    expect(draft.inputName('query')).toBe('q.fa');
    expect(draft.inputName('subject')).toBe('s.fa.zst');
    draft.setIncluded('query', sourceOf(draft, 'query').key, [1], false);
    draft.setIncluded('subject', sourceOf(draft, 'subject').key, [0], false);
    await draft.idle();
    expect(await draft.submit()).toMatchObject({ ok: true });
    const [request] = requests[0]!;
    // The run names them (Coordinator): the request holds what each is made of, and no name.
    expect(datasetOf(request!, 'query')).toEqual({ revisionIds: expect.any(Array), from: [{ name: 'q.fa', records: 2, leftOut: ['r2'], leftOutCount: 1 }] });
    expect(datasetOf(request!, 'subject')).toEqual({ revisionIds: expect.any(Array), from: [{ name: 's.fa.zst', records: 1, leftOut: ['s1'], leftOutCount: 1 }] });
    // Included again: the user's file as given, under its own name.
    draft.setIncluded('query', sourceOf(draft, 'query').key, [1], true);
    await draft.idle();
    expect(draft.inputName('query')).toBe('q.fa');
    await draft.submit();
    expect(datasetOf(requests[1]![0]!, 'query')).toEqual({ name: 'q.fa', revisionIds: expect.any(Array) });
  });

  it('names the input of a separate search by its own file where it is as given, and leaves it to the run where records are left out', async () => {
    const { draft, requests } = setup();
    draft.addFiles('subject', [file('a.fa', '>a1\nACGT\n>a2\nACGT\n'), file('b.fa', '>b\nACGT\n')]);
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    draft.setIncluded('subject', sourceOf(draft, 'subject', 0).key, [0], false);
    draft.setMode('subject', 'separate');
    await draft.submit();
    const subjects = requests[0]!.map((r) => datasetOf(r, 'subject'));
    expect(subjects.map((subject) => subject.name)).toEqual([undefined, 'b.fa']);
    expect(subjects.map((subject) => subject.from)).toEqual([[{ name: 'a.fa', records: 1, leftOut: ['a1'], leftOutCount: 1 }], undefined]);
  });

  it('queues separate searches as every query input against every subject input', async () => {
    const { draft, requests } = setup();
    draft.addFiles('query', [file('q1.fa', '>q1\nACGT\n'), file('q2.fa', '>q2\nACGT\n')]);
    draft.addFiles('subject', [file('s1.fa', '>s1\nACGT\n'), file('s2.fa', '>s2\nACGT\n'), file('s3.fa', '>s3\nACGT\n')]);
    await draft.idle();
    draft.setMode('subject', 'separate');
    expect(draft.runCount()).toBe(3);
    draft.setMode('query', 'separate');
    expect(draft.runCount()).toBe(6);
    await draft.submit();
    const names = requests[0]!.map((r) => `${datasetOf(r, 'query').name}|${datasetOf(r, 'subject').name}`);
    expect(names).toEqual(['q1.fa|s1.fa', 'q1.fa|s2.fa', 'q1.fa|s3.fa', 'q2.fa|s1.fa', 'q2.fa|s2.fa', 'q2.fa|s3.fa']);
    expect(draft.state.get().message).toBeUndefined();
  });

  it('uses the same revision for the same selection, so that a kept subject is the same input (R1)', async () => {
    const { draft, requests } = setup();
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s1\nACGT\n>s2\nACGT\n>s3\nACGT\n');
    await draft.idle();
    const base = sourceOf(draft, 'subject').base!.revisionId;
    await draft.submit();
    draft.setPaste('query', '>other\nGGGG\n');
    await draft.submit();
    draft.setIncluded('subject', 'paste', [1], false);
    await draft.submit();
    await draft.submit();
    const subjects = requests.map((batch) => datasetOf(batch[0]!, 'subject').revisionIds[0]);
    expect(subjects[0]).toBe(base);
    expect(subjects[1]).toBe(base);
    expect(subjects[2]).not.toBe(base);
    expect(subjects[3]).toBe(subjects[2]);
    const queries = requests.map((batch) => datasetOf(batch[0]!, 'query').revisionIds[0]);
    expect(queries[1]).not.toBe(queries[0]);
  });

  it('writes the region of a role that has one record, and only then', async () => {
    const { draft, requests } = setup();
    draft.setPaste('query', '>q1\nACGTACGTAC\n>q2\nACGT\n');
    draft.setPaste('subject', '>s\nACGTACGTACGTACGTACGT\n');
    await draft.idle();
    expect(draft.regionRecord('query')).toBeUndefined();
    expect(draft.regionRecord('subject')?.id).toBe('s');
    // A role of two records has no region.
    draft.setRegion('query', { start: '2', stop: '5' });
    expect(draft.region('query')).toBeUndefined();
    draft.setRegion('subject', { start: ' 3', stop: '012 ' });
    expect(draft.parameters()).toEqual([['-subject_loc', '3-12']]);
    draft.setIncluded('query', 'paste', [1], false);
    await draft.idle();
    draft.setRegion('query', { start: '2', stop: '5' });
    expect(draft.parameters()).toEqual([
      ['-query_loc', '2-5'],
      ['-subject_loc', '3-12'],
    ]);
    draft.setRegion('subject', { start: '3', stop: '21' });
    const result = await draft.submit();
    expect(result).toEqual({
      ok: false,
      message: 'Subject region: The stop must be between 1 and 20, the length of the record.',
    });
    draft.setRegion('subject', undefined);
    await draft.submit();
    expect(requests[0]![0]!.parameters).toEqual([['-query_loc', '2-5']]);
  });

  it('writes only the values the user set and that differ from the engine default', async () => {
    const { draft, requests } = setup();
    draft.setProgram('tblastx');
    await draft.idle();
    draft.setField('-evalue', '10'); // the engine's default
    draft.setField('-word_size', '');
    draft.setField('-seg', 'no');
    draft.setField('-max_target_seqs', ' 50 ');
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.submit();
    expect(requests[0]![0]!.parameters).toEqual([
      ['-max_target_seqs', '50'],
      ['-seg', 'no'],
    ]);
    // Each program keeps its own values.
    draft.setProgram('blastn');
    draft.setField('-task', 'dc-megablast');
    draft.setField('-template_type', 'optimal');
    draft.setField('-template_length', '21');
    draft.setField('-lcase_masking', true);
    // The argv follows the sections of the page: Filters and Masking, then Discontiguous Word Options.
    expect(draft.parameters()).toEqual([
      ['-task', 'dc-megablast'],
      ['-lcase_masking', true],
      ['-template_length', '21'],
      ['-template_type', 'optimal'],
    ]);
    draft.setField('-task', 'blastn');
    expect(draft.parameters()).toEqual([
      ['-task', 'blastn'],
      ['-lcase_masking', true],
    ]);
    draft.setProgram('tblastx');
    expect(draft.parameters()).toEqual([
      ['-max_target_seqs', '50'],
      ['-seg', 'no'],
    ]);
  });

  it('restores the defaults of some fields: their values are cleared, the others kept, and the argv validated again', async () => {
    const { draft, validated } = setup();
    draft.setField('-task', 'dc-megablast');
    draft.setField('-evalue', '1e-5');
    draft.setField('-lcase_masking', true);
    draft.setField('-template_length', '18');
    draft.setProgram('tblastx');
    draft.setField('-evalue', '5');
    draft.setProgram('blastn');
    await draft.idle();
    draft.resetFields(['-evalue', '-lcase_masking', '-template_length', '-word_size']);
    expect(draft.state.get().values.blastn).toEqual({ '-task': 'dc-megablast' });
    expect(Object.isFrozen(draft.state.get().values.blastn)).toBe(true);
    // Another program's values stay.
    expect(draft.state.get().values.tblastx).toEqual({ '-evalue': '5' });
    await draft.idle();
    expect(validated.at(-1)).toEqual(['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-task', 'dc-megablast']);
  });

  it('writes the words of Additional options after the form\'s, for each program, and refuses an unclosed quote', async () => {
    const { draft, requests, validated } = setup();
    draft.setField('-evalue', '1e-5');
    draft.setExtra(" -ungapped  -strand 'plus' ");
    await draft.idle();
    expect(validated.at(-1)).toEqual([
      'blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-evalue', '1e-5', '-ungapped', '-strand', 'plus',
    ]);
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    expect((await draft.submit()).ok).toBe(true);
    expect(requests[0]![0]!.parameters).toEqual([['-evalue', '1e-5']]);
    expect(requests[0]![0]!.extra).toEqual(['-ungapped', '-strand', 'plus']);
    // Each program keeps its own words; a program without them adds none.
    draft.setProgram('blastp');
    await draft.idle();
    expect(draft.state.get().extra).toMatchObject({ blastn: " -ungapped  -strand 'plus' ", blastp: '' });
    expect(validated.at(-1)).toEqual(['blastp', '-query', 'query.fa', '-subject', 'subject.fa']);
    expect((await draft.submit()).ok).toBe(true);
    expect(requests[1]![0]!).not.toHaveProperty('extra');
    // An unclosed quote: the argv is not made, and nothing is queued.
    draft.setExtra("-seg '12 2.2");
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: "Additional options: a quote (') is not closed" });
    expect(await draft.submit()).toEqual({ ok: false, message: "Additional options: a quote (') is not closed" });
    expect(requests).toHaveLength(2);
  });

  it('runs the words of Additional options in the coordinator; it refuses the options that LOSAT manages', async () => {
    const { draft, coordinator } = setup({ useCoordinator: true });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setExtra('-num_threads 4');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: '-num_threads is set in the form: Threads' });
    expect(await draft.submit()).toEqual({ ok: false, message: '-num_threads is set in the form: Threads' });
    draft.setExtra('-qcov_hsp_perc 50 -ungapped');
    expect((await draft.submit()).ok).toBe(true);
    expect(coordinator.state.get().runs[0]!.snapshot.argv.slice(5)).toEqual(['-qcov_hsp_perc', '50', '-ungapped']);
  });

  it('refuses in Additional options the options that the form sets, and the subranges, with the control that sets them', async () => {
    const { draft } = setup();
    await draft.idle();
    const refusal = async (text: string) => {
      draft.setExtra(text);
      await draft.idle();
      const validation = draft.state.get().validation;
      return validation.state === 'invalid' ? validation.message : validation.state;
    };
    // A -task here would change the defaults that the form leaves out of the argv.
    expect(await refusal('-ungapped -task=blastn')).toBe('-task is set in the form: Optimize for');
    expect(await refusal('-evalue 1')).toBe('-evalue is set in the form: Expect threshold');
    expect(await refusal('-penalty -3')).toBe('-penalty is set in the form: Match/Mismatch Scores');
    expect(await refusal('-gapopen 5')).toBe('-gapopen is set in the form: Gap Costs');
    expect(await refusal("-dust '20 64 1'")).toBe('-dust is set in the form: Low complexity regions');
    expect(await refusal('-culling_limit 2')).toBe('-culling_limit is set in the form: Max matches in a query range');
    expect(await refusal('-query_loc 1-10')).toBe('-query_loc is set in the form: Query subrange');
    expect(await refusal('-subject_loc=1-10')).toBe('-subject_loc is set in the form: Subject subrange');
    // Another program's form: BLASTP has no -dust field, TBLASTX's genetic codes are fields.
    draft.setProgram('tblastx');
    expect(await refusal('-db_gencode 4')).toBe('-db_gencode is set in the form: Genetic code');
    expect(await refusal('-db_gencode=4')).toBe('-db_gencode is set in the form: Genetic code');
    draft.setProgram('blastp');
    expect(await refusal('-qcov_hsp_perc 50 -use_sw_tback')).toBe('ok');
    draft.setProgram('tblastn');
    expect(await refusal('-qcov_hsp_perc 50 -use_sw_tback')).toBe('ok');
    expect(await refusal('-db_gencode=4')).toBe('-db_gencode is set in the form: Genetic code');
    draft.setProgram('blastx');
    expect(await refusal('-qcov_hsp_perc 50 -use_sw_tback')).toBe('ok');
  });

  // WA-FM-04 & WQA D12b: -db is set in Subject, -filtering_db in Repeats database, and -mt_mode is managed by LOSAT.
  it("refuses in Additional options the options that LOSAT or the form manages, in the browser's words", async () => {
    const { draft } = setup({ useCoordinator: true });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    const refusal = async (text: string) => {
      draft.setExtra(text);
      await draft.idle();
      const validation = draft.state.get().validation;
      return validation.state === 'invalid' ? validation.message : validation.state;
    };
    expect(await refusal('-db nt')).toBe('-db is set in the form: Subject');
    expect(await refusal('-filtering_db repeats')).toBe('-filtering_db is set in the form: Repeats database');
    expect(await refusal('-mt_mode 1')).toBe('-mt_mode is managed by LOSAT');
    expect(await draft.submit()).toEqual({ ok: false, message: '-mt_mode is managed by LOSAT' });
  });

  it('gives every run of the draft its Job Title, outside the argv', async () => {
    const { draft, requests, coordinator } = setup({ useCoordinator: true });
    draft.addFiles('subject', [file('s1.fa', '>s1\nACGT\n'), file('s2.fa', '>s2\nACGT\n')]);
    draft.setPaste('query', '>q\nACGT\n');
    await draft.idle();
    draft.setMode('subject', 'separate');
    expect(draft.state.get().title).toBe('');
    draft.setTitle(' Two plasmids ');
    expect(draft.state.get().title).toBe(' Two plasmids ');
    await draft.submit();
    expect(requests[0]!.map((r) => r.title)).toEqual([' Two plasmids ', ' Two plasmids ']);
    expect(coordinator.state.get().runs.map((run) => (run.snapshot.kind === 'tool' ? undefined : run.snapshot.title))).toEqual(['Two plasmids', 'Two plasmids']);
    expect(coordinator.state.get().runs[0]!.snapshot.argv).not.toContain('Two plasmids');
    // An empty title is no title.
    draft.setTitle('   ');
    await draft.submit();
    expect(requests[1]!.every((r) => !('title' in r))).toBe(true);
  });

  it('asks the engine to prepare once the argv is valid and both roles have inputs, with the size and argv of the run', async () => {
    const { draft, prepared, validated } = setup();
    draft.setPaste('query', '>q1\nACGT\n');
    await draft.idle();
    expect(prepared).toEqual([]);
    draft.setPaste('subject', '>s1\nACGTACGT\n');
    await draft.idle();
    const argv = validated.at(-1);
    expect(argv?.slice(0, 5)).toEqual(['blastn', '-query', 'query.fa', '-subject', 'subject.fa']);
    expect(prepared.at(-1)).toEqual({ requestedThreads: 'auto', inputBytes: 9 + 13, argv });
    draft.setThreads(8);
    draft.setThreads(4);
    await draft.idle();
    // Stepping through the choices hints only the last one.
    expect(prepared.filter((hint) => hint.requestedThreads !== 'auto')).toEqual([{ requestedThreads: 4, inputBytes: 22, argv }]);
  });

  it('does not ask the engine to prepare for an argv that it refuses', async () => {
    const { draft, prepared } = setup({ validate: () => ({ ok: false, message: 'no' }) });
    draft.setPaste('query', '>q1\nACGT\n');
    draft.setPaste('subject', '>s1\nACGT\n');
    await draft.idle();
    draft.setThreads(2);
    await draft.idle();
    expect(prepared).toEqual([]);
  });

  it("validates the draft's argv with the engine and shows its message", async () => {
    const { draft, validated } = setup({
      validate: (argv) => (argv.includes('-word_size') ? { ok: false, message: 'LOSAT query/options error: bad' } : { ok: true, dataLoaders: true, parseDeflines: false }),
    });
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    draft.setField('-word_size', '3');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: 'LOSAT query/options error: bad' });
    expect(validated.at(-1)).toEqual(['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-word_size', '3']);
  });

  // NCBI's application start (line RG E1w-3b): the engine's start of the argv names the file of
  // -conffile; the form asks for it, and the validation and the run read the chosen file's bytes under
  // the argv's name. Without a file, the engine's message stands.
  it("asks for the file of the argv's -conffile, validates with its bytes under the argv's name, and runs with it", async () => {
    const missing = 'Critical: (106.23) Registry file "settings.ini" not found, aborting.';
    const { draft, registries, requests } = setup({
      start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'settings.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
      validate: (argv, registry) => (argv.includes('-conffile') && registry === undefined ? { ok: false, message: missing } : { ok: true, dataLoaders: true, parseDeflines: false }),
    });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    expect(draft.state.get().start).toEqual({ conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false });
    draft.setExtra('-conffile settings.ini');
    await draft.idle();
    expect(draft.state.get().start?.conffile).toBe('settings.ini');
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: missing });
    expect(registries.at(-1)).toBeUndefined();
    // A file of any name is read as the argv's. The page keeps the File, not its bytes: the validation
    // gets the File (the Data worker reads it on an instance of its own), and so does the run's request.
    const chosen = file('my.ini', '[BLAST]\n');
    let reads = 0;
    const read = chosen.arrayBuffer.bind(chosen);
    chosen.arrayBuffer = () => (reads++, read());
    draft.setConffile(chosen);
    await draft.idle();
    expect(draft.state.get().conffiles.blastn).toBe(chosen);
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(registries.at(-1)).toEqual({ name: 'settings.ini', file: chosen });
    expect(registries.at(-1)!.file).toBe(chosen);
    draft.setField('-word_size', '16');
    await draft.idle();
    expect(registries.at(-1)!.file).toBe(chosen);
    expect((await draft.submit()).ok).toBe(true);
    expect(requests.at(-1)![0]!.conffile).toBe(chosen);
    expect(reads).toBe(0);
    // Another program has its own Additional options and file.
    draft.setProgram('blastp');
    await draft.idle();
    expect(draft.state.get().start?.conffile).toBeNull();
    expect(registries.at(-1)).toBeUndefined();
    draft.setProgram('blastn');
    await draft.idle();
    expect(registries.at(-1)).toEqual({ name: 'settings.ini', file: chosen });
    // Without -conffile the chosen file is not read, nor sent with the run.
    draft.setExtra('');
    await draft.idle();
    expect(registries.at(-1)).toBeUndefined();
    expect((await draft.submit()).ok).toBe(true);
    expect('conffile' in requests.at(-1)![0]!).toBe(false);
    // Let go, the file is not read again.
    draft.setExtra('-conffile settings.ini');
    draft.setConffile(undefined);
    await draft.idle();
    expect(draft.state.get().conffiles.blastn).toBeUndefined();
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: missing });
  });

  it('validates with the file chosen for -import_search_strategy under its name, runs with it, and says which file the browser no longer reads', async () => {
    const given: Array<readonly [RegistryFile | undefined, StrategyFile | undefined]> = [];
    let refuse = false;
    const { draft, requests } = setup({
      start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'c.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: true, prints: null, database: false } }),
      validate: (_argv, registry, strategy) => {
        given.push([registry, strategy]);
        if (refuse) throw Object.assign(new Error('The file could not be read.'), { name: 'FileReadError' });
        return { ok: true, dataLoaders: true, parseDeflines: false };
      },
    });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setExtra('-import_search_strategy s.asn');
    await draft.idle();
    expect(given.at(-1)).toEqual([undefined, undefined]);
    const chosen = file('saved.asn', 'Blast4-request');
    draft.setStrategy(chosen);
    await draft.idle();
    expect(given.at(-1)).toEqual([undefined, { name: 's.asn', file: chosen }]);
    expect((await draft.submit()).ok).toBe(true);
    // The run reads the page's copy, whatever happens to the file on the disk.
    const copy = requests.at(-1)![0]!.strategy!;
    expect([copy === chosen, copy.name, await copy.text()]).toEqual([false, 'saved.asn', 'Blast4-request']);
    // `-` is the command line's standard input: it names no file.
    draft.setExtra('-import_search_strategy -');
    await draft.idle();
    expect(given.at(-1)).toEqual([undefined, undefined]);
    // The chosen file changed on the disk: of the two files, the message names the one that cannot be read.
    refuse = true;
    const registry = file('my.ini', '[BLAST]\n');
    draft.setConffile(registry);
    draft.setExtra('-conffile c.ini -import_search_strategy s.asn');
    await draft.idle();
    const words = (name: string) => `The file chosen for ${name} could not be read: The file could not be read. Choose it again.`;
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: words('-import_search_strategy s.asn (saved.asn)') });
    registry.slice = () => ({ arrayBuffer: () => Promise.reject(new Error('gone')) }) as unknown as Blob;
    draft.setConffile(undefined);
    draft.setConffile(registry);
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: words('-conffile c.ini (my.ini)') });
  });

  // The row of -conffile follows the argv: it goes when the argv cannot be made or the program changes
  // (until the engine's start of the new argv), and `-conffile=` names no file that the engine can hold.
  it("forgets the engine's start of an argv that is gone, and gives no file for an empty -conffile name", async () => {
    const { draft, registries } = setup({
      start: (argv) => {
        const at = argv.findIndex((word) => word === '-conffile' || word.startsWith('-conffile='));
        const name = at < 0 ? null : argv[at] === '-conffile' ? argv[at + 1]! : argv[at]!.slice('-conffile='.length);
        return { ok: true, start: { conffile: name, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } };
      },
    });
    draft.setConffile(file('my.ini', '[BLAST]\n'));
    draft.setExtra('-conffile settings.ini');
    await draft.idle();
    expect(draft.state.get().start?.conffile).toBe('settings.ini');
    draft.setExtra("-conffile settings.ini -evalue '1");
    await draft.idle();
    expect(draft.state.get().validation.state).toBe('invalid');
    expect(draft.state.get().start).toBeUndefined();
    draft.setExtra('-conffile settings.ini');
    await draft.idle();
    expect(draft.state.get().start?.conffile).toBe('settings.ini');
    expect(registryName(draft.state.get().start)).toBe('settings.ini');
    draft.setProgram('blastp');
    expect(draft.state.get().start).toBeUndefined();
    expect(registryName(draft.state.get().start)).toBeUndefined();
    await draft.idle();
    expect(draft.state.get().start?.conffile).toBeNull();
    expect(registryName(draft.state.get().start)).toBeUndefined();
    draft.setProgram('blastn');
    // `-conffile=`: the form asks for no file (registryName, the row of ParameterForm), and the search reads none.
    draft.setExtra('-conffile=');
    await draft.idle();
    expect(draft.state.get().start?.conffile).toBe('');
    expect(registryName(draft.state.get().start)).toBeUndefined();
    expect(registries.at(-1)).toBeUndefined();
  });

  // One validation at a time, the latest winning (review 3 L1): a validation that reads the file of
  // -conffile on an instance of its own never runs beside another, and none starts for an argv that is
  // out of date.
  it('validates one argv at a time, and only the newest of the changes that came while one ran', async () => {
    const gates: Array<() => void> = [];
    let running = 0;
    let most = 0;
    const { draft, validated } = setup({
      validate: async () => {
        running++;
        most = Math.max(most, running);
        await new Promise<void>((resolve) => gates.push(resolve));
        running--;
        return { ok: true, dataLoaders: true, parseDeflines: false };
      },
    });
    draft.setConffile(file('my.ini', '[BLAST]\n'));
    const pause = () => new Promise((resolve) => setTimeout(resolve, 10));
    await expect.poll(() => validated.length).toBe(1);
    // Three changes while the validation runs: none starts beside it.
    for (const percent of ['10', '20', '30']) {
      draft.setExtra(`-qcov_hsp_perc ${percent}`);
      await pause();
    }
    expect(validated).toHaveLength(1);
    gates.shift()!();
    await expect.poll(() => validated.length).toBe(2);
    await pause();
    expect(validated).toHaveLength(2);
    expect(validated[1]).toEqual(['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-qcov_hsp_perc', '30']);
    gates.shift()!();
    await draft.idle();
    expect(validated).toHaveLength(2);
    expect(most).toBe(1);
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
  });

  // Review 3 L2: a chosen file that changed or went after it was chosen cannot be read; the message names
  // -conffile, the argv's name and the file, and says what to do.
  it('says that the file chosen for -conffile could not be read, and asks to choose it again', async () => {
    const { draft } = setup({
      start: (argv) => ({ ok: true, start: { conffile: argv.includes('-conffile') ? 'settings.ini' : null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
      validate: (_argv, registry) => {
        if (registry === undefined) return { ok: true, dataLoaders: true, parseDeflines: false };
        // As the Data worker's error arrives: its name and message (rpc.ts).
        const error = new Error('The requested file could not be read, typically due to permission problems that have occurred after a reference to a file was acquired.');
        error.name = 'FileReadError';
        throw error;
      },
    });
    draft.setExtra('-conffile settings.ini');
    draft.setConffile(file('my.ini', '[BLAST]\n'));
    await draft.idle();
    expect(draft.state.get().validation).toEqual({
      state: 'invalid',
      message:
        'The file chosen for -conffile settings.ini (my.ini) could not be read: The requested file could not be read, typically due to permission problems that have occurred after a reference to a file was acquired. Choose it again.',
    });
  });

  // Line WQA's D14, 2026-11-20: an argv with a help or version word prints the command line's text, which reads no input:
  // Run LOSAT goes without inputs and queues one run whose inputs are empty, as the command line needs none.
  it("runs an argv that prints the command line's help or version without inputs", async () => {
    const { draft, requests, coordinator } = setup({
      useCoordinator: true,
      start: (argv) => ({
        ok: true,
        start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: argv.includes('-h') ? 'help' : argv.includes('-version') ? 'version' : null, database: false },
      }),
    });
    await draft.idle();
    expect(draft.readiness()).toBeDefined();
    draft.setExtra('-h');
    await draft.idle();
    expect(draft.state.get().validation.state).toBe('ok');
    expect(draft.readiness()).toBeUndefined();
    const result = await draft.submit();
    expect(result).toMatchObject({ ok: true });
    expect(requests).toEqual([[expect.objectContaining({ query: { text: '' }, subject: { text: '' }, extra: ['-h'] })]]);
    const runId = (result as { runIds: readonly string[] }).runIds[0]!;
    expect(coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!.snapshot.prints).toBe('help');
    // A search needs its inputs again.
    draft.setExtra('-evalue 1');
    await draft.idle();
    expect(draft.readiness()).toBeDefined();
    expect(await draft.submit()).toMatchObject({ ok: false });
  });

  it('shows the message of an argv that the engine cannot start, and validates nothing of it', async () => {
    const { draft, validated } = setup({
      start: (argv) => (argv.includes('-unstartable') ? { ok: false, message: 'the engine cannot start this argv' } : { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }),
    });
    await draft.idle();
    const before = validated.length;
    draft.setExtra('-unstartable');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: 'the engine cannot start this argv' });
    expect(draft.state.get().start).toBeUndefined();
    expect(validated).toHaveLength(before);
  });

  it('queues runs in the coordinator, a group with shared subject bytes', async () => {
    const { draft, coordinator } = setup({ useCoordinator: true });
    draft.addFiles('query', [file('q1.fa', '>q1\nACGT\n'), file('q2.fa', '>q2\nACGT\n')]);
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    draft.setMode('query', 'separate');
    const result = await draft.submit();
    expect(result.ok).toBe(true);
    const runs = coordinator.state.get().runs.filter((run): run is RunView => !isToolRun(run));
    expect(runs.map((run) => run.snapshot.group?.position)).toEqual([1, 2]);
    expect(runs[0]!.snapshot.group?.groupId).toBe(runs[1]!.snapshot.group?.groupId);
    expect(runs[0]!.snapshot.subject.bytes).toBe(runs[1]!.snapshot.subject.bytes);
    expect(runs.map((run) => run.snapshot.query.name)).toEqual(['q1.fa', 'q2.fa']);
  });

  it('reports a failure to queue instead of dropping it', async () => {
    const { draft } = setup({ useCoordinator: true, validate: () => { throw new Error('the Data worker stopped'); } });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    const result = await draft.submit();
    expect(result).toEqual({ ok: false, message: 'The options could not be checked: the Data worker stopped' });
    expect(draft.state.get()).toMatchObject({ submitting: false, message: { kind: 'error' } });
  });

  it('refuses to combine a source that starts without a defline after another source', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', 'ACGTACGT\n');
    draft.addFiles('subject', [new File(['>s\nACGT\n'], 's.fa')]);
    await draft.idle();
    // The pasted subject comes first: its sequence without a defline is the input's first record.
    expect(draft.readiness()).toBeUndefined();
    draft.setPaste('subject', '');
    draft.addFiles('subject', [new File(['GGCC\n'], 'bare.fa')]);
    await draft.idle();
    expect(draft.readiness()).toBe(
      'Subject (file bare.fa) starts with a sequence without a defline (">"), which cannot follow another input.',
    );
    draft.setMode('subject', 'separate');
    expect(draft.readiness()).toBeUndefined();
  });

  // A source whose reader's error comes before its first record, on a first line read without a
  // defline (a byte order mark, a line of other text), cannot follow another input: the record
  // before it would read that line (review M2, 2026-11-20). One whose first record has a defline can.
  it("refuses to combine a source whose reader's error is on a first line without a defline after another source", async () => {
    const { draft } = setup();
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('query', [new File(['\uFEFF>q2\nACGT\n'], 'mark.fa')]);
    await draft.idle();
    expect(sourceOf(draft, 'query', 1).base?.readerError).toMatchObject({ offset: 0, defline: false });
    expect(draft.readiness()).toBe(
      'Query (file mark.fa) starts with a line that is not a defline (">"), which cannot follow another input. Correct that line or remove this input.',
    );
    draft.setMode('query', 'separate');
    expect(draft.readiness()).toBeUndefined();
    draft.setMode('query', 'combined');
    draft.removeSource('query', sourceOf(draft, 'query', 1).key);
    draft.addFiles('query', [new File(['=== list ===\n>q2\nACGT\n'], 'text.fa')]);
    await draft.idle();
    expect(draft.readiness()).toMatch(/^Query \(file text\.fa\) starts with a line that is not a defline/);
    draft.removeSource('query', sourceOf(draft, 'query', 1).key);
    draft.addFiles('query', [new File(['>q2\n$$$$\n'], 'data.fa')]);
    await draft.idle();
    expect(sourceOf(draft, 'query', 1).base?.readerError).toMatchObject({ offset: 0, defline: true });
    expect(draft.readiness()).toBeUndefined();
  });

  // In a Combined query input the run's error names the run's line, after the inputs before the
  // source, and the run reads no input after it (review L2, 2026-11-20).
  it("checks a Combined query's reader's error after the inputs before it, and the inputs after it are not read", async () => {
    const { draft } = setup();
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('query', [new File(['>a\nACGT\n>b\n$$$$\n'], 'bad.fa'), new File(['>c\nACGT\n'], 'after.fa')]);
    await draft.idle();
    const bad = () => draft.state.get().query.sources.find((source) => source.name === 'bad.fa')!;
    expect(bad().check).toMatchObject({ state: 'ok', records: 1, readerError: expect.stringContaining('Near line 6,') });
    const sources = draft.state.get().query.sources;
    expect(queryEndBefore(sources, sources[2]!)?.key).toBe(bad().key);
    expect(queryEndBefore(sources, sources[1]!)).toBeUndefined();
    draft.setMode('query', 'separate');
    await draft.idle();
    expect(bad().check).toMatchObject({ readerError: expect.stringContaining('Near line 4,') });
    draft.setMode('query', 'combined');
    await draft.idle();
    expect(bad().check).toMatchObject({ readerError: expect.stringContaining('Near line 6,') });
    // The run reads what is included: the line follows the records left out.
    draft.setIncluded('query', 'paste', [0], false);
    await draft.idle();
    expect(bad().check).toMatchObject({ readerError: expect.stringContaining('Near line 4,') });
    draft.removeSource('query', 'paste');
    await draft.idle();
    expect(bad().check).toMatchObject({ readerError: expect.stringContaining('Near line 4,') });
  });

  // Line WQA's D22, review round 2 (M1): the words say what the bytes hold, which ends with the reader's error (D10).
  it('names in what a Combined input is made of only the sources that the run reads', async () => {
    const { draft, requests } = setup();
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('query', [new File(['>a\nACGT\n>b\n$$$$\n'], 'bad.fa'), new File(['>c\nACGT\n'], 'after.fa')]);
    await draft.idle();
    expect(await draft.submit()).toMatchObject({ ok: true });
    expect(datasetOf(requests[0]![0]!, 'query')).toMatchObject({
      from: [
        { name: 'pasted text', records: 1, leftOut: [], leftOutCount: 0 },
        { name: 'bad.fa', records: 1, leftOut: [], leftOutCount: 0 },
      ],
    });
    // A source before the error with all its records left out is a part still: the user left them out.
    draft.setIncluded('query', 'paste', [0], false);
    await draft.idle();
    await draft.submit();
    expect(datasetOf(requests[1]![0]!, 'query').from).toEqual([
      { name: 'pasted text', records: 0, leftOut: ['q'], leftOutCount: 1 },
      { name: 'bad.fa', records: 1, leftOut: [], leftOutCount: 0 },
    ]);
  });

  // Review round 3, L2: the name follows the sources that the run reads, as the words do.
  it('treats a Combined input as the sources that the run reads: a first file that ends with the reader\'s error is that file as given', async () => {
    const { draft, requests } = setup();
    draft.setPaste('subject', '>s\nACGT\n');
    draft.addFiles('query', [new File(['>a\nACGT\n>b\n$$$$\n'], 'bad.fa'), new File(['>c\nACGT\n'], 'after.fa')]);
    await draft.idle();
    expect(draft.inputName('query')).toBe('bad.fa');
    expect(await draft.submit()).toMatchObject({ ok: true });
    const query = datasetOf(requests[0]![0]!, 'query');
    expect(query.name).toBe('bad.fa');
    expect(query.from).toBeUndefined();
    // With a record of it left out, it is the file of the records that the run reads.
    draft.setIncluded('query', sourceOf(draft, 'query', 0).key, [0], false);
    await draft.idle();
    expect(draft.inputName('query')).toBe('query.fa');
    await draft.submit();
    expect(datasetOf(requests[1]![0]!, 'query')).toMatchObject({ from: [{ name: 'bad.fa', leftOut: ['a'], leftOutCount: 1 }] });
    expect(datasetOf(requests[1]![0]!, 'query').name).toBeUndefined();
  });

  it('keeps the first IDs of the records left out, and their number', async () => {
    const { draft, requests } = setup();
    const records = Array.from({ length: 8 }, (_, i) => `>r${i + 1}\nACGT\n`).join('');
    draft.addFiles('query', [file('q.fa', records)]);
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    draft.setIncluded('query', sourceOf(draft, 'query').key, [1, 2, 3, 4, 5, 6], false);
    await draft.idle();
    await draft.submit();
    expect(datasetOf(requests[0]![0]!, 'query').from).toEqual([{ name: 'q.fa', records: 2, leftOut: ['r2', 'r3', 'r4'], leftOutCount: 6 }]);
  });

  // The run passes the inputs of a Combined query as they are, one of comment and blank lines only
  // too: the line of the run's error counts its lines (review L-a, 2026-11-20).
  it("checks a Combined query's reader's error after every input before it, one without records too", async () => {
    const { draft } = setup();
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('query', [new File(['; notes\n\n# more\n'], 'notes.fa'), new File(['>a\nACGT\n>b\n$$$$\n'], 'bad.fa')]);
    await draft.idle();
    const named = (name: string) => draft.state.get().query.sources.find((source) => source.name === name)!;
    expect(named('bad.fa').check).toMatchObject({ state: 'ok', records: 1, readerError: expect.stringContaining('Near line 9,') });
    draft.removeSource('query', named('notes.fa').key);
    await draft.idle();
    expect(named('bad.fa').check).toMatchObject({ readerError: expect.stringContaining('Near line 6,') });
  });

  // A source that cannot follow another input (a first line without a defline after another source)
  // starts no run, so it ends none: the sources after it are not "not searched" (review L-c, 2026-11-20).
  it('takes a source that cannot follow another input for no end of a run', async () => {
    const { draft } = setup();
    draft.setPaste('subject', '>s\nACGT\n');
    draft.setPaste('query', '>q\nACGT\n');
    draft.addFiles('query', [new File(['\uFEFF>q2\nACGT\n'], 'mark.fa'), new File(['>c\nACGT\n'], 'after.fa')]);
    await draft.idle();
    const named = (name: string) => draft.state.get().query.sources.find((source) => source.name === name)!;
    const sources = () => draft.state.get().query.sources;
    expect(cannotFollow(sources(), named('mark.fa'))).toBe(true);
    expect(cannotFollow(sources(), named('after.fa'))).toBe(false);
    expect(queryEndBefore(sources(), named('after.fa'))).toBeUndefined();
    expect(draft.readiness()).toMatch(/^Query \(file mark\.fa\) starts with a line that is not a defline/);
    // A sequence without a defline whose reader fails later is the same.
    draft.removeSource('query', named('mark.fa').key);
    draft.removeSource('query', named('after.fa').key);
    draft.addFiles('query', [new File(['GGCC\n>b\n$$$$\n'], 'bare.fa'), new File(['>c\nACGT\n'], 'after.fa')]);
    await draft.idle();
    expect(named('bare.fa').base?.readerError).toBeDefined();
    expect(cannotFollow(sources(), named('bare.fa'))).toBe(true);
    expect(queryEndBefore(sources(), named('after.fa'))).toBeUndefined();
    expect(draft.readiness()).toMatch(/^Query \(file bare\.fa\) starts with a sequence without a defline/);
    // First in the input, it can start so, and its error ends the run.
    draft.removeSource('query', 'paste');
    await draft.idle();
    expect(cannotFollow(sources(), named('bare.fa'))).toBe(false);
    expect(queryEndBefore(sources(), named('after.fa'))?.key).toBe(named('bare.fa').key);
  });

  it("maps a subject record that the engine refuses, and reports it in short above the button", async () => {
    const { draft } = setup();
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s1\nACGT\n>s2\nACGT!ACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'subject').check).toMatchObject({ state: 'refused', record: 1 });
    expect(draft.readiness()).toBe(
      'Subject (pasted): the engine refuses a record. Exclude it or correct the input to search.',
    );
    draft.setIncluded('subject', 'paste', [1], false);
    await draft.idle();
    expect(draft.readiness()).toBeUndefined();
  });

  it('does not let a check that could not run keep the search from the queue', async () => {
    const { draft, requests } = setup({
      checkInput: async () => {
        throw new Error('the engine could not allocate 9 bytes for an input');
      },
    });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    expect(sourceOf(draft, 'query').check).toEqual({
      state: 'error',
      message: 'the engine could not allocate 9 bytes for an input',
    });
    expect(draft.readiness()).toBeUndefined();
    expect((await draft.submit()).ok).toBe(true);
    expect(requests).toHaveLength(1);
  });

  // WPUB-BIGFA (2026-12-21): very many short records fit neither the engine's memory nor, as one answer, a string of Chromium.
  it('says that an input needs more memory than there is when it is checked, what to do, and does not search it', async () => {
    const SAID = 'This input needs more memory than the browser can give.';
    let asked = 0;
    let smaller: string | undefined;
    const { draft, data, requests } = setup({
      checkInput: async (_reader, [revisionId]) => {
        asked++;
        if (revisionId === smaller) return { ok: true, records: 1 };
        throw new InputMemoryError();
      },
    });
    draft.setPaste('query', '>a\nACGT\n>b\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    const query = `${SAID} Split it into smaller files.`;
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'ready', check: { state: 'error', message: SAID, tooLarge: true } });
    expect(sourceOf(draft, 'subject').check).toEqual({ state: 'error', message: SAID, tooLarge: true });
    expect(tooLargeText(draft.state.get(), 'subject', sourceOf(draft, 'subject'))).toBe(`${SAID} Make a BLAST database of it to search it.`);
    expect(draft.readiness()).toBe('Query (pasted) is too large to search as FASTA.');
    expect(await draft.submit()).toEqual({ ok: false, message: `Query (pasted): ${query}` });
    expect(requests).toEqual([]);
    // The browser may have the memory another time: another program and back checks it again.
    expect(asked).toBe(2);
    draft.setProgram('tblastx');
    await draft.idle();
    draft.setProgram('blastn');
    await draft.idle();
    expect(asked).toBe(6);
    // Records can be left out.
    const reviseDataset = data.reviseDataset.bind(data);
    data.reviseDataset = async (...args) => {
      const revision = await reviseDataset(...args);
      smaller = revision.revisionId;
      return revision;
    };
    draft.setIncluded('query', 'paste', [1], false);
    await draft.idle();
    expect(sourceOf(draft, 'query').check).toMatchObject({ state: 'ok' });
    expect(draft.readiness()).toBe('Subject (pasted) is too large to search as FASTA.');
  });

  it('says that an input needs more memory than there is when it is read, and what to do', async () => {
    const { draft, data } = setup();
    let reads = 0;
    data.indexSource = async () => {
      reads++;
      throw new InputMemoryError();
    };
    draft.addFiles('subject', [file('s.fa', '>a\nACGT\n')]);
    draft.addFiles('query', [file('q.fastq', '@r1\nACGT\n+\nIIII\n')]);
    await draft.idle();
    expect(sourceOf(draft, 'subject')).toMatchObject({
      status: 'failed',
      tooLarge: true,
      error: 'This input needs more memory than the browser can give.',
    });
    expect(tooLargeText(draft.state.get(), 'subject', sourceOf(draft, 'subject'))).toMatch(/give\. Make a BLAST database of it to search it\.$/);
    // One that is no FASTA is told what it is, not what to do with a FASTA file.
    expect(sourceOf(draft, 'query')).toMatchObject({
      status: 'failed',
      tooLarge: true,
      lead: { format: 'FASTQ' },
      error: 'This input needs more memory than the browser can give.',
    });
    // Another reader may need less: it reads them again.
    draft.setProgram('blastp');
    await draft.idle();
    expect(reads).toBe(4);
  });

  it('has the records of one reader back after another reader had no memory for them', async () => {
    const { draft, data } = setup();
    draft.addFiles('subject', [file('s.fa', '>a\nACGT\n')]);
    await draft.idle();
    const { base } = sourceOf(draft, 'subject');
    expect(base).toBeDefined();
    data.indexSource = async () => {
      throw new InputMemoryError();
    };
    draft.setProgram('blastp');
    await draft.idle();
    expect(sourceOf(draft, 'subject')).toMatchObject({ status: 'failed', tooLarge: true });
    draft.setProgram('blastn');
    await draft.idle();
    const back = sourceOf(draft, 'subject');
    expect(back).toMatchObject({ status: 'ready', base, check: { state: 'ok' } });
    expect(back.tooLarge).toBeUndefined();
    expect(back.error).toBeUndefined();
  });

  it('checks a selection once: going back to an earlier selection or program uses its verdict', async () => {
    const { draft, checks } = setup();
    draft.setPaste('query', '>a\nACGT\n>b\nACGT\n');
    await draft.idle();
    draft.setIncluded('query', 'paste', [1], false);
    await draft.idle();
    draft.setIncluded('query', 'paste', [1], true);
    await draft.idle();
    draft.setProgram('tblastx');
    await draft.idle();
    draft.setProgram('blastn');
    await draft.idle();
    expect(checks.map((check) => check.split('|').slice(0, 2).join('|'))).toEqual([
      'blastn|query',
      'blastn|query',
      'tblastx|query',
    ]);
  });

  it('shows a pasted text as being read at once, before it is indexed', async () => {
    const { draft } = setup();
    draft.setPaste('query', '>a\nACGT\n');
    await draft.idle();
    draft.setPaste('query', '>b\nACGT\n');
    expect(sourceOf(draft, 'query')).toMatchObject({ status: 'indexing' });
    await draft.idle();
    expect(tableRecord(sourceOf(draft, 'query').base!.records, 0).id).toBe('b');
  });

  it("keeps a region with its record: another record leaves it aside", async () => {
    const { draft } = setup();
    draft.setPaste('subject', '>s1\nACGTACGTACGTACGTACGT\n');
    await draft.idle();
    draft.setRegion('subject', { start: '3', stop: '12' });
    expect(draft.parameters()).toEqual([['-subject_loc', '3-12']]);
    draft.setPaste('subject', '>s2\nACGTACGT\n');
    await draft.idle();
    expect(draft.region('subject')).toBeUndefined();
    expect(draft.parameters()).toEqual([]);
  });
});
