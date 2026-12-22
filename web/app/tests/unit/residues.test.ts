// The letters and titles of the records of this session's runs (application/residues.ts): of an input, from the FASTA that
// the run keeps, read by the engine's reader (here the fake's) in the Data worker. The subjects of a -db run are not read
// (no extraction is offered for them).
import { afterEach, describe, expect, it, vi } from 'vitest';
import { sha256Hex } from 'losat';
import type { LettersRequest, RecordLetterReader, RecordLetters } from 'losat/ports';
import { Coordinator, type SearchRequest, type SearchRunView } from '../../src/application/coordinator';
import { openRunResidues, type RunResidues } from '../../src/application/residues';
import { extractionFasta, extractionTarget, planExtraction, type ReadResidues, type ResidueRequest } from '../../src/domain/extraction';
import type { RunStatus } from '../../src/domain/run';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { FastaWriter, randomLetters, seeded, type LineEnd } from './support/fasta-writer';
import { NodeInflater } from './support/node-inflater';
import { until } from './support/wait';

/** Which records a reading was asked for. */
const recordsOf = ({ records }: LettersRequest) => records.map(({ record }) => record);

/** The fake's letters, with what each reading was given. */
class RecordingReader implements RecordLetterReader {
  readonly given: Array<{ readonly request: LettersRequest; readonly bytes: number }> = [];
  private readonly fake = new FakeLetterReader(700);

  async *letters(request: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<RecordLetters, void, void> {
    const parts: Uint8Array[] = [];
    for await (const chunk of chunks) parts.push(chunk);
    this.given.push({ request, bytes: parts.reduce((sum, part) => sum + part.length, 0) });
    yield* this.fake.letters(request, (async function* () { yield* parts; })());
  }
}

function setup() {
  const engine = new FakeEngine();
  const reader = new RecordingReader();
  let token = 0;
  let id = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: reader,
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const coordinator = new Coordinator({
    engine,
    data,
    downloader: { save: () => undefined } as never,
    now: () => 1000,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
  });
  const open = (signal?: AbortSignal) =>
    openRunResidues({ run: (runId) => find(coordinator, runId), lettersTurn: (...args) => coordinator.lettersTurn(...args), data }, signal);
  /** The reading of a file that asks once. */
  const read = (signal?: AbortSignal): ReadResidues => (requests, onTitle) => open(signal).read(requests, onTitle);
  return { engine, reader, data, coordinator, open, read };
}

const find = (coordinator: Coordinator, runId: string) =>
  coordinator.state.get().runs.find((run) => run.snapshot.runId === runId) as SearchRunView | undefined;

async function reached(coordinator: Coordinator, runId: string, status: RunStatus): Promise<SearchRunView> {
  await until(() => find(coordinator, runId)?.status === status, 20_000);
  return find(coordinator, runId)!;
}

async function search(coordinator: Coordinator, request: SearchRequest, status: RunStatus = 'completed'): Promise<string> {
  const queued = await coordinator.enqueue(request);
  expect(queued.ok).toBe(true);
  await reached(coordinator, queued.runId!, status);
  return queued.runId!;
}

async function text(chunks: AsyncIterable<Uint8Array>): Promise<string> {
  let out = '';
  for await (const chunk of chunks) out += new TextDecoder('latin1').decode(chunk);
  return out;
}

/** The input of a search made of several files, as the page adds them. */
async function joined(data: DataService, texts: readonly string[]) {
  const revisionIds: string[] = [];
  for (const text of texts) {
    const { sourceId } = await data.addSource(new File([text], 'part.fa'));
    revisionIds.push((await data.indexSource(sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId);
  }
  return { dataset: { revisionIds, from: texts.map(() => ({ name: 'part.fa', records: 1, leftOut: [], leftOutCount: 0 })) } };
}

const QUERY = '>q1\nMKVLAAGIVG\n>q2\nMKKK\n';
const proteinSearch: SearchRequest = { program: 'blastp', query: { text: QUERY }, subject: { text: '>s1\nMKVLAAGIVG\n' }, parameters: [], requestedThreads: 'auto' };
const query = (runId: string, position: number, length: number, from: number, to: number): ResidueRequest => ({ runId, source: 'query', position, id: '', length, intervals: [{ from, to }] });
afterEach(() => vi.restoreAllMocks());

describe('the letters of the records of a run\'s inputs', () => {
  it.each<LineEnd>(['\n', '\r\n', '\r'])('reads each record from its own bytes, for lines ended by %j', async (eol) => {
    const { coordinator, read, reader } = setup();
    const random = seeded(3);
    const inputs = [1, 2].map(() => {
      const writer = new FastaWriter(random, 1);
      for (let i = 0; i < 4; i++) writer.record(`s${i}`, randomLetters(random, 1500 + i, 'ACGTN', 0.3), { width: 61, eol });
      return writer;
    });
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: inputs[0]!.toString() }, subject: { text: inputs[1]!.toString() }, parameters: [], requestedThreads: 'auto',
    });
    const records = inputs.map((input) => input.records);
    const requests = [3, 0, 2].flatMap((position) => (['query', 'subject'] as const).map((source): ResidueRequest => ({
      runId, source, position, id: '', length: records[source === 'query' ? 0 : 1]![position]!.letters.length, intervals: [{ from: 2, to: 70 }, { from: 900, to: 1500 }],
    })));
    const wanted = requests.map(({ source, position }) => {
      const { letters } = records[source === 'query' ? 0 : 1]![position]!;
      return letters.slice(1, 70) + letters.slice(899, 1500);
    });
    expect(await text(read()(requests))).toBe(wanted.join(''));
    expect(reader.given.map(({ request, bytes }) => [request.reader.role, recordsOf(request), bytes])).toEqual(
      requests.map(({ source, position }) => {
        const { start, end } = records[source === 'query' ? 0 : 1]![position]!;
        return [source, [0], end - start];
      }),
    );
  });

  it('reads the records of an input that mixes a lone CR with LF in one pass over the whole input', async () => {
    const { coordinator, read, reader, data } = setup();
    const fasta = '>a\nACGT\n>b\rGGGG\n>c\nTTTT\n';
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: fasta }, parameters: [], requestedThreads: 'auto' });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const open = vi.spyOn(data, 'openResidues');
    const requests = records.map(({ length }, position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length, intervals: [{ from: 1, to: length }] }));
    await text(read()(requests));
    expect(reader.given.map(({ request, bytes }) => [recordsOf(request), bytes])).toEqual([[[0, 1, 2], fasta.length]]);
    // A step back starts another pass, over the same Blob: the caller's order is what makes it one (`extractionFasta`).
    reader.given.length = 0;
    await text(read()([requests[2]!, requests[0]!, requests[1]!]));
    expect(reader.given.map(({ request }) => recordsOf(request))).toEqual([[2], [0, 1]]);
    const [whole, reads] = open.mock.calls[1]!;
    expect([whole.size, reads.map(({ start, end }) => [start, end])]).toEqual([fasta.length, [[0, fasta.length], [0, fasta.length]]]);
  });

  it('counts the records of an input as the engine read them, where it read them otherwise than the files alone', async () => {
    const { coordinator, read, reader, data } = setup();
    const scan = vi.spyOn(data, 'indexInput');
    // A file without a definition line goes on with the record before it; alone it is a record.
    const texts = { query: ['>a\nAC\n', 'GGGG\n', '>c\nTTTT\n', '>d\nCCCC\n'], subject: ['>x\nTT\n', 'AAA\n', '>y\nGGG\n'] };
    const runId = await search(coordinator, { program: 'blastn', query: await joined(data, texts.query), subject: await joined(data, texts.subject), parameters: [], requestedThreads: 'auto' });
    const { snapshot, record } = find(coordinator, runId)!;
    expect([snapshot.query, snapshot.subject].map(({ records }) => records.map(({ length }) => length))).toEqual([[2, 4, 4, 4], [2, 3, 3]]);
    const engineRead = {
      query: [{ id: 'a', length: 6 }, { id: 'c', length: 4 }, { id: 'd', length: 4 }],
      subject: [{ id: 'x', length: 5 }, { id: 'y', length: 3 }],
    };
    expect(record.readRecords).toEqual(engineRead);
    const letters = { query: ['ACGGGG', 'TTTT', 'CCCC'], subject: ['TTAAA', 'GGG'] };
    /** The bytes of the engine's records: `>a\nAC\nGGGG\n`, … */
    const sizes = { query: [11, 8, 8], subject: [10, 7] };
    for (const source of ['query', 'subject'] as const) {
      reader.given.length = 0;
      const request = (position: number, length: number): ResidueRequest => ({ runId, source, position, id: '', length, intervals: [{ from: 1, to: length }] });
      const { length } = letters[source];
      // The table's second record is the file without a definition line, as long as the engine's second record.
      expect(await text(read()([request(1, letters[source][1]!.length)]))).toBe(letters[source][1]);
      expect(await text(read()(engineRead[source].map((key, position) => request(position, key.length))))).toBe(letters[source].join(''));
      expect(reader.given.map(({ request, bytes }) => [recordsOf(request), bytes])).toEqual([sizes[source][1], ...sizes[source]].map((bytes) => [[0], bytes]));
      await expect(text(read()([request(length, 3)]))).rejects.toThrow(`the ${source} of run 1 has no FASTA record ${length + 1}`);
    }
    // One index scan of each input gives the places of its records, over all of these files.
    expect(scan.mock.calls.map(([{ role }, bytes]) => [role, bytes.size])).toEqual([['query', texts.query.join('').length], ['subject', texts.subject.join('').length]]);
  });

  it('reads the records of the engine from the whole input where that mixes a lone CR with LF', async () => {
    const { coordinator, read, reader, data } = setup();
    const texts = ['>a\nAC\n', 'GG\rGG\n', '>c\nTTT\n'];
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: await joined(data, texts), parameters: [], requestedThreads: 'auto' });
    const lengths = find(coordinator, runId)!.record.readRecords!.subject!.map(({ length }) => length);
    expect(lengths).toEqual([6, 3]);
    expect(await text(read()([0, 1].map((position) => ({ runId, source: 'subject', position, id: '', length: lengths[position]!, intervals: [{ from: 1, to: lengths[position]! }] }))))).toBe('ACGGGGTTT');
    expect(reader.given.map(({ request, bytes }) => [recordsOf(request), bytes])).toEqual([[[0, 1], texts.join('').length]]);
  });

  it('finds the records of the engine again after a scan that failed, and gives no letters where a scan finds others', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: await joined(data, ['>a\nAC\n', 'GG\n', '>c\nTTT\n']), parameters: [], requestedThreads: 'auto' });
    const request: ResidueRequest = { runId, source: 'subject', position: 1, id: '', length: 3, intervals: [{ from: 1, to: 3 }] };
    const scan = vi.spyOn(data, 'indexInput');
    scan.mockRejectedValueOnce(new Error('the worker is gone'));
    await expect(text(read()([request]))).rejects.toThrow('the worker is gone');
    scan.mockResolvedValueOnce({ records: [{ id: 'a', length: 4 }, { id: 'c', length: 2 }], recordStarts: Float64Array.of(0, 9), recordEnds: Float64Array.of(9, 16) });
    await expect(text(read()([request]))).rejects.toThrow('the input of a sequence to extract is not read as the run read it: record 2 is "c" (length 3)');
    expect(await text(read()([request, request]))).toBe('TTTTTT');
    expect(scan).toHaveBeenCalledTimes(3);
  });

  it('ends at once when its signal is aborted during the index scan, whose places the next file takes', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: await joined(data, ['>a\nAC\n', 'GG\n', '>c\nTTT\n']), parameters: [], requestedThreads: 'auto' });
    const request: ResidueRequest = { runId, source: 'subject', position: 0, id: '', length: 4, intervals: [{ from: 2, to: 4 }] };
    const scan = vi.spyOn(data, 'indexInput');
    const indexInput = scan.getMockImplementation() ?? DataService.prototype.indexInput.bind(data);
    let go!: () => void;
    scan.mockImplementationOnce(async (...args) => {
      await new Promise<void>((resolve) => (go = resolve));
      return indexInput(...args);
    });
    const stop = new AbortController();
    const first = text(read(stop.signal)([request]));
    await until(() => scan.mock.calls.length === 1);
    stop.abort(new Error('stopped'));
    await expect(first).rejects.toThrow('stopped');
    const second = text(read()([request]));
    go();
    expect(await second).toBe('CGG');
    expect(scan).toHaveBeenCalledTimes(1);
  });

  it('passes once over an input that is read whole for each reading together, given as one Blob to all of them', async () => {
    const { coordinator, open, data } = setup();
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>a\nAC\n>b\r${'A'.repeat((8 << 20) + 1)}\n>c\nGG\n` }, parameters: [], requestedThreads: 'auto',
    });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const opened = vi.spyOn(data, 'openResidues');
    const run = { runId, number: 1, program: 'blastn' } as const;
    const targets = [2, 0, 1, 0].map((s, rank) =>
      extractionTarget(run, { q_idx: 0, s_idx: s, rank, q_start: 1, q_end: 2, s_start: 1, s_end: 2, query_frame: null, subject_frame: null }, 'subject', records[s]!),
    );
    // The third HSP is of the second record; with a bound of two records the last two HSPs are read together.
    for (const [maxRecords, passes] of [[undefined, [[0, 1, 2]]], [2, [[0, 2], [1]]]] as const) {
      opened.mockClear();
      const file = open();
      const made = extractionFasta(planExtraction(targets, { region: { kind: 'hit' }, join: 'separate' }), file.read, undefined, maxRecords);
      expect((await text(made)).split('\n').filter((line) => /^[A-Z]/.test(line))).toEqual(['GG', 'AC', 'AA', 'AC']);
      const readings = opened.mock.calls.flatMap(([, reads]) => reads);
      expect(readings.map(({ records: wanted }) => wanted.map(({ record }) => record))).toEqual(passes);
      // Each call's Blob is the input once, which each of its readings reads whole.
      const { size } = opened.mock.calls[0]![0];
      expect(opened.mock.calls.map(([bytes, reads]) => [bytes.size, ...new Set(reads.map(({ start, end }) => `${start}-${end}`))])).toEqual(passes.map(() => [size, `0-${size}`]));
    }
  }, 40_000);

  it('gives the Data worker records of up to 8 MiB together, and a longer one alone', async () => {
    const { coordinator, read, data } = setup();
    const long = 'A'.repeat(9 << 20);
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>a\nAC\n>b\n${long}\n>c\nGT\n>d\nTT\n` }, parameters: [], requestedThreads: 'auto',
    });
    const open = vi.spyOn(data, 'openResidues');
    const requests = [2, long.length, 2, 2].map((length, position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length, intervals: [{ from: 1, to: 2 }] }));
    expect(await text(read()(requests))).toBe('ACAAGTTT');
    expect(open.mock.calls.map(([, reads]) => reads.length)).toEqual([2, 2]);
  }, 20_000);

  // Line WPUB-SEQDL, step I3C: a Blob for each record kept 4,807 to 6,895 of them in the browser after a file of 5,000
  // subjects (+46 to +54 MiB there, 3.0 to 5.2 s against 0.5 to 0.8 s).
  it('gives the Data worker the bytes of the records read together as one Blob, each reading a range of it', async () => {
    const { coordinator, read, data } = setup();
    const fasta = '>a\nAC\n>b\nGTT\n>c\nTTTT\n';
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: fasta }, parameters: [], requestedThreads: 'auto' });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const open = vi.spyOn(data, 'openResidues');
    const requests = [0, 2].map((position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length: records[position]!.length, intervals: [{ from: 1, to: 2 }] }));
    expect(await text(read()(requests))).toBe('ACTT');
    expect(open).toHaveBeenCalledTimes(1);
    const [bytes, reads] = open.mock.calls[0]!;
    expect(bytes).toBeInstanceOf(Blob);
    expect(await bytes.text()).toBe('>a\nAC\n>c\nTTTT\n');
    expect(reads.map(({ start, end }) => [start, end])).toEqual([[0, 6], [6, 14]]);
  });

  it('gives the Data worker 1,000 short records together at most', async () => {
    const { coordinator, read, data } = setup();
    const count = 2_100;
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: Array.from({ length: count }, (_, i) => `>${i}\n${'ACGT'[i % 4]}\n`).join('') }, parameters: [], requestedThreads: 'auto',
    });
    const open = vi.spyOn(data, 'openResidues');
    const requests = Array.from({ length: count }, (_, position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length: 1, intervals: [{ from: 1, to: 1 }] }));
    expect(await text(read()(requests))).toBe('ACGT'.repeat(count / 4));
    expect(open.mock.calls.map(([, reads]) => reads.length)).toEqual([1_000, 1_000, 100]);
  }, 20_000);

  it('names what it cannot read: no such run, no FASTA record', async () => {
    const { coordinator, read } = setup();
    const runId = await search(coordinator, proteinSearch);
    await expect(text(read()([query('gone', 0, 10, 1, 2)]))).rejects.toThrow('not in this session');
    await expect(text(read()([query(runId, 2, 10, 1, 2)]))).rejects.toThrow('the query of run 1 has no FASTA record 3');
    await expect(text(read()([{ ...query(runId, 1, 10, 1, 2), source: 'subject' }]))).rejects.toThrow('the subject of run 1 has no FASTA record 2');
  });

  it('reads nothing once its signal is aborted, and ends with its reason', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, proteinSearch);
    const stop = new AbortController();
    const open = vi.spyOn(data, 'openResidues');
    const reading = read(stop.signal)([query(runId, 0, 10, 1, 5), query(runId, 1, 4, 1, 4)])[Symbol.asyncIterator]();
    stop.abort(new Error('stopped'));
    await expect(reading.next()).rejects.toThrow('stopped');
    expect(open).not.toHaveBeenCalled();
  });

  it('ends once its signal is aborted between two parts of an input', async () => {
    const { coordinator, read } = setup();
    const length = 3 << 20;
    const long = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>s\n${'A'.repeat(length)}\n` }, parameters: [], requestedThreads: 'auto' });
    for (const requests of [[{ runId: long, source: 'subject', position: 0, id: '', length, intervals: [{ from: 1, to: length }] } as const]]) {
      const { source } = requests[0]!;
      const stop = new AbortController();
      let letters = 0;
      const reading = (async () => {
        for await (const chunk of read(stop.signal)(requests)) {
          letters += chunk.length;
          stop.abort(new Error(`stopped in the ${source}`));
        }
      })();
      await expect(reading).rejects.toThrow(`stopped in the ${source}`);
      expect(letters).toBeGreaterThan(0);
      expect(letters).toBeLessThan(requests.flatMap(({ intervals }) => intervals).reduce((sum, { from, to }) => sum + to - from + 1, 0));
    }
  });
});


describe('the titles of the records of a run', () => {
  /** The titles that a reading gives, by the place of their requests, each before the first of its request's letters. */
  async function titlesOf(file: RunResidues, requests: readonly ResidueRequest[]): Promise<readonly string[]> {
    const titles: string[] = [];
    const starts = requests.map((_, k) => requests.slice(0, k).flatMap(({ intervals }) => intervals).reduce((sum, { from, to }) => sum + to - from + 1, 0));
    let letters = 0;
    const onTitle = (k: number, title: Uint8Array): void => {
      expect(titles).toHaveLength(k);
      expect(letters).toBeLessThanOrEqual(starts[k]!);
      titles.push(new TextDecoder('latin1').decode(title));
    };
    for await (const chunk of file.read(requests, onTitle)) {
      letters += chunk.length;
      // The titles of the requests whose letters have begun.
      expect(titles.length).toBeGreaterThanOrEqual(starts.filter((start) => start < letters).length);
    }
    return titles;
  }

  it.each<LineEnd>(['\n', '\r\n', '\r'])('are the definition lines of an input without their IDs, for lines ended by %j', async (eol) => {
    const { coordinator, open } = setup();
    // The definitions after ^A are of other records with the same letters.
    const lines = ['>q1 first  title ', '>q2', '> q3\ttab', '>q4 one\x01q5 two', '>  q6   three', '>q7   '];
    const fasta = lines.flatMap((line) => [line, 'MKVLAA']).join(eol) + eol;
    const runId = await search(coordinator, { program: 'blastp', query: { text: fasta }, subject: { text: '>s1 of the subject\nMKVLAA\n' }, parameters: [], requestedThreads: 'auto' });
    const file = open();
    const requests = lines.map((_, position) => query(runId, position, 6, 1, 6));
    expect(await titlesOf(file, [...requests, { ...query(runId, 0, 6, 1, 6), source: 'subject' }])).toEqual(['first  title', '', '', 'one', '  three', '', 'of the subject']);
    // As a file of some of them asks.
    expect(await titlesOf(file, [requests[0]!, requests[4]!])).toEqual(['first  title', '  three']);
  });

  it("are the titles that NCBI's reader keeps of a -subject record, after the ID and its space", async () => {
    // BLAST+ 2.17.0 `blastn -query q.fa -subject s.fa -outfmt 11` (2026-12-22): the `title` of each subject Bioseq, which
    // begins with the ID that the results show (outfmt 6 sseqid). The spaces around the line go; those in it stay; a TAB
    // ends the line that the reader keeps.
    const ncbi: ReadonlyArray<readonly [defline: string, title: string]> = [
      ['>s1   spaced   title  ', 's1   spaced   title'],
      ['>s2\ttabbed\ttitle\t', 's2'],
      ['> s3 after a space', 's3 after a space'],
      ['>s4', 's4'],
      ['>s5 plain title', 's5 plain title'],
      ['>s6  ', 's6'],
    ];
    const { coordinator, open } = setup();
    const subject = ncbi.map(([defline]) => `${defline}\nACGTACGTAC\n`).join('');
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q1\nACGTACGTAC\n' }, subject: { text: subject }, parameters: [], requestedThreads: 'auto' });
    const requests = ncbi.map((_, position) => ({ ...query(runId, position, 10, 1, 10), source: 'subject' as const }));
    // The file's header is `>{id} {title}` (DECISIONS 69): NCBI's title without its first word and the space after it.
    expect(await titlesOf(open(), requests)).toEqual(ncbi.map(([, title]) => title.slice(title.split(' ')[0]!.length + 1)));
  });

  it('are none for a record without a definition line', async () => {
    const { coordinator, open } = setup();
    const runId = await search(coordinator, { program: 'blastp', query: { text: 'MKVLAA\n' }, subject: { text: '>s1\nMKVLAA\n' }, parameters: [], requestedThreads: 'auto' });
    expect(await titlesOf(open(), [query(runId, 0, 6, 1, 6)])).toEqual(['']);
  });
});
