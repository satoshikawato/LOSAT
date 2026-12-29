import { gzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import { UnavailableError, type WholeFileInflater } from 'losat/ports';
import { siteHeaders } from '../../build/headers';
import type { AvailabilityState } from '../../src/application/availability';
import { SearchDraft } from '../../src/application/draft';
import { ExampleLoader, failedSentence, type ExamplesDeps, type ExamplesState } from '../../src/application/examples';
import { Store } from '../../src/application/store';
import { tableRecord } from '../../src/domain/dataset';
import { EXAMPLE_BYTE_LIMIT, EXAMPLE_SETS, exampleById, exampleHost, exampleName, exampleQuery, exampleQuerySources, examplesFor, exampleTerms } from '../../src/domain/examples';
import { SMALL_EXAMPLES } from '../../src/domain/small-examples';
import { PROGRAMS, programById, sequenceKind } from '../../src/domain/programs';
import { BrowserFileDownloader } from '../../src/infra/browser/example-downloader';
import { DataService } from '../../src/infra/data/data-service';
import { inflateFile } from '../../src/infra/data/inflate';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeDeletionChannel, FakeFileDownloader, FakeFileSaver, HeldDeletes, MemoryExampleStore } from '../../src/infra/fake/fake-examples';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import type { DownloadProgress, DownloadResult, ExampleDeletions, ExampleStore, FileDownloader } from '../../src/ports/example';
import { NodeInflater } from './support/node-inflater';
import { servedBlockDigests } from './support/hashing';

const SIXTEEN_S = exampleById('refseq-16s-bacteria');
const UNIPROT = exampleById('uniprot-ecoli-k12');
const SET_16S = '>NR_102783.2 Bacillus subtilis 16S\nACGTACGTAC\n>NR_114042.1 Escherichia coli 16S\nACGTTCGTAC\n';
const UNAVAILABLE = 'LOSAT could not download its engine file /engine/serial.wasm (network error)';

/**
 * Whether LOSAT works, as Availability says it: `problem`, changed by `set`; a recheck answers at `answer`, as once the
 * search form has asked the engine again.
 */
function heldAvailability(problem?: string) {
  const state = new Store<AvailabilityState>(problem === undefined ? {} : { problem });
  let answer: () => void = () => undefined;
  return {
    state,
    recheck: () => new Promise<string | undefined>((resolve) => (answer = () => resolve(state.get().problem))),
    answer: () => answer(),
    set: (next?: string) => state.set(next === undefined ? {} : { problem: next }),
  };
}

function setup(
  options: {
    files?: Record<string, string | DownloadResult>;
    persistent?: boolean;
    store?: MemoryExampleStore;
    deletions?: ExampleDeletions;
    wrapStore?: (store: MemoryExampleStore) => ExampleStore;
    saver?: FakeFileSaver;
    availability?: ReturnType<typeof heldAvailability>;
    bundled?: ExamplesDeps['bundled'];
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
    blockDigests: servedBlockDigests,
    newToken: () => `token-${++token}`,
  });
  const fake = new FakeEngine();
  const draft = new SearchDraft({
    engine: { describe: fake.describe.bind(fake), start: fake.start.bind(fake), validate: async () => ({ ok: true, dataLoaders: true, parseDeflines: false }), prepare: () => undefined },
    data,
    enqueueAll: async (batch) => ({ ok: true, runIds: batch.map((_, i) => `r${i}`) }),
    runInput: (revisionIds) => data.buildRunInput(revisionIds),
    digest: sha256Hex,
    fetcher: new FakeAccessionFetcher(),
    now: () => 0,
    debounceMs: 0,
  });
  const downloader = new FakeFileDownloader(options.files ?? { [SIXTEEN_S.url]: SET_16S });
  const store = options.store ?? new MemoryExampleStore({ persistent: options.persistent ?? true, now: () => Date.UTC(2026, 10, 3) });
  const examples = new ExampleLoader({
    bundled: options.bundled ?? (async () => SMALL_EXAMPLES),
    downloader,
    store: options.wrapStore?.(store) ?? store,
    draft,
    ...(options.deletions === undefined ? {} : { deletions: options.deletions }),
    ...(options.saver === undefined ? {} : { saver: options.saver }),
    ...(options.availability === undefined ? {} : { availability: options.availability }),
  });
  const settle = async () => {
    await examples.idle();
    await draft.idle();
  };
  return { draft, examples, downloader, store, settle };
}

describe('Example table', () => {
  it('gives every mode a set, and each set a query of the kind that its modes read', () => {
    for (const program of PROGRAMS) {
      const sets = examplesFor(program.id);
      expect(sets.length, program.id).toBeGreaterThan(0);
      for (const set of sets) {
        const query = exampleQuery(set, program.id);
        expect(query.startsWith('>'), set.id).toBe(true);
        expect(query.endsWith('\n'), set.id).toBe(true);
        const letters = query.split('\n').slice(1).join('');
        const nucleotide = /^[ACGT]+$/.test(letters);
        expect(nucleotide, `${set.id} ${program.id}`).toBe(sequenceKind(programById(program.id), 'query') === 'nucleotide');
      }
    }
  });

  it("names where every mode's queries come from, with the accession of each query's defline", () => {
    for (const program of PROGRAMS) {
      const sources = exampleQuerySources(program.id);
      const deflines = [...new Set(examplesFor(program.id).map((set) => exampleQuery(set, program.id).split('\n')[0]!))];
      expect(sources.length, program.id).toBe(deflines.length);
      deflines.forEach((defline, i) => expect(defline, program.id).toContain(sources[i]!.split(' (')[0]!.split(' ').at(-1)!));
    }
    // UniProt's CC BY 4.0 asks for the credit.
    expect(exampleQuerySources('blastp')).toEqual(['UniProtKB P16971 (UniProt, CC BY 4.0)']);
  });

  it('says the terms that the sets of a mode share once', () => {
    const refseq = 'NCBI places no restrictions on the use of RefSeq (ncbi.nlm.nih.gov/home/about/policies).';
    expect(Object.fromEntries(PROGRAMS.map(({ id }) => [id, exampleTerms(id)]))).toEqual({
      blastn: [refseq],
      blastp: [],
      blastx: [],
      psiblast: [],
      tblastn: [refseq],
      tblastx: [refseq],
    });
    for (const set of EXAMPLE_SETS) expect(set.provenance, set.id).not.toContain('no restrictions');
  });

  it('downloads only from hosts that the CSP names, over HTTPS, without anything of the user in the URL', () => {
    const csp = siteHeaders()['Content-Security-Policy'] ?? '';
    const connect = csp.split(';').find((directive) => directive.trim().startsWith('connect-src'))!.trim().split(/\s+/);
    for (const set of EXAMPLE_SETS) {
      if (set.kind !== 'download') continue;
      expect(new URL(set.url).protocol).toBe('https:');
      expect(connect, set.id).toContain(`https://${exampleHost(set)}`);
      expect(set.fileName.endsWith('.gz')).toBe(false);
    }
  });

  it("carries a recA CDS that translates to the RecA protein query (one story: B. subtilis 168)", () => {
    const cds = UNIPROT.queries.nucleotide!.split('\n').slice(1).join('');
    const protein = UNIPROT.queries.protein!.split('\n').slice(1).join('');
    const bases = 'TCAG';
    const amino = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
    let translated = '';
    for (let i = 0; i + 3 <= cds.length; i += 3) {
      const [a, b, c] = [...cds.slice(i, i + 3)].map((base) => bases.indexOf(base));
      translated += amino[a! * 16 + b! * 4 + c!];
    }
    // The CDS starts with TTG (Met as a start codon) and ends with a stop.
    expect(translated.endsWith('*')).toBe(true);
    expect(translated.slice(1, -1)).toBe(protein.slice(1));
  });
});

describe('ExampleLoader', () => {
  it('downloads a set only when asked, saves it, and puts the query and the subject set into the draft', async () => {
    const { draft, examples, downloader, store, settle } = setup();
    draft.setPaste('query', '>old\nACGT\n');
    draft.addFiles('subject', [new File(['>s\nACGT\n'], 'mine.fa')]);
    examples.refresh();
    await settle();
    expect(downloader.requests).toEqual([]);
    expect(examples.state.get().saved).toEqual({ 'refseq-16s-bacteria': null, 'refseq-its-fungi': null });

    examples.load('refseq-16s-bacteria');
    await settle();
    expect(downloader.requests).toEqual([{ url: SIXTEEN_S.url, maxBytes: EXAMPLE_BYTE_LIMIT, fileName: SIXTEEN_S.fileName }]);
    const state = draft.state.get();
    expect(state.query.paste).toBe(exampleQuery(SIXTEEN_S, 'blastn'));
    expect(state.subject.paste).toBe('');
    expect(state.subject.sources.map((s) => [s.name, s.example, s.status])).toEqual([
      ['bacteria.16SrRNA.fna', 'refseq-16s-bacteria', 'ready'],
    ]);
    expect(Array.from({ length: state.subject.sources[0]!.base!.records.count }, (_, i) => tableRecord(state.subject.sources[0]!.base!.records, i).id)).toEqual(['NR_102783.2', 'NR_114042.1']);
    expect(examples.state.get().load).toBeUndefined();
    // The screen tells a screen reader that the set was put into the inputs (WA2-AX-03).
    expect(examples.state.get().loaded).toEqual({ id: 'refseq-16s-bacteria', count: 1 });
    expect(examples.state.get().saved['refseq-16s-bacteria']).toEqual({
      id: 'refseq-16s-bacteria',
      url: SIXTEEN_S.url,
      version: '2026-10-27',
      downloadedBytes: SET_16S.length,
      bytes: SET_16S.length,
      savedAt: Date.UTC(2026, 10, 3),
    });
    expect(store.copies.size).toBe(1);
  });

  it('reads a saved copy without a request', async () => {
    const { draft, examples, downloader, settle } = setup();
    examples.load('refseq-16s-bacteria');
    await settle();
    draft.removeSource('subject', draft.state.get().subject.sources[0]!.key);
    examples.load('refseq-16s-bacteria');
    await settle();
    expect(downloader.requests).toHaveLength(1);
    expect(draft.state.get().subject.sources.map((s) => s.name)).toEqual(['bacteria.16SrRNA.fna']);
    expect(examples.state.get().loaded).toEqual({ id: 'refseq-16s-bacteria', count: 2 });
  });

  it('shows the progress, and Cancel leaves the draft as it was', async () => {
    const { draft, examples, downloader, settle } = setup();
    draft.setPaste('query', '>old\nACGT\n');
    downloader.hold();
    examples.load('refseq-16s-bacteria');
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(examples.state.get().load).toEqual({
      id: 'refseq-16s-bacteria',
      progress: { state: 'downloading', bytes: Math.floor(SET_16S.length / 2), total: SET_16S.length },
    });
    examples.cancel();
    downloader.release();
    await settle();
    expect(examples.state.get().load).toBeUndefined();
    expect(examples.state.get().loaded).toBeUndefined();
    expect(draft.state.get().query.paste).toBe('>old\nACGT\n');
    expect(draft.state.get().subject.sources).toEqual([]);
  });

  it('names the site and the status of a failure, and leaves the draft as it was', async () => {
    const { draft, examples, settle } = setup({
      files: {
        [UNIPROT.url]: { ok: false, reason: 'refused', status: 500 },
        [exampleById('pdbaa').url]: { ok: false, reason: 'unreachable', detail: 'Failed to fetch' },
      },
    });
    draft.setProgram('blastp');
    draft.setPaste('query', '>old\nMKV\n');
    examples.load('uniprot-ecoli-k12');
    await settle();
    expect(examples.state.get().load).toEqual({
      id: 'uniprot-ecoli-k12',
      progress: { state: 'failed', message: 'rest.uniprot.org answered HTTP 500: try again in a moment.' },
    });
    expect(draft.state.get().query.paste).toBe('>old\nMKV\n');
    examples.load('pdbaa');
    await settle();
    expect(examples.state.get().load?.progress).toEqual({
      state: 'failed',
      message: 'ftp.ncbi.nlm.nih.gov could not be reached (Failed to fetch).',
    });
  });

  // Line WQA's sweep, D1, its review, M2 (2026-11-19): with the engine file not downloaded, a press downloaded the whole set
  // (8 MB for 16S, 37 MB for PDB) and then said "The file from ftp.ncbi.nlm.nih.gov could not be decompressed (LOSAT
  // could not download its engine file …)": the file was blamed for the decoders that could not be loaded.
  it('loads no set while a part of LOSAT is unavailable, and says what the page says', async () => {
    // The answer comes once the form asked the engine again (Availability.recheck); nothing starts before it.
    const availability = heldAvailability(UNAVAILABLE);
    const { draft, examples, downloader, settle } = setup({ availability });
    draft.setPaste('query', '>old\nACGT\n');
    examples.load('refseq-16s-bacteria');
    await draft.idle();
    // Busy from the press, with Cancel (the fourth review of D1 and D2, M1).
    expect(examples.state.get().load).toEqual({ id: 'refseq-16s-bacteria', progress: { state: 'asking' } });
    availability.answer();
    await settle();
    expect(examples.state.get().load).toEqual({
      id: 'refseq-16s-bacteria',
      progress: { state: 'failed', message: `${UNAVAILABLE}. Reload the page.`, unavailable: true },
    });
    expect(downloader.requests).toEqual([]);
    expect(draft.state.get().query.paste).toBe('>old\nACGT\n');
    availability.set();
    examples.load('refseq-16s-bacteria');
    availability.answer();
    await settle();
    expect(downloader.requests.map((request) => request.url)).toEqual([SIXTEEN_S.url]);
    expect(examples.state.get().loaded).toEqual({ id: 'refseq-16s-bacteria', count: 1 });
  });

  // The fifth review of D1 and D2, L2 (2026-11-19): a load refused while a part of LOSAT could not be loaded said "Reload
  // the page" also once LOSAT worked again.
  it('drops a load refused while a part of LOSAT is unavailable once LOSAT works, and only such a load', async () => {
    const availability = heldAvailability(UNAVAILABLE);
    const { examples, settle } = setup({ availability });
    examples.load('refseq-16s-bacteria');
    availability.answer();
    await settle();
    const refused = { id: 'refseq-16s-bacteria', progress: { state: 'failed', message: `${UNAVAILABLE}. Reload the page.`, unavailable: true } };
    expect(examples.state.get().load).toEqual(refused);
    // Another part that is unavailable: the remedy is the same.
    availability.set('The part of LOSAT that keeps the results stopped');
    expect(examples.state.get().load).toEqual(refused);
    availability.set();
    expect(examples.state.get().load).toBeUndefined();

    // A load that failed for its set's site stays.
    const works = heldAvailability();
    const other = setup({ availability: works, files: { [SIXTEEN_S.url]: { ok: false, reason: 'refused', status: 404 } } });
    other.examples.load('refseq-16s-bacteria');
    works.answer();
    await other.settle();
    const failed = other.examples.state.get().load;
    expect(failed?.progress.state).toBe('failed');
    works.set(UNAVAILABLE);
    works.set();
    expect(other.examples.state.get().load).toBe(failed);
  });

  // The sixth review of D1 and D2 (2026-11-20): a set pressed while the engine file was still on its way downloaded at
  // once, its inflation then waited for that file, which failed: the row said "Downloading 43 bytes of 43 bytes…" while
  // it waited, and "Reload the page" also once LOSAT worked again.
  it('waits for LOSAT while the set is inflated, and drops a refusal of its inflation once LOSAT works', async () => {
    const availability = heldAvailability();
    const { draft } = setup();
    let inflated: () => void = () => undefined;
    const downloader: FileDownloader = {
      download: async (_request, onProgress) => {
        onProgress({ bytes: 43, total: 43 });
        onProgress({ bytes: 43, total: 43, inflating: true });
        await new Promise<void>((resolve) => (inflated = resolve));
        return { ok: false, reason: 'unavailable', detail: UNAVAILABLE };
      },
    };
    const store = new MemoryExampleStore({ persistent: true, now: () => 0 });
    const examples = new ExampleLoader({ bundled: async () => SMALL_EXAMPLES, downloader, store, draft, availability });
    examples.load('refseq-16s-bacteria');
    availability.answer();
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(examples.state.get().load).toEqual({ id: 'refseq-16s-bacteria', progress: { state: 'inflating' } });
    inflated();
    await examples.idle();
    expect(examples.state.get().load).toEqual({
      id: 'refseq-16s-bacteria',
      progress: { state: 'failed', message: `${UNAVAILABLE}. Reload the page.`, unavailable: true },
    });
    // The page says it too, and then LOSAT works again.
    availability.set(UNAVAILABLE);
    availability.set();
    expect(examples.state.get().load).toBeUndefined();
  });

  // A problem that the page says only after the recheck answered refuses the load all the same.
  it('decides on what the page says once the recheck answered', async () => {
    const availability = heldAvailability();
    const { examples, downloader, settle } = setup({ availability });
    examples.load('refseq-16s-bacteria');
    availability.answer();
    availability.set(UNAVAILABLE);
    await settle();
    expect(examples.state.get().load?.progress).toEqual({ state: 'failed', message: `${UNAVAILABLE}. Reload the page.`, unavailable: true });
    expect(downloader.requests).toEqual([]);
  });

  // The fourth review of D1 and D2, M1 (2026-11-19): while LOSAT was asked again, the load had no state, so a mode change,
  // a Delete or Cancel did not end it: 16S (8 MB) then downloaded and was saved for a mode the user had left.
  describe('a load that waits while LOSAT is asked again', () => {
    function waiting() {
      const availability = heldAvailability();
      const loader = setup({ availability });
      loader.examples.load('refseq-16s-bacteria');
      expect(loader.examples.state.get().load).toEqual({ id: 'refseq-16s-bacteria', progress: { state: 'asking' } });
      return { ...loader, answer: () => availability.answer() };
    }

    it('ends at a mode that has no button for the set, before any request', async () => {
      const { draft, examples, downloader, store, settle, answer } = waiting();
      draft.setProgram('blastp');
      // The row of the mode follows (ExampleLine's watch).
      examples.refresh();
      expect(examples.state.get().load).toBeUndefined();
      answer();
      await settle();
      expect(downloader.requests).toEqual([]);
      expect(await store.readExample(SIXTEEN_S.id, SIXTEEN_S.url)).toBeUndefined();
      expect(examples.state.get().loaded).toBeUndefined();
    });

    it('gets no set for a mode that changed meanwhile, also unseen by the row', async () => {
      const { draft, examples, downloader, settle, answer } = waiting();
      draft.setProgram('blastp');
      answer();
      await settle();
      expect(downloader.requests).toEqual([]);
      expect(examples.state.get().load).toBeUndefined();
    });

    it('ends at Cancel and at a Delete, before any request', async () => {
      const cancelled = waiting();
      cancelled.examples.cancel();
      expect(cancelled.examples.state.get().load).toBeUndefined();
      cancelled.answer();
      await cancelled.settle();
      expect(cancelled.downloader.requests).toEqual([]);

      const deleted = waiting();
      await deleted.examples.delete('refseq-16s-bacteria');
      expect(deleted.examples.state.get().load).toBeUndefined();
      deleted.answer();
      await deleted.settle();
      expect(deleted.downloader.requests).toEqual([]);
    });
  });

  it('says what the page says when the decoders or the store of the sets stop during a load, not that the file is damaged', async () => {
    const STOPPED = 'The part of LOSAT that keeps the results stopped';
    const { examples, settle } = setup({ files: { [SIXTEEN_S.url]: { ok: false, reason: 'unavailable', detail: STOPPED } } });
    examples.load('refseq-16s-bacteria');
    await settle();
    expect(examples.state.get().load?.progress).toEqual({ state: 'failed', message: `${STOPPED}. Reload the page.`, unavailable: true });
    // The store that keeps the saved copies stopped: no download starts.
    const { examples: other, downloader, settle: settleOther } = setup({
      wrapStore: (store) =>
        Object.assign(Object.create(store) as ExampleStore, { readExample: () => Promise.reject(new UnavailableError(STOPPED)) }),
    });
    other.load('refseq-16s-bacteria');
    await settleOther();
    expect(other.state.get().load?.progress).toEqual({ state: 'failed', message: `${STOPPED}. Reload the page.`, unavailable: true });
    expect(downloader.requests).toEqual([]);
  });

  it('uses the set in this tab when the browser keeps nothing, or when the storage is full', async () => {
    const none = setup({ persistent: false });
    none.examples.load('refseq-16s-bacteria');
    await none.settle();
    expect(none.draft.state.get().subject.sources.map((s) => s.name)).toEqual(['bacteria.16SrRNA.fna']);
    expect(none.examples.state.get().saved['refseq-16s-bacteria']).toBeNull();
    expect(none.examples.state.get().note).toBeUndefined();

    const full = setup();
    full.store.saveError = new Error('The browser refused to keep the example: its storage is full.');
    full.examples.load('refseq-16s-bacteria');
    await full.settle();
    expect(full.draft.state.get().subject.sources.map((s) => s.status)).toEqual(['ready']);
    expect(full.examples.state.get().note).toEqual({
      id: 'refseq-16s-bacteria',
      text: 'Not kept for the next time: The browser refused to keep the example: its storage is full.',
    });
  });

  it('takes the query of the mode: the protein for BLASTP, the CDS for BLASTX', async () => {
    const { draft, examples, settle } = setup({ files: { [UNIPROT.url]: '>sp|P0A7G6|RECA_ECOLI\nMAIDENKQ\n' } });
    draft.setProgram('blastx');
    examples.load('uniprot-ecoli-k12');
    await settle();
    expect(draft.state.get().query.paste).toBe(UNIPROT.queries.nucleotide);
    draft.setProgram('blastp');
    examples.load('uniprot-ecoli-k12');
    await settle();
    expect(draft.state.get().query.paste).toBe(UNIPROT.queries.protein);
  });

  it('ends a load when the mode has no button for its set, and never fills another mode with it', async () => {
    const { draft, examples, downloader, settle } = setup();
    downloader.hold();
    examples.load('refseq-16s-bacteria');
    await new Promise((resolve) => setTimeout(resolve, 0));
    draft.setProgram('blastp');
    draft.setPaste('query', '>mine\nMKV\n');
    examples.refresh();
    expect(examples.state.get().load).toBeUndefined();
    downloader.release();
    await settle();
    expect(draft.state.get().query.paste).toBe('>mine\nMKV\n');
    expect(draft.state.get().subject.sources).toEqual([]);

    // Without the refresh (the line did not follow the mode), the set is saved but the draft is not touched.
    downloader.hold();
    draft.setProgram('blastn');
    examples.load('refseq-16s-bacteria');
    await new Promise((resolve) => setTimeout(resolve, 0));
    draft.setProgram('blastp');
    downloader.release();
    await settle();
    expect(draft.state.get().query.paste).toBe('>mine\nMKV\n');
    expect(examples.state.get().saved['refseq-16s-bacteria']).not.toBeNull();
    expect(examples.state.get().load).toBeUndefined();
  });

  it('takes the query of the mode chosen when the set arrives (BLASTP to BLASTX during the download)', async () => {
    const { draft, examples, downloader, settle } = setup({ files: { [UNIPROT.url]: '>sp|P0A7G6|RECA_ECOLI\nMAIDENKQ\n' } });
    draft.setProgram('blastp');
    downloader.hold();
    examples.load('uniprot-ecoli-k12');
    await new Promise((resolve) => setTimeout(resolve, 0));
    draft.setProgram('blastx');
    examples.refresh();
    downloader.release();
    await settle();
    expect(draft.state.get().query.paste).toBe(UNIPROT.queries.nucleotide);
  });

  it('keeps an answer that is not FASTA out of the store', async () => {
    const { draft, examples, store, settle } = setup({ files: { [SIXTEEN_S.url]: '<html><body>Not here</body></html>' } });
    examples.load('refseq-16s-bacteria');
    await settle();
    expect(examples.state.get().load?.progress).toEqual({
      state: 'failed',
      message: 'The file from ftp.ncbi.nlm.nih.gov is not FASTA.',
    });
    expect(store.copies.size).toBe(0);
    expect(draft.state.get().subject.sources).toEqual([]);
  });

  it('says a copy is saved when the load was cancelled while it was being saved', async () => {
    let resume = () => {};
    const gate = new Promise<void>((resolve) => (resume = resolve));
    const { draft, examples, settle } = setup({
      wrapStore: (store) => ({
        readExample: (id, url) => store.readExample(id, url),
        saveExample: async (copy, data) => {
          await gate;
          return store.saveExample(copy, data);
        },
        deleteExample: (id) => store.deleteExample(id),
      }),
    });
    examples.load('refseq-16s-bacteria');
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(examples.state.get().load?.progress).toEqual({ state: 'saving' });
    examples.cancel();
    resume();
    await settle();
    expect(examples.state.get().saved['refseq-16s-bacteria']).toMatchObject({ bytes: SET_16S.length });
    expect(draft.state.get().subject.sources).toEqual([]);
  });

  it('a load waits for a deletion of the same set, and other tabs drop the sources of a deleted copy', async () => {
    const channel = new FakeDeletionChannel();
    const store = new MemoryExampleStore();
    const a = setup({ store, deletions: channel.tab() });
    const b = setup({ store, deletions: channel.tab() });
    a.examples.load('refseq-16s-bacteria');
    await a.settle();
    expect(a.draft.state.get().subject.sources.map((s) => s.example)).toEqual(['refseq-16s-bacteria']);

    // Tab B deletes, and loads again at once: the load does not get the copy being deleted.
    const deletion = b.examples.delete('refseq-16s-bacteria');
    b.examples.load('refseq-16s-bacteria');
    await deletion;
    await b.settle();
    expect(b.downloader.requests).toHaveLength(1);
    expect(b.draft.state.get().subject.sources.map((s) => s.example)).toEqual(['refseq-16s-bacteria']);
    // Tab A heard the deletion: its source of the deleted copy is gone.
    expect(a.draft.state.get().subject.sources).toEqual([]);
    expect(a.examples.state.get().saved['refseq-16s-bacteria']).toBeNull();
  });

  // WUX-WMF-XTAB (review 4 (a) of #2023): another tab learnt of a Delete only from its announce after the removal; meanwhile
  // it offered the copy (Save, Delete), and a load pressed there opened the copy being removed or found nothing.
  it("marks a set as deleting while another tab's Delete holds its copy; a load pressed meanwhile downloads after it", async () => {
    const id = 'refseq-16s-bacteria';
    const store = new MemoryExampleStore();
    const channel = new FakeDeletionChannel(store.deletes);
    const a = setup({ store, deletions: channel.tab() });
    // Tab B's own Delete fails, so that its line has a note on the set.
    const b = setup({
      store,
      deletions: channel.tab(),
      wrapStore: (shared) => ({
        readExample: (set, url) => shared.readExample(set, url),
        saveExample: (copy, data) => shared.saveExample(copy, data),
        deleteExample: async () => {
          throw new Error('the entry is held');
        },
      }),
    });
    b.examples.load(id);
    await b.settle();
    await b.examples.delete(id);
    expect(b.examples.state.get().note?.id).toBe(id);

    let release = () => {};
    store.deletes.gate = new Promise<void>((resolve) => (release = resolve));
    const seen: Array<{ readonly deleting: boolean; readonly saved: boolean; readonly note: boolean }> = [];
    b.examples.state.subscribe(({ deleting, saved, note }) =>
      seen.push({ deleting: deleting[id] === true, saved: (saved[id] ?? null) !== null, note: note?.id === id }),
    );
    const deletion = a.examples.delete(id);
    await new Promise((resolve) => setTimeout(resolve, 0));
    // Tab B does what its own press does: the set is marked, and its note is gone, in the change that marks it.
    expect(b.examples.state.get().deleting).toEqual({ [id]: true });
    expect(seen.find((state) => state.deleting)).toEqual({ deleting: true, saved: true, note: false });
    // A load pressed in tab B waits for the Delete: it neither opens the copy being removed nor downloads.
    b.examples.load(id);
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(b.examples.state.get().load?.progress).toEqual({ state: 'reading' });
    expect(b.downloader.requests).toHaveLength(1);
    release();
    await deletion;
    await b.settle();
    // The mark ends in the change that shows the copy as read after the Delete (none), never with the copy of before.
    const ended = seen.findIndex((state, i) => i > 0 && seen[i - 1]!.deleting && !state.deleting);
    expect(seen[ended]).toEqual({ deleting: false, saved: false, note: false });
    expect(b.downloader.requests).toHaveLength(2);
    expect(b.draft.state.get().subject.sources.map((s) => s.example)).toEqual([id]);
    expect(b.examples.state.get().deleting).toEqual({});
  });

  it("another tab's Delete drops the sources of the set at once; one that fails, or whose tab closes, ends the mark with the copy still offered", async () => {
    const id = 'refseq-16s-bacteria';
    const store = new MemoryExampleStore();
    const channel = new FakeDeletionChannel(store.deletes);
    const a = setup({ store, deletions: channel.tab() });
    const b = setup({ store, deletions: channel.tab() });
    b.examples.load(id);
    await b.settle();
    let fail: (error: Error) => void = () => {};
    store.deletes.gate = new Promise<void>((_resolve, reject) => (fail = reject));
    expect(b.draft.state.get().subject.sources.map((s) => s.example)).toEqual([id]);
    const deletion = a.examples.delete(id);
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(b.examples.state.get().deleting).toEqual({ [id]: true });
    expect(b.draft.state.get().subject.sources).toEqual([]);
    // The store lets the copy go without removing it, and no announce comes (as when that tab closes).
    fail(new Error('the entry is held'));
    await deletion;
    await b.settle();
    expect(a.examples.state.get().note?.text).toBe('The saved copy could not be removed: the entry is held');
    expect(b.examples.state.get().deleting).toEqual({});
    expect(b.examples.state.get().saved[id]).toMatchObject({ bytes: SET_16S.length });
    expect(b.examples.state.get().note).toBeUndefined();
  });

  // Review 1 L1 of #2197: a hold heard while this tab read the copy back after an earlier one was dropped (the set was
  // marked already), so the mark ended with the copy read before the new removal, and the set was offered while it went.
  it("marks the set again for a hold heard while it reads the copy back after another tab's Delete that failed", async () => {
    const id = 'refseq-16s-bacteria';
    const store = new MemoryExampleStore();
    const channel = new FakeDeletionChannel(store.deletes);
    // Tab B's reads of the copy wait while `slow.reads` is set (a loaded tab reads it back slowly).
    const slow: { reads?: Promise<void> } = {};
    const a = setup({ store, deletions: channel.tab() });
    const b = setup({
      store,
      deletions: channel.tab(),
      wrapStore: (shared) => ({
        readExample: async (set, url) => {
          await slow.reads;
          return shared.readExample(set, url);
        },
        saveExample: (copy, data) => shared.saveExample(copy, data),
        deleteExample: (set, onHeld) => shared.deleteExample(set, onHeld),
      }),
    });
    b.examples.load(id);
    await b.settle();
    let fail: (error: Error) => void = () => {};
    store.deletes.gate = new Promise<void>((_resolve, reject) => (fail = reject));
    const first = a.examples.delete(id);
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(b.examples.state.get().deleting).toEqual({ [id]: true });
    // Tab A's removal fails; tab B reads the copy back, slowly, and tab A presses Delete again meanwhile.
    let read = () => {};
    slow.reads = new Promise<void>((resolve) => (read = resolve));
    fail(new Error('the entry is held'));
    await first;
    let release = () => {};
    store.deletes.gate = new Promise<void>((resolve) => (release = resolve));
    const second = a.examples.delete(id);
    await new Promise((resolve) => setTimeout(resolve, 0));
    read();
    await new Promise((resolve) => setTimeout(resolve, 0));
    // Tab A's second Delete holds the copy: tab B offers nothing of it.
    expect(b.examples.state.get().deleting).toEqual({ [id]: true });
    release();
    await second;
    await b.settle();
    expect(b.examples.state.get().deleting).toEqual({});
    expect(b.examples.state.get().saved[id]).toBeNull();
  });

  // Review 1 L1 of #2197, the same for this tab's Delete: a hold heard from another tab after this tab's Delete held the
  // copy, and before its end, ends the mark after it; the word of this tab's Delete stays while the copy stays.
  it("a hold of another tab heard during this tab's Delete keeps the mark until it ends", async () => {
    const id = 'refseq-16s-bacteria';
    const store = new MemoryExampleStore();
    const channel = new FakeDeletionChannel(store.deletes);
    // Tab A hears nothing: its Delete was pressed before tab B's message came.
    const a = setup({ store, deletions: { ...channel.tab(), subscribe: () => () => undefined } });
    const b = setup({ store, deletions: channel.tab() });
    b.examples.load(id);
    await b.settle();
    // Tab B's Delete holds the copy and fails; tab A's Delete, waiting for it, holds it next.
    let fail: (error: Error) => void = () => {};
    store.deletes.gate = new Promise<void>((_resolve, reject) => (fail = reject));
    const own = b.examples.delete(id);
    await new Promise((resolve) => setTimeout(resolve, 0));
    const other = a.examples.delete(id);
    await new Promise((resolve) => setTimeout(resolve, 0));
    let release: () => void = () => {};
    const held = new Promise<void>((resolve) => (release = resolve));
    store.deletes.gate = held;
    fail(new Error('the entry is held'));
    await own;
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(b.examples.state.get().deleting).toEqual({ [id]: true });
    expect(b.examples.state.get().note).toBeUndefined();
    release();
    await other;
    await b.settle();
    // Tab A removed the copy: tab B's word (that it could not remove it) goes unsaid.
    expect(b.examples.state.get().deleting).toEqual({});
    expect(b.examples.state.get().saved[id]).toBeNull();
    expect(b.examples.state.get().note).toBeUndefined();
  });

  // Review 1 L4 of #2197: the double let two Deletes of one key hold at once, which the Web Lock it stands for never does.
  it('the store double holds one Delete of a key at a time', async () => {
    const deletes = new HeldDeletes<string>();
    let release = () => {};
    deletes.gate = new Promise<void>((resolve) => (release = resolve));
    const holding: string[] = [];
    const one = deletes.run('pdbaa', () => holding.push('one'), () => undefined);
    const two = deletes.run('pdbaa', () => holding.push('two'), () => undefined);
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(holding).toEqual(['one']);
    deletes.gate = undefined;
    release();
    await Promise.all([one, two]);
    expect(holding).toEqual(['one', 'two']);
  });

  // Review r3 L2 of #2023: the copy in the state is the one before a Delete until the store answers, so the line needs to
  // know that a Delete runs (it said "Opening the saved copy…" of the copy being removed, and offered Save and Delete).
  it('marks a set as deleting from the Delete until the store answers, also for a load pressed meanwhile', async () => {
    let release = () => {};
    const held = new Promise<void>((resolve) => (release = resolve));
    const { examples, settle } = setup({
      wrapStore: (store) => ({
        readExample: (id, url) => store.readExample(id, url),
        saveExample: (copy, data) => store.saveExample(copy, data),
        deleteExample: async (id) => {
          await held;
          return store.deleteExample(id);
        },
      }),
    });
    examples.load('refseq-16s-bacteria');
    await settle();
    const deletion = examples.delete('refseq-16s-bacteria');
    expect(examples.state.get().deleting).toEqual({ 'refseq-16s-bacteria': true });
    examples.load('refseq-16s-bacteria');
    await new Promise((resolve) => setTimeout(resolve, 0));
    // The load waits for the Delete with the copy of before still in the state: the mark is what tells them apart.
    expect(examples.state.get().load?.progress).toEqual({ state: 'reading' });
    expect(examples.state.get().saved['refseq-16s-bacteria']).toMatchObject({ bytes: SET_16S.length });
    expect(examples.state.get().deleting).toEqual({ 'refseq-16s-bacteria': true });
    release();
    await deletion;
    expect(examples.state.get().deleting).toEqual({});
    await settle();
    expect(examples.state.get().saved['refseq-16s-bacteria']).toMatchObject({ bytes: SET_16S.length });
  });

  it('a Delete that fails ends the mark in the change that tells why; pressed again, the note goes in the change that marks it', async () => {
    const { examples, store, settle } = setup();
    examples.load('refseq-16s-bacteria');
    await settle();
    store.deleteExample = async () => {
      throw new Error('the entry is held');
    };
    const seen: Array<Pick<ExamplesState, 'deleting' | 'note'>> = [];
    examples.state.subscribe(({ deleting, note }) => seen.push({ deleting, ...(note === undefined ? {} : { note }) }));
    await examples.delete('refseq-16s-bacteria');
    const text = 'The saved copy could not be removed: the entry is held';
    expect(seen).toEqual([{ deleting: { 'refseq-16s-bacteria': true } }, { deleting: {}, note: { id: 'refseq-16s-bacteria', text } }]);
    expect(examples.state.get().saved['refseq-16s-bacteria']).toMatchObject({ bytes: SET_16S.length });
    // "Deleting the saved copy…" never stands beside the note of the Delete before (round 4 of #2023).
    seen.length = 0;
    await examples.delete('refseq-16s-bacteria');
    expect(seen).toEqual([{ deleting: { 'refseq-16s-bacteria': true } }, { deleting: {}, note: { id: 'refseq-16s-bacteria', text } }]);
  });

  // Review r4 nit 1 of #2023: a Delete pressed again waits for the one before; only the last tells why it failed, in the
  // change that ends the mark. The earlier one's note stood beside "Deleting the saved copy…" of the later one.
  it('a Delete that fails while a later Delete of the set waits tells nothing; the later one tells its own', async () => {
    const { examples, store, settle } = setup();
    examples.load('refseq-16s-bacteria');
    await settle();
    let release = () => {};
    const held = new Promise<void>((resolve) => (release = resolve));
    let calls = 0;
    store.deleteExample = async () => {
      calls += 1;
      if (calls > 1) await held;
      throw new Error(`the entry is held (${calls})`);
    };
    const seen: Array<{ readonly deleting: boolean; readonly note: string | undefined }> = [];
    examples.state.subscribe(({ deleting, note }) =>
      seen.push({ deleting: deleting['refseq-16s-bacteria'] === true, note: note?.id === 'refseq-16s-bacteria' ? note.text : undefined }),
    );
    const first = examples.delete('refseq-16s-bacteria');
    const second = examples.delete('refseq-16s-bacteria');
    await first;
    expect(examples.state.get().deleting).toEqual({ 'refseq-16s-bacteria': true });
    expect(examples.state.get().note).toBeUndefined();
    release();
    await second;
    expect(seen.filter((state) => state.deleting && state.note !== undefined)).toEqual([]);
    expect(seen[seen.length - 1]).toEqual({ deleting: false, note: 'The saved copy could not be removed: the entry is held (2)' });
    expect(examples.state.get().saved['refseq-16s-bacteria']).toMatchObject({ bytes: SET_16S.length });
  });

  it('Delete removes the saved copy and the subject source made from it', async () => {
    const { draft, examples, store, settle } = setup();
    examples.load('refseq-16s-bacteria');
    await settle();
    draft.addFiles('subject', [new File(['>s\nACGT\n'], 'mine.fa')]);
    await settle();
    await examples.delete('refseq-16s-bacteria');
    expect(store.copies.size).toBe(0);
    expect(examples.state.get().saved['refseq-16s-bacteria']).toBeNull();
    expect(draft.state.get().subject.sources.map((s) => s.name)).toEqual(['mine.fa']);
  });
});

describe('The small examples, which are part of the site', () => {
  const NULL_COPIES = { 'refseq-16s-bacteria': null, 'refseq-its-fungi': null };

  it('come first in every mode, with the number of their sequences, and name every record in the help', () => {
    for (const { id: mode } of PROGRAMS) {
      const [first, ...rest] = examplesFor(mode);
      expect(first?.kind, mode).toBe('bundled');
      expect(rest.map((set) => set.kind), mode).not.toContain('bundled');
      if (first?.kind !== 'bundled') continue;
      const ids = [...SMALL_EXAMPLES[first.id].matchAll(/^>(\S+)/gm)].map((match) => match[1]!);
      expect(ids.length, mode).toBe(first.sequences);
      for (const id of ids) expect(first.provenance, mode).toContain(id.startsWith('sp|') ? id.split('|')[1]! : id.split(':')[0]!);
    }
  });

  it('load the query and the subject set without a request, keep no copy, and are named without "Example" when they load', async () => {
    const { draft, examples, downloader, store, settle } = setup();
    examples.refresh();
    examples.load('small-16s');
    await settle();
    const state = draft.state.get();
    expect(state.query.paste).toBe(exampleQuery(exampleById('small-16s'), 'blastn'));
    expect(state.subject.sources.map((s) => [s.name, s.example, s.status, s.base?.records.count])).toEqual([
      ['16S_rRNA.fasta', 'small-16s', 'ready', 6],
    ]);
    expect(downloader.requests).toEqual([]);
    expect(store.copies.size).toBe(0);
    expect(examples.state.get()).toEqual({ saved: NULL_COPIES, deleting: {}, loaded: { id: 'small-16s', count: 1 } });
    expect(exampleName(exampleById('small-16s'))).toBe('Small example');
    expect(exampleName(SIXTEEN_S)).toBe('Example 16S rRNA (bacteria)');
  });

  it('say so when their module could not be loaded, leave the draft as it was, and load when pressed again', async () => {
    let broken = true;
    const { draft, examples, settle } = setup({
      bundled: () => (broken ? Promise.reject(new TypeError('Failed to fetch')) : Promise.resolve(SMALL_EXAMPLES)),
    });
    draft.setPaste('query', '>old\nACGT\n');
    examples.load('small-16s');
    await settle();
    const { load } = examples.state.get();
    expect(load?.id).toBe('small-16s');
    if (load?.progress.state !== 'failed') throw new Error('the load did not fail');
    const says = 'The small example could not be loaded. Press Small example again. If that does not help, reload the page';
    expect(failedSentence(load.progress, { resultsHeld: false, candidatesHeld: false })).toBe(`${says}.`);
    expect(failedSentence(load.progress, { resultsHeld: true, candidatesHeld: false })).toBe(`${says}; the results of this session are then lost.`);
    expect(draft.state.get().query.paste).toBe('>old\nACGT\n');
    expect(draft.state.get().subject.sources).toEqual([]);
    broken = false;
    examples.load('small-16s');
    await settle();
    expect(examples.state.get().load).toBeUndefined();
    expect(draft.state.get().subject.sources.map((source) => source.name)).toEqual(['16S_rRNA.fasta']);
  });

  it('put nothing in the inputs after Cancel, while their module loads', async () => {
    let arrive: () => void = () => undefined;
    const { draft, examples, settle } = setup({
      bundled: () => new Promise((resolve) => (arrive = () => resolve(SMALL_EXAMPLES))),
    });
    draft.setPaste('query', '>old\nACGT\n');
    examples.load('small-16s');
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(examples.state.get().load).toEqual({ id: 'small-16s', progress: { state: 'asking' } });
    examples.cancel();
    arrive();
    await settle();
    expect(draft.state.get().query.paste).toBe('>old\nACGT\n');
    expect(draft.state.get().subject.sources).toEqual([]);
    expect(examples.state.get().load).toBeUndefined();
    expect(examples.state.get().loaded).toBeUndefined();
  });

  it('end at a mode that has no button for them, while their module loads', async () => {
    let arrive: () => void = () => undefined;
    const { draft, examples, settle } = setup({
      bundled: () => new Promise((resolve) => (arrive = () => resolve(SMALL_EXAMPLES))),
    });
    examples.load('small-16s');
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(examples.state.get().load).toEqual({ id: 'small-16s', progress: { state: 'asking' } });
    draft.setProgram('blastp');
    examples.refresh();
    expect(examples.state.get().load).toBeUndefined();
    arrive();
    await settle();
    expect(draft.state.get().subject.sources).toEqual([]);
    expect(examples.state.get().loaded).toBeUndefined();
  });
});

describe('Example copies outside the browser (line WF-3)', () => {
  it('writes the saved copy into the folder picked, named as the subject source, without a request', async () => {
    const saver = new FakeFileSaver(true);
    const { examples, downloader, settle } = setup({ saver });
    expect(examples.copyTo).toBe('folder');
    examples.load('refseq-16s-bacteria');
    await settle();
    examples.saveCopy('refseq-16s-bacteria');
    expect(examples.state.get().copying).toBe('refseq-16s-bacteria');
    await settle();
    expect(saver.written).toEqual([{ folder: 'Examples', fileName: 'bacteria.16SrRNA.fna', text: SET_16S }]);
    expect(examples.state.get().copying).toBeUndefined();
    expect(examples.state.get().note).toEqual({ id: 'refseq-16s-bacteria', text: 'Saved bacteria.16SrRNA.fna in Examples.' });
    expect(downloader.requests).toHaveLength(1);
    // The picker closed: nothing is written and nothing is said.
    saver.folder = undefined;
    examples.saveCopy('refseq-16s-bacteria');
    await settle();
    expect(saver.written).toHaveLength(1);
    expect(examples.state.get().note).toBeUndefined();
  });

  it('downloads the saved copy where the browser picks no folder, and says when the copy is gone', async () => {
    const saver = new FakeFileSaver(false);
    const { examples, store, settle } = setup({ saver });
    expect(examples.copyTo).toBe('download');
    examples.load('refseq-16s-bacteria');
    await settle();
    examples.saveCopy('refseq-16s-bacteria');
    await settle();
    expect(saver.downloads.map((d) => d.fileName)).toEqual(['bacteria.16SrRNA.fna']);
    expect(await saver.downloads[0]!.file.text()).toBe(SET_16S);
    expect(examples.state.get().note).toBeUndefined();
    store.copies.clear();
    examples.saveCopy('refseq-16s-bacteria');
    await settle();
    expect(saver.downloads).toHaveLength(1);
    expect(examples.state.get().note).toEqual({ id: 'refseq-16s-bacteria', text: 'Not saved: the copy in this browser is gone' });
    expect(examples.state.get().saved['refseq-16s-bacteria']).toBeNull();
  });

  it('offers nothing without a saver', () => {
    expect(setup().examples.copyTo).toBeUndefined();
  });
});

describe('BrowserFileDownloader', () => {
  const TEXT = '>a\nACGT\n'.repeat(1000);
  /**
   * The Data worker's inflation as the page sees it: the path of a source (inflate.ts) over the
   * Node double of the engine's decoders; the files it was given are recorded.
   */
  const recording = () => {
    const given: Array<[string, number | undefined]> = [];
    const inflater: WholeFileInflater = {
      inflateFile: (file, maxBytes) => {
        given.push([file.name, maxBytes]);
        return inflateFile(file, new NodeInflater(), maxBytes);
      },
    };
    return { inflater, given };
  };
  const run = async (
    respond: () => Response | Promise<Response>,
    options: { maxBytes?: number; signal?: AbortSignal; inflater?: WholeFileInflater } = {},
  ) => {
    const calls: Array<[string, RequestInit | undefined]> = [];
    const progress: DownloadProgress[] = [];
    const { inflater, given } = recording();
    const downloader = new BrowserFileDownloader({
      inflater: options.inflater ?? inflater,
      fetch: async (input, init) => {
        calls.push([String(input), init]);
        return respond();
      },
    });
    const result = await downloader.download(
      { url: 'https://ftp.ncbi.nlm.nih.gov/x.fna.gz', maxBytes: options.maxBytes ?? EXAMPLE_BYTE_LIMIT, fileName: 'x.fna' },
      (p) => progress.push(p),
      options.signal ?? new AbortController().signal,
    );
    return { result, calls, progress, given };
  };
  const text = async (result: DownloadResult) => {
    if (!result.ok) throw new Error(`expected a file, got ${JSON.stringify(result)}`);
    return result.data.text();
  };

  it("inflates a gzip body with the engine's path in the Data worker, reports the bytes against Content-Length, and sends no cookie or referrer", async () => {
    const gz = gzipSync(TEXT);
    const { result, calls, progress, given } = await run(
      () =>
        new Response(gz, {
          headers: { 'Content-Length': String(gz.length), 'Last-Modified': 'Tue, 27 Oct 2026 12:04:14 GMT' },
        }),
    );
    expect(await text(result)).toBe(TEXT);
    expect(result).toMatchObject({ ok: true, downloadedBytes: gz.length, version: '2026-10-27' });
    // The body is the set's file as its site names it.
    expect(given).toEqual([['x.fna.gz', EXAMPLE_BYTE_LIMIT]]);
    // The whole body, and then its inflation (the sixth review of line WQA's D1 and D2, 2026-11-20).
    expect(progress.slice(-2)).toEqual([
      { bytes: gz.length, total: gz.length },
      { bytes: gz.length, total: gz.length, inflating: true },
    ]);
    expect(calls[0]![1]).toMatchObject({ credentials: 'omit', referrerPolicy: 'no-referrer' });
  });

  it('says that the body is being inflated before the decoders answer', async () => {
    const gz = gzipSync(TEXT);
    const seen: DownloadProgress[] = [];
    let atInflation: DownloadProgress | undefined;
    const downloader = new BrowserFileDownloader({
      inflater: {
        inflateFile: (file, maxBytes) => {
          atInflation = seen.at(-1);
          return inflateFile(file, new NodeInflater(), maxBytes);
        },
      },
      fetch: async () => new Response(gz),
    });
    const request = { url: 'https://ftp.ncbi.nlm.nih.gov/x.fna.gz', maxBytes: EXAMPLE_BYTE_LIMIT, fileName: 'x.fna' };
    await downloader.download(request, (p) => seen.push(p), new AbortController().signal);
    expect(atInflation).toEqual({ bytes: gz.length, inflating: true });
  });

  it('keeps a body that is not gzip as it is, without the inflation, and names UniProt releases', async () => {
    const { result, progress, given } = await run(() => new Response(TEXT, { headers: { 'X-UniProt-Release': '2026_03' } }));
    expect(await text(result)).toBe(TEXT);
    expect(result).toMatchObject({ version: 'UniProt release 2026_03' });
    expect(progress.at(-1)).toEqual({ bytes: TEXT.length });
    expect(progress.some((p) => p.inflating === true)).toBe(false);
    expect(given).toEqual([]);
  });

  it('reports a status, a damaged gzip, a body too large and an unreachable site', async () => {
    expect((await run(() => new Response('Internal server error', { status: 500 }))).result).toEqual({
      ok: false,
      reason: 'refused',
      status: 500,
    });
    const gz = gzipSync(TEXT);
    const cut = (await run(() => new Response(gz.subarray(0, gz.length - 20)))).result;
    expect(cut).toMatchObject({ ok: false, reason: 'corrupt' });
    // The engine's sentence is the detail.
    const sentence = "'x.fna.gz' is named .gz but is not gzip data (incomplete deflate stream); LOSAT reads a file named .gz through gzip";
    const engine: WholeFileInflater = { inflateFile: () => Promise.reject(new Error(sentence)) };
    expect((await run(() => new Response(gz), { inflater: engine })).result).toEqual({ ok: false, reason: 'corrupt', detail: sentence });
    // Decoders that could not be loaded are no fault of the file (line WQA's sweep, D1; its review, M2).
    const missing = 'LOSAT could not download its engine file /engine/serial.wasm (network error)';
    const unloaded: WholeFileInflater = { inflateFile: () => Promise.reject(new UnavailableError(missing)) };
    expect((await run(() => new Response(gz), { inflater: unloaded })).result).toEqual({ ok: false, reason: 'unavailable', detail: missing });
    // Too large once inflated, and too large as it comes.
    expect((await run(() => new Response(gz), { maxBytes: 100 })).result).toEqual({ ok: false, reason: 'too-large' });
    const large = await run(() => new Response(TEXT), { maxBytes: 100 });
    expect(large.result).toEqual({ ok: false, reason: 'too-large' });
    expect(large.given).toEqual([]);
    const away = await run(() => Promise.reject(new TypeError('Failed to fetch')));
    expect(away.result).toEqual({ ok: false, reason: 'unreachable', detail: 'Failed to fetch' });
    const broken = new ReadableStream<Uint8Array>({
      start(controller) {
        controller.enqueue(gz.subarray(0, 100));
        controller.error(new TypeError('network error'));
      },
    });
    expect((await run(() => new Response(broken))).result).toEqual({ ok: false, reason: 'unreachable', detail: 'network error' });
  });

  it('rejects when the user cancels, during the download or during the inflation', async () => {
    const controller = new AbortController();
    const body = new ReadableStream<Uint8Array>({
      start(stream) {
        stream.enqueue(new TextEncoder().encode('>a\n'));
      },
    });
    const pending = run(
      () => {
        setTimeout(() => controller.abort(new DOMException('cancelled', 'AbortError')), 0);
        return new Response(body);
      },
      { signal: controller.signal },
    );
    await expect(pending).rejects.toThrow('cancelled');
    const later = new AbortController();
    const slow: WholeFileInflater = {
      inflateFile: async (file, maxBytes) => {
        later.abort(new DOMException('cancelled while inflating', 'AbortError'));
        return inflateFile(file, new NodeInflater(), maxBytes);
      },
    };
    await expect(run(() => new Response(gzipSync(TEXT)), { signal: later.signal, inflater: slow })).rejects.toThrow('cancelled while inflating');
  });
});
