// The pure parts of the random walk (tests/e2e/random-walk.spec.ts): its plan covers what it
// says, its shrinking finds a minimal reproduction within its budget, its model of the inputs
// joins records as the data layer does, its inputs have hits in every mode, and its oracle
// (walk/oracle.ts) compares what the page says with what the native CLI does.
import { mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { alphabetOf, makeFixtures, pickFor, XSS_PAYLOAD } from '../e2e/walk/fixtures';
import {
  emptyModel,
  expectedInputs,
  includedBytes,
  joinedBytes,
  parseShellWords,
  recordRanges,
  withFiles,
  withIncluded,
  withMode,
  withPaste,
  type ModelSource,
} from '../e2e/walk/model';
import {
  ARCHIVE,
  archiveCommand,
  cliError,
  DATABASE_OPTIONS,
  databaseArgvProblems,
  databaseNames,
  expectedWarnings,
  failedInputName,
  failedRunCommand,
  failedRunInputs,
  failedRunMessages,
  failureWordsProblem,
  filesUnder,
  firstDifference,
  inputRefusal,
  isReaderLineError,
  linesOf,
  loggedPath,
  nativeChecksOf,
  PRINTED,
  printedInputs,
  printedRuns,
  refusalWordsProblem,
  RUN_FOLDER,
  runFileProblems,
  saveWalkFile,
  warningsDifference,
  warningsOrder,
  writtenPath,
} from '../e2e/walk/oracle';
import { BARRIER_KINDS, coverageOf, coverageTargets, createRandom, FULL_ONLY_KINDS, OPENING, planWalk, PR_KINDS, PR_SEED, stepCount, WALK_KINDS } from '../e2e/walk/plan';
import { pairPhaseBudget, shrinkWalk } from '../e2e/walk/shrink';
import { shellWords } from '../../src/domain/argv';

describe('walk plan', () => {
  it('covers every kind and every ordered pair at the pull-request level, in a few walks', () => {
    const plan = planWalk(PR_SEED, { level: 'pr' });
    expect(coverageOf(plan, 'pr').missing).toEqual([]);
    expect(plan.walks.length).toBeLessThanOrEqual(3);
    expect(stepCount(plan)).toBeLessThanOrEqual(90);
  });

  it('covers every ordered pair as adjacent steps at the full level', () => {
    const plan = planWalk(PR_SEED, { level: 'full' });
    expect(coverageOf(plan, 'full').missing).toEqual([]);
    expect(coverageTargets('full').adjacent!.size).toBe(WALK_KINDS.length ** 2);
  });

  it('keeps the full-only kinds out of the pull-request walk, and the full walk draws every kind', () => {
    const drawn = (level: 'pr' | 'full') => new Set(planWalk(PR_SEED, { level }).walks.flatMap(({ steps }) => steps.map(({ kind }) => kind)));
    expect([...drawn('pr')].sort()).toEqual([...PR_KINDS].sort());
    expect([...drawn('full')].sort()).toEqual([...WALK_KINDS].sort());
    expect(FULL_ONLY_KINDS.length).toBeGreaterThan(0);
    expect(coverageTargets('pr').sequence!.size).toBe(PR_KINDS.length ** 2);
  });

  it('covers every target with other seeds too (web-walk.yml walks a new seed each night)', () => {
    for (const seed of [0, 123456789, 2147483647]) {
      for (const level of ['pr', 'full'] as const) expect(coverageOf(planWalk(seed, { level }), level).missing, `seed ${seed}, ${level}`).toEqual([]);
    }
  });

  it('starts every walk by running the inputs it starts with', () => {
    for (const level of ['pr', 'full'] as const) for (const walk of planWalk(PR_SEED, { level }).walks) expect(walk.steps[0]!.kind).toBe(OPENING);
  });

  it('is the same for the same seed, and differs for another', () => {
    expect(planWalk(7, { level: 'pr' })).toEqual(planWalk(7, { level: 'pr' }));
    expect(planWalk(7, { level: 'pr' })).not.toEqual(planWalk(8, { level: 'pr' }));
  });

  it('counts no pair across a barrier', () => {
    const [barrier] = BARRIER_KINDS;
    const plan = { walks: [{ steps: [{ kind: 'mode' as const }, { kind: barrier! }, { kind: 'run' as const }] }] };
    const { missing } = coverageOf(plan, 'pr');
    expect(missing).toContain('sequence mode>run');
    expect(missing).not.toContain(`sequence mode>${barrier}`);
    expect(missing).not.toContain(`sequence ${barrier}>run`);
  });

  it('draws numbers in [0, 1) from a seed', () => {
    const a = createRandom(1);
    const b = createRandom(1);
    const draws = Array.from({ length: 1000 }, () => a.next());
    expect(draws).toEqual(Array.from({ length: 1000 }, () => b.next()));
    expect(Math.min(...draws)).toBeGreaterThanOrEqual(0);
    expect(Math.max(...draws)).toBeLessThan(1);
  });
});

describe('walk shrink', () => {
  /** A predicate that reproduces when every step of `needed` is in the candidate, and counts its calls. */
  const needs = (needed: readonly number[]) => {
    const calls: number[][] = [];
    return {
      calls,
      reproduces: async (indices: readonly number[]) => {
        calls.push([...indices]);
        return needed.every((index) => indices.includes(index));
      },
    };
  };
  const prefix = [...Array(20).keys()];

  it('finds the failing step alone', async () => {
    const { reproduces, calls } = needs([20]);
    const result = await shrinkWalk({ prefix, failing: 20, budget: 10, reproduces });
    expect(result).toEqual({ indices: [20], replays: 1, finished: true, confirmed: true });
    expect(calls).toEqual([[20]]);
  });

  it('finds a pair, nearest step first', async () => {
    const { reproduces } = needs([17, 20]);
    const result = await shrinkWalk({ prefix, failing: 20, budget: 10, reproduces });
    expect(result.indices).toEqual([17, 20]);
    expect(result.replays).toBe(4);
  });

  it('finds three steps with ddmin after the pairs', async () => {
    const { reproduces } = needs([2, 9, 20]);
    const result = await shrinkWalk({ prefix, failing: 20, budget: 60, reproduces });
    expect(result.indices).toEqual([2, 9, 20]);
    expect(result.confirmed).toBe(true);
  });

  it('stops at its budget with the shortest reproduction found', async () => {
    const { reproduces, calls } = needs([2, 9, 20]);
    const result = await shrinkWalk({ prefix, failing: 20, budget: 6, reproduces });
    expect(calls.length).toBe(6);
    expect(result.finished).toBe(false);
    expect(result.indices.at(-1)).toBe(20);
    expect(pairPhaseBudget(6)).toBe(3);
  });

  it('starts no replay after its deadline', async () => {
    const { reproduces, calls } = needs([2, 9, 20]);
    const result = await shrinkWalk({ prefix, failing: 20, budget: 60, reproduces, deadline: Date.now() - 1 });
    expect(calls.length).toBe(0);
    expect(result).toEqual({ indices: [...prefix, 20], replays: 0, finished: false, confirmed: false });
  });

  it('keeps the whole walk when nothing smaller reproduces', async () => {
    const result = await shrinkWalk({ prefix: [0, 1, 2], failing: 3, budget: 20, reproduces: async (indices) => indices.length === 4 });
    expect(result.indices).toEqual([0, 1, 2, 3]);
    expect(result.confirmed).toBe(false);
  });
});

describe('walk model', () => {
  const text = (value: string) => new TextEncoder().encode(value);
  const decode = (bytes: Uint8Array) => new TextDecoder().decode(bytes);

  it('cuts records from one ">" at a line start to the next', () => {
    const bytes = text('>a x>y\nAC\n>b\nGT\n>c\nTT');
    expect(recordRanges(bytes)).toEqual([
      [0, 10],
      [10, 16],
      [16, 21],
    ]);
  });

  it('searches the included records, and joins inputs with a line end where one has none', () => {
    const source = (value: string, excluded: number[] = []): ModelSource => ({ origin: 'file', name: 'f', bytes: text(value), excluded: new Set(excluded) });
    expect(decode(includedBytes(source('>a\nAC\n>b\nGT\n>c\nTT\n', [1])))).toBe('>a\nAC\n>c\nTT\n');
    expect(decode(joinedBytes([source('>a\nAC'), source('>b\nGT\n'), source('>c\nTT\n', [0]), source('>d\nCC\n')]))).toBe('>a\nAC\n>b\nGT\n>d\nCC\n');
    // Pure-CR streams keep CR separators (matching data-service.ts assembleRunInput, D17).
    expect(decode(joinedBytes([source('>a\rAC'), source('>b\rGT\r')]))).toBe('>a\rAC\r>b\rGT\r');
    expect(decode(joinedBytes([source('>a\rAC\r'), source('>b\nGT\n')]))).toBe('>a\rAC\r>b\nGT\n');
    expect(decode(joinedBytes([source('>a\nAC\r'), source('>b\nGT\n')]))).toBe('>a\nAC\r\n>b\nGT\n');
  });

  it('names the inputs that the user gave, and leaves the made ones (pasted text, several together) to the run\'s own name', () => {
    let model = withPaste(emptyModel(), 'query', '>q\nAC\n');
    expect(expectedInputs(model.query, [0]).map((input) => input.name)).toEqual([undefined]);
    model = withFiles(model, 'query', [{ name: 'a.fa', bytes: text('>a\nGG\n') }]);
    expect(expectedInputs(model.query, [0, 1]).map((input) => input.name)).toEqual([undefined]);
    expect(expectedInputs(model.query, [1]).map((input) => input.name)).toEqual(['a.fa']);
    model = withMode(model, 'query', 'separate');
    expect(expectedInputs(model.query, [0, 1]).map((input) => input.name)).toEqual([undefined, 'a.fa']);
    // Apart, an input whose records are all left out is no run of its own.
    const apart = withIncluded(model, 'query', 1, 0, false);
    expect(expectedInputs(apart.query, [0, 1]).map((input) => input.name)).toEqual([undefined]);
    expect(expectedInputs(withMode(apart, 'query', 'combined').query, [0, 1]).map((input) => input.name)).toEqual([undefined]);
    model = withIncluded(withPaste(model, 'query', '>q\nAC\n>r\nGT\n'), 'query', 0, 0, false);
    expect(decode(expectedInputs(model.query, [0])[0]!.bytes)).toBe('>r\nGT\n');
    expect(withPaste(model, 'query', '').query.sources.map((source) => source.name)).toEqual(['a.fa']);
  });

  // Line WQA's D22, review round 3 (M1): the model says which inputs are the user's files and which the page makes.
  it('marks an input as made (pasted, several, or with records left out) or as the user\'s file as given', () => {
    let model = withFiles(emptyModel(), 'query', [{ name: 'a.fa', bytes: text('>a\nAC\n>b\nGT\n') }]);
    expect(expectedInputs(model.query, [0]).map(({ name, made }) => ({ name, made }))).toEqual([{ name: 'a.fa', made: false }]);
    const left = withIncluded(model, 'query', 0, 1, false);
    // The run names the file of the records (the walk builds the name from its own record of the run): the model gives none.
    expect(expectedInputs(left.query, [0]).map(({ name, made, from }) => ({ name, made, from }))).toEqual([
      { name: undefined, made: true, from: { file: 'a.fa', leftOutIds: ['b'], included: 1, total: 2 } },
    ]);
    // Included again: the user's file.
    expect(expectedInputs(withIncluded(left, 'query', 0, 1, true).query, [0])[0]!.made).toBe(false);
    model = withPaste(model, 'query', '>q\nAC\n');
    expect(expectedInputs(model.query, [0, 1]).map(({ made }) => made)).toEqual([true]);
    expect(expectedInputs(withMode(model, 'query', 'separate').query, [0, 1]).map(({ name, made }) => ({ name, made }))).toEqual([
      { name: undefined, made: true },
      { name: 'a.fa', made: false },
    ]);
  });

  it('reads a pasted text as its text box gives it: line ends as LF', () => {
    const model = withPaste(emptyModel(), 'query', '>q\r\nAC\r\nGT\r>r\nTT\n');
    expect(decode(model.query.sources[0]!.bytes)).toBe('>q\nAC\nGT\n>r\nTT\n');
  });

  it('reads back the words that the page quotes', () => {
    const words = ['losat', 'blastn', '-query', "it's.faa", '-outfmt', '6 qseqid sseqid', '-subject', '<svg onload="x">.fa', 'a\\b'];
    expect(parseShellWords(shellWords(words))).toEqual(words);
  });
});

describe('walk fixtures', () => {
  const fixtures = makeFixtures(PR_SEED);

  it('has texts and files of both alphabets, and a defline that carries a script', () => {
    for (const alphabet of ['nucleotide', 'protein'] as const) {
      expect(fixtures.texts.some((item) => item.alphabet === alphabet)).toBe(true);
      expect(fixtures.files.some((item) => item.alphabet === alphabet)).toBe(true);
    }
    expect(fixtures.texts.some((item) => item.text.includes(XSS_PAYLOAD))).toBe(true);
    expect(makeFixtures(PR_SEED)).toEqual(fixtures);
  });

  it('writes nucleotide records in ACGT and proteins without stops', () => {
    for (const item of [...fixtures.texts, ...fixtures.files]) {
      const sequence = item.text
        .split('\n')
        .filter((line) => !line.startsWith('>'))
        .join('')
        .toUpperCase();
      expect(sequence).toMatch(item.alphabet === 'nucleotide' ? /^[ACGT]+$/ : /^[ACDEFGHIKLMNPQRSTVWY]+$/);
    }
  });

  it('picks the mode alphabet for a low draw, another or an odd text for a high one', () => {
    expect(alphabetOf('blastx', 'query')).toBe('nucleotide');
    expect(alphabetOf('blastx', 'subject')).toBe('protein');
    expect(alphabetOf('psiblast', 'query')).toBe('protein');
    expect(alphabetOf('psiblast', 'subject')).toBe('protein');
    expect(pickFor(fixtures.texts, fixtures.odd, 'protein', 0.1, 0.5).alphabet).toBe('protein');
    expect(pickFor(fixtures.texts, fixtures.odd, 'protein', 0.75, 0.5).alphabet).toBe('nucleotide');
    expect(fixtures.odd).toContain(pickFor(fixtures.texts, fixtures.odd, 'protein', 0.9, 0.5));
  });
});

describe('walk oracle', () => {
  const folders: string[] = [];
  const folder = (): string => {
    const made = mkdtempSync(join(tmpdir(), 'losat-walk-oracle-'));
    folders.push(made);
    return made;
  };
  afterEach(() => {
    for (const made of folders.splice(0)) rmSync(made, { recursive: true, force: true });
  });
  const bytes = (text: string): Buffer => Buffer.from(text, 'utf8');

  it("compares the run's files of the run's own command only, not of the other formats' commands", () => {
    // NCBI writes another strategy for another -outfmt with -num_descriptions.
    expect(nativeChecksOf('0', '0')).toEqual({ runFiles: true });
    expect(nativeChecksOf('6', '0')).toEqual({ runFiles: false });
    expect(nativeChecksOf('0', '7')).toEqual({ runFiles: false });
  });

  it('splits a text into its lines, each with its line end, and loses nothing', () => {
    expect(linesOf('')).toEqual([]);
    expect(linesOf('a\n\nb\n')).toEqual(['a\n', '\n', 'b\n']);
    expect(linesOf('a\nb')).toEqual(['a\n', 'b']);
    for (const text of ['', '\n', 'x', 'a\n\nb', 'W \nE\n']) expect(linesOf(text).join('')).toBe(text);
  });

  it("gives the archive's command: the run's own command with -outfmt 11 in place of its -outfmt, none for an own -outfmt 11", () => {
    expect(ARCHIVE).toBe('11');
    expect(archiveCommand(['losat', 'blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '0'])).toEqual(['losat', 'blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '11']);
    expect(archiveCommand(['losat', 'psiblast', '-query', 'q.fa', '-num_iterations', '2'])).toEqual(['losat', 'psiblast', '-query', 'q.fa', '-num_iterations', '2', '-outfmt', '11']);
    expect(archiveCommand(['losat', 'blastp', '-outfmt', '6 qseqid sseqid pident', '-evalue', '1e-3'])).toEqual(['losat', 'blastp', '-evalue', '1e-3', '-outfmt', '11']);
    expect(archiveCommand(['losat', 'blastp', '-outfmt=10', '-subject', 's.fa'])).toEqual(['losat', 'blastp', '-subject', 's.fa', '-outfmt', '11']);
    expect(archiveCommand(['BLASTDB=/d', 'losat', 'blastn', '-db', 'nuc4', '-outfmt', '7'])).toEqual(['BLASTDB=/d', 'losat', 'blastn', '-db', 'nuc4', '-outfmt', '11']);
    expect(archiveCommand(['losat', 'blastn', '-outfmt', '11'])).toBeUndefined();
  });

  it('orders the outputs that add to the warnings as ABI v2 §5 stream 3 does: 6, 7, custom, the archive, then 0', () => {
    const all = ['0', '6', '7', ARCHIVE];
    expect(warningsOrder(all, '0', ['losat', 'blastn', '-outfmt', '0'])).toEqual(['6', '7', ARCHIVE]);
    expect(warningsOrder(all, '6', ['losat', 'blastn', '-outfmt', '6'])).toEqual(['7', ARCHIVE, '0']);
    expect(warningsOrder([...all, 'custom'], 'custom', ['losat', 'blastn', '-outfmt', '10'])).toEqual(['6', '7', ARCHIVE, '0']);
    expect(warningsOrder([...all, 'custom'], 'custom', ['losat', 'blastn', '-outfmt', '7 std qlen slen'])).toEqual(['6', '7', ARCHIVE, '0']);
    expect(warningsOrder(['0', '6', '7'], '0', ['losat', 'blastn', '-outfmt', '11'])).toEqual(['6', '7']);
    // Formats 1 to 4 would need the run's count of searches (§7), which the walk does not draw.
    expect(() => warningsOrder([...all, 'custom'], 'custom', ['losat', 'blastn', '-outfmt', '3'])).toThrow('1 to 4');
  });

  // T-WALK1 (ad-WQA-76), runs 50959379660 and 50959471694: every failure of the first two full walks was the old check, the own
  // command's standard error alone, against the page's warnings, which add the archive's messages (the runs' artifacts).
  const W = 'Warning: [psiblast] Query_1 pq1 protein: Composition-based score adjustment conditioned on sequence properties and unconditional composition-based score adjustment is not supported with PSSMs, resetting to default value of standard composition-based statistics \n';
  const EMPTY = 'LOSAT engine error: Empty reference for the search database.\n';
  const TITLE = 'nq4 unrelated 配列 é\n';
  const BAD_CHARS = [...Buffer.from('配列é', 'utf8')]
    .map((byte) => `Error: (803.7) [blastn] Blast4-archive.request.body.queue-search.queries.bioseq-set.seq-set.E.seq.descr.E.title\nBad char [0x${byte.toString(16).toUpperCase()}] in string at line 77\n${TITLE}`)
    .join('');

  it("composes the warnings of psiblast -subject at rounds 2 and 3: the own command's, then the error of the archive, which fails alone", () => {
    const page = W + EMPTY;
    const own = { stderr: W, messages: W };
    // The archive's run writes its error after the warning or alone; the tabular outputs write the warning again.
    for (const archive of [W + EMPTY, EMPTY]) expect(expectedWarnings(own, [W, W, archive])).toBe(page);
    // The old check: the own command's standard error alone.
    expect(expectedWarnings(own, [])).not.toBe(page);
  });

  it("composes the warnings of blastn with the é title: the archive writer's Bad char post of each byte, each with the title", () => {
    expect(Buffer.byteLength(BAD_CHARS, 'utf8')).toBe(1384);
    expect(linesOf(BAD_CHARS).filter((line) => line === TITLE)).toHaveLength(8);
    expect(expectedWarnings({ stderr: '', messages: '' }, ['', '', BAD_CHARS])).toBe(BAD_CHARS);
    expect(expectedWarnings({ stderr: '', messages: '' }, [])).toBe('');
  });

  it('adds a line that several outputs write once, and in TBLASTX with -logfile NAME counts the own messages of the file', () => {
    const handler = 'Warning: [blastn] The parameter -num_descriptions is ignored for output formats > 4 . Use -max_target_seqs to control output\n';
    const query = 'Warning: [blastn] Query_1 q1: Sequence contains no data\n';
    expect(expectedWarnings({ stderr: query, messages: query }, [handler + query, handler + query, handler + query + BAD_CHARS])).toBe(query + handler + BAD_CHARS);
    // TBLASTX writes its warnings to the file of -logfile: Run details shows only what the other outputs add.
    expect(expectedWarnings({ stderr: '', messages: query }, [handler + query, handler + query, query])).toBe(handler);
  });

  it("takes the page's choice of the copies that the text holds already, and no other text (review r17 L1)", () => {
    // psiblast -query nq4.fa -subject aa-one.fa -num_iterations 2 -out_pssm walk.pssm -out_ascii_pssm walk.ascii: every format's
    // run posts the PSSM file's title; the archive's run writes its own posts of the query's title first, and those after them.
    const pssm = BAD_CHARS.replaceAll('Blast4-archive.request.body.queue-search.queries.bioseq-set.seq-set.E.seq', 'PssmWithParameters.pssm.query.seq').replaceAll('line 77', 'line 9');
    const own = { stderr: W + pssm, messages: W + pssm };
    const others = [W + pssm, W + pssm, W + BAD_CHARS + pssm + EMPTY];
    const page = W + pssm + BAD_CHARS + EMPTY;
    expect(linesOf(pssm).filter((line) => line === TITLE)).toHaveLength(8);
    expect(expectedWarnings(own, others)).not.toBe(page);
    expect(warningsDifference(page, own, others)).toBeUndefined();
    expect(warningsDifference(expectedWarnings(own, others), own, others)).toBeUndefined();
    // Not right: a post or a title line missing, one too many, two posts in another order, a line of no run, the own text changed,
    // a line that the text holds already in the place of a missing one.
    const posts = linesOf(BAD_CHARS);
    const wrong = [
      W + pssm + posts.slice(0, -1).join('') + EMPTY,
      W + pssm + posts.slice(3).join('') + EMPTY,
      W + pssm + BAD_CHARS + TITLE + EMPTY,
      W + pssm + [...posts.slice(3, 6), ...posts.slice(0, 3), ...posts.slice(6)].join('') + EMPTY,
      W + pssm + EMPTY + BAD_CHARS,
      W + pssm + BAD_CHARS + 'Warning: other\n',
      page + EMPTY,
      pssm + W + BAD_CHARS + EMPTY,
      W + pssm,
      W + pssm + W + posts.slice(0, -1).join('') + EMPTY,
      '',
    ];
    for (const [at, text] of wrong.entries()) expect(warningsDifference(text, own, others), `wrong text ${at}`).toBeDefined();
  });

  it('says where the warnings first differ, with both lines whole (no cut at 200 characters)', () => {
    expect(firstDifference(W + EMPTY, W + EMPTY)).toBeUndefined();
    const said = firstDifference(W + EMPTY, W)!;
    expect(said).toContain(`line 2 of the page's 2 is ${JSON.stringify(EMPTY)}`);
    expect(said).toContain("line 2 of the CLI's 1 is nothing (the text ends)");
    const longer = firstDifference(W, W.replace('standard', 'other'))!;
    expect(longer).toContain(JSON.stringify(W));
    expect(longer).toContain('line 1 of');
  });

  it("finds a run's file where the CLI, run in its folder, writes it", () => {
    expect(RUN_FOLDER).toBe('run');
    expect(writtenPath('walk.log')).toBe('run/walk.log');
    expect(writtenPath('../walk.log')).toBe('walk.log');
    expect(writtenPath('./out/s.asn')).toBe('run/out/s.asn');
    expect(writtenPath('/abs/walk.log')).toBe('/abs/walk.log');
  });

  it("reads a TBLASTX -logfile's file where the CLI writes it: `dir` for `dir/`, as the engine names it (review r3 L1)", () => {
    const tblastx = (name: string): string[] => ['losat', 'tblastx', '-query', 'q.fa', '-subject', 's.fa', '-logfile', name];
    // The walk's LOGFILES (steps.ts) with the path the CLI's file has from the run's folder; `sub/dir/walk.log` names a folder
    // that is missing: it gets its path, where the CLI makes no file (its messages go to the standard error).
    const expected: Record<string, string> = {
      'walk.log': 'run/walk.log',
      './walk.log': 'run/walk.log',
      'a b.log': 'run/a b.log',
      'sub/dir/walk.log': 'run/sub/dir/walk.log',
      'dir/': 'run/dir',
      'walk.log/': 'run/walk.log',
      '../walk.log': 'walk.log',
      "it's.log": "run/it's.log",
      '日本語.log': 'run/日本語.log',
      '-x.log': 'run/-x.log',
    };
    for (const [name, path] of Object.entries(expected)) expect(loggedPath(tblastx(name)), name).toBe(path);
    // The CLI (losat tblastx with a byte order mark query and `-logfile dir/`, rc 1, the standard error empty) writes the file
    // `dir`; 9f61cefe0b read `run/dir/`, which is no file, so the CLI's error was lost and a correct page failed `failed-words`.
    const top = folder();
    mkdirSync(join(top, 'run'));
    writeFileSync(join(top, 'run', 'dir'), 'LOSAT query error: FASTA input: Near line 1, ...\n');
    expect(readFileSync(join(top, loggedPath(tblastx('dir/'))!), 'utf8')).toBe('LOSAT query error: FASTA input: Near line 1, ...\n');
    expect(() => readFileSync(join(top, writtenPath('dir/')))).toThrow();
    // No file: NCBI's special names, a name outside the run's folder, the run's folder itself, another program, no -logfile.
    for (const name of ['-', '', '/dev/null', '/tmp/walk.log', '.']) expect(loggedPath(tblastx(name)), name).toBeUndefined();
    expect(loggedPath(['losat', 'blastn', '-query', 'q.fa', '-subject', 's.fa', '-logfile', 'walk.log'])).toBeUndefined();
    expect(loggedPath(['losat', 'tblastx', '-query', 'q.fa', '-subject', 's.fa'])).toBeUndefined();
  });

  it('lists the files under a folder with / paths, but those skipped', () => {
    const top = folder();
    mkdirSync(join(top, 'run', 'deep'), { recursive: true });
    writeFileSync(join(top, 'walk.log'), 'log');
    writeFileSync(join(top, 'run', 'query.fa'), '>q\nACGT\n');
    writeFileSync(join(top, 'run', 'deep', 'strategy.asn'), 'asn');
    expect(Object.keys(filesUnder(top)).sort()).toEqual(['run/deep/strategy.asn', 'run/query.fa', 'walk.log']);
    const found = filesUnder(top, new Set(['run/query.fa']));
    expect(Object.keys(found).sort()).toEqual(['run/deep/strategy.asn', 'walk.log']);
    expect(found['walk.log']!.toString()).toBe('log');
  });

  it("finds a run's file in both directions: offered and not written, written and not offered, and other bytes", () => {
    const written = { 'run/strategy.asn': bytes('S'), 'walk.log': bytes('L') };
    expect(runFileProblems({ 'strategy.asn': bytes('S'), '../walk.log': bytes('L') }, written)).toEqual([]);
    // The CLI writes a file that the page does not offer (9ab9a8fca4 checked only the files offered).
    const notOffered = runFileProblems({ 'strategy.asn': bytes('S') }, written);
    expect(notOffered).toHaveLength(1);
    expect(notOffered[0]).toContain('walk.log: the CLI writes it (1 bytes); the page offers no such file');
    const notWritten = runFileProblems({ 'strategy.asn': bytes('S'), '../walk.log': bytes('L'), 'pssm.asn': bytes('P') }, written);
    expect(notWritten).toEqual(['pssm.asn: the page offers it (1 bytes); the CLI writes no such file']);
    const other = runFileProblems({ 'strategy.asn': bytes('T'), '../walk.log': bytes('L') }, written);
    expect(other).toEqual(["strategy.asn: the page's 1 bytes differ from the CLI's 1"]);
    // A name of the run's folder is not a name of the folder above.
    expect(runFileProblems({ 'walk.log': bytes('L') }, { 'walk.log': bytes('L') })).toHaveLength(2);
  });

  it("names the databases of a folder's files", () => {
    const files = ['nuc5.nin', 'nuc5.nhr', 'nuc5.nsq', 'nuc5.ntf', 'na.nal', 'nab.nal', 'prot5.pin', 'prot5.psq', 'ids.txt', 'taxdb.bti'];
    expect(databaseNames(files)).toEqual(['na', 'nab', 'nuc5', 'prot5']);
    expect(databaseNames(['ids.txt'])).toEqual([]);
  });

  it("checks that a database run's argv holds the database chosen and exactly the filters and masks set", () => {
    const argv = ['blastn', '-query', 'q.fa', '-db', 'nuc5', '-taxids', '9606', '-outfmt', '0'];
    expect(databaseArgvProblems(argv, 'nuc5', [['-taxids', '9606']])).toEqual([]);
    expect(databaseArgvProblems(argv, 'nuc4', [['-taxids', '9606']])).toEqual(['-db "nuc5", not "nuc4"']);
    expect(databaseArgvProblems(['blastn', '-db', 'nuc5'], 'nuc5', [['-taxids', '9606']])).toEqual(['-taxids missing, not "9606"']);
    expect(databaseArgvProblems(argv, 'nuc5', [['-taxids', '9605']])).toEqual(['-taxids "9606", not "9605"']);
    expect(databaseArgvProblems(argv, 'nuc5', [])).toEqual(['-taxids "9606", which the step did not set']);
    expect(databaseArgvProblems(['blastn', '-query', 'q.fa'], 'nuc5', [])).toEqual(['-db null, not "nuc5"']);
    // Every filter and mask of the step is judged, set or not.
    const all = DATABASE_OPTIONS.flatMap((flag) => [flag, 'x']);
    expect(databaseArgvProblems(['-db', 'd', ...all], 'd', [])).toHaveLength(DATABASE_OPTIONS.length);
    expect(databaseArgvProblems(['-db', 'd', ...all], 'd', DATABASE_OPTIONS.map((flag) => [flag, 'x'] as const))).toEqual([]);
  });

  it("reads the CLI's error after the warnings: every line, joined, its spaces collapsed, or NCBI's last Error: post", () => {
    // LOSAT's engine and NCBI end an argument error with two Error: lines after the usage: the last post is the error.
    expect(cliError('USAGE\n  blastn ...\nError: Unknown argument: "-help"\nError:  (CArgException::eInvalidArg) Unknown argument: "-help"\n')).toBe(
      '(CArgException::eInvalidArg) Unknown argument: "-help"',
    );
    // A post goes on over lines from its Error: line.
    expect(cliError('Error:  The -taxids command line option requires\n  additional data files.\n')).toBe('The -taxids command line option requires additional data files.');
    expect(cliError('BLAST query/options error: Database   not found\n\n')).toBe('BLAST query/options error: Database not found');
    // LOSAT's options error is two lines, both of the error.
    expect(cliError('LOSAT query/options error: expect value or cutoff score must be greater than zero\nPlease refer to the LOSAT user manual.\n')).toBe(
      'LOSAT query/options error: expect value or cutoff score must be greater than zero Please refer to the LOSAT user manual.',
    );
    expect(cliError('')).toBe('');
  });

  it("checks a page's failure against the CLI's: the warnings shown start its standard error, and the message carries its error", () => {
    const stderr = 'Warning: [blastn] w1\nError:  The -taxids command line option requires\n  additional data files.\n';
    expect(failureWordsProblem('The run failed: The -taxids command line option requires additional data files.', 'Warning: [blastn] w1\n', stderr)).toBeUndefined();
    // The whole post is the error: its last line alone is not (3220bb7539 took the last line).
    expect(failureWordsProblem('The run failed: additional data files.', 'Warning: [blastn] w1\n', stderr)).toContain(
      "the CLI's error is \"The -taxids command line option requires additional data files.\"",
    );
    // A message that is not the CLI's error, as a page that fails for a reason of its own says (9ab9a8fca4 compared only the exit status).
    expect(failureWordsProblem('The run failed: the file was not mounted', 'Warning: [blastn] w1\n', stderr)).toContain("the CLI's error is \"The -taxids");
    expect(failureWordsProblem('additional data files.', 'Warning: [blastn] w2\n', stderr)).toContain('are not the start of the CLI');
    expect(failureWordsProblem('anything', 'Warning: [blastn] w1\n', 'Warning: [blastn] w1\n')).toContain('the CLI writes no error after the warnings shown');
    // A refusal shows no warnings; the error's spaces and line ends count as one space on both sides.
    expect(failureWordsProblem('Unknown argument:\n  "-help"', '', 'Error:  Unknown argument:   "-help"\n')).toBeUndefined();
  });

  it("tells two of LOSAT's options errors apart by their reason, not by the manual's line that both end with (review r2 L2)", () => {
    const cli = 'LOSAT query/options error: expect value or cutoff score must be greater than zero\nPlease refer to the LOSAT user manual.\n';
    const same = 'Run 3 failed: LOSAT query/options error: expect value or cutoff score must be greater than zero Please refer to the LOSAT user manual. The run keeps no outputs.';
    const other = 'Run 3 failed: LOSAT query/options error: a reason of the page Please refer to the LOSAT user manual. The run keeps no outputs.';
    expect(failureWordsProblem(same, '', cli)).toBeUndefined();
    expect(failureWordsProblem(other, '', cli)).toContain("the CLI's error is \"LOSAT query/options error: expect value");
    // 3220bb7539 compared the last line only, which both messages carry.
    expect(other).toContain('Please refer to the LOSAT user manual.');
    // The same for a refusal of the press (printed, logfile) and with the warnings that the page shows before a failed run's error.
    expect(refusalWordsProblem('LOSAT query/options error: a reason of the page\nPlease refer to the LOSAT user manual.', cli, true)).toContain("the CLI's error is");
    expect(failureWordsProblem(`${same}`, 'Warning: [blastp] w1\n', `Warning: [blastp] w1\n${cli}`)).toBeUndefined();
  });

  it("reads a failed TBLASTX run's error from its -logfile after the file's warnings, then the standard error (review r2 L1)", () => {
    // `losat tblastx -query bom.fa -subject s.fa -max_target_seqs 1 -logfile x.log`: rc 1, standard error empty, the file holds the
    // warning of -max_target_seqs 1 and the error (ABI v2 §5 stream 10; without -max_target_seqs, the error alone); the page shows
    // no warnings before its error (stream 3 is empty) and keeps the file.
    const reader = "LOSAT query error: FASTA input: Near line 1, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.";
    const logged = `Warning: [tblastx] Examining 5 or more matches is recommended\n${reader}\n`;
    const page = `Run 4 failed: ${reader} The run keeps the file of its -logfile, x.log.`;
    expect(failedRunMessages(logged, '')).toBe(`${reader}\n`);
    expect(failureWordsProblem(page, '', failedRunMessages(logged, ''))).toBeUndefined();
    expect(failureWordsProblem('Run 4 failed: Could not mount the query. The run keeps the file of its -logfile, x.log.', '', failedRunMessages(logged, ''))).toContain(
      "the CLI's error is",
    );
    // Before this fix the standard error alone was read: no error after the warnings shown, on a correct page.
    expect(failureWordsProblem(page, '', '')).toContain('the CLI writes no error after the warnings shown');
    // The file's warnings are not the error: read with them, the error would carry a line that the page keeps in the file.
    expect(failureWordsProblem(page, '', logged)).toContain("the CLI's error is \"Warning: [tblastx]");
    // What stays on the standard error comes first: an alias file's id list lines, which the page shows before its error.
    const idList = 'WARNING:  \f\f is not a valid seqid string.\n';
    expect(failedRunMessages(logged, idList)).toBe(`${idList}${reader}\n`);
    expect(failureWordsProblem(page, idList, failedRunMessages(logged, idList))).toBeUndefined();
    // Without a -logfile file (every other run, and LOSAT's own refusals in TBLASTX), the standard error as it is.
    expect(failedRunMessages('', `Warning: [blastp] w1\n${reader}\n`)).toBe(`Warning: [blastp] w1\n${reader}\n`);
    expect(failedRunMessages(`\nWarning: [tblastx] w1\n\n${reader}\nWarning: [tblastx] w2\n`, 'x\n')).toBe(`x\n${reader}\nWarning: [tblastx] w2\n`);
  });

  it("takes a failed run's command from what the page shows of it, and its CLI error reaches the page's message (a byte order mark run)", () => {
    // A failed run has no Run details (results.ts: phase 'unavailable'): its kept outputs' command, else its summary's Options.
    const none = { kept: '', options: undefined, database: undefined, queryFile: undefined };
    const names = { query: failedInputName(3, 'blastp', 'query'), subject: failedInputName(3, 'blastp', 'subject', 'b one.fa') };
    expect(names).toEqual({ query: 'losat-run3-blastp.query.fa', subject: 'b one.fa' });
    const words = failedRunCommand({ ...none, options: "-evalue 1e-5 -outfmt '6 qseqid sseqid'\n · group run 2 of 4 " }, 'blastp', names)!;
    expect(words).toEqual(['losat', 'blastp', '-query', 'losat-run3-blastp.query.fa', '-subject', 'b one.fa', '-evalue', '1e-5', '-outfmt', '6 qseqid sseqid']);
    expect(failedRunCommand({ ...none, options: 'defaults' }, 'blastn', names)).toEqual(['losat', 'blastn', '-query', names.query, '-subject', 'b one.fa']);
    // The kept outputs' command is the one that wrote them, as the page shows it.
    const kept = "losat blastp -query 'q 1.fa' -subject s.fa -outfmt 6";
    expect(failedRunCommand({ ...none, kept, options: 'defaults' }, 'blastp', names)).toEqual(['losat', 'blastp', '-query', 'q 1.fa', '-subject', 's.fa', '-outfmt', '6']);
    // A database (written as the argv writes its name) and a Query file come from the summary too.
    expect(failedRunCommand({ ...none, options: '-taxids 9606', database: 'my dbs/nt' }, 'blastn', names)).toEqual(['losat', 'blastn', '-query', names.query, '-db', '"my dbs/nt"', '-taxids', '9606']);
    expect(failedRunCommand({ ...none, options: 'defaults', queryFile: ' -in_pssm p.asn ', database: 'pdb' }, 'psiblast', names)).toEqual(['losat', 'psiblast', '-in_pssm', 'p.asn', '-db', 'pdb']);
    expect(failedRunCommand(none, 'blastp', names)).toBeUndefined();
    // The CLI gets the walk's bytes under the command's names (none for a database).
    const bom = Uint8Array.from([0xef, 0xbb, 0xbf, ...Buffer.from('>q1\nMKVLA\n')]);
    const subject = Uint8Array.from(Buffer.from('>s1\nMKVLA\n'));
    expect(failedRunInputs(words, { query: bom, subject })).toEqual([
      { name: 'losat-run3-blastp.query.fa', bytes: bom },
      { name: 'b one.fa', bytes: subject },
    ]);
    expect(failedRunInputs(['losat', 'blastn', '-query', 'q.fa', '-db', 'nt'], { query: bom, subject: undefined })).toEqual([{ name: 'q.fa', bytes: bom }]);
    // verifyRun's byte order mark branch then compares the page's message with the CLI's error (failedAsNative).
    const reader = "LOSAT query error: FASTA input: Near line 1, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.";
    expect(failureWordsProblem(`Run 3 failed: ${reader} The run keeps no outputs.`, '', `${reader}\n`)).toBeUndefined();
    expect(failureWordsProblem('Run 3 failed: Could not mount the query. The run keeps no outputs.', '', `${reader}\n`)).toContain("the CLI's error is");
  });

  it("judges a refusal of a printed word by the CLI's error where inputs are given, and an empty form's ask for its inputs by judgeRefusal", () => {
    expect(inputRefusal('Add the query sequences: paste them or open FASTA files.')).toEqual({ role: 'query', ask: 'add' });
    expect(inputRefusal('Add the subject sequences: paste them or open FASTA files.')).toEqual({ role: 'subject', ask: 'add' });
    expect(inputRefusal('Every subject record is excluded.')).toEqual({ role: 'subject', ask: 'excluded' });
    expect(inputRefusal('Unknown argument: "-help"')).toBeUndefined();
    // Sweep 4 (ff-walk5-runcount3.json): "blastx --help: refused: Add the query sequences: ..." on an empty form, where the CLI exits 1
    // with its usage and the argument error.
    const asked = 'Add the query sequences: paste them or open FASTA files.';
    const stderr = 'USAGE\n  blastx [-h] [-help] ...\nError:  Unknown argument: "-help"\n';
    expect(refusalWordsProblem(asked, stderr, false)).toBeUndefined();
    // Before this fix the step judged the ask by the words alone and failed on a correct page.
    expect(failureWordsProblem(asked, '', stderr)).toContain("the CLI's error is");
    // With inputs that fit the mode, the press is decided on the word: the same ask is not the CLI's error.
    expect(refusalWordsProblem(asked, stderr, true)).toContain("the CLI's error is \"Unknown argument: \\\"-help\\\"\"");
    // A refusal of the word itself is judged with inputs or without.
    expect(refusalWordsProblem('Unknown argument: "-help"', stderr, false)).toBeUndefined();
    expect(refusalWordsProblem('Unknown argument: "-help"', stderr, true)).toBeUndefined();
    expect(refusalWordsProblem('The word is not supported.', stderr, false)).toContain("the CLI's error is");
  });

  it('presses a printed word where the inputs make several searches, which still make one run (review r3 L2, S3-2)', () => {
    // 9f61cefe0b gave the step's inputs one search always (fitTexts alone): draft.ts runCount answers 1 there without asking the
    // engine whether the word prints. A share of the draws with inputs now searches two inputs of a role apart.
    const draws = createRandom(PR_SEED);
    const drawn = Array.from({ length: 2000 }, () => printedInputs(draws));
    const given = drawn.filter((inputs) => inputs.given).length;
    const apart = drawn.filter((inputs) => inputs.apart !== undefined);
    expect(given / drawn.length).toBeGreaterThan(0.25);
    expect(given / drawn.length).toBeLessThan(0.35);
    expect(apart.length / given).toBeGreaterThan(0.4);
    expect(apart.length / given).toBeLessThan(0.6);
    expect(apart.every((inputs) => inputs.given)).toBe(true);
    expect(new Set(apart.map((inputs) => inputs.apart))).toEqual(new Set(['query', 'subject']));
    // Run LOSAT says one run for a word that prints, whatever the searches; `--help` prints nothing (NCBI 2.17.0: Unknown
    // argument), so it says the searches' runs, as for any argv that searches.
    for (const word of PRINTED.filter((each) => each !== '--help')) {
      expect(printedRuns(word, 1), word).toBe(1);
      expect(printedRuns(word, 2), word).toBe(1);
    }
    expect(printedRuns('--help', 1)).toBe(1);
    expect(printedRuns('--help', 2)).toBe(2);
  });

  it("knows a byte order mark run's reader error by the page's words, which are the CLI's: FASTA input, not CFastaReader (review r3 L4)", () => {
    // The engine writes NCBI's `CFastaReader: ` as `FASTA input: ` (LOSAT/src/wording.rs), on the page and on the CLI.
    const page = "Run 3 failed: LOSAT query error: FASTA input: Near line 1, there's a line that doesn't look like plausible data, but it's not marked as defline or comment. The run keeps no outputs.";
    expect(isReaderLineError(page)).toBe(true);
    // 9f61cefe0b matched NCBI's words, which the page never shows, so a walk without the native CLI failed a correct page.
    expect(isReaderLineError(page.replace('FASTA input: ', 'CFastaReader: '))).toBe(false);
    expect(isReaderLineError('Run 3 failed: LOSAT engine error: Warning: Sequence contains no data The run keeps no outputs.')).toBe(false);
  });

  it("writes a walk's record as a file of the test's output folder, which CI uploads", () => {
    const top = folder();
    const record = { seed: 1, walk: 2, steps: [{ kind: 'start' }] };
    const path = saveWalkFile((name) => join(top, 'test-output', name), 'walk-shrunk.json', record);
    expect(path).toBe(join(top, 'test-output', 'walk-shrunk.json'));
    expect(readFileSync(path, 'utf8')).toBe(JSON.stringify(record, null, 1));
    expect(JSON.parse(readFileSync(path, 'utf8'))).toEqual(record);
  });
});
