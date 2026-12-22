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
  cliError,
  DATABASE_OPTIONS,
  databaseArgvProblems,
  databaseNames,
  failureWordsProblem,
  filesUnder,
  nativeChecksOf,
  RUN_FOLDER,
  runFileProblems,
  saveWalkFile,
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

  it("compares the warnings and the run's files of the run's own command only, not of the other formats' commands", () => {
    // NCBI writes another strategy (and other warnings) for another -outfmt with -num_descriptions.
    expect(nativeChecksOf('0', '0')).toEqual({ warnings: true, runFiles: true });
    expect(nativeChecksOf('6', '0')).toEqual({ warnings: false, runFiles: false });
    expect(nativeChecksOf('0', '7')).toEqual({ warnings: false, runFiles: false });
  });

  it("finds a run's file where the CLI, run in its folder, writes it", () => {
    expect(RUN_FOLDER).toBe('run');
    expect(writtenPath('walk.log')).toBe('run/walk.log');
    expect(writtenPath('../walk.log')).toBe('walk.log');
    expect(writtenPath('./out/s.asn')).toBe('run/out/s.asn');
    expect(writtenPath('/abs/walk.log')).toBe('/abs/walk.log');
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

  it("reads the CLI's error from its standard error: the last line, without Error:, its spaces collapsed", () => {
    // LOSAT's engine and NCBI end an argument error with two Error: lines.
    expect(cliError('USAGE\n  blastn ...\nError: Unknown argument: "-help"\nError:  (CArgException::eInvalidArg) Unknown argument: "-help"\n')).toBe(
      '(CArgException::eInvalidArg) Unknown argument: "-help"',
    );
    expect(cliError('Warning: [blastn] Examining 5 or more matches is recommended\nBLAST query/options error: Database   not found\n\n')).toBe('BLAST query/options error: Database not found');
    expect(cliError('')).toBe('');
  });

  it("checks a page's failure against the CLI's: the warnings shown start its standard error, and the message carries its error", () => {
    const stderr = 'Warning: [blastn] w1\nError:  The -taxids command line option requires\n  additional data files.\n';
    expect(failureWordsProblem('The run failed: additional data files.', 'Warning: [blastn] w1\n', stderr)).toBeUndefined();
    // A message that is not the CLI's error, as a page that fails for a reason of its own says (9ab9a8fca4 compared only the exit status).
    expect(failureWordsProblem('The run failed: the file was not mounted', 'Warning: [blastn] w1\n', stderr)).toContain("the CLI's error is \"additional data files.\"");
    expect(failureWordsProblem('additional data files.', 'Warning: [blastn] w2\n', stderr)).toContain('are not the start of the CLI');
    expect(failureWordsProblem('anything', 'Warning: [blastn] w1\n', 'Warning: [blastn] w1\n')).toContain('the CLI writes no error after the warnings shown');
    // A refusal shows no warnings; the error's spaces and line ends count as one space on both sides.
    expect(failureWordsProblem('Unknown argument:\n  "-help"', '', 'Error:  Unknown argument:   "-help"\n')).toBeUndefined();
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
