// The files of the candidates against real searches (domain/extraction.ts, application/residues.ts and candidates.ts): the
// built serial reactor reads the inputs, searches them and reads the letters again, in Node (support/node-engine.ts). For
// every HSP of a search,
// - each sequence is the letters that the test wrote (support/fasta-writer.ts) of the interval that the HSP's coordinates in
//   outfmt 6 give, with flanks cut at the record's ends, joined, or of the whole record,
// - the letters of the HSP's own interval, turned to its strand and translated in its frame where the program translates
//   (support/genetic-code.ts), are qseq and sseq of outfmt 6 without their gaps, letter by letter.
// It needs LOSAT_WEB_REACTORS.
import { beforeAll, describe, expect, it } from 'vitest';
import type { InputRole, ProgramId } from 'losat/domain';
import type { HspRecord } from 'losat/ports';
import { findReactors } from '../../build/reactors';
import type { CandidateSource, ExtractOptions } from '../../src/application/candidates';
import type { SequenceInput } from '../../src/application/coordinator';
import { FastaWriter, randomLetters, seeded, type Lines, type ReaderKind } from './support/fasta-writer';
import { reverseComplement, translate } from './support/genetic-code';
import { engineSession } from './support/node-engine';

const LF: Lines = { width: 60, eol: '\n' };
/** Every way that a file may lay out its letters, but for a lone CR. */
const NOISY: Lines = { width: [40, 90], eol: '\r\n', noise: true };
const text = (bytes: Uint8Array) => new TextDecoder().decode(bytes);

/** The records of a file, as the test writes them: title and letters. */
type Written = ReadonlyArray<readonly [title: string | null, letters: string]>;
interface Input {
  readonly text: string;
  /** The letters of each record as the reader stores them. */
  readonly letters: readonly string[];
}
function fasta(kind: ReaderKind, records: Written, lines: Lines = LF, seed = 1): Input {
  const writer = new FastaWriter(seeded(seed), kind);
  for (const [title, letters] of records) writer.record(title, letters, lines);
  return { text: writer.toString(), letters: writer.records.map((record) => record.letters) };
}

/** `letters` with `insert` written over it from 0-based `at`. */
const planted = (letters: string, at: number, insert: string) => letters.slice(0, at) + insert + letters.slice(at + insert.length);
/** `letters` without `count` of them at `at`: a gap in the alignment with the whole. */
const without = (letters: string, at: number, count: number) => letters.slice(0, at) + letters.slice(at + count);

/** An HSP's row of outfmt 6 with these fields, for the CLI's own coordinates and aligned letters. */
const FIELDS = '6 qstart qend sstart send qframe sframe qseq sseq';
interface Row {
  readonly query: Side;
  readonly subject: Side;
}
interface Side {
  readonly start: number;
  readonly end: number;
  readonly frame: number;
  readonly aligned: string;
}
function rowOf(line: string): Row {
  const [qstart, qend, sstart, send, qframe, sframe, qseq, sseq] = line.split('\t');
  return {
    query: { start: Number(qstart), end: Number(qend), frame: Number(qframe), aligned: qseq! },
    subject: { start: Number(sstart), end: Number(send), frame: Number(sframe), aligned: sseq! },
  };
}

interface Searched {
  readonly program: ProgramId;
  readonly codes: Readonly<Record<InputRole, number>>;
  readonly letters: Readonly<Record<InputRole, readonly string[]>>;
  readonly hsps: readonly HspRecord[];
  readonly rows: readonly Row[];
  readonly sources: readonly CandidateSource[];
}

/** The sides whose letters the program translates. */
const TRANSLATED: Readonly<Record<string, readonly InputRole[]>> = { blastn: [], blastp: [], blastx: ['query'], tblastn: ['subject'], tblastx: ['query', 'subject'] };

const reactors = findReactors();

describe.skipIf(reactors === undefined)('the sequences of the HSPs of real searches', () => {
  let session: ReturnType<typeof engineSession>;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  async function search(
    program: ProgramId,
    inputs: Readonly<Record<InputRole, Input & { readonly input?: SequenceInput }>>,
    options: ReadonlyArray<readonly [string, string]> = [],
  ): Promise<Searched> {
    const given = ({ input, text }: Input & { readonly input?: SequenceInput }): SequenceInput => input ?? { text };
    const { snapshot } = await session.search({
      ...{ program, query: given(inputs.query), subject: given(inputs.subject), parameters: options },
      extra: ['-outfmt', FIELDS],
    });
    const hsps = await session.data.readHits(snapshot.runId);
    const rows = text(await session.data.readOutput(snapshot.runId, 4)).split('\n').filter((line) => line !== '').map(rowOf);
    const code = (flag: string) => Number(options.find(([option]) => option === flag)?.[1] ?? 1);
    return {
      ...{ program, hsps, rows, sources: await session.sources(snapshot.runId) },
      codes: { query: code('-query_gencode'), subject: code('-db_gencode') },
      letters: { query: inputs.query.letters, subject: inputs.subject.letters },
    };
  }

  /** The sequences of the file that `options` make of the run's HSPs. */
  async function sequences({ sources }: Pick<Searched, 'sources'>, options: ExtractOptions): Promise<ReadonlyArray<{ readonly header: string; readonly letters: string }>> {
    const made = await session.candidates.extract({ sources, ...options });
    if (!made.ok) throw new Error(made.message);
    expect(made.summary.notWritten).toEqual([]);
    const file = text(session.saved.at(-1)!.bytes);
    const records = file.split('>').slice(1).map((record) => {
      const [header, ...lines] = record.split('\n');
      return { header: header!, letters: lines.join('') };
    });
    expect(made.summary.sequences).toBe(records.length);
    return records;
  }

  /** Compares two texts, and shows only where they differ: they may be long. */
  function same(got: string, wanted: string, where: string): void {
    if (got === wanted) return;
    let at = 0;
    while (got[at] === wanted[at]) at++;
    expect.fail(`${where}: ${got.length} letters for ${wanted.length}, which differ at ${at + 1}: ${got.slice(at, at + 30)} for ${wanted.slice(at, at + 30)}`);
  }

  /** What the checks of a run saw. */
  interface Seen {
    readonly ends: Set<'left' | 'right' | 'both'>;
    readonly strands: Record<InputRole, Set<string>>;
    readonly frames: Record<InputRole, Set<number>>;
    gaps: number;
  }

  async function check(run: Searched, flanks = { left: 90, right: 150 }): Promise<Seen> {
    const { program, hsps, rows, letters, codes } = run;
    expect(hsps.length).toBeGreaterThan(0);
    expect(rows.map(({ query, subject }) => [query.start, query.end, subject.start, subject.end])).toEqual(hsps.map((hsp) => [hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end]));
    const seen: Seen = { ends: new Set(), strands: { query: new Set(), subject: new Set() }, frames: { query: new Set(), subject: new Set() }, gaps: 0 };
    for (const role of ['query', 'subject'] as const) {
      const sides = rows.map((row) => row[role]);
      const position = (i: number) => (role === 'query' ? hsps[i]!.q_idx : hsps[i]!.s_idx);
      const written = (i: number) => letters[role][position(i)]!;
      const where = (i: number) => `${program} HSP ${i} ${role}`;

      const hits = await sequences(run, { role });
      expect(hits).toHaveLength(hsps.length);
      sides.forEach(({ start, end, frame, aligned }, i) => {
        const [from, to] = [Math.min(start, end), Math.max(start, end)];
        const got = hits[i]!.letters;
        same(got, written(i).slice(from - 1, to), where(i));
        expect(hits[i]!.header).toContain(`:${from}-${to} run=`);
        expect(hits[i]!.header).toContain(` hsps=${hsps[i]!.q_idx + 1}.${hsps[i]!.rank + 1} `);
        const translated = TRANSLATED[program]!.includes(role);
        const minus = start > end;
        expect(minus, where(i)).toBe(translated ? frame < 0 : program === 'blastn' && role === 'subject' && frame < 0);
        const turned = minus ? reverseComplement(got) : got;
        same(translated ? translate(turned, codes[role]) : turned, aligned.replaceAll('-', ''), `${where(i)} aligned`);
        seen.strands[role].add(minus ? 'minus' : 'plus');
        seen.frames[role].add(frame);
        if (aligned.includes('-')) seen.gaps++;
      });

      const flanked = await sequences(run, { role, region: { kind: 'flanked', flanks } });
      sides.forEach(({ start, end }, i) => {
        const [from, to] = [Math.min(start, end) - flanks.left, Math.max(start, end) + flanks.right];
        const length = written(i).length;
        same(flanked[i]!.letters, written(i).slice(Math.max(from, 1) - 1, to), `${where(i)} with flanks`);
        expect(flanked[i]!.header.match(/ requested=(.*)$/)?.[1]).toBe(from < 1 || to > length ? `${from}-${to}` : undefined);
        if (from < 1 || to > length) seen.ends.add(from >= 1 ? 'right' : to <= length ? 'left' : 'both');
      });

      // One sequence for each record, at the place of its first HSP.
      const records = new Map<number, number[]>();
      hsps.forEach((_, i) => records.set(position(i), [...(records.get(position(i)) ?? []), i]));
      const joined = await sequences(run, { role, join: 'spanning' });
      const whole = await sequences(run, { role, region: { kind: 'whole' } });
      expect([joined.length, whole.length]).toEqual([records.size, records.size]);
      [...records.values()].forEach((members, at) => {
        const ends = members.flatMap((i) => [sides[i]!.start, sides[i]!.end]);
        same(joined[at]!.letters, written(members[0]!).slice(Math.min(...ends) - 1, Math.max(...ends)), `${where(members[0]!)} joined`);
        same(whole[at]!.letters, written(members[0]!), `${where(members[0]!)} whole`);
      });
    }
    return seen;
  }

  it('BLASTN: both strands, gaps, U and lower case', async () => {
    const random = seeded(101);
    const query = randomLetters(random, 700, 'ACGT', 0.1);
    const other = randomLetters(random, 300, 'ACGT');
    const near = planted(randomLetters(random, 900, 'ACGT'), 2, without(query.slice(10, 260), 120, 3).replaceAll('T', 'U').replaceAll('t', 'u'));
    const far = planted(randomLetters(random, 1500, 'acgtACGT'), 1300, reverseComplement(query.slice(400, 600).toUpperCase()).toLowerCase());
    const long = planted(randomLetters(random, 140_000, 'ACGTN', 0.2), 100_000, reverseComplement(other.slice(20, 280)));
    const short = without(query.slice(300, 420), 60, 2);
    const run = await search('blastn', {
      query: fasta(1, [['q1 first', query], ['q2', other]], NOISY),
      subject: fasta(1, [[null, near], ['far', far], ['long', long], ['short', short]], NOISY, 2),
    });
    const seen = await check(run);
    expect(seen.strands.subject).toEqual(new Set(['plus', 'minus']));
    expect(seen.ends).toEqual(new Set(['left', 'right', 'both']));
    expect(seen.gaps).toBeGreaterThan(1);
    expect(new Set(run.hsps.map((hsp) => hsp.s_idx))).toEqual(new Set([0, 1, 2, 3]));
  });
});
