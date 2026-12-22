// The files of the candidates against real searches (domain/extraction.ts, application/residues.ts and candidates.ts): the
// built serial reactor reads the inputs, searches them and reads the letters again, in Node (support/node-engine.ts). The
// sequences of every HSP are compared (support/extraction-check.ts) with the letters that the test wrote
// (support/fasta-writer.ts) and with qseq and sseq, for each program, strand and frame.
// It needs LOSAT_WEB_REACTORS.
import { beforeAll, describe, expect, it } from 'vitest';
import type { InputRole, ProgramId } from 'losat/domain';
import { findReactors } from '../../build/reactors';
import type { SearchRequest } from '../../src/application/coordinator';
import { checkExtraction, searched, TRANSLATED, type EngineSession } from './support/extraction-check';
import { FastaWriter, randomLetters, seeded, type Lines, type ReaderKind } from './support/fasta-writer';
import { coding, FRAMES, placed, reverseComplement, type Frame } from './support/genetic-code';
import { engineSession } from './support/node-engine';

const LF: Lines = { width: 60, eol: '\n' };
/** Every way that a file may lay out its letters, but for a lone CR. */
const NOISY: Lines = { width: [40, 90], eol: '\r\n', noise: true };
const AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY';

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

const reactors = findReactors();

describe.skipIf(reactors === undefined)('the sequences of the HSPs of real searches', () => {
  let session: EngineSession;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  const search = (program: ProgramId, { query, subject }: Readonly<Record<InputRole, Input>>, parameters: SearchRequest['parameters'] = []) =>
    searched(session, { program, query: { text: query.text }, subject: { text: subject.text }, parameters }, { query: query.letters, subject: subject.letters });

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
    const seen = await checkExtraction(run);
    expect(seen.strands.subject).toEqual(new Set(['plus', 'minus']));
    expect(seen.ends.query).toEqual(new Set(['none', 'left', 'right', 'both']));
    expect(seen.ends.subject).toEqual(new Set(['none', 'left', 'right', 'both']));
    expect(seen.gaps).toBeGreaterThan(1);
    expect(new Set(run.hsps.map((hsp) => hsp.s_idx))).toEqual(new Set([0, 1, 2, 3]));
  });

  it('BLASTP: the titles of the subjects', async () => {
    const query = randomLetters(seeded(104), 60, AMINO_ACIDS);
    const long = 's6 a > sign, "quotes", a | and a title that is longer than one line of the results, which ends here';
    const subjects = [null, 's2', 's3 one title', '  s4 with spaces around it  ', 's5 first\u0001other second', long, 'lcl|s7 r\u00e9sum\u00e9 of it', 's8\ta tab'];
    const run = await search('blastp', { query: fasta(2, [['q its title', query]]), subject: fasta(2, subjects.map((title) => [title, query] as const)) });
    // Each as outfmt 0 has it, which the file is compared with.
    const shown = ['', 's2', 's3 one title', 's4 with spaces around it', 's5 first', long, 'lcl|s7 r\u00e9sum\u00e9 of it', 's8'];
    expect(new Set(run.rows.map(({ title }, i) => `${run.hsps[i]!.s_idx} ${title}`))).toEqual(new Set(shown.map((title, i) => `${i} ${title}`)));
    await checkExtraction(run);
  });

  it('BLASTP: gaps, lower case, and several subjects of one query', async () => {
    const random = seeded(102);
    const protein = (length: number, lower = 0) => randomLetters(random, length, AMINO_ACIDS, lower);
    const query = protein(600, 0.1);
    const other = protein(80);
    const middle = planted(protein(700), 200, without(query.slice(200, 360), 70, 2));
    const early = planted(protein(500, 0.3), 3, query.slice(20, 120).toLowerCase());
    const late = planted(protein(400), 330, query.slice(480, 540));
    // Two regions of one query on one record, and a record that is shorter than the flanks.
    const two = planted(planted(protein(900), 100, query.slice(100, 180)), 700, query.slice(400, 480));
    const run = await search('blastp', {
      query: fasta(2, [['p1 first', query], ['p2', other]], NOISY),
      subject: fasta(2, [['late', late], ['early', early], ['two', two], ['middle', middle], ['short', other.slice(5, 70)]], NOISY, 2),
    });
    const seen = await checkExtraction(run);
    expect(seen.ends.query).toEqual(new Set(['none', 'left', 'right', 'both']));
    expect(seen.ends.subject).toEqual(new Set(['none', 'left', 'right', 'both']));
    expect(seen.gaps).toBeGreaterThan(1);
    expect(new Set(run.hsps.map((hsp) => hsp.s_idx))).toEqual(new Set([0, 1, 2, 3, 4]));
  });

  it('BLASTN with -subject_loc and -query_loc: the whole records, and the hits at their places in them', async () => {
    const random = seeded(105);
    const query = randomLetters(random, 800, 'ACGT');
    const subject = planted(planted(randomLetters(random, 3000, 'ACGT'), 400, query.slice(50, 250)), 2200, reverseComplement(query.slice(500, 700)));
    const run = await search('blastn', { query: fasta(1, [['q', query]]), subject: fasta(1, [['s the subject', subject]]) }, [
      ['-query_loc', '41-760'],
      ['-subject_loc', '1501-3000'],
    ]);
    // The hit before the subject's location is not searched; the other is at its place in the whole record.
    expect(run.hsps.every((hsp) => Math.min(hsp.s_start, hsp.s_end) > 1500)).toBe(true);
    const seen = await checkExtraction(run);
    expect(seen.strands.subject).toEqual(new Set(['minus']));
  });

  it('BLASTP: two subjects of one ID are each their own record', async () => {
    const random = seeded(106);
    const query = randomLetters(random, 300, AMINO_ACIDS);
    const first = planted(randomLetters(random, 500, AMINO_ACIDS), 50, query.slice(0, 120));
    const second = planted(randomLetters(random, 700, AMINO_ACIDS), 400, query.slice(150, 290));
    const run = await search('blastp', { query: fasta(2, [['p', query]]), subject: fasta(2, [['same first one', first], ['same second one', second]]) });
    expect(new Set(run.hsps.map((hsp) => hsp.s_idx))).toEqual(new Set([0, 1]));
    const seen = await checkExtraction(run);
    expect(seen.records.subject).toEqual(new Set([0, 1]));
  });

  it('PSI-BLAST: the sequences of each round', async () => {
    const random = seeded(107);
    const query = randomLetters(random, 250, AMINO_ACIDS);
    const near = planted(randomLetters(random, 600, AMINO_ACIDS), 100, without(query.slice(10, 240), 90, 2));
    const run = await search('psiblast', { query: fasta(2, [['p', query]]), subject: fasta(2, [['near', near], ['self', query]]) }, [['-num_iterations', '2']]);
    expect(new Set(run.hsps.map((hsp) => hsp.round))).toEqual(new Set([1, 2]));
    await checkExtraction(run);
  });

  // A protein for each frame. A long record has each in its frame, with room for the flanks of the middle ones; a short one
  // is one protein's codons from end to end, but for the letters that put them in the frame.
  const proteins = (random: () => number) => FRAMES.map(() => randomLetters(random, 60, AMINO_ACIDS + 'WWWW'));
  function longCoding(random: () => number, encoded: readonly string[], code: number, frameOf = (i: number) => FRAMES[i]!): string {
    return encoded.reduce((letters, protein, i) => placed(letters, 20 + 260 * i, coding(random, protein, code), frameOf(i)), randomLetters(random, 1520, 'ACGT', 0.2));
  }
  const shortCoding = (random: () => number, protein: string, code: number, frame: Frame) => placed(randomLetters(random, 3 * protein.length + 2, 'ACGT'), 0, coding(random, protein, code), frame);

  for (const code of [1, 4]) {
    it(`BLASTX: every frame of the query, genetic code ${code}`, async () => {
      const random = seeded(103 + code);
      const encoded = proteins(random);
      const run = await search(
        'blastx',
        {
          query: fasta(1, [['long', longCoding(random, encoded, code)], ...FRAMES.map((frame, i) => [`short${frame}`, shortCoding(random, encoded[i]!, code, frame)] as const)], NOISY),
          subject: fasta(
            2,
            encoded.map((protein, i) => [`s${i}`, i % 2 === 0 ? protein : planted(randomLetters(random, 400, AMINO_ACIDS), 150, without(protein, 30, 1))] as const),
            NOISY,
            2,
          ),
        },
        [['-seg', 'no'], ...(code === 1 ? [] : [['-query_gencode', String(code)] as const])],
      );
      const seen = await checkExtraction(run);
      expect(seen.frames).toEqual(new Set(FRAMES.map((frame) => `${frame}/0`)));
      expect(seen.ends.query).toEqual(new Set(['none', 'left', 'right', 'both']));
      expect(seen.gaps).toBeGreaterThan(1);
    });

    it(`TBLASTN: every frame of the subject, genetic code ${code}`, async () => {
      const random = seeded(113 + code);
      const encoded = proteins(random);
      const run = await search(
        'tblastn',
        {
          query: fasta(2, encoded.map((protein, i) => [`q${i}`, i % 2 === 0 ? protein : planted(randomLetters(random, 400, AMINO_ACIDS), 150, without(protein, 30, 1))] as const), NOISY),
          subject: fasta(1, [...FRAMES.map((frame, i) => [`short${frame}`, shortCoding(random, encoded[i]!, code, frame)] as const), ['long', longCoding(random, encoded, code)]], NOISY, 2),
        },
        [['-seg', 'no'], ...(code === 1 ? [] : [['-db_gencode', String(code)] as const])],
      );
      const seen = await checkExtraction(run);
      expect(seen.frames).toEqual(new Set(FRAMES.map((frame) => `0/${frame}`)));
      expect(seen.ends.subject).toEqual(new Set(['none', 'left', 'right', 'both']));
      expect(seen.gaps).toBeGreaterThan(1);
    });
  }

  for (const [query, subject] of [[1, 1], [4, 2]] as const) {
    it(`TBLASTX: every pair of frames, genetic codes ${query} and ${subject}`, async () => {
      const random = seeded(123 + query);
      const encoded = proteins(random);
      const run = await search(
        'tblastx',
        {
          query: fasta(1, [['long', longCoding(random, encoded, query)], ['short', shortCoding(random, encoded[4]!, query, -2)]], NOISY),
          subject: fasta(1, [...FRAMES.map((_, j) => [`s${j}`, longCoding(random, encoded, subject, (i) => FRAMES[(i + j) % 6]!)] as const), ['short', shortCoding(random, encoded[2]!, subject, 3)]], NOISY, 2),
        },
        [['-seg', 'no'], ['-query_gencode', String(query)], ['-db_gencode', String(subject)]],
      );
      const seen = await checkExtraction(run);
      for (const q of FRAMES) for (const s of FRAMES) expect(seen.frames).toContain(`${q}/${s}`);
      expect(seen.ends.query).toEqual(new Set(['none', 'left', 'right', 'both']));
      expect(seen.ends.subject).toEqual(new Set(['none', 'left', 'right', 'both']));
    });
  }

  it('BLASTP: U, O, J, B, Z, X and *', async () => {
    const random = seeded(131);
    const protein = (length: number) => randomLetters(random, length, AMINO_ACIDS);
    const parts = Array.from({ length: 8 }, () => protein(20));
    const shared = parts.map((part, i) => part + 'UOJBZX*'.charAt(i)).join('');
    const run = await search('blastp', {
      query: fasta(2, [['q', protein(30) + shared + protein(200)]], NOISY),
      subject: fasta(2, [['odd', protein(200) + shared + protein(30)], ['plain', protein(20) + parts.join('A') + protein(20)]], NOISY, 2),
    });
    await checkExtraction(run);
    // One HSP on each record holds all of these letters, or what stands for them.
    for (const s of [0, 1]) expect(run.rows.some(({ query }, i) => run.hsps[i]!.s_idx === s && /U.*O.*J.*B.*Z.*X.*\*/.test(query.aligned)), `record ${s}`).toBe(true);
  });

  // Codons with letters for several bases, and what each is translated to. The run of Q after them is one that the default
  // -seg masks: an HSP with gaps goes through it, one of TBLASTX ends at it.
  const CODONS: ReadonlyArray<readonly [codon: string, amino: string]> = [
    ['RAY', 'B'], ['SAR', 'Z'], ['MTH', 'J'], ['NNN', 'X'], ['GCN', 'A'], ['MGR', 'R'], ['ATH', 'I'], ['TAR', '*'], ['WSS', 'X'],
  ];
  for (const program of ['blastx', 'tblastn', 'tblastx'] as const) {
    it(`${program.toUpperCase()}: codons with letters for several bases, and the default -seg`, async () => {
      const random = seeded(140);
      const protein = (length: number) => randomLetters(random, length, AMINO_ACIDS);
      const parts = [...CODONS, ''].map(() => protein(12));
      const end = `QQQQQQQQQQQQAQQQQQQQ${protein(30)}`;
      const nucleotides = (id: string, seed: number) => {
        const codons = () => parts.map((part, i) => coding(random, part) + (CODONS[i]?.[0] ?? '')).join('') + coding(random, end);
        const placedIn = (frame: Frame, at: number) => placed(randomLetters(random, 900, 'ACGT'), at, codons(), frame);
        return fasta(1, [[`${id}1`, placedIn(2, 40)], [`${id}2`, placedIn(-3, 100)]], NOISY, seed);
      };
      const amino = fasta(2, [['protein', protein(40) + parts.map((part, i) => part + (CODONS[i]?.[1] ?? '')).join('') + end + protein(130)]], NOISY);
      const run = await search(program, {
        query: program === 'tblastn' ? amino : nucleotides('q', 1),
        subject: program === 'blastx' ? amino : nucleotides('s', 2),
      });
      const seen = await checkExtraction(run);
      expect(seen.frames.size).toBeGreaterThan(1);
      for (const role of TRANSLATED[program]) {
        const aligned = run.rows.map((row) => row[role].aligned.replaceAll('-', '')).join(' ');
        for (const [i, [, letter]] of CODONS.entries()) expect(aligned).toContain(parts[i]!.slice(-3) + letter);
        if (program !== 'tblastx') expect(aligned).toContain(end.slice(0, 25));
      }
    });
  }
});
