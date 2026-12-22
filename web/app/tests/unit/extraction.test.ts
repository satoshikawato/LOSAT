// Extraction planning (domain/extraction.ts, design §11.4): regions, joins, record ends, rounds, the subjects found as a
// query, and the sequence header in NCBI's form (`{id}` for the whole record, `{id}:{from}-{to}` for an interval;
// web-publish DECISIONS 69). What is read, and the file written as it is read: extraction-fasta.test.ts.
import { describe, expect, it } from 'vitest';
import {
  extractionTarget,
  foundQueries,
  hspLabel,
  planExtraction,
  recordLabel,
  residueRequests,
  sequenceHeader,
  type ExtractedHsp,
  type ExtractionTarget,
  type RunRef,
} from '../../src/domain/extraction';

const text = (bytes: Uint8Array | undefined) => new TextDecoder().decode(bytes);

const BLASTN: RunRef = { runId: 'run-a', number: 3, program: 'blastn' };
const TBLASTN: RunRef = { runId: 'run-b', number: 4, program: 'tblastn' };
const TBLASTX: RunRef = { runId: 'run-c', number: 5, program: 'tblastx' };
const BLASTX: RunRef = { runId: 'run-x', number: 6, program: 'blastx' };
const PSIBLAST: RunRef = { runId: 'run-p', number: 7, program: 'psiblast' };

function record(fields: Partial<ExtractedHsp> & Pick<ExtractedHsp, 'q_start' | 'q_end' | 's_start' | 's_end'>): ExtractedHsp {
  return {
    q_idx: 0,
    s_idx: 0,
    rank: 0,
    query_frame: null,
    subject_frame: null,
    ...fields,
  };
}

const SUBJECT = { id: 'chr1', length: 1000 };
const target = (hsp: ExtractedHsp, run: RunRef = BLASTN, role: 'query' | 'subject' = 'subject', rec: { id: string; length: number; foundAs?: number } = SUBJECT): ExtractionTarget =>
  extractionTarget(run, hsp, role, rec);

describe('extraction targets', () => {
  it('takes the record, unit, span and label of an HSP on either role', () => {
    const hsp = record({ q_idx: 2, s_idx: 5, rank: 1, q_start: 1, q_end: 100, s_start: 600, s_end: 501 });
    expect(target(hsp)).toEqual({
      runId: 'run-a',
      runNumber: 3,
      round: 0,
      role: 'subject',
      position: 5,
      source: 'subject',
      recordId: 'chr1',
      recordLength: 1000,
      unit: 'nt',
      span: { from: 501, to: 600, strand: 'minus' },
      hsp: '3.2',
    });
    expect(target(hsp, BLASTN, 'query', { id: 'q', length: 120 })).toMatchObject({ position: 2, source: 'query', span: { from: 1, to: 100, strand: 'plus' } });
    expect(hspLabel(0, 0)).toBe('1.1');
  });

  it('BLASTX and TBLASTX: the positions of a translated sequence are nucleotides whatever the frame', () => {
    const minus = record({ q_start: 330, q_end: 211, s_start: 1, s_end: 40, query_frame: -2 });
    expect(target(minus, BLASTX, 'query', { id: 'contig', length: 400 })).toMatchObject({ unit: 'nt', span: { from: 211, to: 330, strand: 'minus' } });
    expect(target(minus, BLASTX, 'subject', { id: 'prot', length: 50 })).toMatchObject({ unit: 'aa', span: { from: 1, to: 40, strand: 'plus' } });
    const plan = planExtraction([target(minus, BLASTX, 'query', { id: 'contig', length: 400 })], { region: { kind: 'flanked', flanks: { left: 5, right: 100 } }, join: 'separate' });
    expect([sequenceHeader(plan.pieces[0]!), plan.pieces[0]!.interval.requested]).toEqual(['contig:206-400', { from: 206, to: 430 }]);
    // One letter: the frame's sign gives the strand.
    const one = record({ q_start: 9, q_end: 9, s_start: 7, s_end: 7, query_frame: 3, subject_frame: -1 });
    expect([target(one, TBLASTX, 'query').span.strand, target(one, TBLASTX, 'subject').span.strand]).toEqual(['plus', 'minus']);
  });

  it('TBLASTN: a minus frame subject in nucleotides and the protein query in residues', () => {
    const hsp = record({ q_start: 2, q_end: 30, s_start: 900, s_end: 814, subject_frame: -1 });
    expect(target(hsp, TBLASTN, 'subject', { id: 'genome', length: 5000 })).toMatchObject({ unit: 'nt', span: { from: 814, to: 900, strand: 'minus' } });
    expect(target(hsp, TBLASTN, 'query', { id: 'p', length: 30 })).toMatchObject({ unit: 'aa', span: { from: 2, to: 30, strand: 'plus' } });
  });

  it('refuses an HSP that is not within its record', () => {
    const hsp = record({ q_start: 1, q_end: 10, s_start: 990, s_end: 1010 });
    expect(() => planExtraction([target(hsp)], { region: { kind: 'hit' }, join: 'separate' })).toThrow('HSP 1.1 at 990-1010 is not within subject record 1 (1000 nt)');
  });
});

describe('planning', () => {
  const a = record({ rank: 0, q_start: 1, q_end: 50, s_start: 100, s_end: 149 });
  const b = record({ rank: 1, q_start: 60, q_end: 80, s_start: 130, s_end: 110 });
  const c = record({ rank: 2, q_start: 90, q_end: 99, s_start: 700, s_end: 709 });
  const other = record({ q_idx: 1, s_idx: 1, rank: 0, q_start: 5, q_end: 9, s_start: 5, s_end: 1 });
  const targets = [target(a), target(other, BLASTN, 'subject', { id: 'chr1', length: 40 }), target(b), target(c)];

  it('separate: one sequence per HSP in the order given, overlaps kept', () => {
    const plan = planExtraction(targets, { region: { kind: 'hit' }, join: 'separate' });
    expect(plan.pieces.map((p) => [p.position, p.interval.actual, p.hsps])).toEqual([
      [0, { from: 100, to: 149 }, ['1.1']],
      [1, { from: 1, to: 5 }, ['2.1']],
      [0, { from: 110, to: 130 }, ['1.2']],
      [0, { from: 700, to: 709 }, ['1.3']],
    ]);
    // A minus-strand HSP is named by its interval on the record, smaller end first, as NCBI's file names it.
    expect(plan.pieces.map(sequenceHeader)).toEqual(['chr1:100-149', 'chr1:1-5', 'chr1:110-130', 'chr1:700-709']);
  });

  it('spanning: one interval from the smallest to the largest position on each record, then the flanks', () => {
    const plan = planExtraction(targets, { region: { kind: 'flanked', flanks: { left: 10, right: 400 } }, join: 'spanning' });
    expect(plan.pieces.map((p) => [p.position, p.interval, p.hsps])).toEqual([
      [0, { requested: { from: 90, to: 1109 }, actual: { from: 90, to: 1000 }, clippedLeft: false, clippedRight: true }, ['1.1', '1.2', '1.3']],
      [1, { requested: { from: -9, to: 405 }, actual: { from: 1, to: 40 }, clippedLeft: true, clippedRight: true }, ['2.1']],
    ]);
    // The header names what is written: the interval that the record has.
    expect(plan.pieces.map(sequenceHeader)).toEqual(['chr1:90-1000', 'chr1:1-40']);
  });

  it('whole: one sequence per record listing every HSP chosen on it, whatever the join', () => {
    for (const join of ['separate', 'spanning'] as const) {
      const plan = planExtraction(targets, { region: { kind: 'whole' }, join });
      expect(plan.pieces.map((p) => [p.position, p.interval.actual, p.hsps])).toEqual([
        [0, { from: 1, to: 1000 }, ['1.1', '1.2', '1.3']],
        [1, { from: 1, to: 40 }, ['2.1']],
      ]);
      expect(plan.pieces.map(sequenceHeader)).toEqual(['chr1', 'chr1']);
    }
  });

  it('never joins records of different runs, rounds or roles, even with the same ID, length and position', () => {
    const run2: RunRef = { ...BLASTN, runId: 'run-other', number: 9 };
    const plan = planExtraction([target(a), target(a, run2), target(a, BLASTN, 'query', SUBJECT)], { region: { kind: 'hit' }, join: 'spanning' });
    expect(plan.pieces.map((p) => [p.runNumber, p.role, p.interval.actual])).toEqual([
      [3, 'subject', { from: 100, to: 149 }],
      [9, 'subject', { from: 100, to: 149 }],
      [3, 'query', { from: 1, to: 50 }],
    ]);
    const inRound = (round: number, rank: number, s_start: number) => target(record({ round, rank, q_start: 1, q_end: 9, s_start, s_end: s_start + 8 }), PSIBLAST);
    const rounds = planExtraction([inRound(1, 0, 11), inRound(2, 0, 31), inRound(1, 1, 51), inRound(2, 1, 71)], { region: { kind: 'hit' }, join: 'spanning' });
    expect(rounds.pieces.map((p) => [p.round, p.hsps])).toEqual([
      [1, ['1.1', '1.2']],
      [2, ['1.1', '1.2']],
    ]);
    expect(rounds.pieces.map(sequenceHeader)).toEqual(['chr1:11-59', 'chr1:31-79']);
    // Both rounds' sequences are of the same record, which is read once.
    expect(residueRequests(rounds).requests).toHaveLength(1);
  });

  it('gives a round of 0 to an HSP without one, and names a one-letter HSP by its one position', () => {
    for (const round of [undefined, null, 0]) {
      const plan = planExtraction([target(record({ ...a, ...(round === undefined ? {} : { round }) }))], { region: { kind: 'hit' }, join: 'separate' });
      expect([plan.pieces[0]!.round, sequenceHeader(plan.pieces[0]!)]).toEqual([0, 'chr1:100-149']);
    }
    const one = record({ rank: 4, q_start: 10, q_end: 10, s_start: 20, s_end: 20 });
    expect(planExtraction([target(one)], { region: { kind: 'hit' }, join: 'separate' }).pieces.map(sequenceHeader)).toEqual(['chr1:20-20']);
  });

  it('refuses HSPs that disagree about one record', () => {
    for (const shown of [{ id: 'chr1', length: 999 }, { id: 'chr2', length: 1000 }, { ...SUBJECT, foundAs: 0 }]) {
      expect(() => planExtraction([target(a), target(b, BLASTN, 'subject', shown)], { region: { kind: 'hit' }, join: 'separate' })).toThrow(
        'the HSPs on subject record 1 of run 3 disagree about the record',
      );
    }
  });
});

describe('subjects found as a query', () => {
  const HIT = { region: { kind: 'hit' }, join: 'separate' } as const;
  const hsp = record({ q_idx: 1, s_idx: 40_312, rank: 0, q_start: 1, q_end: 20, s_start: 5, s_end: 24 });

  it('reads the letters of a subject found as a query from that query, once for both', () => {
    const plan = planExtraction([target(hsp, BLASTN, 'subject', { id: 'q4', length: 50, foundAs: 3 }), target(record({ ...hsp, q_idx: 3 }), BLASTN, 'query', { id: 'q4', length: 50 })], HIT);
    expect(plan.pieces.map((p) => [p.role, p.position, p.source, p.foundAs, p.hsps])).toEqual([
      ['subject', 40_312, 'query', 3, ['2.1']],
      ['query', 3, 'query', undefined, ['4.1']],
    ]);
    expect(plan.pieces.map(sequenceHeader)).toEqual(['q4:5-24', 'q4:1-20']);
    expect(residueRequests(plan)).toEqual({
      requests: [{ runId: 'run-a', source: 'query', position: 3, id: 'q4', length: 50, intervals: [{ from: 1, to: 24 }] }],
      requestOf: [0, 0],
    });
  });

  it('finds the query that a subject is shown as by its shown ID and length, and does not choose between several', () => {
    const queries = [
      { id: 'q1', length: 100 },
      { id: 'q2', length: 200 },
      { id: 'q2', length: 300 },
      { id: 'q2', length: 300 },
    ];
    const shown = { query: ['q1', 'q2', 'q2', 'q2'], subject: ['s1', 'q2', 'q2', 'q9', 'q1'], subjectLengths: { 1: 200, 2: 300, 3: 100, 4: 200 } };
    expect(shown.subject.map((_, index) => index).map(foundQueries(queries, shown))).toEqual([
      undefined, // Not found as a query: its own record.
      1, // One query of this ID and length.
      null, // Two of them.
      null, // No query of this ID.
      null, // The ID, with another length.
    ]);
    expect(foundQueries(queries, undefined)(0)).toBeUndefined();
    expect(foundQueries(queries, { query: shown.query, subject: shown.subject })(1)).toBeUndefined();
    // The shown ID, not the ID of the record table, which can be another with -parse_deflines.
    expect(foundQueries([{ id: 'gb|A1.1|', length: 9 }], { query: ['A1.1'], subject: ['A1.1'], subjectLengths: { 0: 9 } })(0)).toBe(0);
  });
});

describe('record names', () => {
  it('names a record without an ID by its place, as BLAST names it', () => {
    expect(recordLabel('', { role: 'query', position: 0 })).toBe('Query_1');
    expect(recordLabel('', { role: 'subject', position: 6 })).toBe('Subject_7');
    expect(recordLabel('seq1', { role: 'subject', position: 6 })).toBe('seq1');
    const plan = planExtraction([target(record({ q_start: 1, q_end: 9, s_start: 3, s_end: 9 }), BLASTN, 'subject', { id: '', length: 10 })], {
      region: { kind: 'hit' },
      join: 'separate',
    });
    expect(sequenceHeader(plan.pieces[0]!)).toBe('Subject_1:3-9');
  });

  it('keeps the header on one line whatever characters the ID has', () => {
    expect(recordLabel('a\x01b\tc\nd\re\x7ff\x85g é', { role: 'query', position: 0 })).toBe('a b c d e f g é');
  });
});
