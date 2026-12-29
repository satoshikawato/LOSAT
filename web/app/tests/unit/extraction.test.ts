// Extraction planning and its FASTA formats (domain/extraction.ts, design §11.4): regions, joins, record ends,
// strands, rounds, the subjects of a database and those found as a query (which query: dataset.test.ts), the sequence
// header in NCBI's form (`{id}` for the whole record, `{id}:{from}-{to}` for an interval; web-publish DECISIONS 69) and
// in the Candidates tab's, and the gapped alignment records written from the HSP record's aligned rows. What is read,
// and the file written as it is read: extraction-fasta.test.ts.
import { describe, expect, it } from 'vitest';
import { recordLabel } from '../../src/domain/dataset';
import {
  alignmentFasta,
  alignmentHeaders,
  extractionTarget,
  planExtraction,
  residueRequests,
  sequenceHeader,
  type AlignedHsp,
  type ExtractionRegion,
  type ExtractionTarget,
  type RunRef,
} from '../../src/domain/extraction';
import { hspLabel } from '../../src/domain/hsp-table';

const text = (bytes: Uint8Array | undefined) => new TextDecoder().decode(bytes);

const BLASTN: RunRef = { runId: 'run-a', number: 3, program: 'blastn' };
const TBLASTN: RunRef = { runId: 'run-b', number: 4, program: 'tblastn' };
const TBLASTX: RunRef = { runId: 'run-c', number: 5, program: 'tblastx' };
const BLASTX: RunRef = { runId: 'run-x', number: 6, program: 'blastx' };
const PSIBLAST: RunRef = { runId: 'run-p', number: 7, program: 'psiblast' };

function record(fields: Partial<AlignedHsp> & Pick<AlignedHsp, 'q_start' | 'q_end' | 's_start' | 's_end'>): AlignedHsp {
  return {
    q_idx: 0,
    s_idx: 0,
    rank: 0,
    query_frame: null,
    subject_frame: null,
    query_aligned: null,
    subject_aligned: null,
    ...fields,
  };
}

const SUBJECT = { id: 'chr1', length: 1000 };
const target = (hsp: AlignedHsp, run: RunRef = BLASTN, role: 'query' | 'subject' = 'subject', rec: { id: string; length: number; foundAs?: number } = SUBJECT): ExtractionTarget =>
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
    const plan = planExtraction([target(minus, BLASTX, 'query', { id: 'contig', length: 400 })], { region: { kind: 'flanked', flanks: { left: 5, right: 100 } }, join: 'separate', form: 'ncbi' });
    expect(sequenceHeader(plan.pieces[0]!, 'candidates')).toBe('contig:206-400 run=6 query_record=1 length=400 unit=nt hsps=1.1 hit_strand=minus requested=206-430');
    expect([sequenceHeader(plan.pieces[0]!, 'ncbi'), plan.pieces[0]!.interval.requested]).toEqual(['contig:206-400', { from: 206, to: 430 }]);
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
    expect(() => planExtraction([target(hsp)], { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' })).toThrow('HSP 1.1 at 990-1010 is not within subject record 1 (1000 nt)');
  });
});

describe('planning', () => {
  const a = record({ rank: 0, q_start: 1, q_end: 50, s_start: 100, s_end: 149 });
  const b = record({ rank: 1, q_start: 60, q_end: 80, s_start: 130, s_end: 110 });
  const c = record({ rank: 2, q_start: 90, q_end: 99, s_start: 700, s_end: 709 });
  const other = record({ q_idx: 1, s_idx: 1, rank: 0, q_start: 5, q_end: 9, s_start: 5, s_end: 1 });
  const targets = [target(a), target(other, BLASTN, 'subject', { id: 'chr1', length: 40 }), target(b), target(c)];

  it('separate: one sequence per HSP in the order given, overlaps kept', () => {
    const plan = planExtraction(targets, { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' });
    expect(plan.pieces.map((p) => [p.position, p.interval.actual, p.hsps, p.strand])).toEqual([
      [0, { from: 100, to: 149 }, ['1.1'], 'plus'],
      [1, { from: 1, to: 5 }, ['2.1'], 'minus'],
      [0, { from: 110, to: 130 }, ['1.2'], 'minus'],
      [0, { from: 700, to: 709 }, ['1.3'], 'plus'],
    ]);
    expect(plan.notes).toEqual([]);
  });

  it('spanning: one interval from the smallest to the largest position on each record, then the flanks', () => {
    const plan = planExtraction(targets, { region: { kind: 'flanked', flanks: { left: 10, right: 400 } }, join: 'spanning', form: 'ncbi' });
    expect(plan.pieces.map((p) => [p.position, p.interval, p.hsps, p.strand])).toEqual([
      [0, { requested: { from: 90, to: 1109 }, actual: { from: 90, to: 1000 }, clippedLeft: false, clippedRight: true }, ['1.1', '1.2', '1.3'], 'mixed'],
      [1, { requested: { from: -9, to: 405 }, actual: { from: 1, to: 40 }, clippedLeft: true, clippedRight: true }, ['2.1'], 'minus'],
    ]);
    expect(sequenceHeader(plan.pieces[0]!, 'candidates')).toBe(
      'chr1:90-1000 run=3 subject_record=1 length=1000 unit=nt hsps=1.1,1.2,1.3 hit_strand=mixed requested=90-1109',
    );
    expect(sequenceHeader(plan.pieces[1]!, 'candidates')).toBe('chr1:1-40 run=3 subject_record=2 length=40 unit=nt hsps=2.1 hit_strand=minus requested=-9-405');
  });

  it("NCBI's form names a sequence by the ID that the results show and the interval written, smaller end first; a whole record by its ID", () => {
    const ncbi = (region: ExtractionRegion, join: 'separate' | 'spanning' = 'separate', list = targets) =>
      planExtraction(list, { region, join, form: 'ncbi' }).pieces.map((piece) => sequenceHeader(piece, 'ncbi'));
    // A minus-strand HSP is named by its interval on the record, as NCBI's file names it.
    expect(ncbi({ kind: 'hit' })).toEqual(['chr1:100-149', 'chr1:1-5', 'chr1:110-130', 'chr1:700-709']);
    // The header names what is written: the interval that the record has, where its ends cut the region.
    expect(ncbi({ kind: 'flanked', flanks: { left: 10, right: 400 } }, 'spanning')).toEqual(['chr1:90-1000', 'chr1:1-40']);
    expect(ncbi({ kind: 'whole' })).toEqual(['chr1', 'chr1']);
    // A subject of a database without an ID is named by its OID.
    const run: RunRef = { ...BLASTN, database: true };
    const plan = planExtraction([target(a, run, 'subject', { id: '', length: 1000 })], { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' });
    expect([plan.form, sequenceHeader(plan.pieces[0]!, 'ncbi')]).toEqual(['ncbi', 'gnl|BL_ORD_ID|0:100-149']);
  });

  it('names ten HSPs of a sequence in its header, and counts the others', () => {
    const [piece] = planExtraction(targets, { region: { kind: 'hit' }, join: 'spanning', form: 'ncbi' }).pieces;
    const hsps = Array.from({ length: 1500 }, (_, i) => `1.${i + 1}`);
    const ten = '1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,1.10';
    const named = (count: number) => / hsps=(.*) hit_strand=/.exec(sequenceHeader({ ...piece!, hsps: hsps.slice(0, count) }, 'candidates'))?.[1];
    expect([10, 11, 1500].map(named)).toEqual([ten, `${ten} more_hsps=1`, `${ten} more_hsps=1490`]);
  });

  it('whole: one sequence per record listing every HSP chosen on it, whatever the join', () => {
    for (const join of ['separate', 'spanning'] as const) {
      const plan = planExtraction(targets, { region: { kind: 'whole' }, join, form: 'ncbi' });
      expect(plan.pieces.map((p) => [p.position, p.interval.actual, p.hsps])).toEqual([
        [0, { from: 1, to: 1000 }, ['1.1', '1.2', '1.3']],
        [1, { from: 1, to: 40 }, ['2.1']],
      ]);
      expect(sequenceHeader(plan.pieces[0]!, 'candidates')).toBe('chr1:1-1000 run=3 subject_record=1 length=1000 unit=nt hsps=1.1,1.2,1.3 hit_strand=mixed');
      expect(plan.pieces.map((piece) => sequenceHeader(piece, 'ncbi'))).toEqual(['chr1', 'chr1']);
    }
  });

  it('never joins records of different runs, rounds or roles, even with the same ID, length and position', () => {
    const run2: RunRef = { ...BLASTN, runId: 'run-other', number: 9 };
    const plan = planExtraction([target(a), target(a, run2), target(a, BLASTN, 'query', SUBJECT)], { region: { kind: 'hit' }, join: 'spanning', form: 'ncbi' });
    expect(plan.pieces.map((p) => [p.runNumber, p.role, p.interval.actual])).toEqual([
      [3, 'subject', { from: 100, to: 149 }],
      [9, 'subject', { from: 100, to: 149 }],
      [3, 'query', { from: 1, to: 50 }],
    ]);
    const inRound = (round: number, rank: number, s_start: number) => target(record({ round, rank, q_start: 1, q_end: 9, s_start, s_end: s_start + 8 }), PSIBLAST);
    const rounds = planExtraction([inRound(1, 0, 11), inRound(2, 0, 31), inRound(1, 1, 51), inRound(2, 1, 71)], { region: { kind: 'hit' }, join: 'spanning', form: 'ncbi' });
    expect(rounds.pieces.map((piece) => sequenceHeader(piece, 'candidates'))).toEqual([
      'chr1:11-59 run=7 round=1 subject_record=1 length=1000 unit=aa hsps=1.1,1.2 hit_strand=plus',
      'chr1:31-79 run=7 round=2 subject_record=1 length=1000 unit=aa hsps=1.1,1.2 hit_strand=plus',
    ]);
    expect(rounds.pieces.map((piece) => sequenceHeader(piece, 'ncbi'))).toEqual(['chr1:11-59', 'chr1:31-79']);
    // Both rounds' sequences are of the same record, which is read once.
    expect(residueRequests(rounds).requests).toHaveLength(1);
  });

  it('names a round only where the HSP has one', () => {
    for (const round of [undefined, null, 0]) {
      const plan = planExtraction([target(record({ ...a, ...(round === undefined ? {} : { round }) }))], { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' });
      expect(sequenceHeader(plan.pieces[0]!, 'candidates')).toBe('chr1:100-149 run=3 subject_record=1 length=1000 unit=nt hsps=1.1 hit_strand=plus');
      expect([plan.pieces[0]!.round, sequenceHeader(plan.pieces[0]!, 'ncbi')]).toEqual([0, 'chr1:100-149']);
    }
  });

  it('says that it does not decide the strand of a one-letter BLASTN HSP, and why', () => {
    const one = record({ rank: 4, q_start: 10, q_end: 10, s_start: 20, s_end: 20 });
    const plan = planExtraction([target(one)], { region: { kind: 'hit' }, join: 'separate', form: 'candidates' });
    expect(plan.pieces[0]!.strand).toBe('unknown');
    expect(sequenceHeader(plan.pieces[0]!, 'candidates')).toMatch(/hit_strand=unknown$/);
    expect(sequenceHeader(plan.pieces[0]!, 'ncbi')).toBe('chr1:20-20');
    expect(plan.notes).toEqual([
      'HSP 1.5 of run 3 covers one letter of subject record 1, so its HSP record does not give its strand and the extraction does not decide it (hit_strand=unknown); the Strand= line of its outfmt 0 section shows it.',
    ]);
    // A database subject is counted by its OID, as in the header.
    expect(planExtraction([target({ ...one, s_idx: 6 }, { ...BLASTN, database: true })], { region: { kind: 'hit' }, join: 'separate', form: 'candidates' }).notes[0]).toMatch(
      /^HSP 1\.5 of run 3 covers one letter of subject OID 6, so /,
    );
    // NCBI's form has no `hit_strand` to explain.
    expect(planExtraction([target(one)], { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' }).notes).toEqual([]);
  });

  it('refuses HSPs that disagree about one record', () => {
    for (const shown of [{ id: 'chr1', length: 999 }, { id: 'chr2', length: 1000 }, { ...SUBJECT, foundAs: 0 }]) {
      expect(() => planExtraction([target(a), target(b, BLASTN, 'subject', shown)], { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' })).toThrow(
        'the HSPs on subject record 1 of run 3 disagree about the record',
      );
    }
  });
});

describe('subjects of a database, and subjects found as a query', () => {
  const HIT = { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' } as const;
  const hsp = record({ q_idx: 1, s_idx: 40_312, rank: 0, q_start: 1, q_end: 20, s_start: 5, s_end: 24 });

  it('names a database subject by its OID, and reads it from the database', () => {
    const run: RunRef = { ...BLASTN, database: true };
    const plan = planExtraction([target(hsp, run), target(hsp, run, 'query', { id: 'q2', length: 30 })], HIT);
    expect(plan.pieces.map((piece) => sequenceHeader(piece, 'candidates'))).toEqual([
      'chr1:5-24 run=3 subject_oid=40312 length=1000 unit=nt hsps=2.1 hit_strand=plus',
      'q2:1-20 run=3 query_record=2 length=30 unit=nt hsps=2.1 hit_strand=plus',
    ]);
    expect(residueRequests(plan).requests).toEqual([
      { runId: 'run-a', source: 'database', position: 40_312, id: 'chr1', length: 1000, intervals: [{ from: 5, to: 24 }] },
      { runId: 'run-a', source: 'query', position: 1, id: 'q2', length: 30, intervals: [{ from: 1, to: 20 }] },
    ]);
    expect(alignmentHeaders(run, hsp, { query: 'q2', subject: '' }).subject).toBe('gnl|BL_ORD_ID|40312:5-24 run=3 subject_oid=40312 hsp=2.1 aligned');
  });

  it('reads the letters of a subject found as a query from that query, once for both', () => {
    const plan = planExtraction([target(hsp, BLASTN, 'subject', { id: 'q4', length: 50, foundAs: 3 }), target(record({ ...hsp, q_idx: 3 }), BLASTN, 'query', { id: 'q4', length: 50 })], HIT);
    expect(plan.pieces.map((piece) => sequenceHeader(piece, 'candidates'))).toEqual([
      'q4:5-24 run=3 subject_record=40313 found_as=query_record_4 length=50 unit=nt hsps=2.1 hit_strand=plus',
      'q4:1-20 run=3 query_record=4 length=50 unit=nt hsps=4.1 hit_strand=plus',
    ]);
    expect(plan.pieces.map((p) => [p.role, p.position, p.source, p.foundAs, p.hsps])).toEqual([
      ['subject', 40_312, 'query', 3, ['2.1']],
      ['query', 3, 'query', undefined, ['4.1']],
    ]);
    expect(plan.pieces.map((piece) => sequenceHeader(piece, 'ncbi'))).toEqual(['q4:5-24', 'q4:1-20']);
    expect(residueRequests(plan)).toEqual({
      requests: [{ runId: 'run-a', source: 'query', position: 3, id: 'q4', length: 50, intervals: [{ from: 1, to: 24 }] }],
      requestOf: [0, 0],
    });
  });

});

describe('record names', () => {
  it('names a record without an ID by its place, as BLAST names it, and a database subject by its OID', () => {
    expect(recordLabel('', { role: 'query', source: 'query', position: 0 })).toBe('Query_1');
    expect(recordLabel('', { role: 'subject', source: 'subject', position: 6 })).toBe('Subject_7');
    expect(recordLabel('', { role: 'subject', source: 'database', position: 6 })).toBe('gnl|BL_ORD_ID|6');
    expect(recordLabel('seq1', { role: 'subject', source: 'subject', position: 6 })).toBe('seq1');
    const plan = planExtraction([target(record({ q_start: 1, q_end: 9, s_start: 3, s_end: 9 }), BLASTN, 'subject', { id: '', length: 10 })], {
      region: { kind: 'hit' },
      join: 'separate',
      form: 'ncbi',
    });
    expect(sequenceHeader(plan.pieces[0]!, 'candidates')).toBe('Subject_1:3-9 run=3 subject_record=1 length=10 unit=nt hsps=1.1 hit_strand=plus');
    expect(sequenceHeader(plan.pieces[0]!, 'ncbi')).toBe('Subject_1:3-9');
  });

  it('keeps the header on one line whatever characters the ID has', () => {
    expect(recordLabel('a\x01b\tc\nd\re\x7ff\x85g é', { role: 'query', source: 'query', position: 0 })).toBe('a b c d e f g é');
  });
});

describe('gapped alignment FASTA', () => {
  it('writes both rows as the engine wrote them, with the search direction of the coordinates', () => {
    const hsp = record({
      q_idx: 1,
      s_idx: 2,
      rank: 0,
      q_start: 1,
      q_end: 70,
      s_start: 500,
      s_end: 430,
      query_aligned: 'ACGT-acgt'.repeat(8),
      subject_aligned: 'ACGTTacgt'.repeat(8),
    });
    const lines = text(alignmentFasta(BLASTN, hsp, { query: 'q2', subject: 'chr9' })).split('\n');
    expect(lines[0]).toBe('>q2:1-70 run=3 query_record=2 hsp=2.1 aligned');
    expect(lines[1]).toBe('ACGT-acgt'.repeat(8).slice(0, 60));
    expect(lines[2]).toBe('ACGT-acgt'.repeat(8).slice(60));
    expect(lines[3]).toBe('>chr9:500-430 run=3 subject_record=3 hsp=2.1 aligned');
    expect(lines.slice(4)).toEqual(['ACGTTacgt'.repeat(8).slice(0, 60), 'ACGTTacgt'.repeat(8).slice(60), '']);
  });

  it('shows frames for translated sequences only, and the round where there is one', () => {
    const hsp = record({ q_start: 3, q_end: 92, s_start: 400, s_end: 311, query_frame: 3, subject_frame: -1 });
    expect(alignmentHeaders(TBLASTX, hsp, { query: 'a', subject: '' })).toEqual({
      query: 'a:3-92 run=5 query_record=1 hsp=1.1 aligned frame=3',
      subject: 'Subject_1:400-311 run=5 subject_record=1 hsp=1.1 aligned frame=-1',
    });
    const tblastn = record({ q_start: 1, q_end: 30, s_start: 90, s_end: 1, query_frame: 1, subject_frame: -2 });
    expect(alignmentHeaders(TBLASTN, tblastn, { query: 'p', subject: 'g' })).toEqual({
      query: 'p:1-30 run=4 query_record=1 hsp=1.1 aligned',
      subject: 'g:90-1 run=4 subject_record=1 hsp=1.1 aligned frame=-2',
    });
    const blastp = record({ q_start: 1, q_end: 30, s_start: 1, s_end: 30, query_frame: 1, subject_frame: 1 });
    expect(alignmentHeaders({ runId: 'p', number: 1, program: 'blastp' }, blastp, { query: 'p', subject: 's' }).subject).toBe('s:1-30 run=1 subject_record=1 hsp=1.1 aligned');
    const blastx = record({ q_start: 300, q_end: 211, s_start: 1, s_end: 30, query_frame: -1 });
    expect(alignmentHeaders(BLASTX, blastx, { query: 'n', subject: 'p' }).query).toBe('n:300-211 run=6 query_record=1 hsp=1.1 aligned frame=-1');
    const round = record({ round: 3, rank: 1, q_start: 1, q_end: 30, s_start: 1, s_end: 30 });
    expect(alignmentHeaders(PSIBLAST, round, { query: 'p', subject: 's' }).query).toBe('p:1-30 run=7 round=3 query_record=1 hsp=1.2 aligned');
  });

  it('says that the coordinates of a subject found as a query are on that query, as the header of its sequence does', () => {
    const hsp = record({ q_idx: 0, s_idx: 1, rank: 0, q_start: 1, q_end: 9, s_start: 3, s_end: 11 });
    const headers = alignmentHeaders(BLASTN, hsp, { query: 'q1', subject: 'q4', foundAs: 3 });
    expect(headers.subject).toBe('q4:3-11 run=3 subject_record=2 found_as=query_record_4 hsp=1.1 aligned');
    expect(headers.query).toBe('q1:1-9 run=3 query_record=1 hsp=1.1 aligned');
    // Several queries, or none, have the shown ID and length: the aligned rows are written, and the header does not choose.
    expect(alignmentHeaders(BLASTN, hsp, { query: 'q1', subject: 'q4', foundAs: null }).subject).toBe('q4:3-11 run=3 subject_record=2 found_as=unknown hsp=1.1 aligned');
  });

  it('gives nothing for an HSP without aligned rows instead of inventing them', () => {
    const hsp = record({ rank: 2, q_start: 1, q_end: 9, s_start: 1, s_end: 9 });
    expect(alignmentFasta(BLASTN, hsp, { query: 'q', subject: 's' })).toBeUndefined();
    expect(alignmentFasta(BLASTN, { ...hsp, query_aligned: 'ACGT' }, { query: 'q', subject: 's' })).toBeUndefined();
  });
});
