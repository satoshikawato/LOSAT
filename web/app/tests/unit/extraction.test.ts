// Extraction planning (domain/extraction.ts, design §11.4): regions, flanks, record ends, rounds, the subjects of a
// database and those found as a query (which query: dataset.test.ts), and the sequence header in NCBI's form (`{id}` for the
// whole record, `{id}:{from}-{to}` for an interval; web-publish DECISIONS 69). What is read, and the file written as it is
// read: extraction-fasta.test.ts.
import { describe, expect, it } from 'vitest';
import {
  extractionTarget,
  planExtraction,
  recordLabel,
  residueRequests,
  sequenceHeader,
  type ExtractedHsp,
  type ExtractionRegion,
  type ExtractionTarget,
  type RunRef,
  type ShownRecord,
} from '../../src/domain/extraction';
import { hspLabel } from '../../src/domain/hsp-table';

const BLASTN: RunRef = { runId: 'run-a', number: 3, program: 'blastn' };
const TBLASTN: RunRef = { runId: 'run-b', number: 4, program: 'tblastn' };
const BLASTX: RunRef = { runId: 'run-x', number: 6, program: 'blastx' };
const PSIBLAST: RunRef = { runId: 'run-p', number: 7, program: 'psiblast' };
const DATABASE: RunRef = { ...BLASTN, database: true };

const HIT: ExtractionRegion = { kind: 'hit' };
const WHOLE: ExtractionRegion = { kind: 'whole' };
const flanking = (left: number, right: number): ExtractionRegion => ({ kind: 'flanked', flanks: { left, right } });

const record = (s_start: number, s_end: number, fields: Partial<ExtractedHsp> = {}): ExtractedHsp => ({ q_idx: 0, s_idx: 0, rank: 0, s_start, s_end, ...fields });

const SUBJECT: ShownRecord = { id: 'chr1', length: 1000 };
const target = (hsp: ExtractedHsp, run: RunRef = BLASTN, shown: ShownRecord = SUBJECT): ExtractionTarget => extractionTarget(run, hsp, shown);
/** The header, the interval asked for and the one written, of each sequence. */
const written = (targets: readonly ExtractionTarget[], region: ExtractionRegion) =>
  planExtraction(targets, region).pieces.map((piece) => [sequenceHeader(piece), piece.interval.requested, piece.interval.actual]);

describe('extraction targets', () => {
  it('takes the record, unit, span and label of an HSP on its subject', () => {
    expect(target(record(600, 501, { q_idx: 2, s_idx: 5, rank: 1 }))).toEqual({
      runId: 'run-a',
      runNumber: 3,
      round: 0,
      position: 5,
      source: 'subject',
      recordId: 'chr1',
      recordLength: 1000,
      unit: 'nt',
      span: { from: 501, to: 600 },
      hsp: '3.2',
    });
    expect(hspLabel(0, 0)).toBe('1.1');
  });

  it("counts in the subject's own letters: nucleotides for the translated subject of TBLASTN, residues for the protein of BLASTX", () => {
    expect(target(record(900, 814), TBLASTN, { id: 'genome', length: 5000 })).toMatchObject({ unit: 'nt', span: { from: 814, to: 900 } });
    expect(target(record(1, 40), BLASTX, { id: 'prot', length: 50 })).toMatchObject({ unit: 'aa', span: { from: 1, to: 40 } });
  });

  it('refuses an HSP that is not within its record', () => {
    expect(() => planExtraction([target(record(990, 1010))], HIT)).toThrow('HSP 1.1 at 990-1010 is not within subject record 1 (1000 nt)');
    expect(() => planExtraction([target(record(990, 1010, { s_idx: 7 }), DATABASE)], HIT)).toThrow('HSP 1.1 at 990-1010 is not within subject OID 7 (1000 nt)');
  });
});

describe('planning', () => {
  const a = record(100, 149);
  const b = record(130, 110, { rank: 1 });
  const c = record(700, 709, { rank: 2 });
  const other = record(5, 1, { q_idx: 1, s_idx: 1 });
  const targets = [target(a), target(other, BLASTN, { id: 'chr1', length: 40 }), target(b), target(c)];

  it('hit: one sequence per HSP in the order given, overlaps kept', () => {
    const plan = planExtraction(targets, HIT);
    expect(plan.pieces.map((p) => [p.position, p.interval.actual, p.hsps])).toEqual([
      [0, { from: 100, to: 149 }, ['1.1']],
      [1, { from: 1, to: 5 }, ['2.1']],
      [0, { from: 110, to: 130 }, ['1.2']],
      [0, { from: 700, to: 709 }, ['1.3']],
    ]);
    // A minus-strand HSP is named by its interval on the record, smaller end first, as NCBI's file names it.
    expect(plan.pieces.map(sequenceHeader)).toEqual(['chr1:100-149', 'chr1:1-5', 'chr1:110-130', 'chr1:700-709']);
  });

  it('whole: one sequence per record, at the place of its first HSP, listing every HSP chosen on it', () => {
    const plan = planExtraction(targets, WHOLE);
    expect(plan.pieces.map((p) => [p.position, p.interval.actual, p.hsps])).toEqual([
      [0, { from: 1, to: 1000 }, ['1.1', '1.2', '1.3']],
      [1, { from: 1, to: 40 }, ['2.1']],
    ]);
    expect(plan.pieces.map(sequenceHeader)).toEqual(['chr1', 'chr1']);
  });

  it('never joins records of different runs or rounds, even with the same ID, length and position', () => {
    const run2: RunRef = { ...BLASTN, runId: 'run-other', number: 9 };
    expect(planExtraction([target(a), target(a, run2), target(b)], WHOLE).pieces.map((p) => [p.runNumber, p.hsps])).toEqual([
      [3, ['1.1', '1.2']],
      [9, ['1.1']],
    ]);
    const inRound = (round: number, rank: number, s_start: number) => target(record(s_start, s_start + 8, { round, rank }), PSIBLAST);
    const both = [inRound(1, 0, 11), inRound(2, 0, 31), inRound(1, 1, 51), inRound(2, 1, 71)];
    const rounds = planExtraction(both, WHOLE);
    expect(rounds.pieces.map((p) => [p.round, p.hsps])).toEqual([
      [1, ['1.1', '1.2']],
      [2, ['1.1', '1.2']],
    ]);
    // Both rounds' sequences are of the same record, which is read once.
    expect(residueRequests(rounds).requests).toHaveLength(1);
    expect(planExtraction(both, HIT).pieces.map((p) => [p.round, sequenceHeader(p)])).toEqual([[1, 'chr1:11-19'], [2, 'chr1:31-39'], [1, 'chr1:51-59'], [2, 'chr1:71-79']]);
  });

  it('gives a round of 0 to an HSP without one, and names a one-letter HSP by its one position', () => {
    for (const round of [undefined, null, 0]) {
      const plan = planExtraction([target({ ...a, ...(round === undefined ? {} : { round }) })], HIT);
      expect([plan.pieces[0]!.round, sequenceHeader(plan.pieces[0]!)]).toEqual([0, 'chr1:100-149']);
    }
    expect(planExtraction([target(record(20, 20, { rank: 4 }))], HIT).pieces.map(sequenceHeader)).toEqual(['chr1:20-20']);
  });

  it('refuses HSPs that disagree about one record', () => {
    for (const shown of [{ id: 'chr1', length: 999 }, { id: 'chr2', length: 1000 }, { ...SUBJECT, foundAs: 0 }]) {
      expect(() => planExtraction([target(a), target(b, BLASTN, shown)], HIT)).toThrow('the HSPs on subject record 1 of run 3 disagree about the record');
    }
    // A database subject is counted by its OID.
    const inDatabase = (rank: number, length: number) => target(record(1, 9, { rank, s_idx: 6 }), DATABASE, { id: 'chr1', length });
    expect(() => planExtraction([inDatabase(0, 10), inDatabase(1, 11)], HIT)).toThrow('the HSPs on subject OID 6 of run 3 disagree about the record');
  });
});

describe('the flanks of a hit', () => {
  it('are on the axis of the record, left toward position 1, for a hit on either strand', () => {
    const plus = { from: 390, to: 530 };
    expect(written([target(record(400, 500))], flanking(10, 30))).toEqual([['chr1:390-530', plus, plus]]);
    expect(written([target(record(500, 400))], flanking(10, 30))).toEqual([['chr1:390-530', plus, plus]]);
  });

  it('count nucleotides on a translated subject (TBLASTN), and residues on a protein (BLASTX)', () => {
    const genome = { id: 'genome', length: 5000 };
    expect(written([target(record(900, 814), TBLASTN, genome)], flanking(14, 100))).toEqual([['genome:800-1000', { from: 800, to: 1000 }, { from: 800, to: 1000 }]]);
    expect(written([target(record(11, 40), BLASTX, { id: 'prot', length: 200 })], flanking(5, 7))).toEqual([['prot:6-47', { from: 6, to: 47 }, { from: 6, to: 47 }]]);
  });

  it('end where the record ends: the header has the interval written, and the plan keeps the one asked for', () => {
    const plan = planExtraction([target(record(5, 95, { s_idx: 1 }), BLASTN, { id: 's', length: 100 }), target(record(20, 1)), target(record(990, 960, { rank: 1 }))], flanking(10, 50));
    expect(plan.pieces.map((piece) => [sequenceHeader(piece), piece.interval])).toEqual([
      ['s:1-100', { requested: { from: -5, to: 145 }, actual: { from: 1, to: 100 }, clippedLeft: true, clippedRight: true }],
      ['chr1:1-70', { requested: { from: -9, to: 70 }, actual: { from: 1, to: 70 }, clippedLeft: true, clippedRight: false }],
      ['chr1:950-1000', { requested: { from: 950, to: 1040 }, actual: { from: 950, to: 1000 }, clippedLeft: false, clippedRight: true }],
    ]);
    // The longest flanks that the page takes: the ends asked for are still exact.
    expect(written([target(record(400, 500))], flanking(1e15, 1e15))).toEqual([['chr1:1-1000', { from: 400 - 1e15, to: 500 + 1e15 }, { from: 1, to: 1000 }]]);
  });

  it('of 0 on both sides give the sequences of the aligned file', () => {
    const targets = [target(record(100, 149)), target(record(130, 110, { rank: 1 }))];
    const [hit, none] = [planExtraction(targets, HIT), planExtraction(targets, flanking(0, 0))];
    expect(none.pieces.map((piece) => ({ ...piece, region: 'hit' }))).toEqual(hit.pieces);
    expect(none.pieces.map(sequenceHeader)).toEqual(hit.pieces.map(sequenceHeader));
    expect(residueRequests(none)).toEqual(residueRequests(hit));
  });

  it('that make two hits of a record overlap leave them two sequences, whose letters are read once', () => {
    const plan = planExtraction([target(record(100, 149)), target(record(200, 160, { rank: 1 }))], flanking(20, 20));
    expect(plan.pieces.map((piece) => [sequenceHeader(piece), piece.hsps])).toEqual([
      ['chr1:80-169', ['1.1']],
      ['chr1:140-220', ['1.2']],
    ]);
    expect(residueRequests(plan)).toEqual({
      requests: [{ runId: 'run-a', source: 'subject', position: 0, id: 'chr1', length: 1000, intervals: [{ from: 80, to: 220 }] }],
      requestOf: [0, 0],
    });
  });
});

describe('subjects of a database, and subjects found as a query', () => {
  const hsp = record(5, 24, { q_idx: 1, s_idx: 40_312 });

  it('reads a database subject by its OID from the database, also with flanks', () => {
    expect(target(hsp, DATABASE)).toMatchObject({ source: 'database', position: 40_312 });
    for (const [region, interval] of [[HIT, { from: 5, to: 24 }], [flanking(10, 6), { from: 1, to: 30 }]] as const) {
      const plan = planExtraction([target(hsp, DATABASE)], region);
      expect(plan.pieces.map(sequenceHeader)).toEqual([`chr1:${interval.from}-${interval.to}`]);
      expect(residueRequests(plan).requests).toEqual([{ runId: 'run-a', source: 'database', position: 40_312, id: 'chr1', length: 1000, intervals: [interval] }]);
    }
  });

  it('names a database subject without an ID by its OID', () => {
    expect(planExtraction([target(hsp, DATABASE, { id: '', length: 1000 })], HIT).pieces.map(sequenceHeader)).toEqual(['gnl|BL_ORD_ID|40312:5-24']);
  });

  it('reads the letters of a subject found as a query from that query, once for all that are found as it, also with flanks', () => {
    const found = { id: 'q4', length: 50, foundAs: 3 };
    // Two subject records with the ID and the letters of the fourth query.
    const targets = [target(hsp, BLASTN, found), target(record(31, 40, { s_idx: 2 }), BLASTN, found)];
    const plan = planExtraction(targets, HIT);
    expect(plan.pieces.map((p) => [p.position, p.source, p.foundAs, p.hsps, sequenceHeader(p)])).toEqual([
      [40_312, 'query', 3, ['2.1'], 'q4:5-24'],
      [2, 'query', 3, ['1.1'], 'q4:31-40'],
    ]);
    const request = { runId: 'run-a', source: 'query', position: 3, id: 'q4', length: 50 };
    expect(residueRequests(plan)).toEqual({ requests: [{ ...request, intervals: [{ from: 5, to: 24 }, { from: 31, to: 40 }] }], requestOf: [0, 0] });
    const wider = planExtraction(targets, flanking(10, 20));
    expect(wider.pieces.map(sequenceHeader)).toEqual(['q4:1-44', 'q4:21-50']);
    expect(residueRequests(wider)).toEqual({ requests: [{ ...request, intervals: [{ from: 1, to: 50 }] }], requestOf: [0, 0] });
  });
});

describe('record names', () => {
  it('names a record without an ID by its place, as BLAST names it, and a database subject by its OID', () => {
    expect(recordLabel('', { source: 'subject', position: 6 })).toBe('Subject_7');
    expect(recordLabel('', { source: 'database', position: 6 })).toBe('gnl|BL_ORD_ID|6');
    expect(recordLabel('seq1', { source: 'subject', position: 6 })).toBe('seq1');
    expect(planExtraction([target(record(3, 9), BLASTN, { id: '', length: 10 })], HIT).pieces.map(sequenceHeader)).toEqual(['Subject_1:3-9']);
  });

  it('keeps the header on one line whatever characters the ID has', () => {
    expect(recordLabel('a\x01b\tc\nd\re\x7ff\x85g é', { source: 'subject', position: 0 })).toBe('a b c d e f g é');
  });
});
