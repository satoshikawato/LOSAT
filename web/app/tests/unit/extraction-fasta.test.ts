// The FASTA file of an extraction, written as its letters are read (domain/extraction.ts `residueRequests` and
// `extractionFasta`, design §11.4): each record is asked for once whatever the number of its pieces, what is read
// together is bounded, and a sequence written as it is read has the bytes of one that was held.
import { describe, expect, it } from 'vitest';
import {
  EXTRACTION_READ_RECORDS,
  EXTRACTION_READ_RESIDUES,
  extractionFasta,
  extractionTarget,
  FASTA_LINE_WIDTH,
  lineWriter,
  planExtraction,
  residueRequests,
  sequenceHeader,
  type ExtractionOptions,
  type ExtractionPlan,
  type ReadResidues,
  type RecordTitle,
  type ResidueRequest,
  type RunRef,
} from '../../src/domain/extraction';

const RUN: RunRef = { runId: 'run-a', number: 2, program: 'blastn' };
const text = (bytes: Uint8Array) => new TextDecoder().decode(bytes);
const HIT: ExtractionOptions = { region: { kind: 'hit' }, join: 'separate', form: 'ncbi' };

/** Letters of a record, the same for the same record. */
const lettersOf = (length: number, record: number): Uint8Array =>
  Uint8Array.from({ length }, (_, i) => 'ACGTNRYKMS'.charCodeAt((i * 31 + record * 7 + ((i * i) >> 4)) % 10));

/** Records of 10,000, 500 and 2,000 letters; HSPs given as [record, start, end]. */
const LENGTHS = [10_000, 500, 2_000];
const RECORDS = LENGTHS.map(lettersOf);
function plan(hsps: ReadonlyArray<readonly [number, number, number]>, options = HIT, records = RECORDS): ExtractionPlan {
  const targets = hsps.map(([s_idx, s_start, s_end], rank) =>
    extractionTarget(RUN, { q_idx: 0, s_idx, rank, q_start: 1, q_end: 10, s_start, s_end, query_frame: null, subject_frame: null }, 'subject', {
      id: `r${s_idx}`,
      length: records[s_idx]!.length,
    }),
  );
  return planExtraction(targets, options);
}

/** A reader of `records` in chunks of `chunk` letters that do not end where a record or an interval ends. */
function reader(chunk = 7, records: readonly Uint8Array[] = RECORDS, titles: readonly RecordTitle[] = []) {
  const batches: (readonly ResidueRequest[])[] = [];
  let given = 0;
  let closed = 0;
  const read: ReadResidues = async function* (requests, onTitle) {
    batches.push(requests);
    requests.forEach(({ position }, k) => titles[position] !== undefined && onTitle?.(k, titles[position]));
    const all = Buffer.concat(requests.flatMap(({ position, intervals }) => intervals.map(({ from, to }) => records[position]!.subarray(from - 1, to))));
    try {
      for (let at = 0; at < all.length; at += chunk) {
        const part = Uint8Array.from(all.subarray(at, at + chunk));
        given += part.length;
        yield part;
      }
    } finally {
      closed++;
    }
  };
  return { read, batches, given: () => given, closed: () => closed };
}

async function blocks(file: AsyncIterable<Uint8Array>): Promise<Uint8Array[]> {
  const out: Uint8Array[] = [];
  for await (const block of file) out.push(block);
  return out;
}
const written = async (file: AsyncIterable<Uint8Array>) => text(Buffer.concat(await blocks(file)));

/**
 * The file as its definition says: each piece's header in NCBI's form (`>{id}:{from}-{to} ` for a record without a title,
 * the space kept, as BLAST+ 2.17.0 blastdbcmd writes it), and its letters 80 to a line.
 */
const expected = (p: ExtractionPlan, records: readonly Uint8Array[] = RECORDS): string =>
  p.pieces
    .map((piece) => {
      const { from, to } = piece.interval.actual;
      return `>${sequenceHeader(piece, 'ncbi')} \n${text(records[piece.position]!.subarray(from - 1, to)).replace(/.{1,80}/g, '$&\n')}`;
    })
    .join('');

describe('what an extraction reads', () => {
  it('asks for each record once, with the positions that its pieces need, in the order of first need', () => {
    const p = plan([
      [2, 1, 60],
      [0, 700, 709],
      [1, 5, 1],
      [0, 100, 149],
      [0, 140, 160],
      [0, 161, 170],
      [0, 172, 180],
      [2, 50, 55],
    ]);
    expect(residueRequests(p)).toEqual({
      requests: [
        { runId: 'run-a', source: 'subject', position: 2, id: 'r2', length: 2_000, intervals: [{ from: 1, to: 60 }] },
        { runId: 'run-a', source: 'subject', position: 0, id: 'r0', length: 10_000, intervals: [{ from: 100, to: 170 }, { from: 172, to: 180 }, { from: 700, to: 709 }] },
        { runId: 'run-a', source: 'subject', position: 1, id: 'r1', length: 500, intervals: [{ from: 1, to: 5 }] },
      ],
      requestOf: [0, 1, 2, 1, 1, 1, 1, 0],
    });
  });

  it('refuses sequences that disagree about the length of the record that both are read from', () => {
    const shown = (length: number) =>
      extractionTarget(RUN, { q_idx: 0, s_idx: length, rank: 0, q_start: 1, q_end: 2, s_start: 1, s_end: 2, query_frame: null, subject_frame: null }, 'subject', { id: 'q1', length, foundAs: 0 });
    expect(() => residueRequests(planExtraction([shown(10), shown(11)], HIT))).toThrow('the sequences of query record 1 of run 2 disagree about its length');
  });
});

describe('the FASTA file of an extraction', () => {
  it('has the pieces in their order, whatever the order of their positions and records, and reads each record once', async () => {
    const p = plan([
      [0, 9_990, 10_000],
      [1, 1, 500],
      [0, 200, 1],
      [2, 1_999, 1_000],
      [0, 100, 260],
      [1, 61, 120],
      [0, 1, 1],
    ]);
    for (const chunk of [1, 7, 60, 100_000]) {
      const { read, batches, closed } = reader(chunk);
      expect(await written(extractionFasta(p, read))).toBe(expected(p));
      // Asked for by rising position, whatever the order of first need.
      expect(batches.map((batch) => batch.map(({ position }) => position))).toEqual([[0, 1, 2]]);
      expect(new Set(batches[0])).toEqual(new Set(residueRequests(p).requests));
      expect(closed()).toBe(1);
    }
  });

  it('reads records together up to the bounds of letters and of records', async () => {
    const p = plan([
      [0, 1, 600],
      [1, 1, 300],
      [2, 1, 61],
      [0, 601, 660],
    ]);
    const positions = async (maxResidues?: number, maxRecords?: number) => {
      const { read, batches } = reader();
      expect(await written(extractionFasta(p, read, maxResidues, maxRecords))).toBe(expected(p));
      return batches.map((batch) => batch.map((request) => request.position));
    };
    expect(await positions()).toEqual([[0, 1, 2]]);
    // 660 letters of record 0, 300 and 61: 1,021.
    expect(await positions(960)).toEqual([[0, 1], [2]]);
    expect(await positions(1_040)).toEqual([[0, 1, 2]]);
    expect(await positions(960, 1)).toEqual([[0], [1], [2]]);
    // Record 0 needs more than one read, and is held, as a later piece needs it too.
    expect(await positions(640)).toEqual([[0], [1, 2]]);
    expect(EXTRACTION_READ_RESIDUES % FASTA_LINE_WIDTH.ncbi).toBe(0);
    expect(EXTRACTION_READ_RESIDUES).toBeGreaterThan(4_000_000);
    expect(EXTRACTION_READ_RECORDS).toBe(100_000);
  });

  it('asks for the records of each input of each run one after another, by rising position', async () => {
    const targets = (['run-b', 'run-a'] as const).flatMap((runId, r) =>
      [2, 0, 1].flatMap((position, rank) =>
        (['subject', 'query'] as const).map((role) => {
          const { length } = RECORDS[position]!;
          const from = 1 + r * 5 + rank * 7 + (role === 'query' ? 3 : 0);
          const hsp = { q_idx: position, s_idx: position, rank, q_start: from, q_end: from + 70, s_start: from, s_end: from + 70, query_frame: null, subject_frame: null };
          return extractionTarget({ runId, number: r + 1, program: 'blastn' }, hsp, role, { id: `${role}${position}`, length });
        }),
      ),
    );
    const p = planExtraction(targets, HIT);
    const { read, batches } = reader(50);
    expect(await written(extractionFasta(p, read))).toBe(expected(p));
    expect(batches.map((batch) => batch.map(({ runId, source, position }) => `${runId} ${source} ${position}`))).toEqual([
      ['run-a', 'run-b'].flatMap((runId) => ['query', 'subject'].flatMap((source) => [0, 1, 2].map((position) => `${runId} ${source} ${position}`))),
    ]);
  });

  it('says how many of the records have all their letters, as they are read', async () => {
    const told = async (p: ExtractionPlan, chunk: number, maxResidues: number) => {
      const counts: Array<readonly [read: number, of: number]> = [];
      await written(extractionFasta(p, reader(chunk).read, maxResidues, undefined, (read, of) => counts.push([read, of])));
      return counts;
    };
    // 660 letters of record 0 and 300 of record 1 are read together, then 61 of record 2.
    const p = plan([[0, 1, 600], [1, 1, 300], [2, 1, 61], [0, 601, 660]]);
    expect(await told(p, 659, 960)).toEqual([[0, 3], [2, 3], [3, 3]]);
    expect(await told(p, 660, 960)).toEqual([[0, 3], [1, 3], [2, 3], [3, 3]]);
    // Written as they are read.
    expect(await told(plan([[0, 1, 10_000], [1, 1, 500]]), 100, 80)).toEqual([[0, 2], [1, 2], [2, 2]]);
  });

  it('writes a sequence as it is read with the same bytes as from held letters', async () => {
    for (const [from, to] of [
      [1, 10_000],
      [7, 9_999],
      [1, 961],
      [1, 960],
      [9_999, 40],
    ] as const) {
      const p = plan([[0, from, to]]);
      for (const chunk of [1, 79, 80, 81, 4_096]) {
        const streamed = reader(chunk);
        expect(await written(extractionFasta(p, streamed.read, 80))).toBe(expected(p));
        expect(streamed.batches).toHaveLength(1);
        const held = reader(chunk);
        expect(await written(extractionFasta(p, held.read, 10_080))).toBe(expected(p));
      }
    }
  });

  it('holds no more of a long sequence than what it was given: it writes each part before it asks for the next', async () => {
    const p = plan([[0, 1, 10_000], [1, 1, 500]], { region: { kind: 'whole' }, join: 'separate', form: 'ncbi' });
    const { read, given } = reader(500);
    let out = 0;
    for await (const block of extractionFasta(p, read, 960)) {
      out += block.filter((byte) => byte >= 0x41 && byte <= 0x5a).length;
      expect(given() - out).toBeLessThanOrEqual(500);
      expect(block.length).toBeLessThanOrEqual(520);
    }
    expect(given()).toBe(10_500);
  });

  it('writes a long held sequence in blocks of whole lines', async () => {
    const p = plan([[0, 1, 10_000], [0, 5, 9_000]]);
    const { read, batches } = reader(3_000);
    const file = await blocks(extractionFasta(p, read, 960));
    expect(text(Buffer.concat(file))).toBe(expected(p));
    expect(batches).toHaveLength(1);
    expect(Math.max(...file.map((block) => block.length))).toBe(960 + 12);
  });

  it('writes many pieces of one record from one reading of it', async () => {
    const p = plan(Array.from({ length: 5_000 }, (_, i) => [0, ((i * 7_919) % 9_900) + 1, ((i * 7_919) % 9_900) + 100] as const));
    const { read, batches, given } = reader(4_096);
    expect(await written(extractionFasta(p, read))).toBe(expected(p));
    expect(batches.map((batch) => batch.length)).toEqual([1]);
    expect(given()).toBeLessThanOrEqual(10_000);
  });

  it("ends each header with its record's title as the record has it", async () => {
    // The second is not UTF-8, and has a TAB and a DEL, which outfmt 0 leaves out; the third record has no title.
    const titles = [Uint8Array.from(Buffer.from('first; two words  3')), Uint8Array.of(0x4d, 0xfc, 0x09, 0x6c, 0x7f, 0x6c), new Uint8Array()];
    const hsps = [[2, 1, 6], [1, 1, 4], [0, 1, 300], [1, 9, 6]] as const;
    for (const maxResidues of [FASTA_LINE_WIDTH.ncbi, undefined]) {
      const p = plan(hsps);
      const { read, batches } = reader(7, RECORDS, titles);
      const file = Buffer.concat(await blocks(extractionFasta(p, read, maxResidues)));
      const headers = file.toString('latin1').split('\n').filter((line) => line.startsWith('>'));
      expect(headers).toEqual([
        `>${sequenceHeader(p.pieces[0]!, 'ncbi')} `,
        `>${sequenceHeader(p.pieces[1]!, 'ncbi')} M\u00fc ll`,
        `>${sequenceHeader(p.pieces[2]!, 'ncbi')} first; two words  3`,
        `>${sequenceHeader(p.pieces[3]!, 'ncbi')} M\u00fc ll`,
      ]);
      // With 80 letters at once, the 300 of the first record are written as they are read.
      expect(batches.map((batch) => batch.map(({ id }) => id))).toEqual(maxResidues === undefined ? [['r0', 'r1', 'r2']] : [['r1', 'r2'], ['r0']]);
      expect(await written(extractionFasta(p, reader().read, maxResidues))).toBe(expected(p));
    }
  });

  it("writes the Candidates tab's form: its header, the title without the spaces around it, 60 letters a line", async () => {
    const titles = [Uint8Array.from(Buffer.from('  spaced   title ')), new Uint8Array()];
    const p = plan([[0, 1, 130], [1, 1, 4]], { ...HIT, form: 'candidates' });
    const lines = text(Buffer.concat(await blocks(extractionFasta(p, reader(7, RECORDS, titles).read)))).split('\n');
    expect(lines.filter((line) => line.startsWith('>'))).toEqual([`>${sequenceHeader(p.pieces[0]!, 'candidates')} spaced   title`, `>${sequenceHeader(p.pieces[1]!, 'candidates')}`]);
    expect(lines[0]).toMatch(/^>r0:1-130 run=\d+ subject_record=1 length=\d+ unit=nt hsps=1\.1 hit_strand=plus spaced {3}title$/);
    expect(lines.slice(1, 4).map((line) => line.length)).toEqual([60, 60, 10]);
  });

  it('writes a sequence of a database without IDs of its own: whole, `>` and its definition line; an interval, its title after the ID that the results show', async () => {
    // Made without -parse_seqids (DB6, 2026-12-23): blastdbcmd 2.17.0 -entry writes `>` and the line as the database keeps it
    // (`> s1 first subject`, `>`); an interval takes the form of DECISIONS 69 with the ID that the results show, and as the
    // title the line after the spaces it begins with, without that ID and the one space after it (`s4  two spaces`:
    // ` two spaces`, as before), or whole where it does not begin with the ID (the lead's answer, 2026-12-23, DB6B). NCBI
    // BLAST+ 2.17.0 shows `BL_ORD_ID:1` (BLASTN) or `unnamed` (BLASTP) for an empty line, `gnl|BL_ORD_ID|{oid}` for one of
    // spaces and `a` for `TPA: a third party` (-outfmt "6 sseqid stitle", step DB6's probe T/scratch/DB6/ncbi/tpa.*).
    const shown = [
      [' s1 first subject', 's1'],
      ['', 'BL_ORD_ID:1'],
      ['   ', 'gnl|BL_ORD_ID|2'],
      ['TPA: a third party', 'a'],
      ['s4  two spaces ', 's4'],
      ['', 'unnamed'],
      ['c6\tafter\u007f a tab', 'c6'],
    ] as const;
    const records = shown.map((_, i) => lettersOf(100, i));
    const titles: RecordTitle[] = shown.map(([line]) => ({ alone: Uint8Array.from(Buffer.from(line, 'latin1')) }));
    const headers = async (options: ExtractionOptions) => {
      const targets = shown.map(([, id], s_idx) =>
        extractionTarget({ ...RUN, database: true }, { q_idx: 0, s_idx, rank: s_idx, q_start: 1, q_end: 8, s_start: 2, s_end: 9, query_frame: null, subject_frame: null }, 'subject', { id, length: 100 }),
      );
      const file = await written(extractionFasta(planExtraction(targets, options), reader(7, records, titles).read));
      return file.split('\n').filter((line) => line.startsWith('>'));
    };
    expect(await headers({ region: { kind: 'whole' }, join: 'separate', form: 'ncbi' })).toEqual(['> s1 first subject', '>', '>   ', '>TPA: a third party', '>s4  two spaces ', '>', '>c6 after a tab']);
    expect(await headers(HIT)).toEqual([
      '>s1:2-9 first subject',
      '>BL_ORD_ID:1:2-9',
      '>gnl|BL_ORD_ID|2:2-9',
      '>a:2-9 TPA: a third party',
      '>s4:2-9  two spaces ',
      '>unnamed:2-9',
      '>c6:2-9 after a tab',
    ]);
    // The Candidates tab's form has the interval in each header, also of a whole sequence: the title after the ID, as an
    // interval's, without the spaces around it.
    for (const region of [{ kind: 'hit' }, { kind: 'whole' }] as const) {
      const candidates = await headers({ region, join: 'separate', form: 'candidates' });
      expect(candidates.map((line) => line.slice(0, line.indexOf(' run=')))).toEqual(shown.map(([, id]) => `>${id}:${region.kind === 'hit' ? '2-9' : '1-100'}`));
      expect(candidates.map((line) => /hit_strand=plus(.*)$/.exec(line)![1])).toEqual([' first subject', '', '', ' TPA: a third party', ' two spaces', '', ' after a tab']);
    }
  });

  it('fails where the reader gives fewer or more letters than were asked for, held or written as read', async () => {
    const p = plan([[0, 1, 600]]);
    const giving = (count: number): ReadResidues =>
      async function* () {
        for (let left = count; left > 0; left -= 100) yield lettersOf(Math.min(100, left), 0);
      };
    for (const maxResidues of [80, 640]) {
      await expect(written(extractionFasta(p, giving(599), maxResidues))).rejects.toThrow('the records gave 599 of the 600 letters of the extraction');
      await expect(written(extractionFasta(p, giving(700), maxResidues))).rejects.toThrow('the records gave more than 600 of the 600 letters of the extraction');
      await expect(written(extractionFasta(p, giving(0), maxResidues))).rejects.toThrow('the records gave 0 of the 600 letters');
      const failing: ReadResidues = async function* () {
        yield lettersOf(100, 0);
        throw new Error('the record cannot be read');
      };
      await expect(written(extractionFasta(p, failing, maxResidues))).rejects.toThrow('the record cannot be read');
    }
  });

  it('ends the reading when the writer of the file stops', async () => {
    const p = plan([[0, 1, 10_000]]);
    const { read, given, closed } = reader(100);
    let count = 0;
    for await (const block of extractionFasta(p, read, 960)) if (block.length > 0 && ++count === 3) break;
    expect([given(), closed()]).toEqual([200, 1]);
  });

  it('refuses a read that is not a whole number of lines, and writes nothing for no pieces', async () => {
    const p = plan([[0, 1, 10]]);
    for (const bad of [1000, 60, 79, 0, -80, 80.5]) await expect(written(extractionFasta(p, reader().read, bad))).rejects.toThrow(RangeError);
    const none = reader();
    expect(await written(extractionFasta({ pieces: [], form: 'ncbi', notes: [] }, none.read))).toBe('');
    expect(none.batches).toEqual([]);
  });

  it('breaks letters into lines wherever their chunks end', () => {
    const lines = lineWriter(2);
    const encoder = new TextEncoder();
    expect(['A', 'BCD', '', 'E'].map((letters) => text(lines.write(encoder.encode(letters))))).toEqual(['A', 'B\nCD\n', '', 'E']);
    expect([text(lines.end()), text(lines.end())]).toEqual(['\n', '']);
    expect(() => lineWriter(0)).toThrow(RangeError);
  });
});
