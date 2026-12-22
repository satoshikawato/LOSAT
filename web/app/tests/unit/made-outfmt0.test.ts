// The index of the outfmt 0 text that blast_formatter makes from a run's archive (domain/made-outfmt0.ts): its
// subject headings and HSP sections, with the boundaries of the engine's `out0_subject` and `out0` ranges, and their
// match to the run's records by order, checked by each section's coordinates. With LOSAT_WEB_REACTORS the index of
// the engine's own outfmt 0 gives the ranges that its HSP records hold.
import { readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { describe, expect, it } from 'vitest';
import { instantiateSerial } from 'losat';
import type { HspRecord } from 'losat/ports';
import { findReactors } from '../../build/reactors';
import { hspTable, type HspSummary } from '../../src/domain/hsp-table';
import { indexMadeOutfmt0, largestHitList, mapMadeOutfmt0, MadeOutfmt0Indexer } from '../../src/domain/made-outfmt0';
import { buildResultIndex } from '../../src/domain/result-index';
import { ROLE_QUERY, ROLE_SUBJECT } from '../../../packages/losat/src/infra/reactor/abi';

const bytes = (text: string) => new TextEncoder().encode(text);

/** An HSP section as NCBI writes it: score lines, one alignment block, and the two blank lines after it. */
function section(q: readonly [number, number], s: readonly [number, number], strand = 'Plus/Plus'): string {
  return (
    ` Score = 50.0 bits (25),  Expect = 1e-10\n Identities = 25/25 (100%), Gaps = 0/25 (0%)\n Strand=${strand}\n\n` +
    `Query  ${q[0]}  ACGTACGTAC  ${q[1]}\n       ||||||||||\nSbjct  ${s[0]}  ACGTACGTAC  ${s[1]}\n\n\n`
  );
}

const heading = (title: string) => `> ${title}\nLength=500\n\n`;
const FOOTER = '\nLambda      K        H\n    1.33    0.621     1.12 \n\nEffective search space used: 1000\n\n\n';

function record(q: number, s: number, rank: number, coords: readonly [number, number, number, number], round = 0): HspSummary {
  return {
    index: 0,
    q_idx: q,
    s_idx: s,
    rank,
    raw_score: 25,
    bit_score: 50,
    e_value: 1e-10,
    q_start: coords[0],
    q_end: coords[1],
    s_start: coords[2],
    s_end: coords[3],
    query_frame: null,
    subject_frame: null,
    out6: null,
    out0: null,
    out0_subject: null,
    round,
  };
}

const indexOf = (records: readonly HspSummary[]) => buildResultIndex(hspTable(records.map((r, index) => ({ ...r, index }))));

describe('the made outfmt 0 text: index', () => {
  const s1 = heading('s1 first subject') + section([1, 50], [101, 150]) + section([60, 80], [300, 280], 'Plus/Minus');
  const s0 = heading('s0 other') + section([5, 45], [1, 41]);
  const text =
    'BLASTN 2.17.0+\n\n\nQuery= q0\n\nLength=100\n\n\n' +
    s1 +
    s0 +
    FOOTER +
    'Query= q1\n\nLength=100\n\n\n***** No hits found *****\n\n' +
    FOOTER +
    'Query= q2\n\nLength=100\n\n\n' +
    heading('s2 third') +
    section([7, 30], [9, 32]) +
    FOOTER;

  it('finds headings and sections of each query with hits, with the boundaries of the engine ranges, in pieces of any size', () => {
    const queries = indexMadeOutfmt0(bytes(text), false);
    expect(queries).toHaveLength(2);
    const [first, third] = queries.map((q) => q.blocks[0]!.subjects);
    const at = (needle: string) => text.indexOf(needle);
    expect(first!.map((s) => text.slice(s.start, s.end))).toEqual([heading('s1 first subject'), heading('s0 other')]);
    expect(first![0]!.sections.map((s) => text.slice(s.start, s.end))).toEqual([section([1, 50], [101, 150]), section([60, 80], [300, 280], 'Plus/Minus')]);
    // The last section of a query ends after its two blank lines: the footer's blank line is not in it.
    expect(text.slice(first![1]!.sections[0]!.start, first![1]!.sections[0]!.end)).toBe(section([5, 45], [1, 41]));
    expect(first![1]!.sections[0]!.end).toBe(at(FOOTER));
    expect(third![0]!.sections[0]!.query).toEqual([7, 30]);
    expect(first![0]!.sections[1]!.subject).toEqual([300, 280]);
    for (const size of [1, 7, 64]) {
      const indexer = new MadeOutfmt0Indexer(false);
      const all = bytes(text);
      for (let i = 0; i < all.length; i += size) indexer.push(all.subarray(i, i + size));
      expect(indexer.end()).toEqual(queries);
    }
  });

  it('maps subjects by order and checks each section against its record; a minus strand as written', () => {
    const index = indexOf([
      record(0, 1, 0, [1, 50, 101, 150]),
      record(0, 1, 1, [60, 80, 300, 280]),
      record(0, 0, 2, [5, 45, 1, 41]),
      record(2, 2, 0, [7, 30, 9, 32]),
    ]);
    const map = mapMadeOutfmt0(indexMadeOutfmt0(bytes(text), false), index);
    const shown = (row: number) => text.slice(map.sectionStart[row], map.sectionEnd[row]);
    expect(shown(1)).toBe(section([60, 80], [300, 280], 'Plus/Minus'));
    expect(text.slice(map.headingStart[2], map.headingEnd[2])).toBe(heading('s0 other'));
    expect(text.slice(map.headingStart[3], map.headingEnd[3])).toBe(heading('s2 third'));
    expect(map.unmatched.size).toBe(0);
    expect(largestHitList(index)).toBe(2);
  });

  it('gives no text to a subject whose sections do not show its records, and counts it', () => {
    const index = indexOf([
      record(0, 1, 0, [1, 50, 101, 150]),
      record(0, 1, 1, [60, 80, 300, 281]),
      record(0, 0, 2, [5, 45, 1, 41]),
      record(2, 2, 0, [7, 30, 9, 32]),
    ]);
    const map = mapMadeOutfmt0(indexMadeOutfmt0(bytes(text), false), index);
    expect([...map.headingStart.slice(0, 2)]).toEqual([-1, -1]);
    expect([...map.sectionStart.slice(0, 2)]).toEqual([-1, -1]);
    expect(map.sectionStart[2]).toBeGreaterThan(0);
    expect(map.unmatched).toEqual(new Map([['0:0', 1]]));
    // A subject with another number of sections than records is not matched either.
    const fewer = mapMadeOutfmt0(indexMadeOutfmt0(bytes(text), false), indexOf([record(0, 1, 0, [1, 50, 101, 150]), record(0, 0, 1, [5, 45, 1, 41])]));
    expect(fewer.headingStart[0]).toBe(-1);
    expect(fewer.unmatched).toEqual(new Map([['0:0', 1]]));
  });

  it('counts the definition lines of a heading', () => {
    const several = 'Query= q0\n\nLength=100\n\n\n>AAA00004.1 zero\n>AAA00005.1 one\nLength=500\n\n' + section([1, 50], [101, 150]) + FOOTER;
    const [query] = indexMadeOutfmt0(bytes(several), false);
    expect(query!.blocks[0]!.subjects[0]!.definitionLines).toBe(2);
    const map = mapMadeOutfmt0([query!], indexOf([record(0, 0, 0, [1, 50, 101, 150])]));
    expect(map.definitionLines[0]).toBe(2);
  });

  it('reads PSI-BLAST rounds: each round is a block of its query, matched by its number', () => {
    const round = (n: number, subjects: string) => `Results from round ${n}\n\n\nQuery= q0\n\nLength=100\n\n\n${subjects}${FOOTER}`;
    const psi =
      round(1, heading('s0 a') + section([1, 50], [101, 150])) + round(2, heading('s1 b') + section([2, 40], [3, 41]) + heading('s0 a') + section([1, 50], [101, 150]));
    const queries = indexMadeOutfmt0(bytes(psi), false);
    expect(queries).toHaveLength(1);
    expect(queries[0]!.blocks.map((b) => [b.round, b.subjects.length])).toEqual([
      [1, 1],
      [2, 2],
    ]);
    const index = indexOf([record(0, 0, 0, [1, 50, 101, 150], 1), record(0, 1, 0, [2, 40, 3, 41], 2), record(0, 0, 1, [1, 50, 101, 150], 2)]);
    const map = mapMadeOutfmt0(queries, index);
    expect(psi.slice(map.headingStart[1], map.headingEnd[1])).toBe(heading('s1 b'));
    expect(map.unmatched.size).toBe(0);
  });

  it('indexes the HTML bytes of a text made with -html', () => {
    const html =
      '<HTML>\n<PRE>\n<b>Query=</b> q0\n\nLength=100\n\n\n><a name=Subject_1></a> s0 a\nLength=500\n\n' +
      section([1, 50], [101, 150]).replace('Query  1', '<b>Query</b>  1') +
      FOOTER +
      '</PRE>\n</BODY>\n';
    const [query] = indexMadeOutfmt0(bytes(html), true);
    const subject = query!.blocks[0]!.subjects[0]!;
    expect(html.slice(subject.start, subject.end)).toBe('><a name=Subject_1></a> s0 a\nLength=500\n\n');
    expect(subject.sections[0]!.query).toEqual([1, 50]);
    // Offsets are bytes: a title of two-byte characters before the heading moves it by its bytes.
    const wide = 'Query= é\n\n' + html.slice(html.indexOf('><a'));
    const [moved] = indexMadeOutfmt0(bytes(wide), true);
    expect(moved!.blocks[0]!.subjects[0]!.start).toBe(bytes(wide.slice(0, wide.indexOf('><a'))).length);
  });
});

const reactors = findReactors();
const ENGINE = resolve(import.meta.dirname, '../../../../LOSAT');

describe.skipIf(reactors === undefined)("the index of the engine's own outfmt 0 gives its records' ranges", () => {
  // -num_alignments 1 leaves subjects without outfmt 0 text in every query with several (multi_subject.fasta: 6 subjects).
  const cases: readonly (readonly string[])[] = [
    ['blastn', '-num_alignments', '1'],
    ['blastn', '-num_alignments', '1', '-html'],
    ['blastn', '-num_alignments', '1', '-line_length', '30'],
    ['tblastx', '-num_alignments', '1'],
  ];
  it.each(cases.map((words) => [words.join(' '), words] as const))('%s', async (_name, words) => {
    const { abi } = await instantiateSerial(new WebAssembly.Module(reactors!.serial.bytes as BufferSource));
    const query = readFileSync(join(ENGINE, 'tests/fasta/outfmt0/multi_query.fasta'));
    const subject = readFileSync(join(ENGINE, 'tests/fasta/outfmt0/multi_subject.fasta'));
    const argv = [words[0]!, '-query', 'q.fa', '-subject', 's.fa', ...words.slice(1), '-num_threads', '1'];
    const q = abi.register(words[0]!, ROLE_QUERY, true, false, query);
    const s = abi.register(words[0]!, ROLE_SUBJECT, true, false, subject);
    const parts = new Map<number, Uint8Array[]>();
    try {
      abi.run(argv, q.handle, s.handle, (stream, chunk) => parts.set(stream, [...(parts.get(stream) ?? []), chunk.slice()]));
    } finally {
      abi.release(q.handle);
      abi.release(s.handle);
    }
    const out0 = Buffer.concat(parts.get(0) ?? []);
    const records = Buffer.concat(parts.get(1) ?? [])
      .toString()
      .split('\n')
      .filter((line) => line.trim() !== '')
      .map((line) => JSON.parse(line) as HspRecord);
    const table = hspTable(records);
    const map = mapMadeOutfmt0(indexMadeOutfmt0(out0, words.includes('-html')), buildResultIndex(table));
    let linked = 0;
    for (let row = 0; row < table.count; row++) {
      if (table.out0Start[row]! < 0) {
        // The engine's text has no section for it: nothing is attached to it.
        expect([map.headingStart[row], map.sectionStart[row]], `row ${row}`).toEqual([-1, -1]);
        continue;
      }
      linked++;
      expect([map.headingStart[row], map.headingEnd[row], map.sectionStart[row], map.sectionEnd[row]], `row ${row}`).toEqual([
        table.out0SubjectStart[row],
        table.out0SubjectEnd[row],
        table.out0Start[row],
        table.out0End[row],
      ]);
    }
    expect(linked).toBeGreaterThan(0);
  }, 120_000);
});
