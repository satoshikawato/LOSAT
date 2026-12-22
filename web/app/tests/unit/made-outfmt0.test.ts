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
    // A text of several 64 KiB parts (`push` decodes a piece in parts): whole, in pieces of 512 KiB as the results read it,
    // or in small pieces, the same index.
    const many = Array.from({ length: 1200 }, (_, k) => heading(`s${k} subject ${k}`) + section([1, 10 + (k % 40)], [k + 1, k + 10 + (k % 40)]));
    const long = 'BLASTN 2.17.0+\n\n\nQuery= q0\n\nLength=100\n\n\n' + many.join('') + FOOTER;
    const all = bytes(long);
    expect(all.length).toBeGreaterThan(3 * 64 * 1024);
    const whole = indexMadeOutfmt0(all, false);
    expect(whole[0]!.blocks[0]!.subjects.map((s) => long.slice(s.start, s.end))).toEqual(many.map((_, k) => heading(`s${k} subject ${k}`)));
    expect(whole[0]!.blocks[0]!.subjects.at(-1)!.sections[0]!.query).toEqual([1, 10 + (1199 % 40)]);
    for (const size of [1000, 65537, 512 * 1024]) {
      const indexer = new MadeOutfmt0Indexer(false);
      for (let i = 0; i < all.length; i += size) indexer.push(all.subarray(i, i + size));
      expect(indexer.end()).toEqual(whole);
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

  // NCBI's bytes (tests/unit/fixtures/made-outfmt0, NCBI BLAST+ 2.17.0; main's native LOSAT writes the same bytes but
  // its version lines). negative-*: T/probe/d of line WPUB-COLTITLE (tools/probe_d.py: five entries of 1 to 3 definition
  // lines), `blastp -query q.fa -db md -max_hsps 1 -negative_seqidlist neg.txt` (AAA00004.1; db mt and
  // `-negative_taxids 10090 -no_taxid_expansion` for negative-taxids) and blast_formatter -num_descriptions 0
  // -num_alignments 100 (-html) on its -outfmt 11. wraps.*: the same on a database whose titles wrap into lines that start
  // with `>`, `Query=`, `Length=`, ` Score =`, `Results from round`, an empty line, titles that end with spaces, and an
  // entry of 10 lines (-html: "7 more sequence titles"). wrapped-query-title.*: blastn -subject, a query title of `>ab0
  // >ab1 ...` (review MAIN round 1, B2), blast_formatter -outfmt 0 -num_descriptions 0 (-html).
  const ncbi = (name: string) => new Uint8Array(readFileSync(join(import.meta.dirname, 'fixtures/made-outfmt0', name)));
  const linesOf = (name: string, html: boolean) =>
    indexMadeOutfmt0(ncbi(name), html).flatMap((query) => query.blocks.flatMap((block) => block.subjects.map((subject) => subject.definitionLines)));

  it('counts the definition lines of a heading as NCBI writes them: the first after `>`, each other after a space', () => {
    // A heading of three lines is `>AAA00004.1 zero\n AAA00005.1 one\n AAA00006.1 two\nLength=90`.
    expect(linesOf('negative-seqidlist.formatter.txt', false)).toEqual([3, 3, 2, 2, 1]);
    expect(linesOf('negative-seqidlist.formatter.html', true)).toEqual([3, 3, 2, 2, 1]);
    // The search's own text leaves out the line that the list excludes (AAA00004.1), and -negative_taxids those of the taxon.
    expect(linesOf('negative-seqidlist.search.txt', false)).toEqual([3, 2, 2, 2, 1]);
    expect(linesOf('negative-taxids.search.txt', false)).toEqual([1, 2, 1, 1, 1]);
    const [query] = indexMadeOutfmt0(ncbi('negative-seqidlist.formatter.txt'), false);
    const map = mapMadeOutfmt0([query!], indexOf(([81, 41, 61, 21, 1] as const).map((q, rank) => record(0, rank, rank, [q, q + 89, 1, 90]))));
    expect([...map.definitionLines]).toEqual([3, 3, 2, 2, 1]);
  });

  it("counts a title's wrapped lines (`s_WrapOutputLine`: after the first space at or after each 60th byte) with its line, whatever they start with", () => {
    const text = ncbi('wraps.formatter.txt');
    expect(linesOf('wraps.formatter.txt', false)).toEqual([1, 5, 10]);
    // -html: the "more sequence titles" line is not a definition line.
    expect(linesOf('wraps.formatter.html', true)).toEqual([1, 5, 10]);
    const latin1 = new TextDecoder('latin1').decode(text);
    const [query] = indexMadeOutfmt0(text, false);
    const subjects = query!.blocks[0]!.subjects;
    // Lines that start with `>`, ` Score =`, `Query=`, `Length=` or `Results from round` inside a title stay in its heading.
    expect(subjects.map((subject) => latin1.slice(subject.start, subject.end).split('\n')[0]!.slice(0, 11))).toEqual(['>AAA00001.1', '>AAA00004.1', '>AAB00000.1']);
    expect(subjects.map((subject) => latin1.slice(subject.start, subject.end).endsWith('\nLength=90\n\n'))).toEqual([true, true, true]);
    expect(subjects.map((subject) => subject.sections.length)).toEqual([1, 1, 1]);
    expect(latin1.slice(subjects[0]!.start, subjects[0]!.end)).toContain('\n>only one line ');
    expect(latin1.slice(subjects[1]!.start, subjects[1]!.end)).toContain('\nQuery= z ');
  });

  it("opens no heading in a query's title: its wrapped lines that start with `>` are the query's", () => {
    for (const [name, html] of [
      ['wrapped-query-title.formatter.txt', false],
      ['wrapped-query-title.formatter.html', true],
    ] as const) {
      const text = new TextDecoder('latin1').decode(ncbi(name));
      const queries = indexMadeOutfmt0(ncbi(name), html);
      const subjects = queries.flatMap((query) => query.blocks.flatMap((block) => block.subjects));
      expect(subjects.map((subject) => text.slice(subject.start, subject.end).replace(/<[^>]*>/g, '').slice(0, 14)), name).toEqual([
        '> s2 subject 2',
        '> s1 subject 1',
        '> s0 subject 0',
      ]);
      expect(subjects.map((subject) => subject.definitionLines), name).toEqual([1, 1, 1]);
    }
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
    const wide = 'Query= é\n\nLength=100\n\n\n' + html.slice(html.indexOf('><a'));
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
