// The index of the outfmt 0 text that blast_formatter makes from a run's archive (domain/made-outfmt0.ts): its
// subject headings and HSP sections, with the boundaries of the engine's `out0_subject` and `out0` ranges, and their
// match to the run's records by order, checked by each section's coordinates. With LOSAT_WEB_REACTORS the index of
// the engine's own outfmt 0 gives the ranges that its HSP records hold, and the text that blast_formatter makes from an
// engine run's archive gives the rows past its stored outfmt 0 their sections (frames) and their rounds' blocks (PSI-BLAST).
import { readdirSync, readFileSync } from 'node:fs';
import { basename, dirname, join, resolve } from 'node:path';
import { describe, expect, it } from 'vitest';
import { instantiateSerial, RunDirectory } from 'losat';
import { ARCHIVE_STREAM, parseToolDescription } from 'losat/domain';
import type { HspRecord } from 'losat/ports';
import { findReactors } from '../../build/reactors';
import { frame, hspTable, type HspSummary } from '../../src/domain/hsp-table';
import { indexMadeOutfmt0, largestHitList, mapMadeOutfmt0, MadeOutfmt0Indexer, withoutTags } from '../../src/domain/made-outfmt0';
import { buildResultIndex } from '../../src/domain/result-index';
import { alignmentsFormatterArgv } from '../../src/domain/tool-argv';
import BLAST_FORMATTER_XMLHELP_DOC from '../../src/infra/fake/blast_formatter-xmlhelp.json';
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

describe('withoutTags', () => {
  it('takes out each `<` to the next `>` and keeps a `<` that no `>` follows', () => {
    expect(withoutTags('a<b>c</b>d<e')).toBe('acd<e');
    expect(withoutTags('<<a\nb>>x<>')).toBe('>x');
    expect(withoutTags('no tag > here')).toBe('no tag > here');
  });
});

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
    // A longer text, whole, in pieces of 512 KiB as the results read it (results.ts `MADE_PIECE`), or in other pieces: the
    // same index wherever the boundaries fall.
    const many = Array.from({ length: 1200 }, (_, k) => heading(`s${k} subject ${k}`) + section([1, 10 + (k % 40)], [k + 1, k + 10 + (k % 40)]));
    const long = 'BLASTN 2.17.0+\n\n\nQuery= q0\n\nLength=100\n\n\n' + many.join('') + FOOTER;
    const all = bytes(long);
    expect(all.length).toBeGreaterThan(3 * 65537);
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
  // >ab1 ...` (review MAIN round 1, B2), blast_formatter -outfmt 0 -num_descriptions 0 (-html). negative-taxids.strategy.*:
  // `blastp -import_search_strategy` of the -export_search_strategy of the negative-taxids search (its NegativeTaxidList;
  // review MAIN round 2, R2-1), and blast_formatter -num_descriptions 0 on its -outfmt 11 (made-seqids' strategy.asn).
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
    // A search of -import_search_strategy applies the strategy's list, with no -negative_* word in its argv; blast_formatter
    // on its archive writes every line.
    expect(linesOf('negative-taxids.strategy.search.txt', false)).toEqual([1, 2, 1, 1, 1]);
    expect(linesOf('negative-taxids.strategy.formatter.txt', false)).toEqual([3, 3, 2, 2, 1]);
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
      expect(subjects.map((subject) => withoutTags(text.slice(subject.start, subject.end)).slice(0, 14)), name).toEqual([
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

const BF_DESC = parseToolDescription(BLAST_FORMATTER_XMLHELP_DOC.xml);
const latin1 = (bytes: Uint8Array, start: number, end: number) => Buffer.from(bytes.subarray(start, end)).toString('latin1');

/** Where a search of `searchAndMake` finds its subjects: a FASTA file (`-subject s.fa`), or the files of a database (`-db NAME`). */
type Target = { readonly subject: string } | { readonly db: string };

/**
 * A search of `words` on the serial engine (`-query q.fa` and `target`), and the outfmt 0 text that blast_formatter makes
 * from its archive (stream 13) as the results screen asks for it (`alignmentsFormatterArgv` with `largestHitList`), read
 * into its index and matched to the run's records (`mapMadeOutfmt0`). A database's files are in the run's directory for
 * the search and for blast_formatter, which reads the subjects from them.
 */
async function searchAndMake(words: readonly string[], query: Uint8Array, target: Target) {
  const blobs = new Map<Blob, Uint8Array>();
  const fileOf = (name: string, bytes: Uint8Array) => {
    const file = new Blob([bytes as BlobPart]);
    blobs.set(file, bytes);
    return { name, file };
  };
  // The directory reads each Blob from its bytes, without the tests' reader (support/blob-reader.ts).
  const directory = new RunDirectory(undefined, (blob, start, end) => blobs.get(blob)!.slice(start, end));
  const { abi } = await instantiateSerial(new WebAssembly.Module(reactors!.serial.bytes as BufferSource), directory);
  const program = words[0]!;
  const dbFiles =
    'db' in target
      ? readdirSync(join(ENGINE, dirname(target.db)))
          .filter((name) => name.startsWith(`${basename(target.db)}.`))
          .map((name) => fileOf(name, readFileSync(join(ENGINE, dirname(target.db), name))))
      : [];
  const argv = [program, '-query', 'q.fa', ...('db' in target ? ['-db', basename(target.db)] : ['-subject', 's.fa']), ...words.slice(1), '-num_threads', '1'];
  const q = abi.register(program, ROLE_QUERY, true, false, query);
  const s = 'subject' in target ? abi.register(program, ROLE_SUBJECT, true, false, readFileSync(join(ENGINE, target.subject))) : undefined;
  const parts = new Map<number, Uint8Array[]>();
  directory.open(dbFiles);
  try {
    abi.run(argv, q.handle, s?.handle ?? 0, (stream, chunk) => parts.set(stream, [...(parts.get(stream) ?? []), chunk.slice()]));
  } finally {
    abi.release(q.handle);
    if (s !== undefined) abi.release(s.handle);
    directory.open([]);
  }
  const text = (stream: number) => Buffer.concat(parts.get(stream) ?? []);
  expect(text(9).toString(), 'the run ends without an error').toBe('');
  const stored = text(0);
  const records = text(1)
    .toString()
    .split('\n')
    .filter((line) => line.trim() !== '')
    .map((line) => JSON.parse(line) as HspRecord);
  const table = hspTable(records);
  const index = buildResultIndex(table);
  const archive = text(ARCHIVE_STREAM);
  expect(archive.length, 'the run sends its archive').toBeGreaterThan(0);
  directory.open([fileOf('run.asn', archive), ...dbFiles], { writable: true });
  const out: Uint8Array[] = [];
  const err: Uint8Array[] = [];
  const toolArgv = alignmentsFormatterArgv(argv, 'run.asn', largestHitList(index), BF_DESC);
  try {
    const status = abi.tool(toolArgv, { stdout: (bytes) => out.push(bytes.slice()), stderr: (bytes) => err.push(bytes.slice()), file: () => {} });
    expect(status, Buffer.concat(err).toString()).toBe(0);
  } finally {
    directory.open([]);
  }
  const made = Buffer.concat(out);
  const queries = indexMadeOutfmt0(made, false);
  return { stored, table, index, made, queries, map: mapMadeOutfmt0(queries, index), toolArgv };
}

describe.skipIf(reactors === undefined)('the outfmt 0 text made from the archive of an engine run, past its stored outfmt 0', () => {
  // e2e_many_subject.fna: 300 subjects of one family. The run keeps 500 subjects per query (outfmt 6 and 7) and its
  // outfmt 0 shows 250 alignments: subjects 251 to 300 have records but no stored text.
  const many = readFileSync(join(ENGINE, 'tests/fasta/outfmt0/e2e_many_subject.fna'));

  it('tblastx: each section of a row past the stored text shows its frames, under its subject; stored rows have the stored bytes', async () => {
    const first = many.subarray(0, many.indexOf('>', 1));
    const run = await searchAndMake(['tblastx'], first, { subject: 'tests/fasta/outfmt0/e2e_many_subject.fna' });
    const { table, map, stored, made } = run;
    expect(run.toolArgv).toEqual(['blast_formatter', '-archive', 'run.asn', '-num_descriptions', '0', '-num_alignments', '300']);
    expect([...map.unmatched]).toEqual([]);
    // The subjects' IDs by record index: the first word of each title of the subject file.
    const ids = many
      .toString('latin1')
      .split('\n')
      .filter((line) => line.startsWith('>'))
      .map((line) => line.slice(1).split(/\s/)[0]!);
    const sign = (f: number) => (f > 0 ? `+${f}` : String(f));
    const pastSubjects = new Set<number>();
    for (let row = 0; row < table.count; row++) {
      expect(map.sectionStart[row], `row ${row} has a made section`).toBeGreaterThanOrEqual(0);
      const section = latin1(made, map.sectionStart[row]!, map.sectionEnd[row]!);
      const heading = latin1(made, map.headingStart[row]!, map.headingEnd[row]!);
      const frames = [frame(table.queryFrame, row), frame(table.subjectFrame, row)].filter((f) => f !== undefined);
      expect(frames, `row ${row}: tblastx records both frames`).toHaveLength(2);
      expect(section.split('\n').find((line) => line.startsWith(' Frame = ')), `row ${row}`).toBe(` Frame = ${frames.map(sign).join('/')}`);
      expect(heading.split('\n')[0]!.split(' ')[1], `row ${row}: the heading starts with its subject's ID`).toBe(ids[table.sIdx[row]!]);
      if (table.out0Start[row]! < 0) {
        pastSubjects.add(table.sIdx[row]!);
        continue;
      }
      expect(section, `row ${row}: the stored section`).toBe(latin1(stored, table.out0Start[row]!, table.out0End[row]!));
      expect(heading, `row ${row}: the stored heading`).toBe(latin1(stored, table.out0SubjectStart[row]!, table.out0SubjectEnd[row]!));
    }
    expect(pastSubjects.size, 'subjects past the stored outfmt 0').toBe(50);
  }, 60_000);

  // acbs (1,700 proteins) with acbs_q.faa: 350 subjects in each round, of which the stored outfmt 0 shows 250. (With
  // -num_alignments N, outfmt 6 and 7 keep N subjects per round as outfmt 0 shows, NCBI 2.17.0 as LOSAT: no row past it.)
  it("psiblast -num_iterations 2: rows past the stored text lie in their round's block of the made text; stored rows have the stored bytes", async () => {
    const run = await searchAndMake(
      ['psiblast', '-num_iterations', '2'],
      readFileSync(join(ENGINE, 'tests/db_search/acbs_q.faa')),
      { db: 'tests/db_search/acbs' },
    );
    const { table, map, stored, made, queries } = run;
    expect(run.toolArgv).toEqual(['blast_formatter', '-archive', 'run.asn', '-num_descriptions', '0', '-num_alignments', '350']);
    expect([...map.unmatched]).toEqual([]);
    expect(queries).toHaveLength(1);
    expect(queries[0]!.blocks.map((block) => block.round)).toEqual([1, 2]);
    // Each round's block of the made text: from its "Results from round N" line to the next round's, or the end.
    const text = latin1(made, 0, made.length);
    const blockOf = (round: number): readonly [number, number] => {
      const start = text.indexOf(`Results from round ${round}\n`);
      expect(start, `round ${round} is in the made text`).toBeGreaterThanOrEqual(0);
      const next = text.indexOf('Results from round ', start + 1);
      return [start, next < 0 ? text.length : next];
    };
    const pastByRound = new Map<number, number>();
    for (let row = 0; row < table.count; row++) {
      const round = table.round[row]!;
      const [start, end] = blockOf(round);
      expect(map.headingStart[row], `row ${row} (round ${round}) has a made heading`).toBeGreaterThanOrEqual(start);
      expect(map.sectionEnd[row], `row ${row} (round ${round})`).toBeLessThanOrEqual(end);
      expect(map.headingEnd[row]!, `row ${row}`).toBeLessThanOrEqual(map.sectionStart[row]!);
      if (table.out0Start[row]! < 0) {
        pastByRound.set(round, (pastByRound.get(round) ?? 0) + 1);
        continue;
      }
      expect(latin1(made, map.sectionStart[row]!, map.sectionEnd[row]!), `row ${row}: the stored section`).toBe(
        latin1(stored, table.out0Start[row]!, table.out0End[row]!),
      );
      expect(latin1(made, map.headingStart[row]!, map.headingEnd[row]!), `row ${row}: the stored heading`).toBe(
        latin1(stored, table.out0SubjectStart[row]!, table.out0SubjectEnd[row]!),
      );
    }
    expect(Object.fromEntries(pastByRound), 'rows past the stored outfmt 0, by round').toEqual({ 1: 100, 2: 100 });
  }, 60_000);
});
