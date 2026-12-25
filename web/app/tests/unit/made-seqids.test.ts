// Whether a subject has one definition line or several, from blast_formatter's `-outfmt "6 sseqid sallseqid"` on the
// run's archive (domain/made-seqids.ts; DECISIONS 54 form (1)). The fixtures (tests/unit/fixtures/made-seqids) are NCBI
// BLAST+ 2.17.0's: the archives of `blastp -query q.fa -db <db> -max_hsps 1 -outfmt 11` with a negative list, the files
// of their databases that blast_formatter reads (.pin .phr .psq .pdb, and .pni .pnd of the database with a gi), and
// `blast_formatter -archive <a>.asn -outfmt "6 sseqid sallseqid"`'s standard output (<a>.sallseqid.txt):
//   negseq: makeblastdb -parse_seqids, entries of 1 to 3 definition lines (^A), -negative_seqidlist (AAA00004.1);
//   negtax: the same entries with a taxid per line, -negative_taxids 10090 -no_taxid_expansion;
//   k: a database without IDs (makeblastdb -taxid 9606, no -parse_seqids) whose second title wraps, -negative_taxids 10090;
//   semi: a database without IDs whose first words hold a ';' (">otu1;size=12 first title"), -negative_taxids 10090;
//   gi: -parse_seqids, one line with two Seq-ids (">gi|555|gb|AAB00001.1| one title") and a second line, -negative_seqidlist.
//   strategy: the archive of `blastp -import_search_strategy strategy.ss -outfmt 11` on db mt, where strategy.ss is negtax's
//   search's `-export_search_strategy` (`NegativeTaxidList { 10090 }`; review MAIN round 2, R2-1). Its search's outfmt 0 is
//   made-outfmt0's negative-taxids.strategy.search.txt, blast_formatter's negative-taxids.strategy.formatter.txt.
// With LOSAT_WEB_REACTORS, LOSAT's blast_formatter writes the same bytes on each archive.
import { readdirSync, readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { describe, expect, it } from 'vitest';
import { instantiateSerial, RunDirectory } from 'losat';
import { findReactors } from '../../build/reactors';
import { DB_FILE_FILTER_FIELDS, DB_TEXT_FILTER_FIELDS } from '../../src/domain/blast-db';
import { hspTable, type HspSummary } from '../../src/domain/hsp-table';
import { mapSeqIds, negativeList, SEQIDS_OUTFMT, SeqIdsReader } from '../../src/domain/made-seqids';
import { buildResultIndex } from '../../src/domain/result-index';

const FIXTURES = resolve(import.meta.dirname, 'fixtures/made-seqids');
const ARCHIVES = ['negseq', 'negtax', 'k', 'semi', 'gi', 'strategy'] as const;
const ncbi = (name: string): Buffer => readFileSync(join(FIXTURES, `${name}.sallseqid.txt`));

/** The reader's answer for `bytes` pushed in pieces of `size` bytes. */
function read(bytes: Uint8Array, size: number): readonly boolean[] | undefined {
  const reader = new SeqIdsReader();
  for (let start = 0; start < bytes.length; start += size) reader.push(bytes.subarray(start, start + size));
  return reader.end();
}

function record(q: number, s: number, rank: number, round = 0): HspSummary {
  return {
    index: 0,
    q_idx: q,
    s_idx: s,
    rank,
    raw_score: 25,
    bit_score: 50,
    e_value: 1e-10,
    q_start: 1,
    q_end: 10,
    s_start: 1,
    s_end: 10,
    query_frame: null,
    subject_frame: null,
    out6: null,
    out0: null,
    out0_subject: null,
    round,
  };
}
const indexOf = (records: readonly HspSummary[]) => buildResultIndex(hspTable(records.map((r, index) => ({ ...r, index }))));

describe('the Seq-ids of each HSP\'s subject that blast_formatter writes with -outfmt "6 sseqid sallseqid"', () => {
  it('is asked only of a run with a negative list, with these two columns', () => {
    expect(SEQIDS_OUTFMT).toBe('6 sseqid sallseqid');
    for (const flag of ['-negative_seqidlist', '-negative_gilist', '-negative_taxids', '-negative_taxidlist']) {
      expect(negativeList(['blastp', '-db', 'd', flag, 'x'])).toBe(flag);
    }
    expect(negativeList(['blastp', '-db', 'd', '-seqidlist', 'x', '-taxids', '9606'])).toBeUndefined();
  });

  // I3F2: the negative lists are every one that the search programs take: NCBI BLAST+ 2.17.0's `blastp -help` lists these
  // five (-negative_ipglist also in blastx and psiblast; LOSAT's db_filter.rs reads it), and the Database options offer
  // each exclude field among them (blast-db.ts). An IPG list was not probed: makeblastdb 2.17.0 builds no IPG database.
  it('knows every negative list of the search programs, -negative_ipglist too, and each that the Database options offer', () => {
    const ncbi = ['-negative_gilist', '-negative_seqidlist', '-negative_taxids', '-negative_taxidlist', '-negative_ipglist'];
    for (const flag of ncbi) expect(negativeList(['blastx', '-db', 'd', flag, 'x'])).toBe(flag);
    const offered = [...DB_TEXT_FILTER_FIELDS, ...DB_FILE_FILTER_FIELDS].map((field) => field.flag).filter((flag) => flag.startsWith('-negative_'));
    expect([...offered].sort()).toEqual([...ncbi].sort());
    expect(negativeList(['blastp', '-db', 'd', '-ipglist', 'x', '-gilist', 'y', '-taxidlist', 'z'])).toBeUndefined();
  });

  // I3K (review MAIN round 2, R2-1): NCBI keeps -negative_taxids and -negative_gilist in the search strategy that
  // -export_search_strategy writes (NegativeTaxidList, NegativeGiList; strategy.ss), and the search of
  // -import_search_strategy applies them and ignores the argv's own lists (abi_v2 §7): its heading of AAA00005.1 leaves
  // out AAA00004.1, which blast_formatter writes (made-outfmt0's negative-taxids.strategy.*). Which list a strategy holds
  // is read from no file here: the run of a strategy asks for the Seq-ids as a run of a negative list does.
  it('takes -import_search_strategy as the negative list of a run, before the lists of its argv, which its search ignores', () => {
    expect(readFileSync(join(FIXTURES, 'strategy.ss'), 'latin1')).toContain('name "NegativeTaxidList"');
    expect(negativeList(['blastp', '-import_search_strategy', 'strategy.ss', '-db', 'mt'])).toBe('-import_search_strategy');
    expect(negativeList(['blastp', '-import_search_strategy=strategy.ss', '-db', 'mt'])).toBe('-import_search_strategy');
    for (const flag of ['-negative_seqidlist', '-negative_gilist', '-negative_taxids', '-negative_taxidlist', '-negative_ipglist']) {
      expect(negativeList(['blastp', flag, 'x', '-import_search_strategy', 'strategy.ss', '-db', 'mt'])).toBe('-import_search_strategy');
    }
    expect(negativeList(['blastp', '-query', 'q.fa', '-db', 'mt', '-export_search_strategy', 's.asn'])).toBeUndefined();
  });

  it("says, row by row, that an entry has several definition lines where sallseqid is not sseqid (NCBI's bytes), in pieces of any size", () => {
    const expected: Record<(typeof ARCHIVES)[number], readonly boolean[]> = {
      // gb|AAA00005.1|<TAB>gb|AAA00004.1|;gb|AAA00005.1|;gb|AAA00006.1|, ..., gb|AAA00001.1|<TAB>gb|AAA00001.1|
      negseq: [true, true, true, true, false],
      negtax: [true, true, true, true, false],
      strategy: [true, true, true, true, false],
      // A database without IDs: nid<TAB>nid, whose heading wraps (">nid two xx...x \n tail of it"): one line.
      k: [false, false, false, false, false],
      // otu2;size=3<TAB>otu2;size=3: a ';' inside the first word of a title is no second line.
      semi: [false, false],
      // gi|555|gb|AAB00001.1|<TAB>gi|555|gb|AAB00001.1|;gb|AAB00002.1|: one line with two Seq-ids, then a second line.
      gi: [false, true],
    };
    for (const name of ARCHIVES) {
      for (const size of [1, 3, 7, 1 << 20]) expect(read(ncbi(name), size), `${name} in pieces of ${size}`).toEqual(expected[name]);
    }
    expect(read(new Uint8Array(0), 4)).toEqual([]);
  });

  it('gives no answer for a text that is not rows of two columns ending with a line break', () => {
    const encode = (text: string) => new TextEncoder().encode(text);
    expect(read(encode('a\ta\nb\tb'), 2)).toBeUndefined();
    expect(read(encode('a\ta\nb\n'), 2)).toBeUndefined();
    expect(read(encode('a\ta\tc\n'), 2)).toBeUndefined();
    // A sallseqid that starts as sseqid and goes on is another entry's: several lines.
    expect(read(encode('ab\tab;cd\nab\ta\nab\tabc\n'), 2)).toEqual([true, true, true]);
  });

  it("maps the rows to the records' rows in their order: queries, rounds, subjects and HSPs (FINDINGS (b))", () => {
    const index = indexOf([record(0, 1, 0), record(0, 1, 1), record(0, 0, 2), record(2, 5, 0)]);
    expect([...mapSeqIds([true, true, false, false], index)!]).toEqual([2, 2, 1, 1]);
    const rounds = indexOf([record(0, 3, 0, 1), record(0, 4, 1, 1), record(0, 4, 0, 2), record(0, 3, 1, 2)]);
    expect([...mapSeqIds([true, false, false, true], rounds)!]).toEqual([2, 1, 1, 2]);
  });

  it('gives no answer where the rows do not fit the records: not one row per HSP, or a subject whose rows differ', () => {
    const index = indexOf([record(0, 1, 0), record(0, 1, 1), record(0, 0, 2)]);
    expect(mapSeqIds([true, true], index)).toBeUndefined();
    expect(mapSeqIds([true, true, false, false], index)).toBeUndefined();
    expect(mapSeqIds([true, false, false], index)).toBeUndefined();
  });
});

const reactors = findReactors();

describe.skipIf(reactors === undefined)('LOSAT\'s blast_formatter writes NCBI\'s `-outfmt "6 sseqid sallseqid"`', () => {
  it.each(ARCHIVES.map((name) => [name] as const))('%s', async (name) => {
    const bytes = new Map<Blob, Uint8Array>();
    const files = readdirSync(FIXTURES)
      .filter((file) => !file.endsWith('.txt'))
      .sort()
      .map((file) => {
        const data = new Uint8Array(readFileSync(join(FIXTURES, file)));
        const blob = new Blob([data]);
        bytes.set(blob, data);
        return { name: file, file: blob };
      });
    const directory = new RunDirectory(undefined, (blob, start, end) => bytes.get(blob)!.slice(start, end));
    const { abi } = await instantiateSerial(new WebAssembly.Module(reactors!.serial.bytes as BufferSource), directory);
    directory.open(files);
    const stdout: Uint8Array[] = [];
    const stderr: Uint8Array[] = [];
    const status = abi.tool(['blast_formatter', '-archive', `${name}.asn`, '-outfmt', '6 sseqid sallseqid'], {
      stdout: (chunk) => stdout.push(chunk.slice()),
      stderr: (chunk) => stderr.push(chunk.slice()),
      file: () => undefined,
    });
    expect([status, Buffer.concat(stderr).toString()], name).toEqual([0, expect.any(String)]);
    expect(Buffer.concat(stdout).toString('latin1'), name).toBe(ncbi(name).toString('latin1'));
  }, 120_000);
});
