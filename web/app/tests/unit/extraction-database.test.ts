// The FASTA files of the hits of real searches (support/extraction-check.ts) whose letters are not a record's own lines of an
// input: the subjects of a database, read from its files by blastdbcmd (domain/database-letters.ts), by OID; gap lines; and a
// subject that the run finds as a query. The databases are made here, by makeblastdb.
//
// The expected letters of a database are the ones that this file wrote into makeblastdb's input, by OID: the records go into a
// database in the input's order, and the OIDs of an alias file's databases follow one another in the order of its DBLIST.
// NCBI's blastdbcmd 2.17.0 gave the same OIDs, lengths and letters of these databases (2026-12-21), but for a protein's stops
// and gaps in -outfmt %s, where it writes the byte 255 for either; its FASTA has them.
// It needs LOSAT_WEB_REACTORS.
import { readFileSync } from 'node:fs';
import { beforeAll, describe, expect, it, vi } from 'vitest';
import type { DirectoryFile, SequenceKind } from 'losat/domain';
import { findReactors } from '../../build/reactors';
import type { ExtractOptions } from '../../src/application/sequence-files';
import type { SearchRequest } from '../../src/application/coordinator';
import { assembleSearchDirectory, databaseTaxonomy, discoverBlastDatabases } from '../../src/domain/blast-db';
import { DATABASE_RUN_LETTERS } from '../../src/domain/database-letters';
import { checkExtraction, searched, type EngineSession } from './support/extraction-check';
import { between, FastaWriter, randomLetters, seeded } from './support/fasta-writer';
import { coding, reverseComplement } from './support/genetic-code';
import { engineSession } from './support/node-engine';
import { until } from './support/wait';

const reactors = findReactors();
const AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY';
/** The headers of the file that `options` make, without `>`. */
async function headersOf(session: EngineSession, options: Omit<ExtractOptions, 'fileName'>): Promise<readonly string[]> {
  const made = await session.files.extract({ fileName: 'run.sequences.fa', ...options });
  if (!made.ok) throw new Error(made.message);
  const file = new TextDecoder('latin1').decode(session.saved.at(-1)!.bytes);
  return file.split('\n').filter((line) => line.startsWith('>')).map((line) => line.slice(1));
}
const oids = (count: number, from = 0) => new Set(Array.from({ length: count }, (_, i) => from + i));

describe.skipIf(reactors === undefined)('the letters of the subjects of a database', () => {
  let session: EngineSession;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  /** The files that makeblastdb makes of these records, whose IDs are s1, s2, ..., under `out`. */
  async function made(out: string, kind: SequenceKind, letters: readonly string[], options: readonly string[] = []): Promise<DirectoryFile[]> {
    const writer = new FastaWriter(seeded(1), kind === 'protein' ? 2 : 1);
    letters.forEach((each, i) => writer.record(`s${i + 1} record ${i + 1}`, each, { width: 60, eol: '\n' }));
    return madeOf(new File([writer.toString()], 'in.fa'), out, kind, options);
  }
  /** The files that makeblastdb makes of a FASTA file. */
  async function madeOf(file: File, out: string, kind: SequenceKind, options: readonly string[] = []): Promise<DirectoryFile[]> {
    const queued = await session.coordinator.enqueueTool({
      tool: 'makeblastdb',
      stage: 'build',
      argv: ['makeblastdb', '-in', 'in.fa', '-dbtype', kind === 'protein' ? 'prot' : 'nucl', '-out', out, ...options],
      directory: [{ name: 'in.fa', file, origin: { kind: 'picked' } }],
    });
    if (!queued.ok) throw new Error(queued.message);
    const run = () => session.coordinator.state.get().runs.find(({ snapshot }) => snapshot.runId === queued.runId)!;
    await until(() => ['completed', 'failed'].includes(run().status), 60_000);
    expect(run().record.error).toBeUndefined();
    const { files, names } = await session.coordinator.madeDatabase(queued.runId!);
    // Without the folder of the run (`run1/`), as a folder on the disk holds them.
    return files.map((file, i) => ({ name: names[i]!.slice(names[i]!.indexOf('/') + 1), file }));
  }

  /**
   * The database `name` with the definition lines `lines` (by OID, from 0) without their IDs, as LOSAT/tests/db_search/make_idlist.py
   * (`drop_seqids`) makes one: a header (`Blast-def-line-set`, BER) is written anew, and the index (.pin) has where each begins.
   * makeblastdb writes no such line (NCBI BLAST+ 2.17.0 drops a part of a definition line without an ID); other writers can.
   */
  async function withoutIds(files: readonly DirectoryFile[], name: string, lines: Readonly<Record<number, readonly number[]>>): Promise<DirectoryFile[]> {
    type Node = { readonly tag: number; value: Uint8Array | Node[] };
    const bytesOf = async (extension: string) => new Uint8Array(await files.find((each) => each.name === `${name}.${extension}`)!.file.arrayBuffer());
    const [index, headers] = [await bytesOf('pin'), await bytesOf('phr')];
    const parse = (from: number): [Node, number] => {
      const tag = headers[from]!;
      let length = headers[from + 1]!;
      let at = from + 2;
      const open = length === 0x80;
      if (!open && length > 0x80) for (let width = length & 0x7f, i = ((length = 0), 0); i < width; i++) length = length * 256 + headers[at++]!;
      if ((tag & 0x20) === 0) return [{ tag, value: headers.slice(at, at + length) }, at + length];
      const [value, end]: [Node[], number] = [[], at + length];
      while (open ? headers[at] !== 0 || headers[at + 1] !== 0 : at < end) {
        const [node, next] = parse(at);
        value.push(node);
        at = next;
      }
      return [{ tag, value }, open ? at + 2 : at];
    };
    const encode = ({ tag, value }: Node): number[] => {
      if (Array.isArray(value)) return [tag, 0x80, ...value.flatMap(encode), 0, 0];
      return [tag, ...(value.length < 0x80 ? [value.length] : [0x82, value.length >> 8, value.length & 0xff]), ...value];
    };
    const view = new DataView(index.buffer);
    let at = 12;
    for (let i = 0; i < 3; i++) at += 4 + view.getInt32(at);
    const count = view.getInt32(at);
    at += 16;
    const written: number[] = [];
    for (let oid = 0; oid < count; oid++) {
      const [set, end] = parse(view.getInt32(at + 4 * oid));
      expect(end).toBe(view.getInt32(at + 4 * oid + 4));
      for (const line of lines[oid] ?? []) {
        const ids = ((set.value as Node[])[line]!.value as Node[]).find(({ tag }) => tag === 0xa1)!;
        (ids.value as Node[])[0]!.value = [];
      }
      // The offset of this header is read above, that of the next one with the next.
      view.setInt32(at + 4 * oid, written.length);
      written.push(...encode(set));
    }
    view.setInt32(at + 4 * count, written.length);
    const changed: Record<string, Uint8Array> = { [`${name}.pin`]: index, [`${name}.phr`]: new Uint8Array(written) };
    return files.map((each) => (changed[each.name] === undefined ? each : { name: each.name, file: new File([changed[each.name]! as BlobPart], each.name) }));
  }

  /** What a search of the database `name` of a chosen folder with these files is given (application/draft.ts). */
  async function database(name: string, kind: SequenceKind, folder: readonly DirectoryFile[]): Promise<Pick<SearchRequest, 'database' | 'files'>> {
    const discovery = await discoverBlastDatabases(folder.map(({ file }) => file as File), folder.map((each) => each.name));
    expect(discovery.databases.map((each) => `${each.kind} ${each.name}`)).toContain(`${kind} ${name}`);
    const { files, blastdbEnv } = assembleSearchDirectory({ subjectDb: { discovery, selectedName: name, kind } });
    return {
      database: { name, kind, fileCount: discovery.files.length, totalBytes: discovery.totalBytes, files: [], ...databaseTaxonomy(discovery, name), ...(blastdbEnv === undefined ? {} : { blastdbEnv }) },
      files,
    };
  }
  const moved = (folder: string, files: readonly DirectoryFile[]): DirectoryFile[] => files.map(({ name, file }) => ({ name: `${folder}/${name}`, file }));
  const alias = (name: string, text: string): DirectoryFile => ({ name, file: new File([text], name.split('/').at(-1)!) });

  /** Records of random letters with a part of `query` in each, on one strand and the other in turn; ambiguity letters around it and one in it. */
  function nucleotides(seed: number, count: number, query: string): string[] {
    const random = seeded(seed);
    return Array.from({ length: count }, (_, i) => {
      const from = between(random, 0, query.length - 70);
      const part = `${query.slice(from, from + 15)}N${query.slice(from + 16, from + between(random, 60, 70))}`;
      const around = () => randomLetters(random, between(random, 0, 160), 'ACGTACGTACGTACGTNRYKM');
      return around() + (i % 2 === 1 ? reverseComplement(part) : part) + around();
    });
  }

  it('one volume of proteins, in a folder with a space in its name', async () => {
    const random = seeded(11);
    const query = randomLetters(random, 200, AMINO_ACIDS);
    const letters = Array.from({ length: 9 }, (_, i) => {
      const around = () => randomLetters(random, between(random, 0, 120), `${AMINO_ACIDS}BZXUOJ*-`);
      const part = query.slice(i * 15, i * 15 + 50);
      return `${around()}${i === 4 ? `${part.slice(0, 25)}*${part.slice(26)}` : part}${around()}`;
    });
    const db = await database('my dbs/proteins', 'protein', moved('my dbs', await made('proteins', 'protein', letters)));
    const seen = await checkExtraction(await searched(session, { program: 'blastp', query: { text: `>q\n${query}\n` }, ...db, parameters: [] }, letters));
    expect(seen.records).toEqual(oids(9));
    expect(seen.ends).toContain('both');
  });

  it('several volumes, the sequences of each kept by an alias file of their own in one blastdbcmd, and an alias file with a range of them', async () => {
    const query = randomLetters(seeded(12), 800, 'ACGT');
    const letters = nucleotides(13, 230, query);
    const volumes = await made('many', 'nucleotide', letters, ['-max_file_sz', '4000B']);
    expect(volumes.filter(({ name }) => /^many\.\d\d\.nin$/.test(name))).toHaveLength(13);
    const folder = [...volumes, alias('part.nal', 'TITLE part\nDBLIST many\nFIRST_OID 91\nLAST_OID 120\n')];
    for (const [name, wanted, infos, aliases] of [['many', oids(230), 1, 13], ['part', oids(30, 90), 2, 3]] as const) {
      const run = await searched(session, { program: 'blastn', query: { text: `>q\n${query}\n` }, ...(await database(name, 'nucleotide', folder)), parameters: [] }, letters);
      const tools = vi.spyOn(session.engine, 'runTool');
      const seen = await checkExtraction(run);
      expect(seen.records).toEqual(wanted);
      expect(seen.strands).toEqual(new Set(['plus', 'minus']));
      // For each of the three files: the volumes of the database (-info, and again for the alias file that part.nal names), the
      // first OID of each of the 13, then the letters and the titles of all the sequences together, by an alias file for each
      // volume that holds some of them: of a database without a file of IDs (made without -parse_seqids), the titles are not
      // asked for by the IDs that the results show, which blastdbcmd refuses.
      const asked = tools.mock.calls.map(([argv]) => (argv.includes('-info') ? '-info' : argv[argv.indexOf('-outfmt') + 1]));
      expect(asked).toEqual(Array.from({ length: 3 }, () => [...Array<string>(infos).fill('-info'), '%o', '%o %l %a %t %s']).flat());
      const perVolume = tools.mock.calls.filter(([argv]) => argv.includes('%o %l %a %t %s')).map(([argv]) => argv[argv.indexOf('-db') + 1]!.split(' ').length);
      expect(perVolume).toEqual(Array<number>(3).fill(aliases));
      tools.mockRestore();
    }
  });

  it('the title of the ID that the results show, where a sequence has several, and none where it has none', async () => {
    const random = seeded(31);
    const [query, other] = [randomLetters(random, 200, AMINO_ACIDS), randomLetters(random, 200, AMINO_ACIDS)];
    const parts = [query.slice(0, 60), query.slice(60, 130), query.slice(130), other];
    const input =
      `>gb|AAA00001.1| first title\u0001gb|AAA00002.1| second title\n${parts[0]}\n` +
      `>lcl|local a title > with the sign, and "quotes"\n${parts[1]}\n` +
      `>gb|AAA00003.1|\n${parts[2]}\n`;
    const file = new File([input], 'in.fa');
    /** Each header of the hits' file: the ID and the title, without what is between them. */
    const written = async (db: Pick<SearchRequest, 'database' | 'files'>, lists: readonly DirectoryFile[] = []) => {
      const parameters: SearchRequest['parameters'] = [['-max_hsps', '1'], ...lists.map(({ name }) => ['-seqidlist', name] as const)];
      const run = await session.search({ program: 'blastp', query: { text: `>q\n${query}\n` }, ...db, files: [...(db.files ?? []), ...lists], parameters, extra: ['-outfmt', '6 sseqid'] });
      const headers = await headersOf(session, { sources: await session.sources(run.snapshot.runId), region: { kind: 'hit' } });
      return headers.map((header) => header.replace(/:\d+-\d+(?= |$)/, '')).sort();
    };
    const local = 'local a title > with the sign, and "quotes"';
    const withIds = await database('ids', 'protein', await madeOf(file, 'ids', 'protein', ['-parse_seqids']));
    expect(await written(withIds)).toEqual(['AAA00001.1 first title', 'AAA00003.1 ', local]);
    expect(await written(withIds, [alias('ids.txt', 'AAA00002.1\n')])).toEqual(['AAA00002.1 second title']);
    const withoutIds = await database('noids', 'protein', await madeOf(file, 'noids', 'protein'));
    // The whole definition line is the title there, and its first word the ID; nothing follows a title of one word.
    expect(await written(withoutIds)).toEqual(['gb|AAA00001.1| first title gb|AAA00002.1| second title', 'gb|AAA00003.1|', `lcl|${local}`]);
  });

  it('the title of the ID that the results show, where the FASTA of blastdbcmd does not tell it, or is refused', async () => {
    const query = randomLetters(seeded(32), 200, AMINO_ACIDS);
    const definitions = [
      ['lcl|locH human loc\u0001lcl|locM mouse loc', 'locH human loc'],
      ['gb|AAA00012.1|\u0001gb|AAA00013.1| ten', 'AAA00012.1 '],
      ['gb|AAA00014.1| x >sp|bad y', 'AAA00014.1 x >sp|bad y'],
      ['gb|AAA00019.1| x >pdb|1ABC y', 'AAA00019.1 x >pdb|1ABC y'],
      ['gb|AAA00021.1| first of two\u0001gb|AAA00022.1| second of two', 'AAA00021.1 first of two'],
      // LOSAT's blastdbcmd refuses the FASTA of this one.
      ['gb|AAA00020.1| x >gb|A|B|C|D y', 'AAA00020.1 x >gb|A|B|C|D y'],
    ] as const;
    const written = async (count: number, list: string | undefined) => {
      // Each with a stop and a gap.
      const letters = definitions.slice(0, count).map((_, i) => `${query.slice(i * 20, i * 20 + 90)}*-${'ACDEFG'[i]}`);
      const file = new File([letters.map((each, i) => `>${definitions[i]![0]}\n${each}\n`).join('')], 'in.fa');
      const db = await database('odd', 'protein', await madeOf(file, 'odd', 'protein', ['-parse_seqids']));
      const lists = list === undefined ? [] : [alias('ids.txt', list)];
      const run = await session.search({
        program: 'blastp',
        query: { text: `>q\n${query}\n` },
        ...db,
        files: [...(db.files ?? []), ...lists],
        parameters: [['-max_hsps', '1'], ...lists.map(({ name }) => ['-seqidlist', name] as const)],
      });
      const made = await session.files.extract({ sources: await session.sources(run.snapshot.runId), fileName: 'run.sequences.fa', region: { kind: 'whole' } });
      if (!made.ok) throw new Error(made.message);
      const records = new TextDecoder('latin1').decode(session.saved.at(-1)!.bytes).split(/^>/m).slice(1);
      for (const record of records) expect(letters).toContain(record.slice(record.indexOf('\n') + 1).replaceAll('\n', ''));
      return records.map((record) => record.split('\n')[0]!).sort();
    };
    for (const count of [5, 6]) {
      expect(await written(count, undefined)).toEqual(definitions.slice(0, count).map(([, title]) => title).sort());
      expect(await written(count, 'locM\nAAA00013.1\nAAA00022.1\n')).toEqual(['AAA00013.1 ten', 'AAA00022.1 second of two', 'locM mouse loc']);
    }
  });

  it('the letters and the title of a sequence whose first definition line has no ID, which the results show under its next one', async () => {
    const query = randomLetters(seeded(33), 200, AMINO_ACIDS);
    // The second with a stop and a gap, the third whole; the first definition line of both is without its ID.
    const letters = [query.slice(0, 90), `${query.slice(20, 110)}*-A`, query.slice(100, 190)];
    const definitions = ['gb|AAA00001.1| plain', 'gb|AAA00002.1| front\u0001gb|AAA00003.1| second', 'gb|AAA00004.1| before\u0001gb|AAA00005.1| after'];
    const file = new File([letters.map((each, i) => `>${definitions[i]!}\n${each}\n`).join('')], 'in.fa');
    const files = await withoutIds(await madeOf(file, 'noid', 'protein', ['-parse_seqids']), 'noid', { 1: [0], 2: [0] });
    const run = await session.search({ program: 'blastp', query: { text: `>q\n${query}\n` }, ...(await database('noid', 'protein', files)), parameters: [['-max_hsps', '1']] });
    const made = await session.files.extract({ sources: await session.sources(run.snapshot.runId), fileName: 'run.sequences.fa', region: { kind: 'whole' } });
    if (!made.ok) throw new Error(made.message);
    const records = new TextDecoder('latin1').decode(session.saved.at(-1)!.bytes).split(/^>/m).slice(1);
    const read = records.map((record) => [record.split('\n')[0]!, record.slice(record.indexOf('\n') + 1).replaceAll('\n', '')]);
    expect(read.sort()).toEqual([
      ['AAA00001.1 plain', letters[0]],
      ['AAA00003.1 front', letters[1]],
      ['AAA00005.1 before', letters[2]],
    ]);
  });

  it('the title that the results show of a sequence with a definition line without an ID, with a list of the search and without', async () => {
    const query = randomLetters(seeded(34), 200, AMINO_ACIDS);
    const letters = [query.slice(0, 90), query.slice(20, 110), query.slice(40, 130), query.slice(80, 170)];
    const definitions = [
      'gb|AAA00001.1| plain',
      'gb|AAA00002.1| front\u0001gb|AAA00003.1| second',
      'gb|AAA00004.1| zero\u0001gb|AAA00005.1| one\u0001gb|AAA00006.1| two',
      'gb|AAA00009.1| a0\u0001gb|AAA00010.1| a1\u0001gb|AAA00011.1| a2',
    ];
    const file = new File([letters.map((each, i) => `>${definitions[i]!}\n${each}\n`).join('')], 'in.fa');
    // The first line of the second and third sequence, and the second of the fourth, without their IDs.
    const files = await withoutIds(await madeOf(file, 'noid', 'protein', ['-parse_seqids', '-taxid', '9606']), 'noid', { 1: [0], 2: [0], 3: [1] });
    const db = await database('noid', 'protein', files);
    /** The sseqid and stitle of each hit, and each header of the hits' file without what is between the ID and the title. */
    const shown = async (parameters: SearchRequest['parameters'], lists: readonly DirectoryFile[] = []) => {
      const run = await session.search({ program: 'blastp', query: { text: `>q\n${query}\n` }, ...db, files: [...(db.files ?? []), ...lists], parameters: [['-max_hsps', '1'], ...parameters], extra: ['-outfmt', '6 sseqid stitle'] });
      const rows = new TextDecoder().decode(await session.data.readOutput(run.snapshot.runId, 4)).split('\n').filter((line) => line !== '');
      const headers = await headersOf(session, { sources: await session.sources(run.snapshot.runId), region: { kind: 'hit' } });
      return { rows: rows.sort(), headers: headers.map((header) => header.replace(/:\d+-\d+(?= )/, '')).sort() };
    };
    // What NCBI BLAST+ 2.17.0 shows of this database (2026-12-22): without a list, the title of the first line, also where
    // that has no ID and the results show the ID of a later one; with one, the title of the first line that the list keeps,
    // which a line without an ID never is. -taxids without the taxonomy file, and without -no_taxid_expansion, is no list.
    const first = { rows: ['gb|AAA00001.1|\tplain', 'gb|AAA00003.1|\tfront', 'gb|AAA00005.1|\tzero', 'gb|AAA00009.1|\ta0'], headers: ['AAA00001.1 plain', 'AAA00003.1 front', 'AAA00005.1 zero', 'AAA00009.1 a0'] };
    const kept = { rows: ['gb|AAA00001.1|\tplain', 'gb|AAA00003.1|\tsecond', 'gb|AAA00005.1|\tone', 'gb|AAA00009.1|\ta0'], headers: ['AAA00001.1 plain', 'AAA00003.1 second', 'AAA00005.1 one', 'AAA00009.1 a0'] };
    expect(await shown([])).toEqual(first);
    expect(await shown([['-seqidlist', 'ids.txt']], [alias('ids.txt', 'AAA00003.1\nAAA00006.1\nAAA00011.1\nAAA00001.1\n')])).toEqual({
      rows: ['gb|AAA00001.1|\tplain', 'gb|AAA00003.1|\tsecond', 'gb|AAA00006.1|\ttwo', 'gb|AAA00011.1|\ta2'],
      headers: ['AAA00001.1 plain', 'AAA00003.1 second', 'AAA00006.1 two', 'AAA00011.1 a2'],
    });
    expect(await shown([['-negative_seqidlist', 'not.txt']], [alias('not.txt', 'AAA99999.1\n')])).toEqual(kept);
    expect(await shown([['-taxids', '9606'], ['-no_taxid_expansion', true]])).toEqual(kept);
    expect(await shown([['-taxids', '9606']])).toEqual(first);
  });

  it('a title "N/A" where the definition line has that title, and none where it has none, with a list of the search and without', async () => {
    const query = randomLetters(seeded(35), 200, AMINO_ACIDS);
    const letters = Array.from({ length: 4 }, (_, i) => query.slice(i * 20, i * 20 + 90));
    const definitions = ['gb|AAA00040.1| N/A\u0001gb|AAA00041.1| N/A', 'gb|AAA00042.1|\u0001gb|AAA00043.1|', 'gb|AAA00044.1| N/A\u0001gb|AAA00045.1|', 'gb|AAA00046.1|\u0001gb|AAA00047.1| N/A'];
    const file = new File([letters.map((each, i) => `>${definitions[i]!}\n${each}\n`).join('')], 'in.fa');
    const db = await database('na', 'protein', await madeOf(file, 'na', 'protein', ['-parse_seqids']));
    const written = async (lists: readonly DirectoryFile[]) => {
      const parameters: SearchRequest['parameters'] = [['-max_hsps', '1'], ...lists.map(({ name }) => ['-seqidlist', name] as const)];
      const run = await session.search({ program: 'blastp', query: { text: `>q\n${query}\n` }, ...db, files: [...(db.files ?? []), ...lists], parameters, extra: ['-outfmt', '6 sseqid'] });
      const headers = await headersOf(session, { sources: await session.sources(run.snapshot.runId), region: { kind: 'hit' } });
      return headers.map((header) => header.replace(/:\d+-\d+(?= )/, '')).sort();
    };
    // NCBI's stitle is "N/A" for all of them; its FASTA (-ctrl_a) tells the title "N/A" from none.
    expect(await written([])).toEqual(['AAA00040.1 N/A', 'AAA00042.1 ', 'AAA00044.1 N/A', 'AAA00046.1 ']);
    expect(await written([alias('ids.txt', 'AAA00041.1\nAAA00043.1\nAAA00045.1\nAAA00047.1\n')])).toEqual(['AAA00041.1 N/A', 'AAA00043.1 ', 'AAA00045.1 ', 'AAA00047.1 N/A']);
  });

  it('two databases with the same IDs under one alias file', async () => {
    const protein = randomLetters(seeded(14), 260, AMINO_ACIDS);
    const gene = coding(seeded(15), protein);
    const [a, b] = [nucleotides(16, 12, gene), nucleotides(17, 12, gene)];
    const folder = moved('pair', [
      ...moved('a', await made('db', 'nucleotide', a)),
      ...moved('b', await made('db', 'nucleotide', b)),
      alias('both.nal', 'TITLE a and b\nDBLIST a/db b/db\n'),
    ]);
    const db = await database('pair/both', 'nucleotide', folder);
    const seen = await checkExtraction(await searched(session, { program: 'tblastn', query: { text: `>q\n${protein}\n` }, ...db, parameters: [] }, [...a, ...b]));
    expect(seen.records).toEqual(oids(24));
    expect(seen.strands).toEqual(new Set(['plus', 'minus']));
  });

  // Step DB5 (2026-12-23): the registry of the search's -conffile is read by the Download's blastdbcmd as by the search (and
  // blast_formatter, `archiveReads`). NCBI BLAST+ 2.17.0 finds the volume `vol` of reg/db.nal along the registry's
  // `[BLAST] BLASTDB` (reg/vols), and its blastdbcmd refuses the database without the registry.
  it('a volume that the alias file lists in a folder that the registry of -conffile names ([BLAST] BLASTDB)', async () => {
    const query = randomLetters(seeded(20), 600, 'ACGT');
    const letters = nucleotides(21, 12, query);
    const folder = moved('reg', [...moved('vols', await made('vol', 'nucleotide', letters)), alias('db.nal', 'TITLE db\nDBLIST vol\n')]);
    const db = await database('reg/db', 'nucleotide', folder);
    const registry = new File(['[BLAST]\nBLASTDB=reg/vols\n'], 'settings.ini');
    const run = await searched(
      session,
      { program: 'blastn', query: { text: `>q\n${query}\n` }, ...db, parameters: [], extra: ['-conffile', 'settings.ini'], conffile: registry },
      letters,
    );
    const seen = await checkExtraction(run);
    expect(seen.records).toEqual(oids(12));
    expect(seen.strands).toEqual(new Set(['plus', 'minus']));
  });

  it('the subjects of each PSI-BLAST round', async () => {
    const random = seeded(19);
    const query = randomLetters(random, 180, AMINO_ACIDS);
    const letters = Array.from({ length: 16 }, (_, i) => {
      const changed = (letters: string) => [...letters].map((letter) => (random() < 0.3 + 0.032 * i ? randomLetters(random, 1, AMINO_ACIDS) : letter)).join('');
      const around = () => randomLetters(random, between(random, 0, 60), AMINO_ACIDS);
      return around() + changed(query) + around() + (i % 4 === 0 ? changed(query.slice(0, 100)) : '');
    }).reverse();
    const db = await database('family', 'protein', await made('family', 'protein', letters));
    const run = await searched(session, { program: 'psiblast', query: { text: `>q\n${query}\n` }, ...db, parameters: [['-num_iterations', '3']] }, letters);
    const inRound = (round: number) => run.hsps.filter((hsp) => hsp.round === round).map((hsp) => hsp.s_idx);
    const seen = await checkExtraction(run);
    expect(seen.records).toEqual(oids(16));
    expect(new Set(run.hsps.map((hsp) => hsp.round))).toEqual(new Set([1, 2]));
    // The two rounds list the subjects in other orders, and one of them with other HSPs.
    expect([...new Set(inRound(2))]).not.toEqual([...new Set(inRound(1))]);
    expect(inRound(2).length).toBeGreaterThan(inRound(1).length);
  });

  it('a sequence longer than one blastdbcmd gives', async () => {
    const random = seeded(18);
    const query = randomLetters(random, 600, 'ACGT');
    const block = randomLetters(random, 99_991, 'ACGT');
    const long = `${query.slice(0, 200)}${block.repeat(84)}${reverseComplement(query.slice(200, 400))}${block}${query.slice(400)}`;
    expect(long.length).toBeGreaterThan(DATABASE_RUN_LETTERS);
    const letters = ['ACGTTGCA', long];
    const db = await database('long', 'nucleotide', await made('long', 'nucleotide', letters));
    const run = await searched(session, { program: 'blastn', query: { text: `>q\n${query}\n` }, ...db, parameters: [] }, letters);
    const tools = vi.spyOn(session.engine, 'runTool');
    const seen = await checkExtraction(run);
    // Whole, or in the ranges that hold the HSPs.
    const ranges = tools.mock.calls.filter(([argv]) => argv.includes('-range')).map(([argv]) => argv[argv.indexOf('-range') + 1]);
    expect(ranges.slice(0, 2)).toEqual([`1-${DATABASE_RUN_LETTERS}`, `${DATABASE_RUN_LETTERS + 1}-${long.length}`]);
    tools.mockRestore();
    expect(seen.records).toEqual(new Set([1]));
    expect(seen.ends).toEqual(new Set(['none', 'left', 'right']));
  });

  /** A file of tests/e2e/data, whose bytes the e2e test of a database's Download compares too. */
  const e2eData = (name: string) => readFileSync(new URL(`../e2e/data/${name}`, import.meta.url), 'latin1');
  /** NCBI BLAST+ 2.17.0's standard output of each command of db-search.blastdbcmd-2.17.0.txt, by the command. */
  const ncbi = (() => {
    const outputs = new Map<string, string>();
    for (const block of e2eData('db-search.blastdbcmd-2.17.0.txt').split(/^\$ /m).slice(1)) outputs.set(block.slice(0, block.indexOf('\n')), block.slice(block.indexOf('\n') + 1));
    return (command: string) => {
      expect(outputs.has(command), command).toBe(true);
      return outputs.get(command)!;
    };
  })();

  /** The rows of outfmt 6, and the files of the whole sequences and of the HSPs, of a search of the database of `subjects` made with `options`. */
  async function searchFiles(dbtype: 'nucl' | 'prot', subjects: string, name: string, options: readonly string[]) {
    const [kind, program, end] = dbtype === 'prot' ? (['protein', 'blastp', 'faa'] as const) : (['nucleotide', 'blastn', 'fna'] as const);
    const db = await database(name, kind, await madeOf(new File([e2eData(`${subjects}.${end}`)], 'in.fa'), name, kind, options));
    const run = await session.search({ program, query: { text: e2eData(`db-search.query.${end}`) }, ...db, parameters: [], extra: ['-outfmt', '6'] });
    const rows = new TextDecoder().decode(await session.data.readOutput(run.snapshot.runId, 6));
    const sources = await session.sources(run.snapshot.runId);
    const saved = async (region: ExtractOptions['region']) => {
      const made = await session.files.extract({ sources, fileName: 'run.fa', region });
      if (!made.ok) throw new Error(made.message);
      return new TextDecoder('latin1').decode(session.saved.at(-1)!.bytes);
    };
    // The hits by their subject intervals, as the rows give them (from <= to on either strand).
    const intervals = rows
      .trim()
      .split('\n')
      .map((row) => row.split('\t'))
      .map(([, id, , , , , , , from, to]) => ({ id: id!, range: `${Math.min(Number(from), Number(to))}-${Math.max(Number(from), Number(to))}` }));
    return { rows, intervals, whole: await saved({ kind: 'whole' }), hits: await saved({ kind: 'hit' }) };
  }

  /**
   * The records of blastdbcmd's `-entry all` or `-entry all -range` of a database made without -parse_seqids, by the ID that
   * the results show: the first word of the definition line after the spaces before it, also after a range (`>:39-120 s3`);
   * a line without a word is that of `none`, the ID that the results show for it (`BL_ORD_ID:1`, `unnamed`).
   */
  const byShownId = (output: string, none?: string) =>
    new Map(output.split(/^(?=>)/m).map((record) => [/^>(?::\S+ )?[ \t]*(\S*)/.exec(record)![1]! || none, record]));
  /**
   * The aligned sequence of a database made without -parse_seqids, of the record of blastdbcmd's `-range` (`>:{from}-{to} {line}`):
   * the item 69 form `>{id}:{from}-{to} {title}` with the ID that the results show, and as the title the definition line after
   * the spaces it begins with, without that ID and the one space after it where it begins with the ID (`s4  two spaces`:
   * ` two spaces`), whole where it does not; no space after the range where the title is empty (the lead's ruling of
   * 2026-12-23, DB6, and its answer, DB6B).
   */
  const npAligned = (record: string, id: string, range: string) => {
    const header = record.slice(0, record.indexOf('\n'));
    const line = header.slice(`>:${range} `.length).replace(/^[ \t]+/, '');
    const title = /^\S*/.exec(line)![0] === id ? line.slice(id.length + 1) : line;
    return `>${id}:${range}${title === '' ? '' : ` ${title}`}${record.slice(header.length)}`;
  };

  it.each([['nucl'], ['prot']] as const)('the files of a database (%s) are those of blastdbcmd 2.17.0: of -entry, and of -range in the direction of the sequence', async (dbtype) => {
    const [program, end] = dbtype === 'prot' ? ['blastp', 'faa'] : ['blastn', 'fna'];
    const ids = await searchFiles(dbtype, 'db-search.subjects', 'ids', ['-parse_seqids']);
    const { intervals } = ids;
    expect(ids.rows).toBe(ncbi(`${program} -query db-search.query.${end} -db ${dbtype}_ps -outfmt 6`));
    expect(ids.whole).toBe(ncbi(`blastdbcmd -db ${dbtype}_ps -entry ${intervals.map(({ id }) => id).join(',')}`));
    // A hit on the minus strand too is the -range of its sequence, not that of -strand minus (NCBI's Download keeps the direction of the sequence).
    expect(ids.hits).toBe(intervals.map(({ id, range }) => ncbi(`blastdbcmd -db ${dbtype}_ps -entry ${id} -range ${range}`)).join(''));
    // Made without -parse_seqids, as "Make database" makes it: the same rows. blastdbcmd finds its sequences by no ID, so
    // `-entry all` gives them by OID, each with its definition line as the database keeps it (`>s3`, `>s4  two spaces`), and
    // -range writes the range before that line (`>:39-120 s3`), where NCBI's Download has it after the ID (DECISIONS 69:
    // `>s3:39-120`).
    const none = await searchFiles(dbtype, 'db-search.subjects', 'none', []);
    expect(none.rows).toBe(ncbi(`${program} -query db-search.query.${end} -db ${dbtype}_np -outfmt 6`));
    expect(none.whole).toBe(intervals.map(({ id }) => byShownId(ncbi(`blastdbcmd -db ${dbtype}_np -entry all`)).get(id)).join(''));
    const ranged = intervals.map(({ id, range }) => npAligned(byShownId(ncbi(`blastdbcmd -db ${dbtype}_np -entry all -range ${range}`)).get(id)!, id, range));
    expect(none.hits).toBe(ranged.join(''));
    // The title keeps the spaces after the one that follows the ID (`>s4  two spaces`, `>s5   after a tab`).
    if (dbtype === 'nucl') expect(none.hits.split('\n').filter((line) => /^>s[45]:/.test(line))).toEqual(['>s5:21-100   after a tab', '>s4:31-100  two spaces']);
    // Its letters are those of the database made with IDs.
    expect(none.hits.replace(/^>.*$/gm, '')).toBe(ids.hits.replace(/^>.*$/gm, ''));
  });

  it.each([
    ['nucl', 'BL_ORD_ID:1'],
    ['prot', 'unnamed'],
  ] as const)('a database (%s) made without -parse_seqids of a definition line that begins with a space and an empty one: the complete sequences are -entry\'s bytes, the aligned ones after the ID that the results show', async (dbtype, empty) => {
    const [program, end] = dbtype === 'prot' ? ['blastp', 'faa'] : ['blastn', 'fna'];
    const titles = await searchFiles(dbtype, 'db-search.titles', 'titles', []);
    // The results show the first word after the space (`s1`), and for the empty line `BL_ORD_ID:1` (BLASTN) or `unnamed` (BLASTP).
    expect(titles.rows).toBe(ncbi(`${program} -query db-search.query.${end} -db ${dbtype}_titles -outfmt 6`));
    expect(titles.intervals.map(({ id }) => id)).toEqual([dbtype === 'prot' ? 'p1' : 's1', empty]);
    // blastdbcmd writes `>` and the line as the database keeps it: `> s1 first subject`, `>`.
    const entries = ncbi(`blastdbcmd -db ${dbtype}_titles -entry all`);
    expect(titles.whole).toBe(titles.intervals.map(({ id }) => byShownId(entries, empty).get(id)).join(''));
    expect(titles.whole).toBe(entries);
    const ranged = titles.intervals.map(({ id, range }) => npAligned(byShownId(ncbi(`blastdbcmd -db ${dbtype}_titles -entry all -range ${range}`), empty).get(id)!, id, range));
    expect(titles.hits).toBe(ranged.join(''));
    expect(titles.hits.split('\n').filter((line) => line.startsWith('>'))).toEqual(
      dbtype === 'prot' ? ['>p1:13-72 first protein', '>unnamed:8-52'] : ['>s1:101-250 first subject', '>BL_ORD_ID:1:71-190'],
    );
  });
});

describe.skipIf(reactors === undefined)('letters that are not a record\'s own lines', () => {
  let session: EngineSession;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  it('gap lines (`>?`) of a subject, as N', async () => {
    const random = seeded(20);
    const dna = (length: number) => randomLetters(random, length, 'ACGT');
    const [a, b, c] = [dna(200), dna(150), dna(180)];
    const query = `>q\n${a}\n>?40\n${b}\n`;
    const subject = `>s1\n${c}\n${a}\n>?unk100\n>?7\n${b}\n>s2\n${reverseComplement(b)}\n>?300\n${reverseComplement(a)}\n`;
    const N = (count: number) => 'N'.repeat(count);
    const letters = [c + a + N(107) + b, reverseComplement(b) + N(300) + reverseComplement(a)];
    const run = await searched(session, { program: 'blastn', query: { text: query }, subject: { text: subject }, parameters: [] }, letters);
    // The two HSPs of a record have its gap lines between them: in the whole record, and in the flanks.
    expect(run.hsps).toHaveLength(4);
    const seen = await checkExtraction(run);
    expect(seen.records).toEqual(oids(2));
    expect(seen.strands).toEqual(new Set(['plus', 'minus']));
  });

  /** Two queries, and two subjects: one with the ID of the second query, without its version, and 120 of its 240 residues. */
  function subjectWithAQuerysId() {
    const random = seeded(21);
    const [q1, q2] = [randomLetters(random, 300, AMINO_ACIDS), randomLetters(random, 240, AMINO_ACIDS)];
    const query = `>gb|KCW91003.1| one\n${q1}\n>gb|KCW91004.1| two\n${q2}\n`;
    const subject = `>gb|KCW91004| the ID of the second query, without its version\n${q2.slice(60, 180)}\n>lcl|other\n${q1.slice(100, 200)}\n`;
    return { query, subject, found: q2, own: q2.slice(60, 180), other: q1.slice(100, 200) };
  }

  it('a subject that the run finds as a query (PSI-BLAST): that query\'s', async () => {
    const { query, subject, found, other } = subjectWithAQuerysId();
    const run = await searched(session, { program: 'psiblast', query: { text: query }, subject: { text: subject }, parameters: [['-parse_deflines', true]] }, [found, other]);
    // The record itself has other letters at these positions than sseq shows (ABI v2, `found`).
    expect(run.sources.map(({ subject }) => [subject.position, subject.id, subject.length, subject.foundAs])).toContainEqual([0, 'KCW91004.1', found.length, 1]);
    // Its title is that query's too.
    const headers = await headersOf(session, { sources: run.sources.filter(({ subject }) => subject.foundAs != null), region: { kind: 'hit' } });
    expect(headers.length).toBeGreaterThan(0);
    for (const header of headers) expect(header).toMatch(/^KCW91004\.1:\d+-\d+ two$/);
    const seen = await checkExtraction(run);
    expect(seen.records).toEqual(oids(2));
  });

  it('a subject with the ID of a query (BLASTP): its own', async () => {
    const { query, subject, own, other } = subjectWithAQuerysId();
    const run = await searched(session, { program: 'blastp', query: { text: query }, subject: { text: subject }, parameters: [['-parse_deflines', true]] }, [own, other]);
    expect(run.sources.map(({ subject }) => [subject.position, subject.id, subject.length])).toContainEqual([0, 'KCW91004', own.length]);
    expect(run.sources.filter(({ subject }) => subject.foundAs != null)).toEqual([]);
    const headers = await headersOf(session, { sources: run.sources.filter(({ subject }) => subject.position === 0), region: { kind: 'hit' } });
    expect(headers.length).toBeGreaterThan(0);
    for (const header of headers) expect(header).toMatch(/^KCW91004:\d+-\d+ the ID of the second query, without its version$/);
    const seen = await checkExtraction(run);
    expect(seen.records).toEqual(oids(2));
  });
});
