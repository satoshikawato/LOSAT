// The files of the candidates of real searches (support/extraction-check.ts) whose letters are not a record's own lines of an
// input: the subjects of a database, read from its files by blastdbcmd (domain/database-letters.ts), by OID; gap lines; and a
// subject that the run finds as a query. The databases are made here, by makeblastdb.
//
// The expected letters of a database are the ones that this file wrote into makeblastdb's input, by OID: the records go into a
// database in the input's order, and the OIDs of an alias file's databases follow one another in the order of its DBLIST.
// NCBI's blastdbcmd 2.17.0 gave the same OIDs, lengths and letters of these databases (2026-12-21), but for a protein's stops
// and gaps in -outfmt %s, where it writes the byte 255 for either; its FASTA has them.
// It needs LOSAT_WEB_REACTORS.
import { beforeAll, describe, expect, it, vi } from 'vitest';
import type { DirectoryFile, SequenceKind } from 'losat/domain';
import { findReactors } from '../../build/reactors';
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
    const file = new File([writer.toString()], 'in.fa');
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

  /** What a search of the database `name` of a chosen folder with these files is given (application/draft.ts). */
  async function database(name: string, kind: SequenceKind, folder: readonly DirectoryFile[]): Promise<Pick<SearchRequest, 'database' | 'files'>> {
    const discovery = await discoverBlastDatabases(folder.map(({ file }) => file as File), folder.map((each) => each.name));
    expect(discovery.databases.map((each) => `${each.kind} ${each.name}`)).toContain(`${kind} ${name}`);
    const { files, blastdbEnv } = assembleSearchDirectory({ subjectDb: { discovery, selectedName: name, kind } });
    return {
      database: { name, kind, fileCount: discovery.files.length, totalBytes: discovery.totalBytes, ...databaseTaxonomy(discovery, name), ...(blastdbEnv === undefined ? {} : { blastdbEnv }) },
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
    const seen = await checkExtraction(await searched(session, { program: 'blastp', query: { text: `>q\n${query}\n` }, ...db, parameters: [] }, { query: [query], subject: letters }));
    expect(seen.records.subject).toEqual(oids(9));
    expect(seen.ends.subject).toContain('both');
  });

  it('several volumes, more sequences than one blastdbcmd gives, and an alias file with a range of them', async () => {
    const query = randomLetters(seeded(12), 800, 'ACGT');
    const letters = nucleotides(13, 230, query);
    const volumes = await made('many', 'nucleotide', letters, ['-max_file_sz', '4000B']);
    expect(volumes.filter(({ name }) => /^many\.\d\d\.nin$/.test(name))).toHaveLength(13);
    const folder = [...volumes, alias('part.nal', 'TITLE part\nDBLIST many\nFIRST_OID 91\nLAST_OID 120\n')];
    for (const [name, wanted, runs] of [['many', oids(230), 2], ['part', oids(30, 90), 1]] as const) {
      const run = await searched(session, { program: 'blastn', query: { text: `>q\n${query}\n` }, ...(await database(name, 'nucleotide', folder)), parameters: [] }, { query: [query], subject: letters });
      const tools = vi.spyOn(session.engine, 'runTool');
      const seen = await checkExtraction(run);
      expect(seen.records.subject).toEqual(wanted);
      expect(seen.strands.subject).toEqual(new Set(['plus', 'minus']));
      // For each of the four files.
      expect(tools).toHaveBeenCalledTimes(4 * runs);
      tools.mockRestore();
    }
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
    const seen = await checkExtraction(await searched(session, { program: 'tblastn', query: { text: `>q\n${protein}\n` }, ...db, parameters: [] }, { query: [protein], subject: [...a, ...b] }));
    expect(seen.records.subject).toEqual(oids(24));
    expect(seen.strands.subject).toEqual(new Set(['plus', 'minus']));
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
    const run = await searched(session, { program: 'psiblast', query: { text: `>q\n${query}\n` }, ...db, parameters: [['-num_iterations', '3']] }, { query: [query], subject: letters });
    const inRound = (round: number) => run.hsps.filter((hsp) => hsp.round === round).map((hsp) => hsp.s_idx);
    const seen = await checkExtraction(run);
    expect(seen.records.subject).toEqual(oids(16));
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
    const run = await searched(session, { program: 'blastn', query: { text: `>q\n${query}\n` }, ...db, parameters: [] }, { query: [query], subject: letters });
    const tools = vi.spyOn(session.engine, 'runTool');
    const seen = await checkExtraction(run);
    // Whole, or in the ranges that hold the HSPs.
    const ranges = tools.mock.calls.map(([argv]) => argv[argv.indexOf('-range') + 1]);
    expect(ranges.slice(0, 2)).toEqual([`1-${DATABASE_RUN_LETTERS}`, `${DATABASE_RUN_LETTERS + 1}-${long.length}`]);
    tools.mockRestore();
    expect(seen.records.subject).toEqual(new Set([1]));
    expect(seen.ends.subject).toEqual(new Set(['none', 'left', 'right']));
  });
});

describe.skipIf(reactors === undefined)('letters that are not a record\'s own lines', () => {
  let session: EngineSession;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  it('gap lines (`>?`) of a query and of a subject, as N', async () => {
    const random = seeded(20);
    const dna = (length: number) => randomLetters(random, length, 'ACGT');
    const [a, b, c] = [dna(200), dna(150), dna(180)];
    const query = `>q\n${a}\n>?40\n${b}\n`;
    const subject = `>s1\n${c}\n${a}\n>?unk100\n>?7\n${b}\n>s2\n${reverseComplement(b)}\n>?300\n${reverseComplement(a)}\n`;
    const N = (count: number) => 'N'.repeat(count);
    const letters = { query: [a + N(40) + b], subject: [c + a + N(107) + b, reverseComplement(b) + N(300) + reverseComplement(a)] };
    const run = await searched(session, { program: 'blastn', query: { text: query }, subject: { text: subject }, parameters: [] }, letters);
    // Joined, the two HSPs of a record have its gap lines between them.
    expect(run.hsps).toHaveLength(4);
    const seen = await checkExtraction(run);
    expect(seen.records.subject).toEqual(oids(2));
    expect(seen.strands.subject).toEqual(new Set(['plus', 'minus']));
  });

  it('a subject that the run finds as a query: that query\'s', async () => {
    const random = seeded(21);
    const [q1, q2] = [randomLetters(random, 300, AMINO_ACIDS), randomLetters(random, 240, AMINO_ACIDS)];
    const query = `>gb|KCW91003.1| one\n${q1}\n>gb|KCW91004.1| two\n${q2}\n`;
    const subject = `>gb|KCW91004| the ID of the second query, without its version\n${q2.slice(60, 180)}\n>lcl|other\n${q1.slice(100, 200)}\n`;
    const letters = { query: [q1, q2], subject: [q2, q1.slice(100, 200)] };
    const run = await searched(session, { program: 'blastp', query: { text: query }, subject: { text: subject }, parameters: [['-parse_deflines', true]] }, letters);
    // The record itself has other letters at these positions than sseq shows (ABI v2, `found`).
    expect(run.sources.map(({ subject }) => [subject.position, subject.id, subject.length, subject.foundAs])).toContainEqual([0, 'KCW91004.1', q2.length, 1]);
    const seen = await checkExtraction(run);
    expect(seen.records.subject).toEqual(oids(2));
  });
});
