// NCBI BLAST+'s command under a run's own command in Run details, for fixed searches of the five programs and PSI-BLAST:
// the words are pinned here, and docs/evidence/losat_web_ncbi_command/check_commands.py runs both commands of each case, with
// the native LOSAT and with NCBI BLAST+ 2.17.0. With LOSAT_WEB_COMMANDS_OUT=<file>, the commands are written there for it.
import { writeFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { buildArgv, commandWords, ncbiCommandWords, renamedInputs, shellWords, type ArgvInput, type CommandEnv, type CommandInputs, type CommandReader } from '../../src/domain/argv';
import { refusedByNcbi } from '../../src/domain/ncbi-difference';
import { ownRunOutput } from '../../src/domain/output-format';

interface FixedCase {
  readonly id: string;
  readonly input: ArgvInput;
  readonly env?: CommandEnv;
  /** The inputs as the commands know them (`InputSnapshot`): the names of compressed ones once decompressed. */
  readonly inputs?: CommandInputs;
  /** LOSAT's command of the run's own output, where it reads an input under a name of its own. */
  readonly losat?: string;
  /** NCBI BLAST+'s command of the run's own output; undefined where BLAST+ refuses the search. */
  readonly ncbi: string | undefined;
}

const MADE = 'losat-run3-blastn-megablast-20261123T101530Z';

const FIXED_CASES: readonly FixedCase[] = [
  {
    id: 'blastn.default',
    input: { program: 'blastn', queryName: 'my query.fa', subjectName: "it's.fa", parameters: [] },
    ncbi: "blastn -query 'my query.fa' -subject 'it'\\''s.fa' -outfmt 0",
  },
  {
    id: 'blastn.options',
    input: {
      program: 'blastn',
      queryName: `${MADE}.query.fa`,
      subjectName: `${MADE}.subject.fa`,
      parameters: [['-task', 'blastn'], ['-reward', '2'], ['-penalty', '-3'], ['-dust', '20 64 1'], ['-strand', 'plus'], ['-lcase_masking', true]],
    },
    ncbi: `blastn -query ${MADE}.query.fa -subject ${MADE}.subject.fa -task blastn -reward 2 -penalty -3 -dust '20 64 1' -strand plus -lcase_masking -outfmt 0`,
  },
  {
    id: 'blastn.compressed',
    input: { program: 'blastn', queryName: 'q.fa.gz', subjectName: 's.fa', parameters: [], extra: ['-outfmt', '7 std qcovs'] },
    inputs: { query: { plainName: 'q.fa' } },
    ncbi: "blastn -query q.fa -subject s.fa -outfmt '7 std qcovs'",
  },
  {
    // REV-NCBICMD1 S1: two files, and the query once decompressed would have the subject's name.
    id: 'blastn.clash',
    input: { program: 'blastn', queryName: 'x.fa.gz', subjectName: 'x.fa', parameters: [] },
    inputs: { query: { plainName: 'x.fa' } },
    ncbi: 'blastn -query x_1.fa -subject x.fa -outfmt 0',
  },
  {
    // REV-NCBICMD2 S1 (b): the value of a -flag=value word is a name of the command too.
    id: 'blastn.flag_value',
    input: { program: 'blastn', queryName: 'x.fa.gz', subjectName: 'x.fa', parameters: [], extra: ['-export_search_strategy=x_1.fa'] },
    inputs: { query: { plainName: 'x.fa' } },
    ncbi: 'blastn -query x_2.fa -subject x.fa -export_search_strategy=x_1.fa -outfmt 0',
  },
  {
    // Two files of one name (other bytes): both commands read the subject under a name of its own (REV-NCBICMD2 O1).
    id: 'blastn.samename',
    input: { program: 'blastn', queryName: 'x.fa', subjectName: 'x.fa', parameters: [] },
    inputs: { query: { sha256: 'a1' }, subject: { sha256: 'b2' } },
    losat: 'losat blastn -query x.fa -subject x_1.fa -outfmt 0',
    ncbi: 'blastn -query x.fa -subject x_1.fa -outfmt 0',
  },
  {
    // A query named as the files of -outfmt 13 (REV-NCBICMD2 O2): both commands read it under a name of its own.
    id: 'blastn.results',
    input: { program: 'blastn', queryName: 'results', subjectName: 's.fa', parameters: [], extra: ['-outfmt', '13'] },
    losat: 'losat blastn -query results_1 -subject s.fa -outfmt 13 -out results',
    ncbi: 'blastn -query results_1 -subject s.fa -outfmt 13 -out results',
  },
  {
    // The same once decompressed (REV-NCBICMD2 S1 (a)): LOSAT reads results.gz as it is.
    id: 'blastn.results_gz',
    input: { program: 'blastn', queryName: 'results.gz', subjectName: 's.fa', parameters: [], extra: ['-outfmt', '13'] },
    inputs: { query: { plainName: 'results' } },
    losat: 'losat blastn -query results.gz -subject s.fa -outfmt 13 -out results',
    ncbi: 'blastn -query results_1 -subject s.fa -outfmt 13 -out results',
  },
  {
    // REV-NCBICMD3 SF1: another spelling of the free name (`./x_1.fa`) is that name too.
    id: 'blastn.flag_dot',
    input: { program: 'blastn', queryName: 'x.fa.gz', subjectName: 'x.fa', parameters: [], extra: ['-export_search_strategy', './x_1.fa'] },
    inputs: { query: { plainName: 'x.fa' } },
    ncbi: 'blastn -query x_2.fa -subject x.fa -export_search_strategy ./x_1.fa -outfmt 0',
  },
  {
    // REV-NCBICMD3 SF2: the names of both commands are chosen once, as one line says to make them in one folder.
    id: 'blastn.one_line',
    input: { program: 'blastn', queryName: 'results.gz', subjectName: 'results', parameters: [], extra: ['-outfmt', '13'] },
    inputs: { query: { plainName: 'results' } },
    losat: 'losat blastn -query results.gz -subject results_2 -outfmt 13 -out results',
    ncbi: 'blastn -query results_1 -subject results_2 -outfmt 13 -out results',
  },
  {
    // REV-NCBICMD3 N1: -outfmt 13 -out results writes results_1.json, the first report, too.
    id: 'blastn.report_name',
    input: { program: 'blastn', queryName: 'results_1.json', subjectName: 's.fa', parameters: [], extra: ['-outfmt', '13'] },
    losat: 'losat blastn -query results_1_1.json -subject s.fa -outfmt 13 -out results',
    ncbi: 'blastn -query results_1_1.json -subject s.fa -outfmt 13 -out results',
  },
  {
    // REV-NCBICMD4 R1: a path from / into the command's folder names x_1.fa there too.
    id: 'blastn.flag_path',
    input: { program: 'blastn', queryName: 'x.fa.gz', subjectName: 'x.fa', parameters: [], extra: ['-export_search_strategy', '/proc/self/cwd/x_1.fa'] },
    inputs: { query: { plainName: 'x.fa' } },
    ncbi: 'blastn -query x_2.fa -subject x.fa -export_search_strategy /proc/self/cwd/x_1.fa -outfmt 0',
  },
  {
    // REV-NCBICMD4 R2: -outfmt 014 is 14, which writes results_1.xml, … too.
    id: 'blastn.report_zero',
    input: { program: 'blastn', queryName: 'results_1.xml', subjectName: 's.fa', parameters: [], extra: ['-outfmt', '014'] },
    losat: 'losat blastn -query results_1_1.xml -subject s.fa -outfmt 014 -out results',
    ncbi: 'blastn -query results_1_1.xml -subject s.fa -outfmt 014 -out results',
  },
  {
    id: 'blastn.sam',
    input: { program: 'blastn', queryName: 'q.fa', subjectName: 's.fa', parameters: [], extra: ['-outfmt=17 SQ'] },
    ncbi: "blastn -query q.fa -subject s.fa '-outfmt=17 SQ'",
  },
  {
    id: 'blastn.window_masker_db',
    input: { program: 'blastn', queryName: 'q.fa', subjectName: 's.fa', parameters: [['-task', 'blastn'], ['-window_masker_db', 'my counts.obinary']] },
    ncbi: "blastn -query q.fa -subject s.fa -task blastn -window_masker_db 'my counts.obinary' -outfmt 0",
  },
  {
    id: 'blastn.window_masker_taxid',
    input: { program: 'blastn', queryName: 'q.fa', subjectName: 's.fa', parameters: [['-task', 'blastn'], ['-window_masker_taxid', '562']] },
    ncbi: 'blastn -query q.fa -subject s.fa -task blastn -window_masker_taxid 562 -outfmt 0',
  },
  {
    id: 'blastp.default',
    input: { program: 'blastp', queryName: 'q.faa', subjectName: 's.faa', parameters: [] },
    ncbi: 'blastp -query q.faa -subject s.faa -outfmt 0',
  },
  {
    id: 'blastp.options',
    input: {
      program: 'blastp',
      queryName: 'q.faa',
      subjectName: 's.faa',
      parameters: [['-evalue', '1e-3'], ['-matrix', 'BLOSUM45'], ['-gapopen', '14'], ['-gapextend', '2'], ['-seg', 'yes'], ['-comp_based_stats', '3']],
      extra: ['-outfmt', '6 qseqid sseqid pident evalue bitscore'],
    },
    ncbi: "blastp -query q.faa -subject s.faa -evalue 1e-3 -matrix BLOSUM45 -gapopen 14 -gapextend 2 -seg yes -comp_based_stats 3 -outfmt '6 qseqid sseqid pident evalue bitscore'",
  },
  {
    id: 'blastp.taxids',
    input: { program: 'blastp', queryName: 'q.faa', databaseName: 'protdb/tfp', parameters: [['-taxids', '40674']], extra: ['-outfmt', '6 qseqid sseqid staxid sscinames'] },
    env: { blastdb: 'protdb' },
    ncbi: "BLASTDB=protdb blastp -query q.faa -db protdb/tfp -taxids 40674 -outfmt '6 qseqid sseqid staxid sscinames'",
  },
  {
    id: 'blastp.negative_taxidlist',
    input: { program: 'blastp', queryName: 'q.faa', databaseName: 'my dbs/tfp', parameters: [['-negative_taxidlist', 'taxids.txt']] },
    env: { blastdb: 'my dbs' },
    ncbi: `BLASTDB='my dbs' blastp -query q.faa -db '"my dbs/tfp"' -negative_taxidlist taxids.txt -outfmt 0`,
  },
  {
    id: 'blastx.default',
    input: { program: 'blastx', queryName: 'q.fa', subjectName: 's.faa', parameters: [] },
    ncbi: 'blastx -query q.fa -subject s.faa -outfmt 0',
  },
  {
    id: 'blastx.files',
    input: { program: 'blastx', queryName: 'q.fa', subjectName: 's.faa', parameters: [['-query_gencode', '4'], ['-word_size', '3']], extra: ['-outfmt', '13'] },
    ncbi: 'blastx -query q.fa -subject s.faa -query_gencode 4 -word_size 3 -outfmt 13 -out results',
  },
  {
    id: 'tblastn.default',
    input: { program: 'tblastn', queryName: 'q.faa', subjectName: 's.fa', parameters: [] },
    ncbi: 'tblastn -query q.faa -subject s.fa -outfmt 0',
  },
  {
    id: 'tblastn.in_pssm',
    input: { program: 'tblastn', queryFile: { flag: '-in_pssm', name: 'q.asn' }, subjectName: 's.fa', parameters: [['-evalue', '10']] },
    ncbi: 'tblastn -in_pssm q.asn -subject s.fa -evalue 10 -outfmt 0',
  },
  {
    id: 'tblastn.db_gencode4',
    input: { program: 'tblastn', queryName: 'q.faa', subjectName: 's.fa', parameters: [['-db_gencode', '4']] },
    ncbi: 'tblastn -query q.faa -subject s.fa -db_gencode 4 -outfmt 0',
  },
  {
    id: 'tblastn.db_gencode32',
    input: { program: 'tblastn', queryName: 'q.faa', subjectName: 's.fa', parameters: [['-db_gencode', '32']] },
    ncbi: undefined,
  },
  {
    id: 'tblastx.default',
    input: { program: 'tblastx', queryName: 'q.fa', subjectName: 's.fa', parameters: [] },
    ncbi: 'tblastx -query q.fa -subject s.fa -outfmt 0',
  },
  {
    id: 'tblastx.db_gencode5',
    input: { program: 'tblastx', queryName: 'q.fa', subjectName: 's.fa', parameters: [['-query_gencode', '5'], ['-db_gencode', '5'], ['-seg', 'no']] },
    ncbi: 'tblastx -query q.fa -subject s.fa -query_gencode 5 -db_gencode 5 -seg no -outfmt 0',
  },
  {
    id: 'psiblast.in_msa',
    input: { program: 'psiblast', queryFile: { flag: '-in_msa', name: 'q.aln' }, databaseName: 'my dbs/paja', parameters: [['-num_iterations', '2']] },
    ncbi: `psiblast -in_msa q.aln -db '"my dbs/paja"' -num_iterations 2 -outfmt 0`,
  },
];

describe("NCBI BLAST+'s command of fixed searches", () => {
  const cases = FIXED_CASES.map(({ id, input, env, inputs = {}, losat, ncbi }) => {
    const argv = buildArgv(input);
    const refused = refusedByNcbi(input.program, argv);
    const own = ownRunOutput(argv);
    // The files that each command reads under a name of its own, which check_commands.py makes as the page says.
    const named = (output: typeof own, reader: CommandReader) =>
      renamedInputs(argv, output, inputs, reader).map(({ role, name, to, decompress }) => ({ role, name, to, decompress }));
    const pair = (output: typeof own) => ({
      losat: shellWords(commandWords(argv, output, env, inputs)),
      ncbi: shellWords(ncbiCommandWords(argv, output, env, inputs)),
      named: { losat: named(output, 'losat'), ncbi: named(output, 'ncbi') },
    });
    return { id, program: input.program, expected: { losat: losat ?? shellWords(commandWords(argv, own, env)), ncbi }, refused, own: pair(own), tabular: pair(6) };
  });

  it.each(cases)('$id', ({ expected, refused, own }) => {
    expect(refused).toBe(expected.ncbi === undefined);
    expect(own.losat).toBe(expected.losat);
    if (expected.ncbi !== undefined) expect(own.ncbi).toBe(expected.ncbi);
  });

  const out = process.env['LOSAT_WEB_COMMANDS_OUT'];
  it.skipIf(out === undefined)('writes the commands for check_commands.py', () => {
    writeFileSync(out!, `${JSON.stringify(cases.map(({ id, program, refused, own, tabular }) => ({ id, program, refused, own, tabular })), null, 1)}\n`);
  });
});
