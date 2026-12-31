import { describe, expect, it } from 'vitest';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { toProgramDescription } from 'losat';
import { ARCHIVE_STREAM, CUSTOM_OUTPUT, type ProgramId } from 'losat/domain';
import {
  argvParts,
  buildArgv,
  commandWords,
  madeCommandWords,
  ncbiCommandWords,
  renamedInputs,
  optionNames,
  optionValue,
  refusedFields,
  runTask,
  RESERVED_FLAGS,
  shellWords,
  splitOptions,
  userArgv,
  toShellCommand,
  twoFilesOfOneName,
  type CommandInputs,
} from '../../src/domain/argv';
import { ALL_DB_FILTER_FLAGS, FILTERING_DB_FLAG } from '../../src/domain/blast-db';
import { writtenValue } from '../../src/domain/parameters';
import { PROGRAMS } from '../../src/domain/programs';

describe('buildArgv', () => {
  it('puts the program and input names first, then parameters in the given order', () => {
    const argv = buildArgv({
      program: 'blastn',
      queryName: 'q.fa',
      subjectName: 's.fa',
      parameters: [
        ['-task', 'blastn'],
        ['-evalue', '1e-5'],
        ['-lcase_masking', true],
      ],
    });
    expect(argv).toEqual(['blastn', '-query', 'q.fa', '-subject', 's.fa', '-task', 'blastn', '-evalue', '1e-5', '-lcase_masking']);
    expect(Object.isFrozen(argv)).toBe(true);
  });

  it.each(RESERVED_FLAGS)('rejects the application-managed flag %s', (flag) => {
    expect(() =>
      buildArgv({ program: 'blastp', queryName: 'q.fa', subjectName: 's.fa', parameters: [[flag, 'x']] }),
    ).toThrow(/managed by LOSAT/);
  });

  it('rejects parameters that are not flags', () => {
    expect(() =>
      buildArgv({ program: 'blastp', queryName: 'q.fa', subjectName: 's.fa', parameters: [['evalue', '1']] }),
    ).toThrow();
  });

  it('puts the words of Additional options after the parameters, as they are', () => {
    const argv = buildArgv({
      program: 'blastn',
      queryName: 'q.fa',
      subjectName: 's.fa',
      parameters: [['-evalue', '1e-5']],
      extra: ['-ungapped', '-dust', '20 64 1', '-qcov_hsp_perc=50'],
    });
    expect(argv).toEqual(['blastn', '-query', 'q.fa', '-subject', 's.fa', '-evalue', '1e-5', '-ungapped', '-dust', '20 64 1', '-qcov_hsp_perc=50']);
  });

  it.each(RESERVED_FLAGS.filter((flag) => flag !== '-num_threads').flatMap((flag) => [flag, `${flag}=x`]))(
    'rejects the application-managed %s among the words of Additional options',
    (word) => {
      expect(() =>
        buildArgv({ program: 'blastp', queryName: 'q.fa', subjectName: 's.fa', parameters: [], extra: ['-evalue', '1', word] }),
      ).toThrow(`${word.split('=')[0]} is managed by LOSAT`);
    },
  );

  it.each(['-num_threads', '-num_threads=2'])('names the control of the threads for %s in Additional options (W5 OP)', (word) => {
    expect(() =>
      buildArgv({ program: 'blastn', queryName: 'q.fa', subjectName: 's.fa', parameters: [], extra: [word, '2'] }),
    ).toThrow('-num_threads is set in the form: Threads');
  });

  // The engine reads -outfmt as the CLI does, and adds the output of the other formats and of 6 and 7
  // with fields (WA2-OP-03, W11): the application passes its words on, and the engine refuses what a
  // run does not write.
  it.each([
    [['-outfmt', '6 qseqid sseqid pident']],
    [['-outfmt=7 std qcovs']],
    [['-outfmt', '5']],
    [['-outfmt', '6']],
  ])('passes %j of Additional options to the engine as they are', (words) => {
    const argv = buildArgv({ program: 'blastp', queryName: 'q.fa', subjectName: 's.fa', parameters: [], extra: words });
    expect(argv).toEqual(['blastp', '-query', 'q.fa', '-subject', 's.fa', ...words]);
  });

  // The engine's validation drops a last empty word of its NUL-separated argv, and a run adds
  // -num_threads after a last --: the validation and the run would read them differently.
  it.each([
    ['', "Additional options: '' is not accepted"],
    ['--', 'Additional options: -- is not accepted'],
    ['a\0b', 'Additional options: a NUL character is not accepted'],
  ])('refuses the word %j among the words of Additional options', (word, message) => {
    expect(() =>
      buildArgv({ program: 'blastn', queryName: 'q.fa', subjectName: 's.fa', parameters: [], extra: ['-ungapped', word] }),
    ).toThrow(message);
  });

  // WA-FM-04: the CLI's message for these words names -subject or -num_threads, which the browser sets itself.
  const extra = (program: ProgramId, words: readonly string[]) => () =>
    buildArgv({ program, queryName: 'q.fa', subjectName: 's.fa', parameters: [], extra: words });
  // Line WQA's D14, 2026-11-20: the engine prints the command line's help or version for these words, as the CLI does
  // (WA-FM-05 refused the help words).
  it.each(['-h', '-help', '-help-full', '-xmlhelp', '-version', '-version-full', '-version-full-xml', '-version-full-json'])(
    'passes %s, which asks the CLI for its help or version, to the engine',
    (word) => {
      for (const program of PROGRAMS) expect(extra(program.id, ['-evalue', '1', word])(), program.id).toContain(word);
    },
  );

  it('builds a database search argv with -db when databaseName is given', () => {
    const argv = buildArgv({
      program: 'blastn',
      queryName: 'q.fa',
      databaseName: 'mydb/nt_small',
      parameters: [
        ['-seqidlist', 'ids.txt'],
        ['-filtering_db', 'repeats/rep'],
      ],
    });
    expect(argv).toEqual(['blastn', '-query', 'q.fa', '-db', 'mydb/nt_small', '-seqidlist', 'ids.txt', '-filtering_db', 'repeats/rep']);
    expect(userArgv({ argv })).toEqual(argv);
    expect(userArgv({ argv, prints: 'version' })).toEqual(['blastn', '-seqidlist', 'ids.txt', '-filtering_db', 'repeats/rep']);
  });

  it('writes -db as the command line reads it: a database whose path holds a space between double quotes, shown so that it pastes (line WW, WW4d)', () => {
    // The repeats database as the form writes it (`writtenValue` of the Repeats database field), from its real name.
    const repeatsField = PROGRAMS.find((program) => program.id === 'blastn')!
      .sections.flatMap((section) => section.fields)
      .find((field) => field.flag === FILTERING_DB_FLAG)!;
    const repeats = writtenValue(repeatsField, 'rep dbs/rep', undefined);
    expect(repeats).toBe('"rep dbs/rep"');
    const argv = buildArgv({ program: 'blastn', queryName: 'q.fa', databaseName: 'my dbs/ndb', parameters: [[FILTERING_DB_FLAG, repeats!]] });
    expect(argv).toEqual(['blastn', '-query', 'q.fa', '-db', '"my dbs/ndb"', '-filtering_db', '"rep dbs/rep"']);
    // The shell gives the engine the word "my dbs/ndb" with its quotes, as native `losat blastn -db '"my dbs/ndb"'` reads it.
    expect(toShellCommand(argv, 0)).toBe(`losat blastn -query q.fa -db '"my dbs/ndb"' -filtering_db '"rep dbs/rep"' -outfmt 0`);
    expect(splitOptions(shellWords(argv.slice(1)))).toEqual(argv.slice(1));
    expect(commandWords(argv, 6, { blastdb: 'my dbs' })).toEqual(['BLASTDB=my dbs', 'losat', ...argv, '-outfmt', '6']);
    expect(optionNames(commandWords(argv, 6), () => true).filter((part) => part.name).map((part) => part.text)).toEqual(['-query', '-db', '-filtering_db', '-outfmt']);
    expect(userArgv({ argv, prints: 'version' })).toEqual(['blastn', '-filtering_db', '"rep dbs/rep"']);
    // A name that the list cannot carry is no argv, with the reason.
    expect(() => buildArgv({ program: 'blastp', queryName: 'q.fa', databaseName: 'q"d/pdb', parameters: [] })).toThrow(
      'A database named "q"d/pdb" cannot be in -db: a double quote there starts or ends a name.',
    );
  });

  it('directs -db typed in Additional options to the Subject control, and lets database filter options pass through to the engine (WQA D12b + RG-D4 W2)', () => {
    for (const program of PROGRAMS) {
      expect(extra(program.id, ['-db', 'nt']), program.id).toThrow(/^-db is set in the form: Subject$/);
      expect(extra(program.id, ['-db=nt']), program.id).toThrow(/^-db is set in the form: Subject$/);
      for (const flag of ALL_DB_FILTER_FLAGS) {
        expect(extra(program.id, [flag, 'x'])(), `${program.id} ${flag}`).toEqual([program.id, '-query', 'q.fa', '-subject', 's.fa', flag, 'x']);
      }
    }
    expect(extra('blastn', [FILTERING_DB_FLAG, 'repeats'])()).toEqual(['blastn', '-query', 'q.fa', '-subject', 's.fa', FILTERING_DB_FLAG, 'repeats']);
  });

  it("lists the database options in each mode's engine description (describe)", () => {
    const described = JSON.parse(readFileSync(resolve(import.meta.dirname, '../../src/infra/fake/describe.json'), 'utf8')) as Record<string, unknown>;
    const commonDbFlags = [
      '-db',
      '-gilist',
      '-negative_gilist',
      '-seqidlist',
      '-negative_seqidlist',
      '-taxids',
      '-taxidlist',
      '-negative_taxids',
      '-negative_taxidlist',
      '-no_taxid_expansion',
    ];
    for (const program of PROGRAMS) {
      const flags = toProgramDescription(described[program.id]).parameters.map((option) => option.flag);
      expect(flags, program.id).toEqual(expect.arrayContaining(commonDbFlags));
      if (program.id !== 'psiblast') {
        expect(flags, program.id).toEqual(expect.arrayContaining(['-db_soft_mask', '-db_hard_mask']));
      }
      const ipg = ['-ipglist', '-negative_ipglist'].filter((flag) => flags.includes(flag));
      expect(ipg, program.id).toEqual(
        program.id === 'blastp' || program.id === 'blastx' || program.id === 'psiblast' ? ['-ipglist', '-negative_ipglist'] : [],
      );
      if (program.id === 'blastn') expect(flags).toContain(FILTERING_DB_FLAG);
    }
  });

  it('refuses -mt_mode, which goes with the threads that LOSAT sets, where the CLI has it', () => {
    for (const program of ['blastn', 'blastp', 'blastx', 'tblastn'] as const) {
      expect(extra(program, ['-mt_mode', '1']), program).toThrow('-mt_mode is managed by LOSAT');
    }
    // TBLASTX's CLI has no -mt_mode: the engine's message says so.
    expect(extra('tblastx', ['-mt_mode', '1'])()).toEqual(['tblastx', '-query', 'q.fa', '-subject', 's.fa', '-mt_mode', '1']);
  });
});

describe('optionNames (WA-FM-07)', () => {
  const valued = new Set(['-task', '-penalty', '-dust', '-strand', '-evalue']);
  const takesValue = (flag: string) => valued.has(flag);

  it("tells an option's name from a value that starts with '-', with the options that take a value", () => {
    const words = ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-penalty', '-3', '-lcase_masking', '-dust', '20 64 1', '-strand=minus', '-evalue', '-1'];
    const parts = optionNames(words, takesValue);
    expect(parts.filter((part) => part.name).map((part) => part.text)).toEqual(['-query', '-subject', '-penalty', '-lcase_masking', '-dust', '-strand=minus', '-evalue']);
    // The text is the command line's, so that a copy reads back as the same words.
    const text = parts.map((part) => part.text).join(' ');
    expect(text).toBe(shellWords(words));
    expect(splitOptions(text)).toEqual(words);
  });

  it('reads the options that the application manages as taking a value (the command of an output format)', () => {
    const parts = optionNames(commandWords(['blastn', '-query', '-q.fa', '-subject', 's.fa'], 6), takesValue);
    expect(parts.filter((part) => part.name).map((part) => part.text)).toEqual(['-query', '-subject', '-outfmt']);
    const custom = optionNames(commandWords(['blastn', '-query', 'q.fa', '-outfmt', '-6 qseqid', '-subject', 's.fa'], CUSTOM_OUTPUT), takesValue);
    expect(custom.filter((part) => part.name).map((part) => part.text)).toEqual(['-query', '-outfmt', '-subject']);
  });

  it("names every word that starts with '-' while the grammar is unknown", () => {
    expect(optionNames(['-penalty', '-3'], undefined).map((part) => part.name)).toEqual([true, true]);
  });
});

describe('splitOptions', () => {
  it.each([
    ['', []],
    ['  \t\n ', []],
    ['-ungapped  -qcov_hsp_perc 50', ['-ungapped', '-qcov_hsp_perc', '50']],
    ["-dust '20 64 1'", ['-dust', '20 64 1']],
    ['-dust "20 64 1" -penalty -3', ['-dust', '20 64 1', '-penalty', '-3']],
    ['-dust 20\\ 64\\ 1', ['-dust', '20 64 1']],
    ["a'b c'd", ['ab cd']],
    ["''", ['']],
    ['"a \\"b\\" \\\\ \\x"', ['a "b" \\ \\x']],
    ["'a\\b'", ['a\\b']],
  ])('reads %j as a shell does', (text, words) => {
    expect(splitOptions(text)).toEqual(words);
  });

  it('refuses an unclosed quote', () => {
    expect(() => splitOptions("-dust '20 64 1")).toThrow("Additional options: a quote (') is not closed");
    expect(() => splitOptions('-dust "20 64 1')).toThrow('Additional options: a quote (") is not closed');
  });

  it('reads back the words of the CLI command', () => {
    const words = ['-dust', '20 64 1', "it's", '', 'a"b', 'back\\slash'];
    const command = toShellCommand(['blastn', ...words], 6);
    expect(splitOptions(command)).toEqual(['losat', 'blastn', ...words, '-outfmt', '6']);
  });
});

describe('shellWords', () => {
  it('quotes the words that need it, so that they read back', () => {
    const words = ['-task', 'blastn', '-dust', '20 64 1', '-penalty', '-3', "it's"];
    expect(shellWords(words)).toBe("-task blastn -dust '20 64 1' -penalty -3 'it'\\''s'");
    expect(splitOptions(shellWords(words))).toEqual(words);
  });
});

describe('toShellCommand', () => {
  it('quotes only the words that need quoting and always writes -outfmt', () => {
    expect(toShellCommand(['blastn', '-query', 'my query.fa', '-subject', "it's.fa"], 6)).toBe(
      "losat blastn -query 'my query.fa' -subject 'it'\\''s.fa' -outfmt 6",
    );
  });

  // The argv's own -outfmt (WA2-OP-03): the command of a format that every run writes has that
  // format's -outfmt in its place; the command of the output of the argv's -outfmt is the argv.
  it("writes the format's -outfmt for the formats of every run, and the argv's own once for its output", () => {
    const argv = ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '6 qseqid sseqid pident', '-evalue', '1'];
    expect(toShellCommand(argv, 0)).toBe('losat blastn -query q.fa -subject s.fa -evalue 1 -outfmt 0');
    expect(toShellCommand(argv, 7)).toBe('losat blastn -query q.fa -subject s.fa -evalue 1 -outfmt 7');
    expect(toShellCommand(argv, CUSTOM_OUTPUT)).toBe("losat blastn -query q.fa -subject s.fa -outfmt '6 qseqid sseqid pident' -evalue 1");
    const joined = ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt=7 std qcovs'];
    expect(commandWords(joined, 6)).toEqual(['losat', 'blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '6']);
    expect(commandWords(joined, CUSTOM_OUTPUT)).toEqual(['losat', ...joined]);
    // -outfmt 6 adds no output, and the commands of the formats leave it out too.
    expect(commandWords(['blastp', '-outfmt', '6'], 0)).toEqual(['losat', 'blastp', '-outfmt', '0']);
    // The CLI writes 13 and 14 as files: the command names the -out of the archive's files.
    expect(toShellCommand(['blastp', '-query', 'q.fa', '-outfmt', '13'], CUSTOM_OUTPUT)).toBe('losat blastp -query q.fa -outfmt 13 -out results');
    expect(toShellCommand(['blastp', '-outfmt=+014 x'], CUSTOM_OUTPUT)).toBe("losat blastp '-outfmt=+014 x' -out results");
    expect(toShellCommand(['blastp', '-outfmt', '14'], 6)).toBe('losat blastp -outfmt 6');
  });

  it('prepends BLASTDB=<dir> when a folder-picked database mounted taxonomy files at root (F1)', () => {
    const argv = ['blastp', '-query', 'q.faa', '-db', 'protdb/tfp', '-taxids', '40674'];
    expect(commandWords(argv, 6, { blastdb: 'protdb' })).toEqual([
      'BLASTDB=protdb',
      'losat',
      'blastp',
      '-query',
      'q.faa',
      '-db',
      'protdb/tfp',
      '-taxids',
      '40674',
      '-outfmt',
      '6',
    ]);
    expect(toShellCommand(argv, 6, { blastdb: 'protdb' })).toBe(
      'BLASTDB=protdb losat blastp -query q.faa -db protdb/tfp -taxids 40674 -outfmt 6',
    );
    const spaced = toShellCommand(['blastp', '-query', 'q.faa', '-db', 'my db/tfp'], 6, { blastdb: 'my db' });
    expect(spaced).toBe("BLASTDB='my db' losat blastp -query q.faa -db 'my db/tfp' -outfmt 6");
    expect(splitOptions(spaced)).toEqual(['BLASTDB=my db', 'losat', 'blastp', '-query', 'q.faa', '-db', 'my db/tfp', '-outfmt', '6']);
    expect(
      optionNames(commandWords(argv, 6, { blastdb: 'protdb' }), (flag) => flag === '-taxids')
        .filter((part) => part.name)
        .map((part) => part.text),
    ).toEqual(['-query', '-db', '-taxids', '-outfmt']);
  });
});

describe('ncbiCommandWords', () => {
  const ncbi = (argv: readonly string[], ...rest: [output: 0 | typeof CUSTOM_OUTPUT, env?: { blastdb: string }, inputs?: CommandInputs]) =>
    shellWords(ncbiCommandWords(argv, ...rest));

  it("has every word of LOSAT's command but losat, for every kind of search", () => {
    const name = 'losat-run3-blastn-megablast-20261123T101530Z';
    const argvs: ReadonlyArray<readonly [argv: readonly string[], output: 0 | typeof CUSTOM_OUTPUT, env?: { blastdb: string }]> = [
      [['blastn', '-query', 'my query.fa', '-subject', "it's.fa", '-penalty', '-3', '-dust', '20 64 1'], 0],
      // Files that the page makes have the run's own names, which they are saved under.
      [['blastn', '-query', `${name}.query.fa`, '-subject', `${name}.subject.fa`], 0],
      [['blastn', '-query', 'q.fa', '-subject', 's.fa', '-window_masker_db', 'my counts.obinary'], 0],
      [['blastn', '-query', 'q.fa', '-subject', 's.fa', '-window_masker_taxid', '9606'], 0],
      [['blastp', '-query', 'q.faa', '-db', '"my dbs/tfp"', '-taxidlist', 'taxids.txt'], 0, { blastdb: 'my dbs:other' }],
      [['blastp', '-query', 'q.faa', '-subject', 's.faa', '-outfmt', '6 qseqid staxids', '-evalue', '1'], CUSTOM_OUTPUT],
      [['blastx', '-query', 'q.fa', '-subject', 's.faa', '-outfmt=13'], CUSTOM_OUTPUT],
      [['tblastn', '-in_pssm', 'q.pssm', '-subject', 's.fa', '-db_gencode', '4'], 0],
      [['psiblast', '-in_msa', 'q.aln', '-db', 'swissprot', '-num_iterations', '3'], 0],
    ];
    for (const [argv, output, env] of argvs) {
      expect(ncbiCommandWords(argv, output, env)).toEqual(commandWords(argv, output, env).filter((word) => word !== 'losat'));
    }
    expect(ncbi(argvs[0]![0], 0)).toBe("blastn -query 'my query.fa' -subject 'it'\\''s.fa' -penalty -3 -dust '20 64 1' -outfmt 0");
    expect(ncbi(argvs[4]![0], 0, argvs[4]![2])).toBe(
      `BLASTDB='my dbs:other' blastp -query q.faa -db '"my dbs/tfp"' -taxidlist taxids.txt -outfmt 0`,
    );
    expect(ncbi(argvs[6]![0], CUSTOM_OUTPUT)).toBe('blastx -query q.fa -subject s.faa -outfmt=13 -out results');
  });

  it('names a compressed file as it is once decompressed, and only that file', () => {
    const argv = ['blastn', '-query', 'q.fa.gz', '-subject', 's.fa.zst', '-outfmt', '7', '-evalue', '1'];
    expect(ncbi(argv, 0, undefined, { query: { plainName: 'q.fa' }, subject: { plainName: 's.fa' } })).toBe('blastn -query q.fa -subject s.fa -evalue 1 -outfmt 0');
    expect(ncbi(argv, 0, undefined, { subject: { plainName: 's.fa' } })).toBe('blastn -query q.fa.gz -subject s.fa -evalue 1 -outfmt 0');
    expect(ncbi(['blastn', '-query', 'q.fa.gz', '-db', 'nt'], 0, undefined, { query: { plainName: 'q.fa' } })).toBe('blastn -query q.fa -db nt -outfmt 0');
  });

  // REV-NCBICMD1 S1: query x.fa.gz and subject x.fa, two files. `-query x.fa -subject x.fa` made BLAST+ 2.17.0 search the subject
  // against itself (gunzip: "x.fa already exists; not overwritten"; answered y, it overwrote the subject).
  it('names a decompressed file so that it meets no other file of the command', () => {
    const plainQuery = { query: { plainName: 'x.fa' } };
    expect(ncbi(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa'], 0, undefined, plainQuery)).toBe('blastn -query x_1.fa -subject x.fa -outfmt 0');
    // Both compressed to one name: the query keeps it.
    expect(ncbi(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa.zst'], 0, undefined, { query: { plainName: 'x.fa' }, subject: { plainName: 'x.fa' } })).toBe(
      'blastn -query x.fa -subject x_1.fa -outfmt 0',
    );
    expect(ncbi(['blastn', '-query', 's.fa', '-subject', 's.fa.bz2'], 0, undefined, { subject: { plainName: 's.fa' } })).toBe('blastn -query s.fa -subject s_1.fa -outfmt 0');
    // Another file of the command, and the first free number.
    expect(ncbi(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa', '-logfile', 'x_1.fa'], 0, undefined, plainQuery)).toBe(
      'blastn -query x_2.fa -subject x.fa -logfile x_1.fa -outfmt 0',
    );
    // Without case, as macOS and Windows compare names; a name without an extension.
    expect(ncbi(['blastn', '-query', 'X.FA.GZ', '-subject', 'x.fa'], 0, undefined, { query: { plainName: 'X.FA' } })).toBe('blastn -query X_1.FA -subject x.fa -outfmt 0');
    expect(ncbi(['blastn', '-query', 'reads.gz', '-subject', 'reads'], 0, undefined, { query: { plainName: 'reads' } })).toBe('blastn -query reads_1 -subject reads -outfmt 0');
    // One file as query and subject is decompressed once, to one name.
    expect(ncbi(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa.gz'], 0, undefined, { query: { plainName: 'x.fa' }, subject: { plainName: 'x.fa' } })).toBe(
      'blastn -query x.fa -subject x.fa -outfmt 0',
    );
    expect(renamedInputs(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa'], 0, plainQuery, 'ncbi')).toEqual([{ role: 'query', name: 'x.fa.gz', to: 'x_1.fa', decompress: true }]);
  });

  // Two files of one name as query and subject (outside REV-NCBICMD1): `-query x.fa -subject x.fa` reads one file
  // for both. What they hold (`sha256`) tells two files from one file given twice.
  it('reads the second of two files of one name under a name of its own, and one file given twice under its name', () => {
    const two = { query: { sha256: 'a1' }, subject: { sha256: 'b2' } };
    expect(ncbi(['blastn', '-query', 'x.fa', '-subject', 'x.fa'], 0, undefined, two)).toBe('blastn -query x.fa -subject x_1.fa -outfmt 0');
    expect(renamedInputs(['blastn', '-query', 'x.fa', '-subject', 'x.fa'], 0, two, 'ncbi')).toEqual([{ role: 'subject', name: 'x.fa', to: 'x_1.fa', decompress: false }]);
    // Without case; and two compressed files of one name, each decompressed to a name of its own.
    expect(ncbi(['blastn', '-query', 'X.fa', '-subject', 'x.fa', '-logfile', 'x_1.fa'], 0, undefined, two)).toBe(
      'blastn -query X.fa -subject x_2.fa -logfile x_1.fa -outfmt 0',
    );
    const compressed = { query: { plainName: 'x.fa', sha256: 'a1' }, subject: { plainName: 'x.fa', sha256: 'b2' } };
    expect(ncbi(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa.gz'], 0, undefined, compressed)).toBe('blastn -query x.fa -subject x_1.fa -outfmt 0');
    // One file (the same sequences) as query and subject: one name, as the user has it.
    const one = { query: { sha256: 'a1' }, subject: { sha256: 'a1' } };
    expect(ncbi(['blastn', '-query', 'x.fa', '-subject', 'x.fa'], 0, undefined, one)).toBe('blastn -query x.fa -subject x.fa -outfmt 0');
    expect(renamedInputs(['blastn', '-query', 'x.fa', '-subject', 'x.fa'], 0, one, 'ncbi')).toEqual([]);
    expect(ncbi(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa.gz'], 0, undefined, { query: { ...compressed.query }, subject: { ...compressed.query } })).toBe(
      'blastn -query x.fa -subject x.fa -outfmt 0',
    );
    // A database of the query's name is not a file of that name.
    expect(ncbi(['blastn', '-query', 'nt', '-db', 'nt'], 0, undefined, two)).toBe('blastn -query nt -db nt -outfmt 0');
  });

  // REV-NCBICMD2 S1 (a): BLAST+ 2.17.0 opens -out first. `-query results … -outfmt 13 -out results` emptied the decompressed
  // query ("Query is Empty!", exit 0, no results_1.json). The name that the command writes is taken like the argv's words.
  it('names a decompressed file so that it meets no name that the command writes', () => {
    const files = (query: string, subject: string, outfmt: string) => ['blastn', '-query', query, '-subject', subject, '-outfmt', outfmt];
    expect(ncbi(files('results.gz', 's.fa', '13'), CUSTOM_OUTPUT, undefined, { query: { plainName: 'results' } })).toBe(
      'blastn -query results_1 -subject s.fa -outfmt 13 -out results',
    );
    expect(ncbi(files('q.fa', 'Results.gz', '14'), CUSTOM_OUTPUT, undefined, { subject: { plainName: 'Results' } })).toBe(
      'blastn -query q.fa -subject Results_1 -outfmt 14 -out results',
    );
    // The command of another output writes no file: the name stays.
    expect(ncbi(files('results.gz', 's.fa', '13'), 0, undefined, { query: { plainName: 'results' } })).toBe('blastn -query results -subject s.fa -outfmt 0');
  });

  // REV-NCBICMD2 S1 (b): `-export_search_strategy=x_1.fa` is one word, and BLAST+ emptied x_1.fa, the decompressed query, through it.
  it('takes the value of a -flag=value word as a name of the command', () => {
    const plainQuery = { query: { plainName: 'x.fa' } };
    expect(ncbi(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa', '-export_search_strategy=x_1.fa'], 0, undefined, plainQuery)).toBe(
      'blastn -query x_2.fa -subject x.fa -export_search_strategy=x_1.fa -outfmt 0',
    );
    const two = { query: { sha256: 'a1' }, subject: { sha256: 'b2' } };
    expect(ncbi(['blastn', '-query', 'x.fa', '-subject', 'x.fa', '-logfile=X_1.FA'], 0, undefined, two)).toBe('blastn -query x.fa -subject x_2.fa -logfile=X_1.FA -outfmt 0');
  });

  // REV-NCBICMD2 N1: file systems that ignore case fold it as Unicode does (U+017F ſ is s, final ς is σ), after NFC.
  it('compares names as Unicode folds case, after NFC', () => {
    expect(ncbi(['blastn', '-query', 'ſ.fa.gz', '-subject', 's.fa'], 0, undefined, { query: { plainName: 'ſ.fa' } })).toBe("blastn -query 'ſ_1.fa' -subject s.fa -outfmt 0");
    expect(ncbi(['blastn', '-query', 'ας.fa.gz', '-subject', 'ασ.fa'], 0, undefined, { query: { plainName: 'ας.fa' } })).toBe("blastn -query 'ας_1.fa' -subject 'ασ.fa' -outfmt 0");
    expect(ncbi(['blastn', '-query', 'cafe\u0301.fa.gz', '-subject', 'caf\u00e9.fa'], 0, undefined, { query: { plainName: 'cafe\u0301.fa' } })).toBe(
      "blastn -query 'cafe\u0301_1.fa' -subject 'caf\u00e9.fa' -outfmt 0",
    );
  });
});

// REV-NCBICMD2 O1 and O2: LOSAT's own commands read the inputs under the same rule as BLAST+'s (`renamedInputs`), but a
// compressed file as it is, which LOSAT reads.
describe("LOSAT's commands: the names of the inputs", () => {
  const two = { query: { sha256: 'a1' }, subject: { sha256: 'b2' } };
  const losat = (argv: readonly string[], output: 0 | 6 | typeof CUSTOM_OUTPUT, inputs: CommandInputs) => shellWords(commandWords(argv, output, undefined, inputs));

  // O1: `losat blastn -query x.fa -subject x.fa` searched the query against itself on ws (3 lines in place of 5).
  it('reads the second of two files of one name under a name of its own, as BLAST+ does', () => {
    expect(losat(['blastn', '-query', 'x.fa', '-subject', 'x.fa'], 0, two)).toBe('losat blastn -query x.fa -subject x_1.fa -outfmt 0');
    expect(losat(['blastn', '-query', 'x.fa', '-subject', 'x.fa'], 0, { query: { sha256: 'a1' }, subject: { sha256: 'a1' } })).toBe('losat blastn -query x.fa -subject x.fa -outfmt 0');
    // Compressed: LOSAT reads them as they are, so only the second file is copied, compressed.
    const compressed = { query: { plainName: 'x.fa', sha256: 'a1' }, subject: { plainName: 'x.fa', sha256: 'b2' } };
    expect(losat(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa.gz'], 0, compressed)).toBe('losat blastn -query x.fa.gz -subject x.fa_1.gz -outfmt 0');
    expect(losat(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa'], 0, { query: { plainName: 'x.fa' } })).toBe('losat blastn -query x.fa.gz -subject x.fa -outfmt 0');
  });

  // O2: `losat blastn -query results … -outfmt 13 -out results` emptied the query on ws ("Query is Empty!", exit 0).
  it('reads an input that has the name of a file that the command writes under a name of its own', () => {
    const argv = ['blastn', '-query', 'results', '-subject', 's.fa', '-outfmt', '13'];
    expect(losat(argv, CUSTOM_OUTPUT, {})).toBe('losat blastn -query results_1 -subject s.fa -outfmt 13 -out results');
    expect(shellWords(ncbiCommandWords(argv, CUSTOM_OUTPUT, undefined, {}))).toBe('blastn -query results_1 -subject s.fa -outfmt 13 -out results');
    expect(losat(['blastn', '-query', 'q.fa', '-subject', 'RESULTS', '-outfmt', '14'], CUSTOM_OUTPUT, {})).toBe('losat blastn -query q.fa -subject RESULTS_1 -outfmt 14 -out results');
    // One file given twice keeps one name.
    expect(losat(['blastn', '-query', 'results', '-subject', 'results', '-outfmt', '13'], CUSTOM_OUTPUT, {})).toBe(
      'losat blastn -query results_1 -subject results_1 -outfmt 13 -out results',
    );
    expect(losat(['blastn', '-query', 'results', '-subject', 's.fa', '-outfmt', '13'], 6, {})).toBe('losat blastn -query results -subject s.fa -outfmt 6');
    // A file that blast_formatter writes after the search, in the same folder.
    const archive = 'losat-run2-blastn-20251104T111640Z.outfmt11.asn';
    const steps = madeCommandWords(['blastn', '-query', 'results', '-subject', 's.fa'], archive, ['blast_formatter', '-archive', archive, '-outfmt', '13', '-out', 'results'], undefined, {});
    expect(shellWords(steps[0]!)).toBe(`losat blastn -query results_1 -subject s.fa -outfmt 11 -out ${archive}`);
    const two5 = madeCommandWords(['blastn', '-query', 'x.fa', '-subject', 'x.fa'], archive, ['blast_formatter', '-archive', archive, '-outfmt', '5'], undefined, two);
    expect(shellWords(two5[0]!)).toBe(`losat blastn -query x.fa -subject x_1.fa -outfmt 11 -out ${archive}`);
  });

  // REV-NCBICMD3 N1: BLAST+ 2.17.0 writes `results` and then results_1.json, results_2.json, … (one for each query) with
  // -outfmt 13 -out results, and results_1.xml, … with 14. A query results_1.json was the first report's file.
  it('reads an input that has the name of a report of -outfmt 13 or 14 under a name of its own', () => {
    const files = (query: string, outfmt: string) => ['blastn', '-query', query, '-subject', 's.fa', '-outfmt', outfmt];
    expect(losat(files('results_1.json', '13'), CUSTOM_OUTPUT, {})).toBe('losat blastn -query results_1_1.json -subject s.fa -outfmt 13 -out results');
    expect(shellWords(ncbiCommandWords(files('Results_12.XML', '14'), CUSTOM_OUTPUT, undefined, {}))).toBe(
      'blastn -query Results_12_1.XML -subject s.fa -outfmt 14 -out results',
    );
    // A compressed one, once decompressed: the free name is no report either.
    expect(shellWords(ncbiCommandWords(files('results_1.json.gz', '13'), CUSTOM_OUTPUT, undefined, { query: { plainName: 'results_1.json' } }))).toBe(
      'blastn -query results_1_1.json -subject s.fa -outfmt 13 -out results',
    );
    // Not a report of the command: -outfmt 13 writes no .xml, -outfmt 6 no file, and results_x.json is no report.
    expect(losat(files('results_1.xml', '13'), CUSTOM_OUTPUT, {})).toBe('losat blastn -query results_1.xml -subject s.fa -outfmt 13 -out results');
    expect(losat(files('results_1.json', '13'), 6, {})).toBe('losat blastn -query results_1.json -subject s.fa -outfmt 6');
    expect(losat(files('results_x.json', '13'), CUSTOM_OUTPUT, {})).toBe('losat blastn -query results_x.json -subject s.fa -outfmt 13 -out results');
    // A report that blast_formatter writes after the search, in the same folder.
    const archive = 'losat-run2-blastn-20251104T111640Z.outfmt11.asn';
    const steps = madeCommandWords(files('results_2.json', '0'), archive, ['blast_formatter', '-archive', archive, '-outfmt', '13', '-out', 'results'], undefined, {});
    expect(shellWords(steps[0]!)).toBe(`losat blastn -query results_2_1.json -subject s.fa -outfmt 11 -out ${archive}`);
  });

  // REV-NCBICMD4 R2: BLAST+ 2.17.0 and losat read `-outfmt 014` and `-outfmt=+014` as 14 and write results_1.xml, … there
  // too; the first replaced the query results_1.xml, as the page read the number as written and saw no reports.
  it('reads the number of -outfmt as the command does for the names of its reports', () => {
    for (const outfmt of [['-outfmt', '014'], ['-outfmt=+014'], ['-outfmt', ' 14\t']]) {
      const argv = ['blastn', '-query', 'results_1.xml', '-subject', 's.fa', ...outfmt];
      expect(losat(argv, CUSTOM_OUTPUT, {})).toBe(`losat blastn -query results_1_1.xml -subject s.fa ${shellWords(outfmt)} -out results`);
      expect(shellWords(ncbiCommandWords(argv, CUSTOM_OUTPUT, undefined, {}))).toBe(`blastn -query results_1_1.xml -subject s.fa ${shellWords(outfmt)} -out results`);
    }
    // blast_formatter's -outfmt 013 writes results_1.json, … after the search, in the same folder.
    const archive = 'losat-run2-blastn-20251104T111640Z.outfmt11.asn';
    const argv = ['blastn', '-query', 'results_1.json', '-subject', 's.fa', '-outfmt', '0'];
    const steps = madeCommandWords(argv, archive, ['blast_formatter', '-archive', archive, '-outfmt', '013', '-out', 'results'], undefined, {});
    expect(shellWords(steps[0]!)).toBe(`losat blastn -query results_1_1.json -subject s.fa -outfmt 11 -out ${archive}`);
  });
});

// REV-NCBICMD3 SF1: `-export_search_strategy ./x_1.fa` names x_1.fa, the decompressed query, which BLAST+ 2.17.0 emptied
// ("Query is Empty!", exit 0, 0 lines).
describe('the names of the inputs: another spelling of a name of the command', () => {
  const plainQuery = { query: { plainName: 'x.fa' } };
  const two = { query: { sha256: 'a1' }, subject: { sha256: 'b2' } };
  const takesAs = (spelling: string) => {
    for (const extra of [['-export_search_strategy', spelling], [`-export_search_strategy=${spelling}`]]) {
      const words = ['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa', ...extra];
      expect(shellWords(ncbiCommandWords(words, 0, undefined, plainQuery))).toBe(`blastn -query x_2.fa -subject x.fa ${shellWords(extra)} -outfmt 0`);
      const copied = ['blastn', '-query', 'x.fa', '-subject', 'x.fa', ...extra];
      expect(shellWords(commandWords(copied, 0, undefined, two))).toBe(`losat blastn -query x.fa -subject x_2.fa ${shellWords(extra)} -outfmt 0`);
    }
  };
  it.each([['./x_1.fa'], ['sub/../x_1.fa'], ['.//x_1.fa'], ['./sub/./../X_1.FA']])('takes %s as x_1.fa', takesAs);
  // REV-NCBICMD4 R1: `-export_search_strategy /proc/self/cwd/x_1.fa` named x_1.fa of the command's folder, the decompressed
  // query, which BLAST+ 2.17.0 emptied ("Query is Empty!", 0 lines). The page cannot know the user's folder (a path from /,
  // a symbolic link, Windows' C:\), so the last part of each word's path is a name of the command.
  it.each([['/proc/self/cwd/x_1.fa'], ['/home/me/work/X_1.fa'], ['../work/x_1.fa'], ['sub/x_1.fa'], ['C:\\work\\x_1.fa'], ['..\\work\\.\\x_1.fa']])(
    'takes the path %s as x_1.fa',
    takesAs,
  );
  // REV-NCBICMD5 N1: on Windows, `x_1.fa.`, `x_1.fa ` and `C:x_1.fa` (drive C's current folder) name x_1.fa of the command's
  // folder too, and `x_1.fa::$DATA` its data: Windows drops the dots and spaces at a name's end and reads a drive before it.
  it.each([['x_1.fa.'], ['x_1.fa '], ['X_1.FA. .'], ['C:x_1.fa'], ['c:sub\\..\\x_1.fa'], ['C:\\work\\x_1.fa. '], ['x_1.fa::$DATA'], ['C:x_1.fa:s']])(
    "takes Windows' spelling %s as x_1.fa",
    takesAs,
  );
  it("gives a decompressed input no name that Windows reads as another word's", () => {
    // `x.fa..gz` decompressed is `x.fa.`, which is the subject x.fa on Windows.
    const words = ['blastn', '-query', 'x.fa..gz', '-subject', 'x.fa'];
    expect(shellWords(ncbiCommandWords(words, 0, undefined, { query: { plainName: 'x.fa.' } }))).toBe('blastn -query x.fa_1. -subject x.fa -outfmt 0');
    expect(shellWords(ncbiCommandWords(words, 0, undefined, { query: { plainName: 'x.fa ' } }))).toBe("blastn -query 'x_1.fa ' -subject x.fa -outfmt 0");
  });
  it('keeps a name that only looks like one of the command', () => {
    // x_1.fa.bak, sub/x_1.fa.bak and x_1.fa/.. (the folder that holds x_1.fa) are no file x_1.fa in any folder.
    for (const other of ['x_1.fa.bak', 'sub/x_1.fa.bak', 'x_1.fa/..']) {
      expect(shellWords(ncbiCommandWords(['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa', '-logfile', other], 0, undefined, plainQuery))).toBe(
        `blastn -query x_1.fa -subject x.fa -logfile ${other} -outfmt 0`,
      );
    }
    // Windows keeps the spaces at a name's start and drops no other letter: ` x_1.fa`, `.x_1.fa` and `x_1:fa` (x_1's data) are other files.
    for (const other of [' x_1.fa', '.x_1.fa', 'x_1:fa', 'C:x_1.fa.bak']) {
      const words = ['blastn', '-query', 'x.fa.gz', '-subject', 'x.fa', '-logfile', other];
      expect(shellWords(ncbiCommandWords(words, 0, undefined, plainQuery))).toBe(shellWords(['blastn', '-query', 'x_1.fa', ...words.slice(3), '-outfmt', '0']));
    }
  });
});

// REV-NCBICMD3 SF2: one line says to make the files of both commands, in one folder. With names chosen for each command,
// `results_1` was the decompressed query for BLAST+ and the copied subject for LOSAT, and BLAST+ searched the subject as the query.
describe('the names of the inputs: one choice for both commands', () => {
  const files = (query: string, subject: string) => ['blastn', '-query', query, '-subject', subject, '-outfmt', '13'];
  it('gives each file that the line makes one name, the same in both commands', () => {
    const argv = files('results.gz', 'results');
    const inputs = { query: { plainName: 'results' } };
    expect(shellWords(commandWords(argv, CUSTOM_OUTPUT, undefined, inputs))).toBe('losat blastn -query results.gz -subject results_2 -outfmt 13 -out results');
    expect(shellWords(ncbiCommandWords(argv, CUSTOM_OUTPUT, undefined, inputs))).toBe('blastn -query results_1 -subject results_2 -outfmt 13 -out results');
  });
  it.each<[string, readonly string[], CommandInputs]>([
    ['a decompressed query and a copied subject', files('results.gz', 'results'), { query: { plainName: 'results' } }],
    ['a decompressed query of the copied name', files('results_1.gz', 'results'), { query: { plainName: 'results_1' } }],
    ['two compressed files of one name', files('x.fa.gz', 'x.fa.gz'), { query: { plainName: 'x.fa', sha256: 'a1' }, subject: { plainName: 'x.fa', sha256: 'b2' } }],
    ['two files of one name, one written', files('results', 'results'), { query: { sha256: 'a1' }, subject: { sha256: 'b2' } }],
    ['a compressed subject of the query name', files('results', 'results.gz'), { subject: { plainName: 'results' } }],
  ])('names no two files alike: %s', (_, argv, inputs) => {
    const made = new Map<string, string>();
    for (const reader of ['losat', 'ncbi'] as const) {
      for (const { role, name, to, decompress } of renamedInputs(argv, CUSTOM_OUTPUT, inputs, reader)) {
        const file = `${decompress ? 'decompressed' : 'copied'} ${role} ${name}`;
        expect(made.get(to.toLowerCase()) ?? file).toBe(file);
        made.set(to.toLowerCase(), file);
        // No name that the line makes is a word of either command.
        expect(argv.map((word) => word.toLowerCase())).not.toContain(to.toLowerCase());
      }
    }
  });
});

// WUX-3 design §5.4: the command of the run's archive (stream 13) is the run's with -outfmt 11, and a format made from it
// is that command writing the archive under its name, then blast_formatter's.
describe('madeCommandWords', () => {
  const archive = 'losat-run2-blastp-20251104T111640Z.outfmt11.asn';
  const formatter = ['blast_formatter', '-archive', archive, '-outfmt', '5'];

  it("writes the archive with the run's argv and -outfmt 11 in place of its own, then runs blast_formatter on it", () => {
    expect(commandWords(['blastp', '-query', 'q.faa', '-outfmt', '6 qseqid', '-subject', 's.faa'], ARCHIVE_STREAM)).toEqual([
      'losat', 'blastp', '-query', 'q.faa', '-subject', 's.faa', '-outfmt', '11',
    ]);
    const steps = madeCommandWords(['blastp', '-query', 'q.faa', '-subject', 's.faa', '-outfmt=7'], archive, formatter);
    expect(steps.map((step) => shellWords(step))).toEqual([
      `losat blastp -query q.faa -subject s.faa -outfmt 11 -out ${archive}`,
      `losat blast_formatter -archive ${archive} -outfmt 5`,
    ]);
    // An own -outfmt 11 is the archive's own command.
    expect(madeCommandWords(['blastp', '-query', 'q.faa', '-subject', 's.faa', '-outfmt=11'], archive, formatter)[0]).toEqual([
      'losat', 'blastp', '-query', 'q.faa', '-subject', 's.faa', '-outfmt', '11', '-out', archive,
    ]);
  });

  it("puts the run's BLASTDB= before both steps", () => {
    const steps = madeCommandWords(['blastp', '-query', 'q.faa', '-db', 'protdb/tfp'], archive, formatter, { blastdb: 'my db' });
    expect(steps.map((step) => shellWords(step))).toEqual([
      `BLASTDB='my db' losat blastp -query q.faa -db protdb/tfp -outfmt 11 -out ${archive}`,
      `BLASTDB='my db' losat blast_formatter -archive ${archive} -outfmt 5`,
    ]);
    expect(madeCommandWords(['blastp', '-query', 'q.faa', '-db', 'd'], archive, formatter, { blastdb: '' })[1]![0]).toBe('losat');
  });
});

describe('optionValue', () => {
  it("reads the word after an option's last occurrence, and nothing where it is not given", () => {
    const argv = ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-task', 'blastn', '-evalue', '1e-5', '-task', 'dc-megablast'];
    expect(optionValue(argv, '-task')).toBe('dc-megablast');
    expect(optionValue(argv, '-evalue')).toBe('1e-5');
    expect(optionValue(argv, '-word_size')).toBeUndefined();
    expect(optionValue(['blastn', '-task'], '-task')).toBeUndefined();
  });

  it('reads -flag=value as the engine does', () => {
    expect(optionValue(['blastp', '-task=blastp-short'], '-task')).toBe('blastp-short');
    expect(optionValue(['blastp', '-task', 'blastp', '-task=blastp-short'], '-task')).toBe('blastp-short');
    expect(optionValue(['blastp', '-task=blastp-short', '-task', 'blastp-fast'], '-task')).toBe('blastp-fast');
    expect(optionValue(['blastp', '-task_x=1'], '-task')).toBeUndefined();
  });
});

describe('runTask', () => {
  const options = [{ flag: '-task', defaultValue: 'blastp' }, { flag: '-evalue' }];

  it('is the task that the engine runs: the argv\'s -task in either form, else the default task', () => {
    expect(runTask(['blastp', '-task', 'blastp-short'], options)).toBe('blastp-short');
    // The engine reads -task=blastp-short as -task blastp-short (NCBI's reader).
    expect(runTask(['blastp', '-task=blastp-short'], options)).toBe('blastp-short');
    expect(runTask(['blastp', '-evalue', '1'], options)).toBe('blastp');
    // TBLASTX has no -task; without the engine's description only the argv's -task is known.
    expect(runTask(['tblastx'], [{ flag: '-evalue' }])).toBeUndefined();
    expect(runTask(['blastp', '-task=blastp-short'], [])).toBe('blastp-short');
  });
});

describe('refusedFields', () => {
  const fields = (message: string, extra = '') => {
    const { extra: inExtra, flags } = refusedFields(message, extra);
    return { extra: inExtra, flags: [...flags].sort() };
  };
  // The engine's argument error: a usage that lists every option of the program, a line of 72 "=",
  // an empty line, and two posts (the second with two spaces after "Error:").
  const USAGE = [
    'USAGE',
    '  blastn [-h] [-help] [-query input_file] [-subject subject_input_file]',
    '    [-evalue evalue] [-word_size int_value] [-culling_limit int_value]',
    '    [-best_hit_overhang float_value] [-ungapped] [-num_threads int_value]',
    '',
    'DESCRIPTION',
    '   Nucleotide-Nucleotide BLAST (LOSAT)',
    '',
    "Use '-help' to print detailed descriptions of command line arguments",
    '='.repeat(72),
    '',
  ];
  const ncbi = (post: string) => [...USAGE, `Error: ${post}`, `Error:  ${post}`, ''].join('\n');
  it("names the form's fields of the options that a message names, and no words of its sentences", () => {
    expect(fields('LOSAT query/options error: Invalid discontiguous template parameters: word size must be either 11 or 12')).toEqual({
      extra: false,
      flags: [],
    });
    expect(fields('the e-value of -penalty -3 and -2')).toEqual({ extra: false, flags: ['-penalty'] });
  });
  it("names the options of NCBI's argument error posts, and not those of its usage", () => {
    // Both options of "Incompatible with" (the first by its name, the second in backquotes).
    expect(fields(ncbi('Argument "culling_limit". Incompatible with argument:  `best_hit_overhang\''))).toEqual({
      extra: false,
      flags: ['-best_hit_overhang', '-culling_limit'],
    });
    expect(fields(ncbi('Argument "mask_data". Must be specified, as it is required by argument:  `mask_id\''))).toEqual({
      extra: false,
      flags: ['-mask_data', '-mask_id'],
    });
    // The value in backquotes is not an option.
    expect(fields(ncbi('Argument "word_size". Illegal value, expected >=4:  `3\''))).toEqual({ extra: false, flags: ['-word_size'] });
    expect(fields(ncbi('Argument "evalue". Argument cannot be converted:  `abc\''))).toEqual({ extra: false, flags: ['-evalue'] });
    // Only "Value is missing" writes the dash.
    expect(fields(ncbi('Argument "-evalue". Value is missing'))).toEqual({ extra: false, flags: ['-evalue'] });
    expect(fields(ncbi('Argument "dbtype". Mandatory value is missing:  `String, `nucl\', `prot\''))).toEqual({ extra: false, flags: ['-dbtype'] });
    expect(fields(ncbi('Argument with this name is defined already: evalue'))).toEqual({ extra: false, flags: ['-evalue'] });
  });
  it("names \"Additional options\" for the words that NCBI's posts name there, also those of the form", () => {
    expect(fields(ncbi('Argument "culling_limit". Incompatible with argument:  `best_hit_overhang\''), '-culling_limit 1 -best_hit_overhang 0.1')).toEqual({
      extra: true,
      flags: [],
    });
    // Only one of the two typed there: the other is the form's field.
    expect(fields(ncbi('Argument "culling_limit". Incompatible with argument:  `best_hit_overhang\''), '-best_hit_overhang 0.1')).toEqual({
      extra: true,
      flags: ['-culling_limit'],
    });
    expect(fields(ncbi('Argument "-evalue". Value is missing'), '-evalue')).toEqual({ extra: true, flags: [] });
    expect(fields(ncbi('Argument with this name is defined already: evalue'), '-evalue 1 -evalue 2')).toEqual({ extra: true, flags: [] });
    // The usage lists -word_size and -ungapped, which the extra box types: not named.
    expect(fields(ncbi('Argument "evalue". Argument cannot be converted:  `abc\''), '-word_size 11 -ungapped')).toEqual({
      extra: false,
      flags: ['-evalue'],
    });
  });
  it('reads the typed word that Unknown argument, Invalid argument and the offending value name', () => {
    // `-foo` is "foo": the word without its first dash; `--foo` is "-foo".
    expect(fields(ncbi('Unknown argument: "foo"'), '-qcov_hsp_perc 50 -foo')).toEqual({ extra: true, flags: [] });
    expect(fields(ncbi('Unknown argument: "foo"'), '-foo=3')).toEqual({ extra: true, flags: [] });
    expect(fields(ncbi('Unknown argument: "-foo"'), '--foo')).toEqual({ extra: true, flags: [] });
    expect(fields(ncbi('Unknown argument: "foo"'), '-strand plus')).toEqual({ extra: false, flags: [] });
    // The whole typed word.
    expect(fields(ncbi('Invalid argument: -ungapped=1'), '-ungapped=1')).toEqual({ extra: true, flags: [] });
    expect(fields(ncbi('Invalid argument: -ungapped=1'), '-strand plus')).toEqual({ extra: false, flags: [] });
    expect(fields(ncbi('Too many positional arguments (1), the offending value: evalue'), 'evalue 1e-5')).toEqual({ extra: true, flags: [] });
    expect(fields(ncbi('Too many positional arguments (1), the offending value: evalue'), '-strand plus')).toEqual({ extra: false, flags: [] });
    // CRLF line ends are read alike.
    expect(fields(ncbi('Unknown argument: "foo"').replaceAll('\n', '\r\n'), '-foo')).toEqual({ extra: true, flags: [] });
  });
  it("reads LOSAT's one-line refusals whole, with the dash of their names", () => {
    expect(fields("the NCBI BLAST+ option -remote is not supported by LOSAT's BLASTN", '-remote')).toEqual({ extra: true, flags: [] });
    expect(fields("the NCBI BLAST+ option -remote is not supported by LOSAT's BLASTN", '-strand plus')).toEqual({
      extra: false,
      flags: ['-remote'],
    });
    expect(fields("the option -dryrun runs on the command line of LOSAT's BLASTN only: use it there")).toEqual({ extra: false, flags: ['-dryrun'] });
  });
  it('names "Additional options" for the options typed there, also those of the form', () => {
    expect(fields('-evalue is set in the form: Expect threshold', '-evalue abc')).toEqual({ extra: true, flags: [] });
    expect(fields('-num_threads is set in the form: Threads', '-num_threads=2')).toEqual({ extra: true, flags: [] });
  });
  it('names "Additional options" for a word typed there that is not an option name', () => {
    expect(fields('--help is not available in the browser', '--help')).toEqual({ extra: true, flags: [] });
    expect(fields('--help is not available in the browser', '-strand plus')).toEqual({ extra: false, flags: [] });
    // A word that a message quotes, with its =value.
    expect(fields("the word 'evalue' is not read", 'evalue 1e-5')).toEqual({ extra: true, flags: [] });
    expect(fields("the word 'evalue' is not read", '-strand plus')).toEqual({ extra: false, flags: [] });
    expect(fields("the word '--evalue=1e-5' is not read", '--evalue=1e-5')).toEqual({ extra: true, flags: [] });
  });
  it('names "Additional options" for the messages about its text', () => {
    expect(fields("Additional options: a quote (') is not closed", "-strand 'plus")).toEqual({ extra: true, flags: [] });
    expect(fields("Additional options: '' is not accepted", "''")).toEqual({ extra: true, flags: [] });
  });
});

// Line WQA's D20, 2026-11-23: a run that printed the command line's help or version is shown as the command the user typed.
describe('userArgv', () => {
  const argv = ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-version-full', '-num_threads', '2'];
  it('leaves out the placeholder inputs of a printed run, which read none', () => {
    expect(userArgv({ argv, prints: 'version' })).toEqual(['blastn', '-version-full', '-num_threads', '2']);
    expect(userArgv({ argv: ['blastp', '-query', 'q.fa', '-subject', 's.fa', '-h'], prints: 'help' })).toEqual(['blastp', '-h']);
  });
  it('keeps the options and the words of Additional options, such as -conffile and -outfmt', () => {
    expect(userArgv({ argv: ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-help', '-conffile', 's.ini', '-outfmt', '17'], prints: 'help' })).toEqual([
      'blastn',
      '-help',
      '-conffile',
      's.ini',
      '-outfmt',
      '17',
    ]);
  });
  it('is the argv itself for a search', () => {
    expect(userArgv({ argv })).toBe(argv);
  });
});

describe('the argv of a search whose inputs a search strategy file supplies', () => {
  const extra = ['-import_search_strategy', 's.asn'];
  const build = (supplied: readonly ('query' | 'subject')[]) => buildArgv({ program: 'blastn', queryName: 'x.fa', subjectName: 'x.fa', parameters: [], extra, supplied });

  it('names the inputs of the form alone, and is read back so', () => {
    expect(build(['query', 'subject'])).toEqual(['blastn', ...extra]);
    expect(build(['query'])).toEqual(['blastn', '-subject', 'x.fa', ...extra]);
    expect(build(['subject'])).toEqual(['blastn', '-query', 'x.fa', ...extra]);
    expect(argvParts(build(['query', 'subject']))).toEqual({ options: extra });
    expect(argvParts(build(['query']))).toEqual({ subject: ['-subject', 'x.fa'], options: extra });
    expect(argvParts(build(['subject']))).toEqual({ query: ['-query', 'x.fa'], options: extra });
    expect(argvParts(build([]))).toEqual({ query: ['-query', 'x.fa'], subject: ['-subject', 'x.fa'], options: extra });
    expect(argvParts(['blastn'])).toEqual({ options: [] });
  });

  it('takes no option for an input in its commands', () => {
    const inputs = { query: { sha256: 'a', plainName: 'q.fa' }, subject: { sha256: 'b', plainName: 'x' } };
    expect(twoFilesOfOneName(build(['query']), inputs)).toBe(false);
    expect(commandWords(build(['query', 'subject']), 6, undefined, inputs)).toEqual(['losat', 'blastn', ...extra, '-outfmt', '6']);
    expect(ncbiCommandWords(build(['query']), 6, undefined, inputs)).toEqual(['blastn', '-subject', 'x', ...extra, '-outfmt', '6']);
  });
});
