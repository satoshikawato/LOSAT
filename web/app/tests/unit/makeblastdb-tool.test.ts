// The makeblastdb tab (line WW, WW4b2): its options in NCBI's groups, the argv beside Run LOSAT, the run
// directory, the check, the hand-over of mask data, and the helpers of its results (names, the tar of all files).
import { describe, expect, it, vi } from 'vitest';
import { sha256Hex } from 'losat';
import { parseToolDescription } from 'losat/domain';
import type { ToolEngine } from 'losat/ports';
import { Coordinator, madeDatabaseFolder, type EnqueueAllResult, type ToolRequest } from '../../src/application/coordinator';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { assembleSearchDirectory, discoverBlastDatabases, primaryBlastDb } from '../../src/domain/blast-db';
import { listNameRefusal, seqdbNameList } from '../../src/domain/list-flags';
import { tarArchive } from '../../src/domain/tar';
import {
  buildMakeblastdbArgv,
  changedMakeblastdbOptionsCount,
  fileListNames,
  handedOverRunFiles,
  maskDataName,
  refusedToolFields,
  toolInputNames,
} from '../../src/domain/tool-argv';
import {
  makeblastdbOptionSections,
  toolLabel,
  toolOutputDownloadName,
  toolRunTitle,
  toolWritesDirectory,
} from '../../src/domain/tools';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine, toolPrintsKind } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import MAKEBLASTDB_XMLHELP_DOC from '../../src/infra/fake/makeblastdb-xmlhelp.json';
import { makeblastdbFormModel } from '../../src/ui/form-model';
import { NodeInflater } from './support/node-inflater';
import { shownField } from './support/ssr';
import { servedBlockDigests } from './support/hashing';

const MK_DESC = parseToolDescription(MAKEBLASTDB_XMLHELP_DOC.xml);

describe('makeblastdb domain helpers', () => {
  it('groups the options as -xmlhelp groups them, in the order of NCBI usage, without the Input and Output blocks', () => {
    const sections = makeblastdbOptionSections(MK_DESC).map((section) => [section.title, section.parameters.map((p) => p.flag)]);
    expect(sections).toEqual([
      ['Configuration options', ['-title', '-parse_seqids', '-hash_index']],
      ['Sequence masking options', ['-mask_data', '-mask_id', '-mask_desc', '-gi_mask', '-gi_mask_name']],
      ['Output options', ['-blastdb_version', '-max_file_sz', '-metadata_output_prefix', '-logfile']],
      ['Taxonomy options', ['-taxid', '-taxid_map', '-oid_masks']],
    ]);
  });

  it('writes -in as the command line takes a list (spaces separate, quotes keep a name with spaces)', () => {
    expect(
      buildMakeblastdbArgv({
        input: seqdbNameList('-in', ['input.fa', 'my genome.fa.gz'], 'file'),
        values: { '-dbtype': 'nucl', '-parse_seqids': true, '-out': 'db', '-mask_data': 'a.asnb, b.asnb' },
        description: MK_DESC,
        extra: ['-logfile', 'run.log'],
      }),
    ).toEqual([
      'makeblastdb',
      '-in',
      'input.fa "my genome.fa.gz"',
      '-dbtype',
      'nucl',
      '-parse_seqids',
      '-mask_data',
      'a.asnb, b.asnb',
      '-out',
      'db',
      '-logfile',
      'run.log',
    ]);
    expect(buildMakeblastdbArgv({ input: '', values: { '-dbtype': 'prot' }, description: MK_DESC })).toEqual([
      'makeblastdb',
      '-dbtype',
      'prot',
    ]);
    expect(fileListNames(' a.asnb, ,b.asnb ')).toEqual(['a.asnb', 'b.asnb']);
    expect(fileListNames(undefined)).toEqual([]);
  });

  it('counts the options changed in "makeblastdb options" only', () => {
    expect(changedMakeblastdbOptionsCount({ '-dbtype': 'nucl', '-out': 'db', '-input_type': 'fasta' }, '', MK_DESC)).toBe(0);
    expect(changedMakeblastdbOptionsCount({ '-parse_seqids': true, '-title': 'x' }, '-logfile a.log', MK_DESC)).toBe(3);
  });

  it('names its runs and their files, and prints help for -help-full as makeblastdb does', () => {
    expect(toolLabel('makeblastdb')).toBe('makeblastdb');
    expect(toolRunTitle('makeblastdb', 'build')).toBe('makeblastdb');
    expect(toolRunTitle('blast_formatter', 'format')).toBe('Format Archive (blast_formatter)');
    expect(toolRunTitle('windowmasker', 'mask')).toMatch(/^WindowMasker · /);
    expect(toolWritesDirectory('makeblastdb')).toBe(true);
    expect(toolWritesDirectory('windowmasker')).toBe(false);
    const run = { number: 3, tool: 'makeblastdb', stage: 'build', queuedAt: Date.UTC(2026, 10, 27, 12) } as const;
    expect(toolOutputDownloadName(run, { key: 'f1', name: 'db/mydb.nin' })).toBe('mydb.nin');
    expect(toolOutputDownloadName(run, { key: 'stdout', name: 'stdout' })).toMatch(/run.*3.*stdout\.txt$/);
    expect(toolPrintsKind(['makeblastdb', '-help-full'])).toBe('help');
    // Every tool's reader takes -help-full (review of WW4c, F4: NCBI BLAST+ 2.17.0 and LOSAT print the help, exit 0).
    expect(toolPrintsKind(['windowmasker', '-help-full'])).toBe('help');
  });

  it('prints what the command line prints: a version flag anywhere wins, else the first help flag, in FakeEngine too (line WW, WW4b2 R3 F8)', async () => {
    // NCBI BLAST+ 2.17.0 and native LOSAT print the version for `-help -version` and `-xmlhelp -version`, the usage for
    // `-help -xmlhelp` and the XML for `-xmlhelp -help` (probe 2026-11-28, DONE_ww4b2_R3.md).
    expect(toolPrintsKind(['makeblastdb', '-help', '-version'])).toBe('version');
    expect(toolPrintsKind(['windowmasker', '-xmlhelp', '-version-full'])).toBe('version');
    expect(toolPrintsKind(['makeblastdb', '-dbtype', 'nucl', '-help'])).toBe('help');
    const engine = new FakeEngine();
    const printed = async (argv: readonly string[]) => {
      const result = await engine.runTool(argv);
      return { status: result.status, text: await result.stdout.text() };
    };
    expect(await printed(['makeblastdb', '-help', '-version'])).toEqual({ status: 0, text: expect.stringMatching(/^makeblastdb: 0\.2\.0 /) });
    expect(await printed(['makeblastdb', '-help-full'])).toEqual({ status: 0, text: expect.stringMatching(/^USAGE\n/) });
    expect(await printed(['makeblastdb', '-help', '-xmlhelp'])).toEqual({ status: 0, text: expect.stringMatching(/^USAGE\n/) });
    expect(await printed(['makeblastdb', '-xmlhelp', '-help'])).toEqual({ status: 0, text: expect.stringMatching(/^<\?xml/) });
    expect((await engine.validateTool(['makeblastdb', '-help-full', '-no_such_option'])).ok).toBe(true);
    expect((await engine.validateTool(['windowmasker', '-help-full'])).ok).toBe(true);
  });

  it("names FakeEngine's database without -out after the first name of -in's list as the command line reads it (line WW, WW4d)", async () => {
    const engine = new FakeEngine();
    const made = async (input: string) => (await engine.runTool(['makeblastdb', '-in', input, '-dbtype', 'nucl'])).files.map((file) => file.name).sort();
    expect(await made('"my seqs.fa" b.fa')).toEqual(['my seqs.fa.nhr', 'my seqs.fa.nin', 'my seqs.fa.nsq']);
    expect(await made('a.fa "my seqs.fa"')).toEqual(['a.fa.nhr', 'a.fa.nin', 'a.fa.nsq']);
  });

  it("offers a masking run's maskinfo output as -mask_data: the -out file, or the standard output under a name", () => {
    const mask = (argv: readonly string[]) => ({ tool: 'windowmasker', stage: 'mask', argv, number: 7 }) as const;
    const withOut = mask(['windowmasker', '-ustat', 'c.obinary', '-in', 'a.fa', '-outfmt', 'maskinfo_asn1_bin', '-out', 'wm.asnb']);
    expect(maskDataName(withOut, { key: 'f0', name: 'wm.asnb' })).toBe('wm.asnb');
    expect(maskDataName(withOut, { key: 'stdout', name: 'stdout' })).toBeUndefined();
    const toStdout = mask(['windowmasker', '-ustat', 'c.obinary', '-in', 'a.fa', '-outfmt', 'maskinfo_asn1_text']);
    expect(maskDataName(toStdout, { key: 'stdout', name: 'stdout' })).toBe('windowmasker-run7.asnt');
    // makeblastdb reads ASN.1 mask data only: maskinfo_xml is not offered.
    const xml = mask(['windowmasker', '-ustat', 'c.obinary', '-in', 'a.fa', '-outfmt', 'maskinfo_xml']);
    expect(maskDataName(xml, { key: 'stdout', name: 'stdout' })).toBeUndefined();
    expect(maskDataName(mask(['windowmasker', '-ustat', 'c', '-in', 'a.fa', '-outfmt', 'fasta']), { key: 'stdout', name: 'stdout' })).toBeUndefined();
    expect(
      maskDataName({ tool: 'windowmasker', stage: 'mk_counts', argv: ['windowmasker', '-mk_counts', '-in', 'a.fa'], number: 1 }, { key: 'stdout', name: 'x' }),
    ).toBeUndefined();
  });

  it('gives the files of -in whose bytes read are the share of a run, and none where that share would not be true', () => {
    const files = new Set(['a.fa', 'my genome.fna.gz', 'counts']);
    const names = (command: string) => toolInputNames(command.split('|'), files);
    expect(names('makeblastdb|-in|a.fa|-dbtype|nucl')).toEqual(['a.fa']);
    expect(names('makeblastdb|-dbtype|nucl|-in=a.fa "my genome.fna.gz"')).toEqual(['a.fa', 'my genome.fna.gz']);
    expect(names('makeblastdb|-in|a.fa|-input_type|asn1_bin|-dbtype|nucl')).toEqual(['a.fa']);
    expect(names('windowmasker|-ustat|counts|-in|my genome.fna.gz')).toEqual(['my genome.fna.gz']);
    expect(names('windowmasker|-convert|-in|counts')).toEqual(['counts']);
    expect(names('dustmasker|-in|a.fa|-infmt|fasta')).toEqual(['a.fa']);
    expect(names('segmasker|-in|a.fa')).toEqual(['a.fa']);
    expect(names('convert2blastmask|-in|a.fa')).toEqual(['a.fa']);
    // Read several times, in parts or twice, not a file of the run, or no input.
    expect(names('windowmasker|-mk_counts|-in|a.fa')).toEqual([]);
    expect(names('makeblastdb|-in|a.fa|-input_type|blastdb')).toEqual([]);
    expect(names('dustmasker|-in|a.fa|-infmt|blastdb')).toEqual([]);
    expect(names('makeblastdb|-in|a.fa a.fa|-dbtype|nucl')).toEqual([]);
    expect(names('makeblastdb|-in|a.fa b.fa|-dbtype|nucl')).toEqual([]);
    expect(names('dustmasker|-in|-')).toEqual([]);
    expect(names('makeblastdb|-version')).toEqual([]);
  });

  it('names the field of a missing -dbtype', () => {
    const fields = refusedToolFields('Command line argument error: Argument "dbtype". Mandatory value is missing:  `String, `nucl\', `prot\'', '');
    expect([...fields.flags]).toEqual(['-dbtype']);
  });

  it('finds a database by the relative names of a run\'s files', async () => {
    const files = ['nin', 'nhr', 'nsq'].map((ext) => new File(['x'], `mydb.${ext}`));
    const found = await discoverBlastDatabases(files, files.map((file) => `db/${file.name}`));
    expect(found.databases.map((db) => [db.name, db.kind])).toEqual([['db/mydb', 'nucleotide']]);
    expect(primaryBlastDb(['db/mydb.pin', 'db/mydb.phr', 'db/mydb.psq'])).toMatchObject({ name: 'db/mydb', kind: 'protein' });
    expect(primaryBlastDb(['report.txt'])).toBeUndefined();
  });
});

describe('tarArchive', () => {
  const read = async (blob: Blob) => new Uint8Array(await blob.arrayBuffer());
  const text = (bytes: Uint8Array, from: number, length: number) => new TextDecoder().decode(bytes.subarray(from, from + length)).replace(/\0+$/, '');

  it('writes ustar headers with their checksum, the files padded to 512 bytes, and two zero blocks', async () => {
    const bytes = await read(tarArchive([{ name: 'db.nin', file: new Blob(['abc']) }], 1_700_000_000_000));
    expect(bytes.length).toBe(512 + 512 + 1024);
    expect(text(bytes, 0, 100)).toBe('db.nin');
    expect(text(bytes, 100, 7)).toBe('0000644');
    expect(text(bytes, 124, 11)).toBe('00000000003');
    expect(text(bytes, 136, 11)).toBe((1_700_000_000).toString(8).padStart(11, '0'));
    expect(text(bytes, 257, 6)).toBe('ustar');
    expect(String.fromCharCode(bytes[156]!)).toBe('0');
    const header = bytes.slice(0, 512);
    header.fill(0x20, 148, 156);
    const sum = header.reduce((total, byte) => total + byte, 0);
    expect(text(bytes, 148, 6)).toBe(sum.toString(8).padStart(6, '0'));
    expect(text(bytes, 512, 3)).toBe('abc');
    expect(bytes.subarray(1024).every((byte) => byte === 0)).toBe(true);
  });

  it('splits a long path into prefix and name, and gives a pax header to a name that does not fit', async () => {
    const dir = 'd'.repeat(120);
    const split = await read(tarArchive([{ name: `${dir}/db.nin`, file: new Blob([]) }], 0));
    expect(text(split, 0, 100)).toBe('db.nin');
    expect(text(split, 345, 155)).toBe(dir);

    const long = `${'n'.repeat(130)}.nin`;
    const pax = await read(tarArchive([{ name: long, file: new Blob(['z']) }], 0));
    expect(String.fromCharCode(pax[156]!)).toBe('x');
    const record = text(pax, 512, 512).replace(/\0+$/, '');
    expect(record).toBe(`${record.length} path=${long}\n`);
    expect(String.fromCharCode(pax[1024 + 156]!)).toBe('0');
    expect(text(pax, 1536, 1)).toBe('z');
  });
});

describe('MakeblastdbDraft', () => {
  function setup() {
    const fake = new FakeEngine();
    const validateTool = vi.fn((...args: Parameters<ToolEngine['validateTool']>) => fake.validateTool(args[0]));
    const engine = { describeTool: (tool: string) => fake.describeTool(tool), validateTool, start: (argv: readonly string[]) => fake.start(argv) };
    const queued: ToolRequest[] = [];
    const enqueueToolAll = vi.fn(async (requests: readonly ToolRequest[]): Promise<EnqueueAllResult> => {
      queued.push(...requests);
      return { ok: true, runIds: requests.map((_, idx) => `run-${idx + 1}`) };
    });
    const draft = new MakeblastdbDraft({ engine, enqueueToolAll, isBusy: () => false, debounceMs: 0 });
    return { draft, queued, validateTool };
  }

  async function loaded(draft: MakeblastdbDraft): Promise<void> {
    draft.ensureLoaded();
    await vi.waitFor(() => expect(draft.state.get().description).toBeDefined(), { timeout: 10_000 });
  }

  it('runs pasted FASTA and opened files as one -in list, with the files of the run', async () => {
    const { draft, queued } = setup();
    await loaded(draft);
    expect(draft.holdsInputs()).toBe(false);
    draft.setFastaPaste('>s1\nACGT\n');
    draft.addInputFiles([new File(['>s2\nGGCC\n'], 'b.fna.gz')]);
    draft.setField('-dbtype', 'nucl');
    draft.setField('-out', 'db/mydb');
    draft.setField('-parse_seqids', true);
    draft.addRunFiles([new File(['1\t9606\n'], 'taxmap.txt')]);
    draft.setField('-taxid_map', 'taxmap.txt');
    expect(draft.holdsInputs()).toBe(true);
    expect(draft.previewCommandWords()).toEqual([
      'losat',
      'makeblastdb',
      '-in',
      'input.fa b.fna.gz',
      '-dbtype',
      'nucl',
      '-parse_seqids',
      '-out',
      'db/mydb',
      '-taxid_map',
      'taxmap.txt',
    ]);
    const res = await draft.submit();
    expect(res.ok).toBe(true);
    expect(queued[0]).toMatchObject({ tool: 'makeblastdb', stage: 'build' });
    expect(queued[0]!.directory.map((entry) => [entry.name, entry.origin?.kind])).toEqual([
      ['input.fa', 'pasted'],
      ['b.fna.gz', 'picked'],
      ['taxmap.txt', 'picked'],
    ]);
    expect(await queued[0]!.directory[0]!.file.text()).toBe('>s1\nACGT\n');
  });

  it.each<[string, boolean, (draft: MakeblastdbDraft) => void]>([
    ['an option typed as its default', false, (draft) => draft.setField('-blastdb_version', '5')],
    ['an option', true, (draft) => draft.setField('-dbtype', 'nucl')],
    ['a flag', true, (draft) => draft.setField('-parse_seqids', true)],
    ['Additional options', true, (draft) => draft.setExtra('-taxid 9606')],
    ['the name of -in', true, (draft) => draft.setDbIn('nt')],
    ['the name of -in, taken back', false, (draft) => (draft.setDbIn('nt'), draft.setDbIn(''))],
  ])('holds options that a reload would clear after a change of %s: %s', async (_name, holds, change) => {
    const { draft } = setup();
    await loaded(draft);
    expect(draft.holdsOptions()).toBe(false);
    change(draft);
    expect(draft.holdsOptions()).toBe(holds);
    expect(draft.holdsInputs()).toBe(false);
  });

  it('keeps an option box that the user empties empty, the default as its placeholder, until a value is typed (B-1)', async () => {
    const { draft } = setup();
    await loaded(draft);
    const shown = () => shownField(makeblastdbFormModel(draft, draft.state.get()), '-max_file_sz', 'mk-param-max_file_sz');
    expect(await shown()).toEqual({ value: '3GB', placeholder: '3GB', changed: false });
    // Emptied, the box stays empty (it showed 3GB again, and typing 1GB gave 3GB1GB), and the argv keeps the default.
    draft.setField('-max_file_sz', '');
    expect(await shown()).toEqual({ value: '', placeholder: '3GB', changed: false });
    expect(draft.previewArgv()).not.toContain('-max_file_sz');
    draft.setField('-max_file_sz', '1GB');
    expect(await shown()).toEqual({ value: '1GB', placeholder: '3GB', changed: true });
    expect(draft.previewArgv().join(' ')).toContain('-max_file_sz 1GB');
    // Restore default options shows the default again.
    draft.resetOptions();
    expect(await shown()).toEqual({ value: '3GB', placeholder: '3GB', changed: false });
  });

  it('says what is missing before a run', async () => {
    const { draft } = setup();
    await loaded(draft);
    draft.setField('-dbtype', 'prot');
    const none = await draft.submit();
    expect(none.ok).toBe(false);
    expect(!none.ok && none.message).toBe('Enter sequences or open FASTA files.');
  });

  it('keeps the name of the pasted FASTA by one rule in both orders, said in the Input block (line WW, WW4b2 R3 F4)', async () => {
    const taken = 'A file named "input.fa" is open, the name of the pasted FASTA in the run directory: remove the file or clear the pasted text.';
    for (const order of ['paste first', 'open first'] as const) {
      const { draft } = setup();
      await loaded(draft);
      draft.setField('-dbtype', 'prot');
      if (order === 'paste first') draft.setFastaPaste('>p\nMKV\n');
      draft.addInputFiles([new File(['>q\nMKV\n'], 'input.fa')]);
      if (order === 'open first') draft.setFastaPaste('>p\nMKV\n');
      expect(draft.inputProblem(), order).toBe(taken);
      await vi.waitFor(() => expect(draft.state.get().validation).toEqual({ state: 'invalid', message: taken }));
      const refused = await draft.submit();
      expect(refused, order).toEqual({ ok: false, message: taken });
      // The input type that reads no paste (ASN.1) has no such clash; clearing the paste ends it.
      draft.setField('-input_type', 'asn1_txt');
      expect(draft.inputProblem(), order).toBeUndefined();
      draft.setField('-input_type', '');
      draft.setFastaPaste('');
      expect(draft.inputProblem(), order).toBeUndefined();
      expect(draft.previewArgv(), order).toEqual(['makeblastdb', '-in', 'input.fa', '-dbtype', 'prot']);
    }
  });

  it('refuses, at open, a name that the list of -in cannot carry: a file opened and a database found from the files (line WW, WW4b2 R3 F3)', async () => {
    const { draft } = setup();
    await loaded(draft);
    draft.setField('-dbtype', 'nucl');
    draft.addInputFiles([new File(['>s\nACGT\n'], 'my"seqs.fa'), new File(['>t\nACGT\n'], 'my seqs.fa')]);
    expect(draft.state.get().inputFiles.map((entry) => entry.name)).toEqual(['my seqs.fa']);
    expect(draft.inputProblem()).toBe('A file named "my"seqs.fa" cannot be in -in: a double quote there starts or ends a name.');
    expect(draft.previewArgv()).toEqual(['makeblastdb', '-in', '"my seqs.fa"', '-dbtype', 'nucl']);

    draft.setField('-input_type', 'blastdb');
    draft.addRunFiles(['nin', 'nhr', 'nsq'].map((ext) => new File(['x'], `old"db.${ext}`)));
    expect(draft.dbInName()).toBe('');
    expect(draft.databaseRefusal()).toBe('A database named "old"db" cannot be in -in: a double quote there starts or ends a name.');
    // The one rule for every list option: a comma in -mask_data's list.
    expect(listNameRefusal({ command: 'makeblastdb', flag: '-mask_data' }, 'a,b.asnb')).toBe('A file named "a,b.asnb" cannot be in -mask_data: a comma separates its files.');
    expect(listNameRefusal({ command: 'makeblastdb', flag: '-mask_data' }, 'a"b.asnb')).toBeUndefined();
    expect(listNameRefusal({ command: 'makeblastdb', flag: '-in' }, 'a,b.fa')).toBeUndefined();
    expect(listNameRefusal({ command: 'makeblastdb', flag: '-taxid_map' }, 'a,"b.txt')).toBeUndefined();
  });

  it('checks nothing before an input is given, then reports a missing -dbtype in its field', async () => {
    const { draft, validateTool } = setup();
    await loaded(draft);
    draft.setField('-title', 'x');
    await new Promise((resolve) => setTimeout(resolve, 10));
    expect(draft.state.get().validation.state).toBe('idle');
    expect(validateTool).not.toHaveBeenCalled();
    draft.setFastaPaste('>s\nACGT\n');
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('invalid'));
    const validation = draft.state.get().validation;
    expect(validation.state === 'invalid' && [...refusedToolFields(validation.message, '').flags]).toEqual(['-dbtype']);
    draft.setField('-dbtype', 'nucl');
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('ok'));
  });

  it('names a BLAST database of the files of the run as -in for -input_type blastdb, until the name is typed', async () => {
    const { draft, queued } = setup();
    await loaded(draft);
    draft.setField('-input_type', 'blastdb');
    draft.setField('-dbtype', 'nucl');
    const files = ['nin', 'nhr', 'nsq'].map((ext) => new File(['x'], `old.${ext}`));
    for (const file of files) Object.defineProperty(file, 'webkitRelativePath', { value: `in/${file.name}` });
    draft.addRunFiles(files);
    expect(draft.dbInName()).toBe('in/old');
    draft.setDbIn('in/other');
    draft.addRunFiles([new File(['x'], 'more.nal')]);
    expect(draft.dbInName()).toBe('in/other');
    draft.setDbIn('in/old');
    draft.setField('-out', 'new');
    const res = await draft.submit();
    expect(res.ok).toBe(true);
    expect(queued[0]!.argv).toEqual(['makeblastdb', '-in', 'in/old', '-input_type', 'blastdb', '-dbtype', 'nucl', '-out', 'new']);
  });

  it('writes -in of -input_type blastdb as typed (a list of databases), and a found name with a space quoted, in the field too (WW4b2 R1 finding 1)', async () => {
    const { draft, queued } = setup();
    await loaded(draft);
    draft.setField('-input_type', 'blastdb');
    draft.setField('-dbtype', 'nucl');
    draft.setField('-out', 'merged');
    const inOf = () => draft.previewCommandWords().slice(draft.previewCommandWords().indexOf('-in') + 1)[0];
    draft.setDbIn('db1 db2');
    expect(inOf()).toBe('db1 db2');
    draft.setDbIn('"my db" db2');
    expect(inOf()).toBe('"my db" db2');
    const res = await draft.submit();
    expect(res.ok).toBe(true);
    expect(queued[0]!.argv.slice(0, 3)).toEqual(['makeblastdb', '-in', '"my db" db2']);

    const found = setup().draft;
    await loaded(found);
    found.setField('-input_type', 'blastdb');
    found.addRunFiles(['nin', 'nhr', 'nsq'].map((ext) => new File(['x'], `my db.${ext}`)));
    expect(found.dbInName()).toBe('"my db"');
    expect(found.previewCommandWords().slice(1, 4)).toEqual(['makeblastdb', '-in', '"my db"']);
  });

  // Line WW, WW4d R1 (review finding 1): the refusal is worked out from the draft (the files of the run, -input_type, a
  // name typed), so it lasts as long as its cause, and a name found earlier does not run in its place.
  it('keeps refusing a found database named with a double quote while its files are in the run: the Input block, the check and Run LOSAT, and no name found earlier runs (line WW, WW4d R1)', async () => {
    const refused = 'A database named "q"/d" cannot be in -in: a double quote there starts or ends a name.';
    const { draft, queued } = setup();
    await loaded(draft);
    draft.setField('-input_type', 'blastdb');
    draft.setField('-dbtype', 'nucl');
    draft.addRunFiles(['nin', 'nhr', 'nsq'].map((ext) => new File(['x'], `old.${ext}`)), ['in/old.nin', 'in/old.nhr', 'in/old.nsq']);
    expect(draft.previewArgv().slice(0, 3)).toEqual(['makeblastdb', '-in', 'in/old']);
    // A second database, which the files of the run now name (the shortest name), and whose name -in cannot carry.
    draft.addRunFiles(['nin', 'nsq'].map((ext) => new File(['x'], `d.${ext}`)), ['q"/d.nin', 'q"/d.nsq']);
    expect(draft.previewArgv()).not.toContain('in/old');
    expect(draft.databaseRefusal()).toBe(refused);
    expect(draft.dbInName()).toBe('');
    await vi.waitFor(() => expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refused }));
    // Edits that cleared the old one-shot error keep it now: its cause is still there.
    draft.resetOptions();
    draft.setField('-out', 'new');
    expect(draft.databaseRefusal()).toBe(refused);
    await vi.waitFor(() => expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refused }));
    expect(await draft.submit()).toEqual({ ok: false, message: refused });
    expect(queued).toHaveLength(0);
    // FASTA input: the files of the run name no -in, so nothing is refused.
    draft.setField('-input_type', 'fasta');
    expect(draft.databaseRefusal()).toBeUndefined();
    // A name typed is the user's, whatever the files hold.
    draft.setField('-input_type', 'blastdb');
    draft.setDbIn('in/old');
    expect(draft.databaseRefusal()).toBeUndefined();
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('ok'));
    expect((await draft.submit()).ok).toBe(true);
    expect(queued[0]!.argv.slice(0, 3)).toEqual(['makeblastdb', '-in', 'in/old']);
  });

  // Line WW, WW4d R2 (review N1, N2): a cleared -in name is none, and words of Additional options that name -in give -in
  // themselves: the found database is neither written nor refused (one rule with WindowMasker and Masking).
  it('takes a cleared -in name as none, and writes no found database when Additional options name -in (line WW, WW4d R2)', async () => {
    const refused = 'A database named "q"/d" cannot be in -in: a double quote there starts or ends a name.';
    const { draft } = setup();
    await loaded(draft);
    draft.setField('-input_type', 'blastdb');
    draft.setField('-dbtype', 'nucl');
    draft.addRunFiles(['nin', 'nsq'].map((ext) => new File(['x'], `old.${ext}`)), ['in/old.nin', 'in/old.nsq']);
    draft.setDbIn('typed');
    draft.setDbIn(' ');
    expect(draft.dbInName()).toBe('in/old');
    draft.setDbIn('typed');
    draft.addRunFiles(['nin', 'nsq'].map((ext) => new File(['x'], `d.${ext}`)), ['q"/d.nin', 'q"/d.nsq']);
    draft.setDbIn('');
    expect(draft.databaseRefusal()).toBe(refused);
    // -in in Additional options: the found database (refused or not) is not written.
    for (const entry of draft.state.get().runFiles.filter((file) => file.name.startsWith('q"/'))) draft.removeRunFile(entry.key);
    draft.setExtra('-in other');
    expect(draft.dbInName()).toBe('');
    expect(draft.previewArgv().filter((word) => word === '-in')).toHaveLength(1);
    expect(draft.previewArgv().slice(-2)).toEqual(['-in', 'other']);
  });

  // Line WW (dev defect found by the WW4d R2 review): -input_type blastdb reads a database of -dbtype's kind; before
  // -dbtype is chosen the kind is not known, and the files of the run name the database as before (an alias first, then
  // the shortest name, of either kind).
  it("names the run files' database of -dbtype's kind, and of either kind before -dbtype is chosen (line WW, WW4d R2)", async () => {
    const { draft } = setup();
    await loaded(draft);
    draft.setField('-input_type', 'blastdb');
    const names = ['db/p.pin', 'db/p.psq', 'db/nuc.nin', 'db/nuc.nsq'];
    draft.addRunFiles(names.map((name) => new File(['x'], name.slice(3))), names);
    expect(draft.dbInName()).toBe('db/p');
    draft.setField('-dbtype', 'nucl');
    expect(draft.dbInName()).toBe('db/nuc');
    draft.setField('-dbtype', 'prot');
    expect(draft.dbInName()).toBe('db/p');
  });

  it('adds mask data to -mask_data as a list, once per file, and takes it away with the file', async () => {
    const { draft } = setup();
    const a = new File(['a'], 'wm.asnb');
    const b = new File(['b'], 'seg.asnb');
    draft.addMaskData(a, 'wm.asnb', { kind: 'made', runNumber: 2 });
    draft.addMaskData(a, 'wm.asnb', { kind: 'made', runNumber: 2 });
    draft.addMaskData(b, 'seg.asnb', { kind: 'made', runNumber: 3 });
    let state = draft.state.get();
    expect(state.values['-mask_data']).toBe('wm.asnb,seg.asnb');
    expect(state.runFiles.map((entry) => [entry.name, entry.flag])).toEqual([
      ['wm.asnb', '-mask_data'],
      ['seg.asnb', '-mask_data'],
    ]);
    await loaded(draft);
    expect(changedMakeblastdbOptionsCount(state.values, state.extra, draft.state.get().description)).toBe(1);
    draft.removeRunFile(state.runFiles[0]!.key);
    state = draft.state.get();
    expect(state.values['-mask_data']).toBe('seg.asnb');
    draft.addMaskData(new File(['c'], 'wm.asnb'), 'wm.asnb', { kind: 'made', runNumber: 4 });
    draft.addMaskData(new File(['d'], 'seg.asnb'), 'seg.asnb', { kind: 'made', runNumber: 5 });
    state = draft.state.get();
    expect(state.runFilesError).toBeUndefined();
    expect(state.values['-mask_data']).toBe('seg.asnb,wm.asnb');
    expect(state.runFiles.map((entry) => [entry.name, entry.origin])).toEqual([
      ['seg.asnb', { kind: 'made', runNumber: 5 }],
      ['wm.asnb', { kind: 'made', runNumber: 4 }],
    ]);
    draft.resetOptions();
    state = draft.state.get();
    expect(state.values['-mask_data']).toBeUndefined();
    expect(state.runFiles).toHaveLength(0);
  });
  // Line WQA's D33 R2 (H2): a file chosen for an option, or a file of the run whose name the option names, is named in the argv
  // as the run directory holds it, a space at its start or end included: -taxid_map, and each file of -mask_data's list, also
  // when the list is built again (a file added or taken away). Text typed in an option's box is trimmed.
  it("names the files of options as the run directory holds them, and keeps those names in -mask_data's list", async () => {
    const { draft, queued } = setup();
    await loaded(draft);
    draft.setFastaPaste('>s1\nACGT\n');
    draft.setField('-dbtype', 'nucl');
    draft.setField('-parse_seqids', true);
    draft.setOptionFile('-taxid_map', new File(['1\t9606\n'], 'taxmap.txt '));
    draft.setOptionFile('-mask_data', new File(['a'], ' a.asnb'));
    draft.setOptionFile('-mask_data', new File(['b'], 'b.asnb '));
    draft.setOptionFile('-mask_data', new File(['c'], 'c.asnb'));
    const valueOf = (argv: readonly string[], flag: string) => argv[argv.indexOf(flag) + 1];
    let argv = draft.previewArgv();
    expect(valueOf(argv, '-taxid_map')).toBe('taxmap.txt ');
    expect(valueOf(argv, '-mask_data')).toBe(' a.asnb,b.asnb ,c.asnb');
    draft.removeRunFile(draft.state.get().runFiles.find((entry) => entry.name === 'c.asnb')!.key);
    argv = draft.previewArgv();
    expect(valueOf(argv, '-mask_data')).toBe(' a.asnb,b.asnb ');
    draft.removeRunFile(draft.state.get().runFiles.find((entry) => entry.name === ' a.asnb')!.key);
    expect(valueOf(draft.previewArgv(), '-mask_data')).toBe('b.asnb ');
    draft.setOptionFile('-mask_data', new File(['a'], ' a.asnb'));
    argv = draft.previewArgv();
    expect(valueOf(argv, '-mask_data')).toBe('b.asnb , a.asnb');
    await vi.waitFor(() => expect(draft.state.get().validation.state).not.toBe('checking'));
    expect((await draft.submit()).ok).toBe(true);
    expect(queued.at(-1)!.argv).toEqual(argv);
    expect(queued.at(-1)!.directory.map((entry) => entry.name)).toEqual(['input.fa', 'taxmap.txt ', 'b.asnb ', ' a.asnb']);
    // Typed in the box: without the white space around it, as before.
    draft.setField('-taxid_map', ' typed.map ');
    expect(valueOf(draft.previewArgv(), '-taxid_map')).toBe('typed.map');
  });

  it("replaces the mask data of an earlier run handed over under the same name, in its place (WW4b2 R1 finding 4)", async () => {
    const { draft, queued } = setup();
    await loaded(draft);
    draft.setFastaPaste('>p\nMKV\n');
    draft.setField('-dbtype', 'prot');
    draft.addMaskData(new File(['a'], 'wm.asnb'), 'wm.asnb', { kind: 'made', runNumber: 1 });
    draft.addMaskData(new File(['s'], 'seg.asnb'), 'seg.asnb', { kind: 'made', runNumber: 2 });
    const later = new File(['bb'], 'wm.asnb');
    draft.addMaskData(later, 'wm.asnb', { kind: 'made', runNumber: 3 });
    const state = draft.state.get();
    expect(state.values['-mask_data']).toBe('wm.asnb,seg.asnb');
    expect(state.runFiles.map((entry) => [entry.name, entry.size, entry.origin])).toEqual([
      ['wm.asnb', 2, { kind: 'made', runNumber: 3 }],
      ['seg.asnb', 1, { kind: 'made', runNumber: 2 }],
    ]);
    expect(state.runFilesError).toBeUndefined();
    expect(state.message).toBeUndefined();
    const res = await draft.submit();
    expect(res.ok).toBe(true);
    expect(queued[0]!.directory.find((entry) => entry.name === 'wm.asnb')?.file).toBe(later);
  });

  it('refuses mask data under the name of a file that the user opened, in the message at the top of the tab (WW4b2 R1 finding 4)', async () => {
    const { draft } = setup();
    await loaded(draft);
    draft.addRunFiles([new File(['mine'], 'wm.asnb')]);
    draft.addMaskData(new File(['a'], 'wm.asnb'), 'wm.asnb', { kind: 'made', runNumber: 1 });
    const state = draft.state.get();
    expect(state.message).toEqual({ kind: 'error', text: 'A file named "wm.asnb" is already in the run directory.' });
    expect(state.runFilesError).toBeUndefined();
    expect(state.values['-mask_data'] ?? '').toBe('');
    expect(state.runFiles.map((entry) => [entry.name, entry.origin])).toEqual([['wm.asnb', undefined]]);
  });

  it('refuses mask data whose name holds a comma, which -mask_data cannot list, and says why (WW4b2 R1 finding 6)', async () => {
    const { draft } = setup();
    await loaded(draft);
    draft.addMaskData(new File(['a'], 'a,b.asnb'), 'a,b.asnb', { kind: 'made', runNumber: 1 });
    let state = draft.state.get();
    expect(state.message).toEqual({ kind: 'error', text: 'A file named "a,b.asnb" cannot be in -mask_data: a comma separates its files.' });
    expect(state.values['-mask_data'] ?? '').toBe('');
    expect(state.runFiles).toHaveLength(0);
    draft.setOptionFile('-mask_data', new File(['a'], 'a,b.asnb'));
    state = draft.state.get();
    expect(state.runFilesError).toBe('A file named "a,b.asnb" cannot be in -mask_data: a comma separates its files.');
    expect(state.runFiles).toHaveLength(0);
  });
});

describe('the results of a makeblastdb run', () => {
  function makeCoordinator(engine: FakeEngine = new FakeEngine()) {
    let tok = 0;
    const data = new DataService({
      session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
      scanner: new FakeScanner(),
      inflater: new NodeInflater(),
      checker: new FakeInputChecker(),
      letters: new FakeLetterReader(),
      digest: sha256Hex,
      blockDigests: servedBlockDigests,
      newToken: () => `t-${++tok}`,
    });
    const saved: { readonly name: string; readonly blob: Blob }[] = [];
    let id = 0;
    const coordinator = new Coordinator({
      engine,
      data,
      downloader: { save: () => undefined, saveBlob: (name, blob) => saved.push({ name, blob }) },
      now: () => 10_000,
      newRunId: () => `run-${++id}`,
      digest: sha256Hex,
    });
    return { coordinator, saved };
  }

  async function finished(coordinator: Coordinator, request: ToolRequest): Promise<string> {
    const result = await coordinator.enqueueToolAll([request]);
    if (!result.ok) throw new Error(result.message);
    const runId = result.runIds![0]!;
    await vi.waitFor(() => {
      const run = coordinator.state.get().runs.find((entry) => entry.snapshot.runId === runId);
      expect(run?.status).toBe('completed');
    }, { timeout: 30_000 });
    return runId;
  }

  it('shows how much of its input it has read while it runs, for an input that it reads once', async () => {
    const { coordinator } = makeCoordinator();
    const shown = new Map<number, (number | undefined)[]>();
    coordinator.state.subscribe(() => {
      for (const run of coordinator.state.get().runs) {
        const read = 'inputRead' in run ? run.inputRead : undefined;
        const told = shown.get(run.snapshot.number) ?? [];
        if (run.status === 'running' && told.at(-1) !== read) shown.set(run.snapshot.number, [...told, read]);
      }
    });
    const directory = [{ name: 'g.fa', file: new Blob(['>s\nACGT\n']), origin: { kind: 'pasted' } }] as const;
    await finished(coordinator, { tool: 'makeblastdb', stage: 'build', argv: ['makeblastdb', '-in', 'g.fa', '-dbtype', 'nucl'], directory });
    await finished(coordinator, { tool: 'windowmasker', stage: 'mk_counts', argv: ['windowmasker', '-mk_counts', '-in', 'g.fa', '-out', 'c'], directory });
    expect(shown.get(1)).toEqual([50, 100]);
    expect(shown.get(2)).toBeUndefined();
  });

  it('hands its database to a search, and downloads all its files as one tar', async () => {
    const { coordinator, saved } = makeCoordinator();
    const runId = await finished(coordinator, {
      tool: 'makeblastdb',
      stage: 'build',
      argv: ['makeblastdb', '-in', 'input.fa', '-dbtype', 'prot', '-out', 'db/mydb'],
      directory: [{ name: 'input.fa', file: new Blob(['>p\nMKV\n']), origin: { kind: 'pasted' } }],
    });
    const made = await coordinator.madeDatabase(runId);
    expect(made.kind).toBe('protein');
    expect([...made.names].sort()).toEqual(['run1/db/mydb.phr', 'run1/db/mydb.pin', 'run1/db/mydb.psq']);
    expect(made.files.map((file) => file.name).sort()).toEqual(['mydb.phr', 'mydb.pin', 'mydb.psq']);

    await coordinator.exportToolFiles(runId);
    expect(saved).toHaveLength(1);
    expect(saved[0]!.name).toMatch(/db_mydb\.tar$/);
    const tar = new Uint8Array(await saved[0]!.blob.arrayBuffer());
    expect(tar.length % 512).toBe(0);
    expect(new TextDecoder().decode(tar.subarray(0, 100)).replace(/\0+$/, '')).toMatch(/^db\/mydb\.p(hr|in|sq)$/);
  });

  it('hands a database made outside the run\'s directory under the names that the folder gives it, and downloads it so (line NP WW4i)', async () => {
    const { coordinator, saved } = makeCoordinator();
    for (const [index, out] of ['../mydb', '/tmp/x/mydb'].entries()) {
      const runId = await finished(coordinator, {
        tool: 'makeblastdb',
        stage: 'build',
        argv: ['makeblastdb', '-in', 'input.fa', '-dbtype', 'prot', '-out', out],
        directory: [{ name: 'input.fa', file: new Blob(['>p\nMKV\n']), origin: { kind: 'pasted' } }],
      });
      const made = await coordinator.madeDatabase(runId);
      const folder = madeDatabaseFolder(index + 1);
      expect([...made.names].sort()).toEqual([`${folder}/mydb.phr`, `${folder}/mydb.pin`, `${folder}/mydb.psq`]);
      const directory = assembleSearchDirectory({
        subjectDb: { discovery: await discoverBlastDatabases(made.files, made.names), selectedName: `${folder}/mydb`, kind: made.kind },
      });
      expect(directory.files.map((file) => file.name).sort()).toEqual([...made.names].sort());
      await coordinator.exportToolFiles(runId);
      expect(saved.at(-1)!.name).toMatch(/\.mydb\.tar$/);
      const tar = new Uint8Array(await saved.at(-1)!.blob.arrayBuffer());
      expect(new TextDecoder().decode(tar.subarray(0, 100)).replace(/\0+$/, '')).toMatch(/^mydb\.p(hr|in|sq)$/);
    }
  });

  it('keeps colliding outside files in distinct folders for both tar download and Use as Database (PR #1737 R2)', async () => {
    // Domain helper cases: inside vs outside, two outside folders, primary DB folder priority,
    // file-vs-directory collision, and avoiding an existing `outside-1` top-level name.
    expect(
      handedOverRunFiles(['db.nhr', 'db.nin', 'db.nsq', 'm.gmi', 'm.gnd', 'm.gni', '../m.gmi', '../m.gnd', '../m.gni']),
    ).toEqual([
      'db.nhr',
      'db.nin',
      'db.nsq',
      'm.gmi',
      'm.gnd',
      'm.gni',
      'outside-1/m.gmi',
      'outside-1/m.gnd',
      'outside-1/m.gni',
    ]);
    expect(
      handedOverRunFiles(['db.nhr', 'db.nin', 'db.nsq', '../m.gnd', '/tmp/x/m.gnd']),
    ).toEqual(['db.nhr', 'db.nin', 'db.nsq', 'm.gnd', 'outside-1/m.gnd']);
    expect(
      handedOverRunFiles(['../db.nal', '../db.00.nin', '../m.gnd', '/tmp/x/m.gnd']),
    ).toEqual(['db.nal', 'db.00.nin', 'm.gnd', 'outside-1/m.gnd']);
    expect(
      handedOverRunFiles(['m.gnd', '../db.nal', '../db.00.nin', '../m.gnd']),
    ).toEqual(['m.gnd', 'outside-1/db.nal', 'outside-1/db.00.nin', 'outside-1/m.gnd']);
    expect(
      handedOverRunFiles(['outside-1/db.nin', 'sub/a.txt', '../sub', 'm.gnd', '../m.gnd']),
    ).toEqual(['outside-1/db.nin', 'sub/a.txt', 'outside-2/sub', 'm.gnd', 'outside-2/m.gnd']);

    // End-to-end through Coordinator with two same-sized GI masks (`m` in run dir and `../m` outside).
    class CollidingMasksEngine extends FakeEngine {
      override async runTool(argv: readonly string[], options: Parameters<FakeEngine['runTool']>[1] = {}) {
        const encoder = new TextEncoder();
        const outputs: ReadonlyArray<readonly [string, string]> = [
          ['db.nhr', 'nhr'],
          ['db.nin', 'nin'],
          ['db.nsq', 'nsq'],
          ['m.gmi', 'gmi-1'],
          ['m.gnd', 'mask-1'],
          ['m.gni', 'gni-1'],
          ['../m.gmi', 'gmi-2'],
          ['../m.gnd', 'mask-2'],
          ['../m.gni', 'gni-2'],
        ];
        const files = [];
        for (const [name, content] of outputs) {
          const bytes = encoder.encode(content);
          const sink = options.sinks?.onFile !== undefined ? await options.sinks.onFile(name) : undefined;
          if (sink !== undefined) {
            await sink.write(bytes, 0);
            await sink.close();
          } else {
            files.push({ name, file: new Blob([bytes]) });
          }
        }
        return {
          status: 0,
          stdout: new Blob([`Built ${argv.join(' ')}\n`]),
          stderr: new Blob([]),
          files,
        };
      }
    }

    const { coordinator, saved } = makeCoordinator(new CollidingMasksEngine());
    const runId = await finished(coordinator, {
      tool: 'makeblastdb',
      stage: 'build',
      argv: ['makeblastdb', '-in', 'input.fa', '-dbtype', 'nucl', '-out', 'db', '-mask_data', 'd.asnb,w.asnb', '-gi_mask', '-gi_mask_name', 'm,../m'],
      directory: [{ name: 'input.fa', file: new Blob(['>n\nACGT\n']), origin: { kind: 'pasted' } }],
    });

    const made = await coordinator.madeDatabase(runId);
    expect([...made.names].sort()).toEqual([
      'run1/db.nhr',
      'run1/db.nin',
      'run1/db.nsq',
      'run1/m.gmi',
      'run1/m.gnd',
      'run1/m.gni',
      'run1/outside-1/m.gmi',
      'run1/outside-1/m.gnd',
      'run1/outside-1/m.gni',
    ]);
    const directory = assembleSearchDirectory({
      subjectDb: { discovery: await discoverBlastDatabases(made.files, made.names), selectedName: 'run1/db', kind: made.kind },
    });
    expect(directory.files.map((file) => file.name).sort()).toEqual([...made.names].sort());
    const mountedIn = directory.files.find((file) => file.name === 'run1/m.gnd')!;
    const mountedUp = directory.files.find((file) => file.name === 'run1/outside-1/m.gnd')!;
    expect(await mountedIn.file.text()).toBe('mask-1');
    expect(await mountedUp.file.text()).toBe('mask-2');

    await coordinator.exportToolFiles(runId);
    const tar = new Uint8Array(await saved.at(-1)!.blob.arrayBuffer());
    const entries = new Map<string, string>();
    const decoder = new TextDecoder();
    let offset = 0;
    while (offset + 512 <= tar.length) {
      const header = tar.subarray(offset, offset + 512);
      if (header.every((byte) => byte === 0)) break;
      const entryName = decoder.decode(header.subarray(0, 100)).replace(/\0+$/, '');
      const size = Number.parseInt(decoder.decode(header.subarray(124, 136)).replace(/\0+$/, '').trim(), 8);
      const body = decoder.decode(tar.subarray(offset + 512, offset + 512 + size));
      expect(entries.has(entryName), `duplicate tar entry ${entryName}`).toBe(false);
      entries.set(entryName, body);
      offset += 512 + Math.ceil(size / 512) * 512;
    }
    expect([...entries.keys()].sort()).toEqual([
      'db.nhr',
      'db.nin',
      'db.nsq',
      'm.gmi',
      'm.gnd',
      'm.gni',
      'outside-1/m.gmi',
      'outside-1/m.gnd',
      'outside-1/m.gni',
    ]);
    expect(entries.get('m.gnd')).toBe('mask-1');
    expect(entries.get('outside-1/m.gnd')).toBe('mask-2');
  });

  it("searches a database with GI masks after Use as Database with its masks from the run's folder, as BLASTDB=run<N> does (line NP WW4l)", async () => {
    // makeblastdb names the GI mask's files from its current directory, the run's directory, wherever -out puts the
    // database: beside it (-out db), above it (-out dbs/mydb) or below it (-out ../db, handed over flat).
    class GiMaskEngine extends FakeEngine {
      constructor(private readonly outputs: ReadonlyArray<readonly [string, string]>) {
        super();
      }
      override async runTool(argv: readonly string[], options: Parameters<FakeEngine['runTool']>[1] = {}) {
        const files = [];
        for (const [name, content] of this.outputs) {
          const bytes = new TextEncoder().encode(content);
          const sink = options.sinks?.onFile !== undefined ? await options.sinks.onFile(name) : undefined;
          if (sink !== undefined) {
            await sink.write(bytes, 0);
            await sink.close();
          } else {
            files.push({ name, file: new Blob([bytes]) });
          }
        }
        return { status: 0, stdout: new Blob([`Built ${argv.join(' ')}\n`]), stderr: new Blob([]), files };
      }
    }
    const masks = ['gni', 'gno', 'gnd', 'gmi', 'gmo', 'gmd'].map((ext) => [`gm1.${ext}`, ext] as const);
    for (const { out, db } of [
      { out: 'db', db: 'db' },
      { out: 'dbs/mydb', db: 'dbs/mydb' },
      { out: '../db', db: 'db' },
    ]) {
      const volume = ['nal', 'nin', 'nhr', 'nsq'].map(
        (ext) => [`${out}.${ext}`, ext === 'nal' ? `TITLE t\nDBLIST ${out.slice(out.lastIndexOf('/') + 1)}\nMASKLIST gm1 \n` : ext] as const,
      );
      const { coordinator } = makeCoordinator(new GiMaskEngine([...volume, ...masks]));
      const runId = await finished(coordinator, {
        tool: 'makeblastdb',
        stage: 'build',
        argv: ['makeblastdb', '-in', 'input.fa', '-dbtype', 'nucl', '-parse_seqids', '-mask_data', 'd.asnb', '-gi_mask', '-gi_mask_name', 'gm1', '-out', out],
        directory: [{ name: 'input.fa', file: new Blob(['>gi|1|x\nACGT\n']), origin: { kind: 'pasted' } }],
      });
      const made = await coordinator.madeDatabase(runId);
      expect(made.names, `-out ${out}`).toEqual(expect.arrayContaining(['run1/gm1.gni', 'run1/gm1.gno', 'run1/gm1.gnd']));
      const directory = assembleSearchDirectory({
        subjectDb: { discovery: await discoverBlastDatabases(made.files, made.names), selectedName: `run1/${db}`, kind: made.kind },
      });
      expect(directory.blastdbEnv, `-out ${out}`).toBe('run1');
      // The files stay at their paths: the run's engine finds the masks along the same BLASTDB (line NP WW4l R2).
      expect(directory.files.every((file) => file.name.startsWith('run1/')), `-out ${out}`).toBe(true);
    }
  });

  it("hands two runs' databases of one name to one search in two folders, one per run (WW4b2 R1 finding 3)", async () => {
    const { coordinator } = makeCoordinator();
    const request = (sequence: string): ToolRequest => ({
      tool: 'makeblastdb',
      stage: 'build',
      argv: ['makeblastdb', '-in', 'input.fa', '-dbtype', 'nucl'],
      directory: [{ name: 'input.fa', file: new Blob([sequence]), origin: { kind: 'pasted' } }],
    });
    const first = await coordinator.madeDatabase(await finished(coordinator, request('>a\nACGT\n')));
    const second = await coordinator.madeDatabase(await finished(coordinator, request('>b\nGGCC\n')));
    expect([...first.names].sort()).toEqual(['run1/input.fa.nhr', 'run1/input.fa.nin', 'run1/input.fa.nsq']);
    expect([...second.names].sort()).toEqual(['run2/input.fa.nhr', 'run2/input.fa.nin', 'run2/input.fa.nsq']);
    expect(madeDatabaseFolder(2)).toBe('run2');
    const directory = assembleSearchDirectory({
      subjectDb: { discovery: await discoverBlastDatabases(first.files, first.names), selectedName: 'run1/input.fa', kind: first.kind },
      filteringDb: { discovery: await discoverBlastDatabases(second.files, second.names), selectedName: 'run2/input.fa' },
    });
    expect(directory.files.map((file) => file.name).sort()).toEqual([...first.names, ...second.names].sort());
  });

  it("hands one run's database as -db and as -filtering_db of one search, the same Files each time, under the memory store too (line WW, WW4b2 R3 F5)", async () => {
    // MemoryBlockStore (the store when OPFS cannot be opened) reads a stored file as a new File stamped with the time of the read.
    const { coordinator } = makeCoordinator();
    const runId = await finished(coordinator, {
      tool: 'makeblastdb',
      stage: 'build',
      argv: ['makeblastdb', '-in', 'input.fa', '-dbtype', 'nucl', '-out', 'db'],
      directory: [{ name: 'input.fa', file: new Blob(['>a\nACGT\n']), origin: { kind: 'pasted' } }],
    });
    const asDb = await coordinator.madeDatabase(runId);
    await new Promise((resolve) => setTimeout(resolve, 5));
    const asFilteringDb = await coordinator.madeDatabase(runId);
    const directory = assembleSearchDirectory({
      subjectDb: { discovery: await discoverBlastDatabases(asDb.files, asDb.names), selectedName: 'run1/db', kind: asDb.kind },
      filteringDb: { discovery: await discoverBlastDatabases(asFilteringDb.files, asFilteringDb.names), selectedName: 'run1/db' },
    });
    expect(directory.files.map((file) => file.name).sort()).toEqual([...asDb.names].sort());
    expect(asFilteringDb.files.every((file, index) => file === asDb.files[index])).toBe(true);
  });

  it("hands a WindowMasker run's maskinfo output to makeblastdb's -mask_data", async () => {
    const { coordinator } = makeCoordinator();
    const runId = await finished(coordinator, {
      tool: 'windowmasker',
      stage: 'mask',
      argv: ['windowmasker', '-ustat', 'c.obinary', '-in', 'a.fa', '-outfmt', 'maskinfo_asn1_bin', '-out', 'wm.asnb'],
      directory: [
        { name: 'c.obinary', file: new Blob(['counts']), origin: { kind: 'picked' } },
        { name: 'a.fa', file: new Blob(['>a\nACGT\n']), origin: { kind: 'picked' } },
      ],
    });
    const run = coordinator.state.get().runs.find((entry) => entry.snapshot.runId === runId)!;
    const key = (run.record as { files?: readonly { key: string; name: string }[] }).files!.find((file) => file.name === 'wm.asnb')!.key;
    const handed = await coordinator.maskData(runId, key);
    expect(handed.name).toBe('wm.asnb');
    expect(handed.origin).toEqual({ kind: 'made', runNumber: run.snapshot.number });
    await expect(coordinator.maskData(runId, 'stderr')).rejects.toThrow('the output is not mask data');
  });
});
