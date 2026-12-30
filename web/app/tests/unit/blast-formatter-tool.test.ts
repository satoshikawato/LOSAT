import { describe, expect, it, vi } from 'vitest';
import { parseToolDescription } from 'losat/domain';
import type { ToolEngine } from 'losat/ports';
import { BlastFormatterDraft } from '../../src/application/blast-formatter-draft';
import type { ArchiveReads, EnqueueAllResult, ToolRequest } from '../../src/application/coordinator';
import { archiveFileName, formatLabel, isFilesFormat, SAM_TAGS, sideFileExtension } from '../../src/domain/output-format';
import {
  buildBlastFormatterArgv,
  changedBlastFormatterOptionsCount,
  formatterValues,
  isCountsOutputFile,
  madeFormatterArgv,
  alignmentsFormatterArgv,
} from '../../src/domain/tool-argv';
import {
  BLAST_FORMATTER_DEFAULT_OUTFMT,
  BLAST_FORMATTER_OUTFMT_CHOICES,
  blastFormatterOptionParameters,
  toolLabel,
  toolStageLabel,
} from '../../src/domain/tools';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import BLAST_FORMATTER_XMLHELP_DOC from '../../src/infra/fake/blast_formatter-xmlhelp.json';
import { blastFormatterFormModel } from '../../src/ui/form-model';
import { shownField } from './support/ssr';

const BF_DESC = parseToolDescription(BLAST_FORMATTER_XMLHELP_DOC.xml);

describe('blast_formatter domain helpers', () => {
  it('lists formatting options in NCBI usage order without block flags', () => {
    const flags = blastFormatterOptionParameters(BF_DESC).map((p) => p.flag);
    expect(flags).toEqual([
      '-show_gis',
      '-num_descriptions',
      '-num_alignments',
      '-line_length',
      '-html',
      '-sorthits',
      '-sorthsps',
      '-max_target_seqs',
      '-parse_deflines',
    ]);
  });

  it('builds blast_formatter argv omitting default -outfmt 0 and -out -', () => {
    expect(
      buildBlastFormatterArgv({
        archiveName: 'bn.asn',
        outfmt: '8',
        outName: '',
        values: {},
        description: BF_DESC,
      }),
    ).toEqual(['blast_formatter', '-archive', 'bn.asn', '-outfmt', '8']);

    expect(
      buildBlastFormatterArgv({
        archiveName: 'bn.asn',
        outfmt: '0',
        outName: '-',
        values: { '-max_target_seqs': '5', '-parse_deflines': true },
        description: BF_DESC,
        extra: ['-logfile', 'run.log'],
      }),
    ).toEqual(['blast_formatter', '-archive', 'bn.asn', '-max_target_seqs', '5', '-parse_deflines', '-logfile', 'run.log']);
  });

  it('offers the formats that blast_formatter writes, 0 (its default) first', () => {
    // Each PR that makes blast_formatter write another format adds it to the choices; the e2e test runs each on the engine.
    expect(BLAST_FORMATTER_OUTFMT_CHOICES.map((choice) => choice.value)).toEqual([
      '0',
      '1',
      '2',
      '3',
      '4',
      '5',
      '6',
      '7',
      '8',
      '9',
      '10',
      '11',
      '12',
      '15',
      '16',
      '17',
      '18',
      '20',
    ]);
    expect(BLAST_FORMATTER_DEFAULT_OUTFMT).toBe('0');
  });

  // Coordinator decision D-31-2 (2026-12-09): one name per format on the page, the Outputs' (`formatLabel`).
  it('names each -outfmt choice as the Outputs name the format', () => {
    for (const choice of BLAST_FORMATTER_OUTFMT_CHOICES) expect(choice.label).toBe(formatLabel(choice.value));
    expect(BLAST_FORMATTER_OUTFMT_CHOICES[0]!.label).toBe('0 — Pairwise');
    expect(BLAST_FORMATTER_OUTFMT_CHOICES.at(-1)!.label).toBe('20 — Comma-separated values with header lines');
  });

  // The Outputs' Tags of 17 name SAM's tags in BLAST+'s words (output-format.ts SAM_TAGS, line WUX's D-W1b-4): those of
  // the engine's -outfmt help (the columns come from the engine's describe, `ProgramOutfmts.fields`).
  it("names SAM's tags as blast_formatter's -outfmt help does", () => {
    const help = BF_DESC.parameters.find((param) => param.flag === '-outfmt')!.help;
    expect(SAM_TAGS.map((tag) => tag.name)).toEqual(['SQ', 'SR']);
    for (const tag of SAM_TAGS) expect(help).toMatch(new RegExp(`^\\s+${tag.name} means ${tag.help}$`, 'm'));
  });

  it('counts changed formatting options and identifies labels', () => {
    expect(changedBlastFormatterOptionsCount({}, '', BF_DESC)).toBe(0);
    expect(changedBlastFormatterOptionsCount({ '-max_target_seqs': '10', '-html': true }, '-logfile a.log', BF_DESC)).toBe(3);
    expect(toolLabel('blast_formatter')).toBe('Format Archive');
    expect(toolStageLabel('blast_formatter', 'format')).toBe('blast_formatter');
    expect(isCountsOutputFile('format', ['blast_formatter', '-out', 'x'], 'x', 'blast_formatter')).toBe(false);
  });
});

// WUX-3 design §5.3: a format made from a run's archive takes the run's formatting options that blast_formatter takes.
describe('made formats (formatterValues, madeFormatterArgv)', () => {
  const argv = [
    'blastp', '-query', 'q.faa', '-subject', 's.faa', '-evalue', '1e-5', '-line_length', '80', '-max_target_seqs=5', '-html',
    '-parse_deflines', '-sorthits', '2', '-outfmt', '6 qseqid', '-num_descriptions', '3', '-show_gis', '-num_alignments', '4', '-sorthsps', '1',
  ];
  const archive = 'losat-run2-blastp-20251104T111640Z.outfmt11.asn';

  it("takes the run's formatting options that blast_formatter takes, and drops the others", () => {
    expect(formatterValues(argv, BF_DESC)).toEqual({
      '-show_gis': true,
      '-num_descriptions': '3',
      '-num_alignments': '4',
      '-line_length': '80',
      '-html': true,
      '-sorthits': '2',
      '-sorthsps': '1',
      '-max_target_seqs': '5',
      '-parse_deflines': true,
    });
    expect(formatterValues(['blastp', '-query', 'q.faa', '-subject', 's.faa', '-evalue', '1e-5'], BF_DESC)).toEqual({});
  });

  it("writes blast_formatter's argv in its usage order, with -out results for 13 and 14", () => {
    expect(madeFormatterArgv(argv, archive, '5', BF_DESC)).toEqual([
      'blast_formatter', '-archive', archive, '-outfmt', '5', '-show_gis', '-num_descriptions', '3', '-num_alignments', '4',
      '-line_length', '80', '-html', '-sorthits', '2', '-sorthsps', '1', '-max_target_seqs', '5', '-parse_deflines',
    ]);
    const plain = ['blastp', '-query', 'q.faa', '-subject', 's.faa'];
    expect(madeFormatterArgv(plain, archive, '13', BF_DESC)).toEqual(['blast_formatter', '-archive', archive, '-outfmt', '13', '-out', 'results']);
    expect(madeFormatterArgv(plain, archive, ' 14 ', BF_DESC)).toEqual(['blast_formatter', '-archive', archive, '-outfmt', '14', '-out', 'results']);
    expect(madeFormatterArgv(plain, archive, '013', BF_DESC)).toEqual(['blast_formatter', '-archive', archive, '-outfmt', '013', '-out', 'results']);
    expect(madeFormatterArgv(plain, archive, '10 qseqid sseqid', BF_DESC)).toEqual(['blast_formatter', '-archive', archive, '-outfmt', '10 qseqid sseqid']);
  });
});

// REV-NCBICMD5: the FakeEngine compared blast_formatter's -outfmt as text, so `013`, which the engine and the app read as 13
// (`isFilesFormat`), gave the file of -out instead of the engine's one ZIP file of the files.
// REV-NCBICMD6 nit: one table of these formats and of the extension of the files that each writes beside -out
// (`sideFileExtension`), which the names of the inputs read too.
describe("the FakeEngine's blast_formatter: the files of 13 and 14 as one ZIP file", () => {
  const directory = [{ name: 'bn.asn', file: new Blob(['x\n']) }];
  it.each<[string, boolean, string | undefined]>([
    ['13', true, '.json'],
    ['14', true, '.xml'],
    ['013', true, '.json'],
    ['+14', true, '.xml'],
    [' 13\t', true, '.json'],
    ['5', false, undefined],
    ['130', false, undefined],
    ['1 3', false, undefined],
  ])('-outfmt %j: a ZIP file %s', async (value, zip, extension) => {
    expect(isFilesFormat(value)).toBe(zip);
    expect(sideFileExtension(value)).toBe(extension);
    for (const words of [['-outfmt', value], [`-outfmt=${value}`]]) {
      const run = await new FakeEngine().runTool(['blast_formatter', '-archive', 'bn.asn', ...words, '-out', 'results'], { directory });
      expect(run.status, words.join(' ')).toBe(0);
      expect(run.files.map((file) => file.name), words.join(' ')).toEqual([zip ? 'results.zip' : 'results']);
    }
  });
});

describe('the outfmt 0 text of the results screen (alignmentsFormatterArgv)', () => {
  const archive = 'losat-run2-blastp-20251104T111640Z.outfmt11.asn';
  it("takes the run's formatting options and lists every subject: no hit-list option of the run, -num_descriptions 0, -num_alignments N", () => {
    const argv = [
      'blastp', '-query', 'q.faa', '-subject', 's.faa', '-line_length', '80', '-max_target_seqs=5', '-html', '-parse_deflines', '-sorthits', '2',
      '-num_descriptions', '3', '-show_gis', '-num_alignments', '4', '-sorthsps', '1', '-outfmt', '6',
    ];
    expect(alignmentsFormatterArgv(argv, archive, 731, BF_DESC)).toEqual([
      'blast_formatter', '-archive', archive, '-show_gis', '-num_descriptions', '0', '-num_alignments', '731', '-line_length', '80', '-html', '-parse_deflines',
    ]);
    expect(alignmentsFormatterArgv(['blastn', '-query', 'q.fa', '-db', 'nt', '-conffile', 'my.ncbirc'], archive, 7, BF_DESC, 'my.ncbirc')).toEqual([
      'blast_formatter', '-archive', archive, '-num_descriptions', '0', '-num_alignments', '7', '-conffile', 'my.ncbirc',
    ]);
  });
  it('asks for a hit list of 5 at least: below 5 blast_formatter warns "Examining 5 or more matches is recommended", which a refusal would show', () => {
    for (const alignments of [1, 3, 4, 5]) {
      expect(alignmentsFormatterArgv(['blastn', '-query', 'q.fa', '-subject', 's.fa'], archive, alignments, BF_DESC)).toEqual([
        'blast_formatter', '-archive', archive, '-num_descriptions', '0', '-num_alignments', '5',
      ]);
    }
  });
});

describe('BlastFormatterDraft', () => {
  function setup(options: { readonly busy?: boolean; readonly searches?: ReadonlyArray<readonly [string, ArchiveReads]> } = {}) {
    const fake = new FakeEngine();
    const validateTool = vi.fn((...args: Parameters<ToolEngine['validateTool']>) => fake.validateTool(args[0]));
    const engine = { describeTool: (tool: string) => fake.describeTool(tool), validateTool, start: (argv: readonly string[]) => fake.start(argv) };
    const queued: ToolRequest[] = [];
    const enqueueToolAll = vi.fn(async (requests: readonly ToolRequest[]): Promise<EnqueueAllResult> => {
      queued.push(...requests);
      return { ok: true, runIds: requests.map((_, idx) => `run-${idx + 1}`) };
    });
    const getSessionArchiveFile = vi.fn(async (_runId: string, name: string) => new File(['Blast4-archive ::= {}'], name));
    // What blast_formatter is given beside the archive of a search of this session (`Coordinator.archiveReadsOf`).
    const searches = new Map<string, ArchiveReads>(options.searches ?? []);
    const getSessionArchiveReads = vi.fn((runId: string): ArchiveReads | undefined => searches.get(runId) ?? { files: [] });
    const draft = new BlastFormatterDraft({
      engine,
      enqueueToolAll,
      getSessionArchiveFile,
      getSessionArchiveReads,
      isBusy: () => options.busy === true,
      debounceMs: 0,
    });
    return { engine, draft, queued, enqueueToolAll, getSessionArchiveFile, validateTool };
  }

  async function waitDescribed(draft: BlastFormatterDraft): Promise<void> {
    await vi.waitFor(() => expect(draft.state.get().description).toBeDefined());
  }

  it('loads -xmlhelp, submits a picked archive file with run directory files, and tracks leave guard', async () => {
    const { draft, queued } = setup();
    expect(draft.holdsInputs()).toBe(false);
    draft.ensureLoaded();
    await waitDescribed(draft);

    const archive = new File(['Blast4-archive ::= {}'], 'db.asn');
    const dbFile = new File(['dbbytes'], 's3.nin');
    Object.defineProperty(dbFile, 'webkitRelativePath', { value: 'in/db/s3.nin' });
    draft.setArchiveFile(archive);
    draft.addRunFiles([dbFile]);
    draft.setOutfmt('12');
    draft.setOutName('report.json');
    draft.setField('-max_target_seqs', '2');

    expect(draft.holdsInputs()).toBe(true);
    expect(draft.previewCommandWords()).toEqual([
      'losat',
      'blast_formatter',
      '-archive',
      'db.asn',
      '-outfmt',
      '12',
      '-out',
      'report.json',
      '-max_target_seqs',
      '2',
    ]);

    const res = await draft.submit();
    expect(res.ok).toBe(true);
    expect(queued).toHaveLength(1);
    expect(queued[0]!.tool).toBe('blast_formatter');
    expect(queued[0]!.stage).toBe('format');
    expect(queued[0]!.argv).toEqual([
      'blast_formatter',
      '-archive',
      'db.asn',
      '-outfmt',
      '12',
      '-out',
      'report.json',
      '-max_target_seqs',
      '2',
    ]);
    expect(queued[0]!.directory.map((d) => d.name)).toEqual(['db.asn', 'in/db/s3.nin']);
  });

  it.each<[string, boolean, (draft: BlastFormatterDraft) => void]>([
    ['the format', true, (draft) => draft.setOutfmt('12')],
    ['the format, taken back', false, (draft) => (draft.setOutfmt('12'), draft.setOutfmt('0'))],
    ['the name of -out', true, (draft) => draft.setOutName('report.json')],
    ['an option', true, (draft) => draft.setField('-max_target_seqs', '2')],
    ['Additional options', true, (draft) => draft.setExtra('-html')],
  ])('holds options that a reload would clear after a change of %s: %s', async (_name, holds, change) => {
    const { draft } = setup();
    draft.ensureLoaded();
    await waitDescribed(draft);
    expect(draft.holdsOptions()).toBe(false);
    change(draft);
    expect(draft.holdsOptions()).toBe(holds);
    expect(draft.holdsInputs()).toBe(false);
  });

  it('keeps an option box that the user empties empty, the default as its placeholder, until a value is typed (B-1)', async () => {
    // LOSAT's -xmlhelp gives no default to the options of this form; this one gives -line_length the 60 of its help text.
    const { engine } = setup();
    const draft = new BlastFormatterDraft({
      engine: {
        ...engine,
        describeTool: async (tool: string) => {
          const description = await engine.describeTool(tool);
          return { ...description, parameters: description.parameters.map((p) => (p.flag === '-line_length' ? { ...p, defaultValue: '60' } : p)) };
        },
      },
      enqueueToolAll: async (): Promise<EnqueueAllResult> => ({ ok: true, runIds: [] }),
      getSessionArchiveFile: async (_runId: string, name: string) => new File([''], name),
      getSessionArchiveReads: () => ({ files: [] }),
      debounceMs: 0,
    });
    draft.ensureLoaded();
    await waitDescribed(draft);
    const shown = () => shownField(blastFormatterFormModel(draft, draft.state.get()), '-line_length', 'bf-param-line_length');
    expect(await shown()).toEqual({ value: '60', placeholder: '60', changed: false });
    draft.setField('-line_length', '');
    expect(await shown()).toEqual({ value: '', placeholder: '60', changed: false });
    expect(draft.previewArgv()).not.toContain('-line_length');
    draft.setField('-line_length', '32');
    expect(await shown()).toEqual({ value: '32', placeholder: '60', changed: true });
    expect(draft.previewArgv().join(' ')).toContain('-line_length 32');
    draft.resetOptions();
    expect(await shown()).toEqual({ value: '60', placeholder: '60', changed: false });
  });

  it('supports session -outfmt 11 shortcut and refuses -rid via validateTool', async () => {
    const { draft, queued, getSessionArchiveFile } = setup();
    // The archive's one name (WUX-3 design §5.4), from the run's snapshot: the file in the run directory and `-archive`.
    const name = archiveFileName({ number: 1, program: 'blastn', task: 'megablast', queuedAt: 1_764_807_015_000 });
    expect(name).toBe('losat-run1-blastn-megablast-20251204T001015Z.outfmt11.asn');
    draft.useSessionArchive({ runId: 'r1', runNumber: 1, program: 'blastn', name });
    await waitDescribed(draft);

    const res = await draft.submit();
    expect(res.ok).toBe(true);
    expect(getSessionArchiveFile).toHaveBeenCalledWith('r1', name);
    expect(queued[0]!.argv).toEqual(['blast_formatter', '-archive', name]);
    expect(queued[0]!.directory[0]).toMatchObject({
      name,
      origin: { kind: 'archive', runNumber: 1 },
    });

    // -rid in Additional options is refused.
    draft.setArchiveSource('paste');
    draft.setArchivePaste('');
    draft.setExtra('-rid ABCDEFGH01R');
    const bad = await draft.submit();
    expect(bad.ok).toBe(false);
    expect(!bad.ok && bad.message).toMatch(/BLAST_FORMATTER|Choose|Paste/);
  });

  // Line WPUB-COLTITLE, item COLTITLE-FASESSION (2026-12-22): the archive of a search of this session is formatted with the
  // files given to that search and its BLASTDB (`Coordinator.archiveReadsOf`), in the directory that the form's check sees
  // too (review F1 round 1, F-1); the command shows its BLASTDB.
  it("gives a session archive's run the files and the BLASTDB of its search, and shows that BLASTDB before losat", async () => {
    const pin = new Blob(['pin']);
    const { draft, queued, validateTool } = setup({ searches: [['r1', { files: [{ name: 'protdb/tfp.pin', file: pin }], blastdb: 'protdb' }]] });
    const name = archiveFileName({ number: 1, program: 'blastp', queuedAt: 0 });
    draft.useSessionArchive({ runId: 'r1', runNumber: 1, program: 'blastp', name });
    await waitDescribed(draft);
    draft.setOutfmt('6');
    expect(draft.previewCommandWords()).toEqual(['BLASTDB=protdb', 'losat', 'blast_formatter', '-archive', name, '-outfmt', '6']);
    expect((await draft.submit()).ok).toBe(true);
    expect(queued[0]!.blastdb).toBe('protdb');
    expect(queued[0]!.directory.map((entry) => [entry.name, entry.origin])).toEqual([
      ['protdb/tfp.pin', { kind: 'given', runNumber: 1 }],
      [name, { kind: 'archive', runNumber: 1 }],
    ]);
    expect(queued[0]!.directory[0]!.file).toBe(pin);
    expect(validateTool.mock.calls.at(-1)![1]!.directory!.map((entry) => entry.name)).toEqual(['protdb/tfp.pin', name]);
    // A command that prints its help or the version reads no archive: no BLASTDB, no files of the search.
    draft.setExtra('-version');
    await vi.waitFor(() => expect(draft.previewCommandWords()[0]).toBe('losat'));
    expect((await draft.submit()).ok).toBe(true);
    expect(queued[1]!.directory).toEqual([]);
    expect('blastdb' in queued[1]!).toBe(false);
    expect(validateTool.mock.calls.at(-1)![1]!.directory).toEqual([]);
    draft.setExtra('');

    // A search without one (-subject) gives no BLASTDB and no file beside its archive.
    draft.useSessionArchive({ runId: 'r2', runNumber: 2, program: 'blastp', name });
    expect(draft.previewCommandWords()[0]).toBe('losat');
    expect((await draft.submit()).ok).toBe(true);
    expect('blastdb' in queued[2]!).toBe(false);
    expect(queued[2]!.directory.map((entry) => entry.name)).toEqual([name]);

    // An archive chosen as a file or pasted is read with the run's own files only.
    draft.setArchiveFile(new File(['Blast4-archive ::= {}'], 'bn.asn'));
    expect(draft.previewCommandWords().slice(0, 4)).toEqual(['losat', 'blast_formatter', '-archive', 'bn.asn']);
    expect((await draft.submit()).ok).toBe(true);
    expect('blastdb' in queued[3]!).toBe(false);
    expect(queued[3]!.directory.map((entry) => entry.name)).toEqual(['bn.asn']);
  });

  it('keeps the chosen outfmt for the session archives of every program, translated searches included', async () => {
    for (const program of ['blastx', 'tblastn', 'tblastx', 'blastp'] as const) {
      const { draft, queued } = setup();
      expect(draft.state.get().outfmt).toBe('0');
      const name = archiveFileName({ number: 1, program, queuedAt: 0 });
      draft.useSessionArchive({ runId: `r-${program}`, runNumber: 1, program, name });
      await waitDescribed(draft);
      expect(draft.state.get().outfmt).toBe('0');
      const res = await draft.submit();
      expect(res.ok).toBe(true);
      expect(queued[0]!.argv).toEqual(['blast_formatter', '-archive', name]);
    }

    // Selecting a translated session archive from the dropdown keeps a query-anchored format.
    const { draft: dropdown } = setup();
    dropdown.setOutfmt('2');
    dropdown.selectSessionArchive({ runId: 'r-tx', runNumber: 2, program: 'tblastx', name: archiveFileName({ number: 2, program: 'tblastx', queuedAt: 0 }) });
    expect(dropdown.state.get().outfmt).toBe('2');
  });
  it('refuses a second file under a name already in the run directory, as WindowMasker does', async () => {
    const { draft } = setup();
    draft.addRunFiles([new File(['a'], 'app.ini')]);
    draft.addRunFiles([new File(['bb'], 'app.ini')]);
    expect(draft.state.get().runFiles.map((entry) => entry.name)).toEqual(['app.ini']);
    expect(draft.state.get().runFilesError).toBe('A file named "app.ini" is already in the run directory.');
  });

  it('checks the archive and the files of the run as one run directory', async () => {
    const { draft, validateTool } = setup();
    draft.ensureLoaded();
    await waitDescribed(draft);
    draft.setArchiveFile(new File(['Blast4-archive ::= {}'], 'bn.asn'));
    draft.addRunFiles([new File(['other'], 'bn.asn')]);
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('invalid'));
    expect(draft.state.get().validation).toEqual({
      state: 'invalid',
      message: 'A file named "bn.asn" is already in the run directory.',
    });
    const res = await draft.submit();
    expect(res.ok).toBe(false);
    // The check refused the names before asking the engine; the run directory of a valid form names the archive once.
    draft.removeRunFile(draft.state.get().runFiles[0]!.key);
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('ok'));
    const last = validateTool.mock.calls.at(-1)!;
    expect(last[0]).toEqual(['blast_formatter', '-archive', 'bn.asn']);
    expect(last[1]?.directory?.map((entry) => entry.name)).toEqual(['bn.asn']);
  });

  // Line WQA's D33 R2 (H2): an archive file named with a space at its start or end is named so in -archive, as the run directory
  // holds it, in the argv checked, shown and run.
  it('names the archive in -archive as the run directory holds it, a space at its start or end included', async () => {
    const { draft, queued, validateTool } = setup();
    draft.ensureLoaded();
    await waitDescribed(draft);
    draft.setArchiveFile(new File(['Blast4-archive ::= {}'], 'r.asn '));
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('ok'));
    expect(validateTool.mock.calls.at(-1)![0]).toEqual(['blast_formatter', '-archive', 'r.asn ']);
    expect(draft.previewArgv()).toEqual(['blast_formatter', '-archive', 'r.asn ']);
    expect((await draft.submit()).ok).toBe(true);
    expect(queued.at(-1)!.argv).toEqual(['blast_formatter', '-archive', 'r.asn ']);
    expect(queued.at(-1)!.directory.map((entry) => entry.name)).toEqual(['r.asn ']);
  });

  it('runs words that name -archive themselves from the run directory, as the CLI does', async () => {
    const { draft, queued, validateTool } = setup();
    draft.ensureLoaded();
    await waitDescribed(draft);
    draft.addRunFiles([new File(['Blast4-archive ::= {}'], 'res.asn')]);
    draft.setExtra('-archive res.asn');
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('ok'));
    expect(validateTool.mock.calls.at(-1)![0]).toEqual(['blast_formatter', '-archive', 'res.asn']);

    const res = await draft.submit();
    expect(res.ok).toBe(true);
    expect(queued).toHaveLength(1);
    expect(queued[0]!.argv).toEqual(['blast_formatter', '-archive', 'res.asn']);
    // No archive of the source: the run directory is the files of the run, and the engine opens -archive there.
    expect(queued[0]!.directory.map((entry) => entry.name)).toEqual(['res.asn']);
  });

  it('checks the argv while the engine is busy, as WindowMasker does', async () => {
    const { draft, validateTool } = setup({ busy: true });
    draft.ensureLoaded();
    await waitDescribed(draft);
    draft.setArchivePaste('Blast4-archive ::= {}');
    draft.setExtra('-max_target_seqs');
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('invalid'));
    expect(validateTool).toHaveBeenCalled();
    draft.setExtra('');
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('ok'));
  });

  it('shows nothing to check before an archive is chosen, and the CLI\'s -rid refusal once -rid is typed', async () => {
    const { draft, validateTool } = setup();
    draft.ensureLoaded();
    await waitDescribed(draft);
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('idle'));
    expect(validateTool).not.toHaveBeenCalled();
    draft.setExtra('-rid ABCDEFGH01R');
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('invalid'));
    expect(validateTool.mock.calls.at(-1)![0]).toEqual(['blast_formatter', '-rid', 'ABCDEFGH01R']);
  });

  it('reports a quote left open in Additional options once', async () => {
    const { draft } = setup();
    draft.ensureLoaded();
    await waitDescribed(draft);
    draft.setArchivePaste('Blast4-archive ::= {}');
    draft.setExtra("-logfile 'a.log");
    await vi.waitFor(() => expect(draft.state.get().validation.state).toBe('invalid'));
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: "Additional options: a quote (') is not closed" });
  });
});
