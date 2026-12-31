import { describe, expect, it } from 'vitest';
import { ARCHIVE_STREAM, CUSTOM_OUTPUT, OUTPUT_FORMATS } from 'losat/domain';
import {
  archiveFileName,
  archiveMediaType,
  customOutfmt,
  FORMAT_NAMES,
  formatFileName,
  inputFileName,
  formatMediaType,
  formatLabel,
  formatNumber,
  FORMATTER_FORMATS,
  isBinaryFormat,
  isBinaryOutput,
  movedColumn,
  outfmtChoices,
  outfmtOf,
  outfmtOption,
  outfmtValue,
  outfmtWords,
  outputFileName,
  outputMediaType,
  ownRunOutput,
  type OutfmtFields,
  type ProgramOutfmts,
  removedColumn,
  runOutputs,
  storedOutputOf,
  tickedTags,
} from '../../src/domain/output-format';
import DESCRIBE from '../../src/infra/fake/describe.json';

const argv = (...words: string[]) => ['blastn', '-query', 'q.fa', '-subject', 's.fa', ...words];
/** Some of the columns that the engine knows (its *describe* of a program, `ProgramOutfmts.fields`). */
const COLUMNS: OutfmtFields = [
  ['qseqid', 'query id'],
  ['sseqid', 'subject id'],
  ['evalue', 'evalue'],
  ['bitscore', 'bit score'],
];

// The output of the argv's own -outfmt (WA2-OP-03, Owner 2026-11-05), read as the adapter reads it
// (`run::parse_run`, web/adapter/src/run.rs: the same values in `outfmt_is_read_as_on_the_command_line`).
describe('customOutfmt', () => {
  it.each(['0', '6', '7', ' 7 ', '0 qseqid', '+6'])('adds no output for -outfmt %j', (value) => {
    expect(customOutfmt(argv('-outfmt', value))).toBeUndefined();
    expect(runOutputs(argv('-outfmt', value))).toEqual(OUTPUT_FORMATS);
  });

  it.each([
    '6 qseqid sseqid pident',
    '7 std qcovs',
    '6 std',
    '6 delim=,',
    ' 6 -qseqid ',
    '+7 sseqid',
    '06 qseqid',
    // Every other format (W11), with or without words.
    '5',
    ' 11 ',
    '+010',
    '10 qseqid',
    '20 delim=| std',
    '17 SQ',
    '5 qseqid',
  ])(
    'adds an output for -outfmt %j, without the white space around it',
    (value) => {
      expect(customOutfmt(argv('-outfmt', value))).toBe(value.trim());
      expect(customOutfmt(argv(`-outfmt=${value}`))).toBe(value.trim());
      expect(runOutputs(argv('-outfmt', value))).toEqual([0, 6, 7, CUSTOM_OUTPUT]);
    },
  );

  it('adds none without -outfmt, and for the values that are not numbers', () => {
    expect(customOutfmt(argv())).toBeUndefined();
    expect(customOutfmt(argv('-outfmt', '6\tqseqid'))).toBeUndefined();
    expect(customOutfmt(argv('-outfmt', 'abc'))).toBeUndefined();
    expect(customOutfmt(argv('-evalue', '1'))).toBeUndefined();
  });

  it('reads the format number as NCBI does', () => {
    expect(['5', ' +05 ', '10 qseqid', '0', '6\tqseqid', 'x', ''].map(formatNumber)).toEqual([5, 5, 10, 0, undefined, undefined, undefined]);
  });

  it('reads -outfmt where the argv gives it, in either form', () => {
    expect(outfmtOption(argv('-evalue', '1', '-outfmt', '7 std'))).toEqual({ at: 7, words: 2, value: '7 std' });
    expect(outfmtOption(argv('-outfmt=6 delim== qseqid'))).toEqual({ at: 5, words: 1, value: '6 delim== qseqid' });
    expect(outfmtOption(argv('-outfmt'))).toBeUndefined();
  });

  it('gives the -outfmt value of each output', () => {
    const custom = argv('-outfmt', '7 std qcovs');
    expect(OUTPUT_FORMATS.map((format) => outfmtOf(custom, format))).toEqual(['0', '6', '7']);
    expect(outfmtOf(custom, CUSTOM_OUTPUT)).toBe('7 std qcovs');
  });
});

describe('outputFileName', () => {
  const run = { number: 3, program: 'blastn', task: 'megablast', queuedAt: 1_762_255_000_000 };

  it("names the output of the argv's -outfmt after its format, as BLAST+'s custom format", () => {
    expect(outputFileName({ ...run, argv: argv() }, 6)).toBe('losat-run3-blastn-megablast-20251104T111640Z.outfmt6.txt');
    expect(outputFileName({ ...run, argv: argv('-outfmt', '6 qseqid') }, CUSTOM_OUTPUT)).toBe(
      'losat-run3-blastn-megablast-20251104T111640Z.outfmt6-custom.txt',
    );
    expect(outputFileName({ ...run, argv: argv('-outfmt', '+07 std qcovs') }, CUSTOM_OUTPUT)).toBe(
      'losat-run3-blastn-megablast-20251104T111640Z.outfmt7-custom.txt',
    );
    expect(outputFileName({ ...run, argv: argv('-outfmt', '7 std') }, 7)).toBe('losat-run3-blastn-megablast-20251104T111640Z.outfmt7.txt');
  });

  // WUX-3 design §5.3 (reviews r2 L-new-1, r4 L-r4-2): the archive of a run has one name and one media type, made from the
  // run's snapshot; the output of an own -outfmt 11 is the run's archive, and takes them.
  it('names the archive of a run once, and the output of an own -outfmt 11 by that name', () => {
    expect(archiveFileName(run)).toBe('losat-run3-blastn-megablast-20251104T111640Z.outfmt11.asn');
    expect(archiveMediaType()).toBe('text/plain');
    for (const value of ['11', ' 11 ', '+011', '11 qseqid']) {
      const own = argv('-outfmt', value);
      expect(outputFileName({ ...run, argv: own }, CUSTOM_OUTPUT), value).toBe(archiveFileName(run));
      expect(outputMediaType(own, CUSTOM_OUTPUT), value).toBe(archiveMediaType());
    }
    // A program without tasks, and a run queued while the engine could not give its task: no task in the name.
    expect(archiveFileName({ number: 3, program: 'tblastx', queuedAt: run.queuedAt })).toBe('losat-run3-tblastx-20251104T111640Z.outfmt11.asn');
  });

  // The program and the task of a run with a search strategy file are the file's, which nothing tells when the run's inputs are named.
  it('names every file of a run with a search strategy file after the strategy, not after the program of its command', () => {
    const strategy = { ...run, strategy: { name: 's.asn', fileName: 'my.ss' } };
    const start = 'losat-run3-search-strategy-20251104T111640Z';
    expect(inputFileName(strategy, 'query')).toBe(`${start}.query.fa`);
    expect(outputFileName({ ...strategy, argv: argv() }, 6)).toBe(`${start}.outfmt6.txt`);
    expect(formatFileName(strategy, '5')).toBe(`${start}.outfmt5.xml`);
    expect(archiveFileName(strategy)).toBe(`${start}.outfmt11.asn`);
  });

  // W11: each format's extension (NCBI's Web BLAST downloads), "-custom" where words follow the number.
  it.each([
    ['5', 'outfmt5.xml', 'application/xml'],
    ['8', 'outfmt8.asn', 'text/plain'],
    ['9', 'outfmt9.asnb', 'application/octet-stream'],
    ['10', 'outfmt10.csv', 'text/csv'],
    ['10 qseqid sseqid', 'outfmt10-custom.csv', 'text/csv'],
    ['11', 'outfmt11.asn', 'text/plain'],
    ['12', 'outfmt12.json', 'application/json'],
    ['13', 'outfmt13.zip', 'application/zip'],
    ['14', 'outfmt14.zip', 'application/zip'],
    ['15', 'outfmt15.json', 'application/json'],
    ['16', 'outfmt16.xml', 'application/xml'],
    ['17', 'outfmt17.sam', 'text/plain'],
    ['17 SQ', 'outfmt17-custom.sam', 'text/plain'],
    ['+020', 'outfmt20.csv', 'text/csv'],
    // Words that the format ignores (NCBI clears them) configure nothing.
    ['5 qseqid', 'outfmt5.xml', 'application/xml'],
  ])('names the output of -outfmt %j …%s (%s)', (value, name, type) => {
    const custom = argv('-outfmt', value);
    expect(outputFileName({ ...run, argv: custom }, CUSTOM_OUTPUT)).toBe(`losat-run3-blastn-megablast-20251104T111640Z.${name}`);
    expect(outputMediaType(custom, CUSTOM_OUTPUT)).toBe(type);
    // A format made from the run's archive (WUX-3 W5) has the name and type of the same format stored.
    expect(formatFileName(run, value)).toBe(`losat-run3-blastn-megablast-20251104T111640Z.${name}`);
    expect(formatMediaType(value)).toBe(type);
    expect(outputMediaType(custom, 0)).toBe('text/plain');
    expect(isBinaryOutput(custom, CUSTOM_OUTPUT)).toBe(['9', '13', '14'].includes(value));
    expect(isBinaryOutput(custom, 6)).toBe(false);
  });
});

// WUX-3 design §5.3: which -outfmt values a run keeps (its own -outfmt, 0, 6 and 7 as every run writes them, 11 = its
// archive), and which blast_formatter makes from the archive (undefined).
describe('storedOutputOf', () => {
  it('keeps 0, 6 and 7 without words, and 11 as the archive; every other value is made', () => {
    for (const [value, stored] of [['0', 0], ['6', 6], ['7', 7], [' 6 ', 6], ['+07', 7], ['6\t', 6]] as const) {
      expect(storedOutputOf(argv(), value), value).toBe(stored);
    }
    expect(storedOutputOf(argv(), '11')).toBe(ARCHIVE_STREAM);
    expect(storedOutputOf(argv('-outfmt', '6'), ' 11 ')).toBe(ARCHIVE_STREAM);
    for (const value of ['5', '6 qseqid', '7 std', '10', '13', 'x', '', ' ']) {
      expect(storedOutputOf(argv(), value), value).toBeUndefined();
    }
  });

  it("serves the argv's own -outfmt value as its own output, also its own 11", () => {
    const own = argv('-outfmt', '6 qseqid sseqid');
    for (const value of ['6 qseqid sseqid', ' 6 qseqid sseqid ']) expect(storedOutputOf(own, value), value).toBe(CUSTOM_OUTPUT);
    expect(storedOutputOf(own, '6')).toBe(6);
    expect(storedOutputOf(own, '6 qseqid')).toBeUndefined();
    expect(storedOutputOf(own, '11')).toBe(ARCHIVE_STREAM);
    expect(storedOutputOf(argv('-outfmt=5'), '5')).toBe(CUSTOM_OUTPUT);
    expect(storedOutputOf(argv('-outfmt', '11'), '11')).toBe(CUSTOM_OUTPUT);
    expect(storedOutputOf(argv('-outfmt', '+011'), '11')).toBe(CUSTOM_OUTPUT);
    // A plain 6 of the argv is the 6 that every run writes.
    expect(storedOutputOf(argv('-outfmt', '6'), '6')).toBe(6);
  });

  // PR #2072 review round 3: the run's own value and the value chosen are compared as the engine reads them (`outfmtWords`).
  it.each([
    ['17  SR SQ', '17 SR SQ'],
    ['6  qseqid sseqid', '6 qseqid sseqid'],
    [' 6 delim=;  qseqid  sseqid', '6 delim=; qseqid sseqid'],
    ['6 delimiter=; qseqid', '6 delim=; qseqid'],
    ['+06 qseqid', '6 qseqid'],
    ['17 SR XX', '17 SR'],
    // The engine wrote the format alone: its own output is that format.
    ['5 qseqid', '5'],
    ['6 qseqid\tsseqid', '6'],
    ['17 XX', '17'],
    // A word that holds `=` or starts with `delim` names no column, the list read or not (PR #2072 review round 4, R4-2).
    ['6  delim=, qseqid', '6 qseqid'],
    ['6 qseqid delimx a=b', '6 qseqid'],
  ])('serves its own value %j for %j, which the engine reads the same', (own, value) => {
    expect(storedOutputOf(argv('-outfmt', own), value)).toBe(CUSTOM_OUTPUT);
  });

  // PR #2072 review round 3, D-41-2: once the engine's columns are read, a word that names none is no column (NCBI 2.17.0
  // writes `6 qseqid foo` as `6 qseqid`): the own value is served for the value without it; until then, as written.
  it('serves its own value for the value that the engine reads the same with the columns that it knows', () => {
    expect(storedOutputOf(argv('-outfmt', '6 qseqid foo'), '6 qseqid', COLUMNS)).toBe(CUSTOM_OUTPUT);
    expect(storedOutputOf(argv('-outfmt', '6 qseqid foo'), '6 qseqid')).toBeUndefined();
    expect(storedOutputOf(argv('-outfmt', '10 delim=; foo qseqid'), '10 delim=; qseqid', COLUMNS)).toBe(CUSTOM_OUTPUT);
    expect(storedOutputOf(argv('-outfmt', '6 foo'), '6', COLUMNS)).toBe(CUSTOM_OUTPUT);
    expect(storedOutputOf(argv('-outfmt', '6 foo'), '6')).toBe(6);
    // Another value is read alike: a 6 whose words name no column is the 6 that every run writes.
    expect(storedOutputOf(argv('-outfmt', '6 qseqid'), '6 foo', COLUMNS)).toBe(6);
    expect(storedOutputOf(argv('-outfmt', '6 qseqid'), '6 foo')).toBeUndefined();
    expect(storedOutputOf(argv('-outfmt', '6 qseqid foo'), '6 sseqid', COLUMNS)).toBeUndefined();
  });

  it('makes a value that the engine reads otherwise than the own value', () => {
    // A delimiter after an empty word is a word (the engine writes tabs); the columns' order; a tag less.
    expect(storedOutputOf(argv('-outfmt', '6  delim=, qseqid'), '6 delim=, qseqid')).toBeUndefined();
    expect(storedOutputOf(argv('-outfmt', '6 qseqid sseqid'), '6 sseqid qseqid')).toBeUndefined();
    expect(storedOutputOf(argv('-outfmt', '17 SR SQ'), '17 SR')).toBeUndefined();
    expect(storedOutputOf(argv('-outfmt', '17 SR SQ'), '17')).toBeUndefined();
  });
});

describe('FORMAT_NAMES', () => {
  it("has BLAST+'s name of every format that a run writes", () => {
    for (const number of [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20]) expect(FORMAT_NAMES[number]).toBeTruthy();
    expect(FORMAT_NAMES[20]).toBe('Comma-separated values with header lines');
  });
});

describe('outfmtOption', () => {
  it('reads the names of the inputs as values', () => {
    expect(outfmtOption(['blastn', '-query', '-outfmt=7 x.fa', '-subject', 's.fa'])).toBeUndefined();
    expect(customOutfmt(['blastn', '-query', 'q.fa', '-subject', '-outfmt=6 x.fa'])).toBeUndefined();
  });
});

describe('ownRunOutput', () => {
  it('returns the run own output format for Run details', () => {
    expect(ownRunOutput(argv())).toBe(0);
    expect(ownRunOutput(argv('-evalue', '1e-5'))).toBe(0);
    expect(ownRunOutput(argv('-outfmt', '0'))).toBe(0);
    expect(ownRunOutput(argv('-outfmt', '0 qseqid'))).toBe(0);
    expect(ownRunOutput(argv('-outfmt', '6'))).toBe(6);
    expect(ownRunOutput(argv('-outfmt=6'))).toBe(6);
    expect(ownRunOutput(argv('-outfmt', ' 7 '))).toBe(7);
    expect(ownRunOutput(argv('-outfmt', '+6'))).toBe(6);
    expect(ownRunOutput(argv('-outfmt', '6 qseqid sseqid'))).toBe(CUSTOM_OUTPUT);
    expect(ownRunOutput(argv('-outfmt', '5'))).toBe(CUSTOM_OUTPUT);
    expect(ownRunOutput(argv('-outfmt=11'))).toBe(CUSTOM_OUTPUT);
    expect(ownRunOutput(argv('-outfmt', 'abc'))).toBe(0);
  });
});

// WUX-3 design §5.4: the formats that the Outputs and "Download All" offer, by BLAST+'s names, and the words of a value that
// the Outputs choose (columns, delimiter, SAM's tags).
describe('the formats made from a run', () => {
  it("are the program's, as the engine's describe gives them (13 and 14 among them, SAM for BLASTN alone), each named", () => {
    const described = DESCRIBE as unknown as Readonly<Record<string, ProgramOutfmts>>;
    const blastn = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20];
    expect(described['blastn']!.outfmts).toEqual(blastn);
    for (const program of ['blastp', 'blastx', 'tblastn', 'tblastx', 'psiblast']) {
      expect(described[program]!.outfmts, program).toEqual(blastn.filter((number) => number !== 17));
    }
    for (const program of Object.keys(described)) for (const number of described[program]!.outfmts) expect(FORMAT_NAMES[number], `${program} ${number}`).toBeTruthy();
    // Format Archive's -outfmt, which writes to the standard output, offers blast_formatter's list without 13 and 14.
    expect(FORMATTER_FORMATS).toEqual(blastn.filter((number) => number !== 13 && number !== 14));
  });

  it("are named by the value without NCBI's white space, then BLAST+'s name of the format", () => {
    expect(formatLabel('0')).toBe('0 — Pairwise');
    expect(formatLabel('11')).toBe('11 — BLAST archive (ASN.1)');
    expect(formatLabel(' 6 qseqid sseqid ')).toBe('6 qseqid sseqid — Tabular');
    expect(formatLabel('17 SQ')).toBe('17 SQ — Sequence Alignment/Map (SAM)');
  });

  it('are binary for 9 (and the ZIP of 13 and 14), stored or made', () => {
    expect(['9', '9 qseqid', '13', '14'].map(isBinaryFormat)).toEqual([true, true, true, true]);
    expect(['0', '5', '6 qseqid', '11', '17'].map(isBinaryFormat)).toEqual([false, false, false, false, false]);
  });
});

describe('outfmtWords and outfmtValue', () => {
  it('choose columns for 6, 7, 10 and 20, a delimiter for 6, 7 and 10, tags for 17, nothing for the others', () => {
    expect(outfmtChoices(6)).toEqual({ columns: true, delimiter: true, tags: false });
    expect(outfmtChoices(10)).toEqual({ columns: true, delimiter: true, tags: false });
    expect(outfmtChoices(20)).toEqual({ columns: true, delimiter: false, tags: false });
    expect(outfmtChoices(17)).toEqual({ columns: false, delimiter: false, tags: true });
    expect(outfmtChoices(5)).toEqual({ columns: false, delimiter: false, tags: false });
  });

  it('split a value into its number, its delim= token, its columns or SAM tags', () => {
    expect(outfmtWords('6')).toEqual({ number: 6, delimiter: '', columns: [], tags: [] });
    expect(outfmtWords(' 6  qseqid sseqid ')).toEqual({ number: 6, delimiter: '', columns: ['qseqid', 'sseqid'], tags: [] });
    expect(outfmtWords('10 delim=@ qacc sacc score')).toEqual({ number: 10, delimiter: '@', columns: ['qacc', 'sacc', 'score'], tags: [] });
    expect(outfmtWords('17 SQ SR')).toEqual({ number: 17, delimiter: '', columns: [], tags: ['SQ', 'SR'] });
    expect(outfmtWords('qseqid')).toBeUndefined();
  });

  // PR #2072 review round 3: the words as the engine reads them (LOSAT/src/blastinput/app.rs `parse_formatting_string`, then
  // report/tabular.rs `parse_fields` and report/sam.rs `SamSpec`), so that the Columns, Delimiter and Tags show what the
  // search wrote: the words split at ' ' alone, `delim` only right after the number's space.
  const read = (number: number, delimiter: string, columns: string[], tags: string[] = []) => ({ number, delimiter, columns, tags });
  it.each([
    // An empty word names nothing; a `delim=` token after it is not the delimiter (the engine writes tabs), only a word
    // that names no column: no column's name holds `=` or starts with `delim` (PR #2072 review round 4, R4-2).
    ['6  qseqid sseqid', read(6, '', ['qseqid', 'sseqid'])],
    ['6  delim=, qseqid sseqid', read(6, '', ['qseqid', 'sseqid'])],
    ['6 qseqid delim=; delimx sseqid a=b -delim=,', read(6, '', ['qseqid', 'sseqid'])],
    ['6 delim=, qseqid delim=; sseqid', read(6, ',', ['qseqid', 'sseqid'])],
    // A word with a tab in it names no column or tag: the engine writes std, and reads no tag.
    ['6 qseqid\tsseqid', read(6, '', [])],
    [' 6  qseqid\tsseqid ', read(6, '', [])],
    ['6 qseqid\tsseqid evalue', read(6, '', ['evalue'])],
    ['17 SR\tSQ', read(17, '', [], [])],
    // The delimiter's token: the first word after the number's space that starts with `delim`, taken out wherever it is;
    // one without `=` (which the engine refuses) stays a word.
    ['6 delimiter=; qseqid', read(6, ';', ['qseqid'])],
    ['6 delim=, qseqid delim=,', read(6, ',', ['qseqid'])],
    ['6 delim=;  qseqid  sseqid ', read(6, ';', ['qseqid', 'sseqid'])],
    ['6 delim qseqid', read(6, '', ['delim', 'qseqid'])],
    // SAM reads no delimiter, a tag once and no other word; the formats that are not configured read no words.
    ['17 delim=, SR', read(17, '', [], ['SR'])],
    ['17 SR SR SQ', read(17, '', [], ['SR', 'SQ'])],
    ['17 SQ XX SR', read(17, '', [], ['SQ', 'SR'])],
    ['5 qseqid', read(5, '', [])],
  ])('read %j as the engine does', (value, words) => {
    expect(outfmtWords(value)).toEqual(words);
  });

  // PR #2072 review round 3, D-41-2: with the names of the columns that the engine knows, a word that names none is no
  // column, as the engine writes none (report/tabular.rs `parse_fields`; NCBI 2.17.0 writes `6 qseqid foo` as `6 qseqid`
  // and says nothing); `std` and a column taken out (`-evalue`) name columns. Until the list is read, the words stay.
  it.each([
    ['6 qseqid foo', read(6, '', ['qseqid']), read(6, '', ['qseqid', 'foo'])],
    ['6 foo', read(6, '', []), read(6, '', ['foo'])],
    ['6 std -evalue -foo -std --evalue -', read(6, '', ['std', '-evalue']), read(6, '', ['std', '-evalue', '-foo', '-std', '--evalue', '-'])],
    ['6  delim=, qseqid sseqid', read(6, '', ['qseqid', 'sseqid']), read(6, '', ['qseqid', 'sseqid'])],
    ['10 delim=; qseqid Qseqid sseqid', read(10, ';', ['qseqid', 'sseqid']), read(10, ';', ['qseqid', 'Qseqid', 'sseqid'])],
    ['20 qseqid foo', read(20, '', ['qseqid']), read(20, '', ['qseqid', 'foo'])],
    ['17 SR foo', read(17, '', [], ['SR']), read(17, '', [], ['SR'])],
  ])('read %j with the columns that the engine knows', (value, known, unread) => {
    expect(outfmtWords(value, COLUMNS)).toEqual(known);
    expect(outfmtWords(value)).toEqual(unread);
  });

  // The Outputs show the words of the value that the words chosen make, read again (OutputsView's `words`). A `delim=` word
  // of an own `6  delim=, qseqid sseqid` (after an empty word) is no column, before the list is read too, so that no edit
  // puts it first and makes it the delimiter of the value made (PR #2072 review round 4, R4-2).
  it('read the value of chosen words as the engine reads it', () => {
    const own = outfmtWords('6  delim=, qseqid sseqid')!;
    expect(own.columns).toEqual(['qseqid', 'sseqid']);
    const edited = outfmtValue({ ...own, columns: removedColumn(own.columns, 1) });
    expect(edited).toBe('6 qseqid');
    expect(outfmtWords(edited!)).toEqual(read(6, '', ['qseqid']));
    expect(outfmtValue({ ...own, columns: removedColumn(own.columns, 0) })).toBe('6 sseqid');
  });

  it.each(['0', '6', '7 qseqid sseqid', '10 delim=@ qacc sacc score', '6 delim=; std', '20 qseqid evalue', '17 SQ SR', '17', '5'])(
    'give back %j',
    (value) => {
      expect(outfmtValue(outfmtWords(value)!)).toBe(value);
    },
  );

  it('make the value of words chosen: the number, then delim= and the columns, or the tags', () => {
    expect(outfmtValue({ number: 6, delimiter: ',', columns: ['qseqid', 'evalue'], tags: [] })).toBe('6 delim=, qseqid evalue');
    expect(outfmtValue({ number: 7, delimiter: '', columns: [], tags: [] })).toBe('7');
    expect(outfmtValue({ number: 17, delimiter: '', columns: [], tags: ['SR'] })).toBe('17 SR');
  });

  // The Outputs' Delimiter box showed `,` for a typed `, foo`, and the command had foo as a column: `6 delim=, foo`.
  it.each([
    ['holds a space', ', foo'],
    ['names a column after a space', ', qseqid'],
    ['is a space', ' '],
    ['ends in a space', ', '],
  ])('make no value with a delimiter that %s, which would end there', (_, delimiter) => {
    for (const number of [6, 7, 10]) {
      for (const columns of [[], ['qseqid', 'evalue']]) expect(outfmtValue({ number, delimiter, columns, tags: [] })).toBeUndefined();
    }
  });

  it.each([',', '=', 'delim=', 'std', '<>', "it's", '\u3000', '\t', ',\t'])('make a value that holds the delimiter %j, with columns and without', (delimiter) => {
    for (const columns of [[], ['qseqid', 'evalue']]) {
      const read = outfmtWords(outfmtValue({ number: 10, delimiter, columns, tags: [] })!, COLUMNS)!;
      expect(read.delimiter).toBe(delimiter);
      expect(read.columns.filter((column) => column !== 'std')).toEqual(columns);
    }
  });

  it("name the format's own columns after a delimiter that ends in a tab: at the value's end it would be dropped", () => {
    expect(outfmtValue({ number: 10, delimiter: '\t', columns: [], tags: [] })).toBe('10 delim=\t std');
  });
});

describe('movedColumn and removedColumn', () => {
  // PR #2072 review round 3: an own value with repeated spaces is served again after a column is moved and moved back.
  it.each(['6  qseqid sseqid', '7 qseqid  sseqid evalue', '6 delim=,  qseqid sseqid'])('serve the own value %j again after a move and back', (own) => {
    const words = outfmtWords(own)!;
    const back = movedColumn(movedColumn(words.columns, 0, 1), 1, -1);
    expect(back).toEqual(words.columns);
    expect(storedOutputOf(argv('-outfmt', own), outfmtValue({ ...words, columns: back })!)).toBe(CUSTOM_OUTPUT);
  });

  // D-41-2: an own value with a word that names no column is served again after a move and back, once the columns are read.
  it('serve an own value with a word that names no column again after a move and back', () => {
    const own = '6 qseqid foo sseqid';
    const words = outfmtWords(own, COLUMNS)!;
    expect(words.columns).toEqual(['qseqid', 'sseqid']);
    const back = outfmtValue({ ...words, columns: movedColumn(movedColumn(words.columns, 0, 1), 1, -1) });
    expect(back).toBe('6 qseqid sseqid');
    expect(storedOutputOf(argv('-outfmt', own), back!, COLUMNS)).toBe(CUSTOM_OUTPUT);
  });

  it('move a column one place up or down, and leave the columns where it cannot move', () => {
    const columns = ['qseqid', 'sseqid', 'evalue'];
    expect(movedColumn(columns, 1, -1)).toEqual(['sseqid', 'qseqid', 'evalue']);
    expect(movedColumn(columns, 1, 1)).toEqual(['qseqid', 'evalue', 'sseqid']);
    expect(movedColumn(columns, 0, -1)).toBe(columns);
    expect(movedColumn(columns, 2, 1)).toBe(columns);
    expect(columns).toEqual(['qseqid', 'sseqid', 'evalue']);
  });

  it('remove the column at its place: of a column named twice, the other stays', () => {
    expect(removedColumn(['qseqid', 'sseqid', 'qseqid'], 2)).toEqual(['qseqid', 'sseqid']);
    expect(removedColumn(['qseqid', 'sseqid', 'qseqid'], 0)).toEqual(['sseqid', 'qseqid']);
    expect(movedColumn(['qseqid', 'sseqid', 'qseqid'], 0, 1)).toEqual(['sseqid', 'qseqid', 'qseqid']);
  });
});

// The Tags of 17 in the Outputs (OutputsView's toggleTag); PR #2072 review round 1 B L3 and round 2 L3.
describe('tickedTags', () => {
  it.each(['17 SR SQ', '17 SQ SR'])('give a run its own value %s again when one of its tags is unticked and ticked again', (own) => {
    const words = outfmtWords(own)!;
    for (const name of words.tags) {
      const unticked = tickedTags(words.tags, name, false, words.tags);
      expect(unticked).toEqual(words.tags.filter((tag) => tag !== name));
      const value = outfmtValue({ ...words, tags: tickedTags(unticked, name, true, words.tags) });
      // The run's own output, served as written (one step on the Command: line), not one made by blast_formatter.
      expect(value).toBe(own);
      expect(storedOutputOf(argv('-outfmt', own), value!)).toBe(CUSTOM_OUTPUT);
    }
  });

  // PR #2072 review round 3: an own value with repeated spaces is served again after an edit and back, and a repeated tag
  // of the own value is read once (the engine reads SR and SQ as flags, report/sam.rs `SamSpec`).
  it.each(['17  SR SQ', ' 17 SQ  SR ', '17 SR SR SQ'])('serve the own value %j again when a tag is unticked and ticked again', (own) => {
    const words = outfmtWords(own)!;
    for (const name of words.tags) {
      const value = outfmtValue({ ...words, tags: tickedTags(tickedTags(words.tags, name, false, words.tags), name, true, words.tags) });
      expect(storedOutputOf(argv('-outfmt', own), value!), `${own}: ${name}`).toBe(CUSTOM_OUTPUT);
    }
  });

  it('read a tag that the own value repeats once', () => {
    const own = outfmtWords('17 SR SR SQ')!.tags;
    expect(outfmtValue({ number: 17, delimiter: '', columns: [], tags: tickedTags([], 'SR', true, own) })).toBe('17 SR');
    expect(tickedTags(['SQ'], 'SR', true, own)).toEqual(['SR', 'SQ']);
  });

  it('put a tag that the run did not ask for after its own, in the order ticked', () => {
    expect(tickedTags(tickedTags([], 'SR', true, []), 'SQ', true, [])).toEqual(['SR', 'SQ']);
    expect(tickedTags(tickedTags([], 'SQ', true, []), 'SR', true, [])).toEqual(['SQ', 'SR']);
    expect(tickedTags(['SR'], 'SQ', true, ['SR'])).toEqual(['SR', 'SQ']);
    expect(tickedTags([], 'SQ', true, ['SR'])).toEqual(['SQ']);
    expect(tickedTags(['SQ'], 'SR', true, ['SR'])).toEqual(['SR', 'SQ']);
    expect(tickedTags(['SR', 'SQ'], 'SR', true, ['SR'])).toEqual(['SR', 'SQ']);
    expect(tickedTags(['SR', 'SQ'], 'SQ', false, ['SR'])).toEqual(['SR']);
  });
});
