// The settings file (line WPUB, S15B): what a file may hold, what is refused and in which words, and how an argv's words are
// read back into options. What the options do to the form: settings-plan.test.ts.
import { describe, expect, it } from 'vitest';
import {
  MAX_THREADS,
  readOptions,
  readSettings,
  SETTINGS_FORMAT,
  SETTINGS_MAX_BYTES,
  SETTINGS_SCHEMA,
  settingsFileName,
  settingsOfArgv,
  threadLimit,
  tooLarge,
  writeSettings,
} from '../../src/domain/settings-file';

const encode = (text: string) => new TextEncoder().encode(text);
const document = (fields: Record<string, unknown> = {}) =>
  encode(JSON.stringify({ format: SETTINGS_FORMAT, schema: SETTINGS_SCHEMA, program: 'blastn', options: [], threads: 'auto', ...fields }));
const refusal = (bytes: Uint8Array): string => {
  const read = readSettings(bytes);
  if (read.ok) throw new Error('the file was read');
  return read.message;
};

describe('settings files', () => {
  it('writes a readable JSON document and reads the same settings back', () => {
    const settings = { program: 'tblastn', options: ['-evalue', '1e-5', '-db_gencode', '11', '-sum_stats', 'テスト "x"'], threads: 4 } as const;
    const bytes = writeSettings(settings);
    const text = new TextDecoder().decode(bytes);
    expect(text.endsWith('}\n')).toBe(true);
    expect(JSON.parse(text)).toEqual({ format: 'LOSAT Web search settings', schema: 1, note: expect.stringContaining('not an NCBI BLAST+ file'), ...settings });
    expect(readSettings(bytes)).toEqual({ ok: true, settings });
    expect(settingsFileName('tblastn')).toBe('losat-settings-tblastn.json');
  });

  it('keeps a query from a file and a database of an argv, and leaves out the names of the FASTA inputs', () => {
    expect(settingsOfArgv('blastn', ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-task', 'blastn'], 'auto').options).toEqual(['-task', 'blastn']);
    expect(settingsOfArgv('blastn', ['blastn', '-query', 'q.fa', '-db', 'nt', '-task', 'blastn'], 2)).toEqual({
      program: 'blastn',
      options: ['-db', 'nt', '-task', 'blastn'],
      threads: 2,
    });
    expect(settingsOfArgv('psiblast', ['psiblast', '-in_pssm', 'p.asn', '-subject', 's.fa'], 'auto').options).toEqual(['-in_pssm', 'p.asn']);
    // Nothing is left out of the options themselves, whatever they are.
    expect(settingsOfArgv('blastn', ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-dust', '-query'], 'auto').options).toEqual(['-dust', '-query']);
  });

  it('writes no file that it would refuse to read', () => {
    expect(() => writeSettings({ program: 'blastn', options: ['-dust', 'x'.repeat(10_001)], threads: 'auto' })).toThrow(
      '"options" entry 2 has 10001 characters; an entry has at most 10000.',
    );
  });

  it('refuses a file that is too large, not UTF-8, or not a JSON object', () => {
    expect(refusal(new Uint8Array(SETTINGS_MAX_BYTES + 1))).toBe(tooLarge(1_048_577));
    expect(tooLarge(1_048_577)).toBe('It has 1048577 bytes; a settings file has at most 1048576 (1 MiB).');
    expect(refusal(new Uint8Array([0x7b, 0xff, 0x7d]))).toBe('It is not a LOSAT Web settings file: it is not UTF-8 text.');
    for (const text of ['', '{"format": ', '>q1\nACGT\n']) expect(refusal(encode(text))).toBe('It is not a LOSAT Web settings file: it is not JSON.');
    for (const text of ['[1, 2]', 'null', '3']) expect(refusal(encode(text))).toBe('It is not a LOSAT Web settings file: it is not a JSON object.');
  });

  it('refuses another format, a newer or a wrong schema, and unknown fields', () => {
    expect(refusal(document({ format: 'LOSAT Web session' }))).toBe(
      'It is not a LOSAT Web settings file: its "format" is "LOSAT Web session", not "LOSAT Web search settings".',
    );
    expect(refusal(document({ format: undefined }))).toBe('It is not a LOSAT Web settings file: its "format" is missing, not "LOSAT Web search settings".');
    // A newer file may have fields that this version does not know: it is said to be newer first.
    expect(refusal(document({ schema: 2, extra: true }))).toBe('A newer LOSAT Web saved it: its "schema" is 2, and this one reads 1.');
    for (const [schema, words] of [['1', '"1"'], [0, '0'], [1.5, '1.5'], [undefined, 'missing']] as const) {
      expect(refusal(document({ schema }))).toBe(`"schema" must be a whole number from 1 (it is ${words}).`);
    }
    expect(refusal(document({ query: 'q.fa' }))).toBe('It has a field that a settings file does not have: "query".');
    // A key that JSON.parse makes an own property, unlike an object literal.
    expect(refusal(encode(`{"format":"${SETTINGS_FORMAT}","schema":1,"__proto__":{},"program":"blastn","options":[],"threads":"auto"}`))).toBe(
      'It has a field that a settings file does not have: "__proto__".',
    );
    expect(refusal(document({ note: 3 }))).toBe('"note" must be a text (it is 3).');
    expect(readSettings(document({ note: undefined })).ok).toBe(true);
  });

  it('refuses a program that is not one of the search form', () => {
    const programs = '"program" must be one of blastn, blastp, blastx, psiblast, tblastn, tblastx';
    expect(refusal(document({ program: 'megablast' }))).toBe(`${programs} (it is "megablast").`);
    expect(refusal(document({ program: undefined }))).toBe(`${programs} (it is missing).`);
    expect(refusal(document({ program: 'constructor' }))).toBe(`${programs} (it is "constructor").`);
    // A long value is cut.
    expect(refusal(document({ program: 'x'.repeat(100) }))).toBe(`${programs} (it is "${'x'.repeat(56)}...).`);
  });

  it('refuses options that are not a bounded list of bounded texts', () => {
    expect(refusal(document({ options: '-evalue 1' }))).toBe('"options" must be a list of texts (it is "-evalue 1").');
    expect(refusal(document({ options: undefined }))).toBe('"options" must be a list of texts (it is missing).');
    expect(refusal(document({ options: Array(1001).fill('-lcase_masking') }))).toBe('"options" has 1001 entries; a settings file has at most 1000.');
    expect(readSettings(document({ options: Array(1000).fill('-lcase_masking') })).ok).toBe(true);
    expect(refusal(document({ options: ['-evalue', 10] }))).toBe('"options" entry 2 must be a text (it is 10).');
    expect(refusal(document({ options: ['-dust', 'x'.repeat(10_001)] }))).toBe('"options" entry 2 has 10001 characters; an entry has at most 10000.');
    expect(readSettings(document({ options: ['-dust', 'x'.repeat(10_000)] })).ok).toBe(true);
    expect(refusal(document({ options: ['-dust', 'no\0-out\0x'] }))).toBe('"options" entry 2 has a NUL character.');
  });

  it('refuses threads other than "auto" or a whole number that the form offers', () => {
    for (const threads of [0, MAX_THREADS + 1, 2.5, '4', 'Auto', null, undefined]) {
      expect(refusal(document({ threads }))).toMatch(/^"threads" must be "auto" or a whole number from 1 to 32 \(it is .+\)\.$/);
    }
    for (const threads of [1, MAX_THREADS]) expect(readSettings(document({ threads })).ok).toBe(true);
  });

  it('offers the threads of the processor, at most 32, and 4 where the browser does not say', () => {
    expect([8, 64, 1, undefined, Number.NaN].map(threadLimit)).toEqual([8, 32, 1, 4, 4]);
  });
});

describe('readOptions', () => {
  const grammar: Record<string, boolean> = { '-penalty': true, '-evalue': true, '-lcase_masking': false, '-dust': true };
  const read = (...words: string[]) => readOptions(words, (flag) => grammar[flag]);

  it('reads a value that starts with "-" after an option that takes one, options without a value, and "-option=value"', () => {
    expect(read('-penalty', '-3', '-lcase_masking', '-evalue', '-1e-5', '-dust=20 64 1')).toEqual([
      { flag: '-penalty', value: '-3', words: ['-penalty', '-3'] },
      { flag: '-lcase_masking', value: true, words: ['-lcase_masking'] },
      { flag: '-evalue', value: '-1e-5', words: ['-evalue', '-1e-5'] },
      { flag: '-dust', value: '20 64 1', words: ['-dust=20 64 1'] },
    ]);
  });

  it('gives an unknown option the next word unless it looks like an option', () => {
    expect(read('-foo', 'bar', '-baz', '-3', '-qux', '-lcase_masking', '-end').map(({ flag, value }) => [flag, value])).toEqual([
      ['-foo', 'bar'],
      ['-baz', '-3'],
      ['-qux', true],
      ['-lcase_masking', true],
      ['-end', true],
    ]);
  });

  it('keeps a word without an option, and an option whose value is missing, by themselves', () => {
    expect(read('10', '-lcase_masking', 'x', '-evalue')).toEqual([
      { flag: '', value: true, words: ['10'] },
      { flag: '-lcase_masking', value: true, words: ['-lcase_masking'] },
      { flag: '', value: true, words: ['x'] },
      { flag: '', value: true, words: ['-evalue'] },
    ]);
  });
});
