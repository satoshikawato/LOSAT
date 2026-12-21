// What a run's input holds of a FASTA text (domain/held-records.ts).
import { describe, expect, it } from 'vitest';
import { hasRow, recordsWithin } from '../../src/domain/held-records';

const bytes = (text: string) => new TextEncoder().encode(text);
const within = (input: string, ...texts: string[]) => recordsWithin(bytes(input), texts.map(bytes));

describe('recordsWithin', () => {
  const INPUT = '>a one\nACGT\nGG\n>b\nTTTT\n>c > d\nCC';

  it('finds whole records, alone or several in a row, wherever they are', () => {
    expect(within(INPUT, '>a one\nACGT\nGG\n', '>b\nTTTT', '>c > d\nCC\n\n', '>b\nTTTT\n>c > d\nCC', INPUT)).toEqual([true, true, true, true, true]);
  });

  it('does not take a part of a record, or records that are not in a row, for the record', () => {
    expect(within(INPUT, '>a one\nACGT\n', '>b\nTTT', '>a\nACGT\nGG', '> d\nCC', 'ACGT\nGG', '>a one\nACGT\nGG\n>c > d\nCC')).toEqual(Array(6).fill(false));
    expect(within(INPUT, `${INPUT}\n>e\nA`)).toEqual([false]);
  });

  it('finds a sequence without a defline where the input starts with it', () => {
    expect(within('ACGT\n>b\nTT\n', 'ACGT', 'TT', 'ACG')).toEqual([true, false, false]);
  });

  it('tells records with the same first line apart, and reads other line ends', () => {
    expect(within('>a\r\nAC\r\n\r\n>a\r\nGT\r\n', '>a\r\nGT', '>a\r\nAC\r\n', '>a\r\nTT', '>a\nAC')).toEqual([true, true, false, false]);
    expect(within('>a\rAC\r>b\rGT', '>a\rAC', '>b\rGT\r')).toEqual([true, true]);
  });

  it('has a text without letters in every input, and nothing else in an empty one', () => {
    expect(within('', '', '\n\n', '>a\nAC')).toEqual([true, true, false]);
  });

  it('takes one pass, however many records are looked for', () => {
    const records = Array.from({ length: 20_000 }, (_, i) => `>r${i} x\nACGT${i}\n`);
    const held = within(records.filter((_, i) => i % 2 === 0).join(''), ...records);
    expect(held.every((is, i) => is === (i % 2 === 0))).toBe(true);
  });
});

describe('hasRow', () => {
  it.each<[readonly number[], readonly number[], boolean]>([
    [[1, 2, 3], [2, 3], true],
    [[1, 2, 3], [1, 3], false],
    [[1, 1, 2, 1, 1, 1, 2, 1, 1, 2, 5], [1, 1, 2, 1, 1, 2, 5], true],
    [[1, 1, 1], [1, 1, 1, 1], false],
    [[], [], true],
    [[], [1], false],
  ])('%j has %j: %s', (numbers, row, held) => {
    expect(hasRow(numbers, row)).toBe(held);
  });

  it('does not take longer where many numbers are the same', () => {
    const same = (count: number) => new Array<number>(count).fill(150);
    expect(hasRow(same(300_000), [...same(150_000), 1])).toBe(false);
  });
});
