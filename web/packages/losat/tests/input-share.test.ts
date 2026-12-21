import { describe, expect, it } from 'vitest';
import { InputShare } from '../src/infra/reactor/input-share.ts';

const file = (name: string, size: number) => ({ name, file: new Blob([new Uint8Array(size)]) });

function shareOf(sizes: Record<string, number>, names: readonly string[]) {
  const told: number[] = [];
  const share = new InputShare(Object.entries(sizes).map(([name, size]) => file(name, size)), names, (percent) => told.push(percent));
  return { told, share };
}

describe('InputShare', () => {
  it('tells each whole percent of one file once, and 100 only with its last byte', () => {
    const { told, share } = shareOf({ 'a.fa': 1000 }, ['a.fa']);
    for (let at = 0; at < 1000; at += 4) share.took(0, at, at + 4);
    expect(told).toEqual(Array.from({ length: 101 }, (_, percent) => percent));
    const last = shareOf({ 'a.fa': 1000 }, ['a.fa']);
    last.share.took(0, 0, 999);
    expect(last.told).toEqual([99]);
    last.share.took(0, 999, 1000);
    expect(last.told).toEqual([99, 100]);
  });

  it('gives several files as one share, without the files that are no input', () => {
    const { told, share } = shareOf({ 'a.fa': 100, 'mask.asnb': 900, 'b.fa.gz': 300 }, ['a.fa', 'b.fa.gz']);
    share.took(1, 0, 900);
    expect(told).toEqual([]);
    share.took(0, 0, 100);
    share.took(2, 0, 150);
    share.took(2, 150, 300);
    // A file that the run made has a number past the list's.
    share.took(3, 0, 50);
    expect(told).toEqual([25, 62, 100]);
  });

  it('does not count bytes read again, nor fall', () => {
    const { told, share } = shareOf({ 'a.fa': 100 }, ['a.fa']);
    share.took(0, 0, 40);
    share.took(0, 0, 40);
    share.took(0, 20, 50);
    expect(told).toEqual([40, 50]);
  });

  it('does not count a read past a seek until the reads from the start reach it', () => {
    const { told, share } = shareOf({ 'a.fa': 100 }, ['a.fa']);
    share.took(0, 0, 10);
    share.took(0, 90, 100);
    expect(told).toEqual([10]);
    share.took(0, 10, 100);
    expect(told).toEqual([10, 100]);
  });

  it('tells nothing of an input of no bytes', () => {
    const { told, share } = shareOf({ 'a.fa': 0 }, ['a.fa']);
    share.took(0, 0, 0);
    expect(told).toEqual([]);
  });
});
