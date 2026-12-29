// A check on an engine that served others before (check-worker.ts) answers as on a new one: the records with their IDs and
// lengths, the refusals, the reader's errors. On the serial reactor of LOSAT_WEB_REACTORS.
import { existsSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';
import type { FastaReader } from '../src/domain/dataset.ts';
import type { ReactorAbi } from '../src/infra/reactor/abi.ts';
import { ReactorInputChecker } from '../src/infra/reactor/checker.ts';
import { instantiateSerial } from '../src/infra/reactor/instance.ts';
import type { InputSource } from '../src/ports/input-check.ts';

const REACTORS = process.env['LOSAT_WEB_REACTORS'];
const SERIAL = REACTORS === undefined ? undefined : join(REACTORS, 'losat-web-serial.wasm');

const TEXTS = [
  '',
  '\n',
  ' \n\t\n',
  '>a\nACGT\n>b\nACGT\n',
  '>a\nACGT\n>b\nACLGT\n',
  '>a\r\nACGT\r\nAC\r\n>b\r\nGG',
  '>a\rACGT\r>b\rGG\r',
  '>a\nAC\r\nGT\rAA\n\n\n>b\n\nTT\n',
  '>p\nMK-LV\n',
  '>p\nMK\n>?10\nMK\n',
  'MKLV\nMKLV\n',
  'ACGTNNRYK\n',
  'AB123456\nACGT\n',
  '2HHB\nMKLV\n',
  'NC_000001\n',
  '12345\n',
  '>\nACGT\n>\nACGT\n',
  '>a\n>b\nACGT\n>c\n',
  '>a\nACGT\n>a\nACGT\n',
  '>gi|129295|sp|P01013.1|OVALX_CHICK one\nQIKDLL\n>lcl|x two\u0001gi|5 three\nMK*\n',
  '>gnl|BL_ORD_ID|3 x\nACGT\n>ref|\nACGT\n>gb|A|B|C|D\nACGT\n',
  `>${'long'.repeat(400)} title\nACGT\n`,
  '>é ü\nACGT\n',
  '>a\nAC!GT\n',
  '>a\nAC GT 12\n; a comment\nGG\n',
  '>a\nacgtNNNNacgt\n>b\nJUOZBX\n',
  Array.from({ length: 5_000 }, (_, i) => `>r${i} read ${i}\n${'ACGTTGCA'.repeat(10)}\n`).join(''),
  `>large\n${`${'ACGTTGCA'.repeat(10)}\n`.repeat(120_000)}`,
];

const PROGRAMS = ['blastn', 'blastp', 'blastx', 'tblastn', 'tblastx', 'psiblast'] as const;
const READERS: readonly FastaReader[] = PROGRAMS.flatMap((program) =>
  (['query', 'subject'] as const).flatMap((role) =>
    [true, false].flatMap((dataLoaders) => [false, true].map((parseDeflines) => ({ program, role, dataLoaders, parseDeflines }))),
  ),
);

/** `text` as a source whose reads fail from the byte `until` on. */
function sourceOf(text: string, until = Infinity): InputSource {
  const bytes = new TextEncoder().encode(text);
  return {
    size: bytes.length,
    read(offset, into) {
      if (offset + into.length > until) throw new Error('the file is gone');
      into.set(bytes.subarray(offset, offset + into.length));
    },
  };
}

describe.skipIf(SERIAL === undefined || !existsSync(SERIAL))('a check on an engine that served others', () => {
  const module = SERIAL === undefined || !existsSync(SERIAL) ? undefined : new WebAssembly.Module(readFileSync(SERIAL));
  const open = async () => (await instantiateSerial(module!)).abi;
  const check = (abi: ReactorAbi, reader: FastaReader, input: InputSource) =>
    new ReactorInputChecker(async () => abi).check(reader, input).catch((error: unknown) => ({ error: String(error) }));

  it('answers as on a new engine, after every input and after a read that failed', async () => {
    const used = await open();
    const kinds = { ok: 0, refused: 0, readerError: 0 };
    for (const reader of READERS) {
      for (const [i, text] of TEXTS.entries()) {
        const fresh = await check(await open(), reader, sourceOf(text));
        const what = `${JSON.stringify(reader)} of ${text.slice(0, 40)}`;
        // After the text before it, and after itself.
        expect(await check(used, reader, sourceOf(text)), what).toEqual(fresh);
        if (i % 5 === 0 && text !== '') expect(await check(used, reader, sourceOf(text, 0)), what).toEqual({ error: 'Error: the file is gone' });
        expect(await check(used, reader, sourceOf(text)), what).toEqual(fresh);
        if (!('ok' in fresh)) throw new Error(`${what}: ${fresh.error}`);
        if (!fresh.ok) kinds.refused++;
        else if (fresh.readerError !== undefined) kinds.readerError++;
        else kinds.ok++;
      }
    }
    // Each kind of answer came.
    expect(Math.min(kinds.ok, kinds.refused, kinds.readerError)).toBeGreaterThan(0);
  }, 120_000);

  it('grows no memory with small inputs, and with a large one no more than once', async () => {
    const abi = await open();
    const opened = abi.memoryBytes();
    for (const text of TEXTS.slice(0, -2)) for (const reader of READERS) await check(abi, reader, sourceOf(text));
    expect(abi.memoryBytes()).toBe(opened);
    const large = sourceOf(TEXTS.at(-1)!);
    await check(abi, READERS[0]!, large);
    const grown = abi.memoryBytes();
    expect(grown).toBeGreaterThan(opened);
    for (let i = 0; i < 5; i++) await check(abi, READERS[0]!, large);
    expect(abi.memoryBytes()).toBe(grown);
  });
});
