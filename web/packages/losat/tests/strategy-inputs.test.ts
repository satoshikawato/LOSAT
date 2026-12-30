// What a search strategy file supplies to a run (ABI v2 §4 `losat_web2_strategy`, version 25): `strategyInputs` of the
// control over a serial reactor. A fake engine shows the reading of the answer; with LOSAT_WEB_REACTORS (as
// strategy-file.test.ts) the serial reactor gives the sequences, which are held against what the run of the same argv reads.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import type { StrategyInputs } from '../src/ports/engine.ts';
import { EngineAnswerError, FILE_SEARCH_STRATEGY, loadFile, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { reactorControl } from '../src/infra/reactor/control.ts';
import { compileReactor, instantiateSerial } from '../src/infra/reactor/instance.ts';
import { RunDirectory } from '../src/infra/reactor/run-directory.ts';

const STRATEGIES = fileURLToPath(new URL('../../../../LOSAT/tests/fixtures/strategy/import/ss', import.meta.url));
const REACTORS = process.env['LOSAT_WEB_REACTORS'];
const encode = (text: string) => new TextEncoder().encode(text);
const NONE = new Uint8Array(0);

/** An engine whose `losat_web2_strategy` emits `json` on stream 2 and `frames` on stream 17, or fails with `error`. */
function fakeStrategy(json: string, frames: ReadonlyArray<readonly [role: number, text: string]>, error?: string) {
  const memory = new WebAssembly.Memory({ initial: 8 });
  const ref: { abi?: ReactorAbi } = {};
  const send = (stream: number, bytes: Uint8Array) => {
    new Uint8Array(memory.buffer, 100_000, bytes.length).set(bytes);
    ref.abi!.emit(stream, 100_000, bytes.length);
  };
  const exports = {
    memory,
    losat_web2_alloc: () => 4096,
    losat_web2_dealloc: () => 0,
    losat_web2_last_error_ptr: () => {
      new Uint8Array(memory.buffer, 90_000, 1000).set(encode(error ?? ''));
      return 90_000;
    },
    losat_web2_last_error_len: () => encode(error ?? '').length,
    losat_web2_strategy: () => {
      if (error !== undefined) return -1;
      send(2, encode(json));
      for (const [role, text] of frames) send(17, new Uint8Array([role, 0, 0, 0, ...encode(text)]));
      return 0;
    },
  };
  ref.abi = new ReactorAbi(exports as unknown as AbiExports);
  return ref.abi;
}

/** The texts of the answer in place of its Blobs. */
const textsOf = async ({ query, subject, ...rest }: StrategyInputs) => ({
  ...rest,
  ...(query === undefined ? {} : { query: await query.text() }),
  ...(subject === undefined ? {} : { subject: await subject.text() }),
});

describe('the answer of losat_web2_strategy', () => {
  it('joins the frames of each input, and names what the file supplies', async () => {
    const both = fakeStrategy('{"program":"tblastx","query":true,"query_range":null,"subject":"sequences","database":null}', [[0, '>q'], [0, '1\nAC\n'], [1, '>s1\nGG\n']]);
    const given = both.strategyInputs(['blastn']);
    if (!given.ok) throw new Error(given.message);
    expect(await textsOf(given.inputs)).toEqual({ program: 'tblastx', query: '>q1\nAC\n', subject: '>s1\nGG\n' });
    const ranged = (range: string) => {
      const given = fakeStrategy(`{"program":"blastn","query":true,"query_range":${range},"subject":null,"database":null}`, [[0, '>q\nACGT\n']]).strategyInputs(['blastn']);
      return given.ok ? given.inputs.queryRange : given.message;
    };
    expect(ranged('[2,4]')).toEqual({ from: 2, to: 4 });
    expect(ranged('[3,null]')).toEqual({ from: 3, to: undefined });
    const database = fakeStrategy('{"program":"blastn","query":false,"query_range":null,"subject":"database","database":"a/nt b"}', []);
    expect(database.strategyInputs(['blastn'])).toEqual({ ok: true, inputs: { program: 'blastn', database: 'a/nt b' } });
    const none = fakeStrategy('{"program":"blastn","query":false,"query_range":null,"subject":null,"database":null}', []);
    expect(none.strategyInputs(['blastn'])).toEqual({ ok: true, inputs: { program: 'blastn' } });
  });

  it('is the error of the import, or a fault of the engine where its parts disagree', () => {
    expect(fakeStrategy('', [], 'Failed to read search strategy').strategyInputs(['blastn'])).toEqual({ ok: false, message: 'Failed to read search strategy' });
    const said = '{"program":"blastn","query":true,"query_range":null,"subject":null,"database":null}';
    expect(() => fakeStrategy(said, []).strategyInputs(['blastn'])).toThrow(EngineAnswerError);
    expect(() => fakeStrategy(said, [[0, '>q\nA\n'], [1, '>s\nA\n']]).strategyInputs(['blastn'])).toThrow(EngineAnswerError);
  });
});

describe.skipIf(REACTORS === undefined)('the sequences of a search strategy', () => {
  const open = async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    return async () => (await instantiateSerial(module, new RunDirectory(undefined, () => NONE))).abi;
  };
  const strategy = (file: string) => ({ name: 's.asn', file: new Blob([readFileSync(join(STRATEGIES, `${file}.ss`))]) });

  it.each([
    ['blastn', 'blastn.sub'],
    ['blastn', 'blastn.sub_range'],
    ['blastn', 'blastn.sub_odd'],
    ['blastn', 'blastn.sub_lcase'],
    ['blastn', 'blastn.sub_strand'],
    ['blastn', 'blastn.sub_qloc'],
    ['blastn', 'blastn.subown'],
    ['blastn', 'tblastx.sub'],
    ['blastp', 'blastp.sub'],
    ['blastp', 'blastp.sub_range'],
    ['tblastn', 'tblastn.sub'],
    ['blastx', 'blastx.sub'],
  ])('are those that the run of %s reads and searches: %s', async (program, file) => {
    const instantiate = await open();
    const control = reactorControl(() => Promise.reject(new Error('the shared instance never holds the file')), instantiate);
    for (const more of [[], ['-parse_deflines']]) {
      const own = [program, '-import_search_strategy', 's.asn', ...more];
      const given = await control.strategyInputs(own, strategy(file));
      if (!given.ok) throw new Error(given.message);
      const { program: searches, query, subject, queryRange } = given.inputs;
      expect(queryRange).toEqual(file === 'blastn.sub_qloc' ? { from: 10, to: 99 } : undefined);
      expect(searches).toBe(file.split('.')[0]);
      const texts = [new Uint8Array(await query!.arrayBuffer()), new Uint8Array(await subject!.arrayBuffer())] as const;
      const abi = await instantiate();
      await loadFile(abi, FILE_SEARCH_STRATEGY, 's.asn', strategy(file).file);
      const search = (argv: readonly string[], queries: Uint8Array, subjects: Uint8Array) => {
        const inputs = abi.registerInputs(argv, queries, subjects);
        const streams: Record<number, string> = {};
        abi.run(argv, inputs.query!.handle, inputs.subject!.handle, (stream, bytes) => {
          if ([0, 1, 6].includes(stream)) streams[stream] = (streams[stream] ?? '') + Buffer.from(bytes).toString('latin1');
        });
        return { query: inputs.query!.records, subject: inputs.subject!.records, shown: inputs.shownIds, streams };
      };
      const alone = search(own, NONE, NONE);
      expect(alone.streams[6]).toBeTruthy();
      const location = queryRange === undefined ? [] : ['-query_loc', `${queryRange.from}-${queryRange.to}`];
      const over = search([...own, '-query', 'q', '-subject', 's', ...location], ...texts);
      // The reports of a strategy do not name the subject input, as NCBI's do not, so that the records' offsets in them differ.
      const unnamed = ({ streams, ...rest }: typeof over) => ({
        ...rest,
        streams: { 0: streams[0]!.replaceAll(' (Input: s).', '.'), 1: streams[1]!.replaceAll(/,"out0":[^\n]*/g, ''), 6: streams[6] },
      });
      expect(unnamed(over)).toEqual(unnamed(alone));
    }
  });

  it('are left out where the argv gives its own, and a database is named', async () => {
    const control = reactorControl(() => Promise.reject(new Error('unused')), await open());
    const given = async (file: string, words: readonly string[]) => {
      const answer = await control.strategyInputs(['blastn', '-import_search_strategy', 's.asn', ...words], strategy(file));
      if (!answer.ok) throw new Error(answer.message);
      return Object.keys(await textsOf(answer.inputs)).filter((key) => key !== 'program');
    };
    expect(await given('blastn.sub', ['-query', 'q'])).toEqual(['subject']);
    expect(await given('blastn.sub', ['-subject', 's'])).toEqual(['query']);
    expect(await given('blastn.db', ['-db', 'd'])).toEqual(['query']);
    expect(await control.strategyInputs(['blastn', '-import_search_strategy', 's.asn', '-query', 'q'], strategy('blastn.db'))).toEqual({
      ok: true,
      inputs: { program: 'blastn', database: 'tests/db_search/arch_snucl' },
    });
  });

  it('come with the error of `validate` for a file that is refused', async () => {
    const control = reactorControl(() => Promise.reject(new Error('unused')), await open());
    const whole = readFileSync(join(STRATEGIES, 'blastp.sub.ss'));
    const files: Record<string, Uint8Array> = {
      junk: encode('>not a strategy\nACGT\n'),
      binary: new Uint8Array([0x30, 0x80, 0xa0, 0x80, 1, 0xff, 0]),
      xml: encode('<?xml version="1.0"?>\n<Blast4-request></Blast4-request>\n'),
      cut: whole.subarray(0, whole.length >> 1),
      empty: NONE,
      pssm: readFileSync(join(STRATEGIES, 'psiblast.pssm.ss')),
      other: readFileSync(join(STRATEGIES, 'blastn.sub.ss')),
    };
    const argv = ['blastp', '-import_search_strategy', 's.asn'];
    for (const [name, bytes] of Object.entries(files)) {
      const file = { name: 's.asn', file: new Blob([bytes as BlobPart]) };
      const answer = await control.strategyInputs(argv, file);
      if (answer.ok) throw new Error(`${name} was read`);
      expect(answer.message, name).not.toBe('');
      expect(await control.validate(argv, undefined, file), name).toMatchObject({ ok: false, message: answer.message });
    }
  });
});
