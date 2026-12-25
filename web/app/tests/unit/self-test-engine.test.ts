// The self-test's searches (application/self-test-run.ts) on the real engine: the serial reactor runs each small example in
// Node, and outfmt 0, 6 and 7 are the outputs of NCBI BLAST+ in domain/small-example-digests.ts, but for the version that
// LOSAT states in the first line of outfmt 0 and 7 (`withNcbiVersion`). A failure is a difference from NCBI BLAST+, or a
// small example that changed without its table (scripts/small-example-digests.mjs). It needs LOSAT_WEB_REACTORS.
import { describe, expect, it } from 'vitest';
import { instantiateSerial, ROLE_QUERY, ROLE_SUBJECT, RunOutputWriter, sha256Hex } from 'losat';
import type { RunInput } from '../../src/ports/data';
import { findReactors } from '../../build/reactors';
import { SelfTest } from '../../src/application/self-test';
import { selfTestRun, withNcbiVersion, type SelfTestParts } from '../../src/application/self-test-run';
import { SMALL_EXAMPLE_DIGESTS } from '../../src/domain/small-example-digests';
import { smallExampleSearches } from '../../src/domain/small-examples';

const reactors = findReactors();

/** The Data worker's part: each input is its file. */
function files(): SelfTestParts['data'] {
  const added: File[] = [];
  const fail = () => Promise.reject(new Error('no such call'));
  return {
    addSource: async (file) => {
      added.push(file);
      return { sourceId: `${added.length - 1}`, name: file.name, size: file.size } as Awaited<ReturnType<SelfTestParts['data']['addSource']>>;
    },
    indexSource: async (sourceId) => ({ revisionId: sourceId }) as Awaited<ReturnType<SelfTestParts['data']['indexSource']>>,
    buildRunInput: async ([revisionId]) => {
      const bytes = new Uint8Array(await (added[Number(revisionId)] ?? (await fail())).arrayBuffer());
      return { bytes, sha256: await sha256Hex(bytes), records: [] } as unknown as RunInput;
    },
    dropSource: async () => undefined,
  };
}

describe.skipIf(reactors === undefined)("the self-test on the serial reactor", () => {
  const outputs = new Map<string, Uint8Array[]>();

  it('gives the outputs of NCBI BLAST+ for the small example of each mode', async () => {
    const module = new WebAssembly.Module(reactors!.serial.bytes as BufferSource);
    const engine: SelfTestParts['engine'] = {
      async run({ argv, query, subject }, output) {
        const { abi } = await instantiateSerial(module);
        const program = argv[0] as keyof typeof SMALL_EXAMPLE_DIGESTS;
        const words = [...argv, '-num_threads', '1'];
        expect(abi.start(words)).toMatchObject({ ok: true, start: { registerInputs: false } });
        const [q, s] = [abi.register(program, ROLE_QUERY, true, false, false, query!.bytes), abi.register(program, ROLE_SUBJECT, true, false, false, subject!.bytes)];
        const writer = new RunOutputWriter(output);
        abi.run(words, q.handle, s.handle, (stream, bytes) => {
          const kept = bytes.slice();
          outputs.set(`${program} ${stream}`, [...(outputs.get(`${program} ${stream}`) ?? []), kept.slice()]);
          writer.write(stream as Parameters<RunOutputWriter['write']>[0], kept);
        });
        writer.end();
        return { path: 'serial', threads: 1, engineBuild: 'test', messages: 'diagnostics' };
      },
      cancel: () => undefined,
    };
    const selfTest = new SelfTest(async () =>
      selfTestRun({
        coordinator: {
          withEngine: async (_stop, task) => {
            await task(() => undefined);
            return true;
          },
        },
        engine,
        data: files(),
        threads: [1],
        digest: sha256Hex,
        newRunId: () => 'self-test',
        now: () => 0,
      }),
    );
    await selfTest.start();
    const { cases, summary } = selfTest.state.get();
    expect(cases.map((entry) => [entry.program, entry.outcome])).toEqual(smallExampleSearches().map(({ program }) => [program, { kind: 'same' }]));
    expect(summary).toBe('All 6 searches gave the outputs of NCBI BLAST+ 2.17.0.');
  }, 120_000);

  it('compares all but the version: outfmt 0 and 7 differ from the table without it, and outfmt 6 has none', async () => {
    for (const { program } of smallExampleSearches()) {
      for (const format of [0, 6, 7] as const) {
        const bytes = new Uint8Array(Buffer.concat(outputs.get(`${program} ${format}`) ?? []));
        const expected = SMALL_EXAMPLE_DIGESTS[program].sha256[format];
        expect((await sha256Hex(bytes)) === expected, `${program} outfmt ${format} as LOSAT writes it`).toBe(format === 6);
        const text = Buffer.from(bytes).toString('latin1');
        const [first, ...rest] = text.split('\n');
        if (format !== 6) expect(first).toMatch(new RegExp(`^${format === 7 ? '# ' : ''}${program.toUpperCase()} \\(LOSAT \\d+\\.\\d+\\.\\d+\\)$`));
        const changed = Buffer.from(withNcbiVersion(program, format, bytes)).toString('latin1').split('\n');
        expect(changed.slice(1)).toEqual(rest);
        if (format === 6) expect(rest).toHaveLength(SMALL_EXAMPLE_DIGESTS[program].lines);
      }
    }
  });
});
