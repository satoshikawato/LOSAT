// Runs the contract suites (tests/contract) against the implementations that work in Node.
// The OPFS store and the cross-worker channel run the same suites in a browser
// (tests/e2e/contracts.spec.ts).
import { describe, expect, it } from 'vitest';
import { RunOutputWriter, sha256Hex } from 'losat';
import type { RunOutputMessage, RunOutputSink } from 'losat/ports';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { BLOCK_STORE_CASES } from '../contract/block-store.contract';
import { ENGINE_INPUT_CASES } from '../contract/engine-input.contract';
import { RECORD_SCANNER_CASES } from '../contract/record-scanner.contract';
import { RUN_OUTPUT_CASES, type RemoteWriter } from '../contract/run-output.contract';
import { NodeInflater } from './support/node-inflater';
import { servedBlockDigests } from './support/hashing';

describe('BlockStore contract: memory', () => {
  for (const contractCase of BLOCK_STORE_CASES) {
    it(contractCase.name, async () => {
      const store = new MemoryBlockStore();
      await contractCase.run({
        store,
        exhaust: async () => store.setCapacity(store.usage()),
        limit: async (bytes) => store.setCapacity(store.usage() + bytes),
        restore: async () => store.setCapacity(Number.POSITIVE_INFINITY),
      });
    });
  }
});

describe('RecordScanner contract: FakeScanner', () => {
  for (const contractCase of RECORD_SCANNER_CASES) {
    it(contractCase.name, () => contractCase.run({ scanner: new FakeScanner() }));
  }
});

/** The engine side in the same thread as the data layer. */
function localWriter(output: RunOutputSink): RemoteWriter {
  const writer = new RunOutputWriter(output);
  return {
    write: async (stream, bytes) => writer.write(stream, bytes),
    end: async () => writer.end(),
    post: async (message) => output.postMessage(message as RunOutputMessage, []),
  };
}

describe('Run output contract: DataService with the memory store, in one thread', () => {
  for (const contractCase of RUN_OUTPUT_CASES) {
    it(contractCase.name, async () => {
      const store = new MemoryBlockStore();
      let token = 0;
      const data = new DataService({
        session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
        scanner: new FakeScanner(),
        inflater: new NodeInflater(),
        checker: new FakeInputChecker(),
        letters: new FakeLetterReader(),
        digest: sha256Hex,
        blockDigests: servedBlockDigests,
        newToken: () => `token-${++token}`,
      });
      await contractCase.run({
        data,
        writer: async (output) => localWriter(output),
        usage: async () => store.usage(),
        exhaust: async () => store.setCapacity(store.usage()),
        limit: async (bytes) => store.setCapacity(store.usage() + bytes),
        restore: async () => store.setCapacity(Number.POSITIVE_INFINITY),
      });
    });
  }
});

describe('Engine input contract: FakeEngine', () => {
  const encoder = new TextEncoder();
  for (const contractCase of ENGINE_INPUT_CASES) {
    it(contractCase.name, () =>
      contractCase.run({
        engine: new FakeEngine(),
        argv: ['blastn', '-query', 'query.fa', '-subject', 'subject.fa'],
        query: encoder.encode('>q1 first\nACGTACGT\n>q2\nGGCC\n'),
        subject: encoder.encode('>s1\nACGTACGTAA\n>s2 second\nTTTT\n'),
        queryRecords: [
          { id: 'q1', length: 8 },
          { id: 'q2', length: 4 },
        ],
        subjectRecords: [
          { id: 's1', length: 10 },
          { id: 's2', length: 4 },
        ],
      }),
    );
  }
});

// The fake's argument error names an unknown option as NCBI's reader does: without its first dash
// and without a value joined by `=` (line RG item K4i-2b round 2, T-L2).
describe('FakeEngine argument errors', () => {
  it('names -foo=3 as "foo", as NCBI splits the word at its first =', async () => {
    const engine = new FakeEngine();
    for (const [word, named] of [['-foo=3', 'foo'], ['-foo', 'foo'], ['--foo=3', '-foo']] as const) {
      const result = await engine.validate(['blastp', '-evalue', '1', word]);
      expect(result.ok, word).toBe(false);
      expect(result.ok ? '' : result.message, word).toContain(`Error: Unknown argument: "${named}"\nError:  Unknown argument: "${named}"\n`);
    }
  });
});
