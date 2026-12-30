// The file of -import_search_strategy in the Engine worker's run (`EngineRuntime.run`): its program searches, which can be
// another one than the argv's, and reads the inputs. Records that it reads otherwise than the request's tables, which the
// argv's program made, do not end the run, as the native CLI does not end: the run reports them (`readRecords`). With
// LOSAT_WEB_REACTORS (as found-subjects.test.ts) the serial reactor runs a TBLASTX command with a BLASTX strategy over a
// protein subject.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import { recordKeyList, recordKeys, type RecordKeys } from '../src/domain/dataset.ts';
import { InputMismatchError } from '../src/ports/engine.ts';
import type { RunOutputMessage } from '../src/ports/run-output.ts';
import { inputPieces } from '../src/infra/engine-worker/input-pieces.ts';
import { EngineRuntime } from '../src/infra/engine-worker/runtime.ts';
import { compileReactor, instantiateSerial } from '../src/infra/reactor/instance.ts';
import { RunDirectory } from '../src/infra/reactor/run-directory.ts';

const LOSAT = fileURLToPath(new URL('../../../../LOSAT', import.meta.url));
const REACTORS = process.env['LOSAT_WEB_REACTORS'];
const encode = (text: string) => new TextEncoder().encode(text);

/** 60 codons and their translation. */
const QUERY =
  'ATGTTTCCTTGTGATGTTGAAAATTGGTGTACTCATTGTGATCAACAAGATATTGATGTTCAATGTTGGGAAATTTGGTGTTGGTGGCCTTGTATTTGTGTTTTTCTGCAATTTGTTGAATGGCTGGTTGGTGAATGGTGGCATAATGAAGTTGATTGGTGTTATCATTCTGTTCAAATG';
const PROTEIN = 'MFPCDVENWCTHCDQQDIDVQCWEIWCWWPCICVFLQFVEWLVGEWWHNEVDWCYHSVQM';

describe.skipIf(REACTORS === undefined)('a search strategy file of another program than the command', () => {
  it('searches with its program, whose reading of the inputs stands and is reported', async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const query = encode(`>n1\n${QUERY}\n`);
    const subject = encode(`>p1\n${PROTEIN}\n`);
    // The app's table of the subject is of the argv's program: TBLASTX leaves out the letters that are no nucleotide code.
    const { abi } = await instantiateSerial(module, new RunDirectory(undefined, () => new Uint8Array(0)));
    const table = abi.registerInputs(['tblastx', '-query', 'q', '-subject', 's'], query, subject).subject!.records;
    expect(recordKeyList(table)).toEqual([{ id: 'p1', length: 40 }]);
    const strategy = new Blob([readFileSync(join(LOSAT, 'tests/fixtures/strategy/import/ss/blastx.sub.ss'))]);
    const run = async (records: RecordKeys, words: readonly string[]) => {
      const runtime = new EngineRuntime({ serial: async () => module, threads: () => Promise.reject(new Error('unused')), builds: { serial: 'serial', threads: 'threads' }, use: undefined });
      const chunks: Uint8Array[] = [];
      try {
        const { readRecords } = await runtime.run(
          {
            type: 'run',
            generation: 1,
            runId: 'r1',
            program: 'tblastx',
            argv: ['tblastx', '-query', 'q', '-subject', 's', ...words],
            threads: 1,
            query: { pieces: inputPieces(query), records: recordKeys([{ id: 'n1', length: QUERY.length }]), key: 'q' },
            subject: { pieces: inputPieces(subject), records, key: 's' },
            ...(words.length === 0 ? {} : { strategy: { name: 's.asn', file: strategy } }),
          },
          { postMessage: (message: RunOutputMessage) => void (message.type === 'chunk' && message.stream === 7 && chunks.push(message.bytes)) },
          () => undefined,
        );
        return { readRecords, report: Buffer.concat(chunks).toString() };
      } finally {
        runtime.dispose();
      }
    };
    const file = ['-import_search_strategy', 's.asn'];
    const asRead = recordKeys([{ id: 'p1', length: PROTEIN.length }]);
    const other = await run(table, file);
    expect(other.readRecords).toEqual({ subject: asRead });
    expect(other.report).toMatch(/^# BLASTX \(LOSAT /);
    expect(other.report).toContain('\nn1\tp1\t');
    // A table that agrees with the reading is not reported; without the file the difference ends the run before the search.
    expect((await run(asRead, file)).readRecords).toBeUndefined();
    await expect(run(asRead, [])).rejects.toBeInstanceOf(InputMismatchError);
  });
});
