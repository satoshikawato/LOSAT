// A subject record that the engine finds as a query under -parse_deflines (decision D-53-1, WUX-3 W1 review round 2,
// Medium-B, 2026-12-16): every row of the run shows it as that query, and the run reports it (ABI v2 §9 *found*), whose ID
// replaces the one that `register_inputs` read before the search (`withFoundSubjects`, which the Engine worker applies to
// the run's `shownIds`). Decision D-53-2 (WUX-3 W1 review round 3, Low-C, 2026-12-17): the response also gives the
// found subject's letters that every output shows for it, the found query's, which the run's `shownIds` keep for the
// app in place of the record's. `ReactorAbi.run` reads the response over a fake engine; with LOSAT_WEB_REACTORS (the
// folder of web/adapter/tools/build_reactors.py's output, as database.test.ts) the serial reactor runs PSIBLAST over the
// x76 fixtures, whose table shows the subject `gb|KCW91004|` (120 letters) as the query `KCW91004.1` (NCBI's frozen
// row db.x76.psiblast.weak_unver.p2.f7) of 320 letters (`slen`), by itself and in the Engine worker's run
// (`EngineRuntime.run`), whose `shownIds` the app stores with the run (coordinator.ts) and names the records by.
// BLASTN writes every hit as itself (#2700), so a run of it reports no found subject.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import { recordIds, shownId, shownIdList, withFoundSubjects } from '../src/domain/dataset.ts';
import { ABI_VERSION, EngineCallError, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { compileReactor, instantiateSerial } from '../src/infra/reactor/instance.ts';
import { RunDirectory } from '../src/infra/reactor/run-directory.ts';
import { inputPieces } from '../src/infra/engine-worker/input-pieces.ts';
import { EngineRuntime } from '../src/infra/engine-worker/runtime.ts';

const LOSAT = fileURLToPath(new URL('../../../../LOSAT', import.meta.url));
const REACTORS = process.env['LOSAT_WEB_REACTORS'];
const encode = (text: string) => new TextEncoder().encode(text);

/** An engine whose `losat_web2_run` emits `responses` on stream 2 and returns `status`. */
function fakeRun(responses: readonly string[], status = 0) {
  const memory = new WebAssembly.Memory({ initial: 8 });
  const ref: { abi?: ReactorAbi } = {};
  let next = 4096;
  const exports = {
    memory,
    losat_web2_abi_version: () => ABI_VERSION,
    losat_web2_alloc: (len: number) => {
      const ptr = next;
      next += len;
      return ptr;
    },
    losat_web2_dealloc: () => 0,
    losat_web2_last_error_ptr: () => 90_000,
    losat_web2_last_error_len: () => 0,
    losat_web2_run: () => {
      for (const response of responses) {
        const bytes = encode(response);
        new Uint8Array(memory.buffer, 100_000, bytes.length).set(bytes);
        ref.abi!.emit(2, 100_000, bytes.length);
      }
      return status;
    },
  };
  ref.abi = new ReactorAbi(exports as unknown as AbiExports);
  return ref.abi;
}

describe('the subjects that a run found as queries', () => {
  it('replace the IDs read before the search, and only those, and give their letters', () => {
    const read = { query: recordIds(['KCW91004.1']), subject: recordIds(['kco1', 'KCW91004', 'kcb3']) };
    const shown = withFoundSubjects(read, [{ index: 1, shownId: 'KCW91004.1', length: 960 }]);
    expect(shownIdList(shown, 'query')).toEqual(['KCW91004.1']);
    expect(shownIdList(shown, 'subject')).toEqual(['kco1', 'KCW91004.1', 'kcb3']);
    expect(shown.subjectLengths).toEqual({ 1: 960 });
    // A query record has its own ID whatever subject of its index was found; a record that is not there has none.
    expect(shownId(withFoundSubjects(read, [{ index: 0, shownId: 'x', length: 1 }]), 'query', 0)).toBe('KCW91004.1');
    expect(shownId(shown, 'subject', 3)).toBeUndefined();
    // A second answer adds to the first.
    expect(shownIdList(withFoundSubjects(shown, [{ index: 2, shownId: 'y', length: 5 }]), 'subject')).toEqual(['kco1', 'KCW91004.1', 'y']);
    expect(shownIdList(read, 'subject')).toEqual(['kco1', 'KCW91004', 'kcb3']);
    expect(read).not.toHaveProperty('subjectLengths');
    expect(withFoundSubjects(read, [])).toBe(read);
    expect(() => withFoundSubjects(read, [{ index: 3, shownId: 'x', length: 1 }])).toThrow(/found subject 3, which is no record of its subject/);
  });

  it('come from the found response of the run (ABI v2 §9), none without one', () => {
    expect(fakeRun([]).run(['blastn'], 1, 2, () => undefined)).toEqual({ found: [] });
    // A response arrives in chunks of at most 1 MiB, which the host joins.
    const response = fakeRun(['{"subjects":[{"index":6,', '"shown_id":"KCW91004.1","length":960}]}']).run(['blastn'], 1, 2, () => undefined);
    expect(response).toEqual({ found: [{ index: 6, shownId: 'KCW91004.1', length: 960 }] });
    for (const malformed of [
      '{}',
      '{"subjects":[{"index":-1,"shown_id":"a","length":1}]}',
      '{"subjects":[{"index":1,"length":1}]}',
      '{"subjects":[{"index":1,"shown_id":"a"}]}',
      '{"subjects":[{"index":1,"shown_id":"a","length":-1}]}',
      '{"subjects":[{"index":1,"shown_id":"a","length":1.5}]}',
      '{"subjects":[{"index":1,"shown_id":"a","length":"960"}]}',
    ]) {
      expect(() => fakeRun([malformed]).run(['blastn'], 1, 2, () => undefined), malformed).toThrow(EngineCallError);
    }
  });
});

describe("the database response of a run of -db (ABI v2 §9, version 22)", () => {
  it("says whether the run's list restricted the database, and nothing else", () => {
    expect(fakeRun(['{"list_applied":true}']).run(['blastp'], 1, 0, () => undefined)).toEqual({ found: [], databaseListApplied: true });
    expect(fakeRun(['{"list_applied":', 'false}']).run(['blastp'], 1, 0, () => undefined)).toEqual({ found: [], databaseListApplied: false });
    // An engine that sent no response gives no answer on the list.
    expect(fakeRun([]).run(['blastp'], 1, 0, () => undefined)).not.toHaveProperty('databaseListApplied');
    for (const malformed of ['{"list_applied":1}', '{"list_applied":"true"}', '{"list_applied":null}']) {
      expect(() => fakeRun([malformed]).run(['blastp'], 1, 0, () => undefined), malformed).toThrow(EngineCallError);
    }
  });
});

describe.skipIf(REACTORS === undefined)('a run that finds a subject as a query, on the serial reactor', () => {
  it("names the subject as every row of the table does (NCBI's db.x76.psiblast.weak_unver.p2.f7)", async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const { abi } = await instantiateSerial(module, new RunDirectory(undefined, () => new Uint8Array(0)));
    const argv = ['psiblast', '-query', 'q', '-subject', 's', '-evalue', '1e-10', '-parse_deflines', '-num_threads', '1'];
    const fixture = (path: string) => readFileSync(join(LOSAT, path));
    const inputs = abi.registerInputs(argv, fixture('tests/db_search/x76/qpp_weak_unver_2.faa'), fixture('tests/db_search/x76/kcp.fa'));
    expect(shownId(inputs.shownIds, 'subject', 6)).toBe('KCW91004');
    const streams = new Map<number, Uint8Array[]>();
    const { found, ...rest } = abi.run(argv, inputs.query!.handle, inputs.subject!.handle, (stream, bytes) => {
      streams.set(stream, [...(streams.get(stream) ?? []), bytes.slice()]);
    });
    // A run of -subject: no database response.
    expect(rest).toEqual({});
    abi.release(inputs.query!.handle);
    abi.release(inputs.subject!.handle);
    expect(found).toEqual([{ index: 6, shownId: 'KCW91004.1', length: 320 }]);
    expect(inputs.subject!.records.lengths[6]).toBe(120);
    const shown = withFoundSubjects(inputs.shownIds, found);
    const text = (stream: number) => Buffer.concat(streams.get(stream) ?? []).toString();
    const rows = text(6).split('\n').filter(Boolean);
    // The rows of the frozen outfmt 7, without its comment lines.
    const frozen = fixture('tests/fixtures/db_search/db.x76.psiblast.weak_unver.p2.f7.out').toString().split('\n');
    expect(rows).toEqual(frozen.filter((line) => line !== '' && !line.startsWith('#')));
    const records = text(1).split('\n').filter(Boolean).map((line) => JSON.parse(line) as { q_idx: number; s_idx: number });
    expect(records.length).toBe(rows.length);
    for (const [index, record] of records.entries()) {
      const [qseqid, sseqid] = rows[index]!.split('\t');
      expect(shownId(shown, 'query', record.q_idx), rows[index]).toBe(qseqid);
      expect(shownId(shown, 'subject', record.s_idx), rows[index]).toBe(sseqid);
    }
    // The found record shows the found query's ID; a record that no query finds keeps its own.
    expect(shownId(shown, 'subject', 6)).toBe('KCW91004.1');
    expect(shownId(shown, 'subject', 7)).toBe('kcb3');
    // Its letters are the found query's, which the run's table of `saccver slen` shows for it (the format's stream 4).
    expect(shown.subjectLengths).toEqual({ 6: 320 });
    const slenArgv = [...argv, '-outfmt', '6 saccver slen'];
    const again = abi.registerInputs(slenArgv, fixture('tests/db_search/x76/qpp_weak_unver_2.faa'), fixture('tests/db_search/x76/kcp.fa'));
    const table: Uint8Array[] = [];
    expect(
      abi.run(slenArgv, again.query!.handle, again.subject!.handle, (stream, bytes) => {
        if (stream === 4) table.push(bytes.slice());
      }).found,
    ).toEqual(found);
    abi.release(again.query!.handle);
    abi.release(again.subject!.handle);
    const slens = Buffer.concat(table).toString().split('\n').filter(Boolean);
    expect(slens.length).toBe(rows.length);
    for (const [index, record] of records.entries()) {
      const [saccver, slen] = slens[index]!.split('\t');
      expect(saccver, slens[index]).toBe(shownId(shown, 'subject', record.s_idx));
      if (record.s_idx === 6) expect(Number(slen), slens[index]).toBe(shown.subjectLengths?.[6]);
    }
    expect(slens).toContain('KCW91004.1\t320');
  });

  it("reports none in BLASTN, whose rows name the subject itself (db.x76.blastn.weak_unver.p2.f6)", async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const { abi } = await instantiateSerial(module, new RunDirectory(undefined, () => new Uint8Array(0)));
    const argv = ['blastn', '-query', 'q', '-subject', 's', '-evalue', '1e-10', '-parse_deflines', '-num_threads', '1'];
    const fixture = (path: string) => readFileSync(join(LOSAT, path));
    const inputs = abi.registerInputs(argv, fixture('tests/db_search/x76/qnn_weak_unver_2.fna'), fixture('tests/db_search/x76/kcn.fa'));
    const table: Uint8Array[] = [];
    const { found } = abi.run(argv, inputs.query!.handle, inputs.subject!.handle, (stream, bytes) => {
      if (stream === 6) table.push(bytes.slice());
    });
    abi.release(inputs.query!.handle);
    abi.release(inputs.subject!.handle);
    expect(found).toEqual([]);
    const rows = Buffer.concat(table).toString();
    expect(rows).toBe(fixture('tests/fixtures/db_search/db.x76.blastn.weak_unver.p2.f6.out').toString());
    expect(rows.split('\n').filter(Boolean).map((row) => row.split('\t')[1])).toContain(shownId(inputs.shownIds, 'subject', 6));
  });

  it("gives the found query's ID in the shownIds of the Engine worker's run, which the app stores and shows", async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const argv = ['psiblast', '-query', 'q', '-subject', 's', '-evalue', '1e-10', '-parse_deflines'];
    const fixture = (path: string) => readFileSync(join(LOSAT, path));
    const query = fixture('tests/db_search/x76/qpp_weak_unver_2.faa');
    const subject = fixture('tests/db_search/x76/kcp.fa');
    // The records of the inputs, as the app's dataset gives them.
    const { abi } = await instantiateSerial(module, new RunDirectory(undefined, () => new Uint8Array(0)));
    const inputs = abi.registerInputs(argv, query, subject);
    abi.release(inputs.query!.handle);
    abi.release(inputs.subject!.handle);
    const runtime = new EngineRuntime({ serial: async () => module, threads: () => Promise.reject(new Error('unused')), builds: { serial: 'serial', threads: 'threads' }, use: undefined });
    const result = await runtime.run(
      {
        type: 'run',
        generation: 1,
        runId: 'r1',
        program: 'psiblast',
        argv,
        threads: 1,
        query: { pieces: inputPieces(query, 1000), records: inputs.query!.records, key: 'q' },
        subject: { pieces: inputPieces(subject, 1000), records: inputs.subject!.records, key: 's' },
      },
      { postMessage: () => undefined },
      () => undefined,
    );
    runtime.dispose();
    expect(shownId(result.shownIds!, 'subject', 6)).toBe('KCW91004.1');
    expect(shownId(result.shownIds!, 'subject', 7)).toBe('kcb3');
    expect(result.shownIds?.subjectLengths).toEqual({ 6: 320 });
    expect(result.shownIds?.query).toEqual(inputs.shownIds.query);
  });
});
