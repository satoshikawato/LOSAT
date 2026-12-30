// The runs of a session, saved into a session file and opened again (domain/saved-session-runs.ts, saved-session-parts.ts;
// docs/web/session_file.md): every program with every set of outputs, and every field that a run can have.
import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import { recordKeys, type RecordIds, type RecordKeys } from 'losat/domain';
import { PROGRAMS } from '../../src/domain/programs';
import type { InputSnapshot, RunRecord, RunSnapshot } from '../../src/domain/run';
import { writeSession, type SessionBlocks } from '../../src/domain/saved-session';
import { SessionParts } from '../../src/domain/saved-session-parts';
import { SessionFileReader } from '../../src/domain/saved-session-reader';
import { COUNTS_FIELDS, DATABASE_FIELDS, INPUT_FIELDS, loadedResult, loadedRuns, RECORD_FIELDS, savedSession, SNAPSHOT_FIELDS, type SavedRun } from '../../src/domain/saved-session-runs';
import { bytesOf, SHA } from './saved-session-cases';

const keys = (...ids: string[]): RecordKeys => recordKeys(ids.map((id) => ({ id, length: 4 })));
const idsOf = (...ids: string[]): RecordIds => {
  const { count, idBytes, idEnds } = keys(...ids);
  return { count, idBytes, idEnds };
};
async function input(name: string, text: string, over: Partial<InputSnapshot> = {}): Promise<InputSnapshot> {
  const bytes = bytesOf(text);
  const ids = [...text.matchAll(/^>(\S+)/gm)].map((match) => match[1]!);
  return { name, bytes, sha256: await sha256Hex(bytes), revisionIds: ['rev-1'], records: keys(...ids), recordStarts: new Float64Array(ids.length), recordEnds: new Float64Array(ids.length), ...over };
}
const blocksOf = (over: Partial<SessionBlocks> = {}): SessionBlocks => ({ out0: 5, out6: 6, out7: 7, hits: 0, scores: 0, diagnostics: 2, ...over });
const app = { version: '0.3.0', build: 'abc' };

async function fileOf(runs: readonly SavedRun[], sequences = true): Promise<Uint8Array> {
  const { manifest, read } = savedSession(runs, { app, savedAt: 1, sequences });
  const pieces: Uint8Array[] = [];
  for await (const piece of writeSession(manifest, (block, start, end) => Promise.resolve(block.block.kind === 'stream' ? new Uint8Array(end - start) : read(block, start, end)))) pieces.push(piece);
  return new Uint8Array(await new Blob(pieces as BlobPart[]).arrayBuffer());
}
async function open(file: Uint8Array): Promise<readonly SavedRun[]> {
  const reader = new SessionFileReader();
  let parts: SessionParts | undefined;
  for (let at = 0; at < file.length; at += 61) {
    for (const event of reader.push(file.slice(at, at + 61))) {
      if (event.type === 'manifest') parts = new SessionParts(event.manifest);
      else if (event.type === 'data' && event.block.block.kind !== 'stream') parts!.take(event.block, event.bytes);
      else if (event.type === 'inputs-end') await parts!.checkInputs(sha256Hex);
    }
  }
  reader.finish();
  let id = 0;
  return loadedRuns(parts!, () => `new-${++id}`);
}
/** A run without what the file does not have of it. */
function kept({ snapshot, record, result, blocks }: SavedRun): unknown {
  const strip = (value: object | undefined, rules: Readonly<Record<string, string>>) =>
    value === undefined ? undefined : Object.fromEntries(Object.entries(value).filter(([key]) => rules[key] !== 'not in the file'));
  return {
    snapshot: {
      ...strip(snapshot, SNAPSHOT_FIELDS),
      group: snapshot.group === undefined ? undefined : { ...snapshot.group, groupId: '' },
      query: strip(snapshot.query, INPUT_FIELDS), subject: strip(snapshot.subject, INPUT_FIELDS),
      database: strip(snapshot.database, DATABASE_FIELDS), filteringDb: strip(snapshot.filteringDb, DATABASE_FIELDS), windowMasker: strip(snapshot.windowMasker, COUNTS_FIELDS),
    },
    record: strip(record, RECORD_FIELDS), result, blocks,
  };
}

/** A run with a value in every field of a snapshot and of a record. */
async function fullRun(): Promise<SavedRun> {
  const mark = { name: 'f', size: 3, sha256: SHA };
  const database = { name: 'my dbs/nt', folder: 'my dbs', kind: 'nucleotide', fileCount: 1, totalBytes: 9, files: [{ name: 'my dbs/nt.nsq', size: 9, lastModified: 4 }], taxdb: true, sqlite: false, blastdbEnv: 'my dbs', filterFiles: [{ flag: '-gilist', ...mark }], madeBy: 2 } as const;
  const origin = { kind: 'made', taxid: 9606, sha256: SHA, made: { run: 1, argv: ['windowmasker'], inputs: [{ name: 'g.fa', size: 5 }], engineBuild: 'e', madeAt: 5 } } as const;
  const snapshot: Required<RunSnapshot> = {
    kind: 'search', runId: 'r', number: 4, program: 'blastn', task: 'blastn-short', title: 'T',
    argv: ['blastn', '-query', 'q.fa', '-db', '"my dbs/nt"'],
    query: await input('q.fa', '>a\nACGT\n>é\nACGT\n', { plainName: 'q', from: [{ name: 'pasted text', records: 2, leftOut: ['z'], leftOutCount: 1 }], reader: { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false }, assembled: true }),
    queryFile: undefined as never, optionFiles: [{ flag: '-phi_pattern', ...mark }], subject: await input('subject.fa', ''),
    database, filteringDb: { ...database, name: 'rep' }, requestedThreads: 3,
    windowMasker: { name: 'w', file: new Blob(['xyz']), size: 3, lastModified: 8, ends: SHA, origin },
    conffile: { fileName: 'c', ...mark }, strategy: { fileName: 's', ...mark }, dryRun: true, prints: 'help', queuedAt: 11, group: { groupId: 'g', position: 2, size: 2 },
  };
  const record: Omit<Required<RunRecord>, 'error' | 'diagnostics'> = {
    runtimePath: 'threaded', threads: 3, fallbackReason: 'x', engineBuild: 'e', program: 'blastn', runtimeGeneration: 2, memory: { linearBytesBefore: 1, linearBytesAfter: 2, instanceRuns: 3 },
    subjectRetained: true, messages: 'logfile', shownIds: { query: idsOf('A', 'E'), subject: idsOf('s'), foundIds: { 0: 'found' }, subjectLengths: { 0: 9 } },
    windowMasker: { name: 'w', size: 3, sha256: SHA, ends: SHA, retained: false, loadMs: 1.25, origin }, runFiles: [{ name: 'l.log', option: 'logfile', bytes: bytesOf('log') }, { name: 'empty', bytes: new Uint8Array() }],
    printed: bytesOf('USAGE'), startedAt: 12, phaseTimes: { preparing: 12, running: 13, finalizing: 14 }, endedAt: 15, readRecords: { query: keys('a', 'b', 'c'), subject: keys('s') }, databaseListApplied: true,
  };
  return { snapshot, record, result: { hitCount: 0, failed: [{ output: 4, error: 'logfile' }], archiveLost: { reason: 'failed', error: 'diagnostics' } }, blocks: blocksOf({ outcustom: 0 }) };
}

const plain = async (program: RunSnapshot['program'], over: Partial<SavedRun> = {}): Promise<SavedRun> => ({
  snapshot: { runId: program, number: 1, program, argv: [program, '-query', 'q.fa', '-subject', 's.fa'], query: await input('q.fa', '>q\nACGT\n'), subject: await input('s.fa', '>s\nACGT\n'), requestedThreads: 'auto', queuedAt: 1 },
  record: {}, result: { hitCount: 0, failed: [] }, blocks: blocksOf(), ...over,
});

describe('the runs of a session file', () => {
  it.each(PROGRAMS.map(({ id }) => id))('are those that were saved: %s, with every set of outputs', async (program) => {
    const sets: Partial<SessionBlocks>[] = [{}, { arch: 4 }, { outcustom: 3 }, { outcustom: 3, arch: 4 }];
    const runs = await Promise.all(sets.map((set) => plain(program, { blocks: blocksOf(set) })));
    const loaded = await open(await fileOf(runs));
    expect(loaded.map(kept)).toEqual(runs.map(kept));
    expect(loaded.map((run) => loadedResult(run))).toEqual(sets.map(({ outcustom, arch }, k) => ({
      runId: `new-${k + 1}`, byteLengths: { 0: 5, 6: 6, 7: 7, ...(outcustom === undefined ? {} : { 4: outcustom }) }, hitCount: 0, failed: [], ...(arch === undefined ? {} : { archiveByteLength: arch }),
    })));
  });

  it('have every field that the tables of fields say', async () => {
    const full = await fullRun();
    const alignment = await plain('psiblast', {});
    const msa: SavedRun = { ...alignment, snapshot: { ...alignment.snapshot, argv: ['psiblast', '-in_msa', 'm', '-subject', 's.fa'], query: await input('query.fa', ''), queryFile: { flag: '-in_msa', name: 'm', size: 3, sha256: SHA } } };
    const loaded = await open(await fileOf([full, msa]));
    expect(loaded.map(kept)).toEqual([full, msa].map(kept));
    const leftOut = (rules: Readonly<Record<string, string>>) => Object.keys(rules).filter((key) => rules[key] === 'not in the file');
    expect([SNAPSHOT_FIELDS, INPUT_FIELDS, COUNTS_FIELDS, DATABASE_FIELDS, RECORD_FIELDS].map(leftOut)).toEqual([
      ['kind', 'runId'], ['revisionIds', 'recordStarts', 'recordEnds'], ['file'], ['madeBy'], ['error', 'diagnostics'],
    ]);
    // Every field with a value is in the test, so that none is lost without a word.
    const present = Object.keys(full.snapshot).filter((key) => key !== 'queryFile' && full.snapshot[key as keyof RunSnapshot] !== undefined);
    expect([...present, 'queryFile'].sort()).toEqual(Object.keys(SNAPSHOT_FIELDS).sort());
    expect([...Object.keys(full.record), 'error', 'diagnostics'].sort()).toEqual(Object.keys(RECORD_FIELDS).sort());
  });

  it('share an input and its record table, which the file has once', async () => {
    const runs = [await plain('blastn'), await plain('blastn'), await plain('tblastx')];
    const { manifest } = savedSession(runs, { app, savedAt: 1, sequences: true });
    expect([manifest.inputs.length, manifest.tables.length]).toEqual([2, 2]);
    const loaded = await open(await fileOf(runs));
    expect(loaded[1]!.snapshot.subject.bytes).toBe(loaded[0]!.snapshot.subject.bytes);
  });

  it('name their inputs where the sequences are left out, and still do when they are saved again', async () => {
    const run = await plain('blastp');
    const file = await fileOf([run], false);
    expect(new TextDecoder().decode(file)).not.toContain('ACGT');
    const [loaded] = await open(file);
    expect(loaded!.snapshot.query).toMatchObject({ notHeld: { size: 8 }, sha256: run.snapshot.query.sha256, records: { count: 1 } });
    const [again] = await open(await fileOf([loaded!]));
    expect(again!.snapshot.query.notHeld).toEqual({ size: 8 });
    // Beside a run that has the text, both have it.
    for (const pair of [[loaded!, run], [run, loaded!]]) {
      expect((await open(await fileOf(pair))).map(({ snapshot }) => snapshot.query.notHeld)).toEqual([undefined, undefined]);
    }
  });

  it('are refused with an input or a record table that is not the one of the manifest', async () => {
    const text = new TextDecoder('latin1').decode(await fileOf([await plain('blastn')]));
    const changed = (from: string, to: string) => {
      expect(text).toContain(from);
      return open(Uint8Array.from(text.replace(from, () => to), (c) => c.charCodeAt(0)));
    };
    await expect(changed('input1 8\n>q\nACGT', 'input1 8\n>q\nACGA')).rejects.toThrow('block "input1" is not the input whose SHA-256');
    await expect(changed('table1.ids 2\nq\n', 'table1.ids 2\nqq')).rejects.toThrow('block "table1.ids" does not have the IDs of 1 records');
    await expect(changed('table1.ids 2\nq\n', 'table1.ids 2\n\n\n')).rejects.toThrow('block "table1.ids" does not have the IDs of 1 records');
    await expect(changed('\x10\x40', '\x10\xc0')).rejects.toThrow('gives record 1 the length -4');
  });
});
