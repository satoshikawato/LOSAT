// The runs of a session, saved into a session file and opened again (domain/saved-session-runs.ts, saved-session-parts.ts;
// docs/web/session_file.md): every program with every set of outputs, and every field that a run can have.
import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import { recordKeys, type InputRole, type RecordIds, type RecordKeys } from 'losat/domain';
import { PROGRAMS } from '../../src/domain/programs';
import type { InputSnapshot, RunRecord, RunSnapshot, SuppliedInputs } from '../../src/domain/run';
import { writeSession, type SessionBlocks, type SessionManifest } from '../../src/domain/saved-session';
import { openSession, type SessionSink } from '../../src/domain/saved-session-open';
import { COUNTS_FIELDS, DATABASE_FIELDS, INPUT_FIELDS, loadedResult, loadedRuns, notInFile, RECORD_FIELDS, RESULT_FIELDS, savedSession, sessionToSave, SNAPSHOT_FIELDS, type SavedRun } from '../../src/domain/saved-session-runs';
import { browserCompression } from '../../src/infra/browser/compression';
import type { ResultSetRef } from '../../src/ports/data';
import { bytesOf, hsp, lines, SHA } from './saved-session-cases';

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
/** The scan of these tests' texts: an ID a header, four letters a record. */
const sink: SessionSink = {
  begin: () => Promise.resolve(),
  store: () => Promise.resolve(),
  scan: (_, text) => {
    const found = [...new TextDecoder().decode(text).matchAll(/^>(\S+)/gm)];
    return Promise.resolve({ records: keys(...found.map((match) => match[1]!)), recordStarts: new Float64Array(found.map(({ index }) => index)), recordEnds: new Float64Array(found.length) });
  },
};
async function* pieces(file: Uint8Array): AsyncGenerator<Uint8Array> {
  for (let at = 0; at < file.length; at += 61) yield await Promise.resolve(file.slice(at, at + 61));
}
async function open(file: Uint8Array, over: Partial<SessionSink> = {}, taken?: ReadonlySet<number>): Promise<readonly SavedRun[]> {
  const parts = await openSession(pieces(file), { ...sink, ...over });
  let id = 0;
  return loadedRuns(parts, parts.manifest.runs.map(() => `new-${++id}`), () => `new-${++id}`, taken);
}
/** A run without what the file does not have of it. */
function kept({ snapshot, record, result, blocks, conffile, madeOutputs }: SavedRun): unknown {
  const strip = (value: object | undefined, rules: Readonly<Record<string, string>>) =>
    value === undefined ? undefined : Object.fromEntries(Object.entries(value).filter(([key]) => rules[key] !== 'not in the file'));
  return {
    snapshot: {
      ...strip(snapshot, SNAPSHOT_FIELDS),
      group: snapshot.group === undefined ? undefined : { ...snapshot.group, groupId: '' },
      query: strip(snapshot.query, INPUT_FIELDS), subject: strip(snapshot.subject, INPUT_FIELDS),
      database: strip(snapshot.database, DATABASE_FIELDS), filteringDb: strip(snapshot.filteringDb, DATABASE_FIELDS), windowMasker: strip(snapshot.windowMasker, COUNTS_FIELDS),
    },
    record: strip(record, RECORD_FIELDS), result, blocks, conffile, madeOutputs,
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
    conffile: { fileName: 'c', ...mark, sha256: await sha256Hex(bytesOf('cfg')) }, strategy: { fileName: 's', ...mark }, supplied: undefined as never, dryRun: true, prints: 'help', queuedAt: 11, group: { groupId: 'g', position: 2, size: 2 },
  };
  const record: Omit<Required<RunRecord>, 'error' | 'diagnostics'> = {
    runtimePath: 'threaded', threads: 3, fallbackReason: 'x', engineBuild: 'e', program: 'blastn', runtimeGeneration: 2, memory: { linearBytesBefore: 1, linearBytesAfter: 2, instanceRuns: 3 },
    subjectRetained: true, messages: 'logfile', shownIds: { query: idsOf('A', 'E'), subject: idsOf('s'), foundIds: { 0: 'found' }, subjectLengths: { 0: 9 } },
    windowMasker: { name: 'w', size: 3, sha256: SHA, ends: SHA, retained: false, loadMs: 1.25, origin }, runFiles: [{ name: 'l.log', option: 'logfile', bytes: bytesOf('log') }, { name: 'empty', bytes: new Uint8Array() }],
    printed: bytesOf('USAGE'), startedAt: 12, phaseTimes: { preparing: 12, running: 13, finalizing: 14 }, endedAt: 15, fileWait: { from: 13, to: 14 }, uncheckedFiles: ['s.fa'], readRecords: { query: keys('a', 'é'), subject: keys('s') }, databaseListApplied: true,
  };
  return { snapshot, record, result: { hitCount: 0, failed: [{ output: 4, error: 'logfile' }], archiveLost: { reason: 'failed', error: 'diagnostics' } }, blocks: blocksOf({ outcustom: 0 }), conffile: bytesOf('cfg'), madeOutputs: 2 };
}

const reader = (program: RunSnapshot['program'], role: 'query' | 'subject') => ({ reader: { program, role, dataLoaders: false, parseDeflines: false } });
let made = 0;
const plain = async (program: RunSnapshot['program'], over: Partial<SavedRun> = {}): Promise<SavedRun> => ({
  snapshot: { runId: program, number: 100 + ++made, program, argv: [program, '-query', 'q.fa', '-subject', 's.fa'], query: await input('q.fa', '>q\nACGT\n', reader(program, 'query')), subject: await input('s.fa', '>s\nACGT\n', reader(program, 'subject')), requestedThreads: 'auto', queuedAt: 1 },
  record: {}, result: { hitCount: 0, failed: [] }, blocks: blocksOf(), ...over,
});

/** A TBLASTX run whose search strategy file, of BLASTX, supplied the inputs of `roles`: its argv does not name them, and BLASTX read both. */
async function ofStrategy(roles: readonly InputRole[], over: Partial<SuppliedInputs> = {}, database?: RunSnapshot['database']): Promise<SavedRun> {
  const run = await plain('tblastx');
  const { query, subject } = run.snapshot;
  const inputs = { query: roles.includes('query') ? [] : ['-query', query.name], subject: roles.includes('subject') ? [] : database === undefined ? ['-subject', subject.name] : ['-db', database.name] };
  const by = (role: InputRole, of: InputSnapshot) => ({ ...of, ...reader('blastx', role) });
  return {
    ...run,
    snapshot: {
      ...run.snapshot, argv: ['tblastx', ...inputs.query, ...inputs.subject, '-import_search_strategy', 's.ss'],
      query: by('query', query), ...(database === undefined ? { subject: by('subject', subject) } : { database, subject: await input('s.fa', '') }),
      strategy: { name: 's.ss', fileName: 'my.ss', size: 3, sha256: SHA }, supplied: { roles, program: 'blastx', ...over },
    },
  };
}

describe('the runs of a session file', () => {
  it('are those that were saved, also where a search strategy file supplied their inputs', async () => {
    const database = { name: 'dbs/nr', folder: 'dbs', kind: 'protein', fileCount: 1, totalBytes: 9, files: [{ name: 'dbs/nr.psq', size: 9, lastModified: 4 }], taxdb: false, sqlite: false } as const;
    const runs = await Promise.all([
      ofStrategy(['query', 'subject'], { queryRange: { from: 2, to: undefined } }), ofStrategy(['query']), ofStrategy(['subject']), ofStrategy([]), ofStrategy(['query', 'subject'], {}, database), ofStrategy(['query'], {}, database),
    ]);
    const loaded = await open(await fileOf(runs));
    expect(loaded.map(kept)).toEqual(runs.map(kept));
    expect(loaded.map(({ snapshot }) => snapshot.supplied)).toEqual(runs.map(({ snapshot }) => snapshot.supplied));
  });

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
    const supplied = await ofStrategy(['query', 'subject'], { queryRange: { from: 2, to: 3 } });
    const loaded = await open(await fileOf([full, msa, supplied]));
    expect(loaded.map(kept)).toEqual([full, msa, supplied].map(kept));
    // What the file only names: no counts file to give to an engine, and a database without its files.
    expect(loaded[0]!.snapshot.windowMasker).not.toHaveProperty('file');
    expect([loaded[0]!.snapshot.database, loaded[0]!.snapshot.filteringDb].map((database) => database?.notHeld)).toEqual([true, true]);
    const leftOut = (rules: Readonly<Record<string, string>>) => Object.keys(rules).filter((key) => rules[key] === 'not in the file');
    expect([SNAPSHOT_FIELDS, INPUT_FIELDS, COUNTS_FIELDS, DATABASE_FIELDS, RECORD_FIELDS].map(leftOut)).toEqual([
      ['kind', 'runId'], ['revisionIds', 'recordStarts', 'recordEnds'], ['file'], ['madeBy', 'notHeld'], ['error', 'diagnostics'],
    ]);
    // Every field with a value is in the test, so that none is lost without a word.
    const present = Object.keys(full.snapshot).filter((key) => key !== 'queryFile' && key !== 'supplied' && full.snapshot[key as keyof RunSnapshot] !== undefined);
    expect([...present, 'queryFile', 'supplied'].sort()).toEqual(Object.keys(SNAPSHOT_FIELDS).sort());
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
    const second = { ...loaded!, snapshot: { ...loaded!.snapshot, number: 1 } };
    for (const pair of [[second, run], [run, second]]) {
      expect((await open(await fileOf(pair))).map(({ snapshot }) => snapshot.query.notHeld)).toEqual([undefined, undefined]);
    }
  });

  it('are refused with an input or a record table that is not the one of the manifest', async () => {
    const text = new TextDecoder('latin1').decode(await fileOf([await plain('blastn')]));
    const changed = (from: string, to: string) => {
      expect(text).toContain(from);
      return open(Uint8Array.from(text.replace(from, () => to), (c) => c.charCodeAt(0)));
    };
    await expect(changed('input1 8\n>q\nACGT', 'input1 8\n>q\nACGA')).rejects.toThrow('block "input1" is not the text whose SHA-256');
    await expect(changed('table1.ids 2\nq\n', 'table1.ids 2\nqq')).rejects.toThrow('block "table1.ids" does not have the IDs of 1 records');
    await expect(changed('table1.ids 2\nq\n', 'table1.ids 2\n\n\n')).rejects.toThrow('block "table1.ids" does not have the IDs of 1 records');
    await expect(changed('\x10\x40', '\x10\xc0')).rejects.toThrow('gives record 1 the length -4');
  });

  /** `runs` in a file, opened with a count of the scans; `change` edits the container. */
  const reopened = async (runs: readonly SavedRun[], change: (text: string) => string = (text) => text, scan: SessionSink['scan'] = sink.scan) => {
    const text = change(new TextDecoder('latin1').decode(await fileOf(runs)));
    const readers: string[] = [];
    const parts = await openSession(pieces(Uint8Array.from(text, (c) => c.charCodeAt(0))), {
      ...sink,
      scan: (by, bytes) => (readers.push(`${by.program} ${by.role}`), scan(by, bytes)),
    });
    let id = 0;
    return { parts, readers, loaded: loadedRuns(parts, parts.manifest.runs.map((_, k) => `run-${k}`), () => `new-${++id}`), lacks: parts.manifest.runs.map((run) => notInFile(parts.manifest, run, { parts })) };
  };

  it('open without a text that does not give their records, and say so', async () => {
    const run = await plain('blastn');
    // The subject's place names the query's text, as a file made by hand can.
    const { loaded, lacks } = await reopened([run], (text) => text.replace('"text":2', '"text":1'));
    const why = 'record 1 is "s" (length 4) in the record table, but the engine read "q" (length 4)';
    const { query, subject } = loaded[0]!.snapshot;
    expect(new TextDecoder().decode(query.bytes)).toBe('>q\nACGT\n');
    expect(query.notHeld).toBeUndefined();
    expect(subject).toMatchObject({ bytes: new Uint8Array(), notHeld: { size: 8, why }, records: { count: 1 } });
    expect(subject.recordStarts).toBeUndefined();
    expect(lacks).toEqual([[{ what: 'sequences', role: 'subject', name: 's.fa', size: 8, why }]]);
    // Saved again, the file has the text of the query, and it is not the subject's still.
    const [again] = await open(await fileOf(loaded));
    expect(again!.snapshot.subject.notHeld).toEqual({ size: 8, why });
    // Both texts, each at the other's place.
    const crossed = await reopened([run], (text) => text.replace('"text":1', '"text":0').replace('"text":2', '"text":1').replace('"text":0', '"text":2'));
    expect(crossed.lacks[0]!.map((item) => item.what === 'sequences' && item.role)).toEqual(['query', 'subject']);
  });

  it('open beside a run whose text does not give its records, in any order, with one scan of each text', async () => {
    const run = await plain('blastn');
    const other = { ...run, snapshot: { ...run.snapshot, number: 9, query: { ...run.snapshot.query, records: recordKeys([{ id: 'q', length: 5 }]) } } };
    const third = { ...other, snapshot: { ...other.snapshot, number: 10 } };
    for (const runs of [[run, other, third], [other, third, run]]) {
      const { loaded, readers } = await reopened(runs);
      expect(loaded.map(({ snapshot }) => [snapshot.number, snapshot.query.notHeld?.why, snapshot.query.bytes.length, snapshot.subject.bytes.length])).toEqual(
        runs.map(({ snapshot }) => [snapshot.number, ...(snapshot.number === run.snapshot.number ? [undefined, 8] : ['record 1 is "q" (length 5) in the record table, but the engine read "q" (length 4)', 0]), 8]),
      );
      expect(readers).toEqual(['blastn query', 'blastn subject']);
    }
  });

  it('open without a text that the reader refuses, but not when the reading itself failed', async () => {
    const run = await plain('blastn');
    const failing = (name: string): SessionSink['scan'] => (by, text) =>
      by.role === 'query' ? Promise.reject(Object.assign(new Error('no FASTA'), { name })) : sink.scan(by, text);
    const { loaded } = await reopened([run], undefined, failing('EngineCallError'));
    expect(loaded[0]!.snapshot.query.notHeld).toEqual({ size: 8, why: 'no FASTA' });
    expect(loaded[0]!.snapshot.subject.notHeld).toBeUndefined();
    // Saved again, the text is one that the session does not have.
    const [again] = await open(await fileOf(loaded));
    expect(again!.snapshot.query.notHeld).toEqual({ size: 8 });
    for (const name of ['AbortError', 'EngineAllocationError', 'Error']) await expect(reopened([run], undefined, failing(name))).rejects.toThrow('no FASTA');
  });

  it('have their texts read by the program that searched, which a search strategy file names', async () => {
    const run = await plain('blastn');
    expect((await reopened([{ ...run, record: { program: 'tblastx' } }])).readers).toEqual(['tblastx query', 'tblastx subject']);
  });

  it('have no places for records that the engine read otherwise than the input lists them', async () => {
    const run = await plain('blastn');
    const assembled = { ...run.snapshot.query, assembled: true as const, records: keys('part1') };
    const { loaded } = await reopened([{ ...run, snapshot: { ...run.snapshot, query: assembled }, record: { readRecords: { query: keys('q') } } }]);
    expect(loaded[0]!.snapshot.query).toMatchObject({ records: { count: 1 }, bytes: { length: 8 } });
    expect(loaded[0]!.snapshot.query.recordStarts).toBeUndefined();
    expect(loaded[0]!.snapshot.subject.recordStarts).toEqual(new Float64Array([0]));
  });

  it('keep the subjects that they found as queries, and the manifest no list that grows with a run', async () => {
    const run = await plain('blastp');
    const ids = Array.from({ length: 5000 }, (_, k) => `s${k}`);
    const subject = await input('s.fa', ids.map((id) => `>${id}\nACGT\n`).join(''), reader('blastp', 'subject'));
    const files = Array.from({ length: 3000 }, (_, k) => ({ name: `nt.${k}.nsq`, size: k, lastModified: k }));
    const database = { name: 'nt', kind: 'nucleotide', fileCount: 3000, totalBytes: 9, files, taxdb: false, sqlite: false } as const;
    const foundIn = (positions: readonly number[], number: number): SavedRun => ({
      ...run,
      snapshot: { ...run.snapshot, number, subject },
      record: { shownIds: { query: idsOf('q'), subject: idsOf(...ids), foundIds: Object.fromEntries(positions.map((at) => [at, `é${at}`])), subjectLengths: Object.fromEntries(positions.map((at) => [at, at + 7])) } },
    });
    const runs = [foundIn([2, 4999], 1), foundIn(ids.map((_, k) => k), 2)];
    expect((await open(await fileOf(runs))).map(kept)).toEqual(runs.map(kept));
    const size = (list: readonly SavedRun[]) => JSON.stringify(savedSession(list, { app, savedAt: 1, sequences: true }).manifest).length;
    expect(size([runs[1]!]) - size([runs[0]!])).toBeLessThan(20);
    const searched = await Promise.all([1, 2, 3].map(async (number): Promise<SavedRun> => ({
      ...run, snapshot: { ...run.snapshot, number, argv: ['blastp', '-query', 'q.fa', '-db', 'nt'], subject: await input('subject.fa', ''), database: { ...database, files: [...files] }, filteringDb: { ...database, name: 'rep' } },
    })));
    expect(size(searched) - size(searched.slice(0, 1))).toBeLessThan(3000);
    expect((await open(await fileOf(searched))).map(kept)).toEqual(searched.map(kept));
    // Two databases: each run has its own one's files.
    const second = searched[1]!;
    const other = { ...second, snapshot: { ...second.snapshot, database: { ...database, files: files.slice(0, 2), fileCount: 2 } } };
    expect((await open(await fileOf([searched[0]!, other]))).map(kept)).toEqual([searched[0]!, other].map(kept));
  });

  it('are refused with found subjects at positions that they do not have', async () => {
    const run = await plain('blastp');
    const found = { ...run, record: { shownIds: { query: idsOf('q'), subject: idsOf('s'), foundIds: { 0: 'x' }, subjectLengths: { 0: 9 } } } };
    const at = 'run1.found 8\n';
    const position = (bytes: string) => reopened([found], (text) => text.replace(at + '\0'.repeat(8), () => at + bytes));
    await expect(position('\0'.repeat(8))).resolves.toBeDefined();
    // 1, 0.5 and -1.
    for (const [bytes, value] of [['\0\0\0\0\0\0\xf0\x3f', '1'], ['\0\0\0\0\0\0\xe0\x3f', '0.5'], ['\0\0\0\0\0\0\xf0\xbf', '-1']] as const) {
      await expect(position(bytes)).rejects.toThrow(`block "run1.found" gives subject 1 the position ${value}, not one of the 1 subject records`);
    }
    const { shownIds } = found.record;
    const halved = { ...found, record: { shownIds: { query: shownIds.query, subject: shownIds.subject, foundIds: { 0: 'x' } } } };
    const { leftOut } = await sessionToSave([halved], { app, savedAt: 1, sequences: true }, () => Promise.reject(new Error('not read')));
    expect(leftOut).toEqual([{ number: run.snapshot.number, problem: `its subject record 0 was found as a query without its length` }]);
  });

  it('keep the IDs of a table whose memory has more bytes than its records', async () => {
    const run = await plain('blastn');
    const { count, lengths, idBytes, idEnds } = run.snapshot.query.records;
    const wider = { count, lengths, idBytes: new Uint8Array([...idBytes, 1, 2, 3]), idEnds };
    const [loaded] = await open(await fileOf([{ ...run, snapshot: { ...run.snapshot, query: { ...run.snapshot.query, records: wider } } }]));
    expect(loaded!.snapshot.query.records.idBytes).toEqual(idBytes);
  });

  it('are given by a result of the Data worker whose every field the file has', () => {
    // A field that is added to `ResultSetRef` and not to RESULT_FIELDS does not compile here.
    const rules: Record<Exclude<keyof ResultSetRef, 'runId' | 'byteLengths' | 'archiveByteLength'>, string> = RESULT_FIELDS;
    expect(Object.keys(rules).sort()).toEqual(['archiveLost', 'failed', 'hitCount']);
  });

  it('are not there before the whole file is read, the checksum of gzip included', async () => {
    const run = await plain('blastn');
    async function* one(): AsyncGenerator<Uint8Array> { yield await fileOf([run]); }
    const gz: Uint8Array[] = [];
    for await (const piece of browserCompression.gzip(one())) gz.push(piece);
    const whole = new Uint8Array(await new Blob(gz as BlobPart[]).arrayBuffer());
    const load = (bytes: Uint8Array) => openSession(browserCompression.gunzip(new Blob([bytes as BlobPart])), sink);
    await expect(load(whole)).resolves.toBeDefined();
    const wrong = whole.slice();
    wrong[wrong.length - 8]! ^= 1;
    for (const bytes of [wrong, whole.slice(0, -1), whole.slice(0, -4), whole.slice(0, -8), bytesOf('>q\nACGT\n')]) {
      await expect(load(bytes)).rejects.toThrow('is not a LOSAT Web session file, or it is damaged or incomplete');
    }
    // A container that ends early inside whole gzip data, at any of its last blocks.
    const container = await fileOf([run]);
    for (const end of [container.length - 1, container.length - 40, container.length >> 1]) {
      await expect(open(container.slice(0, end)), `${end} bytes`).rejects.toThrow('The session file is incomplete');
    }
  });

  it('cost nothing of the memory before the storage has room, and where the tab cannot hold them', async () => {
    const run = await plain('blastn');
    const asked: number[] = [];
    let stored = 0;
    const no = { begin: (manifest: SessionManifest) => (asked.push(manifest.runs.length), Promise.reject(new Error('too large'))), store: () => (stored++, Promise.resolve()) };
    await expect(open(await fileOf([run]), no)).rejects.toThrow('too large');
    expect([asked, stored]).toEqual([[1], 0]);
    const huge = await fileOf([run]).then((bytes) => new TextDecoder('latin1').decode(bytes));
    const lying = huge.replace('"ids":2,', `"ids":${2 ** 52},`);
    const manifest = /manifest (\d+)/.exec(huge)![1]!;
    const file = lying.replace(manifest, String(Number(manifest) + lying.length - huge.length));
    await expect(open(bytesOf(file))).rejects.toThrow(/^This browser tab has no memory for the .+ of its sequences and files\.$/);
    // The storage is asked first.
    await expect(open(bytesOf(file), no)).rejects.toThrow('too large');
  });

  it('are named and left out when they would not open again, and the others are saved', async () => {
    const hits = lines([hsp({ q_end: 0 })]);
    const good = await plain('blastn', { result: { hitCount: 1, failed: [] }, blocks: blocksOf({ out6: 6, hits: hits.length }) });
    const bad = { ...(await plain('blastn')), result: { hitCount: 1, failed: [] }, blocks: blocksOf({ hits: hits.length }) };
    const scored = await plain('blastn', { blocks: blocksOf({ scores: 3 }) });
    const named = await plain('blastp');
    const wrongArgv = { ...named, snapshot: { ...named.snapshot, argv: ['blastp', '-query', 'x', '-subject', 's.fa'] } };
    const stream = (run: SavedRun, { block }: { readonly block: { readonly kind: string; readonly stream?: string } }, start: number, end: number) =>
      Promise.resolve(block.stream === 'scores' ? bytesOf('{}\n') : bytesOf(run === good ? hits : hits.replace('"rank":0', '"rank":7')).slice(start, end));
    const { session, leftOut } = await sessionToSave([bad, good, scored, wrongArgv], { app, savedAt: 1, sequences: true }, stream);
    expect(session!.manifest.runs.map(({ number }) => number)).toEqual([good.snapshot.number]);
    expect(leftOut).toEqual([
      { number: bad.snapshot.number, problem: `its hits has a HSP record 1 that has rank 7, not 0, the next one of its query and round` },
      { number: scored.snapshot.number, problem: `its scores has a line 1 that has no q_idx` },
      { number: named.snapshot.number, problem: `its argv[2] is "x", not "q.fa", as the run's program and inputs give it` },
    ]);
  });

  it('are left out where the storage has fewer HSP records than the run counted, and no saving goes on after a cancel', async () => {
    const hits = lines([hsp({ query_aligned: 'A'.repeat(500) })]);
    const short = await plain('blastn', { result: { hitCount: 2, failed: [] }, blocks: blocksOf({ hits: hits.length }) });
    const options = { app, savedAt: 1, sequences: true };
    const { session, leftOut } = await sessionToSave([short], options, (_, __, start, end) => Promise.resolve(bytesOf(hits).slice(start, end)));
    expect([session, leftOut.map(({ problem }) => problem)]).toEqual([undefined, ['its hits has 1 HSP records, but the manifest gives 2']]);
    const cancelled = Object.assign(new Error('cancelled'), { name: 'AbortError' });
    await expect(sessionToSave([short, await plain('blastn')], options, () => Promise.reject(cancelled))).rejects.toBe(cancelled);
  });

  it('keep their numbers and their groups, but for a number that the session has', async () => {
    const group = (groupId: string, position: number) => ({ groupId, position, size: 2 });
    const runs = await Promise.all([group('a', 1), group('b', 1), group('a', 2)].map(async (one, k) => {
      const run = await plain('blastn');
      return { ...run, snapshot: { ...run.snapshot, number: k + 1, group: one } };
    }));
    const loaded = await open(await fileOf(runs), {}, new Set([2, 7]));
    expect(loaded.map(({ snapshot }) => snapshot.number)).toEqual([1, 8, 3]);
    const [a, b, c] = loaded.map(({ snapshot }) => snapshot.group!.groupId);
    expect(a).toBe(c);
    expect(a).not.toBe(b);
  });

  it('say what the file does not have of them, and where their records are', async () => {
    const full = await fullRun();
    const { snapshot, record, result, blocks, madeOutputs } = full;
    const without: SavedRun = { snapshot, record, result, blocks, madeOutputs: madeOutputs! };
    const lacks = (run: SavedRun, sequences: boolean) => {
      const { manifest } = savedSession([run], { app, savedAt: 1, sequences });
      return notInFile(manifest, manifest.runs[0]!);
    };
    const files = [['-phi_pattern', 'f'], ['-gilist', 'f'], ['-window_masker_taxid', '9606'], ['-import_search_strategy', 's']].map(([flag, name]) => ({ flag, name }));
    const always = [{ what: 'database', name: 'my dbs/nt' }, { what: 'database', name: snapshot.filteringDb!.name, repeats: true }, { what: 'files', files }, { what: 'made-outputs', count: 2 }];
    expect(lacks(full, true)).toEqual(always);
    // A database that a run of the page made is on no disk.
    const { manifest } = savedSession([full], { app, savedAt: 1, sequences: true });
    const made = notInFile(manifest, manifest.runs[0]!, { snapshot: { database: { ...snapshot.database!, madeBy: 1 }, filteringDb: { ...snapshot.filteringDb!, madeBy: 2 } } });
    expect(made.slice(0, 2)).toEqual([{ ...always[0], madeBy: 1 }, { ...always[1], madeBy: 2 }]);
    // The empty subject of a -db run is not a text that was left out.
    expect(lacks(without, false)).toEqual([{ what: 'sequences', role: 'query', name: 'q.fa', size: full.snapshot.query.bytes.length }, ...always.slice(0, 2), { what: 'files', files: [...files, { flag: '-conffile', name: 'c' }] }, always.at(-1)]);
    expect(lacks(await plain('blastn'), true)).toEqual([]);
    const [loaded] = await open(await fileOf([await plain('blastn')]));
    expect(loaded!.snapshot.query.recordStarts).toEqual(new Float64Array([0]));
  });
});
