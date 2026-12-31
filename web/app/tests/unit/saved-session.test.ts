// The session file (domain/saved-session.ts, saved-session-reader.ts, saved-session-blocks.ts; docs/web/session_file.md).
import { describe, expect, it } from 'vitest';
import { browserCompression } from '../../src/infra/browser/compression';
import { BlockChecks } from '../../src/domain/saved-session-blocks';
import { checkManifest, MOST_TEXT, SESSION_LIMITS, sessionFileName, writeSession, type PlacedBlock, type SessionLimits, type SessionRun, type SessionStream } from '../../src/domain/saved-session';
import { SessionFileReader, type SessionEvent } from '../../src/domain/saved-session-reader';
import { BLOCKS, bytesOf, container, hsp, MANIFEST, readBlock, RUN_1, RUN_2, SHA } from './saved-session-cases';

type Json = Record<string, unknown>;
/** The manifest as parsed JSON, with the value at `path` replaced, or removed where it is undefined. */
function manifestWith(path: string, value: unknown): unknown {
  const root = JSON.parse(JSON.stringify(MANIFEST)) as Json;
  const keys = path.split('.');
  const last = keys.pop()!;
  const at = keys.reduce<Json>((node, key) => node[key] as Json, root);
  if (value === undefined) delete at[last];
  else at[last] = value;
  return root;
}
const refusal = (path: string, value: unknown, limits?: SessionLimits): string => {
  try {
    checkManifest(manifestWith(path, value), limits);
  } catch (error) {
    return (error as Error).message;
  }
  return 'accepted';
};
const limited = (over: Partial<SessionLimits>): SessionLimits => ({ ...SESSION_LIMITS, ...over });

function readAll(bytes: Uint8Array, piece = bytes.length, limits?: SessionLimits): SessionEvent[] {
  const reader = new SessionFileReader(limits);
  const events: SessionEvent[] = [];
  for (let at = 0; at < bytes.length; at += piece) {
    for (const event of reader.push(bytes.slice(at, at + piece))) events.push(event);
  }
  reader.finish();
  return events;
}
const replaced = (bytes: Uint8Array, from: string, to: string): Uint8Array => {
  const text = new TextDecoder().decode(bytes);
  expect(text).toContain(from);
  return bytesOf(text.replace(from, () => to));
};

describe('a session file that is written and read', () => {
  it.each([1, 7, 4096])('gives every field and block back, read %i bytes at a time', async (piece) => {
    const events = readAll(await container(), piece);
    expect(events[0]).toEqual({ type: 'manifest', manifest: MANIFEST });
    const blocks: Record<string, string> = {};
    const decoder = new TextDecoder();
    for (const event of events) if (event.type === 'data') blocks[event.block.name] = (blocks[event.block.name] ?? '') + String.fromCharCode(...event.bytes);
    for (const [name, value] of Object.entries(BLOCKS)) {
      expect(decoder.decode(Uint8Array.from(blocks[name] ?? '', (c) => c.charCodeAt(0))), name).toBe(value);
    }
    expect(events.flatMap((event) => (event.type === 'block-end' ? [event.block.name] : []))).toEqual(Object.keys(BLOCKS));
  });

  it('is not written over a limit, or from a block of another length', async () => {
    const drain = async (blocks: AsyncIterable<Uint8Array>) => {
      let length = 0;
      for await (const block of blocks) length += block.length;
      return length;
    };
    const size = JSON.stringify(MANIFEST).length;
    await expect(drain(writeSession(MANIFEST, readBlock, limited({ manifestBytes: size })))).resolves.toBeGreaterThan(size);
    await expect(drain(writeSession(MANIFEST, readBlock, limited({ manifestBytes: size - 1 })))).rejects.toThrow('cannot be saved');
    await expect(drain(writeSession(MANIFEST, () => Promise.resolve(new Uint8Array(1))))).rejects.toThrow('gave 1 bytes');
    await expect(drain(writeSession({ ...MANIFEST, savedAt: 0.5 }, readBlock))).rejects.toThrow('savedAt is not a time');
  });

  it('is named by the time only', () => {
    expect(sessionFileName(new Date(2026, 11, 1, 2, 3, 4).getTime())).toBe('losat-session-20261201-020304.losat-session.gz');
  });
});

describe('gzip', () => {
  async function* parts(count: number, bytes: Uint8Array): AsyncGenerator<Uint8Array> {
    for (let k = 0; k < count; k++) yield await Promise.resolve(bytes);
  }
  const blobOf = async (blocks: AsyncIterable<Uint8Array>) => {
    const held: Uint8Array[] = [];
    for await (const block of blocks) held.push(block);
    return new Blob(held as BlobPart[]);
  };

  it('writes and reads a session', async () => {
    const bytes = await container();
    const file = await blobOf(browserCompression.gzip(parts(1, bytes)));
    expect([...new Uint8Array(await file.arrayBuffer()).subarray(0, 2)]).toEqual([0x1f, 0x8b]);
    expect(new Uint8Array(await (await blobOf(browserCompression.gunzip(file))).arrayBuffer())).toEqual(bytes);
    await expect(blobOf(browserCompression.gunzip(file.slice(0, file.size - 9)))).rejects.toThrow();
  });

  it('takes blocks that are written into the same memory again', async () => {
    const block = new Uint8Array(1000);
    async function* again(): AsyncGenerator<Uint8Array> {
      for (let k = 1; k <= 50; k++) yield await Promise.resolve(block.fill(k));
    }
    const back = new Uint8Array(await (await blobOf(browserCompression.gunzip(await blobOf(browserCompression.gzip(again()))))).arrayBuffer());
    expect(Array.from({ length: 50 }, (_, k) => new Set(back.subarray(k * 1000, k * 1000 + 1000)))).toEqual(Array.from({ length: 50 }, (_, k) => new Set([k + 1])));
  });

  it('throws the error of its blocks, and ends them when it is left early', async () => {
    async function* failing(): AsyncGenerator<Uint8Array> {
      yield await Promise.resolve(new Uint8Array(10));
      throw new Error('the run is gone');
    }
    await expect(blobOf(browserCompression.gzip(failing()))).rejects.toThrow('the run is gone');
    let ended = false;
    async function* endless(): AsyncGenerator<Uint8Array> {
      try {
        for (;;) yield await Promise.resolve(crypto.getRandomValues(new Uint8Array(65_536)));
      } finally {
        ended = true;
      }
    }
    for await (const piece of browserCompression.gzip(endless())) {
      expect(piece.length).toBeGreaterThan(0);
      break;
    }
    expect(ended).toBe(true);
  });

  it('stops a small file that inflates past the length that a block states', async () => {
    const start = replaced(await container(), `run1.diagnostics ${RUN_1.blocks.diagnostics}\n${BLOCKS['run1.diagnostics']!}\n`, `run1.diagnostics ${RUN_1.blocks.diagnostics}\n`);
    const at = new TextDecoder().decode(start).indexOf('run1.diagnostics');
    const head = start.slice(0, bytesOf(new TextDecoder().decode(start).slice(0, at)).length + 'run1.diagnostics 12\n'.length);
    async function* bomb(): AsyncGenerator<Uint8Array> {
      yield head;
      yield* parts(64, new Uint8Array(1024 * 1024));
    }
    const file = await blobOf(browserCompression.gzip(bomb()));
    expect(file.size).toBeLessThan(200_000);
    const reader = new SessionFileReader();
    let taken = 0;
    const load = async () => {
      for await (const bytes of browserCompression.gunzip(file)) {
        taken += bytes.length;
        reader.push(bytes);
      }
    };
    await expect(load()).rejects.toThrow('block "run1.diagnostics" is longer than the 12 bytes');
    expect(taken).toBeLessThan(1024 * 1024);
  });
});

describe('a container that is refused', () => {
  it.each([
    ['another file', () => bytesOf('>seq1\nACGT\n'), 'This is not a LOSAT Web session file (its first line is ">seq1"'],
    ['a long first line', () => bytesOf('A'.repeat(65)), 'its first line is not'],
    ['no bytes', () => new Uint8Array(0), 'it is empty'],
    ['a newer container', () => bytesOf('LOSAT-WEB-SESSION 2\n'), 'saved by a newer LOSAT Web'],
  ])('%s', (_, bytes, message) => {
    expect(() => readAll(bytes())).toThrow(message);
  });

  it('blocks out of their order, of another length, repeated or missing', async () => {
    const bytes = await container();
    const out6 = `run1.out6 6\n${BLOCKS['run1.out6']!}\n`;
    const out7 = `run1.out7 9\n${BLOCKS['run1.out7']!}\n`;
    expect(() => readAll(replaced(bytes, out6 + out7, out7 + out6))).toThrow('block "run1.out7" comes after block "run1.out0", where block "run1.out6" belongs');
    expect(() => readAll(replaced(bytes, out6, out6 + out6))).toThrow('where block "run1.out7" belongs');
    expect(() => readAll(replaced(bytes, 'run1.out6 6', 'run1.out6 7'))).toThrow('has 7 bytes, but the manifest gives 6');
    expect(() => readAll(replaced(bytes, out6, `run1.out6 6\n${BLOCKS['run1.out6']!}x\n`))).toThrow('longer than the 6 bytes');
    expect(() => readAll(replaced(bytes, out7, ''))).toThrow('where block "run1.out7" belongs');
    expect(() => readAll(bytesOf(`${new TextDecoder().decode(bytes)}x`))).toThrow('bytes after its end line');
    expect(() => readAll(replaced(bytes, 'run1.out6 6\n', `run1.out6 ${' '.repeat(60)}\n`))).toThrow('longer than 64 bytes');
  });

  it('a file cut at any byte', async () => {
    const bytes = await container();
    for (let end = 0; end < bytes.length; end += end < 200 || end > bytes.length - 2500 ? 1 : 97) {
      expect(() => readAll(bytes.slice(0, end)), `${end} bytes`).toThrow(/incomplete|ends inside its first line|is empty/);
    }
  });

  it('a manifest over its bytes, before it is read', async () => {
    const bytes = await container();
    const size = JSON.stringify(MANIFEST).length;
    expect(readAll(bytes, 100, limited({ manifestBytes: size })).length).toBeGreaterThan(0);
    const reader = new SessionFileReader(limited({ manifestBytes: size - 1 }));
    expect(() => reader.push(bytes.slice(0, 40))).toThrow(`has ${size} bytes, more than the ${size - 1}`);
    // The limit of the page: what a tab can parse before the user is asked.
    expect(() => new SessionFileReader().push(bytesOf(`LOSAT-WEB-SESSION 1\nmanifest ${2 ** 24 + 1}\n`))).toThrow('has 16777217 bytes, more than the 16777216 that LOSAT Web reads');
    expect(() => new SessionFileReader().push(bytesOf(`LOSAT-WEB-SESSION 1\nmanifest ${2 ** 24}\n`))).not.toThrow();
  });

  it('a manifest that is not UTF-8 text or not JSON, with what the browser found', () => {
    const start = bytesOf('LOSAT-WEB-SESSION 1\nmanifest 2\n');
    expect(() => readAll(new Uint8Array([...start, 0xff, 0x7d, 0x0a]))).toThrow('The session file is damaged: block "manifest" is not UTF-8 text.');
    expect(() => readAll(new Uint8Array([...start, ...bytesOf('{x\n')]))).toThrow(/^The session file is damaged: block "manifest" is not JSON \([^[].*JSON.*\)\.$/);
  });

  it('takes nothing after a refusal', () => {
    const reader = new SessionFileReader();
    expect(() => reader.push(bytesOf('x\n'))).toThrow();
    expect(() => reader.push(bytesOf('LOSAT-WEB-SESSION 1\n'))).toThrow('damaged');
    expect(() => reader.finish()).toThrow('damaged');
  });
});

describe('a manifest that is refused', () => {
  it('an unknown field at any level, and another format or schema', () => {
    for (const path of ['x', 'app.x', 'runs.0.x', 'runs.0.query.x', 'inputs.0.x', 'tables.0.x', 'databaseFiles.0.0.x', 'runs.0.record.shownIds.found.x', 'runs.0.query.reader.x', 'runs.0.record.x', 'runs.0.result.x', 'runs.0.blocks.x', 'runs.1.database.x', 'runs.0.windowMasker.origin.x']) {
      expect(refusal(path, 1), path).toContain('is not a field of a session file (schema 1)');
    }
    expect(refusal('format', 'other')).toContain('format is not "losat-web-session"');
    expect(refusal('schema', 2)).toContain('saved by a newer LOSAT Web');
    expect(refusal('schema', 0)).toContain('schema is 0, not 1');
    expect(refusal('runs.0.record.error', 'x')).toContain('runs[0].record.error is not a field');
  });

  it.each([
    ['runs.0.program', 'megablast', 'is not one of'],
    ['runs.0.task', '../x', 'is not the name of a task'],
    ['runs.0.argv.0', 'blastp', 'argv[0] is "blastp", not "blastn"'],
    ['runs.0.argv.2', 'other.fa', 'argv[2] is "other.fa", not "q.fa"'],
    ['runs.1.argv.3', '-subject', 'argv[3] is "-subject", not "-db"'],
    ['runs.1.argv.4', 'other', 'argv[4] is "other", not "mydb/nr"'],
    ['runs.1.database', undefined, 'argv[3] is "-db", not "-subject"'],
    ['runs.1.database.name', 'a"b', 'database.name is not a name that -db can carry'],
    ['runs.0.argv', ['blastn', '-task', 'megablast', '-query', 'q.fa', '-subject', 's.fa'], 'argv[1] is "-task", not "-query"'],
    ['runs.0.argv.6', 'a\0b', 'has a NUL character'],
    ['runs.0.query.reader.role', 'subject', 'is not one of "query"'],
    ['runs.0.query.reader.program', 'blastp', 'is not one of "blastn"'],
    ['runs.0.query.reader', undefined, 'runs[0].query.reader is missing for an input that is not empty'],
    ['runs.1.query.text', 1, 'runs[1].query.reader is missing for an input that is not empty'],
    ['runs.1.database.files', 2, 'is 2, but the file has 1 lists of database files'],
    ['runs.1.subject.records', 2, 'runs[1].subject.reader is missing for an input that is not empty'],
    ['runs.0.windowMasker.origin.url', 'ftp.ncbi.nlm.nih.gov', 'is not an https address'],
    ['runs.0.windowMasker.origin.url', 'javascript:x', 'is not an https address'],
    ['runs.0.windowMasker.origin.taxid', 2 ** 31, 'is not a taxonomy ID'],
    ['runs.0.windowMasker.origin', { kind: 'made', taxid: 1, made: { run: 1, argv: [2], inputs: [], engineBuild: '', madeAt: 1 } }, 'does not say how the counts were made'],
    ['runs.0.queuedAt', 9e15, 'is not a time'],
    ['runs.1.number', 3, 'is 3, as that of an earlier run'],
    ['runs.1.group', { index: 1, position: 1, size: 2 }, 'is not one that the earlier runs of group 1 leave'],
    ['runs.1.group', { index: 1, position: 2, size: 7 }, 'is not one that the earlier runs of group 1 leave'],
    ['runs.0.files.0.option', 'out', 'is not an option that names a file'],
    ['inputs.0.sha256', SHA.toUpperCase(), 'is not a SHA-256'],
    ['inputs.0.size', SESSION_LIMITS.inputBytes + 1, 'more than'],
    ['tables.0.records', 7, 'which 6 bytes of IDs cannot be'],
    ['runs.0.query.text', 4, 'is 4, but the file has 3 inputs'],
    ['runs.0.query.records', 7, 'is 7, but the file has 6 record tables'],
    ['runs.0.query.records', 3, 'a table without the lengths'],
    ['runs.1.query', { ...RUN_1.query, name: 'query.fa', reader: { ...RUN_1.query.reader!, program: 'psiblast' } }, 'is not empty in a run of -in_pssm'],
    ['runs.1.subject', { ...RUN_1.subject, reader: { ...RUN_1.subject.reader!, program: 'psiblast' } }, 'is not empty in a run of -db'],
    ['runs.0.query.from.0.records', 1, 'holds 1 records, but'],
    ['runs.0.record.shownIds.subject', 0, 'is 0, not 1 or more'],
    ['runs.0.record.shownIds.query', 4, 'is 4, a table of 1 records, but the run searched 2'],
    ['runs.0.record.shownIds.subject', 3, 'is 3, a table of 2 records, but the run searched 1'],
    ['runs.0.record.shownIds.found', { records: 4, count: 1 }, 'a table without the lengths'],
    ['runs.0.record.shownIds.found', { records: 6, count: 2 }, 'is 2, but table 6 has 1 records'],
    ['runs.0.windowMasker.ends', '1-2', 'is not a SHA-256'],
    ['runs.0.record.threads', 0, 'is 0, not 1 or more'],
    ['runs.0.record.fileWait', { from: 1250 }, 'runs[0].record.fileWait.to is missing'],
    ['runs.0.record.fileWait.to', 'later', 'runs[0].record.fileWait.to'],
    ['runs.0.record.uncheckedFiles', [], 'runs[0].record.uncheckedFiles names no file'],
    ['runs.0.record.uncheckedFiles', [7], 'runs[0].record.uncheckedFiles[0]'],
    ['runs.0.result.hitCount', 4000, 'more HSP records than'],
    ['runs.0.result.failed.0.output', 6, 'has no empty block "out6"'],
    ['runs.0.result.archiveLost', { reason: 'storage-full' }, 'has a block "arch"'],
    ['runs.1.result.archiveLost', { reason: 'storage-full', error: 'nowhere' }, 'that the storage had no room for'],
    ['runs.0.result.failed.1', { output: 4, error: 'run' }, 'is 4 a second time'],
    ['runs.1.result.archiveLost', { reason: 'failed' }, 'is not a place of messages'],
    ['runs.0.blocks.hits', undefined, 'is missing'],
    ['runs.0.blocks.out0', 2 ** 53, 'is not a whole number'],
    ['runs.0.blocks.out0', Number.MAX_SAFE_INTEGER, '2^53 bytes or more'],
    ['runs.0.printed', 5, 'is given for a run that searched'],
    ['runs.0.supplied', { roles: ['database'], program: 'blastn' }, 'supplied.roles[0] is not one of'],
    ['runs.0.supplied', { roles: ['query', 'query'], program: 'blastn' }, 'supplied.roles names an input twice'],
    ['runs.0.supplied', { roles: ['query'] }, 'supplied.program is missing'],
    ['runs.0.supplied', { roles: [], program: 'megablast' }, 'supplied.program is not one of'],
    ['runs.0.supplied', { roles: ['query'], program: 'blastn' }, 'argv[1] is "-query", not "-subject"'],
    ['runs.0.supplied', { roles: [], program: 'blastx' }, 'query.reader.program is not one of "blastx"'],
    ['runs.0.supplied', { roles: ['query'], program: 'blastn', queryRange: { from: 0 } }, 'supplied.queryRange.from is'],
    ['runs.0.supplied', { roles: ['query'], program: 'blastn', queryRange: { from: 1, to: 2.5 } }, 'supplied.queryRange.to is'],
    ['runs.0.supplied', { roles: ['subject'], program: 'blastn', queryRange: { from: 1 } }, 'supplied.queryRange is given for a query'],
    ['runs.0.supplied', { roles: [], program: 'blastn', name: 'x' }, 'supplied.name is not a field'],
    ['runs.1.supplied', { roles: ['subject'], program: 'psiblast' }, 'is given for a run that took no such input from a search strategy file'],
    ['runs.0.group.position', 3, "past the group's size 2"],
    ['runs', [], 'is empty'],
  ])('%s = %j', (path, value, message) => {
    expect(refusal(path, value)).toContain(message);
  });

  it('an input just over the most that a search has', () => {
    expect(refusal('inputs.0.size', SESSION_LIMITS.inputBytes)).toBe('accepted');
  });

  it.each([
    ['a database file dated before 1970', 'databaseFiles.0.0.lastModified', -3_600_000],
    ['a counts file dated before 1970', 'runs.0.windowMasker.lastModified', -1],
    ['a long list of IDs in the argv', 'runs.0.argv.6', '9606,'.repeat(4000)],
    ['many words in the argv', 'runs.0.argv', [...RUN_1.argv, ...Array.from({ length: 5000 }, () => 'x')]],
    ['a long ID among those left out', 'runs.0.query.from.0.leftOut.0', 'x'.repeat(50_000)],
    ['a long name', 'runs.0.files.0.name', 'x'.repeat(5000)],
    ['a negative taxonomy ID', 'runs.0.windowMasker.origin.taxid', -5],
    ['more runs than a thousand', 'runs', Array.from({ length: 1500 }, (_, k) => ({ ...RUN_2, number: k + 1 }))],
  ])('not for what a run can have: %s', (_, path, value) => {
    expect(refusal(path, value)).toBe('accepted');
  });
});

describe('the HSP records of a loaded run', () => {
  /** Why a block with these lines is refused, given in pieces of a few bytes. */
  const refused = (stream: SessionStream, text: string, run: SessionRun, hitCount: number): string | undefined => {
    const checks = new BlockChecks({ ...MANIFEST, runs: [{ ...run, result: { ...run.result, hitCount } }] });
    const bytes = bytesOf(text);
    const placed: PlacedBlock = { name: `run1.${stream}`, block: { kind: 'stream', run: 1, stream }, length: bytes.length };
    try {
      for (let at = 0; at < bytes.length; at += 7) checks.take(placed, bytes.subarray(at, at + 7));
      checks.end(placed);
    } catch (error) {
      return (error as Error).message;
    }
    return undefined;
  };
  const problem = (records: readonly unknown[], run = RUN_1, count = records.length): string | undefined =>
    refused('hits', records.map((record) => `${typeof record === 'string' ? record : JSON.stringify(record)}\n`).join(''), run, count);

  it('are the records of the engine', () => {
    expect(problem([hsp(), hsp({ index: 1, rank: 1, later_field: 1 }), hsp({ index: 2, q_idx: 1, e_value: null, query_length: 5 })])).toBeUndefined();
    expect(problem([hsp({ s_idx: 0x7fff_ffff, round: 1 }), hsp({ index: 1, round: 2 })], RUN_2)).toBeUndefined();
  });

  it.each([
    ['s_idx that would wrap to 0', hsp({ s_idx: 2 ** 32 }), 'has s_idx 4294967296, not one of the 1 subject records'],
    ['q_idx past the records', hsp({ q_idx: 2 }), 'has q_idx 2, not one of the 2 query records'],
    ['a frame that would wrap to 1', hsp({ query_frame: 257 }), 'has query_frame 257'],
    ['a rank that would wrap to 0', hsp({ rank: 2 ** 32 }), 'has rank 4294967296'],
    ['a round that would wrap to 0', hsp({ round: 2 ** 32 }), 'has round 4294967296'],
    ['a coordinate past 2^53', JSON.stringify(hsp()).replace('"q_start":1,', '"q_start":1e300,'), 'has q_start 1e+300'],
    ['a coordinate that would wrap', hsp({ s_start: 2 ** 32 }), 'has s_start 4294967296'],
    ['a coordinate below 0', hsp({ s_start: -1 }), 'has s_start -1'],
    ['an occurrence that would wrap to 1', hsp({ occurrence: 2 ** 32 + 1 }), 'has occurrence 4294967297'],
    ['occurrences that are no list', hsp({ occurrence: 1, occurrences: 5 }), 'has occurrences 5'],
    ['a subject length as text', hsp({ subject_length: '5' }), 'has subject_length "5"'],
    ['a query length below 0', hsp({ query_length: -1 }), 'has query_length -1'],
    ['a coordinate over the most that its column holds, with the limit', hsp({ q_start: 2 ** 31 }), 'has q_start 2147483648, not a coordinate (a whole number from 0 to 2147483647)'],
    ['aligned rows that are no text', hsp({ subject_aligned: 4 }), 'has subject_aligned 4'],
    ['a heading past its output', hsp({ out0_subject: [0, 12] }), 'has out0_subject [0,12]'],
    ['a line that is not JSON', '{', 'HSP record 1 that is not JSON'],
    ['a blank line', '', 'HSP record 1 that is not JSON'],
    ['a byte order mark', `\uFEFF${JSON.stringify(hsp())}`, 'HSP record 1 that is not JSON'],
    ['a coordinate that is not a whole number', hsp({ q_start: 1.5 }), 'has q_start 1.5'],
    ['a coordinate as text', hsp({ q_end: '100' }), 'has q_end "100"'],
    ['a score too large for a number', JSON.stringify(hsp()).replace('"raw_score":100', '"raw_score":1e999'), 'has raw_score Infinity'],
    ['a range past its output', hsp({ out6: [0, 7] }), "the run's 6 bytes of outfmt 6"],
    ['a range backwards', hsp({ out0: [4, 0] }), "the run's 11 bytes of outfmt 0"],
    ['a missing field', hsp({ out0: undefined }), 'has no out0'],
    ['no object', '[]', 'is not a JSON object'],
  ])('%s', (_, record, message) => {
    expect(problem([record])).toContain(message);
  });

  it('can have a coordinate 0, as the engine writes it', () => {
    // BLASTP -ungapped -window_size 0, an HSP of length 0 at the first letter; BLASTN -db, an alignment left of its query record.
    expect(problem([hsp({ q_start: 1, q_end: 0, s_start: 1, s_end: 0 }), hsp({ index: 1, rank: 1, q_start: 0, q_end: 0 })])).toBeUndefined();
  });

  it('stand by index, and in each query and round by rank, and are as many as the manifest gives', () => {
    expect(problem([hsp(), hsp({ index: 1 })])).toContain('has rank 0, not 1, the next one of its query and round');
    expect(problem([hsp({ rank: 1 })])).toContain('has rank 1, not 0');
    expect(problem([hsp({ round: 1 }), hsp({ index: 1, rank: 1, round: 2 })], RUN_2)).toContain('has rank 1, not 0');
    expect(problem([hsp(), hsp({ rank: 1 })])).toContain('has index 0, not 1');
    expect(problem([hsp()], RUN_1, 3)).toContain('has 1 HSP records, but the manifest gives 3');
    expect(problem([hsp(), hsp({ index: 1, rank: 1 })], RUN_1, 1)).toContain('is more than the 1 of the manifest');
    expect(refused('hits', JSON.stringify(hsp()), RUN_1, 1)).toContain('ends inside a line');
  });

  it('are UTF-8 text, in lines that a browser can hold as one text', () => {
    const block = (length: number): PlacedBlock => ({ name: 'run1.hits', block: { kind: 'stream', run: 1, stream: 'hits' }, length });
    const checks = () => new BlockChecks(MANIFEST);
    expect(() => checks().take(block(3), new Uint8Array([0x22, 0xff, 0x0a]))).toThrow('HSP record 1 that is not JSON');
    // One line of more than 512 MB, from the same 8 MiB; what is kept of each piece is left out here.
    const letters = Object.assign(new Uint8Array(8 << 20).fill(0x78), { slice: () => new Uint8Array() });
    const line = checks();
    const pieces = Math.ceil(MOST_TEXT / letters.length);
    for (let k = 1; k < pieces; k++) line.take(block(2 ** 30), letters);
    line.take(block(2 ** 30), letters.subarray(0, MOST_TEXT - (pieces - 1) * letters.length));
    expect(() => line.take(block(2 ** 30), letters.subarray(0, 1))).toThrow(`has a HSP record 1 of more than ${MOST_TEXT} bytes`);
  });

  it('come with values of subjects that the run has', () => {
    const row = JSON.parse(BLOCKS['run1.scores']!) as Json;
    const scores = (over: Json) => refused('scores', `${JSON.stringify({ ...row, ...over })}\n`, RUN_1, 0);
    expect(scores({})).toBeUndefined();
    expect(scores({ text: null, round: 2, occurrence: 1 })).toBeUndefined();
    expect(scores({ s_idx: 1 })).toContain('has s_idx 1, not one of the 1 subject records of the run');
    expect(scores({ max_score: '1' })).toContain('has max_score "1"');
    expect(scores({ text: {} })).toContain('has no text.max_score');
    expect(scores({ round: 0 })).toContain('has round 0');
  });
});
