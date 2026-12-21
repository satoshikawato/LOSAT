// The session file (domain/saved-session.ts, saved-session-reader.ts, saved-hsp-records.ts; docs/web/session_file.md).
import { describe, expect, it } from 'vitest';
import { browserCompression } from '../../src/infra/browser/compression';
import { HspRecordCheck, hspRecordBounds } from '../../src/domain/saved-hsp-records';
import { checkCandidates, checkManifest, isGzip, SESSION_LIMITS, sessionFileName, writeSession, type SessionLimits } from '../../src/domain/saved-session';
import { SessionFileReader, type SessionEvent } from '../../src/domain/saved-session-reader';
import { BLOCKS, bytesOf, CANDIDATES, container, hsp, MANIFEST, readBlock, RUN_1, RUN_2, SHA } from './saved-session-cases';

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
  it.each([1, 7, 4096])('gives every field, block, candidate and note back, read %i bytes at a time', async (piece) => {
    const events = readAll(await container(), piece);
    expect(events[0]).toEqual({ type: 'manifest', manifest: MANIFEST });
    const blocks: Record<string, string> = {};
    const decoder = new TextDecoder();
    for (const event of events) if (event.type === 'data') blocks[event.block.name] = (blocks[event.block.name] ?? '') + String.fromCharCode(...event.bytes);
    for (const [name, value] of Object.entries(BLOCKS)) {
      expect(decoder.decode(Uint8Array.from(blocks[name] ?? '', (c) => c.charCodeAt(0))), name).toBe(value);
    }
    expect(events.filter((event) => event.type === 'run-end').map((event) => event.run)).toEqual([1, 2]);
    expect(events.at(-2)).toEqual({ type: 'candidates', candidates: [CANDIDATES[1], CANDIDATES[0]] });
    expect(events.at(-1)).toEqual({ type: 'end' });
  });

  it('has the candidates only when they are chosen', async () => {
    const bytes = await container({ ...MANIFEST, candidates: false }, null);
    expect(readAll(bytes).some((event) => event.type === 'candidates')).toBe(false);
    expect(new TextDecoder().decode(bytes)).not.toContain('keep');
    const disagree = writeSession({ ...MANIFEST, candidates: false }, CANDIDATES, readBlock).next();
    await expect(disagree).rejects.toThrow('do not agree');
  });

  it('is not written over a limit, or from a block of another length', async () => {
    const drain = async (blocks: AsyncIterable<Uint8Array>) => {
      let length = 0;
      for await (const block of blocks) length += block.length;
      return length;
    };
    const size = JSON.stringify(MANIFEST).length;
    await expect(drain(writeSession(MANIFEST, CANDIDATES, readBlock, { limits: limited({ manifestBytes: size }) }))).resolves.toBeGreaterThan(size);
    await expect(drain(writeSession(MANIFEST, CANDIDATES, readBlock, { limits: limited({ manifestBytes: size - 1 }) }))).rejects.toThrow('cannot be saved');
    await expect(drain(writeSession(MANIFEST, CANDIDATES, readBlock, { limits: limited({ candidatesBytes: 10 }) }))).rejects.toThrow('candidates and notes');
    await expect(drain(writeSession(MANIFEST, CANDIDATES, () => Promise.resolve(new Uint8Array(1))))).rejects.toThrow('gave 1 bytes');
  });

  it('is named by the time only', () => {
    expect(sessionFileName(new Date(2026, 11, 1, 2, 3, 4).getTime())).toBe('losat-session-20261201-020304.losat-session.gz');
    expect(isGzip(new Uint8Array([0x1f, 0x8b]))).toBe(true);
    expect(isGzip(bytesOf('LOSAT'))).toBe(false);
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
    expect(isGzip(new Uint8Array(await file.arrayBuffer()))).toBe(true);
    expect(new Uint8Array(await (await blobOf(browserCompression.gunzip(file))).arrayBuffer())).toEqual(bytes);
    await expect(blobOf(browserCompression.gunzip(file.slice(0, file.size - 9)))).rejects.toThrow();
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

  it('a manifest and candidates over their bytes, before they are read', async () => {
    const bytes = await container();
    const size = JSON.stringify(MANIFEST).length;
    expect(readAll(bytes, 100, limited({ manifestBytes: size })).length).toBeGreaterThan(0);
    const reader = new SessionFileReader(limited({ manifestBytes: size - 1 }));
    expect(() => reader.push(bytes.slice(0, 40))).toThrow(`has ${size} bytes, more than the ${size - 1}`);
    const candidates = bytesOf(JSON.stringify({ candidates: [CANDIDATES[1], CANDIDATES[0]].map((c) => ({ ...c })) })).length;
    expect(readAll(bytes, 100, limited({ candidatesBytes: candidates })).length).toBeGreaterThan(0);
    expect(() => readAll(bytes, 100, limited({ candidatesBytes: candidates - 1 }))).toThrow('block "candidates" has');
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
    for (const path of ['x', 'app.x', 'runs.0.x', 'runs.0.query.x', 'runs.0.query.records.x', 'runs.0.record.x', 'runs.0.result.x', 'runs.0.blocks.x', 'runs.1.database.x', 'runs.0.windowMasker.origin.x']) {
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
    ['runs.0.argv.2', 'other.fa', "is not the query's name"],
    ['runs.0.argv.3', '-db', 'does not begin with'],
    ['runs.1.database', undefined, 'does not begin with'],
    ['runs.0.query.sha256', SHA.toUpperCase(), 'is not a SHA-256'],
    ['runs.0.query.records.length', [1], 'has 2 items, but the run has 1'],
    ['runs.0.query.records.length.0', -1, 'is not a whole number'],
    ['runs.0.query.from.0.records', 1, 'holds 1 records, but'],
    ['runs.0.record.shownIds.subject', [], 'has 0 items, but the run has 1'],
    ['runs.0.record.shownIds.subjectLengths', { 1: 5 }, 'names subject record "1"'],
    ['runs.0.record.threads', 0, 'is 0, not 1 or more'],
    ['runs.0.result.hitCount', 4000, 'more HSP records than'],
    ['runs.0.result.failed.0.output', 6, 'has no empty block "out6"'],
    ['runs.0.result.archiveLost', { reason: 'storage-full' }, 'has a block "arch"'],
    ['runs.1.result.archiveLost', { reason: 'failed' }, 'is not a place of messages'],
    ['runs.0.blocks.hits', undefined, 'is missing'],
    ['runs.0.blocks.out0', 2 ** 53, 'is not a whole number'],
    ['runs.0.blocks.out0', Number.MAX_SAFE_INTEGER, '2^53 bytes or more'],
    ['runs.0.printed', 5, 'is given for a run that searched'],
    ['runs.0.group.position', 3, "past the group's size 2"],
    ['runs', [], 'is empty'],
  ])('%s = %j', (path, value, message) => {
    expect(refusal(path, value)).toContain(message);
  });

  it('a list or a text just outside a limit, and not just inside it', () => {
    const argv = (words: number) => [...RUN_1.argv, ...Array.from({ length: words - RUN_1.argv.length }, () => 'x')];
    const cases: readonly (readonly [string, (n: number) => unknown, number])[] = [
      ['runs.0.argv', argv, SESSION_LIMITS.argvWords],
      ['runs.0.argv.7', (n) => 'x'.repeat(n), SESSION_LIMITS.argvWordChars],
      ['runs.0.title', (n) => 'x'.repeat(n), SESSION_LIMITS.titleChars],
      ['runs.0.files.0.name', (n) => 'x'.repeat(n), SESSION_LIMITS.nameChars],
      ['runs.0.query.records.id.0', (n) => 'x'.repeat(n), SESSION_LIMITS.idChars],
      ['app.version', (n) => 'x'.repeat(n), SESSION_LIMITS.textChars],
      ['runs', (n) => Array.from({ length: n }, () => RUN_2), SESSION_LIMITS.runs],
      ['runs.0.files', (n) => Array.from({ length: n }, () => ({ name: 'f', size: 0 })), SESSION_LIMITS.parts],
      ['runs.0.files.0.size', (n) => n, SESSION_LIMITS.pageBytes],
    ];
    for (const [path, value, limit] of cases) {
      expect(refusal(path, value(limit)), `${path} at ${limit}`).toBe('accepted');
      expect(refusal(path, value(limit + 1)), `${path} at ${limit + 1}`).toMatch(/more than|longer than/);
    }
  });
});

describe('candidates that are refused', () => {
  const check = (over: Readonly<Record<string, unknown>>, limits?: SessionLimits) => () =>
    checkCandidates({ candidates: [{ ...CANDIDATES[1], ...over }] }, MANIFEST, limits);
  it.each([
    [{ run: 3 }, 'the file holds 2 runs'],
    [{ query: 2 }, 'beyond the 2 query records'],
    [{ rank: 3 }, 'beyond the 3 HSP records'],
    [{ role: 'x' }, 'is not one of'],
    [{ region: 'x' }, 'is not one of'],
    [{ flanks: { left: -1, right: 0 } }, 'flanks.left is not a whole number'],
    [{ order: 1 }, 'order is 1'],
    [{ x: 1 }, 'is not a field'],
  ])('%j', (over, message) => {
    expect(check(over)).toThrow(message);
  });

  it('the same HSP twice, one place twice, and more than the limits', () => {
    const [first] = CANDIDATES;
    expect(() => checkCandidates({ candidates: [{ ...first, order: 0 }, first] }, MANIFEST)).toThrow('is the same HSP as candidates[0]');
    expect(() => checkCandidates({ candidates: [first, { ...CANDIDATES[1], order: 1 }] }, MANIFEST)).toThrow('the place of another candidate');
    expect(checkCandidates({ candidates: CANDIDATES }, MANIFEST, limited({ candidates: 2 }))).toHaveLength(2);
    expect(() => checkCandidates({ candidates: CANDIDATES }, MANIFEST, limited({ candidates: 1 }))).toThrow('more than 1 items');
    expect(check({ note: 'x'.repeat(SESSION_LIMITS.noteChars) })).not.toThrow();
    expect(check({ note: 'x'.repeat(SESSION_LIMITS.noteChars + 1) })).toThrow('is longer than');
  });
});

describe('the HSP records of a loaded run', () => {
  const problem = (records: readonly unknown[], run = RUN_1): string | undefined => {
    const check = new HspRecordCheck({ ...hspRecordBounds(run), count: records.length });
    for (const record of records) {
      const found = check.next(JSON.parse(typeof record === 'string' ? record : JSON.stringify(record)));
      if (found !== undefined) return found;
    }
    return check.finish();
  };

  it('are the records of the engine', () => {
    expect(problem([hsp(), hsp({ index: 1, rank: 1, later_field: 1 }), hsp({ index: 2, q_idx: 1, e_value: null, query_length: 5 })])).toBeUndefined();
    expect(problem([hsp({ s_idx: 0x7fff_ffff, round: 1 }), hsp({ index: 1, round: 2 })], RUN_2)).toBeUndefined();
  });

  it.each([
    ['s_idx that would wrap to 0', hsp({ s_idx: 2 ** 32 }), 'names subject record 4294967296'],
    ['q_idx past the records', hsp({ q_idx: 2 }), 'names query record 2, but the run has 2'],
    ['a frame that would wrap to 1', hsp({ query_frame: 257 }), 'has query_frame 257'],
    ['a rank that would wrap to 0', hsp({ rank: 2 ** 32 }), 'has rank 4294967296'],
    ['a round that would wrap to 0', hsp({ round: 2 ** 32 }), 'has round 4294967296'],
    ['a coordinate past 2^53', JSON.stringify(hsp()).replace('"q_start":1,', '"q_start":1e300,'), 'has q_start 1e+300'],
    ['a coordinate 0', hsp({ s_start: 0 }), 'has s_start 0'],
    ['a coordinate as text', hsp({ q_end: '100' }), 'has q_end "100"'],
    ['a score too large for a number', JSON.stringify(hsp()).replace('"raw_score":100', '"raw_score":1e999'), 'has raw_score Infinity'],
    ['a range past its output', hsp({ out6: [0, 7] }), "the run's 6 bytes of outfmt 6"],
    ['a range backwards', hsp({ out0: [4, 0] }), "the run's 11 bytes of outfmt 0"],
    ['a missing field', hsp({ out0: undefined }), 'has no out0'],
    ['no object', '[]', 'is not a JSON object'],
  ])('%s', (_, record, message) => {
    expect(problem([record])).toContain(message);
  });

  it('have the ranks 0 to n - 1 in each query and round, each index once, and the count of the manifest', () => {
    expect(problem([hsp(), hsp({ index: 1 })])).toContain('another HSP of query record 0');
    expect(problem([hsp({ rank: 1 }), hsp({ index: 1, q_idx: 1 })])).toContain('are not 0 to 0 (there is a rank 1)');
    expect(problem([hsp({ round: 1 }), hsp({ index: 1, rank: 1, round: 2 })], RUN_2)).toContain('query record 0 in round 2 are not 0 to 0');
    expect(problem([hsp(), hsp({ rank: 1 })])).toContain('outside 0 to 1 or repeated');
    const short = new HspRecordCheck(hspRecordBounds(RUN_1));
    expect(short.next(hsp())).toBeUndefined();
    expect(short.finish()).toBe('there are 1 HSP records, but the manifest gives 3');
  });
});
