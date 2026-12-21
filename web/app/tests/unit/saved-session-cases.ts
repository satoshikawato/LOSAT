// A session of two runs, and the bytes of its blocks, for the tests of session files.
import type { PlacedBlock, SessionCandidate, SessionManifest, SessionRun } from '../../src/domain/saved-session';
import { writeSession } from '../../src/domain/saved-session';

export const SHA = 'ab'.repeat(32);
const text = new TextEncoder();
export const bytesOf = (value: string): Uint8Array => text.encode(value);

export const hsp = (over: Readonly<Record<string, unknown>> = {}): Record<string, unknown> => ({
  index: 0, q_idx: 0, s_idx: 0, rank: 0, raw_score: 100, bit_score: 185.6, e_value: 1e-50,
  q_start: 1, q_end: 100, s_start: 300, s_end: 201, query_frame: 1, subject_frame: -1, subject_length: 500,
  query_aligned: 'ACGT', subject_aligned: 'ACGT', out6: [0, 4], out0: [0, 4], out0_subject: null, ...over,
});
export const lines = (records: readonly unknown[]): string => records.map((record) => `${JSON.stringify(record)}\n`).join('');

/** The stored text of each block of run 1 and run 2, by the block's name. */
export const HITS_1 = lines([hsp(), hsp({ index: 1, rank: 1 }), hsp({ index: 2, q_idx: 1 })]);
export const HITS_2 = lines([hsp({ s_idx: 70_000, round: 1 }), hsp({ index: 1, s_idx: 3, round: 2 })]);
export const BLOCKS: Readonly<Record<string, string>> = {
  'run1.out0': 'BLASTN out0', 'run1.out6': 'q1\ts1\n', 'run1.out7': '# BLASTN\n', 'run1.outcustom': '', 'run1.arch': 'Blast4-archive',
  'run1.hits': HITS_1, 'run1.diagnostics': 'Warning: é\n', 'run1.file1': 'log\n',
  'run2.out0': 'PSIBLAST', 'run2.out6': 'pssm\n', 'run2.out7': '# PSIBLAST\n', 'run2.hits': HITS_2, 'run2.diagnostics': '',
};
const size = (name: string): number => bytesOf(BLOCKS[name]!).length;

export const RUN_1: SessionRun = {
  number: 3, program: 'blastn', task: 'megablast', title: 'My search',
  argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '5', '-parse_deflines'],
  requestedThreads: 'auto', queuedAt: 1000, group: { index: 1, position: 1, size: 2 },
  query: {
    name: 'q.fa', sha256: SHA, size: 40, records: { id: ['q1', 'q2'], length: [100, 100] }, assembled: true,
    from: [{ name: 'a.fa', records: 2, leftOut: ['x'], leftOutCount: 1 }],
  },
  subject: { name: 's.fa', sha256: SHA, size: 900, records: { id: ['s1'], length: [500] } },
  windowMasker: { name: 'w.obinary', size: 9, lastModified: 5, origin: { kind: 'downloaded', taxid: 9606, url: 'https://ftp.ncbi.nlm.nih.gov/x', lastModified: '' } },
  conffile: { name: 'c.ini', fileName: 'ncbi.ini', size: 7, sha256: SHA },
  record: {
    runtimePath: 'threaded', threads: 4, engineBuild: 'e1', runtimeGeneration: 1, messages: 'diagnostics',
    memory: { linearBytesBefore: 1, linearBytesAfter: 2, instanceRuns: 1 }, subjectRetained: false,
    shownIds: { query: ['q1.1', 'q2.1'], subject: ['s1.1'], subjectLengths: { 0: 499 } },
    windowMasker: { name: 'w.obinary', size: 9, sha256: SHA, retained: false, loadMs: 1.5 },
    startedAt: 1100, phaseTimes: { preparing: 1100, running: 1200 }, endedAt: 1300,
    readRecords: { subject: { id: ['s1'], length: [500] } },
  },
  result: { hitCount: 3, failed: [{ output: 4, error: 'diagnostics' }] },
  blocks: {
    out0: size('run1.out0'), out6: size('run1.out6'), out7: size('run1.out7'), outcustom: 0, arch: size('run1.arch'),
    hits: size('run1.hits'), diagnostics: size('run1.diagnostics'),
  },
  files: [{ name: 'run.log', option: 'logfile', size: 4 }],
};
export const RUN_2: SessionRun = {
  number: 5, program: 'psiblast', argv: ['psiblast', '-in_pssm', 'p.asn', '-db', 'mydb/nr'], requestedThreads: 2, queuedAt: 2000,
  query: { name: 'query.fa', sha256: SHA, size: 0, records: { id: [], length: [] } },
  queryFile: { flag: '-in_pssm', name: 'p.asn', size: 77 },
  subject: { name: 'subject.fa', sha256: SHA, size: 0, records: { id: [], length: [] } },
  database: { name: 'mydb/nr', folder: 'mydb', kind: 'protein', fileCount: 3, totalBytes: 99, taxdb: true, sqlite: false, blastdbEnv: 'mydb', filterFiles: [{ flag: '-taxidlist', name: 't.txt', size: 5 }] },
  record: {}, result: { hitCount: 2, failed: [], archiveLost: { reason: 'storage-full' } },
  blocks: { out0: size('run2.out0'), out6: size('run2.out6'), out7: size('run2.out7'), hits: size('run2.hits'), diagnostics: 0 },
  files: [],
};
export const MANIFEST: SessionManifest = {
  format: 'losat-web-session', schema: 1, app: { version: '0.2.0', build: 'abc1234' }, savedAt: 3000, candidates: true, runs: [RUN_1, RUN_2],
};
export const CANDIDATES: readonly SessionCandidate[] = [
  { run: 2, query: 0, round: 2, rank: 0, role: 'subject', region: 'flanked', flanks: { left: 10, right: 0 }, note: 'keep\n<b>', order: 1 },
  { run: 1, query: 1, round: 0, rank: 0, role: 'query', region: 'hit', flanks: { left: 0, right: 0 }, note: '', order: 0 },
];

export const readBlock = (block: PlacedBlock, start: number, end: number): Promise<Uint8Array> =>
  Promise.resolve(bytesOf(BLOCKS[block.name]!).subarray(start, end));

/** The container of a session, before gzip. */
export async function container(manifest: SessionManifest = MANIFEST, candidates: readonly SessionCandidate[] | null = CANDIDATES): Promise<Uint8Array> {
  const parts: Uint8Array[] = [];
  for await (const part of writeSession(manifest, candidates ?? undefined, readBlock)) parts.push(part);
  return new Uint8Array(await new Blob(parts as BlobPart[]).arrayBuffer());
}
