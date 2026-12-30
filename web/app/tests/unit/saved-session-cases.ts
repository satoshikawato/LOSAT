// A session of two runs, and the bytes of its blocks, for the tests of session files.
import type { PlacedBlock, SessionManifest, SessionRun } from '../../src/domain/saved-session';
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
const SCORES = lines([{ q_idx: 0, s_idx: 0, max_score: 1, total_score: 2, query_cover: 3, e_value: null, percent_identity: 5, text: { max_score: '1', total_score: '2', query_cover: '3%', e_value: '0.0', percent_identity: '5' } }]);
/** 100, 500 and 499 as 64-bit little-endian floating-point numbers. */
const HUNDRED = '\0\0\0\0\0\0\x59\x40';
const FIVE_HUNDRED = '\0\0\0\0\0\x40\x7f\x40';
const FOUND_LENGTH = '\0\0\0\0\0\x30\x7f\x40';
export const BLOCKS: Readonly<Record<string, string>> = {
  input1: '>q1\nACGT\n', input2: '>s1\nACGT\n', input3: '',
  'table1.ids': 'q1\nq2\n', 'table1.lengths': HUNDRED + HUNDRED, 'table2.ids': 's1\n', 'table2.lengths': FIVE_HUNDRED,
  'table3.ids': 'q1.1\nq2.1\n', 'table4.ids': 's1.1\n', 'table5.ids': '', 'table5.lengths': '', 'table6.ids': 'q9\n', 'table6.lengths': FOUND_LENGTH,
  'run1.out0': 'BLASTN out0', 'run1.out6': 'q1\ts1\n', 'run1.out7': '# BLASTN\n', 'run1.outcustom': '', 'run1.arch': 'Blast4-archive',
  'run1.hits': HITS_1, 'run1.scores': SCORES, 'run1.diagnostics': 'Warning: é\n', 'run1.found': '\0'.repeat(8), 'run1.file1': 'log\n',
  'run2.out0': 'PSIBLAST', 'run2.out6': 'pssm\n', 'run2.out7': '# PSIBLAST\n', 'run2.hits': HITS_2, 'run2.scores': '', 'run2.diagnostics': '',
};
const size = (name: string): number => bytesOf(BLOCKS[name]!).length;

export const RUN_1: SessionRun = {
  number: 3, program: 'blastn', task: 'megablast', title: 'My search',
  argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '5', '-parse_deflines'],
  requestedThreads: 'auto', queuedAt: 1000, group: { index: 1, position: 1, size: 2 },
  query: {
    name: 'q.fa', plainName: 'q', text: 1, records: 1, reader: { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: true }, assembled: true,
    from: [{ name: 'a.fa', records: 2, leftOut: ['x'], leftOutCount: 1 }],
  },
  subject: { name: 's.fa', text: 2, records: 2, reader: { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: true } },
  windowMasker: { name: 'w.obinary', size: 9, lastModified: 5, ends: SHA, origin: { kind: 'downloaded', taxid: 9606, url: 'https://ftp.ncbi.nlm.nih.gov/x', lastModified: '', sha256: SHA } },
  optionFiles: [{ flag: '-gilist', name: 'g', size: 1, sha256: SHA }],
  strategy: { name: 'st.asn', fileName: 'st.asn', size: 7, sha256: SHA },
  conffile: { name: 'c.ini', fileName: 'ncbi.ini', size: 7, sha256: SHA, held: false },
  record: {
    runtimePath: 'threaded', threads: 4, engineBuild: 'e1', runtimeGeneration: 1, messages: 'diagnostics',
    memory: { linearBytesBefore: 1, linearBytesAfter: 2, instanceRuns: 1 }, subjectRetained: false,
    shownIds: { query: 3, subject: 4, found: { records: 6, count: 1 } },
    windowMasker: { name: 'w.obinary', size: 9, sha256: SHA, ends: SHA, retained: false, loadMs: 1.5 },
    startedAt: 1100, phaseTimes: { preparing: 1100, running: 1200 }, endedAt: 1300, fileWait: { from: 1250, to: 1300 }, uncheckedFiles: ['s.fa'],
    readRecords: { subject: 2 }, program: 'blastn', databaseListApplied: true,
  },
  result: { hitCount: 3, failed: [{ output: 4, error: 'diagnostics' }] },
  blocks: {
    out0: size('run1.out0'), out6: size('run1.out6'), out7: size('run1.out7'), outcustom: 0, arch: size('run1.arch'),
    hits: size('run1.hits'), scores: size('run1.scores'), diagnostics: size('run1.diagnostics'),
  },
  files: [{ name: 'run.log', option: 'logfile', size: 4 }],
};
export const RUN_2: SessionRun = {
  number: 5, program: 'psiblast', argv: ['psiblast', '-in_pssm', 'p.asn', '-db', 'mydb/nr'], requestedThreads: 2, queuedAt: 2000,
  query: { name: 'query.fa', text: 3, records: 5 },
  queryFile: { flag: '-in_pssm', name: 'p.asn', size: 77, sha256: SHA },
  subject: { name: 'subject.fa', text: 3, records: 5 },
  database: { name: 'mydb/nr', folder: 'mydb', kind: 'protein', fileCount: 3, totalBytes: 99, files: 1, taxdb: true, sqlite: false, blastdbEnv: 'mydb', filterFiles: [{ flag: '-taxidlist', name: 't.txt', size: 5, sha256: SHA }] },
  record: {}, result: { hitCount: 2, failed: [], archiveLost: { reason: 'storage-full' } },
  blocks: { out0: size('run2.out0'), out6: size('run2.out6'), out7: size('run2.out7'), hits: size('run2.hits'), scores: 0, diagnostics: 0 },
  files: [],
};
export const MANIFEST: SessionManifest = {
  format: 'losat-web-session', schema: 1, app: { version: '0.2.0', build: 'abc1234' }, savedAt: 3000, 
  inputs: [
    { sha256: '911d2336481513b237e6643998b2294b6bc9105da0ec04a1e114a8cc01c355cb', size: 9, held: true },
    { sha256: 'b9cb68af426afd9ab8eee41772a1db3e0ee8ffd4821173000e1a3b71a685884d', size: 9, held: true },
    { sha256: 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', size: 0, held: true },
  ],
  tables: [{ records: 2, ids: 6, lengths: true }, { records: 1, ids: 3, lengths: true }, { records: 2, ids: 10, lengths: false }, { records: 1, ids: 5, lengths: false }, { records: 0, ids: 0, lengths: true }, { records: 1, ids: 3, lengths: true }],
  databaseFiles: [[{ name: 'mydb/nr.pin', size: 9, lastModified: 4 }]],
  runs: [RUN_1, RUN_2],
};
export const readBlock = (block: PlacedBlock, start: number, end: number): Promise<Uint8Array> =>
  Promise.resolve(bytesOf(BLOCKS[block.name]!).subarray(start, end));

/** The container of a session, before gzip. */
export async function container(manifest: SessionManifest = MANIFEST): Promise<Uint8Array> {
  const parts: Uint8Array[] = [];
  for await (const part of writeSession(manifest, readBlock)) parts.push(part);
  return new Uint8Array(await new Blob(parts as BlobPart[]).arrayBuffer());
}
