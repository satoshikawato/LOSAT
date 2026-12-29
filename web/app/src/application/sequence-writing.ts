// The writing of one FASTA file of hits, for SequenceFiles (sequence-files.ts), its one caller, which loads this module on
// the first file: neither the page's first code nor the Results tab's carries it, nor what only it uses
// (domain/extraction.ts plans the intervals of the records and writes the alignments, residues.ts reads the records'
// letters with the engine's reader or, for the subjects of a search of a database, with blastdbcmd, export-writer.ts writes
// the file). What cannot be written is listed with its reason (`notWritten`), and the rest is written, as it is read, so
// that neither a file nor a long record is held whole.
import { isUnavailable, type HspRecord } from 'losat/ports';
import { isClipped } from '../domain/coordinates';
import { recordLabel } from '../domain/dataset';
import {
  alignmentFasta,
  EXTRACTION_READ_RESIDUES,
  extractionFasta,
  extractionTarget,
  planExtraction,
  type ExtractedHsp,
  type RunRef,
} from '../domain/extraction';
import { hspLabel } from '../domain/hsp-table';
import type { RunView } from './coordinator';
import { writeFile } from './export-writer';
import { openRunResidues, untilAborted } from './residues';
import { unreadableResults } from './results';
import {
  noSequence,
  NotWrittenList,
  sequencesNotWritten,
  type AlignedSource,
  type AlignmentOptions,
  type AlignmentsSummary,
  type ExtractOptions,
  type HitSource,
  type NotWritten,
  type SequenceFilesDeps,
  type SequencesSummary,
} from './sequence-files';

export const FASTA_MIME = 'text/plain';
/** The HSP records that `exportAlignments` reads together at most. */
export const HSP_RECORD_BATCH = 1_000;
/** The aligned letters (both rows, by the HSPs' alignment lengths) that it reads together at most, but for one longer HSP. */
export const HSP_RECORD_LETTERS = 8 * 1024 * 1024;

/**
 * Saves the letters of the HSPs' records as one FASTA file (domain/extraction.ts), in the order given; `tell` is told how
 * far it is. A failure to read saves nothing and throws.
 */
export async function writeSequences(
  deps: Pick<SequenceFilesDeps, 'residues' | 'downloader' | 'readResidueLimit'>,
  options: ExtractOptions,
  signal: AbortSignal,
  tell: (read: number, records: number) => void,
): Promise<SequencesSummary> {
  const { sources, role = 'subject', region = { kind: 'hit' }, join = 'separate', fileName, form } = options;
  const notWritten = sequencesNotWritten(sources, role);
  const targets = sources
    .filter((source) => noSequence(source, role) === undefined)
    .map((source) => {
      const { id, length, foundAs } = source[role];
      return extractionTarget(runRef(source), extractedHsp(source), role, { id, length, ...(foundAs == null ? {} : { foundAs }) });
    });
  if (targets.length === 0) throw new Error(reasonsOf(notWritten));
  const plan = planExtraction(targets, { region, join, form });
  const bytes = await writeFile(deps.downloader, fileName, FASTA_MIME, async (writer) => {
    const { read, close } = openRunResidues(deps.residues, signal);
    try {
      for await (const block of extractionFasta(plan, read, deps.readResidueLimit ?? EXTRACTION_READ_RESIDUES, undefined, tell)) {
        signal.throwIfAborted();
        await writer.bytes(block);
      }
    } finally {
      // The engine, which the subjects of a database took, goes back to the runs in the queue.
      close();
    }
  });
  return {
    ...{ output: 'sequences', fileName, role, hsps: sources.length, sequences: plan.pieces.length, bytes, notWritten },
    clipped: plan.pieces
      .filter((piece) => isClipped(piece.interval))
      .map(({ interval, recordId, runNumber, round, role, position, source, hsps, recordLength, unit }) => ({
        name: recordLabel(recordId, { role, position, source }),
        ...{ runNumber, round, role, position, source, hsps, recordLength, unit },
        requested: interval.requested,
        actual: interval.actual,
      })),
    notes: plan.notes,
  };
}

/**
 * Saves the gapped alignments of the HSPs, in the order given: the query and subject rows of each HSP record as the
 * engine wrote them (design §11.4), never mixed with extracted letters. The HSP records are read some at a time; those
 * of a run whose stored results cannot be read are listed (`runs` names the run), and the other runs' are written.
 */
export async function writeAlignments(
  deps: Pick<SequenceFilesDeps, 'data' | 'downloader' | 'hspRecordBatch' | 'hspRecordLetters'>,
  runs: () => ReadonlyMap<string, RunView>,
  options: AlignmentOptions,
  signal: AbortSignal,
  tell: (read: number, records: number) => void,
): Promise<AlignmentsSummary> {
  const { sources, fileName } = options;
  const notWritten = new NotWrittenList();
  const unreadable = new Map<string, string>();
  let alignments = 0;
  let read = 0;
  const bytes = await writeFile(deps.downloader, fileName, FASTA_MIME, async (writer) => {
    for (const batch of batches(deps, sources)) {
      tell(read, sources.length);
      signal.throwIfAborted();
      const records = await hspRecords(deps, runs, batch, unreadable, signal);
      read += batch.length;
      for (const source of batch) {
        const record = records.get(source);
        const { query, subject } = source;
        const ids = { query: query.id, subject: subject.id, ...(subject.foundAs === undefined ? {} : { foundAs: subject.foundAs }) };
        const fasta = record === undefined ? undefined : alignmentFasta(runRef(source), record, ids);
        if (fasta === undefined) {
          notWritten.add(source, record === undefined ? unreadable.get(source.run.runId)! : 'The HSP record has no aligned sequences.');
        } else {
          alignments++;
          await writer.bytes(fasta);
          signal.throwIfAborted();
        }
      }
    }
    if (alignments === 0) throw new Error(reasonsOf(notWritten.entries));
  });
  return { output: 'alignments', fileName, hsps: sources.length, alignments, bytes, notWritten: notWritten.entries };
}

/** The HSPs in runs of at most the batch's records and aligned letters, in order. */
function* batches(
  { hspRecordBatch = HSP_RECORD_BATCH, hspRecordLetters = HSP_RECORD_LETTERS }: Pick<SequenceFilesDeps, 'hspRecordBatch' | 'hspRecordLetters'>,
  sources: readonly AlignedSource[],
): Generator<readonly AlignedSource[], void, void> {
  let first = 0;
  let letters = 0;
  for (const [i, source] of sources.entries()) {
    const own = 2 * source.alignmentLength;
    if (i > first && (i - first >= hspRecordBatch || letters + own > hspRecordLetters)) {
      yield sources.slice(first, i);
      first = i;
      letters = 0;
    }
    letters += own;
  }
  yield sources.slice(first);
}

/**
 * The HSP records of a batch, each checked against its HSP, with one read for each run. A run whose records cannot be
 * read goes into `unreadable` with the reason, and is not read again; a part of LOSAT that ended, or `signal`, ends the file.
 */
async function hspRecords(
  deps: Pick<SequenceFilesDeps, 'data'>,
  runs: () => ReadonlyMap<string, RunView>,
  batch: readonly AlignedSource[],
  unreadable: Map<string, string>,
  signal: AbortSignal,
): Promise<ReadonlyMap<AlignedSource, HspRecord>> {
  const byRun = new Map<string, AlignedSource[]>();
  for (const source of batch) {
    const list = byRun.get(source.run.runId);
    if (list === undefined) byRun.set(source.run.runId, [source]);
    else list.push(source);
  }
  const records = new Map<AlignedSource, HspRecord>();
  for (const [runId, list] of byRun) {
    if (unreadable.has(runId)) continue;
    try {
      const read = await untilAborted(deps.data.readHspRecords(runId, list.map((source) => source.index)), signal);
      list.forEach(({ id, index }, i) => {
        const record = read[i];
        if (record === undefined || record.q_idx !== id.qIdx || (record.round ?? 0) !== id.round || record.rank !== id.rank) {
          throw new Error(`HSP record ${index} is not HSP ${hspLabel(id.qIdx, id.rank)}`);
        }
      });
      list.forEach((source, i) => records.set(source, read[i]!));
    } catch (error) {
      if (signal.aborted || isUnavailable(error)) throw error;
      unreadable.set(runId, unreadableResults(runs().get(runId)!, error));
    }
  }
  return records;
}

/** The reasons, each once, for the message of a file that has nothing to write. */
const reasonsOf = (entries: readonly NotWritten[]): string => [...new Set(entries.map((entry) => entry.reason))].join(' ');

const runRef = ({ run }: HitSource): RunRef => ({ runId: run.runId, number: run.number, program: run.program, ...(run.database === true ? { database: true } : {}) });

/** The HSP record fields that extraction plans with, from the source's copy of them. */
const extractedHsp = ({ id, coordinates, subject }: HitSource): ExtractedHsp => ({
  ...coordinates,
  q_idx: id.qIdx,
  s_idx: subject.position,
  round: id.round,
  rank: id.rank,
});
