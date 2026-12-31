// The writing of one file of hits, a FASTA file of their letters or the CSV file of their Descriptions, for SequenceFiles
// (sequence-files.ts), its one caller, which loads this module on the first Download: neither the page's first code nor the
// Results tab's carries it, nor what only it uses (domain/extraction.ts plans the intervals of the records, residues.ts reads their letters with the engine's
// reader or, for the subjects of a search of a database, with blastdbcmd, export-writer.ts writes the file). What
// cannot be written is listed with its reason (`notWritten`), and the rest is written, as it is read, so that neither a
// file nor a long record is held whole.
import { isClipped } from '../domain/coordinates';
import { DESCRIPTIONS_CSV_HEADER, descriptionsCsvRecord } from '../domain/descriptions-csv';
import {
  EXTRACTION_READ_RESIDUES,
  extractionFasta,
  extractionTarget,
  planExtraction,
  recordLabel,
  type ExtractedHsp,
  type RunRef,
} from '../domain/extraction';
import { hspLabel } from '../domain/hsp-table';
import { untilAborted } from '../domain/until-aborted';
import { writeFile } from './export-writer';
import { openRunResidues } from './residues';
import type { DescribeOptions, DescriptionsSummary, ExtractOptions, HitSource, NotWritten, SequenceFilesDeps, SequencesSummary } from './sequence-files';

export const FASTA_MIME = 'text/plain';
export const CSV_MIME = 'text/csv';
/** The longest that the rows of the Descriptions are written without a pause (ms): the page answers in between. */
const WRITING_MS = 20;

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
  const { sources, region, fileName } = options;
  const notWritten = sequencesNotWritten(sources);
  const targets = sources
    .filter((source) => noSequence(source) === undefined)
    .map((source) => {
      const { id, length, foundAs } = source.subject;
      return extractionTarget(runRef(source), extractedHsp(source), { id, length, ...(foundAs == null ? {} : { foundAs }) });
    });
  if (targets.length === 0) throw new Error(reasonsOf(notWritten));
  const plan = planExtraction(targets, region);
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
  const clipped = plan.pieces
    .filter((piece) => isClipped(piece.interval))
    .map(({ interval: { requested, actual }, runNumber, round, hsps, recordLength, unit, ...piece }) => ({
      name: recordLabel(piece.recordId, piece),
      ...{ runNumber, round, hsps, requested, actual, recordLength, unit },
    }));
  return { fileName, hsps: sources.length, sequences: plan.pieces.length, bytes, notWritten, clipped };
}

/**
 * Saves rows of the Descriptions as one CSV file (domain/descriptions-csv.ts), in the order given, each once its description
 * has been read; `tell` is told how far it is. A failure to read saves nothing and throws; a description that the results do
 * not show is empty, as its cell, and is listed with the reason.
 */
export async function writeDescriptions(
  deps: Pick<SequenceFilesDeps, 'downloader'>,
  { source: { rows }, fileName }: DescribeOptions,
  signal: AbortSignal,
  tell: (read: number, records: number) => void,
): Promise<DescriptionsSummary> {
  const missing = new Map<string, string[]>();
  const bytes = await writeFile(deps.downloader, fileName, CSV_MIME, async (writer) => {
    await writer.text(DESCRIPTIONS_CSV_HEADER);
    let paused = performance.now();
    for (const [i, row] of rows.entries()) {
      const read = await untilAborted(row.title(), signal);
      if ('missing' in read) {
        const subjects = missing.get(read.missing);
        if (subjects === undefined) missing.set(read.missing, [row.id]);
        else subjects.push(row.id);
      }
      await writer.text(descriptionsCsvRecord('title' in read ? read.title : '', row));
      tell(i + 1, rows.length);
      if (performance.now() - paused < WRITING_MS) continue;
      await new Promise((resolve) => setTimeout(resolve, 0));
      signal.throwIfAborted();
      paused = performance.now();
    }
  });
  return { fileName, sequences: rows.length, bytes, notWritten: [...missing].map(([reason, subjects]) => ({ subjects, reason })) };
}

/**
 * The HSPs whose sequences cannot be written, whatever the region, and why: known before anything is read (every HSP
 * listed: nothing can be written).
 */
function sequencesNotWritten(sources: readonly HitSource[]): readonly NotWritten[] {
  const list = new NotWrittenList();
  for (const source of sources) {
    const reason = noSequence(source);
    if (reason !== undefined) list.add(source, reason);
  }
  return list.entries;
}

function noSequence({ subject }: HitSource): string | undefined {
  return subject.foundAs === null
    ? 'The results show the subject as a query of the run, but its ID and length do not tell which query, so its letters cannot be read.'
    : undefined;
}

/** HSPs that a file does not have, those of one result list and one reason together. */
class NotWrittenList {
  readonly entries: Array<NotWritten & { readonly hsps: string[] }> = [];
  private readonly byReason = new Map<string, string[]>();

  add({ id, run }: HitSource, reason: string): void {
    const key = JSON.stringify([id.runId, id.round, reason]);
    let hsps = this.byReason.get(key);
    if (hsps === undefined) {
      hsps = [];
      this.byReason.set(key, hsps);
      this.entries.push({ runNumber: run.number, round: id.round, hsps, reason });
    }
    hsps.push(hspLabel(id.qIdx, id.rank));
  }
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
