// The writing of one FASTA file of the letters of hits, for SequenceFiles (sequence-files.ts), its one caller, which loads
// this module on the first Download: neither the page's first code nor the Results tab's carries it, nor what only it
// uses (domain/extraction.ts plans the intervals of the records, residues.ts reads their letters with the engine's
// reader, export-writer.ts writes the file). What cannot be written is listed with its reason (`notWritten`), and the
// rest is written, as it is read, so that neither a file nor a long record is held whole.
import type { InputRole } from 'losat/domain';
import { isClipped } from '../domain/coordinates';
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
import { writeFile } from './export-writer';
import { openRunResidues } from './residues';
import type { ExtractOptions, HitSource, NotWritten, SequenceFilesDeps, SequencesSummary } from './sequence-files';

export const FASTA_MIME = 'text/plain';

/** Why the subjects of a run of `-db` have no file (`sequencesNotWritten`; such a run offers none: `offersSequenceFiles`). */
export const DATABASE_SUBJECTS = 'The subjects of a search of a database (-db) are in its files, which this page does not read.';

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
  const { sources, role = 'subject', region = { kind: 'hit' }, join = 'separate', fileName } = options;
  const notWritten = sequencesNotWritten(sources, role);
  const targets = sources
    .filter((source) => noSequence(source, role) === undefined)
    .map((source) => {
      const { id, length, foundAs } = source[role];
      return extractionTarget(runRef(source), extractedHsp(source), role, { id, length, ...(foundAs == null ? {} : { foundAs }) });
    });
  if (targets.length === 0) throw new Error(reasonsOf(notWritten));
  const plan = planExtraction(targets, { region, join });
  const bytes = await writeFile(deps.downloader, fileName, FASTA_MIME, async (writer) => {
    const { read } = openRunResidues(deps.residues, signal);
    for await (const block of extractionFasta(plan, read, deps.readResidueLimit ?? EXTRACTION_READ_RESIDUES, undefined, tell)) {
      signal.throwIfAborted();
      await writer.bytes(block);
    }
  });
  return {
    ...{ output: 'sequences', fileName, role, hsps: sources.length, sequences: plan.pieces.length, bytes, notWritten },
    clipped: plan.pieces
      .filter((piece) => isClipped(piece.interval))
      .map(({ interval, recordId, runNumber, round, role, position, source, hsps, recordLength, unit }) => ({
        name: recordLabel(recordId, { role, position }),
        ...{ runNumber, round, role, position, source, hsps, recordLength, unit },
        requested: interval.requested,
        actual: interval.actual,
      })),
  };
}

/**
 * The HSPs whose `role` sequences cannot be written, whatever the region, and why: known before anything is read, so that
 * the screen can say it (every HSP listed: nothing can be written).
 */
export function sequencesNotWritten(sources: readonly HitSource[], role: InputRole): readonly NotWritten[] {
  const list = new NotWrittenList();
  for (const source of sources) {
    const reason = noSequence(source, role);
    if (reason !== undefined) list.add(source, reason);
  }
  return list.entries;
}

function noSequence({ run, subject }: HitSource, role: InputRole): string | undefined {
  if (role === 'query') return run.queryFile === undefined ? undefined : `The query of the run is the file of ${run.queryFile}, not a FASTA sequence.`;
  if (run.database === true && subject.foundAs === undefined) return DATABASE_SUBJECTS;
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

const runRef = ({ run }: HitSource): RunRef => ({ runId: run.runId, number: run.number, program: run.program });

/** The HSP record fields that extraction plans with, from the source's copy of them. */
const extractedHsp = ({ id, coordinates, subject }: HitSource): ExtractedHsp => ({
  ...coordinates,
  q_idx: id.qIdx,
  s_idx: subject.position,
  round: id.round,
  rank: id.rank,
});
