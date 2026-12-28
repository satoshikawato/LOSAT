// The FASTA files that the Descriptions, the Alignments and the Candidates tab ask for (application/sequence-files.ts
// writes one at a time): NCBI's items of the "Download" of the first two (FastaDownload.vue); where the last one was asked,
// so that its result shows there and stays while another tab is shown; what the file being written does now; what a file
// that failed says; and what a screen reader is told of them.
import { computed, shallowRef, watch, type ComputedRef, type ShallowRef } from 'vue';
import type { HeldBySession } from '../application/attention';
import { withRemedy } from '../application/availability';
import type { AppState } from '../application/coordinator';
import type { AlignmentsSummary, ExtractOptions, OutputResult, SequenceFiles, SequenceFilesState, SequencesSummary } from '../application/sequence-files';
import type { ExtractionRegion } from '../domain/extraction';
import { announce } from './announcer';
import { formatBytes, formatCounted } from './format';
import { waitingFor } from './run-phase';

export type FileSummary = SequencesSummary | AlignmentsSummary;

/** An item of NCBI's "Download" of hit sequences. */
export interface FastaFileItem {
  /** NCBI's words. */
  readonly label: string;
  /** The item's part of its test ID. */
  readonly item: 'complete' | 'aligned';
  /** The part of the file's name after the run's (`exportPrefix`): `<prefix>.sequences.fa`. */
  readonly name: string;
  readonly region: ExtractionRegion;
}

/**
 * NCBI's items of "Download", above its Descriptions (the marked subjects) and in the band of a subject in its Alignments
 * (that subject). A file has each sequence in the direction of its record, also the aligned part of a minus-strand hit.
 */
export const FASTA_FILES: readonly FastaFileItem[] = [
  { label: 'FASTA (complete sequence)', item: 'complete', name: 'sequences', region: { kind: 'whole' } },
  { label: 'FASTA (aligned sequences)', item: 'aligned', name: 'aligned', region: { kind: 'hit' } },
];

export interface AskedFile {
  /** Where it was asked: a table of the Descriptions (`tablePlace`), the Alignments' band of a subject (`subjectPlace`), or `CANDIDATES_PLACE`. */
  readonly place: string;
  /** None while it is written. */
  readonly result?: OutputResult<FileSummary>;
}

/** The place of a file asked in the Candidates tab. */
export const CANDIDATES_PLACE = 'candidates';

export interface FastaFiles {
  readonly state: Readonly<ShallowRef<SequenceFilesState>>;
  readonly asked: Readonly<ShallowRef<AskedFile | undefined>>;
  /** What the file being written does: waits for the engine (the subjects of a database), or reads; undefined when none is written. */
  readonly phase: ComputedRef<string | undefined>;
  /** A file of "Download". */
  extract(place: string, options: ExtractOptions): void;
  /** A file that `file` asks of the same writer (`Candidates`). */
  write(place: string, file: () => Promise<OutputResult<FileSummary>>): void;
  cancel(): void;
  /**
   * What a file that failed says; undefined for one written or cancelled. Where a part of LOSAT could not be loaded or
   * stopped, the remedy follows, and what a reload loses of this session now.
   */
  problem(result: OutputResult<FileSummary>): string | undefined;
}

/** "Saved run-3.sequences.fa: 3 sequences, 1.2 kB". */
export function savedText(summary: FileSummary): string {
  const count = summary.output === 'sequences' ? formatCounted(summary.sequences, 'sequence') : formatCounted(summary.alignments, 'alignment');
  return `Saved ${summary.fileName}: ${count.replace(' ', '\u00a0')}, ${formatBytes(summary.bytes)}`;
}

/** `held`: what of this session a reload loses (Attention), which the remedy of an unavailable LOSAT names. */
export function fastaFiles(
  files: SequenceFiles,
  state: Readonly<ShallowRef<SequenceFilesState>>,
  app: Readonly<ShallowRef<AppState>>,
  held: Readonly<ShallowRef<HeldBySession>>,
): FastaFiles {
  const asked = shallowRef<AskedFile>();
  const problem = (result: OutputResult<FileSummary>) => {
    if (result.ok || result.cancelled === true) return undefined;
    return result.unavailable === true ? withRemedy(result.message, held.value) : result.message;
  };
  const phase = computed(() => {
    const { busy } = state.value;
    if (busy === undefined) return undefined;
    const { runs, formats, letters, selfTest } = app.value;
    // The letters of a database are read by the engine, which a run or another output may have.
    if (letters?.some((job) => job.startedAt === undefined) === true) return waitingFor(runs, formats, letters, selfTest) ?? 'Waiting';
    return busy === 'sequences' ? 'Reading the sequences…' : 'Reading the alignments…';
  });
  watch(phase, (now) => {
    if (now !== undefined) announce(now);
  });
  async function write(place: string, file: () => Promise<OutputResult<FileSummary>>): Promise<void> {
    // One file at a time: the buttons are aria-disabled meanwhile, and the file being written keeps its place.
    if (state.value.busy !== undefined) return;
    asked.value = { place };
    const result = await file();
    asked.value = { place, result };
    if (result.ok) announce(savedText(result.summary));
    else announce(problem(result) ?? 'Cancelled', result.cancelled ? 'status' : 'alert');
  }
  return {
    state,
    asked,
    phase,
    extract: (place, options) => void write(place, () => files.extract(options)),
    write: (place, file) => void write(place, file),
    cancel: () => files.cancel(),
    problem,
  };
}
