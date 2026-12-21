// The FASTA files that the Descriptions and the Candidates tab ask for (application/candidates.ts writes one at a
// time): where the last one was asked, so that its result shows there and stays while another tab is shown; what the
// file being written does now; what a file that failed says; and what a screen reader is told of them.
import { computed, shallowRef, watch, type ComputedRef, type ShallowRef } from 'vue';
import type {
  AlignmentOptions,
  AlignmentsSummary,
  Candidates,
  CandidatesState,
  ExtractOptions,
  OutputResult,
  SequencesSummary,
} from '../application/candidates';
import type { HeldBySession } from '../application/attention';
import { withRemedy } from '../application/availability';
import type { AppState } from '../application/coordinator';
import { announce } from './announcer';
import { formatBytes, formatCounted } from './format';
import { waitingFor } from './run-phase';

export type FileSummary = SequencesSummary | AlignmentsSummary;

export interface AskedFile {
  /** Where it was asked: the Descriptions' list of subjects (`subjectList`), or `CANDIDATES_PLACE`. */
  readonly place: string;
  /** None while it is written. */
  readonly result?: OutputResult<FileSummary>;
}

/** The place of a file asked in the Candidates tab. */
export const CANDIDATES_PLACE = 'candidates';

export interface FastaFiles {
  readonly asked: Readonly<ShallowRef<AskedFile | undefined>>;
  /** What the file being written does or waits for; undefined when none is written. */
  readonly phase: ComputedRef<string | undefined>;
  extract(place: string, options: ExtractOptions): void;
  exportAlignments(place: string, options?: AlignmentOptions): void;
  cancel(): void;
  /**
   * What a file that failed says; undefined for one written or cancelled. Where a part of LOSAT could not be loaded or
   * stopped, the remedy follows, and what a reload loses of this session now.
   */
  problem(result: OutputResult<FileSummary>): string | undefined;
}

/** "Saved losat-candidates.fa: 3 sequences, 1.2 kB". */
export function savedText(summary: FileSummary): string {
  const count = summary.output === 'sequences' ? formatCounted(summary.sequences, 'sequence') : formatCounted(summary.alignments, 'alignment');
  return `Saved ${summary.fileName}: ${count.replace(' ', '\u00a0')}, ${formatBytes(summary.bytes)}`;
}

/** `held`: what of this session a reload loses (Attention), which the remedy of an unavailable LOSAT names. */
export function fastaFiles(
  candidates: Candidates,
  state: Readonly<ShallowRef<CandidatesState>>,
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
    const { runs, formats, letters } = app.value;
    // The letters of a database are read by the engine, which a run or another output may have.
    if (letters?.some((job) => job.startedAt === undefined) === true) return waitingFor(runs, formats, letters) ?? 'Waiting';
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
    asked,
    phase,
    extract: (place, options) => void write(place, () => candidates.extract(options)),
    exportAlignments: (place, options) => void write(place, () => candidates.exportAlignments(options)),
    cancel: () => candidates.cancel(),
    problem,
  };
}
