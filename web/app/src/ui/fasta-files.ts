// The FASTA files that the Descriptions and the Alignments ask for (application/sequence-files.ts writes one at a time):
// where the last one was asked, so that its result shows there and stays while another tab is shown; what the file being
// written does now; what a file that failed says; and what a screen reader is told of them.
import { computed, shallowRef, watch, type ComputedRef, type ShallowRef } from 'vue';
import { holdsResults } from '../application/attention';
import { withRemedy } from '../application/availability';
import type { AppState } from '../application/coordinator';
import type { ExtractOptions, OutputResult, SequenceFiles, SequenceFilesState, SequencesSummary } from '../application/sequence-files';
import { announce } from './announcer';
import { formatBytes, formatCounted } from './format';

export interface AskedFile {
  /** Where it was asked: the Descriptions' list of subjects (`subjectList`), or the Alignments' band of a subject (`subjectPlace`). */
  readonly place: string;
  /** None while it is written. */
  readonly result?: OutputResult<SequencesSummary>;
}

export interface FastaFiles {
  readonly state: Readonly<ShallowRef<SequenceFilesState>>;
  readonly asked: Readonly<ShallowRef<AskedFile | undefined>>;
  /** What the file being written does; undefined when none is written. */
  readonly phase: ComputedRef<string | undefined>;
  extract(place: string, options: ExtractOptions): void;
  cancel(): void;
  /**
   * What a file that failed says; undefined for one written or cancelled. Where a part of LOSAT could not be loaded or
   * stopped, the remedy follows, and that a reload loses the results of this session.
   */
  problem(result: OutputResult<SequencesSummary>): string | undefined;
}

/** "Saved run-3.sequences.fa: 3 sequences, 1.2 kB". */
export function savedText(summary: SequencesSummary): string {
  return `Saved ${summary.fileName}: ${formatCounted(summary.sequences, 'sequence').replace(' ', '\u00a0')}, ${formatBytes(summary.bytes)}`;
}

export function fastaFiles(files: SequenceFiles, state: Readonly<ShallowRef<SequenceFilesState>>, app: Readonly<ShallowRef<AppState>>): FastaFiles {
  const asked = shallowRef<AskedFile>();
  const problem = (result: OutputResult<SequencesSummary>) => {
    if (result.ok || result.cancelled === true) return undefined;
    return result.unavailable === true ? withRemedy(result.message, app.value.runs.some(holdsResults)) : result.message;
  };
  const phase = computed(() => (state.value.busy === undefined ? undefined : 'Reading the sequences…'));
  watch(phase, (now) => {
    if (now !== undefined) announce(now);
  });
  async function write(place: string, file: () => Promise<OutputResult<SequencesSummary>>): Promise<void> {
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
    cancel: () => files.cancel(),
    problem,
  };
}
