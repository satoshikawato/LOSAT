// The files that the Descriptions and the Alignments ask for (application/sequence-files.ts writes one at a time): the items
// of their "Download" (FastaDownload.vue), NCBI's FASTA files and one with flanks, and the Descriptions' own
// table; where the last one was asked, so that its result shows there and stays while another tab is shown; what the file
// being written does now; what a file that failed says; and what a screen reader is told of them.
import { computed, shallowRef, watch, type ComputedRef, type ShallowRef } from 'vue';
import { holdsResults } from '../application/attention';
import { withRemedy } from '../application/availability';
import type { AppState } from '../application/coordinator';
import type { DescribeOptions, ExtractOptions, FileSummary, OutputResult, SequenceFiles, SequenceFilesState } from '../application/sequence-files';
import type { Flanks } from '../domain/coordinates';
import type { ExtractionRegion } from '../domain/extraction';
import { announce } from './announcer';
import { formatBytes, formatCount, formatCounted } from './format';
import { waitingFor } from './run-phase';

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
 * NCBI's items of "Download", in its words, above its Descriptions (the marked subjects) and in the band of a subject in
 * its Alignments (that subject). A file has each sequence in the direction of its record, also the aligned part of a
 * minus-strand hit.
 */
export const FASTA_FILES: readonly FastaFileItem[] = [
  { label: 'FASTA (complete sequence)', item: 'complete', name: 'sequences', region: { kind: 'whole' } },
  { label: 'FASTA (aligned sequences)', item: 'aligned', name: 'aligned', region: { kind: 'hit' } },
];

/** The lengths of the flanks, as their boxes have them. */
export interface FlankTexts {
  readonly left: string;
  readonly right: string;
}

/** The lengths that the boxes begin with (an application choice). */
const FIRST_FLANKS: FlankTexts = { left: '100', right: '100' };
/** The longest flank: longer than any sequence, and the ends of a region with it are still counted exactly. */
const MAX_FLANK = 1e15;

/** The letters that a flank's box asks for, none where it is empty, or what is wrong with it. */
export function flankOf(text: string): number | string {
  if (!/^\s*\d*\s*$/.test(text)) return 'A flank is a whole number, 0 or more.';
  return Number(text) <= MAX_FLANK ? Number(text) : `A flank is at most ${formatCount(MAX_FLANK)}.`;
}

/**
 * LOSAT's item under NCBI's: the aligned part of each HSP with the letters on both sides of it, on the subject's own axis
 * (left toward position 1), as many as the boxes of the item say (`flanksOf`) or as the record has.
 */
export const FLANKING_FILE = { label: 'FASTA (aligned and flanking sequences)', item: 'flanking', name: 'flanking' } as const;

/** NCBI's item of the Descriptions alone, under the FASTA files: the marked rows of the table as the page shows it. */
export const DESCRIPTIONS_FILE = { label: 'Descriptions Table (CSV)', item: 'descriptions', name: 'descriptions' } as const;

/** The lengths that the boxes ask for, or what is wrong with them, said once where it is the same. */
export function flanksOf(texts: FlankTexts): Flanks | string {
  const [left, right] = [flankOf(texts.left), flankOf(texts.right)];
  if (typeof left === 'number' && typeof right === 'number') return { left, right };
  return [...new Set([left, right].filter((flank) => typeof flank === 'string'))].join(' ');
}

export interface AskedFile {
  /** Where it was asked: a table of the Descriptions (`tablePlace`), or the Alignments' band of a subject (`subjectPlace`). */
  readonly place: string;
  /** None while it is written. */
  readonly result?: OutputResult<FileSummary>;
}

export interface FastaFiles {
  readonly state: Readonly<ShallowRef<SequenceFilesState>>;
  readonly asked: Readonly<ShallowRef<AskedFile | undefined>>;
  /** The boxes of the flanks: one pair for every "Download" of the page, kept while the page is open. */
  readonly flanks: ShallowRef<FlankTexts>;
  /**
   * What the file being written does: waits for the engine (the subjects of a database, or descriptions that are made from
   * the run's archive), or reads; undefined when none is written.
   */
  readonly phase: ComputedRef<string | undefined>;
  extract(place: string, options: ExtractOptions): void;
  /** Asks the file of the Descriptions (`DESCRIPTIONS_FILE`). */
  describe(place: string, options: DescribeOptions): void;
  cancel(): void;
  /**
   * What a file that failed says; undefined for one written or cancelled. Where a part of LOSAT could not be loaded or
   * stopped, the remedy follows, and that a reload loses the results of this session.
   */
  problem(result: OutputResult<FileSummary>): string | undefined;
}

/** "Saved run-3.sequences.fa: 3 sequences, 1.2 kB". */
export function savedText(summary: FileSummary): string {
  return `Saved ${summary.fileName}: ${formatCounted(summary.sequences, 'sequence').replace(' ', '\u00a0')}, ${formatBytes(summary.bytes)}`;
}

/** "2 of 3 sequences shorter than asked, as the subject ends there"; undefined where none is. */
export function shorterText(summary: FileSummary): string | undefined {
  if (!('clipped' in summary) || summary.clipped.length === 0) return undefined;
  const { clipped, sequences } = summary;
  return `${formatCount(clipped.length)} of ${formatCounted(sequences, 'sequence')} shorter than asked, as the subject ends there`;
}

/** What a screen reader is told of a saved file: what the page shows of it, with the HSPs or descriptions that it does not have as a count. */
function savedNotice(summary: FileSummary): string {
  const missing = summary.notWritten.reduce((sum, entry) => sum + ('hsps' in entry ? entry.hsps : entry.subjects).length, 0);
  const missed = formatCounted(missing, 'clipped' in summary ? 'HSP' : 'description');
  return [savedText(summary), missing === 0 ? undefined : `${missed} not written`, shorterText(summary)]
    .filter((text) => text !== undefined)
    .join('. ');
}

export function fastaFiles(files: SequenceFiles, state: Readonly<ShallowRef<SequenceFilesState>>, app: Readonly<ShallowRef<AppState>>): FastaFiles {
  const asked = shallowRef<AskedFile>();
  const flanks = shallowRef<FlankTexts>(FIRST_FLANKS);
  /** The run of the descriptions being written. */
  const described = shallowRef<string>();
  const problem = (result: OutputResult<FileSummary>) => {
    if (result.ok || result.cancelled === true) return undefined;
    return result.unavailable === true ? withRemedy(result.message, app.value.runs.some(holdsResults)) : result.message;
  };
  const phase = computed(() => {
    if (state.value.busy === undefined) return undefined;
    const { runs, formats, letters, selfTest } = app.value;
    // The letters of a database are read by the engine, which a run or another output may have.
    if (letters?.some((job) => job.startedAt === undefined) === true) return waitingFor(runs, formats, letters, selfTest) ?? 'Waiting';
    // The descriptions past the run's stored outfmt 0 are made by the engine (`Coordinator.alignments`).
    const making = state.value.busy === 'descriptions' && formats?.some((job) => job.alignments === true && job.runId === described.value) === true;
    if (making) return waitingFor(runs, formats, letters, selfTest) ?? 'Waiting';
    return `Reading the ${state.value.busy}…`;
  });
  watch(phase, (now) => {
    if (now !== undefined) announce(now);
  });
  async function ask(place: string, write: () => Promise<OutputResult<FileSummary>>): Promise<void> {
    // One file at a time: the buttons are aria-disabled meanwhile, and the file being written keeps its place.
    if (state.value.busy !== undefined) return;
    asked.value = { place };
    const result = await write();
    asked.value = { place, result };
    if (result.ok) announce(savedNotice(result.summary));
    else announce(problem(result) ?? 'Cancelled', result.cancelled ? 'status' : 'alert');
  }
  return {
    state,
    asked,
    flanks,
    phase,
    extract: (place, options) => void ask(place, () => files.extract(options)),
    describe: (place, options) =>
      void ask(place, () => {
        described.value = options.source.run.runId;
        return files.describe(options);
      }),
    cancel: () => files.cancel(),
    problem,
  };
}
