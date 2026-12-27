// The candidates (plan §5.7, design §11.4, REQ-14): HSPs that the user collects from the results of several runs. Each is
// held by its identity (run, query record, round, rank) with the values that the list shows, a note and when it was
// added; the list has an order that the user changes, and a selection. Two files are made of the selected ones, kept
// apart: the letters of their records and their gapped alignments. SequenceFiles (sequence-files.ts) writes both.
//
// Candidates are plain data and no run's tables: they stay, with their notes, when the browser removes the stored results
// of their run (`resultsLost`). Their sequences can still be written then, as the letters come from the run's own input or
// its database; their alignments cannot. Only a completed run has HSP records to take candidates from (REQ-10). Each
// operation is linear in the number of candidates (sorting n log n).
import type { Outfmt6Row } from '../domain/outfmt6';
import type { StoredResultsCheck } from '../ports/data';
import type { AppState, RunView } from './coordinator';
import { unavailableMessage, type HspId } from './results';
import { isToolRun } from './run-kept';
import type { AlignedSource, AlignmentsSummary, ExtractOptions, HitRun, OutputResult, SequenceFiles, SequencesSummary } from './sequence-files';
import { Store } from './store';

/** The names of the two files; they never name an input (an application choice). */
export const SEQUENCES_FILE = 'losat-candidates.fa';
export const ALIGNMENTS_FILE = 'losat-candidates-aligned.fa';

export interface Candidate extends CandidateSource {
  /** `candidateKey(id)`: the same HSP has the same key. */
  readonly key: string;
  /** The user's note (free text). */
  readonly note: string;
  /** When the candidate was added (ms since the epoch). */
  readonly addedAt: number;
  /** The order of addition over the life of the page, also among candidates added at once. */
  readonly serial: number;
}

/** The orders that `sortBy` gives the list. */
export type CandidateOrder =
  /** The order of addition. */
  | 'added'
  /** The run's number, then the engine's order of the HSPs (their index). */
  | 'run'
  /** The subject's ID, then the HSP's position on it (its smaller, then larger coordinate), then the run. */
  | 'subject';

/** The run that a candidate comes from. */
export interface CandidateRun extends HitRun {
  /** The run's name (NCBI's "Job Title"), if it has one. */
  readonly title?: string;
}

/** What a candidate is made of (`ResultsBrowser.candidateSources`). */
export interface CandidateSource extends AlignedSource {
  readonly run: CandidateRun;
  /** The HSP's outfmt 6 row, split into its fields as the engine wrote them. */
  readonly row: Outfmt6Row;
}

export type AddResult =
  | { readonly ok: true; readonly added: number; /** In the list before, or given twice. */ readonly already: number }
  | { readonly ok: false; readonly message: string };

export interface CandidatesState {
  /** In the user's order: added at the end, moved, or sorted (`sortBy`). */
  readonly candidates: readonly Candidate[];
  /** Keys of the candidates that the files are made of. */
  readonly selected: ReadonlySet<string>;
  /** The runs whose stored results cannot be read back (`resultsLost`), by run ID: the browser removed them, or their reading failed. */
  readonly lost: ReadonlyMap<string, 'removed' | 'unreadable'>;
  /** Why the last addition or file was refused or failed. */
  readonly message?: string;
  /** The last file written. */
  readonly last?: SequencesSummary | AlignmentsSummary;
}

/** A run that candidates come from: its command, inputs, database, build and times are in `run`. */
export interface CandidateOrigin {
  readonly run: RunView;
  /** The number of its candidates in the list. */
  readonly candidates: number;
}

export interface CandidatesDeps {
  /** The coordinator's state: which runs completed. */
  readonly runs: Store<AppState>;
  /** The one writer of the FASTA files of HSPs (sequence-files.ts); the screen reads its state, and cancels it. */
  readonly files: Pick<SequenceFiles, 'extract' | 'exportAlignments'>;
  readonly now: () => number;
}

/** The key of an HSP in the list: `runId/qIdx/round/rank`. */
export const candidateKey = (id: HspId): string => `${id.runId}/${id.qIdx}/${id.round}/${id.rank}`;

const INITIAL: CandidatesState = Object.freeze<CandidatesState>({ candidates: Object.freeze([]), selected: new Set<string>(), lost: new Map<string, never>() });

export class Candidates {
  readonly state = new Store<CandidatesState>(INITIAL);
  private serial = 0;

  constructor(private readonly deps: CandidatesDeps) {}

  /**
   * Adds HSPs at the end of the list, selected, in the order given; one that the list has stays where it is, with its
   * note. Refused, with nothing added, when the run of an HSP has not completed (REQ-10).
   */
  add(sources: readonly CandidateSource[]): AddResult {
    const refused = this.refusal(sources);
    if (refused !== undefined) return this.refuse(refused);
    const state = this.state.get();
    const present = new Set(state.candidates.map((candidate) => candidate.key));
    const selected = new Set(state.selected);
    const addedAt = this.deps.now();
    const added: Candidate[] = [];
    for (const source of sources) {
      const key = candidateKey(source.id);
      if (present.has(key)) continue;
      present.add(key);
      selected.add(key);
      added.push({ ...source, key, note: '', addedAt, serial: this.serial++ });
    }
    this.set({ candidates: [...state.candidates, ...added], selected, message: undefined });
    return { ok: true, added: added.length, already: sources.length - added.length };
  }

  remove(keys: readonly string[]): void {
    const gone = new Set(keys);
    const state = this.state.get();
    this.set({
      candidates: state.candidates.filter((candidate) => !gone.has(candidate.key)),
      selected: new Set([...state.selected].filter((key) => !gone.has(key))),
    });
  }

  /** Moves a candidate to position `toIndex` (0-based, kept within the list). */
  move(key: string, toIndex: number): void {
    const candidates = [...this.state.get().candidates];
    const from = candidates.findIndex((candidate) => candidate.key === key);
    if (from < 0) return;
    const to = Math.max(0, Math.min(candidates.length - 1, Math.trunc(toIndex)));
    if (to === from) return;
    const [moved] = candidates.splice(from, 1);
    candidates.splice(to, 0, moved!);
    this.set({ candidates });
  }

  /** Puts the list in an order; later moves start from it. */
  sortBy(order: CandidateOrder): void {
    this.set({ candidates: [...this.state.get().candidates].sort(COMPARE[order]) });
  }

  setNote(key: string, note: string): void {
    this.set({ candidates: this.state.get().candidates.map((candidate) => (candidate.key === key ? { ...candidate, note } : candidate)) });
  }

  /** Selects or deselects candidates. */
  select(keys: readonly string[], on: boolean): void {
    const state = this.state.get();
    const present = new Set(state.candidates.map((candidate) => candidate.key));
    const selected = new Set(state.selected);
    for (const key of keys) {
      if (!present.has(key)) continue;
      if (on) selected.add(key);
      else selected.delete(key);
    }
    this.set({ selected });
  }

  selectAll(on: boolean): void {
    this.set({ selected: new Set(on ? this.state.get().candidates.map((candidate) => candidate.key) : []) });
  }

  /** Empties the list. The runs and their results are not touched. */
  clear(): void {
    this.set({ candidates: [], selected: new Set(), message: undefined, last: undefined });
  }

  /** Takes the answer of a check of the stored results (`RunStore.checkStoredResults`): the candidates and notes stay. */
  resultsLost(check: StoredResultsCheck): void {
    this.set({ lost: new Map([...check.unreadable.map((id) => [id, 'unreadable'] as const), ...check.removed.map((id) => [id, 'removed'] as const)]) });
  }

  /** The runs that have candidates, by their number. */
  origins(): readonly CandidateOrigin[] {
    const counts = new Map<string, number>();
    for (const { run } of this.state.get().candidates) counts.set(run.runId, (counts.get(run.runId) ?? 0) + 1);
    return [...this.runs().values()]
      .filter((run) => counts.has(run.snapshot.runId))
      .map((run) => ({ run, candidates: counts.get(run.snapshot.runId)! }))
      .sort((a, b) => a.run.snapshot.number - b.run.snapshot.number);
  }

  /** Saves the letters of the selected candidates' records as one FASTA file, in the order of the list (`SequenceFiles.extract`). */
  async extract(options: Omit<ExtractOptions, 'sources' | 'fileName' | 'form'> = {}): Promise<OutputResult<SequencesSummary>> {
    return this.write((sources) => this.deps.files.extract({ ...options, sources, fileName: SEQUENCES_FILE, form: 'candidates' }));
  }

  /** Saves the gapped alignments of the selected candidates, in the order of the list (`SequenceFiles.exportAlignments`). */
  async exportAlignments(): Promise<OutputResult<AlignmentsSummary>> {
    return this.write((sources) => this.deps.files.exportAlignments({ sources, fileName: ALIGNMENTS_FILE }));
  }

  /** Writes a file of the selected candidates, and keeps what it wrote or why it failed; a cancelled one leaves both as they were. */
  private async write<S extends SequencesSummary | AlignmentsSummary>(write: (sources: readonly Candidate[]) => Promise<OutputResult<S>>): Promise<OutputResult<S>> {
    const { candidates, selected } = this.state.get();
    const chosen = candidates.filter((candidate) => selected.has(candidate.key));
    if (chosen.length === 0) return this.refuse('Select one or more candidates.');
    this.set({ message: undefined });
    const result = await write(chosen);
    if (result.ok) this.set({ last: result.summary });
    else if (result.cancelled !== true) this.set({ message: result.message });
    return result;
  }

  /** Why HSPs are refused (REQ-10), or undefined when every run of theirs has completed. */
  private refusal(sources: readonly CandidateSource[]): string | undefined {
    const runs = this.runs();
    for (const [runId, number] of new Map(sources.map(({ run }) => [run.runId, run.number]))) {
      const run = runs.get(runId);
      if (run?.status === 'completed') continue;
      return `Only HSPs of completed runs can be candidates. ${run === undefined ? `Run ${number} is not on this page.` : unavailableMessage(run)}`;
    }
    return undefined;
  }

  private runs(): ReadonlyMap<string, RunView> {
    return new Map(this.deps.runs.get().runs.flatMap((run) => (isToolRun(run) ? [] : [[run.snapshot.runId, run] as const])));
  }

  private refuse(message: string): { readonly ok: false; readonly message: string } {
    this.set({ message });
    return { ok: false, message };
  }

  private set(change: { [K in keyof CandidatesState]?: CandidatesState[K] | undefined }): void {
    const next = Object.entries({ ...this.state.get(), ...change }).filter(([, value]) => value !== undefined);
    this.state.set(Object.fromEntries(next) as unknown as CandidatesState);
  }
}

const compareText = (a: string, b: string): number => (a < b ? -1 : a > b ? 1 : 0);
const subjectFrom = ({ coordinates }: Candidate): number => Math.min(coordinates.s_start, coordinates.s_end);
const subjectTo = ({ coordinates }: Candidate): number => Math.max(coordinates.s_start, coordinates.s_end);
const byRun = (a: Candidate, b: Candidate): number => a.run.number - b.run.number || a.index - b.index;

const COMPARE: Readonly<Record<CandidateOrder, (a: Candidate, b: Candidate) => number>> = {
  added: (a, b) => a.serial - b.serial,
  run: byRun,
  subject: (a, b) =>
    compareText(a.subject.id, b.subject.id) ||
    subjectFrom(a) - subjectFrom(b) ||
    subjectTo(a) - subjectTo(b) ||
    a.run.number - b.run.number ||
    a.subject.position - b.subject.position ||
    a.index - b.index,
};
