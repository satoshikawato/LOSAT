// The candidates (plan §5.7, design §11.4, REQ-14): HSPs that the user collects from the results of several runs. Each is
// held by its identity (run, query record, round, rank) with the values that the list shows, a note and when it was
// added; the list has an order that the user changes, and a selection. Two files are made of candidates, kept apart:
// the letters of their records (domain/extraction.ts plans the intervals, `residues` gives the letters), one sequence for
// each HSP or one from the smallest to the largest position on each record; and their gapped alignments, the aligned rows
// of their HSP records. What cannot be written is listed with its reason (`notWritten`), and the rest is written.
//
// Candidates are plain data and no run's tables: they stay, with their notes, when the browser removes the stored results
// of their run (`resultsLost`). Their sequences can still be written then, as the letters come from the run's own input or
// its database; their alignments cannot. Only a completed run has HSP records to take candidates from (REQ-10). Each
// operation is linear in the number of candidates (sorting n log n), and both files are written as they are read,
// through the writer of the exports (design §12.1), so that neither a file nor a long record is held whole.
import { failureText, type InputRole, type ProgramId } from 'losat/domain';
import { isUnavailable, type HspRecord } from 'losat/ports';
import { isClipped, type HspCoordinates, type Interval } from '../domain/coordinates';
import {
  alignmentFasta,
  EXTRACTION_READ_RESIDUES,
  extractionFasta,
  extractionTarget,
  hspLabel,
  planExtraction,
  recordLabel,
  type ExtractedHsp,
  type ExtractionJoin,
  type ExtractionRegion,
  type ResidueSource,
  type RunRef,
  type SequenceForm,
} from '../domain/extraction';
import type { Outfmt6Row } from '../domain/outfmt6';
import type { ResidueUnit } from '../domain/programs';
import type { QueryFileSnapshot } from '../domain/run';
import type { RunStore, StoredResultsCheck } from '../ports/data';
import type { Downloader } from '../ports/download';
import type { AppState, RunView } from './coordinator';
import { writeFile } from './export-writer';
import type { RunResidues } from './residues';
import { unavailableMessage, unreadableResults, type HspId } from './results';
import { isToolRun } from './run-kept';
import { Store } from './store';

/** The names of the two files; they never name an input (an application choice). */
export const SEQUENCES_FILE = 'losat-candidates.fa';
export const ALIGNMENTS_FILE = 'losat-candidates-aligned.fa';
export const FASTA_MIME = 'text/plain';
/** The HSP records that `exportAlignments` reads together at most. */
export const HSP_RECORD_BATCH = 1_000;
/** The aligned letters (both rows, by the HSPs' alignment lengths) that it reads together at most, but for one longer HSP. */
export const HSP_RECORD_LETTERS = 8 * 1024 * 1024;

/** How often the page is told how far a file is, at most (ms): each time, it draws the candidates again. */
export const PROGRESS_MS = 100;

/** A record of a run that an HSP lies on, as the run's results show it. */
export interface CandidateRecord {
  /** The HSP's `q_idx` or `s_idx`: the record's position in the run's input, or its OID in the database of a run of -db. */
  readonly position: number;
  /** The ID that the results show (`recordName`, or the outfmt 6 ID of a record of no FASTA input). */
  readonly id: string;
  /** The length that the results show, in `unit`. */
  readonly length: number;
  readonly unit: ResidueUnit;
  /** For a subject that the run found as a query: that query's position, or null where the run's queries do not tell which (`foundQueries`). */
  readonly foundAs?: number | null;
}

/** The run that a candidate comes from. */
export interface CandidateRun {
  readonly runId: string;
  /** The run's number in the working session (`RunSnapshot.number`). */
  readonly number: number;
  /** The run's name (NCBI's "Job Title"), if it has one. */
  readonly title?: string;
  readonly program: ProgramId;
  /** The run searched a database (`-db`), whose OIDs its subjects' positions are. */
  readonly database?: true;
  /** The run's query is the file of this option, not FASTA records. */
  readonly queryFile?: QueryFileSnapshot['flag'];
}

/** What a candidate is made of (`ResultsBrowser.candidateSources`). */
export interface CandidateSource {
  readonly id: HspId;
  /** The engine's HSP index (docs/web/abi_v2.md §8): its position in the run's final hit list. */
  readonly index: number;
  readonly run: CandidateRun;
  readonly query: CandidateRecord;
  readonly subject: CandidateRecord;
  /** The HSP record's coordinates and frames, as written (domain/coordinates.ts). */
  readonly coordinates: HspCoordinates;
  /** The HSP's outfmt 6 row, split into its fields as the engine wrote them. */
  readonly row: Outfmt6Row;
}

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

/** HSPs of one result list (a run's, or a PSI-BLAST round's) that a file does not have, and why. */
export interface NotWritten {
  readonly runNumber: number;
  /** The PSI-BLAST round, 0 without rounds. */
  readonly round: number;
  /** The labels `Q.R` of the HSPs (`hspLabel`), in the order of the candidates. */
  readonly hsps: readonly string[];
  /** One sentence. */
  readonly reason: string;
}

/** A sequence that a record's end cut. */
export interface ClippedSequence {
  /** The record's name in the header (`recordLabel`). */
  readonly name: string;
  readonly runNumber: number;
  readonly round: number;
  readonly role: InputRole;
  /** As the header's `{role}_record` (this plus 1) or `subject_oid` (`source` 'database') counts it. */
  readonly position: number;
  readonly source: ResidueSource;
  readonly hsps: readonly string[];
  readonly requested: Interval;
  readonly actual: Interval;
  readonly recordLength: number;
  readonly unit: ResidueUnit;
}

/** What `extract` wrote. */
export interface SequencesSummary {
  readonly output: 'sequences';
  readonly fileName: string;
  readonly role: InputRole;
  /** The HSPs asked for, `notWritten` among them. */
  readonly candidates: number;
  /** FASTA records written. */
  readonly sequences: number;
  readonly bytes: number;
  readonly notWritten: readonly NotWritten[];
  /** The sequences that a record's end cut, with the interval asked for and the one written. */
  readonly clipped: readonly ClippedSequence[];
  /** What the extraction did not decide: the strand of an HSP of one letter (`ExtractionPlan.notes`). */
  readonly notes: readonly string[];
}

/** What `exportAlignments` wrote. */
export interface AlignmentsSummary {
  readonly output: 'alignments';
  readonly fileName: string;
  /** The HSPs asked for, `notWritten` among them. */
  readonly candidates: number;
  /** HSPs written (a query and a subject record each). */
  readonly alignments: number;
  readonly bytes: number;
  readonly notWritten: readonly NotWritten[];
}

/**
 * `cancelled`: the user ended it (`cancel`), and no message is shown. `unavailable`: a part of LOSAT could not be loaded or
 * stopped (an UnavailableError), and the screen gives the remedy with what a reload loses (`withRemedy`).
 */
export type OutputResult<S> =
  | { readonly ok: true; readonly summary: S }
  | { readonly ok: false; readonly message: string; readonly cancelled?: true; readonly unavailable?: true };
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
  /** The file being written; another waits until it ends. */
  readonly busy?: 'sequences' | 'alignments';
  /**
   * How far the file being written is: of the records whose letters it needs, each once (`records`), those that have been
   * read, or of the HSPs of the alignments. None until that is known.
   */
  readonly progress?: { readonly read: number; readonly records: number };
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

export interface AlignmentOptions {
  /** The HSPs to write; the selected candidates by default. */
  readonly sources?: readonly CandidateSource[];
  readonly fileName?: string;
}

export interface ExtractOptions extends AlignmentOptions {
  /** The records to read: the subjects' (default) or the queries'. */
  readonly role?: InputRole;
  /** The HSP's interval (default), with flanks, or the whole record. */
  readonly region?: ExtractionRegion;
  /** One sequence for each HSP (default), or one region spanning them for each record. */
  readonly join?: ExtractionJoin;
  /** The file's form (domain/extraction.ts `SequenceForm`): the Candidates tab's (default), or NCBI's, of the "Download" of the Descriptions and the Alignments. */
  readonly form?: SequenceForm;
}

export interface CandidatesDeps {
  /** The coordinator's state: which runs completed. */
  readonly runs: Store<AppState>;
  /** The letters and the titles of the runs' records and of their databases, for one file: `openRunResidues`. */
  readonly residues: (signal: AbortSignal) => RunResidues;
  readonly data: Pick<RunStore, 'readHspRecords'>;
  readonly downloader: Pick<Downloader, 'open'>;
  readonly now: () => number;
  /** The letters read together at most (`EXTRACTION_READ_RESIDUES`, a whole number of lines); tests lower it. */
  readonly readResidueLimit?: number;
  /** `HSP_RECORD_BATCH` and `HSP_RECORD_LETTERS`; tests lower them. */
  readonly hspRecordBatch?: number;
  readonly hspRecordLetters?: number;
  /** `PROGRESS_MS`; tests lower it, and 0 tells every count. */
  readonly progressMs?: number;
}

/** The key of an HSP in the list: `runId/qIdx/round/rank`. */
export const candidateKey = (id: HspId): string => `${id.runId}/${id.qIdx}/${id.round}/${id.rank}`;

/**
 * The HSPs whose `role` sequences cannot be written, whatever the region, and why: known before anything is read, so that
 * the screen can say it beside the button (every HSP listed: nothing can be written).
 */
export function sequencesNotWritten(sources: readonly CandidateSource[], role: InputRole): readonly NotWritten[] {
  const list = new NotWrittenList();
  for (const source of sources) {
    const reason = noSequence(source, role);
    if (reason !== undefined) list.add(source, reason);
  }
  return list.entries;
}

function noSequence({ run, subject }: CandidateSource, role: InputRole): string | undefined {
  if (role === 'query') return run.queryFile === undefined ? undefined : `The query of the run is the file of ${run.queryFile}, not a FASTA sequence.`;
  return subject.foundAs === null
    ? 'The results show the subject as a query of the run, but its ID and length do not tell which query, so its letters cannot be read.'
    : undefined;
}

const NO_ALIGNED_ROWS = 'The HSP record has no aligned sequences.';

/** HSPs that a file does not have, those of one result list and one reason together. */
class NotWrittenList {
  readonly entries: Array<NotWritten & { readonly hsps: string[] }> = [];
  private readonly byReason = new Map<string, string[]>();

  add({ id, run }: CandidateSource, reason: string): void {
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

const INITIAL: CandidatesState = Object.freeze<CandidatesState>({ candidates: Object.freeze([]), selected: new Set<string>(), lost: new Map<string, never>() });

export class Candidates {
  readonly state = new Store<CandidatesState>(INITIAL);
  private serial = 0;
  /** Ends the writing of the file being written (`cancel`). */
  private writing: AbortController | undefined;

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

  /**
   * Saves the letters of the HSPs' records as one FASTA file (domain/extraction.ts), in the order of the candidates.
   * A failure to read saves nothing, leaves the candidates as they were, and says why.
   */
  async extract(options: ExtractOptions = {}): Promise<OutputResult<SequencesSummary>> {
    const { role = 'subject', region = { kind: 'hit' }, join = 'separate', fileName = SEQUENCES_FILE, form = 'candidates' } = options;
    return this.write('sequences', options.sources, async (chosen, signal, tell) => {
      const notWritten = sequencesNotWritten(chosen, role);
      const targets = chosen
        .filter((source) => noSequence(source, role) === undefined)
        .map((source) => {
          const { id, length, foundAs } = source[role];
          return extractionTarget(runRef(source), extractedHsp(source), role, { id, length, ...(foundAs == null ? {} : { foundAs }) });
        });
      if (targets.length === 0) throw new Error(reasonsOf(notWritten));
      const plan = planExtraction(targets, { region, join, form });
      const bytes = await writeFile(this.deps.downloader, fileName, FASTA_MIME, async (writer) => {
        const { read, close } = this.deps.residues(signal);
        try {
          for await (const block of extractionFasta(plan, read, this.deps.readResidueLimit ?? EXTRACTION_READ_RESIDUES, undefined, tell)) {
            signal.throwIfAborted();
            await writer.bytes(block);
          }
        } finally {
          close();
        }
      });
      return {
        ...{ output: 'sequences', fileName, role, candidates: chosen.length, sequences: plan.pieces.length, bytes, notWritten },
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
    });
  }

  /**
   * Saves the gapped alignments of the HSPs, in the order of the candidates: the query and subject rows of each HSP
   * record as the engine wrote them (design §11.4), never mixed with extracted letters. The HSP records are read some at
   * a time; those of a run whose stored results cannot be read are listed, and the other runs' are written.
   */
  async exportAlignments(options: AlignmentOptions = {}): Promise<OutputResult<AlignmentsSummary>> {
    const { fileName = ALIGNMENTS_FILE } = options;
    return this.write('alignments', options.sources, async (chosen, signal, tell) => {
      const notWritten = new NotWrittenList();
      const unreadable = new Map<string, string>();
      let alignments = 0;
      let read = 0;
      const bytes = await writeFile(this.deps.downloader, fileName, FASTA_MIME, async (writer) => {
        for (const batch of this.batches(chosen)) {
          tell(read, chosen.length);
          signal.throwIfAborted();
          const records = await this.hspRecords(batch, unreadable);
          signal.throwIfAborted();
          read += batch.length;
          for (const source of batch) {
            const record = records.get(source);
            const { query, subject } = source;
            const ids = { query: query.id, subject: subject.id, ...(subject.foundAs === undefined ? {} : { foundAs: subject.foundAs }) };
            const fasta = record === undefined ? undefined : alignmentFasta(runRef(source), record, ids);
            if (fasta === undefined) {
              notWritten.add(source, record === undefined ? unreadable.get(source.run.runId)! : NO_ALIGNED_ROWS);
            } else {
              alignments++;
              await writer.bytes(fasta);
              signal.throwIfAborted();
            }
          }
        }
        if (alignments === 0) throw new Error(reasonsOf(notWritten.entries));
      });
      return { output: 'alignments', fileName, candidates: chosen.length, alignments, bytes, notWritten: notWritten.entries };
    });
  }

  /** Ends the writing of the file being written, if one is: nothing is saved, and the candidates stay as they are. */
  cancel(): void {
    this.writing?.abort(new Error('cancelled'));
  }

  /**
   * Writes one file at a time of the HSPs given or, without them, of the selected candidates. `write` tells how far it is as
   * often as it likes: the state has it at most once in `PROGRESS_MS`.
   */
  private async write<S extends SequencesSummary | AlignmentsSummary>(
    output: S['output'],
    sources: readonly CandidateSource[] | undefined,
    write: (chosen: readonly CandidateSource[], signal: AbortSignal, tell: (read: number, records: number) => void) => Promise<S>,
  ): Promise<OutputResult<S>> {
    const state = this.state.get();
    if (state.busy !== undefined) return this.refuse('Another FASTA file is being written. Wait until it ends.');
    const chosen = sources ?? state.candidates.filter((candidate) => state.selected.has(candidate.key));
    if (chosen.length === 0) return this.refuse('Select one or more candidates.');
    const refused = this.refusal(chosen);
    if (refused !== undefined) return this.refuse(refused);
    this.set({ busy: output, message: undefined });
    const { signal } = (this.writing = new AbortController());
    const ended = { busy: undefined, progress: undefined };
    const progress = lastOfEach<NonNullable<CandidatesState['progress']>>(this.deps.progressMs ?? PROGRESS_MS, (now) => this.set({ progress: now }));
    try {
      const summary = await write(chosen, signal, (read, records) => progress.give({ read, records })).finally(progress.end);
      this.set({ ...ended, last: summary });
      return { ok: true, summary };
    } catch (error) {
      if (signal.aborted) {
        this.set(ended);
        return { ok: false, cancelled: true, message: `The ${output} were not written: cancelled.` };
      }
      const message = `The ${output} could not be written: ${failureText(error).message}`;
      this.set({ ...ended, message });
      return { ok: false, message, ...(isUnavailable(error) ? { unavailable: true as const } : {}) };
    } finally {
      this.writing = undefined;
    }
  }

  /** The HSPs in runs of at most the batch's records and aligned letters, in order. */
  private *batches(sources: readonly CandidateSource[]): Generator<readonly CandidateSource[], void, void> {
    const { hspRecordBatch = HSP_RECORD_BATCH, hspRecordLetters = HSP_RECORD_LETTERS } = this.deps;
    let first = 0;
    let letters = 0;
    for (const [i, source] of sources.entries()) {
      const own = 2 * Number(source.row.length);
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
   * read goes into `unreadable` with the reason, and is not read again.
   */
  private async hspRecords(batch: readonly CandidateSource[], unreadable: Map<string, string>): Promise<ReadonlyMap<CandidateSource, HspRecord>> {
    const byRun = new Map<string, CandidateSource[]>();
    for (const source of batch) {
      const list = byRun.get(source.run.runId);
      if (list === undefined) byRun.set(source.run.runId, [source]);
      else list.push(source);
    }
    const records = new Map<CandidateSource, HspRecord>();
    for (const [runId, list] of byRun) {
      if (unreadable.has(runId)) continue;
      try {
        const read = await this.deps.data.readHspRecords(runId, list.map((source) => source.index));
        list.forEach(({ id, index }, i) => {
          const record = read[i];
          if (record === undefined || record.q_idx !== id.qIdx || (record.round ?? 0) !== id.round || record.rank !== id.rank) {
            throw new Error(`HSP record ${index} is not HSP ${hspLabel(id.qIdx, id.rank)}`);
          }
        });
        list.forEach((source, i) => records.set(source, read[i]!));
      } catch (error) {
        unreadable.set(runId, unreadableResults(this.runs().get(runId)!, error));
      }
    }
    return records;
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

/**
 * Passes on the first of the values given at once, then in each `ms` the last of those given meanwhile, until `end`: what is
 * passed on is never older than `ms`.
 */
function lastOfEach<T>(ms: number, pass: (value: T) => void): { give(value: T): void; end(): void } {
  let timer: ReturnType<typeof setTimeout> | undefined;
  let waiting: { readonly value: T } | undefined;
  const give = (value: T): void => {
    if (timer !== undefined) {
      waiting = { value };
      return;
    }
    if (ms > 0) {
      timer = setTimeout(() => {
        timer = undefined;
        const next = waiting;
        waiting = undefined;
        if (next !== undefined) give(next.value);
      }, ms);
    }
    pass(value);
  };
  return { give, end: () => clearTimeout(timer) };
}

const runRef = ({ run }: CandidateSource): RunRef => ({ runId: run.runId, number: run.number, program: run.program, database: run.database === true });

/** The HSP record fields that extraction plans with, from the candidate's copy of them. */
const extractedHsp = ({ id, coordinates, subject }: CandidateSource): ExtractedHsp => ({
  ...coordinates,
  q_idx: id.qIdx,
  s_idx: subject.position,
  round: id.round,
  rank: id.rank,
});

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
