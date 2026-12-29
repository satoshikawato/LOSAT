// The FASTA files of hits (design §11.4): NCBI's "FASTA (complete sequence)" and "FASTA (aligned sequences)" of the
// Descriptions' marked subjects and of the subject that the Alignments show, and the Candidates tab's sequences and gapped
// alignments. This is their one writer: each file names its HSPs (`HitSource`, from the results browser),
// domain/extraction.ts plans the intervals of their records, and `residues` gives the letters, read by the engine's reader
// from the run's own input, or for the subjects of a search of a database (`-db`) by blastdbcmd from the database's files;
// the gapped alignments are the rows of the stored HSP records. What cannot be written is listed with its reason
// (`notWritten`), and the rest is written.
//
// Only a completed run has HSPs to write. A file is written as it is read, through the writer of the exports
// (design §12.1), so that neither a file nor a long record is held whole; one file at a time. The writing itself
// (sequence-writing.ts) loads with the first file, so that the page's first load does not carry it: a load that fails
// is a file that could not be written, and the screen gives the remedy.
import { failureText, type InputRole, type ProgramId } from 'losat/domain';
import { isUnavailable, UnavailableError } from 'losat/ports';
import type { HspCoordinates, Interval } from '../domain/coordinates';
import type { ExtractionJoin, ExtractionRegion, ResidueSource, SequenceForm } from '../domain/extraction';
import { hspLabel } from '../domain/hsp-table';
import type { ResidueUnit } from '../domain/programs';
import type { QueryFileSnapshot } from '../domain/run';
import type { RunStore } from '../ports/data';
import type { Downloader } from '../ports/download';
import type { AppState, RunView } from './coordinator';
import type { ResidueSources } from './residues';
import { unavailableMessage, type HspId } from './results';
import { isToolRun } from './run-kept';
import { Store } from './store';

/** How often the page is told how far a file is, at most (ms): each time, it draws the file's status again. */
export const PROGRESS_MS = 100;

/** A record of a run that an HSP lies on, as the run's results show it. */
export interface HitRecord {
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

/** The run of an HSP. */
export interface HitRun {
  readonly runId: string;
  /** The run's number in the working session (`RunSnapshot.number`). */
  readonly number: number;
  readonly program: ProgramId;
  /** The run searched a database (`-db`), whose OIDs its subjects' positions are. */
  readonly database?: true;
  /** The run's query is the file of this option, not FASTA records. */
  readonly queryFile?: QueryFileSnapshot['flag'];
}

/** An HSP of a file (`ResultsBrowser.hitSources`). */
export interface HitSource {
  readonly id: HspId;
  readonly run: HitRun;
  readonly query: HitRecord;
  readonly subject: HitRecord;
  /** The HSP record's coordinates and frames, as written (domain/coordinates.ts). */
  readonly coordinates: HspCoordinates;
}

/** An HSP whose HSP record can be read again (`exportAlignments`). */
export interface AlignedSource extends HitSource {
  /** The engine's HSP index (docs/web/abi_v2.md §8): its position in the run's final hit list. */
  readonly index: number;
  /** The alignment length that outfmt 6 writes (`HSP_RECORD_LETTERS`). */
  readonly alignmentLength: number;
}

/** HSPs of one result list (a run's, or a PSI-BLAST round's) that a file does not have, and why. */
export interface NotWritten {
  readonly runNumber: number;
  /** The PSI-BLAST round, 0 without rounds. */
  readonly round: number;
  /** The labels `Q.R` of the HSPs (`hspLabel`), in the order given. */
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
  readonly hsps: number;
  /** FASTA records written. */
  readonly sequences: number;
  readonly bytes: number;
  readonly notWritten: readonly NotWritten[];
  /** The sequences that a record's end cut, with the interval asked for and the one written. */
  readonly clipped: readonly ClippedSequence[];
  /** What the Candidates tab's file leaves undecided: the strand of an HSP of one letter (`ExtractionPlan.notes`). */
  readonly notes: readonly string[];
}

/** What `exportAlignments` wrote. */
export interface AlignmentsSummary {
  readonly output: 'alignments';
  readonly fileName: string;
  /** The HSPs asked for, `notWritten` among them. */
  readonly hsps: number;
  /** HSPs written (a query and a subject record each). */
  readonly alignments: number;
  readonly bytes: number;
  readonly notWritten: readonly NotWritten[];
}

/**
 * `cancelled`: the user ended it (`cancel`), and no message is shown. `unavailable`: a part of LOSAT could not be loaded or
 * stopped (an UnavailableError; also the code that writes the file, `WRITING_NOT_LOADED`), and the screen gives the remedy
 * (`withRemedy`).
 */
export type OutputResult<S> =
  | { readonly ok: true; readonly summary: S }
  | { readonly ok: false; readonly message: string; readonly cancelled?: true; readonly unavailable?: true };

export interface SequenceFilesState {
  /** A file is being written, from when the code that writes it has loaded (`SequenceFiles.write`); another waits until it ends. */
  readonly busy?: 'sequences' | 'alignments';
  /** How far the file being written is: of the records whose letters it needs, each once (`records`), those that have been read; of alignments, their HSPs. None until that is known. */
  readonly progress?: { readonly read: number; readonly records: number };
}

export interface ExtractOptions {
  /** The HSPs to write. */
  readonly sources: readonly HitSource[];
  readonly fileName: string;
  /** The records to read: the subjects' (default) or the queries'. */
  readonly role?: InputRole;
  /** The HSP's interval (default), with flanks, or the whole record. */
  readonly region?: ExtractionRegion;
  /** One sequence for each HSP (default), or one region spanning them for each record. */
  readonly join?: ExtractionJoin;
  /** The file's form (`SequenceForm`): NCBI's for the "Download", the Candidates tab's for its file; each caller names it. */
  readonly form: SequenceForm;
}

export interface AlignmentOptions {
  /** The HSPs to write. */
  readonly sources: readonly AlignedSource[];
  readonly fileName: string;
}

export interface SequenceFilesDeps {
  /** The coordinator's state: which runs completed. */
  readonly runs: Store<AppState>;
  /** Where the letters and the titles of the runs' records are read, for one file (`openRunResidues`, residues.ts). */
  readonly residues: ResidueSources;
  readonly data: Pick<RunStore, 'readHspRecords'>;
  readonly downloader: Pick<Downloader, 'open'>;
  /** The letters read together at most (`EXTRACTION_READ_RESIDUES`, a whole number of lines); tests lower it. */
  readonly readResidueLimit?: number;
  /** `HSP_RECORD_BATCH` and `HSP_RECORD_LETTERS` (sequence-writing.ts); tests lower them. */
  readonly hspRecordBatch?: number;
  readonly hspRecordLetters?: number;
  /** `PROGRESS_MS`; tests lower it, and 0 tells every count. */
  readonly progressMs?: number;
}

/**
 * The HSPs whose `role` sequences cannot be written, whatever the region, and why: known before anything is read, so that
 * the screen can say it beside the button (every HSP listed: nothing can be written).
 */
export function sequencesNotWritten(sources: readonly HitSource[], role: InputRole): readonly NotWritten[] {
  const list = new NotWrittenList();
  for (const source of sources) {
    const reason = noSequence(source, role);
    if (reason !== undefined) list.add(source, reason);
  }
  return list.entries;
}

export function noSequence({ run, subject }: HitSource, role: InputRole): string | undefined {
  if (role === 'query') return run.queryFile === undefined ? undefined : `The query of the run is the file of ${run.queryFile}, not a FASTA sequence.`;
  return subject.foundAs === null
    ? 'The results show the subject as a query of the run, but its ID and length do not tell which query, so its letters cannot be read.'
    : undefined;
}

/** HSPs that a file does not have, those of one result list and one reason together. */
export class NotWrittenList {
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

const INITIAL: SequenceFilesState = Object.freeze<SequenceFilesState>({});

/** Why a file could not be written when the code that writes it (sequence-writing.ts) could not be loaded. */
export const WRITING_NOT_LOADED = 'the code that writes them could not be loaded';

/** The code that writes the files, which loads with the first of them. */
const writingCode = () =>
  import('./sequence-writing').catch((error: unknown) => {
    throw new UnavailableError(WRITING_NOT_LOADED, { cause: error });
  });
type SequenceWriting = Awaited<ReturnType<typeof writingCode>>;

export class SequenceFiles {
  readonly state = new Store<SequenceFilesState>(INITIAL);
  /** Ends the writing of the file being written (`cancel`). */
  private writing: AbortController | undefined;

  constructor(private readonly deps: SequenceFilesDeps) {}

  /**
   * Saves the letters of the HSPs' records as one FASTA file (domain/extraction.ts), in the order given. A failure to read
   * saves nothing and says why.
   */
  async extract(options: ExtractOptions): Promise<OutputResult<SequencesSummary>> {
    return this.write('sequences', options.sources, ({ writeSequences }, signal, tell) => writeSequences(this.deps, options, signal, tell));
  }

  /**
   * Saves the gapped alignments of the HSPs, in the order given: the query and subject rows of each HSP record as the engine
   * wrote them (design §11.4), never mixed with extracted letters. Those of a run whose stored results cannot be read are
   * listed, and the other runs' are written.
   */
  async exportAlignments(options: AlignmentOptions): Promise<OutputResult<AlignmentsSummary>> {
    return this.write('alignments', options.sources, ({ writeAlignments }, signal, tell) => writeAlignments(this.deps, () => this.runs(), options, signal, tell));
  }

  /** Ends the writing of the file being written, if one is: nothing is saved. */
  cancel(): void {
    this.writing?.abort(new Error('cancelled'));
  }

  /**
   * Writes one file at a time. `write` tells how far it is as often as it likes: the state has it at most once in
   * `PROGRESS_MS`. The file is under way from the call (`writing`; a second one is refused) and `busy` from when the code
   * that writes it has loaded, in the same task as `write`'s first request: the screen says what the file does from `busy`
   * and the engine's queue (ui/fasta-files.ts), so the subjects of a database that wait for a run are told as "Waiting for
   * run N" first, not as "Reading the sequences…" while the code loads.
   */
  private async write<S extends SequencesSummary | AlignmentsSummary>(
    output: S['output'],
    chosen: readonly HitSource[],
    write: (code: SequenceWriting, signal: AbortSignal, tell: (read: number, records: number) => void) => Promise<S>,
  ): Promise<OutputResult<S>> {
    const state = this.state.get();
    if (state.busy !== undefined || this.writing !== undefined) return this.refuse('Another FASTA file is being written. Wait until it ends.');
    if (chosen.length === 0) return this.refuse('Select one or more sequences.');
    const refused = this.refusal(chosen);
    if (refused !== undefined) return this.refuse(refused);
    const { signal } = (this.writing = new AbortController());
    try {
      const code = await writingCode();
      signal.throwIfAborted();
      this.set({ busy: output });
      const progress = lastOfEach<NonNullable<SequenceFilesState['progress']>>(this.deps.progressMs ?? PROGRESS_MS, (now) => this.set({ progress: now }));
      const summary = await write(code, signal, (read, records) => progress.give({ read, records })).finally(progress.end);
      return { ok: true, summary };
    } catch (error) {
      if (signal.aborted) return { ok: false, cancelled: true, message: `The ${output} were not written: cancelled.` };
      const message = `The ${output} could not be written: ${failureText(error).message}`;
      return { ok: false, message, ...(isUnavailable(error) ? { unavailable: true as const } : {}) };
    } finally {
      this.writing = undefined;
      this.set({ busy: undefined, progress: undefined });
    }
  }

  /** Why HSPs are refused, or undefined when every run of theirs has completed. */
  private refusal(sources: readonly HitSource[]): string | undefined {
    const runs = this.runs();
    for (const [runId, number] of new Map(sources.map(({ run }) => [run.runId, run.number]))) {
      const run = runs.get(runId);
      if (run?.status === 'completed') continue;
      return `Only the sequences of completed runs can be written. ${run === undefined ? `Run ${number} is not on this page.` : unavailableMessage(run)}`;
    }
    return undefined;
  }

  private runs(): ReadonlyMap<string, RunView> {
    return new Map(this.deps.runs.get().runs.flatMap((run) => (isToolRun(run) ? [] : [[run.snapshot.runId, run] as const])));
  }

  private refuse(message: string): { readonly ok: false; readonly message: string } {
    return { ok: false, message };
  }

  private set(change: { [K in keyof SequenceFilesState]?: SequenceFilesState[K] | undefined }): void {
    const next = Object.entries({ ...this.state.get(), ...change }).filter(([, value]) => value !== undefined);
    this.state.set(Object.fromEntries(next) as unknown as SequenceFilesState);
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
