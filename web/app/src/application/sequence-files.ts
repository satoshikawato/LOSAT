// The FASTA files of the letters of hits (design §11.4): NCBI's "FASTA (complete sequence)" and "FASTA (aligned sequences)"
// of the Descriptions' marked subjects and of the subject that the Alignments show. This is their one writer: each file
// names its HSPs (`HitSource`, from `ResultsBrowser.hitSources`), domain/extraction.ts plans the intervals of their
// records, and `residues` gives the letters, read by the engine's reader from the run's own input. What cannot be written
// is listed with its reason (`notWritten`), and the rest is written.
//
// Only a completed run has HSPs to write. The subjects of a search of a database (`-db`) are in its files, whose letters
// the page does not read: no file is written of them. A file is written as it is read, through the writer of the exports
// (design §12.1), so that neither a file nor a long record is held whole; one file at a time. The writing itself
// (sequence-writing.ts) loads on the first Download, so that the page's first load does not carry it: a load that fails
// is a file that could not be written, and the screen gives the remedy.
import { failureText, type InputRole, type ProgramId } from 'losat/domain';
import { isUnavailable, UnavailableError } from 'losat/ports';
import type { HspCoordinates, Interval } from '../domain/coordinates';
import type { ExtractionJoin, ExtractionRegion, ResidueSource } from '../domain/extraction';
import type { ResidueUnit } from '../domain/programs';
import type { QueryFileSnapshot, RunSnapshot } from '../domain/run';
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
  /** The record's position in the run's input of `role`, from 0. */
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
  /** A file is being written; another waits until it ends. */
  readonly busy?: 'sequences';
  /** How far the file being written is: of the records whose letters it needs, each once (`records`), those that have been read. None until that is known. */
  readonly progress?: { readonly read: number; readonly records: number };
  /** Why the last file was refused or failed. */
  readonly message?: string;
  /** The last file written. */
  readonly last?: SequencesSummary;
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
}

export interface SequenceFilesDeps {
  /** The coordinator's state: which runs completed. */
  readonly runs: Store<AppState>;
  /** Where the letters and the titles of the runs' records are read, for one file (`openRunResidues`, residues.ts). */
  readonly residues: ResidueSources;
  readonly downloader: Pick<Downloader, 'open'>;
  /** The letters read together at most (`EXTRACTION_READ_RESIDUES`, a whole number of lines); tests lower it. */
  readonly readResidueLimit?: number;
  /** `PROGRESS_MS`; tests lower it, and 0 tells every count. */
  readonly progressMs?: number;
}

/**
 * Whether the results of a run offer the files of their subjects' letters ("Download" in the Descriptions and the
 * Alignments): not for a search of a database (`-db`), whose letters the page does not read (`DATABASE_SUBJECTS`,
 * sequence-writing.ts).
 */
export const offersSequenceFiles = (snapshot: Pick<RunSnapshot, 'database'>): boolean => snapshot.database === undefined;

const INITIAL: SequenceFilesState = Object.freeze<SequenceFilesState>({});

/** Why a file could not be written when the code that writes it (sequence-writing.ts) could not be loaded. */
export const WRITING_NOT_LOADED = 'the code that writes them could not be loaded';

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
    return this.write(options.sources, async (signal, tell) => {
      const { writeSequences } = await import('./sequence-writing').catch((error: unknown) => {
        throw new UnavailableError(WRITING_NOT_LOADED, { cause: error });
      });
      signal.throwIfAborted();
      return writeSequences(this.deps, options, signal, tell);
    });
  }

  /** Ends the writing of the file being written, if one is: nothing is saved. */
  cancel(): void {
    this.writing?.abort(new Error('cancelled'));
  }

  /** Writes one file at a time. `write` tells how far it is as often as it likes: the state has it at most once in `PROGRESS_MS`. */
  private async write(
    chosen: readonly HitSource[],
    write: (signal: AbortSignal, tell: (read: number, records: number) => void) => Promise<SequencesSummary>,
  ): Promise<OutputResult<SequencesSummary>> {
    const state = this.state.get();
    if (state.busy !== undefined) return this.refuse('Another FASTA file is being written. Wait until it ends.');
    if (chosen.length === 0) return this.refuse('Select one or more sequences.');
    const refused = this.refusal(chosen);
    if (refused !== undefined) return this.refuse(refused);
    this.set({ busy: 'sequences', message: undefined });
    const { signal } = (this.writing = new AbortController());
    const ended = { busy: undefined, progress: undefined };
    const progress = lastOfEach<NonNullable<SequenceFilesState['progress']>>(this.deps.progressMs ?? PROGRESS_MS, (now) => this.set({ progress: now }));
    try {
      const summary = await write(signal, (read, records) => progress.give({ read, records })).finally(progress.end);
      this.set({ ...ended, last: summary });
      return { ok: true, summary };
    } catch (error) {
      if (signal.aborted) {
        this.set(ended);
        return { ok: false, cancelled: true, message: 'The sequences were not written: cancelled.' };
      }
      const message = `The sequences could not be written: ${failureText(error).message}`;
      this.set({ ...ended, message });
      return { ok: false, message, ...(isUnavailable(error) ? { unavailable: true as const } : {}) };
    } finally {
      this.writing = undefined;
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
    this.set({ message });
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
