// The files of the "Download" of the Descriptions and the Alignments. The FASTA files of the letters of hits (design §11.4):
// NCBI's "FASTA (complete sequence)" and "FASTA (aligned sequences)", and the aligned part with flanks, of the Descriptions'
// marked subjects and of the subject that the Alignments show; and NCBI's "Descriptions Table (CSV)" of the marked subjects
// (`describe`), whose rows come from `ResultsBrowser.descriptions`. This is their one writer: each FASTA file names its HSPs
// (`HitSource`, from `ResultsBrowser.hitSources`), domain/extraction.ts plans the intervals of their records, and `residues`
// gives the letters, read by the engine's reader from the run's own input, or for the subjects of a search of a database
// (`-db`) by blastdbcmd from the database's files. What cannot be written is listed with its reason (`notWritten`), and the
// rest is written.
//
// Only a completed run has HSPs to write. A file is written as it is read, through the writer of the exports
// (design §12.1), so that neither a file nor a long record is held whole; one file at a time. The writing itself
// (sequence-writing.ts) loads on the first Download, so that the page's first load does not carry it: a load that fails
// is a file that could not be written, and the screen gives the remedy.
import { failureText, type ProgramId } from 'losat/domain';
import { isUnavailable, UnavailableError } from 'losat/ports';
import type { Interval, SubjectCoordinates } from '../domain/coordinates';
import type { DescriptionsRow } from '../domain/descriptions-csv';
import type { ExtractionRegion } from '../domain/extraction';
import type { ResidueUnit } from '../domain/programs';
import type { Downloader } from '../ports/download';
import type { AppState, RunView } from './coordinator';
import type { ResidueSources } from './residues';
import { unavailableMessage, type HspId } from './results';
import { isToolRun } from './run-kept';
import { Store } from './store';

/** How often the page is told how far a file is, at most (ms): each time, it draws the file's status again. */
export const PROGRESS_MS = 100;

/** The subject of an HSP, as the run's results show it. */
export interface HitRecord {
  /** The HSP's `s_idx`: the subject's position in the run's subject input, or its OID in the database of a run of -db. */
  readonly position: number;
  /** The ID that the results show (`recordName`, or the outfmt 6 ID of a record of no FASTA input). */
  readonly id: string;
  /** The length that the results show, in `unit`. */
  readonly length: number;
  readonly unit: ResidueUnit;
  /** Where the run found the subject as a query: that query's position, or null where the run's queries do not tell which (`foundQueries`). */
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
}

/** An HSP of a file (`ResultsBrowser.hitSources`). */
export interface HitSource {
  readonly id: HspId;
  readonly run: HitRun;
  readonly subject: HitRecord;
  /** The HSP record's coordinates on the subject, as written (domain/coordinates.ts). */
  readonly coordinates: SubjectCoordinates;
}

/** A subject's description, on one line; or why the results do not show it, as a sentence: its cell is empty. */
export type DescriptionTitle = { readonly title: string } | { readonly missing: string };

/** The rows of a file of the Descriptions (`ResultsBrowser.descriptions`), in its order. */
export interface DescriptionsSource {
  readonly run: HitRun;
  readonly rows: readonly (DescriptionsRow & {
    /** The subject's description, read now where it is not on the page yet; rejects where it cannot be read. */
    readonly title: () => Promise<DescriptionTitle>;
  })[];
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

/** Subjects whose descriptions a file of the Descriptions does not have, as their cells are empty, and why. */
export interface NoDescriptions {
  /** The subjects' IDs as the file has them, in its order. */
  readonly subjects: readonly string[];
  /** One sentence. */
  readonly reason: string;
}

/** A sequence that a record's end cut. */
export interface ClippedSequence {
  /** The record's name in the header (`recordLabel`). */
  readonly name: string;
  readonly runNumber: number;
  readonly round: number;
  readonly hsps: readonly string[];
  readonly requested: Interval;
  readonly actual: Interval;
  readonly recordLength: number;
  readonly unit: ResidueUnit;
}

/** What `extract` wrote. */
export interface SequencesSummary {
  readonly fileName: string;
  /** The HSPs asked for, `notWritten` among them. */
  readonly hsps: number;
  /** FASTA records written. */
  readonly sequences: number;
  readonly bytes: number;
  readonly notWritten: readonly NotWritten[];
  /** The sequences that a record's end cut, with the interval asked for and the one written. */
  readonly clipped: readonly ClippedSequence[];
}

/** What `describe` wrote. */
export interface DescriptionsSummary {
  readonly fileName: string;
  /** The rows written: one for each subject. */
  readonly sequences: number;
  readonly bytes: number;
  readonly notWritten: readonly NoDescriptions[];
}

export type FileSummary = SequencesSummary | DescriptionsSummary;

/**
 * `cancelled`: the user ended it (`cancel`), and no message is shown. `unavailable`: a part of LOSAT could not be loaded or
 * stopped (an UnavailableError; also the code that writes the file, `WRITING_NOT_LOADED`), and the screen gives the remedy
 * (`withRemedy`).
 */
export type OutputResult<S> =
  | { readonly ok: true; readonly summary: S }
  | { readonly ok: false; readonly message: string; readonly cancelled?: true; readonly unavailable?: true };

/** What a file has of the hits: their letters, or their rows of the Descriptions. */
export type FileContent = 'sequences' | 'descriptions';

export interface SequenceFilesState {
  /** A file is being written, from when the code that writes it has loaded (`SequenceFiles.write`); another waits until it ends. */
  readonly busy?: FileContent;
  /**
   * How far the file being written is: of the records whose letters (or descriptions) it needs, each once (`records`), those
   * that have been read. None until that is known.
   */
  readonly progress?: { readonly read: number; readonly records: number };
}

export interface ExtractOptions {
  /** The HSPs to write. */
  readonly sources: readonly HitSource[];
  readonly fileName: string;
  /** The HSP's interval, that with flanks, or the whole record. */
  readonly region: ExtractionRegion;
}

export interface DescribeOptions {
  readonly source: DescriptionsSource;
  readonly fileName: string;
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

const INITIAL: SequenceFilesState = Object.freeze<SequenceFilesState>({});

/** Why a file could not be written when the code that writes it (sequence-writing.ts) could not be loaded. */
export const WRITING_NOT_LOADED = 'the code that writes them could not be loaded';

/** The code that writes the files, which loads on the first Download. */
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
    const runs = options.sources.map(({ run }) => run);
    return this.write('sequences', runs, ({ writeSequences }, signal, tell) => writeSequences(this.deps, options, signal, tell));
  }

  /**
   * Saves rows of the Descriptions as one CSV file (domain/descriptions-csv.ts), in the order given. A description that the
   * results do not show is empty in the file, as in its cell (`notWritten` says why); one that cannot be read saves nothing
   * and says why.
   */
  async describe(options: DescribeOptions): Promise<OutputResult<DescriptionsSummary>> {
    const { rows, run } = options.source;
    return this.write('descriptions', rows.length === 0 ? [] : [run], ({ writeDescriptions }, signal, tell) => writeDescriptions(this.deps, options, signal, tell));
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
  private async write<S extends FileSummary>(
    content: FileContent,
    chosen: readonly HitRun[],
    write: (code: SequenceWriting, signal: AbortSignal, tell: (read: number, records: number) => void) => Promise<S>,
  ): Promise<OutputResult<S>> {
    const state = this.state.get();
    if (state.busy !== undefined || this.writing !== undefined) return this.refuse('Another file is being written. Wait until it ends.');
    if (chosen.length === 0) return this.refuse('Select one or more sequences.');
    const refused = this.refusal(content, chosen);
    if (refused !== undefined) return this.refuse(refused);
    const { signal } = (this.writing = new AbortController());
    try {
      const code = await writingCode();
      signal.throwIfAborted();
      this.set({ busy: content });
      const progress = lastOfEach<NonNullable<SequenceFilesState['progress']>>(this.deps.progressMs ?? PROGRESS_MS, (now) => this.set({ progress: now }));
      const summary = await write(code, signal, (read, records) => progress.give({ read, records })).finally(progress.end);
      return { ok: true, summary };
    } catch (error) {
      if (signal.aborted) return { ok: false, cancelled: true, message: `The ${content} were not written: cancelled.` };
      const message = `The ${content} could not be written: ${failureText(error).message}`;
      return { ok: false, message, ...(isUnavailable(error) ? { unavailable: true as const } : {}) };
    } finally {
      this.writing = undefined;
      this.set({ busy: undefined, progress: undefined });
    }
  }

  /** Why the hits of these runs are refused, or undefined when every one has completed. */
  private refusal(content: FileContent, chosen: readonly HitRun[]): string | undefined {
    const runs = this.runs();
    for (const [runId, number] of new Map(chosen.map((run) => [run.runId, run.number]))) {
      const run = runs.get(runId);
      if (run?.status === 'completed') continue;
      return `Only the ${content} of completed runs can be written. ${run === undefined ? `Run ${number} is not on this page.` : unavailableMessage(run)}`;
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
