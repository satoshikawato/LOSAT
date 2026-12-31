// "Make database" on the Subject FASTA (line WUX, WUX-1b, 2026-12-01): a BLAST database of the subject, made in the browser by
// makeblastdb, the engine of Tools > makeblastdb, and put into the form's Database field through the hand-over of "Use as Database
// (-db)" (coordinator.madeDatabase, SearchDraft.setSubjectDatabaseFiles). Pressed only, never switched by itself: no size rule
// among the inputs that can be searched as FASTA, and a suggestion only on one that is too large for it (DW-62). The database replaces the subject only when the run completes with the subject the press made it of
// (sameSubject); otherwise it stays in Results ("Use as Database (-db)"). Removing an input of the subject cancels the run; any
// other change lets it end. No run is queued of a subject that the form no longer offers by then: nothing on the page would tell of it.

import type { ToolDescription } from 'losat/domain';
import { buildMakeblastdbArgv } from '../domain/tool-argv';
import { seqdbNameList } from '../domain/list-flags';
import { isTerminal, type ToolRunRecord } from '../domain/run';
import { failureSentence } from './availability';
import type { AppState, EnqueueResult, MadeDatabase, ToolRequest } from './coordinator';
import { isToolRun } from './run-kept';
import { sameSubject, subjectForDatabase, type SearchDraft, type SubjectDatabaseInput, type SubjectForDatabase } from './draft';
import { Store } from './store';

/**
 * The name of the database when makeblastdb cannot name it after `-in` (its `-in` holds a space, which makeblastdb refuses without
 * `-out`: `LOSAT/src/writedb/makeblastdb.rs`).
 */
export const SUBJECT_DB_NAME = 'subject_db';

/** The most bytes of the run's stderr read for its first line. */
const STDERR_BYTES = 4096;

/**
 * What the page shows of `Make database`: nothing (`idle`), a database being made of `subject` (`reading` while its file is read
 * for the run, `runId` once that is queued, `queued` while it waits for the engine), or why the last one was not made. The page shows a job only beside the
 * subject it is for (sameSubject), and says what it waits for from the coordinator's state (`runs`) by ui/run-phase.ts
 * `makeDatabaseWaiting`, as a waiting run and output say it: a run, an output or the descriptions and alignments
 * being made from an archive, or the self-test, while its run is queued and before it has one.
 */
export type SubjectDatabaseState =
  | { readonly status: 'idle' }
  | { readonly status: 'making'; readonly subject: SubjectForDatabase; readonly reading?: true; readonly runId?: string; readonly queued?: true }
  | { readonly status: 'failed'; readonly subject: SubjectForDatabase; readonly message: string };

export interface SubjectDatabaseDeps {
  readonly draft: Pick<SearchDraft, 'state' | 'subjectDatabaseInput' | 'setSubjectDatabaseFiles'>;
  /** The coordinator's runs (`Coordinator.state`). */
  readonly runs: Pick<Store<AppState>, 'get' | 'subscribe'>;
  /** makeblastdb's options (`ToolEngine.describeTool`), for the Tools builder's order. */
  readonly describeTool: (tool: 'makeblastdb') => Promise<ToolDescription>;
  /** `Coordinator.enqueueTool`: in the step that puts the run into `runs`, `wanted` says whether to, and `onQueued` gets its id. */
  readonly enqueueTool: (request: ToolRequest, onQueued: (runId: string) => void, wanted: () => boolean) => Promise<EnqueueResult>;
  readonly cancel: (runId: string) => void;
  readonly madeDatabase: (runId: string) => Promise<MadeDatabase>;
  readonly readToolOutputPreview: (runId: string, key: string, maxBytes: number) => Promise<{ readonly bytes: Uint8Array }>;
}

/** One press of `Make database`: what it is for, its run once queued, and what it watches meanwhile. */
interface Job {
  readonly subject: SubjectForDatabase;
  runId?: string;
  readonly stops: Array<() => void>;
  settle: (made: boolean) => void;
}

/**
 * The makeblastdb request of `Make database`: `makeblastdb -in <input> -dbtype prot|nucl`, as Tools > makeblastdb writes it
 * (buildMakeblastdbArgv), `-out subject_db` only when makeblastdb needs it, and no other option (`-title` and `-parse_seqids`
 * stay at makeblastdb's defaults, as on the command line).
 */
export function subjectDatabaseRequest(input: SubjectDatabaseInput, kind: SubjectForDatabase['kind'], description: ToolDescription): ToolRequest {
  const values = {
    '-dbtype': kind === 'protein' ? 'prot' : 'nucl',
    ...(input.name.includes(' ') ? { '-out': SUBJECT_DB_NAME } : {}),
  };
  const argv = buildMakeblastdbArgv({ input: seqdbNameList('-in', [input.name], 'file'), values, description });
  return { tool: 'makeblastdb', stage: 'build', argv, directory: [input] };
}

export class SubjectDatabase {
  readonly state = new Store<SubjectDatabaseState>({ status: 'idle' });
  private job: Job | undefined;

  constructor(private readonly deps: SubjectDatabaseDeps) {}

  /** The coordinator's state (`SubjectDatabaseDeps.runs`): what has the engine while the job waits for it. */
  get runs(): Pick<Store<AppState>, 'get' | 'subscribe'> {
    return this.deps.runs;
  }

  /**
   * Makes a database of the subject that the form offers it for (subjectForDatabase) and, when the run completes with that
   * subject, puts it into the Database field: settles true then, false when nothing was switched. The run of a job of another
   * subject goes on as an ordinary run, unwatched; a job without a run yet ends.
   */
  make(): Promise<boolean> {
    const subject = subjectForDatabase(this.deps.draft.state.get());
    if (subject === undefined) return Promise.resolve(false);
    if (this.job !== undefined) this.end(this.job, { status: 'idle' });
    const job: Job = { subject, stops: [], settle: () => undefined };
    const made = new Promise<boolean>((resolve) => (job.settle = resolve));
    this.job = job;
    this.state.set({ status: 'making', subject });
    // Remove on an input of the subject cancels the run (the database would be of what is no longer there).
    job.stops.push(
      this.deps.draft.state.subscribe((state) => {
        if (subject.sources.some((source) => !state.subject.sources.some((now) => now.key === source.key))) this.cancel();
      }),
    );
    void this.start(job);
    return made;
  }

  /** Cancel: the run ends (or is taken off the queue) and the subject stays as it is. */
  cancel(): void {
    const job = this.job;
    if (job === undefined) return;
    if (job.runId !== undefined) this.deps.cancel(job.runId);
    this.end(job, { status: 'idle' });
  }

  private async start(job: Job): Promise<void> {
    let request: ToolRequest;
    try {
      const [input, description] = await Promise.all([
        this.deps.draft.subjectDatabaseInput(job.subject, (reading) => {
          if (this.job === job) this.state.set({ status: 'making', subject: job.subject, ...(reading ? { reading } : {}) });
        }),
        this.deps.describeTool('makeblastdb'),
      ]);
      request = subjectDatabaseRequest(input, job.subject.kind, description);
    } catch (error) {
      this.failIfWanted(job, failureSentence(error));
      return;
    }
    if (!this.wanted(job)) return this.leave(job);
    // The job follows its run from the step that queues it, before the run can start: otherwise the page would take the job's
    // own run, once started, for one that the job waits for.
    const queued = await this.deps.enqueueTool(
      request,
      (runId) => {
        job.runId = runId;
        job.stops.push(this.deps.runs.subscribe((app) => this.follow(job, app)));
        this.follow(job, this.deps.runs.get());
      },
      () => this.wanted(job),
    );
    if (!queued.ok) this.failIfWanted(job, queued.message);
  }

  /** Whether the job is still the one of the page, and the form offers the subject that it is for. */
  private wanted(job: Job): boolean {
    if (this.job !== job) return false;
    const now = subjectForDatabase(this.deps.draft.state.get());
    return now !== undefined && sameSubject(now, job.subject);
  }

  /** Ends a job that is not wanted any more, with nothing on the page of it. */
  private leave(job: Job): void {
    if (this.job === job) this.end(job, { status: 'idle' });
  }

  /** Follows the job's run: whether it waits, then its end. */
  private follow(job: Job, app: AppState): void {
    if (this.job !== job) return;
    const view = app.runs.find((run) => run.snapshot.runId === job.runId);
    if (view === undefined || !isToolRun(view) || view.status === 'cancelled') {
      this.end(job, { status: 'idle' });
      return;
    }
    if (isTerminal(view.status)) {
      this.unwatch(job);
      void (view.status === 'completed' ? this.completed(job) : this.failed(job, view.record));
      return;
    }
    const queued = view.status === 'queued';
    const shown = this.state.get();
    if (shown.status === 'making' && shown.runId === job.runId && (shown.queued === true) === queued) return;
    this.state.set({ status: 'making', subject: job.subject, runId: job.runId!, ...(queued ? { queued } : {}) });
  }

  /** The run completed: the database replaces the subject in the form if the subject is still the one it was made of. */
  private async completed(job: Job): Promise<void> {
    if (!this.wanted(job)) return this.leave(job);
    let made: MadeDatabase;
    try {
      made = await this.deps.madeDatabase(job.runId!);
    } catch (error) {
      this.failIfWanted(job, failureSentence(error));
      return;
    }
    if (!this.wanted(job)) return this.leave(job);
    this.job = undefined;
    this.state.set({ status: 'idle' });
    await this.deps.draft.setSubjectDatabaseFiles(made.files, made.names, { madeBy: made.runNumber });
    job.settle(true);
  }

  /** The run failed: makeblastdb's first line of stderr, else the run's error ("Exit status 1"). */
  private async failed(job: Job, record: ToolRunRecord): Promise<void> {
    let line: string | undefined;
    if (record.stderr !== undefined && record.stderr.size > 0) {
      try {
        const { bytes } = await this.deps.readToolOutputPreview(job.runId!, 'stderr', STDERR_BYTES);
        line = new TextDecoder().decode(bytes).split(/\r\n|\r|\n/).map((text) => text.trim()).find((text) => text !== '');
      } catch {
        line = undefined;
      }
    }
    if (this.job === job) this.fail(job, line ?? record.error ?? 'The run failed.');
  }

  private failIfWanted(job: Job, message: string): void {
    if (this.wanted(job)) this.fail(job, message);
    else this.leave(job);
  }

  private fail(job: Job, message: string): void {
    this.end(job, { status: 'failed', subject: job.subject, message });
  }

  /** The job ends: it watches nothing more, the page shows `state`, and `make` settles without a switch. */
  private end(job: Job, state: SubjectDatabaseState): void {
    this.unwatch(job);
    if (this.job === job) {
      this.job = undefined;
      this.state.set(state);
    }
    job.settle(false);
  }

  private unwatch(job: Job): void {
    for (const stop of job.stops.splice(0)) stop();
  }
}
