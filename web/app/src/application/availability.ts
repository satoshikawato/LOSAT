// Whether LOSAT itself works (line WQA's sweep, D1 and D2, 2026-11-19). A part of LOSAT that could not be loaded (an
// engine file that could not be downloaded, a worker whose script could not start) or that ended for good (the Data
// worker) is no fault of the inputs or the options: the page says it once, with the remedy, which is to reload the
// page (UnavailableError). Before, each input card said "This input cannot be read: Failed to fetch" in the browser's
// words, Run LOSAT was refused for the pasted query, and the only sentence about the engine was in the closed
// Algorithm parameters. What the page says comes from what the forms found (`unavailableOf`, `ToolForm.unavailable`), so it
// goes once they read their inputs and options again, and from the Data worker, which comes back only with a reload.
import { isUnavailable } from 'losat/ports';
import { failureText } from 'losat/domain';
import type { HeldBySession } from './attention';
import type { AppState } from './coordinator';
import type { DraftState, SearchDraft, Validation } from './draft';
import type { RunStatus } from '../domain/run';
import { Store } from './store';
import type { ToolForm } from './tool-draft-core';

export interface AvailabilityState {
  /** What of LOSAT could not be loaded or stopped (an UnavailableError's message); undefined while LOSAT works. */
  readonly problem?: string;
  /**
   * A part of the page whose code could not be loaded (the code of the Results tab, of a tool tab or of the support
   * status loads apart from the page's first code), as a sentence; undefined while every part loaded. It refuses
   * nothing (an Example reads `problem` only): the rest of the page works, and a reload loads the part again.
   */
  readonly missingPart?: string;
}

export interface AvailabilityDeps {
  /**
   * The search form, whose describe, inputs, checks and validation say when a part of LOSAT could not be loaded, and
   * which asks the engine again (recheck).
   */
  readonly draft: { readonly state: Store<DraftState> } & Pick<SearchDraft, 'askAgain'>;
  /** The tool tabs' forms (WindowMasker, Masking, Format Archive), whose describeTool and validateTool can also observe an unavailable engine. */
  readonly tools?: readonly ToolForm[];
  /** The runs of the queue and the self-test (`Coordinator.state`): one that the engine has started shows that LOSAT works. */
  readonly runs?: Pick<Store<AppState>, 'subscribe'>;
  /** Settles when the Data worker could not start or ended: for good, as no call of it can succeed again. */
  readonly dataWorkerEnded: Promise<Error>;
}

/** The states of a run that the engine has started, which shows that LOSAT works. */
const STARTED: ReadonlySet<RunStatus> = new Set(['running', 'finalizing', 'completed']);

export class Availability {
  readonly state = new Store<AvailabilityState>({});
  private ended: string | undefined;
  /** What each form found unavailable at the last update: the search form, then the tools. */
  private problems: ReadonlyArray<string | undefined> = [];
  /** The number of the last run that the engine started. */
  private lastRun = 0;
  /** The engine has started the self-test that has it now. */
  private selfTest = false;
  /** The parts of the page whose code could not be loaded, in the order they failed, each with its sentence. */
  private readonly missing: { readonly part: string; readonly sentence: string }[] = [];

  constructor(private readonly deps: AvailabilityDeps) {
    deps.draft.state.subscribe(() => this.update());
    for (const tool of deps.tools ?? []) tool.state.subscribe(() => this.update());
    // The engine started a run, or the self-test. The form that made it may have had no problem, and then no answer of its own made the others ask:
    // "Reload the page" stood above the results that a reload loses. A run that the queue took shows nothing yet: the Data worker
    // checked its words, or nothing did, and the engine file may still not download for the Engine worker.
    deps.runs?.subscribe(({ runs, selfTest }) => {
      const last = runs.findLast(({ status }) => STARTED.has(status))?.snapshot.number ?? 0;
      const tests = selfTest === 'running';
      const started = last > this.lastRun || (tests && !this.selfTest);
      this.lastRun = Math.max(this.lastRun, last);
      this.selfTest = tests;
      if (started) this.askForms();
    });
    void deps.dataWorkerEnded.then((error) => {
      this.ended = error.message;
      this.update();
    });
    this.update();
  }

  /**
   * What of LOSAT is unavailable once the search form asked the engine again what it could not ask it: an engine file
   * that could not be downloaded may download now. The Data worker does not come back. An Example decides on it; it
   * was refused with "Reload the page", and asked nothing, also once the engine file downloaded again (the third
   * review of line WQA's D1 and D2, M1, 2026-11-19). It waits for the answers to what the form asked again, not for
   * the rest of the form's work (its fourth review, M1), also for those still on their way when nothing reads as
   * unavailable meanwhile: a second press was refused at once, or downloaded at once (its fifth review, M1). A tool's
   * check that stands behind a run which the engine has started is no answer to wait for: the run shows that LOSAT works.
   */
  async recheck(): Promise<string | undefined> {
    if (this.ended === undefined) {
      await Promise.all([this.deps.draft.askAgain(), ...(this.deps.tools ?? []).map((tool) => tool.askAgain())]);
    }
    return this.state.get().problem;
  }

  /**
   * A part of the page whose code loads apart from the page's first code (`part`, as "The Results tab") could not be
   * loaded: the page says so, with the remedy, until it loads.
   */
  partMissing(part: string): void {
    if (!this.missing.some((each) => each.part === part)) this.missing.push({ part, sentence: `${part} could not be loaded.` });
    this.update();
  }

  /** `part` loaded, also when an earlier load of it failed. */
  partLoaded(part: string): void {
    const index = this.missing.findIndex((each) => each.part === part);
    if (index < 0) return;
    this.missing.splice(index, 1);
    this.update();
  }

  /** Asks LOSAT again for every form that still has a problem. */
  private askForms(): void {
    if (this.ended !== undefined) return;
    [this.deps.draft, ...(this.deps.tools ?? [])].forEach((form, i) => {
      if (this.problems[i] !== undefined) void form.askAgain();
    });
  }

  private update(): void {
    const { draft, tools = [] } = this.deps;
    const before = this.problems;
    const problems = [unavailableOf(draft.state.get()), ...tools.map((tool) => tool.unavailable())];
    this.problems = problems;
    // LOSAT answered one form what it could not before: the others ask again, or the page went on with "Reload the page" for them.
    // A form that asks again keeps its problem until it is answered (`unavailableAfter`), so the forms do not ask each other for ever.
    if (problems.some((problem, i) => problem === undefined && before[i] !== undefined)) this.askForms();
    // `this.problems`: a form asked again has changed its state, and updated this, meanwhile.
    const problem = this.ended ?? this.problems.find((message) => message !== undefined);
    const missingPart = this.missing[0]?.sentence;
    const current = this.state.get();
    if (problem === current.problem && missingPart === current.missingPart) return;
    this.state.set({ ...(problem === undefined ? {} : { problem }), ...(missingPart === undefined ? {} : { missingPart }) });
  }
}

/** One thing that a form asks LOSAT: its options, an input, the check of its words. */
export interface Question {
  readonly key: string;
  /** Asked, and not answered yet. */
  readonly asked: boolean;
  /** Why LOSAT could not answer it: the message of its UnavailableError. */
  readonly unavailable?: string;
}

/** What of LOSAT a form found unavailable, by question: the message, and whether the question is asked again. */
export type Unavailable = Readonly<Record<string, { readonly message: string; readonly asked: boolean }>>;

/** What the state of a form holds of LOSAT's availability; undefined while LOSAT answers all that the form asks. */
export interface FormAvailability {
  readonly unavailable?: Unavailable | undefined;
}

export function question(key: string, asked: boolean, unavailable?: string): Question {
  return { key, asked, ...(unavailable === undefined ? {} : { unavailable }) };
}

/** What every form asks: the options of its program or tool, and the check of its words (`checkAsked`: whether that is on its way). */
export function formQuestions(
  state: { readonly description?: unknown; readonly descriptionError?: string; readonly descriptionUnavailable?: true; readonly validation: Validation },
  checkAsked = state.validation.state === 'checking',
): readonly Question[] {
  const { description, descriptionError, descriptionUnavailable, validation } = state;
  return [
    question('options', description === undefined && descriptionError === undefined, descriptionUnavailable === true ? descriptionError : undefined),
    question('check', checkAsked, validation.state === 'unavailable' ? validation.message : undefined),
  ];
}

/**
 * What of LOSAT is unavailable to a form after a change: a question that LOSAT could not answer keeps its message while it is
 * asked again, and loses it with its answer, or with the question (a file taken out). So what the page and the form say of it
 * holds until LOSAT is known to work.
 */
export function unavailableAfter(before: Unavailable | undefined, questions: readonly Question[]): Unavailable | undefined {
  const found = questions.flatMap(({ key, asked, unavailable }) => {
    const message = unavailable ?? (asked ? before?.[key]?.message : undefined);
    return message === undefined ? [] : [[key, { message, asked }] as const];
  });
  return found.length === 0 ? undefined : Object.fromEntries(found);
}

/** The message of the first part of LOSAT that a form found unavailable; undefined when it found none. */
export function unavailableOf(state: FormAvailability): string | undefined {
  return Object.values(state.unavailable ?? {})[0]?.message;
}

/** Settles once no question that LOSAT could not answer is asked again without its answer (a change of the form asks too). */
export function answered<S extends FormAvailability>(state: Pick<Store<S>, 'get' | 'subscribe'>): Promise<void> {
  const waits = () => Object.values(state.get().unavailable ?? {}).some(({ asked }) => asked);
  return new Promise((resolve) => {
    if (!waits()) return resolve();
    const stop = state.subscribe(() => {
      if (waits()) return;
      stop();
      resolve();
    });
  });
}

/** An error's message as the sentence that a refusal or a failed run shows: with the remedy when a part of LOSAT is unavailable. */
export function failureSentence(error: unknown): string {
  const message = failureText(error).message;
  return isUnavailable(error) ? withRemedy(message) : message;
}

/**
 * What of this session a reload loses, as a message names it (ResumeNotice's words); undefined: nothing. The candidates
 * are named with their notes, which only the user can write again.
 */
export function lostByReload({ resultsHeld, candidatesHeld }: HeldBySession): string | undefined {
  if (candidatesHeld) return 'results, candidates and notes';
  return resultsHeld ? 'results' : undefined;
}

/**
 * The message of an UnavailableError and its remedy, as sentences; with `held`, the consequence that a reload has when the
 * session holds results or candidates; with `first`, a step that costs nothing and may be enough, before it.
 */
export function withRemedy(message: string, held?: HeldBySession, first?: string): string {
  const text = message.trimEnd();
  const sentence = /[.!?]["')\]]*$/.test(text) ? text : `${text}.`;
  const reload = first === undefined ? 'Reload' : `${first} If that does not help, reload`;
  const lost = held && lostByReload(held);
  return `${sentence} ${reload} the page${lost === undefined ? '' : `; the ${lost} of this session are then lost`}.`;
}
