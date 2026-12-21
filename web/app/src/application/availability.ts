// Whether LOSAT itself works (line WQA's sweep, D1 and D2, 2026-11-19). A part of LOSAT that could not be loaded (an
// engine file that could not be downloaded, a worker whose script could not start) or that ended for good (the Data
// worker) is no fault of the inputs or the options: the page says it once, with the remedy, which is to reload the
// page (UnavailableError). Before, each input card said "This input cannot be read: Failed to fetch" in the browser's
// words, Run LOSAT was refused for the pasted query, and the only sentence about the engine was in the closed
// Algorithm parameters. What the page says comes from what the search form found (`unavailableOf`), so it goes
// once the form reads its inputs and options again, and from the Data worker, which comes back only with a reload.
import { isUnavailable } from 'losat/ports';
import { failureText } from 'losat/domain';
import type { HeldBySession } from './attention';
import type { DraftState, SearchDraft } from './draft';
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
  /** Settles when the Data worker could not start or ended: for good, as no call of it can succeed again. */
  readonly dataWorkerEnded: Promise<Error>;
}

export class Availability {
  readonly state = new Store<AvailabilityState>({});
  private ended: string | undefined;
  private draftWasUnavailable = false;
  /** The parts of the page whose code could not be loaded, in the order they failed, each with its sentence. */
  private readonly missing: { readonly part: string; readonly sentence: string }[] = [];

  constructor(private readonly deps: AvailabilityDeps) {
    deps.draft.state.subscribe(() => this.update());
    for (const tool of deps.tools ?? []) tool.state.subscribe(() => this.update());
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
   * unavailable meanwhile: a second press was refused at once, or downloaded at once (its fifth review, M1).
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

  private update(): void {
    const draftProblem = unavailableOf(this.deps.draft.state.get());
    const tools = this.deps.tools ?? [];
    const toolProblems = tools.map((tool) => tool.unavailable());
    if (this.draftWasUnavailable && draftProblem === undefined && this.ended === undefined) {
      tools.forEach((tool, index) => {
        if (toolProblems[index] !== undefined) void tool.askAgain();
      });
    }
    this.draftWasUnavailable = draftProblem !== undefined;
    const problem = this.ended ?? draftProblem ?? toolProblems.find((message) => message !== undefined);
    const missingPart = this.missing[0]?.sentence;
    const current = this.state.get();
    if (problem === current.problem && missingPart === current.missingPart) return;
    this.state.set({ ...(problem === undefined ? {} : { problem }), ...(missingPart === undefined ? {} : { missingPart }) });
  }
}

/**
 * The message of the first part of LOSAT that the search form found unavailable: its describe, an input that could not
 * be read or checked, or its validation, failed with an UnavailableError; undefined when none did.
 */
export function unavailableOf(state: DraftState): string | undefined {
  if (state.descriptionUnavailable === true && state.descriptionError !== undefined) return state.descriptionError;
  if (state.validation.state === 'unavailable') return state.validation.message;
  for (const role of ['query', 'subject'] as const) {
    for (const source of state[role].sources) {
      if (source.status === 'failed' && source.unavailable === true && source.error !== undefined) return source.error;
      if (source.check?.state === 'error' && source.check.unavailable === true) return source.check.message;
    }
  }
  return undefined;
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
