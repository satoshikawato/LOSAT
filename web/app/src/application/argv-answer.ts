import type { PrintedKind } from 'losat/domain';
import type { EngineGateway, StartResult } from 'losat/ports';

/** How many argvs' answers are kept (the oldest goes first); an argv asked again after it went is asked again. */
const KEPT = 256;

/**
 * The engine's answers of the start of an argv (`EngineGateway.start`, docs/web/abi_v2.md §4): what NCBI's application
 * start reads of the words (the `-conffile` name, the `-logfile` name, a dry run) and what a run of them prints in place
 * of its work (`prints`: help or the version, for a search and for a tool's argv). The start is a function of the words
 * alone, so each argv is asked once and every form of the page reads the same answer: the search draft (its count of
 * runs and its check) and every tool draft (what a press of the tool's words prints). An ask that fails (a part of LOSAT
 * that could not be loaded) is not kept, so the next read asks again.
 */
export class ArgvAnswers {
  /** The ask of each argv (`keyOf`), answered or on its way. */
  private readonly asked = new Map<string, Promise<StartResult>>();
  /** The answer of each argv that the engine has answered. */
  private readonly answers = new Map<string, StartResult>();

  constructor(private readonly engine: Pick<EngineGateway, 'start'>) {}

  /** The engine's start of `argv`: asked once, so that a later call for the same words gets the same answer, asked or not. */
  start(argv: readonly string[]): Promise<StartResult> {
    const key = keyOf(argv);
    const asked = this.asked.get(key);
    if (asked !== undefined) return asked;
    const ask = this.engine.start(argv);
    this.asked.set(key, ask);
    // Kept before a caller's own reaction to the answer runs (the same turn), so that a caller reads it with `known`.
    ask.then(
      (answer) => {
        if (this.asked.get(key) !== ask) return;
        this.answers.set(key, answer);
        this.trim();
      },
      () => {
        if (this.asked.get(key) === ask) this.asked.delete(key);
      },
    );
    this.trim();
    return ask;
  }

  /** The engine's answer of `argv`, if it has answered; undefined before (`start` asks it). */
  known(argv: readonly string[]): StartResult | undefined {
    return this.answers.get(keyOf(argv));
  }

  /** What a run of `argv` prints in place of its work, as the engine answered (null for none); undefined before it answered. */
  printsOf(argv: readonly string[]): PrintedKind | null | undefined {
    const answer = this.known(argv);
    return answer === undefined ? undefined : answer.ok ? answer.start.prints : null;
  }

  private trim(): void {
    for (const key of this.asked.keys()) {
      if (this.asked.size <= KEPT) return;
      this.asked.delete(key);
      this.answers.delete(key);
    }
  }
}

function keyOf(argv: readonly string[]): string {
  return JSON.stringify(argv);
}
