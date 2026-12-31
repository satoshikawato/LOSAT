// The parts of a tool tab's form draft that do not depend on the tool (WindowMasker's `ToolDraft`,
// Format Archive's `BlastFormatterDraft`, makeblastdb's `MakeblastdbDraft`, Masking's `MaskingDraft`; RG-F3p7
// review R1 #3): the `-xmlhelp` of the tool shown (each tool's asked once; the Masking tab shows one of three),
// the files of the run (refusing a second file under a name already there; a file chosen for an option, which
// the option then names), the check of the argv by
// `validateTool` (debounced, one at a time, an older answer dropped; it runs while the engine is busy,
// behind the run), what a press of the form's words prints in place of a run (the engine's start of the tool and the
// words of Additional options, `ArgvAnswers`), the run directory (one builder for the check and the run), and the submit that
// waits for the check before it queues the runs on the shared Coordinator queue, recording on each run that
// can write masking information the `-outfmt` default of its tool's `-xmlhelp` (`maskOutfmtDefault`). A tool supplies its inputs
// and its argv through the abstract members.
import { failureText, type DirectoryFile, type PrintedKind, type SequenceKind, type ToolDescription } from 'losat/domain';
import { isUnavailable, UnavailableError, type EngineGateway, type ToolEngine, type ToolValidation } from 'losat/ports';
import type { CommandEnv } from '../domain/argv';
import { duplicateRunFileMessage, normalizeRunPath, pickedFilePath, primaryBlastDbName, RunDirectoryBuilder } from '../domain/blast-db';
import type { FieldValue } from '../domain/parameters';
import type { ToolFileOrigin } from '../domain/run';
import { isSeqdbList, listNameRefusal, seqdbNameList, type ListOption } from '../domain/list-flags';
import { fileListNames, maskOutfmtDefault, namesOption, runFileNames, toolCommandWords, toolValidationSummary } from '../domain/tool-argv';
import { TOOL_FILE_LIST_FLAGS, type ToolId } from '../domain/tools';
import { untilAborted } from '../domain/until-aborted';
import { ArgvAnswers } from './argv-answer';
import { answered, formQuestions, unavailableOf, type FormAvailability, type Question } from './availability';
import type { EnqueueAllResult, ToolDirectoryFile, ToolRequest } from './coordinator';
import type { FormMessage, SubmitResult, Validation } from './draft';
import { afterChange, unansweredPress } from './press-message';
import type { SessionFiles } from './session-files';
import { Store } from './store';

/** One file added to the run directory ("Run directory": `-conffile`, BLAST database files, `-ids`, …). */
export interface ToolExtraFile {
  readonly key: string;
  readonly name: string;
  readonly size: number;
  readonly file: File;
  /** Option flag that picked this file via `Choose file…` (`-ids`, `-exclude_ids`, `-mask_data`), if any. */
  readonly flag?: string;
  /** Where the file came from, for Run details (`made by run N`); a file that the user opened when absent. */
  readonly origin?: ToolFileOrigin;
}

/** The state that every tool draft holds. */
export interface ToolFormState extends FormAvailability {
  readonly runFiles: readonly ToolExtraFile[];
  readonly runFilesError?: string;
  /** The `-xmlhelp` of the tool that the form shows (`shownTool`), and why it could not be read. */
  readonly description?: ToolDescription;
  readonly descriptionError?: string;
  readonly descriptionUnavailable?: true;
  readonly validation: Validation;
  readonly submitting: boolean;
  readonly message?: FormMessage;
}

/** What Availability and Attention read of each tool tab's form. */
export interface ToolForm {
  readonly state: { subscribe(listener: () => void): () => void };
  /** Asks the engine again for what failed with an UnavailableError (`Availability.recheck`). */
  askAgain(): Promise<void>;
  /** The message of the first part of LOSAT that the form found unavailable, if any. */
  unavailable(): string | undefined;
  /** Whether the form holds inputs or files that a reload would lose. */
  holdsInputs(): boolean;
  /** Whether options, Additional options or a name of the form differ from those of a new form. */
  holdsOptions(): boolean;
}

export interface ToolDraftCoreDeps {
  readonly engine: Pick<ToolEngine, 'describeTool' | 'validateTool'> & Pick<EngineGateway, 'start'>;
  /** The engine's answers of the start of an argv, which the page's forms share (one ask per argv); the draft's own without. */
  readonly answers?: ArgvAnswers;
  /** `Coordinator.enqueueToolAll`; `signal` is that of `cancelSubmit`. */
  readonly enqueueToolAll: (requests: readonly ToolRequest[], signal: AbortSignal) => Promise<EnqueueAllResult>;
  /** The holders of inflated session files, for a tool whose inputs are inflated into OPFS. */
  readonly sessionFiles?: SessionFiles;
  /** True while the Engine worker is running another job (so `validateTool` would wait behind it). */
  readonly isBusy?: () => boolean;
  /** True once the engine has started that job, which shows that LOSAT works (`Coordinator.hasStarted`). */
  readonly hasStarted?: () => boolean;
  readonly debounceMs?: number;
}

/** A change of a draft's state: a key set to `undefined` is removed. */
export type StatePatch<S> = { readonly [K in keyof S]?: S[K] | undefined };

/** The argv that a check sends, and the run directory that it sees. */
interface Check {
  readonly argv: readonly string[];
  readonly directory: readonly DirectoryFile[];
}

export abstract class ToolDraftCore<S extends ToolFormState> implements ToolForm {
  readonly state: Store<S>;
  protected nextKey = 1;
  /** Each tool's `-xmlhelp` once read, and the request of each tool being asked. */
  private readonly descriptions = new Map<ToolId, ToolDescription>();
  private readonly descriptionRequests = new Map<ToolId, Promise<void>>();
  /** Why each tool's `-xmlhelp` could not be read, until it is read. */
  private readonly descriptionErrors = new Map<ToolId, { readonly message: string; readonly unavailable: boolean }>();
  private validationTimer: ReturnType<typeof setTimeout> | undefined;
  private validationGeneration = 0;
  private validationTurn: Promise<UnavailableError | undefined> = Promise.resolve(undefined);
  /** The checks that run or wait for their turn. */
  private validationsOpen = 0;
  private validatedKey: string | undefined;
  /** The check that the engine makes: the files of the form that it opens (`openedFiles`), and what ends the wait for it. */
  private checking: { readonly files: readonly string[]; readonly stop: AbortController } | undefined;
  /** Whether a Cancel ended the form's check (`cancelSubmit`): the next press asks it again. */
  private checkEnded = false;
  /** Ends the start of a run (`cancelSubmit`). */
  private starting: AbortController | undefined;
  private readonly asking = new Set<Promise<unknown>>();
  /** The engine's start of each argv, asked once (`printsOf`). */
  private readonly answers: ArgvAnswers;
  /** The argv whose answer the form shows (`askPrintsSoon`), as JSON. */
  private printsShown: string | undefined;

  protected constructor(
    protected readonly tool: ToolId,
    private readonly core: ToolDraftCoreDeps,
    initial: S,
  ) {
    this.answers = core.answers ?? new ArgvAnswers(core.engine);
    this.state = new Store<S>(initial);
  }

  // --- what a tool supplies -----------------------------------------------------------------

  /** The words of Additional options; throws the message of words that cannot be read. */
  protected abstract parseExtra(state: S): readonly string[];

  /** The words of Additional options as `parseExtra` reads them; none when they cannot be read (the check says why). */
  protected wordsOf(state: S): readonly string[] {
    try {
      return this.parseExtra(state);
    } catch {
      return [];
    }
  }

  /**
   * The argv that the check sends (with placeholder names for inputs not chosen yet), or undefined
   * when the form has nothing to check yet (the check is then idle). Throws for words it cannot build.
   */
  protected abstract validationArgv(state: S, extra: readonly string[]): readonly string[] | undefined;

  /** The run's inputs that the run directory holds besides the files of the run; at the check, `file` may be a stand-in. */
  protected validationInputs?(state: S): readonly DirectoryFile[];

  /**
   * The runs to queue for `state`; throws the message to show when the inputs are not ready. `signal`: a press that was
   * cancelled reads no further file.
   */
  protected abstract buildRequests(state: S, extra: readonly string[], signal: AbortSignal): Promise<readonly ToolRequest[]>;

  /** The argv shown beside Run LOSAT. */
  abstract previewArgv(state?: S): readonly string[];

  /** Whether the form holds inputs or files that a reload would lose. */
  abstract holdsInputs(state?: S): boolean;

  /** Whether options, Additional options or a name of the form differ from those of a new form. */
  abstract holdsOptions(state?: S): boolean;

  /** The inflated session files that the draft's inputs hold (held while a submit builds its runs). */
  protected heldTokens?(state: S): readonly string[];

  /** The keys of the inputs that the check of `state` opens, besides the files of the run. */
  protected checkedInputs?(state: S): readonly string[];

  /** What the reading of the inputs asks LOSAT: those that the run of `state` reads. */
  protected inputQuestions?(state: S): readonly Question[];

  /** Reads again the inputs that could not be read because a part of LOSAT is unavailable; settles once each is read or failed. */
  protected readInputsAgain?(): Promise<void>;

  /** What a press says while the inputs are being read, which it does not wait for; undefined when none is. */
  protected inputsReading?(state: S): string | undefined;

  /** What else changes when files are added to the run directory (a name of WindowMasker's or makeblastdb's `-in`). */
  protected runFilesAdded?(state: S, runFiles: readonly ToolExtraFile[]): StatePatch<S>;

  /** The tool whose `-xmlhelp` the form shows when it is not the tab's own tool (the tool chosen on the Masking tab). */
  protected shownTool?(state: S): ToolId;

  /** The `BLASTDB` of the command that a press of `state` runs, where it has one (Format Archive's archive of a search of this session). */
  protected commandEnv?(state: S): CommandEnv | undefined;

  /** The value of an option of the form (of the stage shown, for WindowMasker). */
  protected abstract optionValue(state: S, flag: string): FieldValue | undefined;

  /** Sets an option of the form; an empty value or `false` leaves it out. */
  abstract setField(flag: string, value: FieldValue): void;

  // --- the tool's description ---------------------------------------------------------------

  /** Loads the `-xmlhelp` of the tool shown once, when its tab is first opened (or the tool is first chosen). */
  ensureLoaded(): void {
    const tool = this.describedTool(this.state.get());
    if (!this.descriptions.has(tool) && !this.descriptionRequests.has(tool)) {
      void this.loadDescription(tool);
      // With it, so that one download that fails answers both: the first change of the form, which asks this, can be that failure.
      this.askPrintsSoon(this.state.get());
    }
  }

  /** Asks again what could not be asked while LOSAT was unavailable (Availability), and waits for what is still on its way. */
  async askAgain(): Promise<void> {
    await Promise.allSettled([...this.asking, ...this.askUnavailable(true)]);
    await answered(this.state);
  }

  unavailable(): string | undefined {
    return unavailableOf(this.state.get());
  }

  // --- the files of the run -------------------------------------------------------------------

  /** Adds files (or a folder picked with `webkitdirectory`) to the run directory; refuses a name already there. */
  addRunFiles(files: readonly File[], relativeNames?: readonly string[]): void {
    if (files.length === 0) return;
    const state = this.state.get();
    const builder = new RunDirectoryBuilder();
    for (const entry of state.runFiles) builder.add(entry.name, entry.file);
    const added: ToolExtraFile[] = [];
    let duplicateError: string | undefined;
    for (let i = 0; i < files.length; i++) {
      const file = files[i]!;
      const name = pickedFilePath(file, relativeNames?.[i]);
      if (name === undefined) continue;
      if (builder.has(name)) {
        duplicateError ??= duplicateRunFileMessage(name);
        continue;
      }
      try {
        builder.add(name, file);
      } catch (error) {
        duplicateError ??= failureText(error).message;
        continue;
      }
      added.push({ key: `rf-${this.nextKey++}`, name, size: file.size, file });
    }
    const runFiles = Object.freeze([...state.runFiles, ...added]);
    const found = this.runFilesAdded?.(state, runFiles);
    this.set({ ...found, ...common<S>({ runFiles, runFilesError: duplicateError, message: undefined }) });
    this.scheduleValidation();
  }

  /** Removes a file of the run; a file chosen for an option (`-ids`) also leaves the option (its name leaves a list's). */
  removeRunFile(key: string): void {
    const state = this.state.get();
    const target = state.runFiles.find((entry) => entry.key === key);
    if (target === undefined) return;
    this.patch({
      runFiles: Object.freeze(state.runFiles.filter((entry) => entry.key !== key)),
      runFilesError: undefined,
      message: undefined,
    });
    this.scheduleValidation();
    if (target.flag === undefined) return;
    const value = this.optionValue(state, target.flag);
    if (TOOL_FILE_LIST_FLAGS.has(target.flag)) {
      const names = fileListNames(value, runFileNames(state.runFiles));
      if (names.includes(target.name)) this.setField(target.flag, names.filter((name) => name !== target.name).join(','));
    } else if (value === target.name) {
      this.setField(target.flag, '');
    }
  }

  /**
   * Attaches a file chosen for a file-typed option (`-ids`, `-taxid_map`) and puts it in Files of the run under its
   * name (or `options.name`), which the option then names; undefined lets the option's files go. A file chosen again
   * replaces the option's file, except for an option that lists files (`-mask_data`, `TOOL_FILE_LIST_FLAGS`), whose list
   * it joins (the same file twice is one).
   */
  setOptionFile(flag: string, file: File | undefined, options: { readonly name?: string; readonly origin?: ToolFileOrigin } = {}): void {
    const state = this.state.get();
    if (file === undefined) {
      this.patch({ runFiles: Object.freeze(state.runFiles.filter((entry) => entry.flag !== flag)), runFilesError: undefined });
      this.setField(flag, '');
      return;
    }
    const given = options.name ?? file.name;
    const name = normalizeRunPath(given);
    if (name === undefined) {
      this.patch({ runFilesError: `Invalid file name: "${given}".` });
      return;
    }
    const refusal = listNameRefusal({ command: this.describedTool(state), flag }, name);
    if (refusal !== undefined) {
      this.patch({ runFilesError: refusal });
      return;
    }
    const list = TOOL_FILE_LIST_FLAGS.has(flag);
    const kept = list ? state.runFiles : state.runFiles.filter((entry) => entry.flag !== flag);
    const names = list ? fileListNames(this.optionValue(state, flag), runFileNames(state.runFiles)) : [];
    const value = list ? [...names.filter((entry) => entry !== name), name].join(',') : name;
    const existing = kept.find((entry) => entry.name === name);
    if (existing !== undefined) {
      if (list && existing.flag === flag && sameRunFile(name, existing.file, file)) {
        this.patch({ runFilesError: undefined });
        this.setField(flag, value);
        return;
      }
      this.patch({ runFilesError: duplicateRunFileMessage(name) });
      return;
    }
    const entry: ToolExtraFile = {
      key: `rf-${this.nextKey++}`,
      name,
      size: file.size,
      file,
      flag,
      ...(options.origin === undefined ? {} : { origin: options.origin }),
    };
    this.patch({ runFiles: Object.freeze([...kept, entry]), runFilesError: undefined });
    this.setField(flag, value);
  }

  // --- the command line, the check and the submit --------------------------------------------

  previewCommandWords(state: S = this.state.get()): readonly string[] {
    return toolCommandWords(this.previewArgv(state), this.commandEnv?.(state));
  }

  /**
   * Runs `validateTool` now (one at a time, so an older answer is dropped). A check that waited for one which a part of
   * LOSAT was unavailable for ends as that one did, and asks nothing, as in Search (draft.ts, validateInTurn).
   */
  runValidationNow(): Promise<void> {
    const generation = ++this.validationGeneration;
    this.checkEnded = false;
    const stale = () => generation !== this.validationGeneration;
    const waits = this.validationsOpen++ > 0;
    const failedWith = (error: unknown): UnavailableError | undefined => {
      const unavailable = isUnavailable(error) ? error : undefined;
      const { message } = failureText(error);
      if (!stale()) this.patch({ validation: unavailable !== undefined ? { state: 'unavailable', message } : { state: 'invalid', message } });
      return unavailable;
    };
    const run = async (before: UnavailableError | undefined): Promise<UnavailableError | undefined> => {
      const failed = waits ? before : undefined;
      const state = this.state.get();
      if (stale()) return failed;
      if (failed !== undefined) return failedWith(failed);
      // The check's argv and inputs read what the words print (`printsOf`): the engine's answer first.
      try {
        await this.askPrints(state);
      } catch (error) {
        return failedWith(error);
      }
      if (stale()) return undefined;
      let check: Check | undefined;
      try {
        check = this.check(state);
      } catch (error) {
        this.patch({ validation: { state: 'invalid', message: failureText(error).message } });
        return undefined;
      }
      if (check === undefined) {
        this.validatedKey = undefined;
        this.patch({ validation: { state: 'idle' } });
        return undefined;
      }
      this.patch({ validation: { state: 'checking' } });
      const stop = new AbortController();
      this.checking = { files: this.openedFiles(state), stop };
      let verdict: ToolValidation;
      try {
        const { signal } = stop;
        verdict = await untilAborted(this.core.engine.validateTool(check.argv, { directory: check.directory, signal }), signal);
      } catch (error) {
        return stop.signal.aborted ? undefined : failedWith(error);
      } finally {
        this.checking = undefined;
      }
      if (stale()) return undefined;
      this.validatedKey = checkKey(check);
      this.patch({
        validation: verdict.ok ? { state: 'ok' } : { state: 'invalid', message: verdict.message },
      });
      return undefined;
    };
    const next = this.validationTurn.then(run).finally(() => this.validationsOpen--);
    this.validationTurn = next.catch(() => undefined);
    return next.then(() => undefined);
  }

  /**
   * Queues the form's runs on the shared Coordinator queue, after the check of the current form. No time limit ends what it
   * waits for (an engine file, a file on a disk that does not answer): `cancelSubmit` does. The press holds its inflated
   * session files until it ends, however it ends.
   */
  async submit(): Promise<SubmitResult> {
    if (this.state.get().submitting) return { ok: false, message: 'A submission is already in progress.' };
    const { signal } = (this.starting = new AbortController());
    const holder = this.holder('submit', String(this.nextKey++));
    this.patch({ submitting: true, message: undefined });
    try {
      return await untilAborted(this.prepareAndEnqueue(holder, signal), signal);
    } catch (error) {
      if (signal.aborted) return { ok: false, message: 'The start of the run was cancelled.' };
      if (isUnavailable(error)) {
        const press = unansweredPress(this.state.get(), error);
        this.patch(press);
        return { ok: false, message: press.message.text };
      }
      return this.refusePress(failureText(error).message);
    } finally {
      this.starting = undefined;
      this.core.sessionFiles?.release(holder);
      this.patch({ submitting: false });
    }
  }

  /**
   * Cancel at "Starting…": no run is made, and the form is as it was. What still reads a file is waited for by nobody. A check
   * that has not answered ends too, since its file can be the one that does not answer; the next press or change asks it again.
   */
  cancelSubmit(): void {
    if (this.starting === undefined) return;
    this.starting.abort();
    if (this.validationsOpen === 0) return;
    this.validationGeneration++;
    this.checkEnded = true;
    this.checking?.stop.abort();
    this.patch({ validation: { state: 'idle' } });
  }

  /** The press of `submit`: after each wait it looks at `signal`, so that a cancelled one changes nothing when an answer comes late. */
  private async prepareAndEnqueue(holder: string, signal: AbortSignal): Promise<SubmitResult> {
    const busy = this.core.isBusy?.() === true;
    // What a part of LOSAT that could not be loaded left unanswered is asked again first, as Search does: it may load now.
    // All at once with what the words print, so that one press waits for one download that fails, and then says so.
    const prints = this.askPrints(this.state.get());
    await Promise.allSettled([prints, ...this.askUnavailable(!busy)]);
    signal.throwIfAborted();
    await prints;
    if (!busy) {
      await this.settleValidation(signal);
      signal.throwIfAborted();
      const { validation } = this.state.get();
      if (validation.state === 'unavailable') throw new UnavailableError(validation.message);
    }
    // The form is read once the engine has answered what its words print (the runs and the check's key read it), with no wait
    // after that before the press decides: a file read or an option changed meanwhile counts, and what it says is true.
    let state = this.state.get();
    while (!this.printsAnswered(state)) {
      await this.askPrints(state);
      signal.throwIfAborted();
      state = this.state.get();
    }
    // Hold every inflated session file before any await of buildRequests, so that Remove during the
    // submit cannot drop an OPFS session file out from under it.
    const stateTokens = this.heldTokens?.(state) ?? [];
    if (stateTokens.length > 0) this.core.sessionFiles?.set(holder, stateTokens);
    // Words that cannot be read throw their message.
    const extra = this.parseExtra(state);
    const validated = state.validation;
    // While the engine is busy the check may not have answered for this form: its refusal counts only when it was for it.
    if (validated.state === 'invalid' && (!busy || this.validatedKey === this.currentKey(state))) {
      return this.refusePress(toolValidationSummary(validated.message));
    }
    const reading = this.inputsReading?.(state);
    if (reading !== undefined) return this.refusePress(reading);
    const requests = (await this.buildRequests(state, extra, signal)).map((request) => this.recordMaskOutfmt(request));
    signal.throwIfAborted();
    const requestTokens = requests.flatMap((request) => request.sessionTokens ?? []);
    if (requestTokens.length > 0) this.core.sessionFiles?.set(holder, new Set([...stateTokens, ...requestTokens]));
    const result = await this.core.enqueueToolAll(requests, signal);
    if (result.ok) return result;
    signal.throwIfAborted();
    // Neither is a verdict on the options: kept as the check's refusal, it refused every later press unasked.
    if (result.reason === 'unavailable') throw new UnavailableError(result.problem);
    if (result.reason === 'counts') return this.refusePress(result.message);
    const text = toolValidationSummary(result.message);
    this.patch({ validation: { state: 'invalid', message: result.message }, message: { kind: 'error', text } });
    return { ok: false, message: text };
  }

  /** What a press that starts no run says. */
  private refusePress(message: string): SubmitResult {
    this.reportError(message);
    return { ok: false, message };
  }

  // --- for the tools ------------------------------------------------------------------------

  /** The name under which the draft holds inflated session files (`SessionFiles`), apart from every other draft's. */
  protected holder(kind: 'form' | 'submit', key: string): string {
    return `${kind}:${this.tool}:${key}`;
  }

  /**
   * Shows the `-xmlhelp` of the tool shown now (`shownTool`) after the tool changed: as read, or
   * why it could not be, or asks for it.
   */
  protected showDescription(): void {
    const tool = this.describedTool(this.state.get());
    const description = this.descriptions.get(tool);
    const error = this.descriptionErrors.get(tool);
    this.patch({
      description,
      descriptionError: error?.message,
      descriptionUnavailable: error?.unavailable === true ? true : undefined,
    });
    this.ensureLoaded();
  }

  /** The run directory of `inputs` and the files of the run; throws `duplicateRunFileMessage` when two files claim one name. */
  protected runDirectory<E extends DirectoryFile>(state: S, inputs: readonly E[], origin: (entry: ToolExtraFile) => E): readonly E[] {
    const builder = new RunDirectoryBuilder();
    const kept: E[] = [];
    for (const entry of [...inputs, ...state.runFiles.map(origin)]) {
      const existed = builder.has(entry.name);
      builder.add(entry.name, entry.file);
      if (!existed) kept.push(entry);
    }
    return Object.freeze(kept);
  }

  /** The run directory of a run: `inputs` and the files of the run, as picked files. */
  protected runDirectoryOf(state: S, inputs: readonly ToolDirectoryFile[]): readonly ToolDirectoryFile[] {
    return this.runDirectory(state, inputs, (entry) => ({ name: entry.name, file: entry.file, origin: entry.origin ?? { kind: 'picked' } }));
  }

  protected scheduleValidation(): void {
    this.endCheckOfGoneFile();
    if (this.validationTimer !== undefined) clearTimeout(this.validationTimer);
    const delay = this.core.debounceMs ?? 150;
    this.validationTimer = setTimeout(() => {
      this.validationTimer = undefined;
      void this.runValidationNow();
    }, delay);
  }

  protected reportError(text: string): void {
    this.patch({ message: { kind: 'error', text } });
  }

  /** Changes the state that every tool draft holds. */
  protected patch(change: StatePatch<ToolFormState>): void {
    this.set(common(change));
  }

  protected set(change: StatePatch<S>): void {
    const next = { ...this.state.get(), ...change } as Record<string, unknown>;
    for (const key of Object.keys(change)) {
      if ((change as Record<string, unknown>)[key] === undefined) delete next[key];
    }
    const state = afterChange(this.state.get(), next as S, {
      questions: (each) => this.questions(each),
      waits: (each) => [this.inputsReading?.(each)],
    });
    this.state.set(state);
    this.askPrintsSoon(state);
  }

  /**
   * What the engine says a press of `state` with the words `extra` of Additional options prints in place of a run (its
   * help or version), null for a run: its answer of the start of the tool and the words (`ArgvAnswers`; the words of the
   * user come last in every argv of a tool, the form's before them). Undefined until it has answered for these words:
   * every change of the form asks it (`set`), and the check and the press wait for it (`askPrints`). The tool's argv is
   * not the question, as the argv leaves the inputs out for a print (`-in`, `-archive`).
   */
  protected printsOf(state: S, extra: readonly string[]): PrintedKind | null | undefined {
    return this.answers.printsOf(this.printsArgv(state, extra));
  }

  /**
   * `printsOf`, read as a run (null) until the engine has answered: the check and the press read it once they have waited
   * for the answer (`askPrints`), the argv shown beside Run LOSAT reads it at once and follows the answer when it comes.
   */
  protected printsKindOf(state: S, extra: readonly string[]): PrintedKind | null {
    return this.printsOf(state, extra) ?? null;
  }

  // --- internals ----------------------------------------------------------------------------

  /**
   * What the form asks LOSAT. A check asked while the engine runs a job waits for the job's end (the Engine worker's
   * `validateTool`), and the job shows that the engine works: it leaves nothing open. A job that the engine has not started
   * shows nothing yet: the engine file may still not download for it.
   */
  private questions(state: S): readonly Question[] {
    const checkAsked = state.validation.state === 'checking' && this.core.hasStarted?.() !== true;
    return [...formQuestions(state, checkAsked), ...(this.inputQuestions?.(state) ?? [])];
  }

  /** Whether the engine has answered what the words of `state` print (`printsOf`); words that cannot be read ask nothing. */
  private printsAnswered(state: S): boolean {
    try {
      return this.printsOf(state, this.parseExtra(state)) !== undefined;
    } catch {
      return true;
    }
  }

  /** The argv whose start says what a press prints (`printsOf`): the tool shown and the words of Additional options. */
  private printsArgv(state: S, extra: readonly string[]): readonly string[] {
    return [this.describedTool(state), ...extra];
  }

  /** Asks the engine what the words of `state` print (`printsOf`), once per argv; none for words that cannot be read. */
  private async askPrints(state: S): Promise<void> {
    let extra: readonly string[];
    try {
      extra = this.parseExtra(state);
    } catch {
      return;
    }
    await this.answers.start(this.printsArgv(state, extra));
  }

  /**
   * Asks it for a change of the form's words, and renders the form again when the answer for them comes. The form shows the
   * answer for these words (`ArgvAnswers.show`), which stays kept while they do not change, however many other
   * argvs the page asks. An ask that failed is not made again here: every change of the state after it, its own failure
   * shown too, downloaded the engine file once more.
   */
  private askPrintsSoon(state: S): void {
    let argv: readonly string[];
    try {
      argv = this.printsArgv(state, this.parseExtra(state));
    } catch {
      return;
    }
    const key = JSON.stringify(argv);
    if (key === this.printsShown) return;
    this.printsShown = key;
    const known = this.answers.known(argv) !== undefined;
    const asked = this.answers.show(this, argv);
    if (known) return;
    void asked.then(
      () => {
        const now = this.state.get();
        // The count of runs (`runCount`), the argv shown and what the form asks LOSAT read it: a new state for the same words, as
        // the answer is no part of it.
        if (JSON.stringify(this.printsArgv(now, this.wordsOf(now))) === key) this.patch({});
      },
      // A part of LOSAT that could not be loaded answers nothing: the check and the press ask again and say why.
      () => undefined,
    );
  }

  /** The argv and run directory that the check of `state` sends; undefined when there is nothing to check. */
  private check(state: S): Check | undefined {
    const argv = this.validationArgv(state, this.parseExtra(state));
    if (argv === undefined) return undefined;
    const inputs = this.validationInputs?.(state) ?? [];
    const directory = this.runDirectory(state, inputs, (entry): DirectoryFile => ({ name: entry.name, file: entry.file }));
    return { argv, directory: directory.map((entry) => ({ name: entry.name, file: entry.file })) };
  }

  private currentKey(state: S): string | undefined {
    try {
      const check = this.check(state);
      return check === undefined ? undefined : checkKey(check);
    } catch {
      return undefined;
    }
  }

  /** The keys of the form's files that the check of `state` opens. */
  private openedFiles(state: S): readonly string[] {
    return [...state.runFiles.map((entry) => entry.key), ...(this.checkedInputs?.(state) ?? [])];
  }

  /**
   * Ends the check that opens a file which the form has let go: on a disk that does not answer it never ends, and it would keep
   * the engine and every later check waiting.
   */
  private endCheckOfGoneFile(): void {
    if (this.checking === undefined) return;
    const files = new Set(this.openedFiles(this.state.get()));
    if (this.checking.files.some((file) => !files.has(file))) this.checking.stop.abort();
  }

  /** Waits until no check is scheduled or running (a check scheduled meanwhile, or ended by a Cancel, runs now), or `signal` is given. */
  private async settleValidation(signal: AbortSignal): Promise<void> {
    for (;;) {
      signal.throwIfAborted();
      if (this.validationTimer !== undefined || this.checkEnded) {
        clearTimeout(this.validationTimer);
        this.validationTimer = undefined;
        await this.runValidationNow();
        continue;
      }
      const turn = this.validationTurn;
      await turn;
      if (this.validationTimer === undefined && this.validationTurn === turn) return;
    }
  }

  /** Asks for the `-xmlhelp` of `tool`, once while it answers and once it has; settles once the form has the answer. */
  private loadDescription(tool: ToolId): Promise<void> {
    const pending = this.descriptionRequests.get(tool);
    if (pending !== undefined) return pending;
    const shown = () => this.describedTool(this.state.get()) === tool;
    const request = this.core.engine.describeTool(tool).then(
      (description) => {
        this.descriptions.set(tool, description);
        this.descriptionErrors.delete(tool);
        if (shown()) {
          this.patch({ description, descriptionError: undefined, descriptionUnavailable: undefined });
          this.scheduleValidation();
        }
      },
      (error: unknown) => {
        this.descriptionRequests.delete(tool);
        const message = failureText(error).message;
        const unavailable = isUnavailable(error);
        this.descriptionErrors.set(tool, { message, unavailable });
        if (shown()) {
          this.patch({
            descriptionError: message,
            ...(unavailable ? { descriptionUnavailable: true as const } : {}),
          });
        }
      },
    );
    this.descriptionRequests.set(tool, request);
    return request;
  }

  /**
   * Records on a run that can write masking information the `-outfmt` default of its tool's `-xmlhelp`
   * (`maskOutfmtDefault`), so that the run's output is judged mask data (`maskDataName`) from the run alone.
   */
  private recordMaskOutfmt(request: ToolRequest): ToolRequest {
    if (request.prints !== undefined) return request;
    const outfmtDefault = maskOutfmtDefault(request.tool, request.stage, this.descriptions.get(request.tool));
    return outfmtDefault === undefined ? request : { ...request, outfmtDefault };
  }

  /** The tool whose `-xmlhelp` the form shows: the tab's own tool, or the one that `shownTool` names. */
  private describedTool(state: S): ToolId {
    return this.shownTool?.(state) ?? this.tool;
  }

  /** Asks again for `-xmlhelp`, the inputs and, with `check`, the check of the argv, each when LOSAT was unavailable for it. */
  private askUnavailable(check: boolean): ReadonlyArray<Promise<unknown>> {
    const state = this.state.get();
    const asked: Array<Promise<unknown>> = [];
    if (state.descriptionUnavailable === true) asked.push(this.loadDescription(this.describedTool(state)));
    if (this.readInputsAgain !== undefined) asked.push(this.readInputsAgain());
    for (const task of asked) this.trackAsking(task);
    if (check && state.validation.state === 'unavailable') {
      // Asked from now on. Its answer is waited for by the state (`answered`, `settleValidation`), not by the call: behind a run
      // it comes at the run's end, and leaves nothing open once the engine has started that run (`questions`).
      this.patch({ validation: { state: 'checking' } });
      void this.runValidationNow();
    } else if (check && state.validation.state === 'checking') {
      // Asked before the engine started the run that it waits for: from the start on it leaves nothing open.
      this.patch({});
    }
    return asked;
  }

  private trackAsking(promise: Promise<unknown>): void {
    this.asking.add(promise);
    void promise.finally(() => this.asking.delete(promise));
  }
}

/** The BLAST database that files of the run hold, as an option's list writes its name, or why the list cannot carry it. */
export type FoundDatabase = { readonly written: string; readonly refusal?: undefined } | { readonly written?: undefined; readonly refusal: string };

/**
 * An option whose value the files of the run may name (`foundDatabase`): the option, and the molecule kind of the
 * database that it reads (WindowMasker's and dustmasker's `-in`: nucleotide, segmasker's: protein, makeblastdb's: its
 * `-dbtype`'s), undefined while it is not known (makeblastdb before `-dbtype` is chosen: then either kind).
 */
export interface DatabaseOption {
  readonly option: ListOption;
  readonly kind: SequenceKind | undefined;
}

/**
 * The BLAST database that the files of the run hold (`primaryBlastDbName`, of the option's kind), for an option whose
 * value is a SeqDB name list (`isSeqdbList`: the `-in` of WindowMasker, dustmasker and segmasker with `-infmt blastdb`,
 * makeblastdb's `-in`): its name as the list writes it (`seqdbNameList`: `"my dbs/wm"`), or why the list cannot carry it
 * (`listNameRefusal`); undefined when the files hold none, the option takes one file's name, or the words of Additional
 * options name the option themselves (`namesOption`: they give its value). The drafts work out from it, every time, the
 * name that `-in` shows until one is typed and the refusal that the Input block, the check and "Run LOSAT" say while its
 * files are in the run (line WW, WW4d R1 and R2).
 */
export function foundDatabase(
  { option, kind }: DatabaseOption,
  runFiles: readonly ToolExtraFile[],
  words: readonly string[],
): FoundDatabase | undefined {
  if (!isSeqdbList(option) || namesOption(words, option.flag)) return undefined;
  const name = primaryBlastDbName(runFiles.map((entry) => entry.name), kind);
  if (name === undefined) return undefined;
  const refusal = listNameRefusal(option, name, 'database');
  return refusal === undefined ? { written: seqdbNameList(option.flag, [name]) } : { refusal };
}

/** A change of the common state as a change of a tool draft's state (whose type extends it). */
function common<S extends ToolFormState>(change: StatePatch<ToolFormState>): StatePatch<S> {
  return change as StatePatch<S>;
}

/** Whether two files under one name are one file (the same File, or a second pick of one file), as the run directory takes them. */
function sameRunFile(name: string, a: File, b: File): boolean {
  const builder = new RunDirectoryBuilder();
  builder.add(name, a);
  try {
    builder.add(name, b);
    return true;
  } catch {
    return false;
  }
}

/** The key of a check: its argv and the names of its run directory. */
function checkKey(check: Check): string {
  return JSON.stringify([check.argv, check.directory.map((entry) => entry.name)]);
}

