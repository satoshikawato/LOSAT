// "Save settings", "Load settings" and "Edit Search" (line WPUB, S15B): the search conditions of the form as a file, and those
// of a file or of a run back in the form. A file is read here with its limits (domain/settings-file.ts) and never starts a
// search; what the form could not take is said with the reason.
import { failureText, type InputRole } from 'losat/domain';
import { isUnavailable } from 'losat/ports';
import { leftOutIds } from '../domain/input-parts';
import type { DatabaseSnapshot, RunSnapshot } from '../domain/run';
import {
  readSettings,
  settingsFileName,
  SETTINGS_MAX_BYTES,
  SETTINGS_MIME,
  settingsOfArgv,
  tooLarge,
  writeSettings,
  type SettingsRead,
} from '../domain/settings-file';
import type { Downloader } from '../ports/download';
import { failureSentence } from './availability';
import type { AppliedSettings, RunInputs, SearchDraft, UnsearchedInput } from './draft';
import { Store } from './store';

/** The most options and inputs that a message names; the others are counted. */
const MOST_NAMED = 20;

export interface SettingsMessage {
  /** `error`: nothing was saved or loaded. `partial`: the form took what it could, and the user has something to do. */
  readonly kind: 'info' | 'partial' | 'error';
  /** What it is about: a settings file (its buttons show it), or a run ("Edit Search": the form's top shows it). */
  readonly from: 'file' | 'run';
  readonly text: string;
  /** The options left out, each with the reason. */
  readonly notApplied: readonly string[];
  /** They were left out of the file that "Save settings" wrote, not of the form. */
  readonly saved?: true;
}

/** What the options that a message names (`notApplied`) are said to be. */
export const leftOutWords = ({ saved }: SettingsMessage): string => (saved === true ? 'Not saved:' : 'Not applied:');

/** What "Edit Search" asks before it replaces an input that no run has searched: the text cannot be got back afterwards. */
export interface ReplaceQuestion {
  readonly title: string;
  readonly text: string;
}

export interface SearchSettingsState {
  readonly message?: SettingsMessage;
  /** A file is being read, or the form filled. */
  readonly busy: boolean;
  /** "Edit Search" waits for the answer (`answer`). */
  readonly question?: ReplaceQuestion;
}

export interface SearchSettingsDeps {
  readonly draft: Pick<SearchDraft, 'settings' | 'notInSettings' | 'applySettings' | 'inputsFor'>;
  /** The searches of the session. */
  readonly runs: () => readonly RunSnapshot[];
  readonly downloader: Pick<Downloader, 'save'>;
  /** The most threads that the form offers in this browser (`threadLimit`). */
  readonly maxThreads: () => number;
}

export class SearchSettingsFiles {
  readonly state = new Store<SearchSettingsState>({ busy: false });

  /** What the message of "Edit Search" says. */
  private asked?: EditedRun;
  /** Takes the answer to the question that the state shows. */
  private answered?: (replace: boolean) => void;
  /** An "Edit Search" looks for what it would replace, or waits for the answer. */
  private asking = false;

  constructor(private readonly deps: SearchSettingsDeps) {}

  /** "Save settings": the form's program, options and threads as a file. What is not complete is not in it, and is named. */
  save(): void {
    try {
      const settings = this.deps.draft.settings();
      const left = named(this.deps.draft.notInSettings());
      const name = settingsFileName(settings.program);
      this.deps.downloader.save(name, writeSettings(settings), SETTINGS_MIME);
      this.update(false, left.length === 0 ? undefined : { kind: 'partial', from: 'file', text: `Saved ${name}.`, notApplied: left, saved: true });
    } catch (error) {
      this.fail('file', `The settings could not be saved: ${failureText(error).message}`);
    }
  }

  /** "Load settings": a settings file's conditions into the form; a file that is not one changes nothing. */
  async load(file: File): Promise<void> {
    await this.work('file', `${file.name} was not loaded: `, async () => {
      const read: SettingsRead =
        file.size > SETTINGS_MAX_BYTES ? { ok: false, message: tooLarge(file.size) } : readSettings(new Uint8Array(await file.arrayBuffer()));
      if (!read.ok) return { kind: 'error', from: 'file', text: `${file.name} was not loaded. ${read.message}`, notApplied: [] };
      const applied = await this.deps.draft.applySettings(read.settings, { maxThreads: this.deps.maxThreads() });
      return { kind: applied.notApplied.length > 0 ? 'partial' : 'info', from: 'file', text: `Loaded ${file.name}.`, notApplied: named(applied.notApplied) };
    });
  }

  /**
   * "Edit Search": the run's program, options, threads, Job Title and FASTA into the form, which `show` brings into view. Where
   * they would replace a query or a subject that no run has searched it asks first (`question`), and "Cancel" leaves all as it
   * is. The message names what a run does not keep and the form does not hold: a PSSM, an alignment, a database. Resolves to
   * whether the form has the search.
   */
  async edit(run: RunSnapshot, show: () => void = () => undefined): Promise<boolean> {
    if (this.asking || this.state.get().busy) return false;
    const failed = `Run ${run.number} was not loaded: `;
    this.asking = true;
    let inputs: RunInputs;
    try {
      inputs = await this.deps.draft.inputsFor(run, this.deps.runs());
      if (inputs.unsearched.length > 0 && !(await this.ask(replaceQuestion(run, inputs.unsearched)))) return false;
    } catch (error) {
      show();
      return this.notLoaded('run', failed, error);
    } finally {
      this.asking = false;
    }
    const work = this.work('run', failed, async () => {
      const applied = await this.deps.draft.applySettings(settingsOfArgv(run.program, run.argv, run.requestedThreads), {
        maxThreads: this.deps.maxThreads(),
        run,
        inputs,
      });
      this.asked = { run: run.number, inputs: inputsToChoose(run, applied.missing), notApplied: named(applied.notApplied) };
      return editMessage(this.asked);
    });
    // "Run LOSAT" of the form that is shown waits for the settings that are on their way.
    show();
    return work;
  }

  /** The user's answer to `question`: "Replace" or "Cancel". */
  answer(replace: boolean): void {
    this.answered?.(replace);
  }

  private async ask(question: ReplaceQuestion): Promise<boolean> {
    const answer = new Promise<boolean>((resolve) => (this.answered = resolve));
    this.state.set({ ...this.state.get(), question });
    const replace = await answer;
    delete this.answered;
    const { busy, message } = this.state.get();
    this.state.set({ busy, ...(message === undefined ? {} : { message }) });
    return replace;
  }

  /** Shows `busy` and `message`. A question stays until it is answered: a database that the form was reading can end a message meanwhile. */
  private update(busy: boolean, message?: SettingsMessage): void {
    const { question } = this.state.get();
    this.state.set({ busy, ...(message === undefined ? {} : { message }), ...(question === undefined ? {} : { question }) });
  }

  /** The form has the inputs of these roles: they are not asked for any more. */
  given(roles: readonly InputRole[]): void {
    const { message, busy } = this.state.get();
    if (busy || message?.from !== 'run' || message.kind === 'error' || this.asked === undefined) return;
    const inputs = this.asked.inputs.filter(({ role }) => !roles.includes(role));
    if (inputs.length === this.asked.inputs.length) return;
    this.asked = { ...this.asked, inputs };
    this.update(busy, editMessage(this.asked));
  }

  /** Takes the message away: the search that it is about was started. */
  dismiss(): void {
    const { message, busy } = this.state.get();
    if (message !== undefined) this.update(busy);
  }

  private async work(from: SettingsMessage['from'], failed: string, make: () => Promise<SettingsMessage | undefined>): Promise<boolean> {
    if (this.state.get().busy) return false;
    this.update(true);
    try {
      const message = await make();
      this.update(false, message);
      return message?.kind !== 'error';
    } catch (error) {
      return this.notLoaded(from, failed, error);
    }
  }

  private notLoaded(from: SettingsMessage['from'], failed: string, error: unknown): false {
    this.fail(from, isUnavailable(error) ? failureSentence(error) : `${failed}${failureText(error).message}`);
    return false;
  }

  private fail(from: SettingsMessage['from'], text: string): void {
    this.update(false, { kind: 'error', from, text, notApplied: [] });
  }
}

interface EditedRun {
  readonly run: number;
  /** The inputs that the user has to choose again, as the message names them. */
  readonly inputs: ReadonlyArray<{ readonly role: InputRole; readonly text: string }>;
  readonly notApplied: readonly string[];
}

function inputsToChoose(run: RunSnapshot, missing: AppliedSettings['missing']): EditedRun['inputs'] {
  return missing.map((role) => ({ role, text: role === 'query' ? `the query file ${run.queryFile!.name}` : `the database ${databaseText(run.database!)}` }));
}

function replaceQuestion(run: RunSnapshot, unsearched: readonly UnsearchedInput[]): ReplaceQuestion {
  const several = unsearched.length > 1;
  return {
    title: `Replace ${unsearched.map(({ role }) => `the ${role}`).join(' and ')} with ${several ? 'those' : 'that'} of Run ${run.number}?`,
    text: `The ${unsearched.map(({ role, parts }) => `${role} (${leftOutIds(parts)})`).join(' and the ')} in the form ${several ? 'have' : 'has'} not been searched. This cannot be undone.`,
  };
}

/** What "Edit Search" left to the user; nothing where the form has the whole search again, as it shows. */
function editMessage({ run, inputs, notApplied }: EditedRun): SettingsMessage | undefined {
  if (inputs.length === 0 && notApplied.length === 0) return undefined;
  return {
    kind: 'partial',
    from: 'run',
    text: `Loaded Run ${run}.${inputs.length === 0 ? '' : ` Choose ${inputs.map(({ text }) => text).join(' and ')} again.`}`,
    notApplied,
  };
}

/** The database as the run names it; one that a makeblastdb run made is on no disk to choose it from, so its run is named. */
function databaseText({ name, madeBy }: DatabaseSnapshot): string {
  return madeBy === undefined ? name : `${name} (made by run ${madeBy})`;
}

function named(items: readonly string[]): readonly string[] {
  return items.length <= MOST_NAMED ? items : [...items.slice(0, MOST_NAMED), `and ${items.length - MOST_NAMED} more`];
}
