// "Save settings", "Load settings" and "Edit Search" (line WPUB, S15B): the search conditions of the form as a file, and those
// of a file or of a run back in the form. A file is read here with its limits (domain/settings-file.ts) and never starts a
// search; what the form could not take is said with the reason.
import { failureText, type InputRole } from 'losat/domain';
import { isUnavailable } from 'losat/ports';
import { DB_FLAG } from '../domain/blast-db';
import { leftOutIds } from '../domain/input-parts';
import { isSupplied, type DatabaseSnapshot, type RunSnapshot } from '../domain/run';
import {
  readSettings,
  settingsFileName,
  SETTINGS_MAX_BYTES,
  SETTINGS_MIME,
  settingsOfArgv,
  tooLarge,
  writeSettings,
  type SearchSettings,
  type SettingsRead,
} from '../domain/settings-file';
import { seqdbNameList } from '../domain/list-flags';
import { untilAborted } from '../domain/until-aborted';
import type { Downloader } from '../ports/download';
import type { RunView } from './coordinator';
import type { CountsLoader } from './counts';
import type { AppliedSettings, DraftState, LateInput, RunInputs, SearchDraft, UnsearchedInput } from './draft';
import { stillLeftOut, type LeftOut } from './settings-plan';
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
  /** A part of LOSAT was unavailable: the message goes once LOSAT answers the form, as that of Run LOSAT does. */
  readonly unavailable?: true;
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
  /** "Load settings" reads its file, or waits for one that the file names: `cancelLoad` ends that until the form is filled. */
  readonly reading?: true;
  /** An "Edit Search" reads what of the form it would replace, which takes a second for hundreds of MB, or waits for the answer. */
  readonly asking?: true;
  /** "Edit Search" waits for the answer (`answer`). */
  readonly question?: ReplaceQuestion;
}

export interface SearchSettingsDeps {
  readonly draft: Pick<SearchDraft, 'state' | 'settings' | 'notInSettings' | 'applySettings' | 'inputsFor' | 'unavailablePress'>;
  /** The searches of the session. */
  readonly runs: () => readonly RunView[];
  readonly downloader: Pick<Downloader, 'save'>;
  /** The most threads that the form offers in this browser (`threadLimit`). */
  readonly maxThreads: () => number;
  /** The downloads of WindowMasker counts: the settings leave one that runs alone, or the message says that they stopped it. */
  readonly counts: Pick<CountsLoader, 'downloading' | 'savedPart'>;
}

/** The settings of a run; a database that its search strategy file named, which the argv does not name, is the form's as one of `-db` is. */
function settingsOfRun(run: RunSnapshot): SearchSettings {
  const { program, argv, database, requestedThreads } = run;
  const settings = settingsOfArgv(program, argv, requestedThreads);
  if (database === undefined || !isSupplied(run, 'subject')) return settings;
  return { ...settings, options: [DB_FLAG, seqdbNameList(DB_FLAG, [database.name]), ...settings.options] };
}

export class SearchSettingsFiles {
  readonly state = new Store<SearchSettingsState>({ busy: false });

  /** What the message says of the settings that came into the form. */
  private loaded?: LoadedSettings;
  /** Counts the settings that came into the form: what is learnt of one later (`savedPart`) is not said of another. */
  private loads = 0;
  /** Takes the answer to the question that the state shows. */
  private answered?: (replace: boolean) => void;
  /** Ends the wait of an "Edit Search" that reads (`cancelEdit`). */
  private reading?: AbortController;
  /** Ends a "Load settings" that has not begun to fill the form (`cancelLoad`). */
  private loading?: AbortController;

  constructor(private readonly deps: SearchSettingsDeps) {
    deps.draft.state.subscribe(({ unavailable }) => {
      const { message, busy } = this.state.get();
      if (message?.unavailable === true && unavailable === undefined) this.update(busy);
    });
  }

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
    let stopped: number | undefined;
    await this.work('file', `${file.name} was not loaded: `, async () => {
      const { signal } = (this.loading = new AbortController());
      this.state.set({ ...this.state.get(), reading: true });
      try {
        const read: SettingsRead =
          file.size > SETTINGS_MAX_BYTES ? { ok: false, message: tooLarge(file.size) } : readSettings(new Uint8Array(await untilAborted(file.arrayBuffer(), signal)));
        if (!read.ok) return { kind: 'error', from: 'file', text: `${file.name} was not loaded. ${read.message}`, notApplied: [] };
        const applied = await this.deps.draft.applySettings(read.settings, { ...this.applyOptions(), signal, filling: () => this.readingEnded() });
        stopped = applied.stopped;
        this.loaded = { from: 'file', name: file.name, inputs: [], late: [], notApplied: applied.notApplied, stopped: stoppedText(stopped) };
        return loadedMessage(this.loaded);
      } catch (error) {
        // The user cancelled it: there is nothing to say.
        if (signal.aborted) return undefined;
        throw error;
      } finally {
        this.readingEnded();
      }
    });
    if (stopped !== undefined) await this.savedPart(stopped);
  }

  /**
   * "Edit Search": the run's program, options, threads, Job Title and FASTA into the form, which `show` brings into view. Where
   * they would replace a query, a subject or a search strategy file that no run has searched it asks first (`question`), and "Cancel" leaves all as it
   * is. The message names what a run does not keep and the form does not hold: a PSSM, an alignment, a database. Resolves to
   * whether the form has the search.
   */
  async edit(run: RunSnapshot, show: () => void = () => undefined): Promise<boolean> {
    if (this.state.get().asking === true || this.state.get().busy) return false;
    const failed = `Run ${run.number} was not loaded: `;
    this.state.set({ ...this.state.get(), asking: true });
    let inputs: RunInputs | undefined;
    const reading = (this.reading = new AbortController());
    const cancelled = new Promise<undefined>((resolve) => reading.signal.addEventListener('abort', () => resolve(undefined), { once: true }));
    try {
      const runs = this.deps.runs();
      const counts = runs.find(({ snapshot }) => snapshot.runId === run.runId)?.record.windowMasker;
      // "Cancel" ends its readings; one that takes no signal (a list, a PSSM, one FASTA) changes nothing of the form, and no one waits for it.
      inputs = await Promise.race([this.deps.draft.inputsFor(run, runs.map(({ snapshot }) => snapshot), reading.signal, counts), cancelled]);
      if (inputs === undefined) return false;
      if (inputs.unsearched.length > 0 && !(await this.ask(replaceQuestion(run, inputs.unsearched)))) return false;
    } catch (error) {
      show();
      return this.notLoaded('run', failed, error);
    } finally {
      delete this.reading;
      const { asking, ...rest } = this.state.get();
      void asking;
      this.state.set(rest);
    }
    let stopped: number | undefined;
    const work = this.work('run', failed, async () => {
      const applied = await this.deps.draft.applySettings(settingsOfRun(run), {
        ...this.applyOptions(),
        run,
        inputs,
      });
      stopped = applied.stopped;
      this.loaded = {
        from: 'run',
        name: `Run ${run.number}`,
        inputs: inputsToChoose(run, applied.missing),
        late: this.lateInputs(inputs.late),
        notApplied: applied.notApplied,
        stopped: stoppedText(stopped),
      };
      return loadedMessage(this.loaded);
    });
    // "Run LOSAT" of the form that is shown waits for the settings that are on their way.
    show();
    const loaded = await work;
    if (stopped !== undefined) await this.savedPart(stopped);
    return loaded;
  }

  /** `late`, each with whether the form still has what of the run came into it. */
  private lateInputs(late: readonly LateInput[]): LoadedSettings['late'] {
    const now = this.deps.draft.state.get();
    return late.flatMap((input) => {
      const { role } = input;
      if (role === 'search strategy file') {
        const { program } = now;
        const copy = now.strategies[program];
        return [{ ...input, isIn: ({ strategies }: DraftState) => copy !== undefined && strategies[program] === copy }];
      }
      const texts = now[role].sources.filter(({ inMemory }) => inMemory === true);
      return texts.map(({ key }) => ({ ...input, isIn: (draft: DraftState) => draft[role].sources.some((source) => source.key === key) }));
    });
  }

  private applyOptions() {
    return { maxThreads: this.deps.maxThreads(), downloading: () => this.deps.counts.downloading() };
  }

  /**
   * Adds to the message of the settings that stopped the download of `taxid` that a part of it is saved, once that is known (the
   * download reads back what it saved). The form is not busy meanwhile: a file chosen is taken off the message, and a search
   * started takes the message away for good.
   */
  private async savedPart(taxid: number): Promise<void> {
    const load = this.loads;
    if (!(await this.deps.counts.savedPart(taxid)) || load !== this.loads || this.loaded?.stopped === undefined) return;
    const { message, busy } = this.state.get();
    if (message === undefined || message.kind === 'error' || message.saved === true) return;
    this.loaded = { ...this.loaded, stopped: `${this.loaded.stopped} What was saved stays for Continue.` };
    this.update(busy, loadedMessage(this.loaded));
  }

  /** Ends a "Load settings" that still reads: the form stays as it is, and what its disk answers later is not looked at. */
  cancelLoad(): void {
    this.loading?.abort();
  }

  /** "Load settings" fills the form, or has ended: there is nothing to cancel. */
  private readingEnded(): void {
    delete this.loading;
    const { reading, ...rest } = this.state.get();
    if (reading === true) this.state.set(rest);
  }

  /** Ends an "Edit Search" that still reads: the form stays as it is. Its question is answered with `answer`. */
  cancelEdit(): void {
    this.reading?.abort();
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
    const { question: ended, ...rest } = this.state.get();
    void ended;
    this.state.set(rest);
    return replace;
  }

  /** Shows `busy` and `message`. A question stays until it is answered: a database that the form was reading can end a message meanwhile. */
  private update(busy: boolean, message?: SettingsMessage): void {
    const { message: before, ...rest } = this.state.get();
    void before;
    this.state.set({ ...rest, busy, ...(message === undefined ? {} : { message }) });
  }

  /**
   * The form has the inputs of these roles, and got a file or a database for these options: they are not asked for any more. Nor
   * are the counts of a run once the form keeps them again (`stillLeftOut`). Text of the run that the user removed is no longer
   * said to stand in the place of a file (`late`).
   */
  given(roles: readonly InputRole[], options: readonly string[]): void {
    const { message, busy } = this.state.get();
    if (busy || message === undefined || message.kind === 'error' || message.saved === true || this.loaded === undefined) return;
    const draft = this.deps.draft.state.get();
    const { counts } = draft;
    const inputs = this.loaded.inputs.filter(({ role, fasta }) => !roles.includes(role) || (fasta && draft[role].sources.length === 0));
    const notApplied = this.loaded.notApplied.filter((item) => stillLeftOut(item, options, counts));
    const late = this.loaded.late.filter(({ isIn }) => isIn(draft));
    if (inputs.length === this.loaded.inputs.length && notApplied.length === this.loaded.notApplied.length && late.length === this.loaded.late.length) return;
    this.loaded = { ...this.loaded, inputs, late, notApplied };
    this.update(busy, loadedMessage(this.loaded));
  }

  /** Takes the message away: the search that it is about was started. */
  dismiss(): void {
    const { message, busy } = this.state.get();
    if (message !== undefined) this.update(busy);
  }

  private async work(from: SettingsMessage['from'], failed: string, make: () => Promise<SettingsMessage | undefined>): Promise<boolean> {
    if (this.state.get().busy) return false;
    this.loads += 1;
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
    if (!isUnavailable(error)) this.fail(from, `${failed}${failureText(error).message}`);
    else this.update(false, { kind: 'error', from, text: this.deps.draft.unavailablePress(error), notApplied: [], unavailable: true });
    return false;
  }

  private fail(from: SettingsMessage['from'], text: string): void {
    this.update(false, { kind: 'error', from, text, notApplied: [] });
  }
}

interface LoadedSettings {
  readonly from: SettingsMessage['from'];
  /** The settings file or the run, as the message names it. */
  readonly name: string;
  /** The inputs of the run that the user has to choose again, as the message names them. */
  readonly inputs: ReadonlyArray<{ readonly role: InputRole; readonly fasta: boolean; readonly text: string }>;
  /** The inputs for whose files the form has what the run searched, each with whether a form still has that. */
  readonly late: ReadonlyArray<LateInput & { readonly isIn: (draft: DraftState) => boolean }>;
  readonly notApplied: readonly LeftOut[];
  readonly stopped: string | undefined;
}

/** What the message says of a download that the settings stopped; that a part of it is saved is added when known (`savedPart`). */
function stoppedText(taxid: number | undefined): string | undefined {
  return taxid === undefined ? undefined : `The download of the counts for ${taxid} was stopped.`;
}

/** Why the form has the text of the run `name` for files that were in it, and how to have them again. */
function lateText(name: string, { role, files }: LateInput): string {
  const [file, them] = files.length === 1 ? ['file', 'it'] : ['files', 'them'];
  if (role === 'search strategy file') {
    return `The file ${leftOutIds(files)} could not be read in time, so the search strategy file is now the copy that ${name} searched. To use the file on the disk, choose it again.`;
  }
  return `The ${file} ${leftOutIds(files)} could not be read in time, so the ${role} is now the text that ${name} searched. To use the ${file}, remove that text and choose ${them} again.`;
}

function inputsToChoose(run: RunSnapshot, missing: AppliedSettings['missing']): LoadedSettings['inputs'] {
  const { query, queryFile, subject, database } = run;
  // Without a query file or a database it is the FASTA of a run of a session file saved without its sequences.
  return missing.map((role) => {
    if (role === 'query') return { role, fasta: queryFile === undefined, text: queryFile === undefined ? `the query ${query.plainName ?? query.name}` : `the query file ${queryFile.name}` };
    return { role, fasta: database === undefined, text: database === undefined ? `the subject ${subject.plainName ?? subject.name}` : `the database ${databaseText(database)}` };
  });
}

function replaceQuestion(run: RunSnapshot, unsearched: readonly UnsearchedInput[]): ReplaceQuestion {
  const several = unsearched.length > 1;
  const listed = (parts: readonly string[]) => (parts.length < 3 ? parts.join(' and ') : `${parts.slice(0, -1).join(', ')} and ${parts.at(-1)!}`);
  // A run of a search with a strategy file has the file's inputs, and one without has its own in their place.
  const by = unsearched.some(({ role }) => role === 'search strategy file') ? 'the search' : several ? 'those' : 'that';
  const unread = unsearched.flatMap((input) => input.unread ?? []);
  const known = unsearched.filter(({ parts }) => parts.length > 0);
  return {
    title: `Replace ${listed(unsearched.map(({ role }) => `the ${role}`))} with ${by} of Run ${run.number}?`,
    text: [
      ...(known.length === 0
        ? []
        : [`The ${listed(known.map(({ role, parts }, at) => `${at === 0 ? '' : 'the '}${role} (${leftOutIds(parts)})`))} in the form ${known.length > 1 ? 'have' : 'has'} not been searched.`]),
      ...(unread.length === 0 ? [] : [`The ${unread.length === 1 ? 'file' : 'files'} ${leftOutIds(unread)} could not be read in time to know whether a run searched ${unread.length === 1 ? 'it' : 'them'}.`]),
      'This cannot be undone.',
    ].join(' '),
  };
}

/**
 * What the settings of a file or a run left to the user, and the download that they stopped; of a run nothing where the form has
 * its whole search again, as it shows, the text of no file of the form came from the run, and no download was stopped.
 */
function loadedMessage({ from, name, inputs, late, notApplied, stopped }: LoadedSettings): SettingsMessage | undefined {
  const whole = inputs.length === 0 && notApplied.length === 0;
  if (whole && late.length === 0 && stopped === undefined && from === 'run') return undefined;
  return {
    kind: whole ? 'info' : 'partial',
    from,
    text: [
      `Loaded ${name}.`,
      ...(inputs.length === 0 ? [] : [`Choose ${inputs.map(({ text }) => text).join(' and ')} again.`]),
      ...late.map((input) => lateText(name, input)),
      ...(stopped === undefined ? [] : [stopped]),
    ].join(' '),
    notApplied: named(notApplied.map(({ text }) => text)),
  };
}

/** The database as the run names it; one that a makeblastdb run made is on no disk to choose it from, so its run is named. */
function databaseText({ name, madeBy }: DatabaseSnapshot): string {
  return madeBy === undefined ? name : `${name} (made by run ${madeBy})`;
}

function named(items: readonly string[]): readonly string[] {
  return items.length <= MOST_NAMED ? items : [...items.slice(0, MOST_NAMED), `and ${items.length - MOST_NAMED} more`];
}
