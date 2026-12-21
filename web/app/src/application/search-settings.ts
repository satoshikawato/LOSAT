// "Save settings", "Load settings" and "Edit Search" (line WPUB, S15B): the search conditions of the form as a file, and those
// of a file or of a run back in the form. A file is read here with its limits (domain/settings-file.ts) and never starts a
// search; what the form could not take is said with the reason.
import { failureText, type InputRole } from 'losat/domain';
import { isUnavailable } from 'losat/ports';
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
import type { AppliedSettings, SearchDraft } from './draft';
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
}

export interface SearchSettingsState {
  readonly message?: SettingsMessage;
  /** A file is being read, or the form filled. */
  readonly busy: boolean;
}

export interface SearchSettingsDeps {
  readonly draft: Pick<SearchDraft, 'settings' | 'applySettings'>;
  readonly downloader: Pick<Downloader, 'save'>;
  /** The most threads that the form offers in this browser (`threadLimit`). */
  readonly maxThreads: () => number;
}

export class SearchSettingsFiles {
  readonly state = new Store<SearchSettingsState>({ busy: false });

  /** What the message of "Edit Search" says. */
  private asked?: EditedRun;

  constructor(private readonly deps: SearchSettingsDeps) {}

  /** "Save settings": the form's program, options and threads as a file. */
  save(): void {
    try {
      const settings = this.deps.draft.settings();
      this.deps.downloader.save(settingsFileName(settings.program), writeSettings(settings), SETTINGS_MIME);
      this.state.set({ busy: false });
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
   * "Edit Search": the run's program, options, threads, Job Title and FASTA into the form. The message names what a run does
   * not keep and the form does not hold: a PSSM, an alignment, a database. Resolves to whether the form has the search.
   */
  async edit(run: RunSnapshot): Promise<boolean> {
    return this.work('run', `Run ${run.number} was not loaded: `, async () => {
      const applied = await this.deps.draft.applySettings(settingsOfArgv(run.program, run.argv, run.requestedThreads), {
        maxThreads: this.deps.maxThreads(),
        run,
      });
      this.asked = { run: run.number, inputs: inputsToChoose(run, applied.missing), notApplied: named(applied.notApplied) };
      return editMessage(this.asked);
    });
  }

  /** The form has the inputs of these roles: they are not asked for any more. */
  given(roles: readonly InputRole[]): void {
    const { message, busy } = this.state.get();
    if (busy || message?.from !== 'run' || message.kind === 'error' || this.asked === undefined) return;
    const inputs = this.asked.inputs.filter(({ role }) => !roles.includes(role));
    if (inputs.length === this.asked.inputs.length) return;
    this.asked = { ...this.asked, inputs };
    const left = editMessage(this.asked);
    this.state.set({ busy, ...(left === undefined ? {} : { message: left }) });
  }

  /** Takes the message away: the search that it is about was started. */
  dismiss(): void {
    if (this.state.get().message !== undefined) this.state.set({ busy: this.state.get().busy });
  }

  private async work(from: SettingsMessage['from'], failed: string, make: () => Promise<SettingsMessage | undefined>): Promise<boolean> {
    if (this.state.get().busy) return false;
    this.state.set({ busy: true });
    try {
      const message = await make();
      this.state.set({ busy: false, ...(message === undefined ? {} : { message }) });
      return message?.kind !== 'error';
    } catch (error) {
      this.fail(from, isUnavailable(error) ? failureSentence(error) : `${failed}${failureText(error).message}`);
      return false;
    }
  }

  private fail(from: SettingsMessage['from'], text: string): void {
    this.state.set({ busy: false, message: { kind: 'error', from, text, notApplied: [] } });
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
