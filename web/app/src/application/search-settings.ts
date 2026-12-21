// "Save settings", "Load settings" and "Edit Search" (line WPUB, S15B): the search conditions of the form as a file, and those
// of a file or of a run back in the form. A file is read here with its limits (domain/settings-file.ts) and never starts a
// search; what the form could not take is said with the reason.
import { failureText, type InputRole } from 'losat/domain';
import { isUnavailable } from 'losat/ports';
import type { RunSnapshot } from '../domain/run';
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

  constructor(private readonly deps: SearchSettingsDeps) {}

  /** "Save settings": the form's program, options and threads as a file. */
  save(): void {
    try {
      const settings = this.deps.draft.settings();
      this.deps.downloader.save(settingsFileName(settings.program), writeSettings(settings), SETTINGS_MIME);
      this.state.set({ busy: false });
    } catch (error) {
      this.fail(`The settings could not be saved: ${failureText(error).message}`);
    }
  }

  /** "Load settings": a settings file's conditions into the form; a file that is not one changes nothing. */
  async load(file: File): Promise<void> {
    await this.work(`${file.name} was not loaded: `, async () => {
      const read: SettingsRead =
        file.size > SETTINGS_MAX_BYTES ? { ok: false, message: tooLarge(file.size) } : readSettings(new Uint8Array(await file.arrayBuffer()));
      if (!read.ok) return { kind: 'error', text: `${file.name} was not loaded. ${read.message}`, notApplied: [] };
      const applied = await this.deps.draft.applySettings(read.settings, { maxThreads: this.deps.maxThreads() });
      return { kind: applied.notApplied.length > 0 ? 'partial' : 'info', text: `Loaded ${file.name}.`, notApplied: named(applied.notApplied) };
    });
  }

  /**
   * "Edit Search": the run's program, options, threads and Job Title into the form. The form's inputs stay; the message names
   * those that the run read and the form does not hold. Resolves to whether the form has the settings.
   */
  async edit(run: RunSnapshot): Promise<boolean> {
    return this.work(`The search of Run ${run.number} was not put in the form: `, async () => {
      const applied = await this.deps.draft.applySettings(settingsOfArgv(run.program, run.argv, run.requestedThreads), {
        maxThreads: this.deps.maxThreads(),
        run,
      });
      return editMessage(run, applied);
    });
  }

  private async work(failed: string, make: () => Promise<SettingsMessage | undefined>): Promise<boolean> {
    if (this.state.get().busy) return false;
    this.state.set({ busy: true });
    try {
      const message = await make();
      this.state.set({ busy: false, ...(message === undefined ? {} : { message }) });
      return message?.kind !== 'error';
    } catch (error) {
      this.fail(isUnavailable(error) ? failureSentence(error) : `${failed}${failureText(error).message}`);
      return false;
    }
  }

  private fail(text: string): void {
    this.state.set({ busy: false, message: { kind: 'error', text, notApplied: [] } });
  }
}

/** What "Edit Search" left to the user; nothing where the form has the whole search again, as it shows. */
function editMessage(run: RunSnapshot, { missing, notApplied }: AppliedSettings): SettingsMessage | undefined {
  if (missing.length === 0 && notApplied.length === 0) return undefined;
  const inputs = missing.map((role) => `the ${role} (${inputNames(run, role)})`).join(' and ');
  return {
    kind: 'partial',
    text: missing.length === 0 ? `Run ${run.number}:` : `Run ${run.number}: choose ${inputs} again.`,
    notApplied: named(notApplied),
  };
}

/** The user's own names of a run's input: the file or files, or the database. */
function inputNames(run: RunSnapshot, role: InputRole): string {
  const file = role === 'query' ? run.queryFile : run.database;
  if (file !== undefined) return file.name;
  const input = run[role];
  return input.from === undefined ? input.name : named(input.from.map((part) => part.name)).join(', ');
}

function named(items: readonly string[]): readonly string[] {
  return items.length <= MOST_NAMED ? items : [...items.slice(0, MOST_NAMED), `and ${items.length - MOST_NAMED} more`];
}
