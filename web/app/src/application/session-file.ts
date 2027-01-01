// "Save session" and "Open session…" (S15E; the file: docs/web/session_file.md): the completed searches of this session as one
// file, and those of a file added to it. This module is their part in the page's first code: the state for the screen, the
// start and Cancel. The rest loads when one of them starts (application/session-file-work.ts).
import { untilAborted } from '../domain/until-aborted';
import { failureText } from 'losat/domain';
import { Store } from './store';

export interface SessionMessage {
  /** `partial`: it was done, and `lists` says what the file does not have. `error`: nothing was saved or opened. */
  readonly kind: 'info' | 'partial' | 'error';
  readonly text: string;
  /** What was not saved, and what the file does not have of the runs in it: each list under its title. */
  readonly lists: readonly { readonly title: string; readonly items: readonly string[] }[];
}

export interface SessionFileState {
  /** Which of the two started last: its button has the focus again once Cancel or Close has left the page. */
  readonly started?: 'save' | 'open';
  /** What is being done, in words ("Saving the session"), and how far it is. */
  readonly work?: { readonly text: string; readonly percent: number; /** Bytes of the session, once known. */ readonly size?: number };
  readonly message?: SessionMessage;
}

/** Says how many of the bytes to work on are done, and how large the session is, once that is known. */
export type SessionProgress = (done: number, of: number, size: number) => void;

/** Each answers with what the screen says of it, or rejects: then nothing was saved, and nothing was added to the session. */
export interface SessionFileWork {
  save(progress: SessionProgress, signal: AbortSignal): Promise<SessionMessage>;
  open(file: File, progress: SessionProgress, signal: AbortSignal): Promise<SessionMessage>;
}

const NOT_LOADED = 'The part of LOSAT that does it could not be loaded. Check the connection, then try again.';

export class SessionFile {
  readonly state = new Store<SessionFileState>({});
  private stop: AbortController | undefined;

  constructor(private readonly load: () => Promise<SessionFileWork>) {}

  save(): Promise<void> {
    return this.run('save', 'Saving the session', 'The session was not saved.', (work, progress, signal) => work.save(progress, signal));
  }

  open(file: File): Promise<void> {
    return this.run('open', `Opening ${file.name}`, `${file.name} was not opened.`, (work, progress, signal) => work.open(file, progress, signal));
  }

  /** Ends the saving or the opening, and leaves the session as it was. */
  cancel(): void {
    this.stop?.abort();
  }

  /** Takes the message away: the user closed it, or started a search. */
  dismiss(): void {
    const { message, ...rest } = this.state.get();
    if (message !== undefined) this.state.set(rest);
  }

  private async run(
    started: 'save' | 'open',
    text: string,
    failed: string,
    start: (work: SessionFileWork, progress: SessionProgress, signal: AbortSignal) => Promise<SessionMessage>,
  ): Promise<void> {
    if (this.stop !== undefined) return;
    const { signal } = (this.stop = new AbortController());
    this.state.set({ started, work: { text, percent: 0 } });
    let message: SessionMessage | undefined;
    try {
      const loading = this.load().catch(() => {
        throw new Error(NOT_LOADED);
      });
      message = await start(
        await untilAborted(loading, signal),
        (done, of, size) => {
          const percent = Math.min(100, Math.floor((100 * done) / Math.max(1, of)));
          const { work } = this.state.get();
          if (work?.percent !== percent || work.size !== size) this.state.set({ started, work: { text, percent, size } });
        },
        signal,
      );
    } catch (error) {
      if (!signal.aborted) message = { kind: 'error', text: `${failed} ${failureText(error).message}`, lists: [] };
    }
    this.stop = undefined;
    this.state.set(message === undefined ? { started } : { started, message });
  }
}
