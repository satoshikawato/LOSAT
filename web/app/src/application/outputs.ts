// The Outputs of a run (plan §5.8): one compatibility output at a time, byte for byte as the
// engine wrote it, and its export. The stored results can go while they are shown (the browser
// clears the site's data): a read or an export that fails says why where the output is, and once
// the read of the format chosen has failed, the text of the format shown before goes (WA2-BR-01).
import { ARCHIVE_STREAM, failureText, type RunOutput } from 'losat/domain';
import { RunCancelledError } from 'losat/ports';
import type { Coordinator, RunView } from './coordinator';
import { unreadableResults } from './results';
import { Store } from './store';

export type OutputPort = Pick<
  Coordinator,
  'formatted' | 'readFormat' | 'checkOutput' | 'exportOutput' | 'exportFormat' | 'exportRunFile' | 'exportPrinted' | 'exportInput'
>;

export interface OutputState {
  /** The run and -outfmt value of `text` ("<number>:<value>") once it is read; '' while it is read, before it is made, or when it could not be. */
  readonly shown: string;
  /** The output as the engine wrote it; '' when it could not be read. */
  readonly text: string;
  /** The run and -outfmt value ("<number>:<value>") whose read failed or was refused, which leaves no text to show; '' when the latest read did not fail. */
  readonly failed: string;
  /** Why the latest export was not saved, else why the output could not be read; '' when neither. */
  readonly problem: string;
}

/**
 * Saves outputs, stored or made from the run's archive, and the files that a run made besides them (the file of
 * `-logfile`), as files (Download, "Download All", the run's files), and says why the latest one was not saved.
 */
export class OutputSaver {
  /** Why the latest save was not saved; '' when it was, or when none is to be told. */
  readonly problem = new Store('');
  private saves = 0;

  constructor(private readonly outputs: Pick<OutputPort, 'exportOutput' | 'exportFormat' | 'exportRunFile' | 'exportPrinted' | 'exportInput'>) {}

  /** Saves one output of a completed run. The reason shown stays until this save ends; a later save or a reset wins. */
  save(run: RunView, format: RunOutput): Promise<void> {
    return this.saving(() => this.outputs.exportOutput(run.snapshot.runId, format));
  }

  /**
   * Saves -outfmt `value` of a completed run, as `save` saves an output: the output that the run stored, or the one that
   * blast_formatter makes from its archive (`Coordinator.exportFormat`; WUX-3 design §5.3).
   */
  saveFormat(run: RunView, value: string): Promise<void> {
    return this.saving(() => this.outputs.exportFormat(run.snapshot.runId, value));
  }

  /** Saves one file that a run made besides its outputs (RunRecord.runFiles), as `save` saves an output. */
  saveRunFile(run: RunView, index: number): Promise<void> {
    return this.saving(() => this.outputs.exportRunFile(run.snapshot.runId, index));
  }

  /**
   * Saves the file that a run's query or subject is where it is not a file of the user's as given (InputSnapshot.from; line
   * WQA's D22, 2026-11-23), as `save` saves an output.
   */
  saveInput(run: RunView, role: 'query' | 'subject'): Promise<void> {
    return this.saving(() => this.outputs.exportInput(run.snapshot.runId, role));
  }

  /**
   * Saves the text that a run printed in place of a search (RunRecord.printed: the command line's help or version; line
   * WQA's D14, 2026-11-20), as `save` saves an output.
   */
  savePrinted(run: RunView): Promise<void> {
    return this.saving(() => this.outputs.exportPrinted(run.snapshot.runId));
  }

  /** Forgets the reason, and what the saves still running would say: another run or format is chosen. */
  reset(): void {
    this.saves++;
    this.set('');
  }

  /** Runs one save: why it was not saved is told while no later save or reset has come. */
  private async saving(save: () => Promise<void>): Promise<void> {
    const turn = ++this.saves;
    const problem = await saved(save);
    if (turn === this.saves) this.set(problem);
  }

  private set(problem: string): void {
    if (problem !== this.problem.get()) this.problem.set(problem);
  }
}

/** The output shown in the Outputs: the latest choice of a run and an -outfmt value wins. */
export class OutputReader {
  readonly state = new Store<OutputState>({ shown: '', text: '', failed: '', problem: '' });
  private readonly saver: OutputSaver;
  private reads = 0;
  private readProblem = '';
  /** The run and value of the latest read ("<number>:<value>"): a read of the same one again (it was made) keeps what its save says. */
  private choice = '';

  constructor(private readonly outputs: OutputPort) {
    this.saver = new OutputSaver(outputs);
    this.saver.problem.subscribe(() => this.publish({}));
  }

  /**
   * Reads -outfmt `value` of a run where its bytes are there (`Coordinator.formatted`: an output that the run stored, its
   * archive, an output made from it); a binary one (not `text`) is only opened, to know that it can be read, and shows no
   * text. A value not made yet shows nothing until it is (Download makes it); one that cannot be made says why
   * (blast_formatter's refusal, in its words). What is shown stays until it is read; another choice ends what an export
   * of the one before says.
   */
  async show(run: RunView, value: string, text = true): Promise<void> {
    const read = ++this.reads;
    const choice = `${run.snapshot.number}:${value}`;
    if (choice !== this.choice) this.saver.reset();
    this.choice = choice;
    this.publish({ shown: '' });
    const known = this.outputs.formatted(run.snapshot.runId, value);
    let output = '';
    try {
      if (known?.kind === 'refused') throw known.error;
      if (known !== undefined && text) output = await this.outputs.readFormat(run.snapshot.runId, value);
      else if (known?.kind === 'stored' && known.output !== ARCHIVE_STREAM) await this.outputs.checkOutput(run.snapshot.runId, known.output);
    } catch (error) {
      if (read !== this.reads) return;
      this.readProblem = known?.kind === 'refused' ? failureText(error).message : unreadableResults(run, error);
      this.publish({ text: '', failed: choice });
      return;
    }
    if (read !== this.reads) return;
    this.readProblem = '';
    this.publish({ shown: known === undefined ? '' : choice, text: output, failed: '' });
  }

  /** Saves -outfmt `value` of a run as a file, made first where it is not yet (`OutputSaver.saveFormat`); one that is not saved says why, until the next export or choice. */
  export(run: RunView, value: string): Promise<void> {
    return this.saver.saveFormat(run, value);
  }

  private publish(change: Partial<Omit<OutputState, 'problem'>>): void {
    this.state.set({ ...this.state.get(), ...change, problem: this.saver.problem.get() || this.readProblem });
  }
}

/** Saves one output of a completed run as a file: '' when it is saved, else why it is not (as an Example's copy says it). */
export function saveOutput(outputs: Pick<OutputPort, 'exportOutput'>, run: RunView, format: RunOutput): Promise<string> {
  return saved(() => outputs.exportOutput(run.snapshot.runId, format));
}

/** '' when `save` saved its file, else why it did not. */
async function saved(save: () => Promise<void>): Promise<string> {
  try {
    await save();
    return '';
  } catch (error) {
    // The user cancelled the making of the format (FormatProgress's Cancel): nothing to tell, and no run's id to show.
    if (error instanceof RunCancelledError) return '';
    return `Not saved: ${failureText(error).message}`;
  }
}
