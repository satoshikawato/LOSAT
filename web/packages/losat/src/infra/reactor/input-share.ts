// The share of a tool run's input that the engine has read (`ToolRunOptions.input`; line WPUB, 2026-12-21). The tool runs
// synchronously in the Engine worker, and reads its files through the run's directory (run-directory.ts, `readInto`): what
// it has read of each input file is known there, so the share needs no timer, and a read costs a comparison. Of a file
// count the bytes read on from its start: bytes read again count once, and a read further on (after a seek) counts once the
// reads from the start reach it, so that the share never falls and never says more than the run has read.
import type { DirectoryFile } from '../../domain/run-files.js';

export class InputShare {
  /** Per file of the run's list, the bytes read from its start; undefined for a file that is no input. */
  private readonly reached: Array<number | undefined>;
  private readonly total: number;
  /** The sum of `reached`, and the sum at which the percent next changes. */
  private read = 0;
  private next = 0;

  /**
   * `names`: the files of `files` (the run's list) that are the input, by name. `tell` is given each new whole percent of
   * their bytes, the first with the first read, and 100 only once every byte has been read.
   */
  constructor(
    files: readonly DirectoryFile[],
    names: readonly string[],
    private readonly tell: (percent: number) => void,
  ) {
    this.reached = files.map((file) => (names.includes(file.name) ? 0 : undefined));
    this.total = files.reduce((sum, file, id) => (this.reached[id] === undefined ? sum : sum + file.file.size), 0);
  }

  /** The run read the bytes `start` to `end` of the file `id` of its list (a file that the run made has a number after them). */
  took(id: number, start: number, end: number): void {
    const reached = this.reached[id];
    if (reached === undefined || start > reached || end <= reached) return;
    this.reached[id] = end;
    this.read += end - reached;
    if (this.read < this.next) return;
    const percent = this.read >= this.total ? 100 : Math.min(99, Math.floor((100 * this.read) / this.total));
    this.next = percent === 100 ? Infinity : ((percent + 1) * this.total) / 100;
    this.tell(percent);
  }
}
