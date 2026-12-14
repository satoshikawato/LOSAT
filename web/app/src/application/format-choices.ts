// The formats of a run that the Outputs and "Download All" offer (WUX-3 design §5.4): those that the run kept, served as
// written, and, for a run that keeps its archive, every format of its program by BLAST+'s names (`programFormats`), the
// others made from the archive by blast_formatter (`Coordinator.format`).
import { CUSTOM_OUTPUT, type RunOutput } from 'losat/domain';
import { customOutfmt, formatLabel, outfmtOf, ownRunOutput, programFormats, storedOutputOf } from '../domain/output-format';
import type { RunView } from './coordinator';
import { archiveOf, keptOutputs } from './run-kept';

/** A format offered: its -outfmt value, its name (`formatLabel`), and the key of its choice (`own` for the run's own -outfmt value that adds an output, else the number). */
export interface FormatChoice {
  readonly key: string;
  readonly value: string;
  readonly label: string;
  /** The run's own -outfmt value (the argv's, or 0 where it gives none). */
  readonly own: boolean;
}

/** The choice of an output that a run kept (`keptOutputs`). */
function keptChoice(run: RunView, output: RunOutput): FormatChoice {
  const value = outfmtOf(run.snapshot.argv, output);
  return { key: output === CUSTOM_OUTPUT ? 'own' : value, value, label: formatLabel(value), own: output === CUSTOM_OUTPUT || output === ownRunOutput(run.snapshot.argv) };
}

/**
 * The formats of a run, the run's own -outfmt value first: for a run that keeps its archive (`archiveOf`, a lost one
 * included: its formats say why they cannot be made), every format of its program, the own value in place of the number
 * that it is (an own `5` is not offered twice, nor a `6` for an own `6 foo` once the names of the engine's columns are
 * read, `fields`: `storedOutputOf`); for any other run (a failed run, or a run whose engine wrote no archive: line WUX's
 * D-33-1, 2026-12-09) the outputs that it kept.
 */
export function formatChoices(run: RunView, fields?: ReadonlySet<string>): readonly FormatChoice[] {
  if (archiveOf(run) === undefined) {
    const kept = keptOutputs(run).map((output) => keptChoice(run, output));
    return [...kept.filter((choice) => choice.own), ...kept.filter((choice) => !choice.own)];
  }
  const argv = run.snapshot.argv;
  const custom = customOutfmt(argv);
  const own = ownRunOutput(argv);
  const numbers = programFormats(run.snapshot.program)
    .filter((number) => custom === undefined || storedOutputOf(argv, String(number), fields) !== CUSTOM_OUTPUT)
    .map((number): FormatChoice => ({ key: String(number), value: String(number), label: formatLabel(String(number)), own: custom === undefined && number === own }));
  const first = custom === undefined ? numbers.filter((choice) => choice.own) : [keptChoice(run, CUSTOM_OUTPUT)];
  return [...first, ...numbers.filter((choice) => !choice.own)];
}

/**
 * The formats of a run in "Download All" (WUX-3 design §5.4; `formatChoices`), as dev listed its formats: by number, the
 * run's own value where it is a number alone (`-outfmt 5`), and the own value with words (`6 qseqid`, `17 SQ`) last.
 */
export function downloadFormats(run: RunView, fields?: ReadonlySet<string>): readonly FormatChoice[] {
  const plain = (choice: FormatChoice) => /^\+?\d+$/.test(choice.value);
  const choices = formatChoices(run, fields);
  const numbers = choices.filter(plain).sort((a, b) => Number(a.value) - Number(b.value));
  return [...numbers, ...choices.filter((choice) => !plain(choice))];
}
