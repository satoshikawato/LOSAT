import type { ProgramId } from 'losat/domain';
import { ncbiInputs, optionValue, type CommandInputs, type NcbiInput } from './argv';

/**
 * Whether NCBI BLAST+ refuses the argv of a search that LOSAT runs, so that no command of BLAST+ can be shown for it: the
 * genetic code 32 of TBLASTN's -db_gencode, the one value that LOSAT adds to BLAST+'s options (`PD-TLOSAN-LOCAL-GENCODE-32`,
 * GENETIC_CODE_32 of LOSAT/build/ncbi_args.rs), with `-subject` and with `-db`.
 */
export function refusedByNcbi(program: ProgramId, argv: readonly string[]): boolean {
  return program === 'tblastn' && Number(optionValue(argv, '-db_gencode')) === 32;
}

/**
 * What Run details say under BLAST+'s command of a search that it reads a file of under a name of its own (`ncbiInputs`):
 * which file to decompress, or to copy, to which name; undefined for every other search. A file that is both query and
 * subject is named once; where two files of the search have one name, the role says which.
 */
export function ncbiInputsNote(argv: readonly string[], inputs: CommandInputs): string | undefined {
  const named = ncbiInputs(argv, inputs).filter(
    (input, index, all) => all.findIndex((other) => other.name === input.name && other.to === input.to) === index,
  );
  const said = (input: NcbiInput) => {
    const which = named.some((other) => other !== input && other.name === input.name) ? `the ${input.role} ` : '';
    return `${which}${input.name} to ${input.to}`;
  };
  const decompressed = named.filter((input) => input.decompress).map(said);
  const sentences = decompressed.length === 0 ? [] : [`NCBI BLAST+ does not read compressed files: decompress ${decompressed.join(' and ')} first.`];
  for (const { name, to } of named.filter((input) => !input.decompress)) {
    sentences.push(`The query and the subject are two files of one name: copy the subject ${name} to ${to} first.`);
  }
  return sentences.length === 0 ? undefined : sentences.join(' ');
}

/**
 * What Run details say of one approved difference from NCBI BLAST+ (AGENTS.md, its approved exceptions): local subjects
 * searched with a non-default subject genetic code (TBLASTN `PD-TLOSAN-LOCAL-GENCODE-32`, TBLASTX), and a genetic code that
 * BLAST+ refuses (`refusedByNcbi`). Undefined for every other search, a search of a database (`-db`) included. The other
 * approved differences that a search can meet (docs/manual/src/differences.md) are not said here.
 */
export function approvedDifference(program: ProgramId, argv: readonly string[]): string | undefined {
  if (program !== 'tblastn' && program !== 'tblastx') return undefined;
  if (refusedByNcbi(program, argv)) {
    return (
      'Approved exception (PD-TLOSAN-LOCAL-GENCODE-32): LOSAT accepts -db_gencode 32 in TBLASTN. NCBI BLAST+ refuses this ' +
      'genetic code, so it has no command for this search.'
    );
  }
  if (optionValue(argv, '-db') !== undefined) return undefined;
  const code = optionValue(argv, '-db_gencode')?.trim();
  if (code === undefined || code === '1') return undefined;
  const decision = program === 'tblastn' ? ' (PD-TLOSAN-LOCAL-GENCODE-32)' : '';
  return (
    `Approved exception${decision}: LOSAT translates the local subjects with -db_gencode ${code}. NCBI BLAST+ ` +
    'treats -db_gencode differently for local -subject sequences, so its results can differ for this genetic code.'
  );
}
