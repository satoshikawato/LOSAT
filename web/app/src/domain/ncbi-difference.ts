import type { ProgramId } from 'losat/domain';
import { argvParts, inputsRenamedIn, namesDiffer, optionValue, shellWord, twoFilesOfOneName, type CommandInputs } from './argv';

/**
 * Whether NCBI BLAST+ refuses the argv of a search that LOSAT runs, so that no command of BLAST+ can be shown for it: the
 * genetic code 32 of TBLASTN's -db_gencode, the one value that LOSAT adds to BLAST+'s options (`PD-TLOSAN-LOCAL-GENCODE-32`,
 * GENETIC_CODE_32 of LOSAT/build/ncbi_args.rs), with `-subject` and with `-db`.
 */
export function refusedByNcbi(program: ProgramId, argv: readonly string[]): boolean {
  return program === 'tblastn' && Number(optionValue(argv, '-db_gencode')) === 32;
}

/** A file that a shown command reads under a name of its own (`inputsRenamedIn`), and which commands do. */
interface NamedFile {
  readonly role: 'query' | 'subject';
  readonly name: string;
  readonly to: string;
  /** Decompressed for BLAST+ (a compressed input), or copied. */
  readonly decompress: boolean;
  readonly commands: Set<'losat' | 'ncbi'>;
  /** The same file is the query and the subject. */
  twice: boolean;
}

/**
 * What Run details say under LOSAT's and BLAST+'s commands of a search (`commandWords`, `ncbiCommandWords`), and the Outputs
 * under LOSAT's alone (`ncbi` undefined), where a command reads a file under a name of its own (`renamedInputs`): which file
 * to decompress, or to copy, to which name, and why; undefined where none does. Read from the commands as shown. A file
 * that is both query and subject is named once; where two files of the search have one name, the role says which. A copy
 * that one of two commands needs says which. Each file name is written as the commands write it (`shellWord`): in quotes
 * where a shell needs them, so that the note and the command name a file alike and a space at a name's end is seen.
 */
export function commandInputsNote(argv: readonly string[], inputs: CommandInputs, losat: readonly string[], ncbi?: readonly string[]): string | undefined {
  const all: NamedFile[] = [];
  const add = (command: 'losat' | 'ncbi', words: readonly string[]) => {
    for (const { role, name, to } of inputsRenamedIn(argv, words)) {
      const decompress = command === 'ncbi' && inputs[role]?.plainName !== undefined;
      const same = all.find((other) => other.name === name && other.to === to && other.decompress === decompress);
      if (same === undefined) {
        all.push({ role, name, to, decompress, commands: new Set([command]), twice: false });
      } else {
        same.commands.add(command);
        same.twice ||= same.role !== role;
      }
    }
  };
  add('losat', losat);
  if (ncbi !== undefined) add('ncbi', ncbi);
  const shown = ncbi === undefined ? 1 : 2;
  const decompressed = all.filter((file) => file.decompress);
  const said = (file: NamedFile) => {
    const which = decompressed.some((other) => other !== file && other.name === file.name) ? `the ${file.role} ` : '';
    return `${which}${shellWord(file.name)} to ${shellWord(file.to)}`;
  };
  const sentences = decompressed.length === 0 ? [] : [`NCBI BLAST+ does not read compressed files: decompress ${decompressed.map(said).join(' and ')} first.`];
  const twoFiles = twoFilesOfOneName(argv, inputs);
  for (const file of all.filter((other) => !other.decompress)) {
    const [name, to] = [shellWord(file.name), shellWord(file.to)];
    const inAll = file.commands.size === shown;
    const whose = file.commands.has('losat') ? 'the losat command' : "NCBI BLAST+'s command";
    if (file.role === 'subject' && twoFiles) {
      const parts = argvParts(argv);
      const [query, subject] = [parts.query![1], parts.subject![1]];
      // Names that are one only where case is ignored (`X.fa`, `x.fa`; `ß.fa`, `ss.fa`: Unicode's caseless match), or once
      // the dots and spaces at their end are dropped (`x.fa`, `x.fa.`), are said, with what makes them one (REV-NCBICMD6 F1).
      // Windows is named for the dropping alone, never as taking the two for one name: NTFS maps case one character to one
      // and keeps Unicode's two forms of a letter apart, so `ß.fa ` and `SS.fa`, `café.fa` and `cafe\u0301.fa.` are two
      // files there (REV-NCBICMD7 N1).
      const { inCase, atEnd } = namesDiffer(query, subject);
      const where = [inCase ? 'case is ignored' : '', atEnd ? 'the dots and spaces at the end of a name are dropped, as Windows drops them' : ''].filter((part) => part !== '').join(' and ');
      const names = where === '' ? 'The query and the subject are two files of one name' : `The query ${shellWord(query)} and the subject ${shellWord(subject)} are two files of one name where ${where}`;
      sentences.push(`${names}: copy the subject ${name} to ${to} ${inAll ? 'first' : `for ${whose}`}.`);
    } else {
      // "a file named results", "the query file results": not the results of a search (REV-NCBICMD3 N2).
      const writes = inAll ? (shown === 2 ? 'Both commands write' : 'The command writes') : `${whose === 'the losat command' ? 'The losat command' : whose} writes`;
      sentences.push(`${writes} a file named ${name}: copy the ${file.twice ? '' : `${roleWord(argv, file.role)} `}file ${name} to ${to} first.`);
    }
  }
  return sentences.length === 0 ? undefined : sentences.join(' ');
}

/** What the note calls the input of `role`: the query, the subject, or the query's option (`-in_pssm`). */
function roleWord(argv: readonly string[], role: 'query' | 'subject'): string {
  const flag = argvParts(argv).query?.[0] ?? '-query';
  return role === 'query' && flag !== '-query' ? flag : role;
}

/**
 * What Run details say of one approved difference from NCBI BLAST+ (AGENTS.md, its approved exceptions): local subjects
 * searched with a non-default subject genetic code (TBLASTN `PD-TLOSAN-LOCAL-GENCODE-32`, TBLASTX), and a genetic code that
 * BLAST+ refuses (`refusedByNcbi`), with a search strategy file too: it refuses the words before it reads the file. Undefined
 * for every other search, a search of a database (`-db`) included, and one with a search strategy file, whose genetic code
 * the argv does not say (its `-db_gencode` is not used). The other approved differences that a search can meet
 * (docs/manual/src/differences.md) are not said here.
 */
export function approvedDifference(program: ProgramId, argv: readonly string[]): string | undefined {
  if (program !== 'tblastn' && program !== 'tblastx') return undefined;
  if (refusedByNcbi(program, argv)) {
    return (
      'Approved exception (PD-TLOSAN-LOCAL-GENCODE-32): LOSAT accepts -db_gencode 32 in TBLASTN. NCBI BLAST+ refuses this ' +
      'genetic code, so it has no command for this search.'
    );
  }
  if (optionValue(argv, '-db') !== undefined || optionValue(argv, '-import_search_strategy') !== undefined) return undefined;
  const code = optionValue(argv, '-db_gencode')?.trim();
  if (code === undefined || code === '1') return undefined;
  const decision = program === 'tblastn' ? ' (PD-TLOSAN-LOCAL-GENCODE-32)' : '';
  return (
    `Approved exception${decision}: LOSAT translates the local subjects with -db_gencode ${code}. NCBI BLAST+ ` +
    'treats -db_gencode differently for local -subject sequences, so its results can differ for this genetic code.'
  );
}
