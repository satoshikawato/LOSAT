import type { ProgramId } from 'losat/domain';
import { optionValue } from './argv';

/**
 * What Run details say of one approved difference from NCBI BLAST+ (AGENTS.md, its approved exceptions): local subjects
 * searched with a non-default subject genetic code (TBLASTN `PD-TLOSAN-LOCAL-GENCODE-32`, TBLASTX). Undefined for every
 * other search, a search of a database (`-db`) included, and for a search with a search strategy file, whose genetic code the
 * argv does not say (its `-db_gencode` is not used). The other approved differences that a search can meet
 * (docs/manual/src/differences.md) are not said here.
 */
export function approvedDifference(program: ProgramId, argv: readonly string[]): string | undefined {
  if (program !== 'tblastn' && program !== 'tblastx') return undefined;
  if (optionValue(argv, '-db') !== undefined || optionValue(argv, '-import_search_strategy') !== undefined) return undefined;
  const code = optionValue(argv, '-db_gencode')?.trim();
  if (code === undefined || code === '1') return undefined;
  const decision = program === 'tblastn' ? ' (PD-TLOSAN-LOCAL-GENCODE-32)' : '';
  return (
    `Approved exception${decision}: LOSAT translates the local subjects with -db_gencode ${code}. NCBI BLAST+ ` +
    'treats -db_gencode differently for local -subject sequences, so its results can differ for this genetic code.'
  );
}
