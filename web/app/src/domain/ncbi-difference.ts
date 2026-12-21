import type { ProgramId } from 'losat/domain';

/**
 * The approved difference from NCBI BLAST+ (AGENTS.md, its approved exceptions) that applies to the options of a search,
 * in the words of its Run details: local subjects searched with a non-default subject genetic code (TBLASTN
 * `PD-TLOSAN-LOCAL-GENCODE-32`, TBLASTX). Undefined for every other search, a search of a database (`-db`) included.
 */
export function approvedDifference(program: ProgramId, argv: readonly string[]): string | undefined {
  if (program !== 'tblastn' && program !== 'tblastx') return undefined;
  if (argv.some((word) => word === '-db' || word.startsWith('-db='))) return undefined;
  const at = argv.lastIndexOf('-db_gencode');
  const code = at >= 0 ? argv[at + 1]?.trim() : undefined;
  if (code === undefined || code === '1') return undefined;
  const decision = program === 'tblastn' ? ' (PD-TLOSAN-LOCAL-GENCODE-32)' : '';
  return (
    `Approved exception${decision}: LOSAT translates the local subjects with -db_gencode ${code}. NCBI BLAST+ ` +
    'treats -db_gencode differently for local -subject sequences, so its results can differ for this genetic code.'
  );
}
