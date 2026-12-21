// Written by scripts/small-example-digests.mjs from the output of NCBI BLAST+ 2.17.0. Do not edit: a difference between
// LOSAT and this table is a difference between LOSAT and NCBI BLAST+.
import type { ProgramId } from 'losat/domain';

/** The -outfmt 6 output of NCBI BLAST+ 2.17.0 for the small example of each mode, with no option set. */
export const SMALL_EXAMPLE_DIGESTS = {
  blastn: { lines: 5, sha256: '80cbabab7d923171b072391ab989f6e39f5830cecc72ccfaf09eb8e6c80d0fe1' },
  blastp: { lines: 8, sha256: '03e00a3aa82669e9b025e901924b218d2d1dbf3b4744ab5a15c8c01b3b72031b' },
  blastx: { lines: 10, sha256: '033879d9131872857f77b0588d8907e5add6993edc16a58e1c5642c6e02ec4b7' },
  psiblast: { lines: 8, sha256: '03e00a3aa82669e9b025e901924b218d2d1dbf3b4744ab5a15c8c01b3b72031b' },
  tblastn: { lines: 4, sha256: '5d2ff3b7227f07f7ecad4b4c480371f79d0b4689c1c2a441ca9fb5e1662645c5' },
  tblastx: { lines: 40, sha256: '02151c996271cb3d3a45bfe9f61fc4ef335a4aabae3a3be159c1a65f38f44c4a' },
} as const satisfies Record<ProgramId, { readonly lines: number; readonly sha256: string }>;
