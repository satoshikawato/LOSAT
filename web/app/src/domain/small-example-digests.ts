// Written by scripts/small-example-digests.mjs from the output of NCBI BLAST+ 2.17.0. Do not edit: a difference between
// LOSAT and this table is a difference between LOSAT and NCBI BLAST+. In outfmt 0 and 7, LOSAT writes its own version in the
// line that names the program (LOSAT/core/src/wording.rs), where these outputs have NCBI's.
import type { OutputFormat, ProgramId } from 'losat/domain';

/** The release of NCBI BLAST+ that made the outputs (`NCBI BLAST+ 2.17.0`); their first lines write it with a `+` after it. */
export const NCBI_BLAST_VERSION = '2.17.0';

/** The outputs of NCBI BLAST+ for the small example of each mode with no option set: their SHA-256, and the lines of outfmt 6. */
export const SMALL_EXAMPLE_DIGESTS = {
  blastn: {
    lines: 5,
    sha256: {
      0: '6859332a8557d3dbc853129a76cd40c00c5a150bfd966a2de14849b4fd844b05',
      6: '80cbabab7d923171b072391ab989f6e39f5830cecc72ccfaf09eb8e6c80d0fe1',
      7: '64ea63fcef9de58f423705ea4c701a160e3b74bb496cdedbf0de0ede5ee00f89',
    },
  },
  blastp: {
    lines: 8,
    sha256: {
      0: '4cf419397c20be8864d075dc80565d738a3b69f7e74a64b52ad3ce4375b950cd',
      6: '03e00a3aa82669e9b025e901924b218d2d1dbf3b4744ab5a15c8c01b3b72031b',
      7: '933c1153b265370c57302acdbb72fb7febbc7dcb9744dc0c8bbb123effac3f4d',
    },
  },
  blastx: {
    lines: 10,
    sha256: {
      0: '7a3e14972a08732eb656408176508026f89fc86a0b8a28de344a943186112fe7',
      6: '033879d9131872857f77b0588d8907e5add6993edc16a58e1c5642c6e02ec4b7',
      7: '681ff91a7da5ae3095f8b9ff85c35bc70d11a53f934b82b2d41d879ffea59d13',
    },
  },
  psiblast: {
    lines: 8,
    sha256: {
      0: 'd1eb862476c08175368cd1b2da690fecbadce6a33673219a28f62ecb8854d56e',
      6: '03e00a3aa82669e9b025e901924b218d2d1dbf3b4744ab5a15c8c01b3b72031b',
      7: 'daa69cf60f0053dc36528ba2b2e8391c6d3e89c48051fb2a118e625173bb945b',
    },
  },
  tblastn: {
    lines: 4,
    sha256: {
      0: '20fa7e2aa86babb8367736bcfe1ad4b3a8992540b73fc1876862ff0a0655f107',
      6: '5d2ff3b7227f07f7ecad4b4c480371f79d0b4689c1c2a441ca9fb5e1662645c5',
      7: '03f8e7e578edb108960d2845d549fb4d6cf3f5c4a87d0be9e319f0cee90b7f5a',
    },
  },
  tblastx: {
    lines: 40,
    sha256: {
      0: 'cd1855d7beb25eb8c22c9859893dcf9571a48aa14cac05497999953366afdc37',
      6: '02151c996271cb3d3a45bfe9f61fc4ef335a4aabae3a3be159c1a65f38f44c4a',
      7: 'cff1e1290e7a9e848a158da272b8707bbd9a1259accf97da6253b6427316fc66',
    },
  },
} as const satisfies Record<ProgramId, { readonly lines: number; readonly sha256: Readonly<Record<OutputFormat, string>> }>;
