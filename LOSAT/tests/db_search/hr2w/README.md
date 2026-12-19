# psiblast: a holder's blob that a round registers again (line DBID hr2w)

Rows `db.hr2.ps.w2.*` of `../../db_search_manifest/psiblast.hr2.tsv` run `psiblast -num_iterations 2` with
`PRE_FETCH_SEQS_LIMIT=1` and the query `qy4.fa` (four queries) on `-db "tests/db_search/hr2w/xz2pP
tests/db_search/hr2w/xh2pP tests/db_search/hr2w/xy2pP tests/db_search/multidb/pP tests/db_search/multidb/pU"`.

- `xz2pP`: `gi|8199|ref|XP_819999.1|`, its own record (Z).
- `xh2pP`: H, `gi|8101|ref|XP_810001.1|` with `ref|NP_100001.1|` (pP's second sequence) on its second line and
  `gi|8199|ref|XP_819999.1|` on its third.
- `xy2pP`: Y, `gi|8201|ref|XP_820001.1|` with `gi|8199|ref|XP_819999.1|` on its second line.

The first query loads H, the second Y (gi|8199's handle in the BLAST database data loader's `m_Ids` -> Y). The third
query's first round loads `ref|NP_100001.1|`, which `m_Ids` holds for H: H's new blob by that id registers its lines
again (gi|8199 -> H) before the round loads gi|8199, which gives H. Its second round finds gi|8199 in the query's
scope: H's letters again (NCBI 2.17.0; LOSAT wrote Y's before line DBID hr2w).

Built with NCBI BLAST+ 2.17.0 in this directory (the `.fa` files are the sources; the separators of the definition
lines are the byte 0x01):

    makeblastdb -in xz2pP.fa -dbtype prot -parse_seqids -out xz2pP
    makeblastdb -in xh2pP.fa -dbtype prot -parse_seqids -out xh2pP
    makeblastdb -in xy2pP.fa -dbtype prot -parse_seqids -out xy2pP

From line DBID hr-3 review 1 (`R/ad39/hr3/review1/db`, 2026-11-28).
