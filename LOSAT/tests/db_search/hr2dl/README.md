# A holder that no report names: the description line's second lookup (line DBID hr2dl)

Rows `db.hr2.dl.*` of `../../db_search_manifest/{blastp,psiblast,blastn,blastx,tblastx}.hr2.tsv` and `tblastn.tsv` search
`-db "tests/db_search/hr2dl/dlpA tests/db_search/hr2dl/dlpB tests/db_search/hr2dl/dlpC"` (proteins; the
nucleotide programs use `dlnA dlnB dlnC`) with `qxh.faa` / `qxh.fna` (queries qX, qH) or `qhx.faa` (qH, qX).

- `dlpA` / `dlnA`: Y, `gi|9101|ref|YA_000001.1|` "Y protein", its second line `gi|9001|ref|XX_000001.1|` "X copy in Y".
- `dlpB` / `dlnB`: H, `gi|9201|ref|HB_000001.1|` "H protein", its second line `gi|9001|ref|XX_000001.1|` "X copy in H".
- `dlpC` / `dlnC`: X, `gi|9001|ref|XX_000001.1|` "X protein", the sequence the reports show.

The Seq-align id gi|9001 of X's hit gives Y's record (the first database whose lines hold gi|9001), which no report
names as a hit; the description line looks its title up again by its display id `ref|XX_000001.1|` and NCBI
BLAST+ 2.17.0 writes the title of the line that loaded Y's Bioseq ("X copy in Y"; in psiblast's second round
"X copy in H"). LOSAT refused these runs before line DBID hr2dl.

- `dlpAq` / `dlnAq`: Y as `dlpA` / `dlnA`, its second line `gi|9001|ref|XX_000009.1|` "X copy in Y" (the holder's line
  has another display id than X's own `ref|XX_000001.1|`).
- Queries under `-parse_deflines` (review B1 and N1 of hr2dl): `qz.faa` / `qz.fna` `>ref|XX_000009.1| qZ` (X's letters;
  the holder line's display id: NCBI writes the query's title on X's line, LOSAT refuses it, rows `*.qz.*.reject`),
  `qzy.faa` (qZ and qY: the holder a hit too), `qz2.faa` / `qz2.fna` `>ref|XX_000001.1| qZ` (X's own display id only: NCBI writes
  "X copy in Y", rows `*.qz2.*` of all six programs). `qxy.faa` (qX and qY, without `-parse_deflines`): the holder is a hit and outfmt 1
  and 3 write its letters in qX's query-anchored section (rows `db.hr2.dl.bp.xy.*`).

Built with NCBI BLAST+ 2.17.0 in this directory (the `.fa` files are the sources; the separators of the definition
lines are the byte 0x01):

    makeblastdb -in dlpA.fa -dbtype prot -parse_seqids -out dlpA     (likewise B, C, Aq)
    makeblastdb -in dlnA.fa -dbtype nucl -parse_seqids -out dlnA     (likewise B, C, Aq)

From `R/ad51/hr2dl/probe` (gen.py, 2026-11-30); `Aq` and the `qz*`, `qxy` queries from the probes of review 1 of
hr2dl (2026-11-30).
