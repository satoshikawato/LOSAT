# A holder that no report names: the description line's second lookup (line DBID hr2dl)

Rows `db.hr2.dl.*` of `../../db_search_manifest/{blastp,psiblast,blastn,blastx,tblastn,tblastx}.hr2.tsv` search
`-db "tests/db_search/hr2dl/dlpA tests/db_search/hr2dl/dlpB tests/db_search/hr2dl/dlpC"` (proteins; the
nucleotide programs use `dlnA dlnB dlnC`) with `qxh.faa` / `qxh.fna` (queries qX, qH) or `qhx.faa` (qH, qX).

- `dlpA` / `dlnA`: Y, `gi|9101|ref|YA_000001.1|` "Y protein", its second line `gi|9001|ref|XX_000001.1|` "X copy in Y".
- `dlpB` / `dlnB`: H, `gi|9201|ref|HB_000001.1|` "H protein", its second line `gi|9001|ref|XX_000001.1|` "X copy in H".
- `dlpC` / `dlnC`: X, `gi|9001|ref|XX_000001.1|` "X protein", the sequence the reports show.

The Seq-align id gi|9001 of X's hit gives Y's record (the first database whose lines hold gi|9001), which no report
names as a hit; the description line looks its title up again by its display id `ref|XX_000001.1|` and NCBI
BLAST+ 2.17.0 writes the title of the line that loaded Y's Bioseq ("X copy in Y"; in psiblast's second round
"X copy in H"). LOSAT refused these runs before line DBID hr2dl.

Built with NCBI BLAST+ 2.17.0 in this directory (the `.fa` files are the sources; the separators of the definition
lines are the byte 0x01):

    makeblastdb -in dlpA.fa -dbtype prot -parse_seqids -out dlpA     (likewise B, C)
    makeblastdb -in dlnA.fa -dbtype nucl -parse_seqids -out dlnA     (likewise B, C)

From `R/ad51/hr2dl/probe` (gen.py, 2026-11-30).
