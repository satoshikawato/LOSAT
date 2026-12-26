# blastp: a holder from an earlier batch in another volume than the lookup's record, no taxonomy database (line DBID pcnc)

Rows `db.hr2.bp.f1.*` of `../../db_search_manifest/blastp.hr2.tsv` run `blastp -max_target_seqs 1` with
`BATCH_SIZE=1` and the query `q.faa` (qH, then qX) on `-db "tests/db_search/pcnc/pa tests/db_search/pcnc/pb
tests/db_search/pcnc/pc"`, with no BLASTDB, so no taxonomy database is found.

- `pa`: Y, `gi|9101|ref|YA_000001.1|` with `gi|9001|ref|XX_000001.1|` on its second line.
- `pb`: H, `gi|9201|ref|HB_000001.1|` with `gi|9001|ref|XX_000001.1|` on its second line.
- `pc`: X, `gi|9001|ref|XX_000001.1|`, its own record (the letters of qX).

qH's batch loads H, which registers gi|9001 in the BLAST database data loader's `m_Ids` (-> H). qX's batch reports
X, whose Seq-align id gi|9001 the lookup gives to Y (database sequence 0, LOSAT's prefetch record), while NCBI's
places give H's Bioseq (database sequence 1, another volume): NCBI writes H's record (outfmt 0: `HB_000001.1 H
protein`). No taxonomy database is open, so no load writes a text of one. The holder writer of line DBID pcnc
before its review 1 (F1, 2026-11-30) refused this ("where the taxonomy database writes texts at its lookups").

Rows `db.hr2.bp.f1.big.*` (line RG-X item BP-MANYQ-MEM, 2026-12-22, PR #2201 review 1 F1) run the same case at the
default `BATCH_SIZE` and query block size (no `LOSAT_*`, no `BATCH_SIZE`) with `qbig.faa`: qH and qX of `q.faa` with
seven queries of 9,000 random letters between them (`fill0`-`fill6`, 63,160 letters in all), so that LOSAT searches
them in two blocks of 50,000 letters and qX's batch is in the second: the block of qX must hold the loader's `m_Ids`
of qH's batch in the first block. fill3 and fill6 hit X too (NCBI: `H protein`).

Built with NCBI BLAST+ 2.17.0 in this directory (the `.faa` files are the sources, written by
`R/ad50/pcnc/rv/probe/gen.py`; the separators of the definition lines are the byte 0x01):

    makeblastdb -in pa.faa -dbtype prot -parse_seqids -taxid 9606 -out pa
    makeblastdb -in pb.faa -dbtype prot -parse_seqids -taxid 9606 -out pb
    makeblastdb -in pc.faa -dbtype prot -parse_seqids -taxid 9606 -out pc
