- `-subject` with `-parse_deflines`: LOSAT no longer writes another title or record than NCBI BLAST+ 2.17.0, with exit
  status 0, in two cases where queries and a subject sequence share an accession:
  - `blastp`, `psiblast`, `deltablast` and `blastn` with `-query_loc`: the list of matches of the pairwise report
    (`-outfmt 0`) now names the same record as NCBI BLAST+ where a query that the range leaves out (one that ends
    before it) has the accession of a subject sequence that is given with a GI number, such as
    `gi|990001|gb|KCW91004|`, and is read in the same batch as the first searched query. LOSAT wrote the title of a
    searched query there, where that query has the accession too, for example with a version (`gb|KCW91004.1|`), or
    stopped with an error. It still stops where several searched queries have the accession, and in `blastn` where a
    later batch would give another record than an earlier one. `blastp`, `psiblast` and `deltablast` do there what
    NCBI BLAST+ does: the first description line that the run writes for the subject settles its title, and a list
    that leaves the subject out (`-num_descriptions`) settles nothing. From the second round of `psiblast` and
    `deltablast` on, the list holds the subjects of the first `-num_descriptions` alignments (at least one), not that
    many subjects. They stop only where LOSAT cannot tell beforehand whether the line is written: with PHI-BLAST, and
    in a library or LOSAT Web call whose output formats do not write the same lines. `psiblast`, and `deltablast` with
    two iterations, still stop with the error in some query orders.
  - Queries that fill more than one query batch (outside `tblastn` and `tblastx`, which show each hit as the sequence
    that was hit): where a subject record has the id of a query without its version
    (subject `gb|KCW91004|`, query `gb|KCW91004.1|`) and a query of a later batch has the subject's own id, NCBI BLAST+
    shows the first of the two queries in the subject's place. LOSAT showed the subject itself there; it now stops
    with the error that names the sequence (exit status 1). `blastn` writes the tables of the query
    batches before the later query first, as NCBI BLAST+ does; `blastp`, `psiblast` and `deltablast` stop before the
    first of the two queries' batch. A
    subject record that is found as several queries, none of them of the first batch, is refused at the first one's
    batch too where those queries have its own id. Where they have the id with a version, only a report that names the
    subject by that id refuses it. LOSAT also refuses a few such runs where NCBI BLAST+ shows the subject itself, as
    where the versioned query is not of the first batch.
