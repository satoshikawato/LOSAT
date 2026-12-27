- With `-parse_deflines`, `blastx`, `rpstblastn`, `tblastn` and `tblastx` now write the pairwise
  report (`-outfmt 0`, also with `-html` or `-show_gis`) and the query-anchored formats (`-outfmt 1`
  to `4`) as NCBI BLAST+ 2.17.0 writes them where a database sequence has the id of a query of the
  same batch, or an id that NCBI BLAST+ takes for it; LOSAT refused these runs. The description line
  and the `>` heading show the query's ids and title, `Length=` the query's length, and the
  alignment rows the query's letters in the query's molecule for the program, whatever molecule its
  accession names: nucleotides in `blastx`, `rpstblastn` and `tblastx`, protein letters in
  `tblastn`. A hit that shows such a sequence together with another one whose id matches it is
  refused where NCBI BLAST+ crashes on it, or where its choice between the sequences is not fixed. `blast_formatter` now also writes a `tblastn` archive whose query location names a
  nucleotide database sequence in NCBI's bytes (`-outfmt 1` to `4`). Where NCBI cannot read the found
  query for an alignment, the line `Sequence with id ... no longer exists in database...alignment
  skipped` now names the Seq-align id of the database sequence in every program, as NCBI does. Kept
  as before: the tables and other formats of `rpstblastn` for such a query, a generated id
  (`Query_N`), a database sequence whose lookup by its id fails (such as a text tag on `gnl|PIG|`)
  in `blastx`, `rpstblastn` and `tblastn`, BLAST XML and JSON, such a query's title of punctuation alone in `blastx` and
  `rpstblastn` (NCBI BLAST+ 2.17.0 crashes there), and the `blast_formatter` `blastx` archive
  whose nucleotide query location names a protein database sequence where an alignment row ends
  past that sequence.
  Where NCBI itself stops with an error (exit status 255), LOSAT writes NCBI's report up to the
  description table and then NCBI's error: `tblastx` for a query found with an own or weak id and aligned
  after another database sequence in the query's section (`Infinite loop detected`), `tblastn` for a protein query whose id is a
  RefSeq nucleotide accession (`Start iterator already exists for seq2`), and `blastx` for an
  alignment on a minus frame of the query found in its own report (the same message).
- With `-parse_deflines`, two `-subject` records that NCBI BLAST+ finds as the same query (such as
  `gi|123` and `ref|NP_000001.1|` for a query with both ids) are now one sequence in `-outfmt 1`
  to `4` of `blastp`, `psiblast`, `deltablast` and `blastn`, as in NCBI BLAST+ 2.17.0: their
  alignments are listed together after the first one's, each on its own row. Where NCBI BLAST+
  aborts on the merge of such a sequence's alignments, `blastp`, `psiblast` and `blastn` now refuse
  the run after the report's opening lines, before the query's report (before, they wrote rows that
  NCBI BLAST+ does not write).
- With `-parse_deflines` and `-query_loc`, `-outfmt 0` to `4` of `blastx`, `tblastn`, `tblastx` and
  `rpstblastn` now give a description line the title of a query record that the range skips (one
  that ends before the range starts) where NCBI BLAST+ 2.17.0 does; LOSAT refused these runs.
- With `-parse_deflines`, where a query file repeats a Seq-id in one batch and the database holds
  that id, `-outfmt 1` to `4` of `blastx`, `rpstblastn`, `tblastn` and `tblastx` now write the
  sections of both queries as NCBI BLAST+ 2.17.0 writes them.
