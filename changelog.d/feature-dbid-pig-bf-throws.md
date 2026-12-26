- `blast_formatter` with an archive over a database whose lookup of a subject's id fails on the id itself (such as
  `gnl|PIG|abc` in a database that `makeblastdb -parse_seqids` made, where NCBI BLAST+ 2.17.0 asks the string tag `abc`
  for a number): LOSAT now writes what NCBI BLAST+ writes where it refused such an archive. NCBI BLAST+ warns
  `Error pre-fetching sequence data` where it reads the subjects before the report (not with `PRE_FETCH_SEQS_LIMIT=0`),
  then:
  - `-outfmt` 0 to 4 end with `Invalid input format for BLAST Archive.` (exit status 1) after the description table where
    the first alignment is such a subject's, and with `-html` within that table, before the subject's line. After an
    alignment of another subject, `-outfmt 0` without `-html` writes
    `Sequence with id PIG:abc no longer exists in database...alignment skipped` in its place and goes on (exit status 0);
    `-outfmt` 1 to 4 end in the way given above. With `-num_alignments 0` and without `-html` the report is whole
    (exit status 0).
  - `-outfmt 5` writes the subject's hit as NCBI BLAST+ does; `-outfmt` 15 and 16 leave out the report of each query that
    has such a hit, with NCBI BLAST+'s error text; `-outfmt` 13 and 14 end there with
    `Invalid input format for BLAST Archive.` (exit status 1); `-outfmt 17` writes the records before the first one of such
    a subject, then ends in the same way; `-outfmt 18` writes the report.
  - The tables (`-outfmt` 6, 7, 10) write such a subject's row after another subject's with that subject's ids and zero
    counts, and end with `Invalid input format for BLAST Archive.` (exit status 1) at a row that reads such a subject's
    letters (`sseq`, `btop`, and, but in a BLASTN archive, `pident`), its `slen` without its ids, or, in a translated
    search, its frame in a row that computes the frames (`qframe` and `sframe`), on either strand.

  Other database sequences of the archive are written as before. LOSAT still refuses by name: a table whose first row
  prints such a subject's `sacc` or `saccver` (the default fields), where NCBI BLAST+ ends at a null pointer, or its
  `staxid`, where NCBI BLAST+ prints an uninitialised number; `-show_gis` with `-outfmt` 0 to 4 where the description
  table has such a subject's line, whose GI NCBI BLAST+ never sets; and an archive with other database sequences where
  the order of NCBI BLAST+'s loads around the failed lookup shows: in the texts of the taxonomy database that the loads
  post, in a later lookup that asks the ids of the sequences loaded so far, or in a later object of the archive,
  which it also refuses where its subject has another id of a sequence of which an earlier table, made without reading the
  subjects first (`PRE_FETCH_SEQS_LIMIT`), showed nothing, or its length alone.
