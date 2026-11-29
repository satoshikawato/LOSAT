- `-db` searches where NCBI BLAST+ gives another database sequence (the holder) for a reported subject's Seq-id (its
  data loader or its scope holds a sequence loaded before under that id, or matches it weakly, or its lookup or its
  prefetch resolves it to that sequence first, as where the holder's database comes first in NCBI BLAST+'s order of the
  `-db` list, which sorts the volumes by name) now write NCBI BLAST+'s record of the holder instead of LOSAT's refusal in the tabular
  formats (`-outfmt` 6, 7, 10 and 20), BLAST XML (5), BLAST XML2 and JSON (13 to 16) and the organism report (18) of
  BLASTP, psiblast, BLASTN (every task), BLASTX, TBLASTN and TBLASTX: the ids and title of the holder's definition line
  that NCBI BLAST+ loaded it by, its other definition lines, tax ids and length, and its letters, with the subject's
  alignment coordinates and scores (the library's records of such a subject, pylosat's `subject_id` and
  `subject_length`, give the holder's id and length too, as the tables do). For example, after a first query's report that shows `gi|5001|ref|NP_100001.1|`, a
  second query's hit on another database's `ref|NP_100001.1|` is written with the first sequence's names, as NCBI BLAST+
  writes it. LOSAT still refuses, naming the holder, where it does not write that record as NCBI BLAST+ does: the
  pairwise reports (outfmt 0 to 4) and outfmt 17, a holder of another length in TBLASTN and TBLASTX (a shorter holder's
  rows end in gaps in BLASTP, BLASTN and BLASTX, as NCBI BLAST+ writes them), a holder of other letters in a TBLASTN
  table that prints identities without the aligned letters, a table whose only field of the subject is `slen` where a
  query batch's prefetch is off, a subject whose loads give it in one place and itself or a failing lookup in
  another, a positive id list, a header with a
  UTF8String, taxonomy database texts at a lookup of the subject's or the holder's tax ids, a holder whose Seq-id is a
  `-parse_deflines` query's or a generated query id (`lcl|Query_N` of a query read without `-parse_deflines`), a holder whose lines do not hold the subject's id or hold it only as an id of another type
  of the same accession, and an id that differs from the holder's in letter case only. Where the subject's own Seq-id
  is a query's in every query batch that reports it (a `-parse_deflines` id, or the generated id `lcl|Query_N` of a
  query read without `-parse_deflines`), BLASTP, BLASTN, TBLASTN and TBLASTX (BLASTX for a `-parse_deflines` id) write that query's record
  for it, as NCBI BLAST+ does, without refusing it for what the subject's own lookup finds (psiblast's next PSSM reads that query's letters for it); where only some query
  batches' generated ids find it (NCBI BLAST+ writes the query's record in those batches and the holder's in the
  others), LOSAT writes the holder's record where every report writes the two alike (such as BLASTN's default tables)
  and refuses it where a report writes a value that differs between them.
