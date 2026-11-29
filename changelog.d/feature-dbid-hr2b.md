- In the pairwise reports (`-outfmt` 0 to 4) of a `-db` search, a subject for which NCBI BLAST+ gives another database
  sequence (the holder) is now written with NCBI BLAST+'s record of the holder instead of LOSAT's refusal, in BLASTP,
  psiblast, BLASTN (every task), BLASTX, TBLASTN and TBLASTX: the description line writes the title of the holder's
  definition line that NCBI BLAST+'s second lookup by the display id gives, and the alignment the holder's ids, title
  and letters with the subject's coordinates and scores. TBLASTN's pairwise reports count the identities on the
  holder's letters where they differ from the subject's, and a subject whose lookup fails at its description line
  before its alignment finds the holder (the prefetch off) is written as NCBI BLAST+ writes it: its id and `Unknown`
  in the description line, the holder's record in the alignment. LOSAT still refuses, naming the holder, a
  description line or rows of outfmt 1 to 4 whose Bioseq LOSAT does not know.
- TBLASTX writes a subject whose holder only an earlier query batch reported (a run of several query batches) with the
  holder's record and letters, as NCBI BLAST+ does; LOSAT stopped with an internal error that the sequence was not
  read, after part of the output.
- In `-outfmt` 1 to 4 of a `-db` search, the copies of one record that two databases hold (the same definition lines
  and letters) are now written as NCBI BLAST+ writes them: one sequence whose rows follow each other, also where a hit
  of another sequence with the same score sorts between the copies (LOSAT wrote that hit's row between them), and
  where `-num_alignments` leaves out the copy that a prefetched batch loads first.
