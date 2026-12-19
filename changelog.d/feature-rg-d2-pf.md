- `blastn`, `tblastn` and `tblastx` with `-db`: a nucleotide database sequence whose ambiguity
  runs are stored with decreasing offsets (a damaged database; makeblastdb writes them in order)
  is searched, traced back and reported with the letters NCBI BLAST+ 2.17.0 reads from it: the
  slices fetched after the preliminary stage and the 65,536-base slices read for the reports
  (tabular `sseq`, pairwise, XML, SAM and `blast_formatter` letters) each apply only the runs
  that NCBI's rebuild of that slice applies. Sequences with runs in order are read as before.
- `blastn` and `tblastn` with `-db`: a nucleotide database sequence whose ambiguity data hold
  fewer entries than their count (a damaged database) is searched, aligned and reported as NCBI
  BLAST+ 2.17.0 reads it wherever NCBI's reads end before the last stored entry (the parts fetched
  for the traceback and the 65,536-base parts read for the reports); it was refused at its first
  alignment. Reads that pass the stored entries, where NCBI reads past its data, are still
  refused with the same message.
- `tblastn` with `-db`: the identities of a table or a pairwise report (`-comp_based_stats` 0 to 3,
  `-ungapped`, and PSI-TBLASTN with `-in_pssm`) are counted on the letters that NCBI BLAST+
  2.17.0's data loader reads for a nucleotide sequence of more than 65,536 bases whose ambiguity
  runs are stored with decreasing offsets, as NCBI counts them. They were counted on the letters
  of the whole sequence's rebuild.
- `blastn -ungapped` with `-db` fetches the subject sequence whole, as NCBI does, and no longer
  reads it in the slices of the gapped search: a sequence with decreasing ambiguity runs is aligned
  and reported with the letters of its whole rebuild.
- `blast_formatter` on an archive, and `blastn -outfmt 17`, read a nucleotide database sequence
  whose ambiguity data hold fewer entries than their count as NCBI reads it where the loader's
  slices end before the last stored entry; both were refused.
- `blastn`, `tblastn` and `tblastx` with `-db` and `-parse_seqids`: a sequence that another
  sequence holds under the same Seq-id (a holder) is checked by one rule in the three programs.
  NCBI's data loader reads the holder in slices up to the last aligned base of the subject; LOSAT
  refuses where those slices read past the holder's ambiguity data (also for a table that only
  fetches ahead, such as `blastn -outfmt 6`) and prints elsewhere. A `tblastn` or `tblastx` holder
  is no longer refused whole.
- `blastn`, `tblastn` and `tblastx` with `-db`: on a nucleotide sequence whose ambiguity data hold
  fewer entries than their count, an alignment on the minus strand is refused where NCBI's loader
  reads past the stored entries in the slices at the same distance from the end of the sequence,
  which NCBI's fetch ahead reads in place of the aligned ones and a report that reads the aligned
  letters reads as well; LOSAT printed those results. A `tblastn` table whose fields count
  identities (the default fields) reads the aligned letters, as NCBI's does.
- `tblastn` with `-db` and `-parse_seqids`: a holder whose letters NCBI's loader cannot read to the
  end is compared with the subject on the letters that the loader reads before its read past the
  data. One with the same letters there is printed as NCBI prints it; one with other letters gets
  the holder-identities refusal that an undamaged database gets, and a pairwise report counts its
  identities on the holder's own letters.
