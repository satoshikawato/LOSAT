- blastp, psiblast and deltablast with `-subject` hold the letters of the subject set once: each
  record is coded for the search as it is read, and the reports, the PSSM, the archive (outfmt 11)
  and the search strategy read those codes. Before, the text of every record stayed in memory beside
  its codes for the whole search, so a run now takes about one byte less for each letter of the
  subject file, and psiblast no longer codes the set again in every round. The output does not
  change. In the library the caller's records stay as they are and are coded once a search.
- TBLASTN no longer makes a copy of each query batch's letters for its search.
