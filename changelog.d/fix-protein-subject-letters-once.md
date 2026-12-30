- blastp, psiblast and deltablast with `-subject` hold the letters of the subject set once: each
  record is coded for the search as it is read, and the reports, the PSSM, the archive (outfmt 11)
  and the search strategy read those codes. Before, the text of every record stayed in memory beside
  its codes for the whole search, so a run now takes about one byte less for each letter of the
  subject file; deltablast, which copied the codes of the whole set for each query of a batch, takes
  less for each query as well, and psiblast no longer codes the set again in every round. With
  `-subject_loc` and any of `-lcase_masking`, `-outfmt 11` and `-export_search_strategy` the whole
  records stay in memory as before, since the reports need them. The output does not change. In the
  library the caller's records stay as they are and are coded once a search.
- TBLASTN no longer makes a copy of the text of each query batch for its search.
- The reports of a `-subject` search read the subjects' titles where the records hold them. blastp,
  psiblast and deltablast copied every title of the subject set for each search, and blastn,
  tblastn and tblastx for the pairwise formats (outfmt 0 to 4); these copies are gone.
