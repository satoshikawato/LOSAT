- tblastx, and the searches that share its protein word scan, ungapped extension or ungapped
  re-scoring (blastp, psiblast and deltablast with `-window_size 0`, blastx `-subject` with
  lower-case letters, tblastn's one-word chunks and its re-scoring): preventive, with no change to
  any output. These steps now check the ranges, offsets and lookup tables they read and stop with
  an error instead of reading memory outside them, and the re-scoring scores a letter code outside
  the protein alphabet as X on every CPU, as its portable form already did. No query, subject or
  database gives them such a code or range.
