- psiblast with `-num_iterations` of 2 or more (outfmt 0 to 4) and blastx with several query
  batches (`BATCH_SIZE` below the number of queries), on `-db` databases where several sequences
  carry one Seq-id, no longer refuse a later round or batch whose lookup of that Seq-id NCBI BLAST+
  2.17.0 answers with the record an earlier round or batch loaded: LOSAT now writes NCBI's report.
  A later read of such a sequence with several definition lines takes the line of the record that
  lookup gives.
- Where LOSAT cannot know which record such an earlier load gave, a later psiblast round now
  refuses with a named error instead of writing the record it would have guessed.
