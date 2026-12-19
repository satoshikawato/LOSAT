- Refusal messages for punctuation-only titles in `blastp`, `blastx`, `psiblast`, `deltablast`,
  `rpsblast`, `blast_formatter`, and `makeblastdb` no longer name NCBI's internal C++ function
  `x_CleanAndCompress`; they now refer to NCBI BLAST+'s definition line generator
  (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12). Exit statuses and search outputs are
  unchanged.
