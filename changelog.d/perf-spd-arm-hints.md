- On arm64 (Apple silicon, arm64 Linux) searches that look up large tables ask the CPU for the next entries ahead of
  their use, as they already did on x86-64. The reports and the memory a search needs do not change. On arm64 Linux
  (one core; Neoverse-N2, then Neoverse-V3), against the same searches before: `blastn -task blastn` of two E. coli
  genomes takes 25 to 28 % and 11 % less time, `dc-megablast` 15 to 21 % and 20 %, `megablast` 11 to 13 % and 13 %;
  `tblastx` with a query of 0.9 Mb 24 to 26 % and 6 to 7 %, and with one of 0.66 Mb 11 to 17 % and no measurable
  change; `blastp-fast` with 100 proteins 15 % (Neoverse-N2). Apple silicon runs the same code; it was not timed.
