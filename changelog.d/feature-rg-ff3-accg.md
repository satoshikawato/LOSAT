- blast_formatter, makeblastdb `-parse_seqids` and searches that read accessions start their work sooner: NCBI's built-in
  accession guide (the rules that tell what an accession such as `NM_000201` or `P69905` is) is now part of LOSAT as ready
  tables, so no run reads its text first. A blast_formatter run of a small archive takes 48 to 84 % fewer instructions, a
  blastn `-subject` search of six records 79 % fewer and a small blastp database search 7 % fewer, with less peak memory;
  every output is the same.
