- TBLASTX needs less memory at its peak when long sequences are compared with many threads. The large arrays that a search
  frees while it goes on (the numbers of the linking of HSPs, the HSP lists, the index arrays of their sorts) now go back to
  the system, or to the next step that needs one, on 64-bit Linux with glibc; before, they stayed with each thread. The final
  hits of a search whose queries fit in one batch are also no longer copied before the report is written. Two files of 1.9 Mb
  of bacterial genomes, `-subject`: 580 -> 346 MiB at 16 threads, 418 -> 265 MiB at 8, 159 -> 132 MiB at 1; 20,000 short
  queries of 300 bases against a genome of 0.66 Mb: 117 -> 62 MiB at 16 threads. Comparing two whole genomes with `-subject`
  at one thread also takes about 2 % fewer instructions. The output is unchanged.
