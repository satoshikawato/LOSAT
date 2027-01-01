- `rpsblast`, `rpstblastn` and `deltablast`'s domain search run faster on a single query, with the
  same output. Threads split its word search into diagonal ranges and share gapped alignments by
  profile. LOSAT still opens one volume at a time. On CDD v3.22 at 16 threads, a 300 kb
  `rpstblastn` query drops from 28.0 to 10.4 s (143 to 113 s at 1 thread). One `rpsblast`
  protein: 0.46 to 0.26 s (300 residues), 4.0 to 1.5 s (5,600).
- In `rpsblast` with `-window_size` just below 2^29 (for example `536870000`) and several queries,
  LOSAT reports hits that NCBI BLAST+ 2.17.0 silently loses on every second query of a batch (a
  31-bit offset overflow). Ordinary searches (default window 40) never meet this.
