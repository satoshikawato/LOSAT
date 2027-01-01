- `rpsblast`, `rpstblastn` and `deltablast`'s domain search share the work on a single query among
  the threads, with the same output. Against CDD v3.22 at 16 threads, one 300 kb `rpstblastn` query
  takes 10.4 s (v0.2.0: 41.6 s; just before this change: 28.0 s). Against the build just before
  this change, one `rpsblast` protein takes 0.26 s instead of 0.46 s (about 300 residues) or 1.5 s
  instead of 4.0 s (about 5,600 residues).
- `rpsblast` and `rpstblastn` with `-window_size` just below 2^29 (for example `536870000`) now
  report hits that NCBI BLAST+ 2.17.0 silently loses, in every second query or every second
  reading frame (a 31-bit offset overflow). Ordinary searches (default window 40) never meet this.
