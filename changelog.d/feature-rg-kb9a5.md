- `losat cleanup-blastdb-volumes.py` takes about half the time it took when a database's directory holds hundreds of extra
  volumes or more, and about half the time of NCBI BLAST+ 2.17.0's script: removing 2,000 extra volumes takes 2.2 s instead of
  4.4 s (NCBI 4.9 s), 20,000 take 225 s instead of 442 s (NCBI 444 s), and `-dry-run` runs gain as much. It removes and prints
  the same files as before.
