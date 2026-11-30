- `losat cleanup-blastdb-volumes.py` is faster when a database's directory holds many extra volumes, and there now takes about
  half the time of NCBI BLAST+ 2.17.0's script: removing 2,000 extra volumes takes 1.4 s instead of 3.1 s (NCBI 3.0 s), 20,000
  take 228 s instead of 440 s (NCBI 443 s) and 200 take 0.024 s instead of 0.037 s (NCBI 0.148 s); `-dry-run` runs gain as much.
  It removes and prints the same files as before.
