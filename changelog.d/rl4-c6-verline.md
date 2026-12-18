- `-version` keeps the first line of NCBI BLAST+ 2.17.0 and names LOSAT after it, so tools that read the BLAST+
  version from that line (ABRicate, Prokka) accept LOSAT: `blastn: 2.17.0+ compatible (LOSAT 0.2.0)`; the programs
  whose NCBI line states their own version keep it (`dustmasker: 1.0.0 compatible (LOSAT 0.2.0)`, also segmasker and
  windowmasker; `rpsbproc: 0.5.1 ...`, `makembindex: 2.17.0 ...`, `cleanup-blastdb-volumes.py 1.0 compatible
  (LOSAT 0.2.0)`). `-version-full` starts with the same line.
