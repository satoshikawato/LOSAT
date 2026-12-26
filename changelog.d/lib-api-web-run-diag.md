- LOSAT Web: a psiblast or tblastn `-in_pssm` run whose PSSM makes NCBI's diagnostic stream fail
  (`Error: (1204.6) [psiblast] Failed to parse location of`) no longer cuts the messages of the runs
  after it in the same page (`Warning: [blastp] ` without its text): every run has a diagnostic stream
  of its own, and mutes its own later messages alone, as NCBI BLAST+ does.
