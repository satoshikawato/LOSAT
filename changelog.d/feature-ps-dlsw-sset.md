- deltablast: round 1 of a `-subject` file of several records searches the records together, as NCBI BLAST+ does,
  and still reports each subject on its own. The warning that `-comp_based_stats 2` or `3` is reset now appears once,
  as in NCBI BLAST+, instead of once per subject. A `-subject` file with more records than `-max_target_seqs` (or
  `-num_descriptions` or `-num_alignments`) is no longer refused: it gives NCBI's output.
