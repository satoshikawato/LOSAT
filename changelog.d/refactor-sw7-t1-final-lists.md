- Engine: a BLASTP call's final traceback when the composition-based redo does not run
  (PHI-BLAST, rpsblast, a PSSM's traceback, `-ungapped`, `-comp_based_stats 0`) is chosen by
  one function of the traceback module, moved out of `search_call`. The size caps of blastn's
  `run_in_pool` (1,516 to 1,510) and tblastx's `link_hsp_group_ncbi` (1,422 to 1,241) go down.
  No output changes.
