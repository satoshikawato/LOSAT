- Engine: a BLASTP call's final traceback when the composition-based redo does not run
  (PHI-BLAST, rpsblast, a PSSM's traceback, `-ungapped`, `-comp_based_stats 0`) is chosen by
  one function of the traceback module, moved out of `search_call`. The size cap of tblastx's
  `link_hsp_group_ncbi` goes down to its present length. No output changes.
