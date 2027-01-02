- LOSAT Web, Run details of a `psiblast` run with `-out_pssm` whose query title holds a character
  outside ASCII, where the PSSM is saved after the one round of the run
  (`-save_pssm_after_last_round`) or in PHI-BLAST rounds (`-phi_pattern`): each message about that
  title in the archive (`Bad char [0xC3] in string`) is now followed by the title it quotes. Before,
  title lines stood together after the last message.
