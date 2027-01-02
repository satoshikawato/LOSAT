- LOSAT Web, Run details of a `psiblast` run whose query title holds a character outside ASCII, with
  a PSSM file saved after its one round (`-save_pssm_after_last_round`) or in PHI-BLAST rounds
  (`-phi_pattern`): each message about that title in the archive (`Bad char [0xC3] in string`) is now
  followed by the title it quotes. Before, title lines stood together after the last message.
