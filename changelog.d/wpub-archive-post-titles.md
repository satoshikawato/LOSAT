- LOSAT Web, Run details of a `psiblast` run that writes a PSSM file (`-out_pssm`) and whose query
  title holds a character outside ASCII: each message about that title in the archive (`Bad char
  [0xC3] in string`) is now followed by the title it quotes. Before, the title lines stood together
  after the last message.
