- LOSAT Web can now download the sequences of hits as FASTA, as NCBI's BLAST page does. In the
  Descriptions, mark subjects with the check boxes or "select all", choose "Download", then
  "FASTA (complete sequence)" or "FASTA (aligned sequences)"; in the Alignments, the same "Download"
  after "Previous" and "Next" writes the files of the subject shown. "FASTA (aligned sequences)" has
  the range of each hit on its subject, in the direction of the record, also for a hit on the minus
  strand. Both files have the headers of NCBI's files (`>ID title` and `>ID:from-to title`) and 80
  letters a line, and are named as the run's other downloads, ending in `.sequences.fa` and
  `.aligned.fa`. A search of a database (`-db`) does not offer them.
