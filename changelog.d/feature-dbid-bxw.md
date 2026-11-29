- BLASTX `-db` searches of several query batches (for example `BATCH_SIZE=1`) where several database sequences hold
  the same Seq-id (a second definition line `gi|7001|ref|XA_000001.1|` in two databases of the list besides the
  sequence whose own Seq-id it is) now write what NCBI BLAST+ writes in the later batches, where LOSAT refused them
  before. NCBI BLAST+ remembers which of those sequences its data loader registered the Seq-id for last, and a later
  batch's subject with that Seq-id reads that sequence (its taxonomy, `staxids`); LOSAT now follows the order of each
  batch's loads in BLASTX as it already did in BLASTN, BLASTP, psiblast and TBLASTX. Where that sequence's load writes
  messages of a damaged taxonomy database (`Error: Offset error at end of taxdb file.`), LOSAT now refuses the later
  batch with a message, where before it left the message out.
