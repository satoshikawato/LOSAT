- `-db` searches of a database with parsed Seq-ids: where a query batch's preload holds more than
  200 Seq-align ids, a Seq-id that another sequence of the batch also holds now gives the sequence
  that NCBI BLAST+ 2.17.0 gives (NCBI loads such a batch in pieces of 100, by Seq-id text). LOSAT
  wrote the subject's own record.
- blastn `-db` with parsed Seq-ids and the preload on, over several query batches: where two or
  more sequences of one batch hold the same Seq-id, a later batch's subject with that Seq-id now
  gets the sequence that the earlier batch's preload loaded last, as in NCBI BLAST+ 2.17.0, and so
  does psiblast's next query. LOSAT refused these runs. Where NCBI's order comes from memory
  addresses (two Seq-ids with one packed number, or `lcl|` ids), LOSAT still refuses.
