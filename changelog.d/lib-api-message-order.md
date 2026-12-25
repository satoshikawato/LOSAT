- With `-parse_deflines`, a query whose id repeats an earlier query's of the batch and whose letters
  are more than that query's gets NCBI BLAST+ 2.17.0's order of messages where it has another
  message too. BLASTX (`-outfmt 5` and 13 to 16) and TBLASTX (every format), in a batch where no
  query can be searched: the message about the Karlin-Altschul parameters now comes before
  `Sequence letters: cannot locate segment at <position>`. BLASTP and TBLASTN with
  `-matrix IDENTITY`: the message about the position comes before the one about composition-based
  statistics, and again after it, as NCBI writes it; only before it where a query of the batch
  cannot be searched for its letters; only after it where none can be searched. Before, LOSAT wrote
  the message about the position once and first.
