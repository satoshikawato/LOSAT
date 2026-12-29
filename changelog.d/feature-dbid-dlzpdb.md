- `deltablast -show_domain_hits` with a `-rpsdb` that is not `-db`: two ids that NCBI BLAST+'s scope takes for one
  Seq-id, such as a domain section's hit `pdb|2XYZ|B` (or a domain sequence `sp|P00002.1|MAIN2|pdb|2XYZ|B` that a hit
  loads) and a reported `-db` sequence `pdb|2xyz|B` (a PDB molecule name whose case alone differs, and other ids that
  only one database's lookup finds, such as a `gnl|` id whose database and tag differ in case alone with a version 5
  domain database), are one sequence in NCBI BLAST+ 2.17.0's reports where one query batch asks for both (with
  `-outfmt 5`, the whole run): the one that its scope loads first (the `-db` sequence where the main report prefetches
  its subjects, the domain sequence with `PRE_FETCH_SEQS_LIMIT=0`; with `-num_iterations 2` its PSSM's read may fail).
  Across query batches, a domain sequence that an earlier batch showed answers a later batch's ask too, a `-db`
  sequence only where the domain database does not answer the later ask, and a domain sequence's other id only asks
  made after its load (or NCBI BLAST+ stops there). LOSAT now refuses by name a run where NCBI BLAST+ shows one
  sequence for two such ids that LOSAT would show as different sequences, and one where the order of a domain
  sequence's load and the ask of its other id is not known, where it wrote each id's own sequence. Otherwise, runs
  where NCBI BLAST+ shows each id its own sequence are written as before. With `-outfmt` 13 to 16, whose report of a query
  NCBI BLAST+ writes once the next query's results come or the run ends, LOSAT also refuses where the last report of
  a query batch would then show such an id as another sequence than its own. Ids whose chain, accession or local id
  differ in case alone stay as they were (NCBI's scope keeps them apart, or both sides answer them alike).
- `deltablast -show_domain_hits` with a `-rpsdb`: with `-num_iterations` other than 1, NCBI BLAST+ 2.17.0 formats the
  domain sections with no prefetch, so a section whose fields read nothing of the domain sequences (such as
  `-outfmt "6 qseqid evalue bitscore"`) is now written where NCBI BLAST+'s scope finds a query by a sequence's id,
  also with `-query_loc`, where LOSAT refused it; and since those sections read no domain sequence, LOSAT no longer
  writes there a warning of the domain database that NCBI BLAST+ does not write (such as an alias with an id list,
  which posts one at its first read: two lines, where LOSAT wrote three). With one round, NCBI BLAST+ prefetches the
  batch's domain results once, so LOSAT now counts the domain Seq-aligns of every query of the batch against
  `PRE_FETCH_SEQS_LIMIT`, not each section's own: where each section was within the limit and the batch is not, LOSAT
  read domain sequences that NCBI BLAST+ does not read and wrote a warning of the domain database that NCBI BLAST+
  does not write. Also with one round, where a file of the taxonomy database cannot be read, the batch's one domain
  prefetch writes NCBI BLAST+'s `Error pre-fetching sequence data` once, where LOSAT wrote it for each query's section.
- `deltablast` with `-db`, where a file of the taxonomy database cannot be read: the main search prefetches a query
  batch's results once, and NCBI BLAST+ 2.17.0 writes its `Error pre-fetching sequence data` once for the batch, which
  LOSAT now does too. It wrote it for each query where `-db` holds no parsed Seq-ids, and not at all where only a
  query after the batch's first one with hits had a reported sequence with a taxid. In the main search and the domain
  sections alike, no such warning is written, as before, where NCBI BLAST+'s scope takes that sequence for a query of
  the batch (`-parse_deflines`), whichever query's hits report it. The same holds where a reported sequence's id is one
  whose database lookup fails on the id itself (such as `gnl|PIG|abc`): where a query of the batch has that id, no
  warning is written now, as in NCBI BLAST+, where LOSAT wrote one.
