- `deltablast -show_domain_hits` with a `-rpsdb` that is not `-db`: where two ids that NCBI BLAST+'s scope takes for
  one Seq-id are shown in one run as different sequences, such as a domain section's hit `pdb|2XYZ|B` (or a domain
  sequence `sp|P00002.1|MAIN2|pdb|2XYZ|B` that a hit loads) and a reported `-db` sequence `pdb|2xyz|B` (a PDB molecule
  name whose case alone differs), NCBI BLAST+ 2.17.0 shows for both the sequence that its scope loads first (the `-db`
  sequence where the main report prefetches its subjects, the domain sequence with `PRE_FETCH_SEQS_LIMIT=0`, and with
  `-num_iterations 2` its PSSM's read may fail); LOSAT now refuses that run by name, where it wrote each id's own
  sequence. Ids whose chain, accession or local id differ in case alone stay as they were (NCBI's scope keeps them
  apart, or both sides answer them alike).
