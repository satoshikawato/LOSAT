- The search programs now write a `-db` sequence whose Seq-align ID is a pdb ID without a chain
  (`pdb|1ABC|`) and whose lookup first gives a sequence of another chain (`pdb|1ABC|AB`,
  `pdb|1ABC|A`) as NCBI BLAST+ 2.17.0 writes it: NCBI's scope gets no sequence by that ID, so the
  reports show `Unknown`, skip the alignment as no longer in the database and give length 0, and
  the JSON reports and a table's `slen` without other subject fields give the length of the
  sequence that the lookup gives. Before, LOSAT refused such a sequence in every format but
  `-outfmt 18`. LOSAT still refuses it where NCBI stops: the default `saccver` of `-outfmt 6`, `7`
  and `10` (after NCBI's rows before the stop), and `losat blast_formatter`, as NCBI's
  `blast_formatter` then asks NCBI's servers for the ID.
