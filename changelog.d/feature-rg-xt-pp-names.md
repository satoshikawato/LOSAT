- With `-parse_deflines`, where two query records are read together (in one query batch, or any
  query batches with `-subject` or `-outfmt 5`), a later record whose Seq-id has an earlier record's
  accession under another name or Seq-id type that NCBI keeps separate (also one named and one
  unnamed, or both without a version) is now read as a sequence of its own and searched with its own
  letters, as in NCBI BLAST+ 2.17.0, whichever record is longer (for example `gb|X.1|KCNA` then
  `gb|X.1|KCNB`, `gb|X.1|` then `ref|X.1|`, or `gb|JAAAAA010000001.1|` then
  `emb|JAAAAA010000001.1|`). This holds in every output format of `blastp`, `blastn`, `blastx`,
  `tblastn`, `tblastx`, `deltablast`, `rpsblast` and `rpstblastn`, and in `psiblast` with `-subject`
  (every format) or `-outfmt 5`. Before, LOSAT read such a single-Seq-id record as a repeat of the
  earlier one: where the later record was not longer, LOSAT searched the earlier record's letters
  without a message; where longer, LOSAT left it unsearched with a warning or stopped with an error.
  Unchanged, the pair is still one sequence (the second is read in the first record's letters, as in
  NCBI) for an exact Seq-id repeat, two Seq-ids differing only in the letter case of the name
  (`gb|X.1|KCNA` then `gb|X.1|kcna`), `gb|AB123456.1|` then `emb|AB123456.1|` (both unnamed; same
  for `KCW99999.1`), and `pat|US|RE33188|1` then `pgp|US|RE33188|1`. Among records with several
  Seq-ids, `>gi|5|gb|X.1|KCNA` then `>gi|6|gb|X.1|KCNB` is now two sequences (the second searched
  with its own letters, as in NCBI; LOSAT refused the run before), while `>gi|5|gb|X.1|KCNA` then
  `>gi|5|gb|X.1|KCNB` is still one sequence, as in NCBI (which reads a record by its best Seq-id,
  here `gi|5` for both). A record with several Seq-ids whose best Seq-id has an earlier record's
  accession under another name or Seq-id type kept separate while another of its ids is an earlier
  record's (e.g. `>gb|X.1|KCNA|ref|NP_000001.1|NA` then `>gb|X.1|KCNB|ref|NP_000001.1|NA`) now gets
  LOSAT's existing [partial Seq-id match](docs/manual/src/refusals-edge-cases.md) refusal (exit
  status 1 with LOSAT's message), where LOSAT read it as a repeat before.
- `psiblast` and `deltablast` with `-parse_deflines`, more than one round and a `-subject_loc` that
  starts past the first letter: where NCBI BLAST+ finds a query for a `-subject` record of its
  Seq-id, the next round's PSSM now reads that query's letters at the record's coordinates, as
  NCBI BLAST+ 2.17.0 does. Before, LOSAT read them at the interval's and wrote other scores without
  a message.
