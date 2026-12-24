- `blastp -parse_deflines`: a query file that repeats a Seq-id (two records `lcl|abc`, as when two files
  are concatenated) against a database that holds that id now gets NCBI BLAST+ 2.17.0's output
  instead of a refusal, in `-outfmt 0` (also with `-html` and `-show_gis`) to `8`, `10` to `16`
  and `18`, wherever a database sequence is found as a query by that id. NCBI takes the record that was added first: the sequence is written with that
  record's title, length and letters, and the second record shows the first one's heading. A
  repeat that `-query_loc` skips (a record shorter than the range) is no refusal either: after a
  searched record NCBI writes the searched record; before it, NCBI fails (`cannot locate segment
  at 0`) and LOSAT fails alike. Where two records hold versions of the id, NCBI's choice is
  written too (`blastp`, `psiblast`, and `blastn` for two versions): the record with the id
  itself if one has it (`gb|X|` beside `gb|X.1|`), else the higher version (`gb|X.2|` beside
  `gb|X.1|`, in either order) where one batch holds both. Where they lie in batches apart (a
  `psiblast` batch holds one query, and so does a `deltablast` batch with more than one round),
  `-outfmt 5` writes the choice among the records of the batches up to the first one that reports
  the sequence, as NCBI does (`gb|X.1|` at both queries of `gb|X.1|` then `gb|X.2|`), and refuses
  where none of those holds it; the other formats choose within the reporting batch. An accession with and without its version in `blastn`, a name
  with and without an accession, records whose ids no rule ranks, and `psiblast` with a repeat
  past the query's end keep their refusals.
- `psiblast` with `-num_iterations` other than 1 and `deltablast` with more than one round, with
  `-parse_deflines` against a database: a reported sequence whose Seq-id only a later query has is
  now refused (exit status 1) instead of being written as that later query, which NCBI's scope
  does not hold at the reporting query.
