- `-subject` with `-parse_deflines` and `-outfmt 11`: the archive of two subject records whose ids NCBI BLAST+ 2.17.0
  takes for one sequence (one name under two types, such as `emb||X` and `gb||X`, where X is the name, or that name
  in lower case) is now written as NCBI writes it, with the earlier record in the later one's place (`blastp`,
  `blastn`, `blastx`, `tblastn`, `tblastx`, `psiblast` and `deltablast`, every query batch). An accession without a
  version among subject records of that accession with versions is now written too, as the record of the highest
  version read before it, and so is a name without an accession among records of that name with accessions (such
  as `gb||N` after `gb|A.1|N` and `emb|B.2|N`: the record of the highest version), or a name with an accession
  after the record of that name alone (listed as that record), as NCBI writes them. LOSAT refused these by name
  (exit status 1). Still refused by name: the archive where NCBI's choice among such records is not decided by
  their ids (versions of one accession under two types of two id families, such as `gb|X.1|` and `tpg|X.2|`, before
  `gb|X|`, or two accessions of one name with equal versions before the name alone), `psiblast`'s and
  `deltablast`'s archive at `PRE_FETCH_SEQS_LIMIT=2147483647` where the prefetch, which loads the records with hits
  before the archive, makes NCBI BLAST+ list a loaded record as itself or in the place of one before it, and
  `psiblast`'s and `deltablast`'s archive where a PSSM made after it and written to `-out_pssm` or `-out_ascii_pssm`
  (the next round's, with `-num_iterations`, or the last round's, with `-save_pssm_after_last_round`) reads a
  record that the archive lists as another (NCBI BLAST+'s PSSM takes that one's letters).
- LOSAT Web reads such subject records as the command line does: only for a run that writes the archive. A run that
  writes a search strategy (`-export_search_strategy`) without the archive refuses them by name, as there NCBI
  BLAST+'s pairwise report and XML (`-outfmt 0` and `5`) list only the first of them.
- The library API and pylosat read subject records of an accession with and without a version, or of a name with
  and without an accession, as the command line's reader of a run that writes the archive does, so their
  `-outfmt 11` is written as the command line writes it; `read_inputs` and `read_input_records` refused them
  (`Error::Input`, pylosat's `InputError`). A search of another format refuses them by name as the command line
  does, when it starts (`Error::Search`, pylosat's `SearchError`), `run_batches` and pylosat's searches without
  reports and its batches included.
- `blast_formatter` on NCBI's archives of such searches (one record listed in another's place, or an accession
  without a version listed as the record of its highest version) now gives NCBI's output: a subject id finds the
  record NCBI's scope chooses. LOSAT refused these archives (exit status 1). Where one record is then the subject
  of two hits of a query (ids of it that do not match), the pairwise report (`-outfmt 0`, also with `-html`)
  shows the two hits as NCBI does, also where they follow each other (LOSAT refused that). The query-anchored
<<<<<<< ours
  formats (`1` to `4`) and the sorts of `-sorthits` and `-sorthsps` (`1` to `4`) of such an archive give NCBI's
  output too (see the entry of the query-anchored rows per sequence).
||||||| base
  formats (`1` to `4`) and the sorts of `-sorthits` and `-sorthsps` (`1` to `4`) of such an archive are refused by
  name: LOSAT wrote the second hit's rows after the hits between them, where NCBI BLAST+ writes the rows of one
  sequence together, and kept the hits apart where a sort puts them next to each other and NCBI BLAST+ joins them.
=======
  formats (`1` to `4`) and the sorts of `-sorthits` and `-sorthsps` (`1` to `4`) of such an archive are refused by
  name: LOSAT wrote the second hit's rows after the hits between them, where NCBI BLAST+ writes the rows of one
  sequence together, and kept the hits apart where a sort puts them next to each other and NCBI BLAST+ joins them.
- `blast_formatter` `-outfmt 0` to `4` with `-sorthits` or `-sorthsps` (`1` to `4`) on an archive where a query has
  two hits of a subject that no sequence holds (a local or SRA Seq-id that neither the database nor the `-subject`
  sequences hold) and the sort puts two hits whose subject ids match next to each other (those two or others):
  refused by name, where NCBI BLAST+ joins the two in one hit. LOSAT showed two hits. Unsorted, and where the sort
  keeps them apart, the report is NCBI's as before.
- `blast_formatter` `-outfmt 1` to `4` on an archive where one subject that the database or the `-subject` sequences
  hold is in two hits of a query, also where their ids match and only hits of a subject that no sequence holds lie
  between them: refused by name. A `-subject` sequence that the hit of another `-subject` sequence whose ids match
  shows (one hit of both, as NCBI BLAST+ shows them) counts as in that hit, so one that a later hit shows too is
  refused there, and under the sorts of `-sorthits` and `-sorthsps` (`1` to `4`). NCBI BLAST+ makes the rows of one
  sequence of all the hits that show it, the first of them that of its longest segment, where LOSAT's rows are per
  hit: LOSAT wrote other rows than NCBI BLAST+, as where the later hit's segment is the longer (and NCBI's where the
  two segments are of one length; those are refused too). The hits of a subject that no sequence holds make no rows
  and do not count.
>>>>>>> theirs
