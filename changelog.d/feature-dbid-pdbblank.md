- The search programs now write a `-db` sequence whose Seq-align ID is a pdb ID without a chain
  (`pdb|1ABC|`) and whose lookup first gives a sequence of another chain (`pdb|1ABC|AB`,
  `pdb|1ABC|A`) as NCBI BLAST+ 2.17.0 writes it: unless the run has already loaded that sequence by
  another of its IDs (see below), NCBI BLAST+ gets no sequence by that ID, so the
  reports show `Unknown`, skip the alignment as no longer in the database and give length 0, and
  `-outfmt 13` to `16` and a table's `slen` without other subject fields give the length of the
  sequence that the lookup gives. Before, LOSAT refused such a sequence outside `-outfmt 18`. LOSAT
  still refuses it where NCBI stops: the default `saccver` of `-outfmt 6`, `7` and `10` (after
  NCBI's rows before the stop); and where NCBI writes an uninitialised number (`staxid` in the first
  row of a query's report). It also still refuses it where NCBI shows it and another hit of the
  same query whose ID matches as one hit (that hit next to it in `-outfmt 0`, `5` and `13` to `16`
  and in tables of `qcovs` or `qcovus`, or next to it in the order of `-sorthits 1` to `4` in
  `-outfmt 0` to `4`; where that order keeps the two apart, as `-sorthits 1` and `3` can, LOSAT
  writes it as NCBI does), with `-show_gis` in `-outfmt 0` to
  `4`, in a minus-strand frame of `tblastn` and `tblastx` with an alignment field, and in `losat
  blast_formatter`, as NCBI's `blast_formatter` then asks NCBI's servers for the ID, unless another
  hit of the archive loaded that sequence (NCBI's output there needs no server; LOSAT does not write
  it yet).
- The search programs also write, as NCBI BLAST+ 2.17.0 writes it, a `-db` sequence whose Seq-align
  ID's lookup first gives another sequence that does not hold that ID (`lcl|300` after `bbs|300`,
  `lcl|CCC00003` after `gb|CCC00003.1|`, `gnl|BL_ORD_ID|4` of another sequence): NCBI BLAST+ gets no
  sequence for it either and writes it as above, and LOSAT refuses it where NCBI stops, as above.
  With `-sorthits` LOSAT also writes it where the sort puts no hit of a matching ID next to it
  (`lcl|300` never matches `bbs|300`). Before, LOSAT refused such a sequence in every format but
  `-outfmt 18`; `losat blast_formatter` still refuses it.
- Where the run has already loaded such a sequence for another hit whose ID it also holds
  (`gb|AAA00001|` for `pdb|1ABC|` with the second ID `gb|AAA00001.1|`; in the same query batch or an
  earlier one), NCBI BLAST+ finds it by its own ID after all, and LOSAT writes its own IDs, title,
  length and alignment, also with the default fields of `-outfmt 6`, `7` and `10`.
  LOSAT still refuses this in `-outfmt 17`. It also refuses a run where the sequence is `Unknown`
  in one query batch and written as itself in a later one: `tblastn` with `-outfmt 1` to `4`,
  `13` to `16`, `18` and tables with a taxonomy field; `tblastx` with `-outfmt 13` to `16`, `18` and every table;
  `blastp` with `-outfmt 13` to `16`, `18` and tables with a taxonomy name (`ssciname`,
  `scomname`, `sblastname`, `sskingdom` and their plural fields); `psiblast` with `-outfmt 18` and
  those tables in a run of one iteration, and with `13` to `16` where `-num_iterations` is above 1;
  `deltablast` with `-outfmt 13` to `16`. So `-outfmt 18` refuses such runs in `tblastn`,
  `tblastx`, `blastp` and `psiblast` with one iteration, where v0.2.0 could write a wrong
  report without a message. `psiblast` and `deltablast` also still refuse a sequence written as
  itself where the taxonomy database is damaged and only one of the two sequences' records asks
  for what is damaged.
- In `-outfmt 17` (SAM), such a sequence, a pdb ID without a chain and a sequence whose alignment
  `pdb` ID is looked up under another chain where no ID on the sequence matches (by which NCBI
  BLAST+ gets no sequence either) get no hard clip for the subject's letters after the alignment,
  and `SQ` writes `N` for their letters, as NCBI BLAST+ does; before, LOSAT wrote a hard clip after
  the alignment of the last case and, with `SQ`, its letters. `SR` (the subject as the reference) is
  refused after the records before it, where NCBI BLAST+ stops with a null pointer exception;
  before, LOSAT wrote the last case's document.
