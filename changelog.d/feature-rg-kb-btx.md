- `losat blast_formatter` now reads TBLASTX archives with an HSP one of whose rows holds no
  letters (a gap-only row) as NCBI BLAST+ 2.17.0 does: XML and JSON (`-outfmt 5`, `15` and `16`)
  print NCBI's error for that query and go on with the next one (exit status 0); `-outfmt 13` and
  `14` stop at that query with NCBI's error (exit status 255); the tabular formats (`-outfmt 6`,
  `7` and `10`) print the rows whose fields do not read the gap-only row and stop with NCBI's
  error at the first row whose fields read it (exit status 255). Before, LOSAT refused these
  archives in `-outfmt 5` and `13` to `16`, and in the tabular formats wherever a row asked for a
  field of the alignment (such as `length`, `qstart` or `sseq`) and no query field ended the row
  first (exit status 1). As before, with `qcovs` a query that has a gap-only query row stops with
  NCBI's error before its first row (in `-outfmt 7`, after its header lines), whatever the other
  fields.
- In `losat blast_formatter`'s tabular formats (any archive program), three kinds of row whose
  subject is a local or SRA Seq-id (`gnl|SRA|...`) that neither the archive nor the database
  holds, with none of the subject's ID, GI, accession, title, taxonomy or `sstrand` fields, now
  print as NCBI BLAST+ 2.17.0 prints them (exit status 0), where LOSAT refused them (exit status
  1): `nident` as the only alignment field on an HSP without identities, outside `blastn`
  archives (it prints 0); a row that a query field ends early because the query's range cannot
  be read (as for a gap-only query row) or because the query is a local or SRA Seq-id that
  neither holds (in `-outfmt 6` and `10`; LOSAT refuses `-outfmt 7` for such a query), when it
  asks for a field that reads sequence letters, or for a minus-strand `sframe` or `frames` of a
  translated row together with another field of the alignment (it shows the query's ID and the
  scores, `sseq` empty and `length` 0); and a minus-strand `sframe` or `frames` of a translated
  row with `nident` as the only other alignment field, on an HSP without identities (it prints
  frame 0).
- In the search programs `blastp`, `psiblast`, `deltablast`, `blastx`, `tblastn` and `tblastx`,
  two such kinds of tabular row of a database subject whose sequence cannot be loaded (rare),
  with none of the subject fields above, now print as NCBI BLAST+ 2.17.0 prints them, where LOSAT
  wrote the rows before them and stopped with NCBI's error (exit status 255): `nident` as the
  only alignment field on an HSP without identities, also with `sframe` or `frames` (`nident`
  and the frames print 0); and in `blastx` the row of an HSP of length 0 that is the subject's only
  one, asked for with a query field and a field that reads sequence letters.
- Unchanged, and now also in the TBLASTX archives above: in `losat blast_formatter`, a row of such
  a subject prints as NCBI BLAST+ 2.17.0 prints it when a field for the subject's ID, GI,
  accession, title or taxonomy, or `sstrand`, is asked for (also with `sseq` or count fields).
  LOSAT still refuses, after the output that NCBI BLAST+ writes before it (exit status 1): `sacc`
  or `saccver` (`saccver` is in the default fields); `staxid` in the first row of a query's report
  (where NCBI BLAST+ prints an unset number that can differ between runs); and, with none of those
  subject fields, a minus-strand `sframe` or `frames` of a translated row that no query field ends
  early, together with another field of the alignment (`nident` only on an HSP with identities)
  and no field that reads sequence letters. With none of those subject fields, `slen` prints
  NCBI's value 4294967295 unless another field stops the report or ends the row first (0 where a
  query field ends it), and the fields that read sequence letters (`sseq`, `qseq`, `btop`,
  `positive`, `ppos`, and outside `blastn` archives `pident`, `mismatch` and `nident`, `nident` as
  the only alignment field only on an HSP with identities) stop the report with NCBI's error at
  the first row of that subject that reads them and that no query field ends early (exit status
  255).
- `losat blast_formatter`'s tabular formats (`-outfmt 6`, `7` and `10`) of a TBLASTX archive
  without a database now read an HSP whose subject is a local or SRA Seq-id (`gnl|SRA|...`) that
  the archive does not hold as NCBI BLAST+ 2.17.0 does with none of the subject fields above:
  untranslated, so that `length` counts its nucleotide letters and a segment whose length is not
  a multiple of 3 no longer stops the report. Before, LOSAT translated that alignment, and such a
  segment ended the report with an error and exit status 255.
