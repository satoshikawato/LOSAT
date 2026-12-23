- `blast_formatter -archive` of an archive whose `-subject` Bioseq carries BLAST definition lines of its own (a user
  object `ASN1_BlastDefLine`, the form in which NCBI's BLAST database reader hands a database sequence's definition
  lines to the formatters) now writes them as NCBI BLAST+ 2.17.0 does in `-outfmt 5`, `-outfmt 15`, `-outfmt 6` and
  `-outfmt 7`: the subject ids `sallseqid`, the titles `stitle` and `salltitles` and the taxid `staxid` of the tabular
  formats, the `Hit_id` and `Hit_def` of the XML (`Hit_accession` stays the Bioseq's) and the `description` of the
  JSON are those of the definition lines, where LOSAT wrote the Bioseq's own ids and title. Where NCBI's reader cannot
  read those definition lines, the XML writes the hit as NCBI does (`Hit_id` the alignment's subject id, `Hit_def` and
  `Hit_accession` `Unknown`, `Hit_len` 0) and the JSON describes it by that id alone. The tabular formats read them only
  where a field asks for them (the `sall` ids, the taxonomy fields, the titles), as NCBI does. `-outfmt 0` to
  `-outfmt 4` and the organism report (`-outfmt 18`) of such an archive, where LOSAT wrote the Bioseq's own ids and
  titles, are refused, as are the tabular formats that read definition lines NCBI's reader cannot read, and definition
  lines that NCBI's reader posts a message about or that hold no Seq-id.
