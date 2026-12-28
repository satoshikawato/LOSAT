- `blast_formatter -archive` of an archive whose `-subject` Bioseq carries BLAST definition lines of its own (a user
  object `ASN1_BlastDefLine`, the form in which NCBI's BLAST database reader hands a database sequence's definition
  lines to the formatters) now writes them as NCBI BLAST+ 2.17.0 does in the XML, JSON and tabular formats: the
  subject ids `sallseqid`, the titles `stitle` and `salltitles` and the taxid `staxid` of the tabular formats, the
  `Hit_id` and `Hit_def` of the XML (`Hit_accession` stays the Bioseq's) and the `description` of the JSON are those
  of the definition lines, where LOSAT wrote the Bioseq's own ids and title. With a taxonomy database on the search
  path, the names of their taxids are looked up there as for a database sequence: the `sciname` of each line in the
  JSON and XML2 formats, the tabular name fields (`ssciname`, `scomname`, `sblastname`, `sskingdom` and their plural
  forms), and the organism report (`-outfmt 18`), which lists each line under the names of its taxid for each subject
  Bioseq that carries it (a line without a title under the Bioseq's own title), as NCBI's report skips a hit by its
  Seq-align id, not by the lines' ids (two Bioseqs with the same line list it twice); without a taxonomy database,
  that report lists none, but takes its column widths from the lines' ids, as NCBI's. Where NCBI's reader cannot read those definition lines, the XML writes the hit as
  NCBI does (`Hit_id` the alignment's subject id, `Hit_def` and `Hit_accession` `Unknown`, `Hit_len` 0) and the JSON
  describes it by that id alone. The tabular formats read them only where a field asks for them (the `sall` ids, the
  taxonomy fields, the titles), as NCBI does. A set of no definition line is written as NCBI does: the Bioseq's own
  ids and title, in `-outfmt 5` an empty `Hit_id` and `No definition line`, and nothing in the organism report.
  Refused, where LOSAT wrote the Bioseq's own ids and titles: `-outfmt 0` to `-outfmt 4` where a part of the report
  writes other bytes of the lines than of the Bioseq: a description line whose line (that of the alignment's subject id
  or of its `use_this_seqid` list, else the last) shows another id, with `-show_gis` or `-html` another GI, or under
  `-html` a link of `[LOCAL_ID] TOOL_URL` with a taxid, or a set with a line without a Seq-id; the `-outfmt 0`
  alignment heading of several lines (those that its `use_this_seqid` list keeps), of one that shows another title,
  id or, as in a description line, GI or link, or of an id `lcl|Subject_N` (also `gnl|BL_ORD_ID|N` without `-html`
  unless `-show_gis` shows a GI, and a versioned accession without a GI under `-html`), or of a set with a line
  without a Seq-id; and either of a Bioseq whose
  title LOSAT does not make. Every hit of a PSI-BLAST archive counts as shown in each of the two that the report
  prints (no heading with `-num_alignments 0`, no description line with `-num_descriptions 0`). Also refused: the organism report of
  definition lines NCBI's reader cannot read, or of a line without a title whose Bioseq has a title that LOSAT does
  not make (a descriptor stated as NULL, the features of a Seq-table, or a Bioseq that LOSAT's makeblastdb refuses or
  ends at), the tabular fields that read
  such lines, a subject that the XML or JSON formats show under more than one Seq-id where NCBI names each hit by its
  own (lines NCBI's reader cannot read; in XML2 and JSON also a taxid that the taxonomy database lacks or a line
  without a Seq-id), and definition lines that NCBI's reader posts a message about or none of which holds a Seq-id.
- `blast_formatter` now chooses the definition lines that the `-outfmt 0` alignment heading, the description line and the
  organism report (`-outfmt 18`) show by the `use_this_seqid` list of the hit's own Seq-align, as NCBI BLAST+ 2.17.0
  does. From the archive of any `-seqidlist` search, the `-outfmt 0` heading of a sequence with several definition
  lines shows the listed ones, where LOSAT wrote all of them; a hit of several HSPs of an ungapped search shows them
  all, as NCBI's does. The heading of a `-subject` Bioseq with definition lines of its own of which the list names none
  is `Length=` alone, as NCBI's, where LOSAT wrote the Bioseq's title. A description line that such a list chooses has the id and the title of the listed line (the
  title of a query that has the listed id, as NCBI BLAST+ does).
  Archives with `use_this_gi` scores are written too, where LOSAT refused them, and `gi:N` scores choose lines, where
  LOSAT ignored them. Refused, in archives edited by hand: such a list that does not name
  the sequence of a database without parsed Seq-ids in the `-outfmt 0` heading, a hit whose description line and heading read different lists, and a list string that is
  no GI where NCBI BLAST+ converts it to one: in the description table, a heading, the sort of `-sorthits` and
  `-sorthsps`, and the tabular, XML and JSON formats, where LOSAT wrote the hit. The organism report leaves out the lines
  from such a string on, as NCBI BLAST+ does.
- `blast_formatter -outfmt 18` of an archive of several searches without a database writes NCBI's text about a taxonomy
  database that it cannot use (a wrong magic number, or another number of taxids than its file holds) once, at the first
  lookup, as NCBI BLAST+ 2.17.0 does, where LOSAT wrote it for each search.
