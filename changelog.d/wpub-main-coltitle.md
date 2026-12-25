- LOSAT Web: a subject whose alignments the run's outfmt 0 does not show (past `-num_alignments`, 250
  by default) now has its description in the Descriptions and the Graphic Summary, and its heading and
  alignments in the Alignments, as NCBI's `blast_formatter` writes them from the run's archive; a notice
  above the list names those subjects. The run's outputs stay as the search wrote them. Where that text
  cannot be shown (the archive cannot be read, `blast_formatter` fails, or its alignments are not those
  of the run's HSPs), the subject's empty Description and its Alignments say why. With a negative list
  such as `-negative_seqidlist`, or a search strategy given with `-import_search_strategy` (which may
  hold one), a subject of several definition lines shows its alignments but not its definition lines,
  and says why: the search's output may leave some of them out, and `blast_formatter` writes them all.
  Where `blast_formatter` gives the subjects' Seq-ids from the run's archive, a subject of one
  definition line shows it whole, also where its title runs onto further lines of the text. The
  "outfmt 0" column of the HSP table and the "outfmt 0" line of the Dot Plot's
  details are gone. The Graphic Summary's popover stays open under a pointer that rests on a bar while
  the page adds such text.
