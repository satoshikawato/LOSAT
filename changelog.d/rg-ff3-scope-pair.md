- `losat blast_formatter -archive -outfmt 0` to `4` take the sequence that NCBI BLAST+ 2.17.0 takes
  where several `-subject` sequences hold one id, also under another name or version, or several
  query sequences hold an accession as a name only, as `-outfmt 6`, `7`, `10` and `20` do. A
  description line shows the title of the sequence that the hit's best id names, and the query
  cover of `-sorthits` is of the query sequence that the hits name. LOSAT refused some of these
  archives, and in others it wrote another sequence's title, letters or query cover.
