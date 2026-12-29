- `losat blast_formatter -archive -outfmt 6`, `7` and `10` of a search against `-subject` sequences take
  the sequence that NCBI BLAST+ 2.17.0 takes where several `-subject` sequences hold one id, also under
  another name or version, or several query sequences hold an accession as a name only. LOSAT looks them
  up in NCBI's order now. It refused most such archives, and in some it wrote another sequence's
  title and identity.
