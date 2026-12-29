- `losat blast_formatter -archive -outfmt 6`, `7`, `10` and `20` take the sequence that NCBI BLAST+ 2.17.0
  takes where several `-subject` sequences hold one id, also under another name or version, or several
  query sequences hold an accession as a name only. LOSAT looks them up in NCBI's order now. It
  refused some of these archives, and in others it wrote another sequence's id, letters or identity.
