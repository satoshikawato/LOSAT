- A reported `pir|` or `prf|` accession alone that packs (such as `pir|AB12`) whose lookup gives a database
  sequence whose Bioseq's definition line holds that name alone (such as `gb||AB12`): `blastp`, `psiblast` and
  `deltablast` with `-db` (and `deltablast -show_domain_hits` for the domain database's sequences) and
  `blast_formatter` now stop with a message (exit 1), unless that sequence's own lines decide it, where they wrote that sequence with exit 0.
  NCBI BLAST+ 2.17.0's scope takes the name for the accession only while no Seq-id of the run with an unpacked
  accession of the same prefix (such as `gb|AB34|NAMEX`) is held, which depends on the other subjects and queries
  of the run (14 rejection rows and 2 frozen rows `db.kb12ic.*`) (line RG-KB, item 12i-c).
