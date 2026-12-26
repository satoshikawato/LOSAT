- `blast_formatter -archive`: a tblastx archive whose query was read from its database (a query given as an
  accession) no longer stops the run when that database was rebuilt and now holds a shorter query sequence ("a
  translated query row past the end of the query's sequence"). LOSAT writes what NCBI BLAST+ 2.17.0 writes: `-`
  for the query letters past the current end, the query's frame from its current length (Frame line, reading-frame
  group at `-outfmt` 1 to 4, the masks shown under `-html`). The "Sequence with id ... no longer exists in
  database...alignment skipped" line of a tblastx alignment names the database sequence as NCBI does
  (`BL_ORD_ID:<number>` for a database made without `-parse_seqids`).
- `blast_formatter -archive`: a blastx archive whose query's Bioseq is found as a protein record of the archive's
  database (a protein record that carries the nucleotide query's Seq-id) no longer stops the run with "a translated
  query row past the end of the query's sequence", and where that protein record holds every row LOSAT no longer
  writes other bytes than NCBI's at `-outfmt` 1 to 4 (the reading-frame groups and the query's letters); LOSAT
  writes NCBI BLAST+ 2.17.0's bytes at `-outfmt` 0 to 4.
- `blast_formatter -archive`: at `-outfmt` 1 to 4 a blastn or blastp archive whose query Bioseq has the molecule
  `other` in place of `dna`, `rna` or `na` shows the query's rows as NCBI BLAST+ 2.17.0 does. LOSAT read such a
  query as a protein: a blastn alignment was missing or a blastp query row had its nucleotide letters. A blastn
  archive of such a query, or of one whose Bioseq is a protein (`aa`), with an alignment on the minus strand no
  longer stops the run at `-outfmt` 0 to 4 ("a Seq-align whose strands BLAST does not write").
- `blast_formatter -archive`: at `-outfmt` 1 to 4 a tblastn archive whose query is found as a nucleotide sequence (a
  record of the archive's nucleotide database that carries the protein query's Seq-id, or a query Bioseq of the
  molecule `other` or `na`) shows the nucleotide letters of every row where its database sequences are found as
  nucleotide sequences, as NCBI BLAST+ 2.17.0 does; LOSAT showed the translation of the database sequences. A
  tblastx archive whose query Bioseq is a protein shows none of its alignments with nucleotide sequences there, as
  NCBI BLAST+ 2.17.0 does; LOSAT showed them.
- `blast_formatter -archive`: the message of an archive that LOSAT refuses at `-outfmt` 1 to 4 because NCBI BLAST+
  2.17.0 cannot merge the alignments of a query id that names a sequence of the other kind (nucleotide or protein)
  now says so for every program. LOSAT now also refuses such a tblastn, blastx or tblastx archive where NCBI BLAST+
  crashes on it; for a tblastn archive it wrote a report of its own before.
