- LOSAT Web: another `-outfmt` of a finished search can be had without searching again. The Outputs offer
  every `-outfmt` of the search's program in one **Output format** list (`0` to `18` and `20`; SAM, `17`, for
  BLASTN only; `13` and `14` as one ZIP file of their files), where they offered `0`, `6`, `7` and the search's own
  `-outfmt` as tabs. `0`, `6`, `7` and the search's own `-outfmt` are shown as the search wrote them; another
  format is made from the search's BLAST archive by `blast_formatter` when **Download** is pressed (the
  Outputs say so before; its time and **Cancel** show while it is made), and its **Command:** line gives the
  two command-line steps that make it. Every search keeps its BLAST archive unless the engine could not
  write it or the storage for results was full; the formats that would be made from it then say why and,
  when the engine could not write it, where the error is. **Columns**, **Delimiter** and **Tags** change the
  value of `6`, `7`, `10`, `17` and `20` in place. **Export** is now **Download** (also **Download help** and
  **Download version** for a printed help or version), and **Download All** lists the same formats under the
  same names. Format Archive's third source is **Session search** (the searches of this session that keep an
  archive), and its `-outfmt` list, the Outputs and **Download All** name each format in one way, its value
  first (`0 — Pairwise`; **Download All** said `Pairwise (outfmt 0)`).
- `-subject` with `-parse_deflines` and `-subject_loc`: where a subject record is found as a query of the run
  (NCBI BLAST+ 2.17.0 takes the query for such a subject), `blastp`, `psiblast`, `deltablast` and `blastn` now
  show that query as NCBI BLAST+ 2.17.0 does. The pairwise report's `Length=` is the query's length, not the
  record's, and when the interval starts past the first letter, the subject's letters and the identities,
  positives and mismatches counted from them are read at the right place in every report. Such a pair now has
  NCBI BLAST+'s coordinates: it stays at coordinates counted from the interval's start where the record's ID is
  one of the less specific forms that NCBI derives from the ID of the query the
  pair aligns with, and that query's ID is neither the record's ID nor one of its forms (`gb|X|` aligned with
  `gb|X.1|`, `gb||NAME` aligned with `gb|X.1|NAME`; not `sp|P|` aligned with `sp|P.1|NAME`), and it moves to the
  record's own coordinates otherwise. LOSAT moved every such pair, also in `tblastx` and in `-outfmt 8` and `11`.
