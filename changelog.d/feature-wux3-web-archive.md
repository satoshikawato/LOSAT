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
