- LOSAT Web: another `-outfmt` of a finished search can be had without searching again. The Outputs offer
  every `-outfmt` of the search's program but `13` and `14` in one **Output format** list (`0` to `12`, `15`
  to `18` and `20`; SAM, `17`, for BLASTN only), where they offered `0`, `6`, `7` and the search's own
  `-outfmt` as tabs. `0`, `6`, `7` and the search's own `-outfmt` are shown as the search wrote them; another
  format is made from the search's BLAST archive by `blast_formatter` when **Download** is pressed (the
  Outputs say so before; its time and **Cancel** show while it is made), and its **Command:** line gives the
  two command-line steps that make it. For now a search keeps its BLAST archive only where its own `-outfmt`
  is `11`; another search offers the formats that it wrote. **Columns**, **Delimiter** and **Tags** change
  the value of `6`, `7`, `10`, `17` and `20` in place. Where the browser's storage runs out, the archive goes
  first and the search keeps the outputs that it wrote, and the Outputs say that other formats cannot be made.
  **Export** is now **Download** (also **Download help** and **Download version** for a printed help or
  version), and **Download All** lists the same formats under the same names. Format Archive's third source is
  **Session search** (the searches of this session that keep an archive), and its `-outfmt` list, the
  Outputs and **Download All** name each format in one way, its value first (`0 — Pairwise`; **Download
  All** said `Pairwise (outfmt 0)`).
