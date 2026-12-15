- The BLAST archive (`-outfmt 11`) that a BLASTN, BLASTP, BLASTX, TBLASTN or TBLASTX run of the library (and of
  the Python package) writes after another format in the same call now saves the same warnings on the formatting
  options as the archive written alone, once. Before, with `-outfmt 0` first and `-line_length`, `-sorthits` or
  `-sorthsps`, the archive held the warnings of the first format instead (it left out, for example, the warning that
  `-line_length` is not applicable for output formats above 4), so `blast_formatter` on that archive showed other
  messages than on the command line's archive. The command line, the other formats and the messages of the run do
  not change.
- PSI-BLAST calls of the library that write the BLAST archive (`-outfmt 11`) after `-outfmt` 0 to 4 with
  `-line_length`, `-sorthits` or `-sorthsps` now search once instead of twice at one round, as such calls do without
  these options, since the archive saves the warnings of `-outfmt 11` alone whichever format comes first. The output
  bytes do not change (`LOSAT_X_PSIARCH=0` keeps the archive's own search).
- Web: Format Archive's SAM (`-outfmt 17`) names the run's command in the `CL:` tag of its `@PG` line,
  `losat blast_formatter` and its options, as a search's SAM in the Web interface names its own. Before, the tag was
  left out. The command line's `blast_formatter` and the library's do not change.
