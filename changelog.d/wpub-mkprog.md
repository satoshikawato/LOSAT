- LOSAT Web: while makeblastdb, dustmasker, segmasker, convert2blastmask or windowmasker (`-ustat`,
  `-convert`) runs, the status line shows how much of its input it has read, for example
  "Running 0:06 · 40% of the input read".
- Web engine (npm package `losat`): `ToolRunOptions.input` names input files of a tool run and gets
  the share of their bytes that the run has read, in whole percent.
