# The FASTA reader of dustmasker and segmasker (CMaskFastaReader)

`cases.tsv` and the files `cases.d/*.tsv` after it list the cases (new rows go into `cases.d/<item>.tsv`, one file name: a branch name has its `/` written `-`; [../../README.md](../../README.md#rust-integration-tests)); `ncbi/` holds the output of each from NCBI BLAST+ 2.17.0 `dustmasker` and `segmasker`.

`in/`: the inputs made by `gen.py` and `gen2.py` of the probe of ad-RG-K-1 (scripts kept with that session's files, not in
this repository), added with commit 44225f350 (2026-11-13). No source of the letters is recorded.
