# `db_soft_order/`: frozen rows of `-db_soft_mask`, with masks stored out of order and in order

NCBI BLAST+ 2.17.0's rows of `tests/blastn_db_soft_order.rs`, at one thread. Each case is a query (`<case>.q.fna`), the
sequences (`<case>.fna`) and their masks (`<case>.asnt`); the letters are random (`several_subjects`
and `several_in_order` are filled up with A). The masks are pairs, `0` to `from - 1`
and `to + 1` to the end, so each pair leaves the scan range `from` to `to`, and the pairs' order is the ranges' order.

- `two_subjects`: the second sequence's ranges are 1000-1499, then 100-599.
- `short_subject`: a sequence of 6 letters lies between a sequence without masks and one whose ranges step back.
- `small_window`: one sequence of 1,000 letters, scanned at 798-935, then at 64-286.
- `in_order`: the sequences of `two_subjects` with masks in the order of their start, some nested, touching or
  overlapping. The second sequence's ranges are 100-599, then 1000-1499.
- `volumes`: the sequences of `two_subjects` as two databases, `volume_1` (one mask) and `volume_2` (the masks of the
  second sequence, whose ranges step back).
- `one_long`, `two_chunks`, `several_subjects` and `several_in_order`: the tests write the sequences and the masks
  (`DB_SOFT_ORDER_DIR=<dir>` keeps them); the query is `two_subjects.q.fna`. `several_in_order` has the sequences of
  `several_subjects` with masks in the order of their start. In `one_long` and `two_chunks` the masks leave the last
  letter of the sequence.

The database of each case (`in_order` from `two_subjects.fna`, `several_in_order` from `several_subjects.fna`,
`volume_1` and `volume_2` from the first and second sequence of `two_subjects.fna`; the query of these cases is
`two_subjects.q.fna`), then its searches (`BLAST_USAGE_REPORT=false`), each with
`-db_soft_mask 11 -dust no -evalue 1000 -outfmt 6 -num_threads 1`. With `-db_hard_mask`, NCBI's programs can use tens
of gigabytes on masks out of order; run them under a memory limit (`ulimit -v`) and a time limit.

```
makeblastdb -in <case>.fna -dbtype nucl -out <case> -blastdb_version 4 -mask_data <case>.asnt

two_subjects.dc                        -task dc-megablast
two_subjects.dc_ungapped               -task dc-megablast -ungapped
short_subject.megablast_range80        -task megablast -word_size 16 -window_size 100 -off_diagonal_range 80
short_subject.dc_range80               -task dc-megablast -window_size 100 -off_diagonal_range 80
in_order.dc                            -task dc-megablast
volumes.dc                             -task dc-megablast, -db "volume_1 volume_2"
small_window.megablast_20_12           -task megablast -word_size 20 -window_size 12
small_window.megablast_20_12_ungapped  -task megablast -ungapped -word_size 20 -window_size 12
small_window.blastn_15_10              -task blastn -word_size 15 -window_size 10
small_window.blastn_15_10_ungapped     -task blastn -ungapped -word_size 15 -window_size 10
one_long.dc                            -task dc-megablast
two_chunks.dc                          -task dc-megablast
several_subjects.dc                    -task dc-megablast
several_in_order.dc                    -task dc-megablast
```
