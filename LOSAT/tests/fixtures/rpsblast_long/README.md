# `rpsblast_long/`: frozen rows of the RPSBLAST long-query search

`lq.6.out`, `lq.0.out` and `lq.cbs0.6.out`: NCBI BLAST+ 2.17.0's output (`-outfmt 6`, `-outfmt 0`, and `-outfmt 6
-comp_based_stats 0`) of `tests/rpsblast_long_query.rs`: RPSBLAST on three protein queries longer than NCBI's chunk
(`MAX_DBSEQ_LEN`, 5,000,000 residues), with copies of the profiles of `rps_mini` at the chunk edges and far from them.
The test writes its inputs itself: `lq.faa` with a fixed PRNG (the `SEED` in the test; 20,351,631 bytes, md5
`899a3cbcd523fbccd365a011725f209a`) and `rps_mini` inflated from `tests/db_search/rps`; `RPSBLAST_LONG_DIR=<dir>`
keeps them in `<dir>`. Frozen in such a folder with NCBI's own rpsblast (`BLAST_USAGE_REPORT=false`):

```
rpsblast -query lq.faa -db rps_mini -outfmt 6 -num_threads 1 > lq.6.out
rpsblast -query lq.faa -db rps_mini -outfmt 0 -num_threads 1 > lq.0.out
rpsblast -query lq.faa -db rps_mini -outfmt 6 -comp_based_stats 0 -num_threads 1 > lq.cbs0.6.out
```

NCBI's `-outfmt 0` output at `-num_threads 4` is the same. The test compares outfmt 0 in LOSAT's words
(`wording::losat_output_bytes`).

sha256:

```
0eac2c9736e10cba518f6615749cf84e81b8eaeea7cd8fcabe33841ae3236d90  lq.6.out
94e37ea0a43560cbeefbb80e55eb426ffb1830e2581dae0a301b719a328f83dc  lq.0.out
712cfe9a78bc1df08a5b0b0510aa763575e40f4760e615712913a09d5a89f10a  lq.cbs0.6.out
```
