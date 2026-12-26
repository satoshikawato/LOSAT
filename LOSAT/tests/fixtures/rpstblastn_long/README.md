# `rpstblastn_long/`: frozen rows of the RPSTBLASTN long-query search

`lq.6.out` and `lq.0.out`: NCBI BLAST+ 2.17.0's output (`-outfmt 6` and `-outfmt 0`) of
`tests/rpstblastn_long_query.rs`: RPSTBLASTN on a query of 15,003,000 nt, whose translated frames are longer than
NCBI's chunk (`MAX_DBSEQ_LEN`, 5,000,000 residues), with back-translated copies of the profiles of `rps_mini` across
the first chunk edge of two frames and far from it. The test writes its inputs itself: `lq.fna` with a fixed PRNG (the
`SEED` in the test) and `rps_mini` inflated from `tests/db_search/rps`; `RPSTBLASTN_LONG_DIR=<dir>` keeps them in
`<dir>`. Frozen in that folder with NCBI's own rpstblastn (`BLAST_USAGE_REPORT=false`):

```
rpstblastn -query lq.fna -db rps_mini -outfmt 6 -num_threads 1 > lq.6.out
rpstblastn -query lq.fna -db rps_mini -outfmt 0 -num_threads 1 > lq.0.out
```

NCBI's `-outfmt 6` rows at `-num_threads 4` are the same. The test compares outfmt 0 in LOSAT's words
(`wording::losat_output_bytes`).

sha256:

```
2905eb6e9234a120a63d94eafcab7a499d68c20fbbd3e144a21447b32be4cf82  lq.6.out
e59a05248781e0b1db8ae3c57b74d1421d2563a9ad7cdf496afab09aa05c1073  lq.0.out
```
