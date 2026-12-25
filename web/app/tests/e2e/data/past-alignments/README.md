# Rows past the stored outfmt 0 (results.spec.ts, "subjects 251 to 260 past the stored outfmt 0")

- `query.fa`: RefSeq NR_102783.2, the 16S example's query.
- `subjects.fa.gz`: the first 260 records of RefSeq's `bacteria.16SrRNA.fna` (fetched 2026-12-22): `awk '/^>/{n++} n<=260' bacteria.16SrRNA.fna | gzip -9n`.
- `ncbi-blastn-subjects-251-260.txt.gz`: NCBI BLAST+ 2.17.0, run locally: `BLAST_USAGE_REPORT=false blastn -query query.fa -subject subjects.fa -outfmt 0 -num_alignments 260`; its lines from the 251st line that starts with `>` to the line before the first `Lambda`, `gzip -9n`.
