# Rows past the stored outfmt 0 (results.spec.ts, "subjects 251 to 260 past the stored outfmt 0")

- `query.fa`: RefSeq NR_102783.2, the 16S example's query.
- `subjects.fa.gz`: the first 260 records of RefSeq's `bacteria.16SrRNA.fna` (fetched 2026-12-22): `awk '/^>/{n++} n<=260' bacteria.16SrRNA.fna | gzip -9n`.
- `ncbi-blastn-subjects-251-260.txt.gz`: NCBI BLAST+ 2.17.0, run locally: `BLAST_USAGE_REPORT=false blastn -query query.fa -subject subjects.fa -outfmt 0 -num_alignments 260`; its lines from the 251st line that starts with `>` to the line before the first `Lambda`, `gzip -9n`.
- `ncbi-blastdbcmd-2.17.0.txt.gz` (sequence-download.spec.ts, the -db counterpart of "subjects 251 to 260"): NCBI BLAST+ 2.17.0, run locally with `BLAST_USAGE_REPORT=false`, on `past_ps` = `makeblastdb -in subjects.fa -dbtype nucl -parse_seqids -out past_ps`: each command after `$ ` (`blastdbcmd -db past_ps -entry` of the subjects 260 to 250 of `blastn -query query.fa -db past_ps -outfmt 6`, then `-entry <id> -range <from>-<to>` of each of their HSPs), then its standard output; `gzip -9n`.
