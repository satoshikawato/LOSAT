<!-- description: Run your first LOSAT blastn, blastp, and makeblastdb commands with tabular -outfmt 6 or 7 custom columns, stdin, compressed FASTA, and -num_threads. -->

# Quick start

Requires `losat` on `PATH` ([Installation](installation.md)). Syntax: `losat <program> [options]` (`losat <program> -help` lists options). Examples use nucleotide (`query.fna`, `subject.fna`) and protein (`query.faa`, `subject.faa`) FASTA files.

## 1. Nucleotide FASTA (`blastn`)

Compares `-query` with `-subject` directly (no database build). `-outfmt 6` writes tab-separated alignments; default `-task megablast` finds close matches (add `-task blastn` for distant matches):

<!-- example: quick-start-1 -->
```bash
losat blastn -query query.fna -subject subject.fna -outfmt 6
```

## 2. Protein FASTA (`blastp`)

`-evalue 1e-5` keeps alignments with E-value `<= 1e-5` (`blastx`, `tblastn`, and `tblastx` take `-query` and `-subject` the same way):

<!-- example: quick-start-2 -->
```bash
losat blastp -query query.faa -subject subject.faa -evalue 1e-5 -outfmt 6
```

## 3. Build and search a database (`makeblastdb`)

`makeblastdb` writes the same files as NCBI's `makeblastdb` (`-dbtype` is `prot` or `nucl`; `-out` sets the `-db` name; omitting `-logfile` prints a build summary). Search programs read LOSAT and NCBI BLAST+ databases, including NCBI's distributed databases ([BLAST databases](databases.md)):

<!-- example: quick-start-3 -->
```bash
losat makeblastdb -in subject.faa -dbtype prot -out subject_db -logfile makeblastdb.log
losat blastp -query query.faa -db subject_db -evalue 1e-5 -outfmt 6
```

## 4. Tabular output (`-outfmt 6`, `7`)

Each `-outfmt 6` line is one HSP with 12 columns in order:

| Column | Meaning |
|:---|:---|
| 1. `qaccver` | Query sequence ID |
| 2. `saccver` | Subject sequence ID |
| 3. `pident` | Percent identity |
| 4. `length` | Alignment length |
| 5. `mismatch` | Mismatches |
| 6. `gapopen` | Gap openings |
| 7. `qstart` | Query start |
| 8. `qend` | Query end |
| 9. `sstart` | Subject start |
| 10. `send` | Subject end |
| 11. `evalue` | Expect value |
| 12. `bitscore` | Bit score |

In nucleotide searches, `sstart > send` indicates a minus-strand subject match. `-outfmt 7` adds comment lines (program, query, database, fields):

<!-- example: quick-start-4 -->
```bash
losat blastn -query query.fna -subject subject.fna -outfmt 7
```

Quote field names after the format number to customize columns ([Output formats](output-formats.md) covers pairwise text, XML, JSON, SAM, and others):

<!-- example: quick-start-5 -->
```bash
losat blastn -query query.fna -subject subject.fna -outfmt "6 qseqid sseqid pident length evalue bitscore"
```

## 5. Standard input and compressed files

Search programs read stdin with `-query -` and decompress `.gz`, `.bz2`, and `.zst` filenames automatically:

<!-- example: quick-start-6 -->
```bash
cat query.fna | losat blastn -query - -subject subject.fna -outfmt 6
```

## 6. Threads

`-num_threads` sets the number of threads (default `1`); the output is the same at every thread count ([Threads, speed and memory](performance.md)):

```bash
losat blastp -query query.faa -db subject_db -num_threads 4 -outfmt 6
```

## Next

See [Coming from NCBI BLAST+](from-ncbi-blast.md) for NCBI command shims, the program pages for every option, and [Troubleshooting](troubleshooting.md) for errors.
