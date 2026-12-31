<!-- description: LOSAT dustmasker masks low-complexity nucleotide regions in FASTA or BLAST databases with symmetric DUST, tuning -window, -level, -linker, and ASN.1 output. -->

# dustmasker

`losat dustmasker` (`dustmasker` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) masks low-complexity regions in nucleotide FASTA inputs or BLAST databases using symmetric DUST, matching NCBI `dustmasker` 1.0.0 byte for byte in all nine output formats.

## Synopsis

```bash
losat dustmasker -in SEQUENCES.fna [options]
losat dustmasker -infmt blastdb -in DB [options]
```

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-in` / `-infmt` | `-` / `fasta` | Input FASTA (`-` reads standard input) or nucleotide database (`blastdb`, all volumes). |
| `-out` / `-outfmt` | `-` / `interval` | Output file (`-` writes standard output) and output format (table below). |
| `-window` / `-level` / `-linker` | `64` / `20` / `1` | DUST window length / subwindow score threshold / merge distance for nearby intervals. |
| `-parse_seqids` | off | Parse FASTA Seq-ids so the output names sequences by them (`lcl\|name`, accessions); use it for a database built with `makeblastdb -parse_seqids`. |
| `-hard_masking` | off | With `-outfmt fasta`, write `N` instead of lower case. |

For every option: `losat dustmasker -help`.

## Output

| Format | What you get |
| --- | --- |
| `interval` / `acclist` | Definition line followed by 0-based inclusive `START - END` lines / tab-separated definition line, start and end per interval. |
| `fasta` | Sequences with masked bases in lower case (`N` with `-hard_masking`). |
| `seqloc_asn1_text`, `seqloc_asn1_bin`, `seqloc_xml` | Seq-loc objects. Sequences with multiple Seq-ids use their non-zero GI, else first accession-type id (GenBank, RefSeq, Swiss-Prot, ...), else first Seq-id (also in `maskinfo_*`). |
| `maskinfo_asn1_text`, `maskinfo_asn1_bin`, `maskinfo_xml` | Masking information with algorithm and options (`maskinfo_asn1_*` feed [`makeblastdb -mask_data`](makeblastdb.md)). |

## Differences from NCBI BLAST+

Closing an output pipe early ends immediately with `BLAST failed to write output` (exit status 6) instead of signal 141 ([Differences](../differences.md#a-write-that-fails-a-closed-pipe-memory), [record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)).

## What LOSAT refuses

`dustmasker` runs every `-help` option and refuses ([What LOSAT refuses](../refusals.md)):

- Nucleotide FASTA records packing 4,294,967,293 bases or more into one piece (such as 4,294,967,293 contiguous `A`/`C`/`G`/`T` bases, where NCBI crashes; other records of 4,294,967,296 letters or more read as in NCBI).
- Database titles with an unrecognizable text encoding, database definition lines with bytes NCBI reads as `#`, or database sequences whose tax id reads an empty `taxdb.btd` or a damaged `taxdb.btd` past NCBI's file mapping.
- Failed writes of `seqloc_*` output, or of `maskinfo_*` output large enough to flush before stream close (8,191 bytes or more to `-out`, or at least standard output's buffer: 4,096 bytes on `/dev/full` or library/LOSAT Web runs, 4,097 for `maskinfo_asn1_text`; smaller failed `maskinfo_*` writes report the failed close and end with status 6 or the input's error).

## Examples

```bash
losat dustmasker -in genome.fna
losat dustmasker -in genome.fna -outfmt fasta
losat dustmasker -in genome.fna -window 32 -level 15
losat dustmasker -in genome.fna -parse_seqids -outfmt maskinfo_asn1_text
losat makeblastdb -in genome.fna -dbtype nucl -out genome_db
losat dustmasker -infmt blastdb -in genome_db
```

## See also

- [segmasker](segmasker.md), [convert2blastmask](convert2blastmask.md), [makeblastdb](makeblastdb.md), [blastn](blastn.md) (`-dust`)
