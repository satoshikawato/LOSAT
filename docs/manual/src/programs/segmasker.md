<!-- description: Apply SEG low-complexity masking to protein FASTA or BLAST databases with LOSAT segmasker, adjusting -window, -locut, -hicut, and ASN.1 mask formats. -->

# segmasker

`losat segmasker` (`segmasker` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) masks low-complexity regions in protein FASTA files or BLAST databases using SEG, matching NCBI `segmasker` 1.0.0 byte for byte across all eight output formats. Like NCBI `segmasker`, it runs the `blastp`/`blastx` SEG filter without merging overlapping segments.

## Synopsis

```bash
losat segmasker -in SEQUENCES.faa [options]
losat segmasker -infmt blastdb -in DB [options]
```

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-in` / `-infmt` | `-` / `fasta` | Input protein FASTA (`-` reads standard input) or database (`blastdb`, all volumes). |
| `-out` / `-outfmt` | `-` / `interval` | Output file and format: `interval` (definition line, then 0-based inclusive `START - END` lines), `fasta` (lowercase), `seqloc_asn1_text`, `seqloc_asn1_bin`, `seqloc_xml`, `maskinfo_asn1_text`, `maskinfo_asn1_bin` or `maskinfo_xml` (Seq-id priority and `makeblastdb -mask_data` input match [`dustmasker`](dustmasker.md#output)). |
| `-window` / `-locut` / `-hicut` | `12` / `2.2` / `2.5` | SEG window length, low cutoff and high cutoff. |
| `-parse_seqids` | off | Parse protein FASTA Seq-ids so the output names sequences by them; use it for a database built with `makeblastdb -parse_seqids`. |

For every option: `losat segmasker -help`.

## Differences from NCBI BLAST+

Closing an output pipe early ends immediately with `BLAST failed to write output` (exit status 6) instead of signal 141 ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)); database errors keep NCBI's message and diagnostic codes without NCBI's C++ source paths and function headers ([Wording of messages](../differences.md#wording-of-messages)).

## What LOSAT refuses

`segmasker` runs every `-help` option and refuses ([What LOSAT refuses](../refusals.md)): everything [`dustmasker`](dustmasker.md#what-losat-refuses) refuses for a database or an output (titles, definition lines with bytes NCBI reads as `#`, `taxdb.btd`, `seqloc_*` and buffered `maskinfo_*` writes), plus protein databases with residue bytes above `127` (`makeblastdb` writes `0`–`27`; NCBI's SEG reads larger bytes as negative numbers).

## Examples

```bash
losat segmasker -in proteins.faa
losat segmasker -in proteins.faa -outfmt fasta
losat segmasker -in proteins.faa -window 8 -locut 1.5 -hicut 1.8
losat segmasker -in proteins.faa -parse_seqids -outfmt maskinfo_asn1_text
losat makeblastdb -in proteins.faa -dbtype prot -out proteins_db
losat segmasker -infmt blastdb -in proteins_db
```

## See also

- [dustmasker](dustmasker.md), [convert2blastmask](convert2blastmask.md), [makeblastdb](makeblastdb.md), [blastp](blastp.md) (`-seg`)
