<!-- description: Convert lowercase-masked FASTA or interval records into ASN.1 masks for makeblastdb -mask_data with LOSAT convert2blastmask; also outputs XML or intervals. -->

# convert2blastmask

`losat convert2blastmask` (`convert2blastmask` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) converts lower-case masked FASTA or interval records into masking files for [`makeblastdb -mask_data`](makeblastdb.md), matching NCBI `convert2blastmask` 2.17.0 byte for byte.

## Synopsis

```bash
losat convert2blastmask -in MASKED.fna -masking_algorithm NAME -masking_options TEXT [options]
```

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-in` / `-out` | `-` / `-` | Masked FASTA input (lower-case regions or `FROM - TO` interval lines, the form `-outfmt interval` writes, so they can be edited by hand) and output file (`-` for standard input/output). |
| `-outfmt` | `maskinfo_asn1_text` | `maskinfo_asn1_text` or `maskinfo_asn1_bin` (input of `makeblastdb -mask_data`) or `maskinfo_xml`, storing the algorithm and `-masking_options` (`blastdbcmd -info` shows the algorithm name, or in its place the `makeblastdb -mask_id` if one was given, and the options), or `interval` (0-based inclusive `FROM - TO`). |
| `-masking_algorithm` | required | `dust`, `seg`, `windowmasker`, `repeat` or `other`. |
| `-masking_options` | required | Free-text masking description (such as the command line). |
| `-parse_seqids` | off | Parse input FASTA Seq-ids for `makeblastdb -parse_seqids`. |

For every option: `losat convert2blastmask -help`.

## Differences from NCBI BLAST+

Bytes outside visible ASCII in `-masking_options` or parsed Seq-ids become `#` with NCBI's per-byte error, as in NCBI. Closing an output pipe early, or a failed `-outfmt interval` write (which runs to the end as in NCBI), ends with `BLAST failed to write output` (exit status 6) instead of signal 141 or status 0 ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)).

## What LOSAT refuses

`convert2blastmask` runs every `-help` option and refuses ([What LOSAT refuses](../refusals.md)): masking objects LOSAT's serial writer cannot encode as NCBI does; failed writes of buffered `maskinfo_*` output (8,191 bytes or more to `-out`, or at least standard output's buffer size, as in [`dustmasker`](dustmasker.md#what-losat-refuses)); and nucleotide FASTA records packing 4,294,967,293 bases or more into one piece (such as 4,294,967,293 contiguous `A`/`C`/`G`/`T` bases; records of 4,294,967,296 letters or more otherwise read as in NCBI).

## Examples

```bash
losat convert2blastmask -in masked.fna -masking_algorithm other -masking_options "my masker" -outfmt interval
losat convert2blastmask -in masked.fna -parse_seqids -masking_algorithm other -masking_options "my masker" -out masked.asnt
losat makeblastdb -in masked.fna -dbtype nucl -parse_seqids -mask_data masked.asnt -mask_id my_masker -out masked_db
losat blastdbcmd -db masked_db -entry all -outfmt "%a %m100"
```

## See also

- [dustmasker](dustmasker.md), [segmasker](segmasker.md), [makeblastdb](makeblastdb.md), [BLAST databases](../databases.md)
