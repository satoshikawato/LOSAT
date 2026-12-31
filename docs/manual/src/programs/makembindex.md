<!-- description: LOSAT makembindex builds MegaBLAST word indexes (.idx, .shd) for nucleotide BLAST databases used by blastn -use_index true, with -nmer and -db_mask. -->

# makembindex

`losat makembindex` (`makembindex` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) builds MegaBLAST word indexes for nucleotide BLAST databases (`blastn -task megablast -use_index true`), matching NCBI `makembindex` 2.17.0 byte for byte. LOSAT `blastn` searches with the index and gives NCBI's output (two-hit searches included), keeps using the index across all query batches when only some volumes are indexed, where NCBI BLAST+ loses some hits after its first query batch ([Differences](../differences.md#blastn--use_index-true-with-an-index-of-only-some-volumes)), and with `-db_hard_mask` reports unmasked alignments identically at every `-num_threads` ([Differences](../differences.md#blastn--use_index-true-with--db_hard_mask)).

## Synopsis

```bash
losat makembindex -input DATABASE [options]
```

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-input` | none | Nucleotide database or alias (indexes each volume); with `-old_style_index true -iformat fasta`, FASTA file or standard input when omitted (lower-case bases masked out). |
| `-nmer` / `-volsize` | `12` / `1536` | Word length (`8`–`15`; `-nmer 12` writes a 64 MB word table per volume) / max index volume size in MB. |
| `-db_mask` / `-show_filters` | none / off | Numeric masking algorithm id to exclude (names like `dust` fail, except [`makeblastdb -gi_mask`](makeblastdb.md#gi-indexed-masks) `-gi_mask_name` names on 1-volume databases; multi-volume GI-mask builds fail with `unrecognized filter algorithm id` unless `-old_style_index true -iformat blastdb` is used) / list algorithms and exit. |
| `-legacy` | `true` | Format read by `blastn -use_index`; `false` writes the newer format with `-stride` and `-ws_hint`. |
| `-stride` / `-ws_hint` | `5` / `28` | With `-legacy false`: stored position step and expected word size (values below `-nmer + -stride - 1` raise to it with a warning). |
| `-idmap` | `false` | Write `VOLUME.00.idx.map` per index volume with the first word of each sequence's NCBI title (or first word of `taxdb` scientific name when untitled with a tax id, else `No`). |
| `-old_style_index` / `-output` | `false` / none | Deprecated single-index mode writing `OUTPUT.00.idx`, `OUTPUT.01.idx`, ... (`-output` is ignored with a warning when `false`). |
| `-iformat` / `-stat` | `blastdb` (`fasta` old style) / none | Input format / file recording word-list sizes. |

`makembindex` runs every option of `-help` (`-xmlhelp` on the command line only); for every option: `losat makembindex -help`.

## Output

Beside each database volume, `makembindex` writes `VOLUME.00.idx`, `VOLUME.01.idx`, ... (at most `-volsize` MB each), `VOLUME.shd` (sequence and index-volume counts; omitted under `-old_style_index true`) and, with `-idmap true`, `VOLUME.00.idx.map`. Standard error logs `creating NAME...done` per file and a last `creating NAME...removed (empty)` line, which writes no file.

## Differences from NCBI BLAST+

Unwritable index files, `-stat` or `-show_filters` output (full disk or closed pipe) end with `BLAST failed to write output` (exit status 6) instead of status 0 or signal 141 ([Differences](../differences.md#a-write-that-fails-a-closed-pipe-memory)).

## What LOSAT refuses

- `-legacy false` with `-stride` above `-ws_hint - -nmer + 1` (such as `-stride 20` at `-ws_hint 28` and `-nmer 12`) or `-stride` `32768` or more; index volumes exceeding 4 GiB of packed sequences (`-volsize` around `18,000`+ and over 16 Gbp in one volume); the database `#`-byte definition-line and empty/damaged `taxdb.btd` refusals of [`dustmasker`](dustmasker.md#what-losat-refuses); damaged database sequences without letters; nucleotide FASTA records packing 4,294,967,293 bases or more into one piece (other 4,294,967,296+ records read as in NCBI); and under `-old_style_index true`, FASTA records of `4,294,914,101` letters or more (modulo `2^32`). See [What LOSAT refuses](../refusals.md).

## Examples

```bash
losat makeblastdb -in genome.fna -dbtype nucl -out genome
losat makembindex -input genome
losat dustmasker -in genome.fna -outfmt maskinfo_asn1_bin -out genome.dust.asnb
losat makeblastdb -in genome.fna -dbtype nucl -mask_data genome.dust.asnb -out genome
losat makembindex -input genome -show_filters
losat makembindex -input genome -db_mask 11
```

## See also

- [makeblastdb](makeblastdb.md), [dustmasker](dustmasker.md), [blastn](blastn.md), [BLAST databases](../databases.md)
