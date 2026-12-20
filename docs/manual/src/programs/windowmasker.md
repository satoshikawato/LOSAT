# windowmasker

`losat windowmasker` (or `windowmasker`; [Coming from NCBI BLAST+](../from-ncbi-blast.md)) builds genome unit-count files (`-mk_counts`), converts counts across `ascii`, `binary`, `oascii` and `obinary` (`-convert`), and masks nucleotide repeats in FASTA files or BLAST databases (`-ustat`) for [`blastn -window_masker_db`](blastn.md) (or NCBI's published counts for `blastn -window_masker_taxid`) and [`makeblastdb -mask_data`](makeblastdb.md). It matches NCBI `windowmasker` 1.0.0 byte for byte in all four counts formats and eight mask output formats.

## Synopsis

```bash
losat windowmasker -mk_counts -in GENOME.fna -sformat obinary -out GENOME.counts [options]
losat windowmasker -convert -in COUNTS -sformat ascii -out COUNTS.ascii
losat windowmasker -ustat COUNTS [-infmt fasta|blastdb] -in INPUT [options]
```

## Modes and options

- **Counting (`-mk_counts`)**: `-in` takes comma-separated FASTA files, nucleotide databases (`-infmt blastdb`), or a file of FASTA paths (`-fa_list T`); `-in -` names a literal file `-`, not standard input. `-unit` sets `1`–`16` letters (or derives from `-genome_size` or input length via an extra pass). `-sformat` sets `ascii` (default), `binary`, `oascii` or `obinary` (optimized formats bounded by `-smem` MB); `-mem` sets counting memory in MB (fewer MB add passes with identical counts). `-t_low`/`-t_high` bound kept counts; `-t_low_pct`, `-t_extend_pct`, `-t_thres_pct` and `-t_high_pct` apply only when `-out` names a file. `-meta` adds a note; `-checkdup T` logs possible duplicates to standard error alongside `pass 1`, `pass 2`, ... progress lines. Write `binary` counts to `-out FILE` (standard output prepends an extra word that readers reject).
- **Converting (`-convert`)**: converts `-in` (any counts format) to `-out` in `-sformat` (`-smem` bounds optimized memory; `-meta` replaces the note). `binary`, `oascii` and `obinary` match `-mk_counts`; converted `ascii` has no statistics lines.
- **Masking (`-ustat COUNTS`)**: reads `-in` (default `-` standard input) as `-infmt` `fasta` (default), `blastdb` (all volumes) or `seqids` (stops with NCBI's error), writing `-out` (default `-`) in `-outfmt` `interval` (default, 0-based inclusive `START - END`), `fasta` (lowercase), `seqloc_asn1_text`, `seqloc_asn1_bin`, `seqloc_xml`, `maskinfo_asn1_text`, `maskinfo_asn1_bin` or `maskinfo_xml` (Seq-id priority and `makeblastdb -mask_data` input match [`dustmasker`](dustmasker.md#output)). `-parse_seqids` parses FASTA Seq-ids; `-window` and `-t_thres`/`-t_extend`/`-t_high`/`-t_low` override counts; `-t_*_pct` read `##pct:` lines (warning on standard error if absent); `-set_t_high`/`-set_t_low` score units outside `-t_high`/`-t_low`; `-dust T` (default `F`) adds DUST at `-dust_level` (default `20`). For every option: `losat windowmasker -help`.

### Filtering with `-ids` and `-exclude_ids`

`-ids FILE` processes matching sequences (one id per line); `-exclude_ids FILE` processes all others, omitting unselected sequences.

- **Text matching (default)**: case-sensitively matches the first word of NCBI's title or its `|`-separated parts (`&amp;` stays raw; only trailing dots and spaces are dropped; `tpg`/`tpe`/`tpd` prepend `TPA: `; untitled database sequences use the capitalized `taxdb` scientific name, or `No definition line found`).
- **Seq-id matching (`-text_match F`, `-infmt blastdb` only)**: matches Seq-ids (`gb|AB000001.1|`, `AB000001.1`) case-insensitively (except PDB chains), requiring matching versions (`AB000001` != `AB000001.1`) and name presence (`P12345` != `sp|P12345|ABC_HUMAN`). Bare FASTA words under `-parse_seqids` are `lcl|rec1`; unparsed databases assign `gnl|BL_ORD_ID|1`, `gnl|BL_ORD_ID|2`, ... from the second sequence (`gnl|BL_ORD_ID|0` matches none). Invalid Seq-ids log an error to standard error and are skipped (if none parses, every sequence is masked). In `-outfmt seqloc_*` or `maskinfo_*`, listed accessions seed NCBI's type/case table (for example, DDBJ `AB000001.1` causes `gb|AB000001.1|` and same-shape GenBank/EMBL/DDBJ accessions to output as DDBJ, and names take the list's case).

## Differences from NCBI BLAST+

Closing an output pipe early ends with `BLAST failed to write output` (exit status 6) instead of signal 141 ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)). An empty id line in `-ids` or `-exclude_ids` without `-text_match F` (leading space/tab, or `>` or `|`) prints `bad id: ...: ignoring` and is skipped without crashing ([Differences](../differences.md#windowmasker-an-empty-id-in--ids-or--exclude_ids)).

## What LOSAT refuses

- Undefined counts files (such as `ascii` units above 16 letters); `-mk_counts` without an unambiguous unit (all `N`, or empty selection with `-unit`, where NCBI prints `0/0`); `-mk_counts -infmt seqids` (remote fetch); nucleotide FASTA records packing 4,294,967,293 bases or more into one piece (such as 4,294,967,293 contiguous `A`/`C`/`G`/`T` bases; other 4,294,967,296+ records read as in NCBI); and `-mk_counts` or `-convert` of 1–3-letter units to `oascii`/`obinary` when `-smem` is a multiple of `65536`. See [What LOSAT refuses](../refusals.md#windowmasker).

## Examples

```bash
losat windowmasker -mk_counts -in genome.fna -sformat obinary -out genome.counts
losat windowmasker -convert -in genome.counts -sformat ascii -out genome.counts.txt
losat windowmasker -ustat genome.counts -in genome.fna -dust T
losat windowmasker -ustat genome.counts -in genome.fna -parse_seqids -outfmt maskinfo_asn1_text
losat windowmasker -ustat genome.counts -infmt blastdb -in genome_db
losat blastn -query reads.fna -subject genome.fna -window_masker_db genome.counts
```

## See also

- [dustmasker](dustmasker.md), [makeblastdb](makeblastdb.md), [blastn](blastn.md) (`-window_masker_db`)
