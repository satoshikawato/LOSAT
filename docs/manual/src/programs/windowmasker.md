<!-- description: Count genome units and mask repeats in FASTA or BLAST databases with LOSAT windowmasker (-mk_counts, -convert, -ustat) for blastn and makeblastdb. -->

# windowmasker

`losat windowmasker` (`windowmasker` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) makes a genome's unit-counts file (`-mk_counts`), converts it between `ascii`, `binary`, `oascii` and `obinary` (`-convert`), and masks the repeats of nucleotide FASTA files or BLAST databases with a counts file (`-ustat`), its own or one NCBI publishes for many genomes (the files `blastn -window_masker_taxid` reads). Counts go to [`blastn -window_masker_db`](blastn.md), masks to [`makeblastdb -mask_data`](makeblastdb.md). It matches NCBI `windowmasker` 1.0.0 byte for byte in all four counts formats and eight mask output formats.

## Synopsis

```bash
losat windowmasker -mk_counts -in GENOME.fna -sformat obinary -out GENOME.counts [options]
losat windowmasker -convert -in COUNTS -sformat ascii -out COUNTS.ascii
losat windowmasker -ustat COUNTS [-infmt fasta|blastdb] -in INPUT [options]
```

## Modes and options

- **Counting (`-mk_counts`)**: `-in` takes comma-separated FASTA files, nucleotide databases (`-infmt blastdb`), or a file of FASTA paths (`-fa_list T`); `-in -` names a literal file `-`, not standard input. `-unit` sets `1`–`16` letters (or derives from `-genome_size` or input length via an extra pass). `-sformat` sets `ascii` (default), `binary`, `oascii` or `obinary` (optimized: `blastn -window_masker_db` reads them fastest; `-smem` MB bounds their memory); `-mem` sets counting memory in MB (fewer MB add passes with identical counts). `-t_low`/`-t_high` bound kept counts; `-t_low_pct`, `-t_extend_pct`, `-t_thres_pct` and `-t_high_pct` set the four thresholds' percentages, only when `-out` names a file. `-ids`/`-exclude_ids` choose the sequences as in masking; `-meta` adds a note; `-checkdup T` logs possible duplicates to standard error alongside `pass 1`, `pass 2`, ... progress lines. Write `binary` counts to `-out FILE` (standard output prepends an extra word that readers reject).
- **Converting (`-convert`)**: converts `-in` (any counts format) to `-out` in `-sformat` (`-smem` bounds optimized memory; `-meta` replaces the note). `binary`, `oascii` and `obinary` match `-mk_counts`; converted `ascii` has no statistics lines.
- **Masking (`-ustat COUNTS`)**: reads `-in` (default `-` standard input) as `-infmt` `fasta` (default), `blastdb` (all volumes) or `seqids` (stops with NCBI's error), writing `-out` (default `-`) in `-outfmt` `interval` (default, 0-based inclusive `START - END`), `fasta` (lowercase), `seqloc_asn1_text`, `seqloc_asn1_bin`, `seqloc_xml`, `maskinfo_asn1_text`, `maskinfo_asn1_bin` or `maskinfo_xml` (Seq-id priority and `makeblastdb -mask_data` input match [`dustmasker`](dustmasker.md#output)). `-parse_seqids` parses FASTA Seq-ids so the output names sequences by them (use it for a database built with `makeblastdb -parse_seqids`); `-window` and the scores `-t_thres` (starts masking), `-t_extend` (extends it), `-t_high`/`-t_low` (bound the unit scores) override the counts file's; `-t_*_pct` read `##pct:` lines (warning on standard error if absent); `-set_t_high`/`-set_t_low` score units outside `-t_high`/`-t_low`; `-dust T` (default `F`) adds DUST at `-dust_level` (default `20`). For every option: `losat windowmasker -help`.

### Filtering with `-ids` and `-exclude_ids`

`-ids FILE` processes matching sequences (one id per line); `-exclude_ids FILE` processes all others, omitting unselected sequences.

- **Text matching (default)**: case-sensitively matches the first word of NCBI's title or its `|`-separated parts (`&amp;` stays raw; only trailing dots and spaces are dropped; `tpg`/`tpe`/`tpd` prepend `TPA: `; untitled database sequences with a tax id use the `taxdb` scientific name with its first letter in upper case, or `No definition line found` without it).
- **Seq-id matching (`-text_match F`, `-infmt blastdb` only)**: matches Seq-ids (`gb|AB000001.1|`, `AB000001.1`) case-insensitively (except PDB chains), requiring matching versions (`AB000001` != `AB000001.1`); an accession alone does not match an id stored with a name (`P12345` does not match `sp|P12345|ABC_HUMAN`). A database built with `makeblastdb -parse_seqids` stores a bare FASTA id such as `rec1` as `lcl|rec1`; unparsed databases assign `gnl|BL_ORD_ID|1`, `gnl|BL_ORD_ID|2`, ... from the second sequence (`gnl|BL_ORD_ID|0` matches none). Invalid Seq-ids log an error to standard error and are skipped (if none parses, every sequence is masked). In `-outfmt seqloc_*` or `maskinfo_*`, the list decides how ids are written (for example, DDBJ `AB000001.1` causes `gb|AB000001.1|` and every GenBank, EMBL or DDBJ accession with the same letters, digit count and version to output as DDBJ, and names take the list's case).

## Differences from NCBI BLAST+

Closing an output pipe early ends with `BLAST failed to write output` (exit status 6) instead of signal 141 ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)). An empty id line in `-ids` or `-exclude_ids` without `-text_match F` (leading space/tab, or `>` or `|`) prints `bad id: ...: ignoring` and is skipped without crashing ([Differences](../differences.md#windowmasker-an-empty-id-in--ids-or--exclude_ids)).

## What LOSAT refuses

- Undefined counts files (such as `ascii` units above 16 letters); `-mk_counts` without an unambiguous unit (all `N`, or empty selection with `-unit`); `-mk_counts -infmt seqids`; nucleotide FASTA records packing 4,294,967,293 bases or more into one piece (such as 4,294,967,293 contiguous `A`/`C`/`G`/`T` bases; other 4,294,967,296+ records read as in NCBI); and `-mk_counts` or `-convert` of 1–3-letter units to `oascii`/`obinary` when `-smem` is a multiple of `65536`. See [What LOSAT refuses](../refusals.md#windowmasker).

## Examples

```bash
losat windowmasker -mk_counts -in genome.fna -sformat obinary -out genome.counts
losat windowmasker -convert -in genome.counts -sformat ascii -out genome.counts.txt
losat windowmasker -ustat genome.counts -in genome.fna -dust T
losat windowmasker -ustat genome.counts -in genome.fna -parse_seqids -outfmt maskinfo_asn1_text
losat makeblastdb -in genome.fna -dbtype nucl -out genome_db
losat windowmasker -ustat genome.counts -infmt blastdb -in genome_db
losat blastn -query reads.fna -subject genome.fna -window_masker_db genome.counts
```

## See also

- [dustmasker](dustmasker.md), [makeblastdb](makeblastdb.md), [blastn](blastn.md) (`-window_masker_db`)
