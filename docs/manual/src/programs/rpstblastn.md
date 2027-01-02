<!-- description: Detect conserved domains in six-frame translated contigs or genomes against CDD profiles with LOSAT rpstblastn, -query_gencode, and -outfmt 11 archives. -->

# rpstblastn

`losat rpstblastn` translates nucleotide queries in six frames to find conserved domains in genomes, contigs, or transcripts against a protein profile database such as CDD.

## Synopsis

```bash
losat rpstblastn -query QUERY.fna -db PROFILE_DB [options]
```

With the NCBI names installed (see [Coming from NCBI BLAST+](../from-ncbi-blast.md)): `rpstblastn -query QUERY.fna -db PROFILE_DB [options]`.

## Input

- **Query.** `-query FILE` reads one or more nucleotide FASTA queries (default `-` for stdin), translated as in [blastx](blastx.md) using `-query_gencode N` (default `1`) and `-strand` (`both` default, `plus`, or `minus`). `-query_loc START-STOP` searches a subrange.
- **Database.** `-db NAME` (without extension) names a single-volume or `.pal` multi-volume profile database from [makeprofiledb](makeprofiledb.md), such as CDD (see [rpsblast](rpsblast.md#input)). Databases with different matrices or gap costs can be searched together as in [rpsblast](rpsblast.md#input).

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-query FILE`, `-query_loc START-STOP` | `-`, whole | Nucleotide FASTA query and subrange |
| `-strand STRAND`, `-query_gencode N` | `both`, `1` | Translated strand(s) (`both`, `plus`, `minus`) and genetic code |
| `-comp_based_stats MODE` | `1` | `0`/`F`/`f`/`D`/`d` off (`D`/`d` run as `0`); `1`/`T`/`t` per-frame adjustment; `2`/`3` run as `1` with larger preliminary cutoff. Needs `.freq` (a missing or unreadable file gives NCBI's error) |
| `-use_sw_tback` | off | Smith-Waterman traceback on profile matches (with `-comp_based_stats` `1`–`3`) |
| `-seg yes\|no\|"W L H"`, `-lcase_masking` | `no`, off | SEG filter on translated query; mask lower-case bases |

`-db NAME`, `-evalue E` (`10`), `-max_target_seqs N` (`500`), `-max_hsps N`, `-qcov_hsp_perc P`, `-window_size N` (`40`; `0` one-hit), `-dbsize N`, `-searchsp N`, `-num_threads N` (`1`; `0` = one per volume), `-mt_mode N` (`0` volume, `1` query), `-outfmt FORMAT` (`0`), and `-out FILE` (stdout) work as in [rpsblast](rpsblast.md#common-options). Full list: `losat rpstblastn -help`.

## Output

Writes `-outfmt` `0`–`16`, `18`, and `20` as in [rpsblast](rpsblast.md#output) (custom fields on `6`, `7`, `10`, `20` including frame fields like `qframe`, checked `delim=`, `positive`/`ppos` counting identities, archive `ident` `LOSAT 0.2.0`, LOSAT archive message wording, and `-outfmt 11` feeding [rpsbproc](rpsbproc.md)), using [blastx](blastx.md) frames and nucleotide coordinates with `RPSTBLASTN (LOSAT 0.2.0)` headers. Apart from the differences below, output equals NCBI BLAST+ 2.17.0 `rpstblastn -num_threads 1` at every thread count (NCBI multi-thread runs can differ); see [Output formats](../output-formats.md).

## Differences from NCBI BLAST+

- Inputs that trigger undefined behavior in NCBI are refused ([decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)).
- LOSAT shows every hit with the profile that was hit, in every output format; NCBI BLAST+ looks the hit up again by its ID ([each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)).

## What LOSAT refuses

Not yet supported: `rpstblastn` in LOSAT Web and the `losat` npm package (runs on the command line, in the Rust library and in `pylosat`). Refuses `-query_gencode 32`, `-remote`, `-entrez_query`, `-import_search_strategy`, `-ungapped` without composition-based statistics (at the first searchable batch; with composition-based statistics: NCBI's error), `-sum_stats true` (per query keeping a preliminary alignment; all-invalid runs write NCBI's report), profile databases refused by [rpsblast](rpsblast.md#what-losat-refuses), and `-subject` (NCBI argument error, exit 1). Missing or unreadable `.aux`/`.loo`/`.rps` (or `.freq` with composition-based statistics), bad magic numbers (including 1–3-byte files), and an `.aux` without a matrix name return NCBI's errors (exit 3); full list in [What LOSAT refuses](../refusals.md#rpstblastn).

## Examples

Search contigs against CDD:

<!-- example: rpstblastn-1 -->
```bash
losat rpstblastn -query contigs.fna -db cdd/Cdd -outfmt 6
```

Search the plus strand only and print reading frames:

<!-- example: rpstblastn-2 -->
```bash
losat rpstblastn -query contigs.fna -db cdd/Cdd -strand plus -outfmt "6 qseqid qframe sseqid evalue"
```

## See also

- [rpsblast](rpsblast.md), [rpsbproc](rpsbproc.md), [blastx](blastx.md), [makeprofiledb](makeprofiledb.md), [BLAST databases](../databases.md)
