<!-- description: LOSAT rpsbproc turns rpsblast and rpstblastn archives into conserved-domain, superfamily, site, and motif annotations using NCBI CDD data files. -->

# rpsbproc

`losat rpsbproc` turns RPS-BLAST output into conserved-domain, site, and motif annotations using NCBI's Conserved Domain Database (CDD) data files, matching NCBI `rpsbproc` 0.5.1 (stderr banner: `Post-RPSBLAST Processing Utility (LOSAT 0.2.0)` instead of `v0.5.1`).

## Synopsis

```bash
losat rpsbproc -i ARCHIVE.asn -d DATA_DIR [options]
```

With the NCBI names installed ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `rpsbproc -i ARCHIVE.asn -d DATA_DIR [options]`.

## Input

1. **Archive (or XML).** Reads ASN.1 text archives from `rpsblast -outfmt 11` or `rpstblastn -outfmt 11` (LOSAT's or NCBI's, one per query batch) via `-i FILE` or stdin, or `-outfmt 5` XML (with NCBI's deprecation warning):

```bash
losat rpsblast -query proteins.faa -db Cdd -evalue 0.01 -outfmt 11 | losat rpsbproc -d cdd_data -t doms -m rep -f
```

2. **CDD data files.** Six files from `ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/` matching the searched CDD release: `cddid.tbl`, `cdtrack.txt`, `family_superfamily_links`, `cddannot.dat`, `cddannot_generic.dat`, `bitscore_specific.txt`. Pass their folder, or the folder that holds them in `data`, to `-d DIR` (`DIR/data` is used first if it holds `cddid.tbl`); without `-d`, `./data`, `.`, and `data` beside the executable are checked.

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-i FILE`, `-o FILE` | stdin, stdout | Input `-outfmt 11` archive (or `-outfmt 5` XML) and output file |
| `-d DIR` | `./data`, `.`, `data` beside the executable | Folder with the six CDD data files |
| `-t doms\|feats\|both` | `both` | Print `DOMAINS`, `SITES` + `MOTIFS`, or all three |
| `-m rep\|std\|full` | `rep` | Concise (`rep`), standard (`std`), or all (`full`) hits; specific and non-specific hits classified as in NCBI |
| `-f` | off | Add `SUPERFAMILIES` |
| `-e E` | `0.01` | Header E-value (archives keep search `-evalue` hits; XML drops hits above `E`) |
| `-q` | off | Suppress stderr progress (banner still shown) |

All options: `losat rpsbproc -help`.

## Output

Writes NCBI's tab-delimited report (not an `-outfmt` format; [Output formats](../output-formats.md)): a column header, `SESSION` per batch, and `QUERY` per query with `DOMAINS` (plus `SUPERFAMILIES`, `SITES`, `MOTIFS` when selected). Nucleotide queries (`rpstblastn`) classify each frame separately (`Query_1[-2]`, plus-strand positions) and print `DOMAINS` even with zero hits.

Messages and exit statuses match NCBI: `2` data files, `3` input file, `4` output file, `5` input data. Non-pipe report write failures (full disk) drop remaining output, finish the run, and exit `6` with `BLAST failed to write output` (NCBI exits `0`); a closed pipe on the report or stderr stops immediately with exit `6` (`BLAST failed to write output` if stderr is open; [Differences from NCBI BLAST+](../differences.md#a-write-that-fails-a-closed-pipe-memory)).

## Differences from NCBI BLAST+

- **Tied query hits** (equal E-value and bit score) keep input order, which can alter tie order and `Specific` assignment ([Differences from NCBI BLAST+](../differences.md#rpsbproc-hits-that-tie)).
- **Where NCBI `rpsbproc` reads memory it should not, or its result depends on the machine**, LOSAT refuses the input or computes the value without the undefined step ([decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)).

## What LOSAT refuses

Inputs where NCBI reads past buffers or crashes—such as motif checks reading bytes past a site, sites outside the query, and archives with parts LOSAT does not read (such as Seq-align segments other than `Dense-seg`, `Std-seg`, `Packed-seg`)—plus `[datafiles]` registry entries. Full list: [What LOSAT refuses](../refusals.md#rpsbproc).

## Examples

Concise domain hits with superfamilies:

<!-- example: rpsbproc-1 -->
```bash
losat rpsbproc -i hits.asn -d cdd_data -t doms -m rep -f
```

Standard domains, sites, and motifs from stdin:

<!-- example: rpsbproc-2 -->
```bash
cat hits.asn | losat rpsbproc -d cdd_data -t both -m std
```

## See also

- [rpsblast](rpsblast.md), [rpstblastn](rpstblastn.md), [Output formats](../output-formats.md), [Coming from NCBI BLAST+](../from-ncbi-blast.md)
