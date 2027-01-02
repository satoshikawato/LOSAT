<!-- description: Find conserved domains in protein queries against CDD or custom PSSMs with LOSAT rpsblast (RPS-BLAST), composition stats, threading, and rpsbproc archives. -->

# rpsblast

`losat rpsblast` searches protein queries against a profile (PSSM) database such as NCBI's Conserved Domain Database (CDD) to find conserved domains.

## Synopsis

```bash
losat rpsblast -query QUERY.faa -db PROFILE_DB [options]
```

With the NCBI names installed ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `rpsblast -query QUERY.faa -db PROFILE_DB [options]`.

## Input

- **Query.** `-query FILE` reads protein FASTA queries (default `-` for stdin); `-query_loc START-STOP` searches a subrange.
- **Database.** `-db NAME` (no extension) names a single-volume or `.pal` multi-volume profile database from `makeprofiledb` (NCBI's or [LOSAT's](makeprofiledb.md)), reading `.rps`, `.loo`, `.aux`, and `.freq` (volumes are searched in order and merged per query). Databases with different matrices or gap costs can be searched together; each volume uses its own. The report shows Lambda, K, and H of the first volume and the matrix and gap costs of the last, in volume-name order, at every `-num_threads`.
- **CDD.** Download NCBI's prebuilt `Cdd_LE.tar.gz` (includes `.freq` files) at `ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/`, unpack it, and pass `-db .../Cdd`.

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-query FILE`, `-db NAME` | `-`, none | Protein FASTA query and profile database |
| `-evalue E`, `-max_target_seqs N` | `10`, `500` | E-value cutoff and profiles kept per query |
| `-comp_based_stats MODE` | `1` | `0`/`F`/`f`/`D`/`d` off (NCBI `-help` calls `0` "simplified"; `D`/`d` run as `0`); `1`/`T`/`t` on; `2`/`3` run as `1` with larger preliminary cutoff. Needs `.freq` (missing on volume 1 warns and runs without composition-based statistics; missing on later volumes stops with NCBI's error) |
| `-max_hsps N`, `-qcov_hsp_perc P` | | Max HSPs per profile; min query coverage % |
| `-seg yes\|no\|"W L H"`, `-lcase_masking` | `no`, off | Query SEG filter; mask lower-case letters |
| `-window_size N`, `-dbsize N`, `-searchsp N` | `40`, none, none | Two-hit window (`0` one-hit); effective DB length or search space |
| `-num_threads N`, `-mt_mode N` | `1`, `0` | Threads (`0` = one per volume) and split (`0` volume, `1` query; no effect on output) |
| `-outfmt FORMAT`, `-out FILE` | `0`, stdout | Format (`0`–`16`, `18`, `20`) and output path |

All options: `losat rpsblast -help`.

## Output

Writes `-outfmt` `0`–`16`, `18`, and `20` (custom fields on `6`, `7`, `10`, `20`; `delim=` is checked while columns keep tabs or commas; [Output formats](../output-formats.md)). Subjects are profile IDs (`CDD:103`), `positive` and `ppos` count identities, and `-outfmt 18` lists every hit (can exceed `-max_target_seqs` across volumes). Apart from the differences below, output equals NCBI BLAST+ 2.17.0 `rpsblast -num_threads 1` at every thread count (NCBI multi-thread runs can differ), with `RPSBLAST (LOSAT 0.2.0)`, archive `ident` `LOSAT 0.2.0`, and LOSAT archive message wording. Pipe `-outfmt 11` to [rpsbproc](rpsbproc.md): `losat rpsblast -query proteins.faa -db Cdd -outfmt 11 | losat rpsbproc -d cdd_data`.

## Differences from NCBI BLAST+

- Inputs triggering undefined behavior in NCBI are refused ([decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)).
- **Hit sequence identity and metadata.** LOSAT shows every hit in `rpsblast` with the profile that was hit, in every output format, with `-db`; NCBI BLAST+ looks the hit up again by its ID ([Each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)).

## What LOSAT refuses

Not yet supported: `rpsblast` in LOSAT Web and the `losat` npm package (runs on the command line, in the Rust library and in `pylosat`). Also refuses `-remote`, `-entrez_query`, `-import_search_strategy`, `-sum_stats true` (at a query keeping a preliminary alignment, after earlier batches' reports; queries keeping none and all-invalid runs write NCBI's report), empty or inconsistent `.rps`/`.loo`/`.freq` files, inconsistent `.aux`, matrix `IDENTITY`, and `-subject` (unknown option); missing or unreadable `.aux`/`.loo`/`.rps` (with composition-based statistics also an unreadable `.freq`, or one missing in a volume after the first), bad magic numbers (including 1–3-byte files), and an `.aux` without a matrix name return NCBI's errors (exit 3). Full list: [What LOSAT refuses](../refusals.md#rpsblast).

## Examples

Search proteins against CDD:

<!-- example: rpsblast-1 -->
```bash
losat rpsblast -query proteins.faa -db cdd/Cdd -outfmt 6
```

Disable composition-based statistics with commented tabular output:

<!-- example: rpsblast-2 -->
```bash
losat rpsblast -query proteins.faa -db cdd/Cdd -comp_based_stats 0 -outfmt 7
```

Run one thread per volume:

<!-- example: rpsblast-3 -->
```bash
losat rpsblast -query proteins.faa -db cdd_volumes/Cdd -num_threads 0 -outfmt 6
```

## See also

- [rpstblastn](rpstblastn.md), [rpsbproc](rpsbproc.md), [makeprofiledb](makeprofiledb.md), [psiblast](psiblast.md), [BLAST databases](../databases.md)
