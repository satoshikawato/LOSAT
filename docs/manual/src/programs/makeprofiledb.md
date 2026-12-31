<!-- description: LOSAT makeprofiledb builds RPS-BLAST databases from CDD or psiblast PSSMs; -dbtype delta for DELTA-BLAST needs weighted frequencies and effective observations. -->

# makeprofiledb

`losat makeprofiledb` builds profile databases (`-dbtype rps` or `-dbtype delta`) for [rpsblast](rpsblast.md), [rpstblastn](rpstblastn.md), and [deltablast](deltablast.md) from a list of PSSM files, matching NCBI `makeprofiledb` 2.17.0 byte for byte, with the same messages and exit statuses, except as noted under Differences.

## Synopsis

```bash
losat makeprofiledb -in LIST [-out NAME] [options]
```

With the NCBI names installed (see [Coming from NCBI BLAST+](../from-ncbi-blast.md)): `makeprofiledb -in LIST [options]`.

## Input

- `-in` lists PSSM paths separated by spaces, tabs, or newlines, resolved relative to the current directory (not the list's directory).
- Each PSSM file (CDD `.smp` files, or those `psiblast -out_pssm` writes) is a `PssmWithParameters` in ASN.1 text, or in ASN.1 binary (BER) with `-binary`, and must include `intermediateData` frequency ratios; existing `finalData` scores are kept, else computed from the matrix, gap costs, and `-scale`.
- Each volume's first profile fixes matrix, gap costs, and scale (`rpsdbparams`/`scalingFactor`, else `-matrix`, `-gapopen`, `-gapextend`, `-scale`); mismatches stop with NCBI's errors (`Scaling factors do not match`, `Score matrix does not match`, ...).

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-in`, `-binary` | none, off | List file of PSSMs; read BER binary PSSMs instead of ASN.1 text |
| `-out`, `-title` | `-in` name | Database prefix (creates directories; replaces DB at path while sparing one found only via `BLASTDB` or the configuration file, except its files in the output folder) and title |
| `-threshold`, `-force` | `9.82`, off | Scaled word lookup score threshold (profile `wordScoreThreshold` wins unless `-force`) |
| `-max_smp_vol` | `2500` | Max profiles per volume (longer lists split nearly equally with `NAME.pal`) |
| `-dbtype` | `rps` | `rps` or `delta` (`cobalt` refused; `delta` needs `weightedResFreqsPerPos` and `numIndeptObsr`) |
| `-blastdb_version`, `-index` | `5`, `true` | Protein DB version (`5` or `4`); index IDs for `blastdbcmd -entry` (`false` gives `gnl\|BL_ORD_ID\|N`) |
| `-matrix`, `-gapopen`, `-gapextend`, `-scale` | `BLOSUM62`, matrix's, `100` | Matrix and gap costs of profiles that do not give them; scale (rounded up) of ratios-only profiles |
| `-obsr_threshold` | `6` | (`delta` only) Exclude profiles with `max(numIndeptObsr) + 1` below cutoff (logged to stdout/`-logfile`) |
| `-exclude_invalid` | `true` | (`delta` only) Exclude profiles whose weighted frequency columns do not sum within `0.0001` of `1.0` or have `numIndeptObsr < 1.0` |
| `-taxid` / `-taxid_map`, `-logfile` | none | Fixed taxid or `ID TAXID` file (else profile organism); log destination |

`-obsr_threshold` and `-exclude_invalid` are ignored under `-dbtype rps`. All options: `losat makeprofiledb -help`.

## Output

| File | Contents |
| --- | --- |
| `NAME.rps`, `NAME.freq`, `NAME.loo`, `NAME.aux` | Scores, frequency ratios, word lookup table, and matrix/gap/scale/length/K metadata |
| `NAME.wcounts`, `NAME.obsr` | (`-dbtype delta`) Fixed-point weighted residue frequencies and run-length compressed effective observations |
| `NAME.pin`, `.phr`, `.psq`, ... | Protein BLAST DB of profile sequences (v5 adds `.pdb`, `.pos`, `.pot`, `.ptf`, `.pto`; v4 `.psd`, `.psi`) |

Multi-volume builds write `NAME.00.rps`, `NAME.01.rps`, ... and `NAME.pal`, printing `Created protein BLAST (alias) database NAME with N sequences` to stderr. Replacing an existing database prints `Deleted existing BLAST database with identical name.` to stdout. On error, RPS/delta files are removed while sequences already added remain in the protein DB files.

## Differences from NCBI BLAST+

- **Preserving `BLASTDB`-only databases**: when a relative `-out` has no database at that path, files found only via `BLASTDB` or `[BLAST] BLASTDB` outside the output folder are spared (only files in the output folder are deleted and logged; NCBI's `makeprofiledb` deletes the files in that other directory; [`makeprofiledb`: keeping a database found only in `BLASTDB`](../differences.md#makeprofiledb-keeping-a-database-found-only-in-blastdb)).
- **Replacing an existing database (relative alias volume names)**: when the old database's `.pal` alias file names its volumes by relative names (`db.00`, `db.01`, ...) and the working folder holds files of those names from another database, LOSAT deletes only the volumes in the old database's own folder so the database you did not name is not deleted; NCBI BLAST+ deletes volume files of that other database in the working folder, and leaves behind files of the old volumes of those names (such as `.pin`, `.phr`, `.psq`) that the new database does not overwrite ([approved exception #2199-2](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md)).
- **Replacing an existing database (volume found only along `BLASTDB`)**: when the old database's `.pal` alias file names a volume by a relative name (for example `db.00`) that is neither beside the alias file nor in the working folder, while a folder on `BLASTDB` (or `[BLAST] BLASTDB` in the [configuration file](../environment.md#finding-a-database)) holds another database's volume of that name, or its alias file of that name with the volumes it names, LOSAT deletes the old database's alias file and the volumes beside it, keeps the other database's files that lie outside the output folder unchanged so the database you did not name is not deleted, and exits 0; the new database opens with one volume or several. NCBI BLAST+ exits 0 as well, but also deletes the other database's files that it finds along the search path (the volume's files, or the alias file and the volumes it names) ([approved exception #2342](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2342.md)).
- **Replacing an existing database (quote or space in `-out`)**: `makeprofiledb` accepts a space (unlike `makeblastdb`) or `"` typed in `-out` (for example `-out 'my data/db'`, also as an absolute path). When the old or the new database under such a name has two volumes, LOSAT deletes the old database's own files in the output's folder and prints `Deleted existing BLAST database with identical name.`, so a new database of one volume opens (exit status 0; a new database of two volumes fails at its alias file in both programs); a volume that the old `.pal` alias file names in another folder, or another database it names, stays, as with NCBI BLAST+. NCBI BLAST+ deletes only part of the old database: with two old volumes and one new, it exits 0 without that message and leaves the old alias file (`.pal`) and the second old volume's `.phr`, `.pin` and `.psq`, so the new database does not open; with one old volume and two new, it leaves the old volume's `.phr`, `.pin` and `.psq`; with two and two, only the message differs ([approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md)).
- **Write, pipe, and rename failures**: failed writes to stdout or `-logfile` (full disk or closed pipe), to an alias file (full disk), and failed volume renames exit `6` with `BLAST failed to write output` instead of `0` or `SIGPIPE`/141 ([A write that fails, a closed pipe, memory](../differences.md#a-write-that-fails-a-closed-pipe-memory), [decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md) exception 10).
- **32-bit word-table bounds**: scores or scaled thresholds near/past 32-bit integer limits are summed without overflow.

## What LOSAT refuses

Full list on [What LOSAT refuses](../refusals.md#makeprofiledb):

- `-dbtype cobalt`, `-max_smp_vol 0`, and `-in` naming a directory.
- **`-dbtype delta`**: `byRow TRUE`; `numRows < 28` with non-empty `weightedResFreqsPerPos`; empty `numIndeptObsr`; `weightedResFreqsPerPos` length not a multiple of 28 when `len / 28 == numIndeptObsr.len()` and full columns sum within `0.0001` of `1.0`; scaled `weightedResFreqsPerPos`/`numIndeptObsr` outside `Uint4` or `NaN`; missing/unwritable `TMPDIR`.
- **Group aliases (`index.alx`)**: an existing database of the output name in or referencing a folder with `index.alx` exits `1` (after removing local `NAME.rps`/... files) and asks you to remove it first (noting another `-out` name spares it when found via `BLASTDB`/config); LOSAT reads no group alias file.
- **Profile matrix/threshold bounds**: `byRow TRUE` with >28 positions, or without scores at length `4,294,967,295` (`numColumns -1`); frequency ratios overflowing NCBI integers (`1e300`); short ratio lists on ratios-only profiles; `NaN` word thresholds.
- **Sequence/defline edge cases**: `iupacna` byte `>= 0x80` in a pair position (before any odd trailing byte); queries without Seq-ids and descriptors (except v4 `-index true`, which gives NCBI's message), or `-index false` when the first binary defline lacks a Seq-id; binary deflines (`ASN1_BlastDefLine`) with `NULL` `Seq-id` in v5 with no prior sequence and no active taxid map (`-taxid` and empty `-taxid_map` included; non-empty `-taxid_map`, `org` descriptor, v4, `-index false` with first-id `NULL`, v5 after a prior sequence, damaged binary deflines, and replaced visible characters match NCBI); `:OtherType` pointers in ASN.1 text/`-binary` profiles and binary deflines; errors followed by writer close failure (missing file after the first with empty `-out` in v5, or defline-less query in v5); GI-only sequence between non-GI sequences in v5 `-index true` (`-blastdb_version 4` builds it).

## Examples

Build and search a three-profile CDD database:

```bash
ls cd00001.smp cd00002.smp cd00003.smp > cdd3.lst
losat makeprofiledb -in cdd3.lst -out cdd3 -title "three CDD domains"
losat rpsblast -query proteins.faa -db cdd3 -outfmt 6
```

Build a database from saved `psiblast` PSSMs:

```bash
losat psiblast -query q1.faa -db proteins -num_iterations 3 -out_pssm q1.smp
losat psiblast -query q2.faa -db proteins -num_iterations 3 -out_pssm q2.smp
printf 'q1.smp\nq2.smp\n' > mine.lst
losat makeprofiledb -in mine.lst -out mine
```

## See also

- [rpsblast](rpsblast.md), [rpstblastn](rpstblastn.md), [deltablast](deltablast.md), [psiblast](psiblast.md), [BLAST databases](../databases.md)
