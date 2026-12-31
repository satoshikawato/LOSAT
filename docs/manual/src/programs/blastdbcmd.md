<!-- description: Inspect BLAST databases and extract sequences, subranges, taxonomy, and masks with LOSAT blastdbcmd using -info, -entry, -entry_batch, and custom -outfmt. -->

# blastdbcmd

`losat blastdbcmd` (`blastdbcmd` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) inspects and retrieves sequences, ranges, taxonomy and masks from version 4 and 5 BLAST databases built by NCBI or LOSAT [`makeblastdb`](makeblastdb.md), including NCBI-distributed databases such as swissprot and pdbaa.

## Synopsis

```bash
losat blastdbcmd -db DB -info
losat blastdbcmd -db DB -entry ID[,ID...]|all [options]
losat blastdbcmd -db DB -entry_batch FILE [options]
losat blastdbcmd -list DIRECTORY
```

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-db` / `-dbtype` | `nr` / `guess` | Database name (searched in current directory, `BLASTDB`, then `.ncbirc`; quote space-separated names `-db "a b"` to combine databases; [BLAST databases](../databases.md)) / `nucl`, `prot` or `guess` (give it when two databases share one name). |
| `-info` | off | Print path, title, sequence count, total length, build date, longest sequence, format version, masks and volumes. |
| `-entry` | none | Comma-separated ids (accession, `acc.ver`, name, `lcl\|name`, GI, or `gnl\|BL_ORD_ID\|N` for the 0-based ordinal id `N` in version 4, from `1` (`gnl\|BL_ORD_ID\|0`, the first sequence, ends the run with NCBI BLAST+'s error)) or `all`. Id lookups require `-parse_seqids` (present in NCBI-distributed databases); without parsed ids, use `-entry all`. |
| `-entry_batch` | none | File (`-` for standard input) with one entry per line: id plus optional space-separated range, strand or mask id (two ids naming the same sequence write it once per id). |
| `-range` / `-strand` | whole / `plus` | 1-based `START-STOP` range (`10-` runs to the end) / `plus` or `minus` for nucleotides. |
| `-taxids`, `-taxidlist`, `-no_taxid_expansion` | none / off | Filter sequences by taxonomy id. |
| `-outfmt` / `-out` / `-line_length` | `%f` / stdout / `80` | Text format with `%` specifiers (no numeric BLAST `-outfmt` codes) / output file / FASTA line width. |
| `-target_only` / `-get_dups` | off / off | Print only the requested entry's definition line / include duplicate accessions. |
| `-mask_sequence_with` | none | Lowercase masked residues by numeric algorithm id (or GI-mask name). |
| `-tax_info` / `-show_blastdb_search_path` | off / off | Print database taxonomy table / print database search directories. |
| `-list` | none | List databases in `DIRECTORY` (`-list_outfmt`: `%f` path, `%p` molecule type, `%t` title, `%d` date, `%l` letters, `%n` sequences, `%U` bytes, `%v` version; `-recursive`; `-remove_redundant_dbs` hides databases covered by an alias). |

For every option: `losat blastdbcmd -help`.

### Output specifiers and missing entries

`-outfmt` writes one line per definition line (only the target line with `-target_only`), or one line per sequence when no specifier reads definition lines. `%f`, `%b` and `%d` write one record per sequence, ignore other specifiers, and cannot be combined with each other.

| Specifier | Meaning |
| --- | --- |
| `%f` / `%s` | FASTA record / sequence letters without definition line. |
| `%b` / `%d` | ASN.1 text Bioseq: ids, title, definition lines, taxonomy, letters (ignores `-range` and `-strand`) / ASN.1 text `Blast-def-line-set` (or target `Blast-def-line` with `-target_only`). |
| `%a`, `%g`, `%o`, `%i`, `%t`, `%l`, `%h` | Accession, GI, 0-based ordinal id, sequence id, title, length, hash value. |
| `%T`, `%X`, `%e`, `%P` | Tax id, leaf tax ids, membership integer, PIG. |
| `%S`, `%N` / `%L`, `%C` / `%B`, `%K` | Scientific names (node, leaf) / common names (node, leaf) / BLAST name, super kingdom. |
| `%m<id>` | Mask ranges of algorithm `<id>` (`N-M` separated by `;`, or `none`; `makeblastdb -gi_mask` uses ids `0, 1, ...`). |

The names (`%S`, `%N`, `%L`, `%C`, `%B`, `%K`) and those of `-tax_info` need NCBI's `taxdb` files; without them LOSAT prints `N/A`, as NCBI does.

Missing ids report on standard error while found entries still write, exiting with status `1`: `-entry_batch` prints `Error: [blastdbcmd] Skipped NOSUCH`; `-entry A,NOSUCH` prints `Error: [blastdbcmd] Entry not found: NOSUCH`, plus `Error: [blastdbcmd] Entry or entries not found in BLAST database` when all `-entry` ids are missing.

## Differences from NCBI BLAST+

- **Six mask, range and ordinal-id cases where NCBI writes letters or sequences that do not belong to the header or id asked for** ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-BLASTDBCMD-DEVIATIONS.md)): `-long_seqids` with `-range` on the minus strand; `gnl|BL_ORD_ID|N` in multi-volume version 4 databases (NCBI prints one sequence per volume); `-mask_sequence_with` with `-strand minus`; multiple `%m` specifiers in one `-outfmt`; `-mask_sequence_with` on proteins without `-range` (NCBI masks only the first third); and an unmasked `-entry_batch` line after a masked line for the same sequence.
- **Lookups where NCBI fails** ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)): accessions stored on over ~500 sequences in version 5 succeed, and `-taxids 1` (root) finishes instead of looping.
- **Failed writes** ([Differences](../differences.md#a-write-that-fails-a-closed-pipe-memory), [record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)): an early closed pipe (`blastdbcmd ... | head`, `-metadata` included), or a failed `-metadata` write where NCBI exits 0 (full disk), ends with `BLAST failed to write output` (exit status 6) instead of signal 141 or status 0.

## What LOSAT refuses

- `-db` lists where an alias file and another name resolve to the same volume.
- A taxonomy lookup that reads a record of an empty `taxdb.btd` (FASTA output of a sequence with a tax id included), or a name from a damaged `taxdb.btd` whose record reaches past NCBI's file mapping (`-info` and formats that look nothing up, such as `-outfmt "%a %T"`, still work; full list in [What LOSAT refuses](../refusals.md)).

## Examples

```bash
losat blastdbcmd -db proteins_db -info
losat blastdbcmd -db proteins_db -entry all -outfmt "%a %l %T"
losat blastdbcmd -db proteins_db -entry XP_000001.1 -range 1-60
losat blastdbcmd -db proteins_db -entry_batch ids.txt
losat blastdbcmd -db masked_db -entry P10001.1 -mask_sequence_with 21
losat blastdbcmd -db masked_db -entry all -outfmt "%a %m21"
losat blastdbcmd -db nucl_db -entry NM_100001.1 -strand minus -range 1-50
```

## See also

- [BLAST databases](../databases.md), [makeblastdb](makeblastdb.md), [What LOSAT refuses](../refusals.md)
