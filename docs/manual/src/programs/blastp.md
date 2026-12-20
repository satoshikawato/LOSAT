# blastp

`blastp` aligns protein queries against protein subjects to find homologs in proteomes or databases, or short peptide matches (`blastp-short`).

## Synopsis

```bash
losat blastp -query QUERY.faa -subject SUBJECT.faa [options]
losat blastp -query QUERY.faa -db DB [options]
```

With shims ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `blastp -query QUERY.faa -subject SUBJECT.faa [options]`.

## Tasks

`-task` selects a preset; unset options inherit its defaults.

| Task | Use it for | Defaults that differ |
|:---|:---|:---|
| `blastp` (default) | General protein search | Word 3, `BLOSUM62`, gap open 11, gap extend 1, threshold 11 |
| `blastp-fast` | Faster search | Word 5, threshold 20 (compressed word table) |
| `blastp-short` | Short peptides | Word 2, `PAM30`, gap open 9, gap extend 1, `-evalue 20000`, threshold 16, window 15 |

## Common options

`-query` (default stdin or `-query -`; `.gz`, `.bz2`, `.zst` inflated automatically) and `-subject` (same forms, multi-threaded, excludes `-db`) read protein FASTA. `-db` searches `makeblastdb` / `losat makeblastdb` or NCBI protein databases such as `swissprot` (`-db "a b"`; [BLAST databases](../databases.md)), filtered by `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion`, `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, and masked via `-db_soft_mask` or `-db_hard_mask` (`makeblastdb -mask_data`, or `-gi_mask` IDs `0, 1, ...` / alias `MASKLIST`; [Masks](../databases.md#masks)). `-query_loc START-STOP` and `-subject_loc START-STOP` (`-subject` only) are 1-based inclusive; `-lcase_masking` masks lowercase query residues.

| Option | Default | Meaning |
|:---|:---|:---|
| `-task`, `-evalue`, `-num_threads` | `blastp`, `10` (`20000` short), `1` | Preset, E-value cutoff, threads (output matches `-num_threads 1`) |
| `-max_target_seqs`, `-max_hsps`, `-qcov_hsp_perc` | `500`, no limit, `0` | Max subjects, max HSPs per subject, min query coverage % |
| `-matrix`, `-gapopen`, `-gapextend` | `BLOSUM62` (`PAM30` short), `11`, `1` | `BLOSUM45`/`50`/`62`/`80`/`90`, `PAM30`/`70`/`250`, or `IDENTITY`; allowed gap pairs |
| `-word_size`, `-threshold`, `-window_size` | `3` (`2` short, `5` fast), `11`, `40` (`15` short) | Word size, neighbour threshold, two-hit window (`0` one-hit) |
| `-comp_based_stats` | `2` | `0` (off), `1`–`3`; suffix `u`/`U` (`1u`–`3u`) adds unified P-values |
| `-use_sw_tback`, `-ungapped`, `-seg` | off, off, `no` | Smith-Waterman traceback; ungapped (`-comp_based_stats 0`); SEG (`yes` or `"WINDOW LOCUT HICUT"`) |
| `-dbsize`, `-searchsp` | from data | Effective database size or search space for `blastp` E-values |
| `-culling_limit`, `-subject_besthit`, `-best_hit_overhang`, `-best_hit_score_edge` | `0`, off, off (`0.1` if one omitted) | Culling; per-subject best hit; Best Hit (`> 0` and `< 0.5`, excludes `-culling_limit`) |
| `-outfmt`, `-out` | `0`, standard output | Formats `0`–`16`, `18`, `20` (`13`, `14` need `-out`); output path |

Formats `6`, `7`, `10`, and `20` default to `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore` and accept custom fields (e.g. `-outfmt "6 qseqid sseqid pident evalue qcovs"`) and `delim=` ([Output formats](../output-formats.md)). Full list: `losat blastp -help`.

## Differences from NCBI BLAST+

Details for `blastp`: [Differences from NCBI BLAST+](../differences.md) and [PD-LOSAT-NCBI-DEFECTS](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

- **`-db_hard_mask` tail or full masks.** Sequences whose first mask reaches the end are searched only before the mask.
- **One-hit gapped start (`-window_size 0`, low `-threshold`).** Residues past sequence end are read as the sentinel rather than out-of-bounds memory.
- **Unified P-values (`-comp_based_stats 1u`, `2u`, `3u`).** Like NCBI (`-num_threads 1`), LOSAT adjusts E-values with the next query's length and search space inside ~10,000-residue batches (`BATCH_SIZE`); for a batch's last query (including single-query runs), where NCBI reads past its buffer, LOSAT uses that query's own length and search space without altering `CHUNK_SIZE` splits.
- **Compressed word-table banks (`-word_size` `5`–`7`, low `-threshold`).** Allocates past 1024 overflow banks without aborting.

## What LOSAT refuses

Full `blastp` list: [What LOSAT refuses](../refusals.md).

- `-use_sw_tback` with `-ungapped` (at the first searched batch), plus `-use_sw_tback` batches or pairs where NCBI crashes or loops ([Rare and pathological inputs](../refusals-edge-cases.md#blastp)).
- With `-ungapped`: subjects over 5,000,000 residues (without `-db_hard_mask`), and `-matrix` names starting with `IDENTITY` other than `IDENTITY`.
- With `-ungapped -window_size 0` and low `-threshold`: `-outfmt` `1`–`4` displaying a 0-length one-hit alignment (NCBI crashes).
- `-matrix IDENTITY` at word sizes `5`–`7` (`-task blastp-fast` default); `-remote` and `-entrez_query`.
- `-db_hard_mask` if any sequence has overlapping or out-of-order masks LOSAT cannot reproduce (refuses the database; [blastp refusals](../refusals.md#blastp)); `segmasker`-masked proteomes (A. thaliana TAIR10, UniRef50) and other overlapping, nested, or out-of-order masks run with neighbour isolation ([overlapping masks](../differences.md#-db_hard_mask-with-overlapping-masks-that-reach-a-neighbouring-sequence)).

## Examples

Pairwise protein search at `-evalue 1e-5`:

<!-- example: blastp-1 -->
```bash
losat blastp -query query.faa -subject proteins.faa -evalue 1e-5 -outfmt 6
```

Build and search a protein database on two threads:

<!-- example: blastp-2 -->
```bash
losat makeblastdb -in proteins.faa -dbtype prot -out proteins_db
losat blastp -query query.faa -db proteins_db -num_threads 2 -outfmt 7
```

Short-peptide search:

<!-- example: blastp-3 -->
```bash
losat blastp -query peptide.faa -subject proteins.faa -task blastp-short -outfmt 6
```

## See also

[blastn](blastn.md), [blastx](blastx.md), [tblastn](tblastn.md), [psiblast](psiblast.md), [makeblastdb](makeblastdb.md), [BLAST databases](../databases.md), [Output formats](../output-formats.md), [What LOSAT refuses](../refusals.md)
