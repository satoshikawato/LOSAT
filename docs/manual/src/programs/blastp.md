<!-- description: LOSAT blastp searches protein FASTA and BLAST databases for homologs or short peptides, supporting blastp-fast, blastp-short, SEG, and composition stats. -->

# blastp

`blastp` aligns protein queries against protein subjects to find homologs in proteomes or databases, or short peptide matches (`blastp-short`).

## Synopsis

```bash
losat blastp -query QUERY.faa -subject SUBJECT.faa [options]
losat blastp -query QUERY.faa -db DB [options]
```

With the NCBI names installed ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `blastp -query QUERY.faa -subject SUBJECT.faa [options]`.

## Tasks

`-task` selects a preset; unset options inherit its defaults.

| Task | Use it for | Defaults that differ |
|:---|:---|:---|
| `blastp` (default) | General protein search | Word 3, `BLOSUM62`, gap open 11, gap extend 1, threshold 11 |
| `blastp-fast` | Faster search | Word 5, threshold 20 (compressed word table) |
| `blastp-short` | Short peptides | Word 2, `PAM30`, gap open 9, gap extend 1, `-evalue 20000`, threshold 16, window 15 |

## Common options

`-query` (default stdin or `-query -`; `.gz`, `.bz2`, `.zst` decompressed) and `-subject` (same forms, multi-threaded, excludes `-db`) read protein FASTA. `-db` searches `makeblastdb` / `losat makeblastdb` or NCBI protein databases such as `swissprot` (`-db "a b"`; [BLAST databases](../databases.md)), filtered by `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion` (a taxid without its descendants), `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, and masked via `-db_soft_mask` or `-db_hard_mask` (`makeblastdb -mask_data`, or `makeblastdb -gi_mask` masks by id `0, 1, ...` or by the names in the alias file's `MASKLIST`; [Masks](../databases.md#masks)). `-query_loc START-STOP` and `-subject_loc START-STOP` (`-subject` only) are 1-based inclusive; `-lcase_masking` masks lowercase query residues.

| Option | Default | Meaning |
|:---|:---|:---|
| `-task`, `-evalue`, `-num_threads` | `blastp`, `10` (`20000` short), `1` | Preset, E-value cutoff, threads (output matches `-num_threads 1`) |
| `-max_target_seqs`, `-max_hsps`, `-qcov_hsp_perc` | `500`, no limit, `0` | Max subjects per query, max HSPs per subject, min query coverage % |
| `-matrix`, `-gapopen`, `-gapextend` | `BLOSUM62` (`PAM30` short), `11`, `1` (the matrix's best) | `BLOSUM45`/`50`/`62`/`80`/`90`, `PAM30`/`70`/`250`, or `IDENTITY`; allowed gap pairs |
| `-word_size`, `-threshold`, `-window_size` | `3` (`2` short, `5` fast), `11` (by task and word size), `40` (`15` short) | Word size, neighbour threshold, two-hit window (`0` one-hit) |
| `-comp_based_stats` | `2` | `0` (off), `1`–`3`; suffix `u`/`U` (`1u`–`3u`) adds unified P-values |
| `-use_sw_tback`, `-ungapped`, `-seg` | off, off, `no` | Smith-Waterman traceback; ungapped (`-comp_based_stats 0`); SEG (`yes` or `"WINDOW LOCUT HICUT"`) |
| `-dbsize`, `-searchsp` | from data | Effective database size or search space |
| `-culling_limit`, `-subject_besthit`, `-best_hit_overhang`, `-best_hit_score_edge` | `0`, off, off (`0.1` if one omitted) | Culling (drop a hit that at least this many higher-scoring hits envelop); per-subject best hit; Best Hit: keep only the best alignments for each region of the query (`> 0` and `< 0.5`; not with `-culling_limit`) |
| `-outfmt`, `-out` | `0`, standard output | Formats `0`–`16`, `18`, `20` (`13`, `14` need `-out`); output path |

Formats `6`, `7`, `10`, and `20` default to `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore` and accept custom fields (e.g. `-outfmt "6 qseqid sseqid pident evalue qcovs"`) and `delim=` ([Output formats](../output-formats.md)). Field names and all options: `losat blastp -help`.

## Differences from NCBI BLAST+

Details for `blastp`: [Differences from NCBI BLAST+](../differences.md) and [the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

- **`-db_hard_mask` tail or full masks.** A sequence whose first mask runs to its end is searched only before the mask; NCBI reads the masked letters and can crash or report other alignments.
- **One-hit starts (`-window_size 0`, low `-threshold`).** NCBI can read past the end of a sequence and crash; LOSAT reads the letters past the end as the end marker, which gives NCBI's output where NCBI's stray bytes are zero.
- **Unified P-values (`-comp_based_stats 1u`, `2u`, `3u`).** LOSAT adjusts each query's E-values with a composition P-value using the query's own length, length adjustment and search space. This E-value adjustment does not depend on the other queries and does not change from run to run ([Unified P-values in `blastp`](../differences.md#unified-p-values-in-blastp)).
- **Compressed word-table banks (`-word_size` `5`–`7`, low `-threshold`).** Allocates past 1024 overflow banks without aborting.
- **Hit sequence identity and metadata.** LOSAT shows every hit in `blastp` with the sequence that was hit, in every output format, with `-db` and `-subject`; NCBI BLAST+ looks the hit up again by its ID ([Each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)). Coordinates match NCBI too, except with `-subject_loc` and `-parse_deflines` when a subject's ID is a shorter form of the query's ID (without the version, or the name or the accession alone, such as `gb|X|`, `gb||N`, or `gb|X.1|` for the query `gb|X.1|N`): LOSAT writes the record's coordinates, where NCBI BLAST+ leaves the coordinates of the searched range (with `-subject_loc 13-300`, NCBI writes 1–288).

## What LOSAT refuses

Full `blastp` list: [What LOSAT refuses](../refusals.md).

- `-use_sw_tback` with `-ungapped` (at the first searched batch), plus `-use_sw_tback` batches or pairs where NCBI crashes or loops ([Rare and pathological inputs](../refusals-edge-cases.md#blastp)).
- With `-ungapped`: subjects over 5,000,000 residues (without `-db_hard_mask`); `-matrix` names starting with `IDENTITY` other than `IDENTITY`, or a well-formed matrix file, for a query batch that can be scored or at word sizes `5`–`7`.
- With `-ungapped -window_size 0` and low `-threshold`: `-outfmt` `1`–`4` displaying a 0-length one-hit alignment (NCBI crashes).
- `-matrix IDENTITY` at word sizes `5`–`7` (`-task blastp-fast` default); `-remote` and `-entrez_query`.
- `-db_hard_mask` on a database with a sequence whose overlapping or out-of-order masks LOSAT cannot search as NCBI BLAST+ does: one such sequence refuses the whole database ([blastp refusals](../refusals.md#blastp)). Other overlapping, nested or out-of-order masks, such as `segmasker`'s in A. thaliana TAIR10 and UniRef50, are searched as NCBI BLAST+ searches them; where NCBI's rows for a sequence depend on its neighbours, LOSAT searches it on its own ([overlapping masks](../differences.md#-db_hard_mask-with-overlapping-masks-that-reach-a-neighbouring-sequence)).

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
