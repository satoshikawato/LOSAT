# blastx

`blastx` translates nucleotide queries in all six reading frames and compares them against protein subjects to find encoded proteins in transcripts, contigs, or reads.

## Synopsis

```bash
losat blastx -query QUERY.fna -subject PROTEINS.faa [options]
losat blastx -query QUERY.fna -db DB [options]
```

With shims ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `blastx -query QUERY.fna -subject PROTEINS.faa [options]`.

## Tasks

`-task` chooses a preset; omitted options take its defaults.

| Task | Use it for | Defaults that differ |
|:---|:---|:---|
| `blastx` (default) | General translated search | Word 3, threshold 12 |
| `blastx-fast` | Faster translated search | Word 5, threshold 20 (compressed word table) |

## Common options

`-query` reads nucleotide FASTA (default stdin or `-query -`), `-subject` reads protein FASTA (at most 5,000,000 residues per record, multi-threaded, no genetic code, excludes `-db`), and both inflate `.gz`, `.bz2`, and `.zst` paths automatically. `-db` searches `makeblastdb` / `losat makeblastdb` or NCBI protein databases (`-db "a b"`; [BLAST databases](../databases.md)), filtered by `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion`, `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, and masked with `-db_soft_mask` or `-db_hard_mask` (`makeblastdb -mask_data`, or `-gi_mask` IDs `0, 1, ...` / alias `MASKLIST`; [Masks](../databases.md#masks)). `-query_gencode` takes NCBI codes `1`–`6`, `9`–`16`, `21`–`31`, and `33`. `-query_loc START-STOP` (nucleotides) and `-subject_loc START-STOP` (`-subject` only) are 1-based inclusive; `-lcase_masking` masks lowercase query bases.

| Option | Default | Meaning |
|:---|:---|:---|
| `-task`, `-evalue`, `-num_threads` | `blastx`, `10`, `1` | Preset (`blastx`, `blastx-fast`), E-value cutoff, threads (identical output) |
| `-query_gencode`, `-strand` | `1`, `both` | Query genetic code and translated strands (`both`, `plus`, `minus`) |
| `-max_target_seqs`, `-max_hsps`, `-qcov_hsp_perc` | `500`, no limit, `0` | Max subjects, max HSPs, min query-frame coverage % |
| `-matrix`, `-gapopen`, `-gapextend` | `BLOSUM62`, `11`, `1` | `blastx` matrix (`BLOSUM45`/`50`/`62`/`80`/`90`, `PAM30`/`70`/`250`) and gap costs |
| `-comp_based_stats`, `-use_sw_tback` | `2`, off | Composition stats (`0`–`3`); Smith-Waterman final alignment |
| `-seg`, `-window_size`, `-sum_stats`, `-max_intron_length` | `12 2.2 2.5`, `40`, `true`, `0` | Query SEG (`no` disables); two-hit window (`0` one-hit); sum stats and max intron |
| `-culling_limit`, `-best_hit_overhang`, `-best_hit_score_edge` | `0`, off (`0.1` if one omitted) | Culling; Best Hit (`> 0` and `< 0.5`, excludes `-culling_limit`) |
| `-outfmt`, `-out` | `0`, stdout | `0`–`16`, `18`, `20` (`13`, `14` require `-out`); destination file |

Formats `6`, `7`, `10`, and `20` default to `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore` and accept custom fields (`qframe`, `frames`, e.g. `-outfmt "6 qseqid sseqid pident qframe evalue"`) and `delim=` ([Output formats](../output-formats.md)). All options: `losat blastx -help`.

## Differences from NCBI BLAST+

Details for `blastx`: [Differences from NCBI BLAST+](../differences.md) and [PD-LOSAT-NCBI-DEFECTS](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

- **Cutoff double overflow (`K * searchsp / E`).** Under extreme `-searchsp` and `-evalue 1e-300`, LOSAT keeps finite `ln K + ln searchsp - ln E`; with `-ungapped`, x86-64 NCBI can report extra rows ([cutoff overflow](../differences.md#cutoff-quotients-past-the-range-of-a-double)).
- **`-db_hard_mask` tail or full masks.** Sequences whose first mask runs to the end are searched only before the mask.
- **One-hit gapped start (`-window_size 0`, low `-threshold`).** Reads past query-batch or subject ends as the end marker.
- **Short ungapped linking (`-ungapped -window_size 0`).** Very short queries against one very short subject write linked hits ([short queries against one subject](../differences.md#very-many-short-queries-or-a-very-short-query-against-one-subject)).
- **`-use_sw_tback` in E-value mode (`-sum_stats false` or `-max_intron_length` `1`–`4`).** When `6 * query_index + frame_offset` (`0`–`5` for `+1,+2,+3,-1,-2,-3`) reaches the batch's query count (every hit outside `+1` for one query or a `10,002`-letter single-query batch), LOSAT checks against an empty list instead of reading out of bounds ([`blastx -use_sw_tback`](../differences.md#blastx--use_sw_tback-in-e-value-mode)).
- **Compressed word-table banks (`-word_size` `5`–`7`, low `-threshold`).** Allocates beyond 1024 overflow banks without aborting (`blastx`).

## What LOSAT refuses

Full `blastx` list: [What LOSAT refuses](../refusals.md).

- `-use_sw_tback` on query batches where NCBI never finishes or crashes; `-query_gencode 32`; `-remote` and `-entrez_query`.
- Infinite `-evalue` (`+inf`, `1e999`) or `1.7976931348623157e308` with `-comp_based_stats` `1`–`3` (`blastx`).
- `-matrix IDENTITY` at word sizes `5`–`7` (`-task blastx-fast` default), and matrix names starting with `IDENTITY`.
- Protein subjects over 5,000,000 residues from `-subject` or `-db` (without `-db_hard_mask`).
- `-db_hard_mask` if any sequence has overlapping or out-of-order masks LOSAT cannot reproduce (refuses the database; [blastx refusals](../refusals.md#blastx)); `segmasker`-masked proteomes (A. thaliana TAIR10, UniRef50) and other overlapping, nested, or out-of-order masks run with neighbour isolation ([overlapping masks](../differences.md#-db_hard_mask-with-overlapping-masks-that-reach-a-neighbouring-sequence)).

## Examples

Six-frame search of transcripts against proteins:

<!-- example: blastx-1 -->
```bash
losat blastx -query transcripts.fna -subject proteins.faa -query_gencode 1 -outfmt 6
```

Build a protein database and run `blastx-fast` with `qframe`:

<!-- example: blastx-2 -->
```bash
losat makeblastdb -in proteins.faa -dbtype prot -out proteins_db
losat blastx -query transcripts.fna -db proteins_db -task blastx-fast -outfmt "6 qseqid sseqid pident length qframe evalue bitscore"
```

Search bases 1–300 on the plus strand:

<!-- example: blastx-3 -->
```bash
losat blastx -query transcripts.fna -subject proteins.faa -query_loc 1-300 -strand plus -outfmt 6
```

## See also

[blastn](blastn.md), [blastp](blastp.md), [tblastn](tblastn.md), [tblastx](tblastx.md), [makeblastdb](makeblastdb.md), [BLAST databases](../databases.md), [Output formats](../output-formats.md), [What LOSAT refuses](../refusals.md)
