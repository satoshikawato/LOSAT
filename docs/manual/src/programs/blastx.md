<!-- description: Translate nucleotide transcripts or contigs in six frames against protein databases with LOSAT blastx and blastx-fast, genetic codes, and strand options. -->

# blastx

`blastx` translates nucleotide queries in all six reading frames and compares them against protein subjects to find encoded proteins in transcripts, contigs, or reads.

## Synopsis

```bash
losat blastx -query QUERY.fna -subject PROTEINS.faa [options]
losat blastx -query QUERY.fna -db DB [options]
```

With the NCBI names installed ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `blastx -query QUERY.fna -subject PROTEINS.faa [options]`.

## Tasks

`-task` chooses a preset; omitted options take its defaults.

| Task | Use it for | Defaults that differ |
|:---|:---|:---|
| `blastx` (default) | General translated search | Word 3, threshold 12 |
| `blastx-fast` | Faster translated search | Word 5, threshold 20 (compressed word table) |

## Common options

`-query` reads nucleotide FASTA (default stdin or `-query -`), `-subject` reads protein FASTA (multi-threaded, no genetic code, excludes `-db`), and `.gz`, `.bz2`, and `.zst` paths are decompressed. `-db` searches `makeblastdb` / `losat makeblastdb` or NCBI protein databases (`-db "a b"`; [BLAST databases](../databases.md)), filtered by `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion` (a taxid without its descendants), `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, and masked with `-db_soft_mask` or `-db_hard_mask` (`makeblastdb -mask_data`, or `makeblastdb -gi_mask` masks by id `0, 1, ...` or by the names in the alias file's `MASKLIST`; [Masks](../databases.md#masks)). `-query_gencode` takes NCBI codes `1`–`6`, `9`–`16`, `21`–`31`, and `33`. `-query_loc START-STOP` (nucleotides) and `-subject_loc START-STOP` (`-subject` only) are 1-based inclusive; `-lcase_masking` masks lowercase query bases.

| Option | Default | Meaning |
|:---|:---|:---|
| `-task`, `-evalue`, `-num_threads` | `blastx`, `10`, `1` | Preset (`blastx`, `blastx-fast`), E-value cutoff, threads (identical output) |
| `-query_gencode`, `-strand` | `1`, `both` | Query genetic code and translated strands (`both`, `plus`, `minus`) |
| `-max_target_seqs`, `-max_hsps`, `-qcov_hsp_perc` | `500`, no limit, `0` | Max subjects per query, max HSPs per subject, min query-frame coverage % |
| `-matrix`, `-gapopen`, `-gapextend` | `BLOSUM62`, `11`, `1` | Matrix (`BLOSUM45`/`50`/`62`/`80`/`90`, `PAM30`/`70`/`250`) and gap costs |
| `-comp_based_stats`, `-use_sw_tback` | `2`, off | Composition stats (`0`–`3`); Smith-Waterman final alignment |
| `-seg`, `-window_size`, `-sum_stats`, `-max_intron_length` | `12 2.2 2.5`, `40`, `true`, `0` | Query SEG (`no` disables); two-hit window (`0` one-hit); sum stats and max intron |
| `-culling_limit`, `-best_hit_overhang`, `-best_hit_score_edge` | `0`, off (`0.1` if one omitted) | Culling (drop a hit that at least this many higher-scoring hits envelop); Best Hit: keep only the best alignments for each region of the query (`> 0` and `< 0.5`; not with `-culling_limit`) |
| `-outfmt`, `-out` | `0`, stdout | `0`–`16`, `18`, `20` (`13`, `14` require `-out`); destination file |

Formats `6`, `7`, `10`, and `20` default to `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore` and accept custom fields (`qframe` and `frames` give the reading frame; e.g. `-outfmt "6 qseqid sseqid pident qframe evalue"`) and `delim=` ([Output formats](../output-formats.md)). All options: `losat blastx -help`.

## Differences from NCBI BLAST+

Details for `blastx`: [Differences from NCBI BLAST+](../differences.md) and [the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

- **Cutoff double overflow (`K * searchsp / E`).** Under extreme `-searchsp` and `-evalue 1e-300`, LOSAT keeps finite `ln K + ln searchsp - ln E`; with `-ungapped`, x86-64 NCBI can report extra rows ([cutoff overflow](../differences.md#cutoff-quotients-past-the-range-of-a-double)).
- **`-db_hard_mask` tail or full masks.** Sequences whose first mask runs to the end are searched only before the mask, where NCBI reads the masked letters and can crash or report other alignments.
- **One-hit starts (`-window_size 0`, low `-threshold`).** NCBI can read past the end of the query batch or of a protein subject and crash; LOSAT reads those letters as the end marker.
- **Short ungapped linking (`-ungapped -window_size 0`).** With a very short query against one very short subject NCBI crashes; LOSAT writes the linked hits ([short queries against one subject](../differences.md#very-many-short-queries-or-a-very-short-query-against-one-subject)).
- **`-use_sw_tback` in E-value mode (`-sum_stats false` or `-max_intron_length` `1`–`4`).** Where a hit's frame lies past NCBI's lists of kept alignments (with one query in a batch, such as a one-query search or a query that fills a 10,002-letter batch: every hit outside frame `+1`), NCBI crashes, fails or reads other memory; LOSAT keeps the alignment and writes the same report in every run ([details](../differences.md#blastx--use_sw_tback-in-e-value-mode)).
- **Compressed word-table banks (`-word_size` `5`–`7`, low `-threshold`).** Allocates beyond 1024 overflow banks without aborting.
- **Hit sequence identity and metadata.** Every hit shows the protein sequence that was hit—rather than looking it up again by ID as NCBI BLAST+ does—in every output format, with `-db` and `-subject` ([each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)).

## What LOSAT refuses

Full `blastx` list: [What LOSAT refuses](../refusals.md).

- `-use_sw_tback` on query batches where NCBI never finishes or crashes; `-query_gencode 32`; `-remote` and `-entrez_query`.
- Infinite `-evalue` (`+inf`, `1e999`) or `1.7976931348623157e308` with `-comp_based_stats` `1`–`3`.
- `-matrix IDENTITY` at word sizes `5`–`7` (`-task blastx-fast` default); with `-ungapped`, `-matrix` names starting with `IDENTITY` other than `IDENTITY`, or a well-formed matrix file, for a query batch that can be scored or at word sizes `5`–`7`.
- Protein subjects over 5,000,000 residues from `-subject` or `-db` (without `-db_hard_mask`).
- `-db_hard_mask` on a database with a sequence whose overlapping or out-of-order masks LOSAT cannot search as NCBI BLAST+ does: one such sequence refuses the whole database ([blastx refusals](../refusals.md#blastx)). Other overlapping, nested or out-of-order masks (for example `segmasker`'s in A. thaliana TAIR10 and UniRef50) are searched as NCBI BLAST+ searches them, and a sequence whose NCBI rows depend on its neighbours is searched on its own ([overlapping masks](../differences.md#-db_hard_mask-with-overlapping-masks-that-reach-a-neighbouring-sequence)).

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
