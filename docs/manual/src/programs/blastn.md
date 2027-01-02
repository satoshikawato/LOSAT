<!-- description: Align nucleotide queries with LOSAT blastn using megablast, blastn, dc-megablast, blastn-short, or rmblastn options, DUST masking, indexes, and SAM output. -->

# blastn

`blastn` aligns nucleotide queries against nucleotide subjects, from near-identical copies (`megablast`) to divergent sequences, short queries (`blastn-short`) and matrix-only raw scoring (`rmblastn`).

## Synopsis

```bash
losat blastn -query QUERY.fa -subject SUBJECT.fa [options]
losat blastn -query QUERY.fa -db DB [options]
```

With the NCBI names installed ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `blastn -query QUERY.fa -subject SUBJECT.fa [options]`.

## Tasks

`-task` picks a preset; omitted options use its defaults.

| Task | Use it for | Defaults that differ |
|:---|:---|:---|
| `megablast` (default) | Highly similar sequences | Word 28, reward 1, penalty -2, linear gaps 0/0, prelim gapped X-drop 25 |
| `blastn` | Divergent sequences | Word 11, reward 2, penalty -3, gap open 5, gap extend 2 |
| `dc-megablast` | Cross-species matches | Discontiguous words (11 of 18, `coding`), reward 2, penalty -3, gaps 5/2, two-hit window 40 |
| `blastn-short` | Short queries | Word 7, reward 1, penalty -3, gaps 5/2, `-evalue 1000`, `-dust no` |
| `rmblastn` | Matrix-only raw scores | `blastn` defaults with `-reward 0 -penalty 0` |

Under `-task rmblastn` or `-reward 0 -penalty 0`, alignments score with the 1/-3 nucleotide matrix, `-xdrop_ungap`, `-xdrop_gap`, and `-xdrop_gap_final` are raw scores, and preliminary search filters by raw score (`-min_raw_gapped_score` if given) while `-evalue` filters final hits; `-outfmt 0` prints raw scores (` Score = 2722`) without subject list or Karlin-Altschul lines, whereas tabular outputs keep bit scores and E-values. `-template_type` (`coding`, `optimal`, `coding_and_optimal`) and `-template_length` (`16`, `18`, `21`) tune `dc-megablast`.

## Common options

`-query` (default stdin or `-query -`; `.gz`, `.bz2`, `.zst` decompressed) and `-subject` (same forms, multi-threaded, excludes `-db`) read nucleotide FASTA. `-db` searches `makeblastdb` / `losat makeblastdb` or NCBI databases (`-db "a b"`; [BLAST databases](../databases.md)), filtered with `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion` (a taxid without its descendants), `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, and masked with `-db_soft_mask` or `-db_hard_mask` (`makeblastdb -mask_data`, or `makeblastdb -gi_mask` masks by id `0, 1, ...` or by the names in the alias file's `MASKLIST`). `-query_loc START-STOP` and `-subject_loc START-STOP` (`-subject` only) are 1-based inclusive. `-lcase_masking` masks lowercase query bases; `-soft_masking false` replaces masked bases with `N` during search; `-filtering_db DB` masks repeat-database matches using NCBI's fixed repeat settings.

| Option | Default | Meaning |
|:---|:---|:---|
| `-task`, `-strand`, `-evalue` | `megablast`, `both`, `10` (`1000` short) | Preset; query strands (`both`, `plus`, `minus`); E-value cutoff |
| `-num_threads`, `-max_target_seqs`, `-max_hsps` | `1`, `500`, none | Threads (`-subject` included; identical output at every count); max subjects per query, max HSPs per subject |
| `-perc_identity`, `-qcov_hsp_perc` | `0`, `0` (off) | Min % identity and query coverage |
| `-best_hit_overhang`, `-best_hit_score_edge` | off (`0.1` if one omitted) | Best Hit: keep only the best alignments for each region of the query (`> 0` and `< 0.5`; not with `-culling_limit`) |
| `-word_size`, `-reward`, `-penalty`, `-gapopen`, `-gapextend` | by task | Seed size, match/mismatch scores, gap costs |
| `-dust` | `20 64 1` (`no` short) | Low-complexity query filter (DUST): `yes`, `no`, or `"LEVEL WINDOW LINKER"` |
| `-dbsize`, `-searchsp`, `-sorthits`, `-sorthsps` | from data, E-value | Effective size/search space; order of subjects (formats `0`–`4`) and of HSPs (format `0`) |
| `-outfmt`, `-out` | `0`, stdout | `0`–`16`, `17` (SAM, `blastn` only), `18`, `20` (`13`, `14` need `-out`); output file |

Formats `6`, `7`, `10`, and `20` default to `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore` (`std`) and take custom fields (e.g. `-outfmt "6 qseqid sseqid pident evalue qcovs"`) and `delim=` ([Output formats](../output-formats.md)). Field names and all options: `losat blastn -help`.

## Differences from NCBI BLAST+

Details: [Differences from NCBI BLAST+](../differences.md) and [the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

- **Cutoff double overflow (`K * searchsp / E`).** On large genome pairs at `-evalue 1e-300` (or extreme `-searchsp`/`-evalue`), x86-64 NCBI uses a cutoff of 1 and extends every seed; LOSAT keeps the finite cutoff `ln K + ln searchsp - ln E`. A few tied alignments can differ from NCBI's run (they match NCBI's `-evalue 1e-290` output), and extreme `-searchsp` can report fewer rows ([cutoff overflow](../differences.md#cutoff-quotients-past-the-range-of-a-double)).
- **`-db_hard_mask` tail masks.** At word sizes of 11 or more, a sequence whose first mask runs to its end (e.g. a masked poly-A tail) is searched only before the mask; NCBI scans the masked bases and can crash or lose hits.
- **Punctuation-only titles.** `-outfmt 0` writes punctuation-only subject titles where NCBI crashes.
- **Very large gap costs and X-drops in dynamic programming.** With `-task blastn`, `-task dc-megablast`, `-task blastn-short` or `-task megablast -no_greedy`, gap costs where `2 * (gapopen + gapextend) + gapextend` is above `2^31` give the alignments of the exact calculation, where NCBI BLAST+ overflows 32-bit arithmetic and writes no hits or stops (where its arithmetic does not overflow, LOSAT writes NCBI BLAST+'s output). In rare alignments of more than about 32,768 matched bases where NCBI BLAST+ reads memory it did not write (gap costs between about `3.6e8` and that overflow with very large scores, or ordinary gap costs with scores near NCBI BLAST+'s limit for one letter and `-xdrop_gap_final` of about 60,000 bits or more), LOSAT writes the one alignment of exact 64-bit arithmetic, the same in every run ([very large gap costs and X-drops](../differences.md#very-large-gap-costs-and-x-drops-in-blastn-dynamic-programming)).
- **Hit sequence identity and metadata.** Every hit shows the sequence that was hit—rather than looking it up again by ID as NCBI BLAST+ does—in every output format (including SAM, `-outfmt 17`, and the archive, `-outfmt 11`), with `-db` and `-subject` ([Each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)). Coordinates match NCBI too, except with `-subject_loc` and `-parse_deflines` when a subject's ID is a shorter form of the query's ID (without the version, or the name or the accession alone, such as `gb|X|`, `gb||N`, or `gb|X.1|` for the query `gb|X.1|N`): LOSAT writes the record's coordinates, where NCBI BLAST+ leaves the coordinates of the searched range (with `-subject_loc 13-300`, NCBI writes 1–288).

## What LOSAT refuses

Full `blastn` list: [What LOSAT refuses](../refusals.md).

- `-reward 0` with `-penalty` != `0`, or `-reward 0 -penalty 0` with greedy `-task megablast`; `-remote` and `-entrez_query`.
- `-use_index true` on inconsistent sections, a mismatched database, or a seed at/past sequence end (some other damaged or wrong-version volumes, and short old-style indexes not named for a database with a searched volume across multiple query batches or chunks, stop with NCBI's error; [What LOSAT refuses](../refusals.md#blastn)). Valid indexes and fallback warnings (missing index, unreadable first header, `-word_size` below index minimum) match NCBI; see [partial-volume indexes](../differences.md#blastn--use_index-true-with-an-index-of-only-some-volumes), [indexed `-db_hard_mask`](../differences.md#blastn--use_index-true-with--db_hard_mask), and [old-style indexes](../differences.md#blastn--use_index-true-with-old-style-indexes).
- `-db_hard_mask` with `-task blastn-short` on end-masked sequences, or on overlapping/out-of-order masks.
- `-xdrop_gap` or `-xdrop_gap_final` so large that NCBI's 32-bit arithmetic overflows, and a very large `-xdrop_ungap` (such as `1e10`) with `-subject` when an alignment starts before the query's first base (`-db` searches run as in NCBI BLAST+).

## Examples

Tabular `megablast`:

<!-- example: blastn-1 -->
```bash
losat blastn -query query.fa -subject subject.fa -outfmt 6
```

Stdin query with custom fields:

<!-- example: blastn-2 -->
```bash
cat query.fa | losat blastn -query - -subject subject.fa -task blastn -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qcovs"
```

Database build and search:

<!-- example: blastn-3 -->
```bash
losat makeblastdb -in subject.fa -dbtype nucl -out subject_db
losat blastn -query query.fa -db subject_db -task blastn -outfmt 7
```

Short-oligomer search:

<!-- example: blastn-4 -->
```bash
losat blastn -query primers.fa -subject target.fa -task blastn-short -evalue 1e-3 -outfmt 6
```

## See also

[blastp](blastp.md), [blastx](blastx.md), [tblastn](tblastn.md), [tblastx](tblastx.md), [makeblastdb](makeblastdb.md), [BLAST databases](../databases.md), [Output formats](../output-formats.md), [What LOSAT refuses](../refusals.md)
