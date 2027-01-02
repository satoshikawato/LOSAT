<!-- description: Compare distant coding regions in six frames across nucleotide FASTA or BLAST databases with LOSAT tblastx, -query_gencode, and -db_gencode. -->

# tblastx

`tblastx` translates nucleotide queries and subjects in all six frames to find distant coding homology (such as between viral genomes or a transcript and a genome).

## Synopsis

```bash
losat tblastx -query QUERY.fna -subject SUBJECT.fna [options]
losat tblastx -query QUERY.fna -db DB [options]
```

With the NCBI names installed ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `tblastx -query QUERY.fna -subject SUBJECT.fna [options]`.

## Genetic code of the subject

`-query_gencode` and `-db_gencode` (both default `1`) accept NCBI codes `1`–`6`, `9`–`16`, `21`–`31`, and `33`. `-db` searches, `-db_gencode 1`, and `-query_gencode` match NCBI BLAST+ 2.17.0; with `-subject` and `-db_gencode` other than `1`, LOSAT translates subjects with that code for search, scores, E-values, and reports as [`tblastn`](tblastn.md#genetic-code-of-the-subject) does ([the decision record on genetic codes for local tblastx subjects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TBLASTX-LOCAL-SUBJECT-GENCODE.md)), whereas NCBI uses code `1` and only prints the chosen code. For NCBI's exact output, leave `-db_gencode` at `1` or search a database with `-db`.

## Common options

`-query` (default stdin or `-query -`; `.gz`, `.bz2`, `.zst` decompressed) and `-subject` (same forms, multi-threaded, excludes `-db`) read nucleotide FASTA. `-db` searches `makeblastdb` / `losat makeblastdb` or NCBI nucleotide databases (`-db "a b"`; [BLAST databases](../databases.md)), filtered by `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion` (a taxid without its descendants), `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, and masked with `-db_soft_mask` or `-db_hard_mask` (`makeblastdb -mask_data`, or `makeblastdb -gi_mask` masks by id `0, 1, ...` or by the names in the alias file's `MASKLIST`; [Masks](../databases.md#masks)). `-strand` (`both`, `plus`, `minus`) restricts query frames while subjects always use all six frames. `-query_loc START-STOP` and `-subject_loc START-STOP` (`-subject` only) are 1-based inclusive nucleotide ranges; `-lcase_masking` masks lowercase query bases.

| Option | Default | Meaning |
|:---|:---|:---|
| `-evalue`, `-num_threads` | `10`, `1` | E-value cutoff; threads (identical output, except damaged DBs with negative length or unreadable volume; [What LOSAT refuses](../refusals.md)) |
| `-query_gencode`, `-db_gencode`, `-strand` | `1`, `1`, `both` | Query and subject genetic codes; query strands |
| `-max_target_seqs`, `-max_hsps`, `-qcov_hsp_perc` | `500`, no limit, `0` | Max subjects per query, max HSPs per subject, min query-frame coverage % |
| `-matrix`, `-word_size`, `-threshold` | `BLOSUM62`, `3`, `13` (or matrix suggestion) | Matrix, seed word size, neighbour score threshold |
| `-window_size`, `-xdrop_ungap`, `-seg` | `40`, `7`, `12 2.2 2.5` | Two-hit window (`0` one-hit); ungapped X-drop (bits); SEG (`no` disables) |
| `-sum_stats`, `-max_intron_length` | `true`, `0` | Sum statistics; only `0` is valid for `-max_intron_length` (other values fail with an options error as in NCBI) |
| `-culling_limit`, `-subject_besthit`, `-best_hit_overhang`, `-best_hit_score_edge` | `0`, off, off (`0.1` if one omitted) | Culling (drop a hit that at least this many higher-scoring hits envelop); per-subject best hit; Best Hit: keep only the best alignments for each region of the query (`> 0` and `< 0.5`; not with `-culling_limit`) |
| `-dbsize`, `-searchsp` | from data | Effective database size or search space |
| `-outfmt`, `-out` | `0`, standard output | Formats `0`–`16`, `18`, `20` (`13`, `14` require `-out`); output file |

Formats `6`, `7`, `10`, and `20` default to `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore` (`std`) and accept custom columns (e.g. `-outfmt "6 std qframe sframe"`) and `delim=` ([Output formats](../output-formats.md)). Full list: `losat tblastx -help`.

## Differences from NCBI BLAST+

Details for `tblastx`: [Differences from NCBI BLAST+](../differences.md) and [the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

- **Local `-subject` `-db_gencode`.** Non-default `-db_gencode` translates local subjects ([above](#genetic-code-of-the-subject)).
- **Cutoff overflow (`K * searchsp / E` past `double`).** On large genome pairs at default options where NCBI overflows to word cutoff 1 and exhausts memory or time, LOSAT keeps the equal finite cutoff and writes hits; finite-cutoff runs match byte for byte, while with an extreme `-searchsp` and `-evalue` on small inputs NCBI reports more rows than LOSAT ([cutoff overflow](../differences.md#cutoff-quotients-past-the-range-of-a-double)).
- **`-db_hard_mask` end masks.** A frame whose first unmasked part ends at a mask with no later part is searched over that part alone (NCBI scans masked bases and can crash or report other alignments, some of them many times); a mask in the first two bases, in 1–2 trailing bases after the last whole codon, or an empty start mask searches the affected frame whole with masked bases masked (NCBI crashes).
- **Punctuation-only titles and short-query linking.** `-outfmt 0` prints punctuation-only subject titles; when a query batch's average translated length rounds to 0, or for a very short query against a very short subject, against one subject sequence, LOSAT writes linked hits instead of crashing ([short queries](../differences.md#very-many-short-queries-or-a-very-short-query-against-one-subject)).
- **Hit sequence identity and metadata.** Every hit shows the sequence that was hit—rather than looking it up again by ID as NCBI BLAST+ does—in every output format, with `-db` and `-subject`, keeping NCBI's E-values, scores, and hits ([each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)). Coordinates match NCBI too, except with `-subject_loc` and `-parse_deflines` when a subject's ID is a shorter form of the query's ID (without the version, or the name or the accession alone, such as `gb|X|`, `gb||N`, or `gb|X.1|` for the query `gb|X.1|N`): LOSAT writes the record's coordinates, where NCBI BLAST+ leaves the coordinates of the searched range (with `-subject_loc 13-300`, NCBI writes 1–288).

## What LOSAT refuses

Full `tblastx` list: [What LOSAT refuses](../refusals.md).

- `-db_gencode 32` and `-query_gencode 32`; `-remote` and `-entrez_query`.
- `-matrix` names starting with `IDENTITY` other than `IDENTITY`, or a well-formed matrix file, for a query batch that can be scored.
- `-xdrop_ungap` of ~15,000 bits or more (`BLOSUM62`) when an extension crosses into the next query frame.
- Subjects (or `-subject_loc` ranges) under 12 bases reaching ungapped re-evaluation.

## Examples

Six-frame comparison of two FASTA files with frame columns:

<!-- example: tblastx-1 -->
```bash
losat tblastx -query genome_a.fna -subject genome_b.fna -outfmt "6 std qframe sframe"
```

`tblastx` database search with genetic code 4 (matches NCBI):

<!-- example: tblastx-2 -->
```bash
losat makeblastdb -in genome_b.fna -dbtype nucl -out genome_b_db
losat tblastx -query genome_a.fna -db genome_b_db -query_gencode 4 -db_gencode 4 -outfmt 6
```

`tblastx -subject` translated with genetic code 4:

<!-- example: tblastx-3 -->
```bash
losat tblastx -query genome_a.fna -subject genome_b.fna -query_gencode 4 -db_gencode 4 -outfmt 6
```

## See also

[blastn](blastn.md), [blastx](blastx.md), [tblastn](tblastn.md), [makeblastdb](makeblastdb.md), [BLAST databases](../databases.md), [Output formats](../output-formats.md), [What LOSAT refuses](../refusals.md)
