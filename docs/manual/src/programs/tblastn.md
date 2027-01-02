<!-- description: LOSAT tblastn aligns protein queries or -in_pssm profiles against six-frame translated nucleotide genomes, with tblastn-fast and -db_gencode options. -->

# tblastn

`tblastn` aligns protein queries (or PSSM profiles via `-in_pssm`) against nucleotide subjects translated in all six reading frames.

## Synopsis

```bash
losat tblastn -query QUERY.faa -subject GENOME.fna [options]
losat tblastn -query QUERY.faa -db DB [options]
losat tblastn -in_pssm QUERY.pssm -subject GENOME.fna [options]
```

With the NCBI names installed ([Coming from NCBI BLAST+](../from-ncbi-blast.md)): `tblastn -query QUERY.faa -subject GENOME.fna [options]`.

## Tasks

`-task` picks a preset; unset options take its defaults.

| Task | Use it for | Defaults that differ |
|:---|:---|:---|
| `tblastn` (default) | General translated search | Word 3, threshold 13 |
| `tblastn-fast` | Faster translated search | Word 5, threshold 20 (compressed word table) |

## Genetic code of the subject

`-db_gencode` (default `1`) accepts NCBI codes `1`–`6`, `9`–`16`, and `21`–`33` (including `32` without `-in_pssm`, which NCBI's command line rejects). `-db` runs and `-db_gencode 1` match NCBI BLAST+ 2.17.0; with `-subject` and `-db_gencode` other than `1`, LOSAT translates subjects with that code for search, scores, E-values, and reports ([the decision record on genetic code 32 for local tblastn subjects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TLOSAN-LOCAL-GENCODE-32.md)), whereas NCBI uses code `1` and only prints the chosen code. For NCBI's exact output, leave `-db_gencode` at `1` or search a database with `-db`.

## Searching with a PSSM

`-in_pssm FILE` (`-in_pssm -` for stdin) replaces `-query` for PSI-TBLASTN searches (header `PSITBLASTN`), reading `PssmWithParameters` in ASN.1 text (`psiblast -out_pssm`), ASN.1 binary, or XML ([psiblast](psiblast.md)); compressed files are refused.

- **Scores and parameters.** PSSM scores and Karlin-Altschul values set cutoffs, E-values, and bit scores. Negative, `PLUS-INFINITY`, and `NOT-A-NUMBER` values give NCBI's E-values (`0.0`) and bit scores (`inf`, `-1.0`). Omitting `Seq-inst` `length` fails with `Warning: Cannot get sequence length ` (exit `3`). A `length` one less than the letters searches the first `length` letters; a frequency-ratios-only PSSM whose `length` is one less than its letters or more stops with NCBI's PSSM engine error (exit `3`). A gapped Lambda below `0`, or one so small (such as `1e-9`) that NCBI's search for the hit-saving cutoff passes 32-bit integers, gives a report with no hits ([small or negative Lambda](../differences.md#-in_pssm-with-a-very-small-or-negative-gapped-lambda)).
- **Rules and output.** `-comp_based_stats` and `-task tblastn-fast` are ignored; linking requires `-sum_stats true`; the word size is `2`–`4` and the matrix a standard one; subjects use code `1` (`-db_gencode` is still validated). Every `-outfmt` except `11` works. Molecule `other` queries search as proteins and match NCBI's display failures: `-outfmt 0` prints `Sequence with id ... no longer exists in database...alignment skipped`, `1`–`4` write empty sections, `5` stops at the first hit with NCBI's error, `15` and `16` omit the query report with NCBI's error, `13` and `14` leave empty files (exit `255`), and tabular formats stop at the first row reading query letters (default columns included) with NCBI's exception (exit `255`).
- **Refused with `-in_pssm`:** `-ungapped`; `-use_sw_tback` when hits exist (no-hit runs succeed); `-db_gencode 32`; `-outfmt 11` (not where NCBI stops earlier, before the search or at a search strategy request its stream cannot write: NCBI's error is written); `-mt_mode 1` with `-num_threads > 1` and `-db`; queries masked completely by `-seg`.

## Common options

`-query` (protein FASTA; default stdin or `-query -`; `.gz`, `.bz2`, `.zst` decompressed) and `-subject` (nucleotide FASTA translated in six frames, multi-threaded, excludes `-db`) read FASTA directly. `-db` searches `makeblastdb` / `losat makeblastdb` or NCBI nucleotide databases (`-db "a b"`; [BLAST databases](../databases.md)), filtered by `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion` (a taxid without its descendants), `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, and masked via `-db_soft_mask` or `-db_hard_mask` (`makeblastdb -mask_data`, or `makeblastdb -gi_mask` masks by id `0, 1, ...` or by the names in the alias file's `MASKLIST`; [Masks](../databases.md#masks)). `-query_loc START-STOP` (residues) and `-subject_loc START-STOP` (nucleotides, `-subject` only) are 1-based inclusive; `-lcase_masking` masks lowercase query letters.

| Option | Default | Meaning |
|:---|:---|:---|
| `-task`, `-evalue`, `-db_gencode` | `tblastn`, `10`, `1` | Preset (`tblastn`, `tblastn-fast`), E-value cutoff, subject genetic code |
| `-num_threads` | `1` | Threads (identical output, except damaged databases or errors: negative length, damaged ambiguity data, unreadable volume, or empty DB with `-in_pssm`; [What LOSAT refuses](../refusals.md)) |
| `-max_target_seqs`, `-max_hsps`, `-qcov_hsp_perc` | `500`, no limit, `0` | Max subjects per query, max HSPs per subject, min query coverage % |
| `-matrix`, `-gapopen`, `-gapextend` | `BLOSUM62`, `11`, `1` | Matrix (`BLOSUM45`/`50`/`62`/`80`/`90`, `PAM30`/`70`/`250`) and gap costs |
| `-comp_based_stats`, `-use_sw_tback`, `-ungapped` | `2`, off, off | Composition stats (`0`–`3`); Smith-Waterman traceback; ungapped (`-comp_based_stats 0`) |
| `-seg`, `-window_size`, `-sum_stats`, `-max_intron_length` | `12 2.2 2.5`, `40`, `true`, `0` | SEG (`no` disables); two-hit window (`0` one-hit); sum stats and max intron |
| `-culling_limit`, `-subject_besthit`, `-best_hit_overhang`, `-best_hit_score_edge` | `0`, off, off (`0.1` if one omitted) | Culling (drop a hit that at least this many higher-scoring hits envelop); per-subject best hit; Best Hit: keep only the best alignments for each region of the query (`> 0` and `< 0.5`; not with `-culling_limit`) |
| `-outfmt`, `-out` | `0`, standard output | Formats `0`–`16`, `18`, `20` (`13`, `14` need `-out`; not `11` with `-in_pssm`); output file |

Formats `6`, `7`, `10`, and `20` default to `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore` and accept custom fields (e.g. `-outfmt "6 qseqid sseqid pident sframe evalue"`) and `delim=` ([Output formats](../output-formats.md)). Full list: `losat tblastn -help`.

## Differences from NCBI BLAST+

Details for `tblastn`: [Differences from NCBI BLAST+](../differences.md) and [the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

- **Subject genetic code.** Local `-subject` honors `-db_gencode`, and `-db_gencode 32` is accepted without `-in_pssm` ([above](#genetic-code-of-the-subject)).
- **`-db_hard_mask` end masks.** A frame whose first unmasked part ends at a mask with no later part is searched over that part alone (NCBI reads the masked letters of the frame and can crash or report other alignments); a mask in the first two bases, in 1–2 trailing bases after the last whole codon, or an empty start mask searches the affected frame whole with masked bases masked (NCBI crashes).
- **One-hit starts (`-window_size 0`, low `-threshold`).** NCBI can read past its buffers and crash; LOSAT reads the letters past the end as the end marker.
- **Punctuation-only titles and very short sequences.** `-outfmt 0` writes a subject title made only of punctuation, and `-ungapped` with a very short query against one very short subject writes the linked hits ([short queries](../differences.md#very-many-short-queries-or-a-very-short-query-against-one-subject)); NCBI crashes on both.
- **Compressed word-table banks (`-task tblastn-fast` or `-word_size` `5`–`7`, low `-threshold`).** LOSAT searches to the end where NCBI aborts past 1024 overflow banks ([details](../differences.md#compressed-lookup-table-that-needs-more-than-1024-overflow-banks)).
- **Hit sequence identity and metadata.** When a protein query and its nucleotide gene share a name (such as `>gene1` under `-parse_deflines`) or two databases share an accession, NCBI BLAST+ looks each hit up again by ID and can show the other sequence without a message—for instance, the protein itself with 0% identity beside the right E-value—or drop hits or stop. LOSAT shows the sequence that was hit with `-db`, `-subject`, and `-in_pssm` in every output format `tblastn` supports (`-in_pssm` still refuses `-outfmt 11`), keeping NCBI's E-values, scores, coordinates, and hits ([each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)).

## What LOSAT refuses

Full `tblastn` list: [What LOSAT refuses](../refusals.md).

- `-use_sw_tback` with `-ungapped`, and rare `-use_sw_tback` pairs or batches where NCBI loops or crashes.
- With `-ungapped`: `-matrix` names starting with `IDENTITY` other than `IDENTITY`, or a well-formed matrix file, for a query batch that can be scored or at word sizes `5`–`7`.
- Infinite `-evalue` (`+inf`, `1e999`) or `1.7976931348623157e308` with `-comp_based_stats` `1`–`3`; `-matrix IDENTITY` at word sizes `5`–`7` (`-task tblastn-fast` default); `-remote` and `-entrez_query`.
- Subjects (or `-subject_loc` ranges) under 12 bases reaching traceback or ungapped re-evaluation; the `-in_pssm` refusals [above](#searching-with-a-pssm).

## Examples

Search a genome FASTA with protein queries:

<!-- example: tblastn-1 -->
```bash
losat tblastn -query proteins.faa -subject genome.fna -outfmt 6
```

`tblastn` database search with genetic code 4 (matches NCBI):

<!-- example: tblastn-2 -->
```bash
losat makeblastdb -in genome.fna -dbtype nucl -out genome_db
losat tblastn -query proteins.faa -db genome_db -db_gencode 4 -outfmt 6
```

`tblastn -subject` translated with genetic code 4:

<!-- example: tblastn-3 -->
```bash
losat tblastn -query proteins.faa -subject genome.fna -db_gencode 4 -outfmt 6
```

PSSM search against a genome:

<!-- example: tblastn-4 -->
```bash
losat tblastn -in_pssm query.pssm -subject genome.fna -outfmt 6
```

## See also

[blastp](blastp.md), [blastx](blastx.md), [tblastx](tblastx.md), [psiblast](psiblast.md), [makeblastdb](makeblastdb.md), [BLAST databases](../databases.md), [Output formats](../output-formats.md), [What LOSAT refuses](../refusals.md)
