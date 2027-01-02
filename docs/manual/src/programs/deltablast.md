<!-- description: Find distant protein homologs with LOSAT deltablast (DELTA-BLAST) using cdd_delta (-rpsdb) domain PSSMs, -num_iterations rounds, and -show_domain_hits. -->

# deltablast

`losat deltablast` searches a conserved-domain database with a protein query, builds a round-1 PSSM from matching domains, and searches a protein database or FASTA file with that PSSM. Later rounds run as in [psiblast](psiblast.md).

## Synopsis

```bash
losat deltablast -query QUERY.faa -db DB [options]
losat deltablast -query QUERY.faa -subject SUBJECT.faa [options]
```

With the NCBI names installed (see [Coming from NCBI BLAST+](../from-ncbi-blast.md)): `deltablast -query QUERY.faa -db DB [options]`.

## Input

- **Query.** `-query FILE` reads one or more protein FASTA queries (default `-` for stdin); `-query_loc START-STOP` searches a 1-based subrange.
- **Database or subject.** `-db NAME` names a protein BLAST database ([BLAST databases](../databases.md)). `-subject FILE` searches a protein FASTA file (`-subject_loc START-STOP` restricts it); multiple subjects are searched together in round 1 and each printed in its own report.
- **Domain database.** `-rpsdb NAME` (default `cdd_delta`, searched in `.` then `BLASTDB`): NCBI's `cdd_delta` (`blast/db/cdd_delta.tar.gz` on NCBI's FTP site) or one built by `makeprofiledb -dbtype delta`. Needs `.freq`, `.wcounts`, and `.obsr` besides RPS files (missing or unreadable files give NCBI's error).
- **Database filters.** `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion`, `-seqidlist`, `-negative_seqidlist`, `-gilist`, and `-negative_gilist` apply across all rounds.

## Rounds and PSSMs

Round 1 builds a PSSM from `-rpsdb` domains below `-domain_inclusion_ethresh` (default `0.05`), or starts from the scoring matrix if none match. `-num_iterations N` sets the maximum rounds (default `1`; `0` runs until convergence); round 2+ use `-inclusion_ethresh` (default `0.002`) as in [psiblast](psiblast.md). With `-num_iterations 0`, queries are batched up to 10,000 letters: all get round 1, and the batch's first query continues to later rounds.

- `-out_pssm FILE`, `-out_ascii_pssm FILE`, `-save_pssm_after_last_round`, and `-save_each_pssm` (`FILE.1`, `FILE.2`, ...) work as in [psiblast](psiblast.md#rounds-and-pssms), writing the domain PSSM first even at `-num_iterations 1`.
- `-comp_based_stats` defaults to `1` (`0`–`3`; `D`/`d`/`T`/`t` = `1`, `F`/`f` = `0`); every round (round 1 included) runs `2` and `3` as `1`, warning once on the first PSSM search.

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-query FILE`, `-query_loc START-STOP` | `-`, whole | Protein FASTA query and optional subrange |
| `-db NAME` or `-subject FILE` | | Target protein database or FASTA subjects |
| `-rpsdb NAME` | `cdd_delta` | DELTA-BLAST domain database |
| `-num_iterations N` | `1` | Maximum rounds (`0` until convergence) |
| `-domain_inclusion_ethresh E`, `-inclusion_ethresh E` | `0.05`, `0.002` | Domain cutoff (round 1) and hit cutoff (round 2+) |
| `-comp_based_stats MODE` | `1` | Composition-based statistics (values above) |
| `-show_domain_hits` | off | Prepend domain-search hits per query (with `-db` only) |
| `-out_pssm FILE`, `-out_ascii_pssm FILE` | | Write ASN.1 text or ASCII PSSM |
| `-save_pssm_after_last_round`, `-save_each_pssm` | off | Save post-final PSSM or numbered `FILE.1`, `FILE.2`, ... |
| `-pseudocount N`, `-evalue E`, `-max_target_seqs N` | `0`, `10`, `500` | PSSM pseudocount, report E-value cutoff, kept subjects |
| `-matrix NAME`, `-gapopen N`, `-gapextend N` | `BLOSUM62`, `11`, `1` | Matrix and gap penalties (other matrices: the matrix's own gap costs) |
| `-seg yes\|no\|"W L H"`, `-lcase_masking`, `-soft_masking` | `no`, off, off | Query SEG filter; lower-case letters of the query and subjects as masks; filters as soft masks |
| `-num_threads N` | `1` | Threads; output is identical except on the DB errors noted on [psiblast](psiblast.md#common-options) |
| `-outfmt FORMAT`, `-html`, `-out FILE` | `0`, off, stdout | Format (`0`–`16`, `18`, `20`), HTML (`0`–`4`, `18`), output path |
| `-export_search_strategy FILE` | | Write one `Blast4-request` (ASN.1 text) per query batch |

The other options that `psiblast` also has (such as `-word_size`, `-threshold`, `-gap_trigger`, X-drops, `-qcov_hsp_perc`, `-max_hsps`, `-use_sw_tback`) work as in [psiblast](psiblast.md). All options: `losat deltablast -help`.

## Output

Writes `-outfmt` `0`–`16`, `18`, and `20` (custom fields on `6`, `7`, `10`, `20`; `-html` on `0`–`4` and `18`), matching NCBI BLAST+ 2.17.0 `deltablast -num_threads 1` across stdout, stderr, exit status, strategies, and PSSM files at every thread count (apart from the differences below and thread-dependent DB errors), with `DELTABLAST (LOSAT 0.2.0)`, `ident` `LOSAT 0.2.0` in `-outfmt 11` and `-export_search_strategy`, and `LOSAT ...` error prefixes; see [Output formats](../output-formats.md).

- Per-round layout follows [psiblast](psiblast.md#output) (`8`, `9`, `11`, `12`, `18` per round; `-outfmt 11` honors `ARCHIVE_FORMAT` for ASN.1 text/binary/XML and round-trips through [blast_formatter](blast_formatter.md), except with `-show_domain_hits` and `-num_iterations` other than `1`). In `13`–`16` (`13`/`14` need `-out` and write one file per report beside it), with `-num_iterations 0` and several queries read together, the batch's first query gets two reports: its round 1 among the others' and its later rounds last (where it has the same whole ID as the first query of the batch's trailing run of queries with the same whole ID, its later rounds join that run's report).
- `-show_domain_hits` prepends `rpsblast`-style domain hits (`Results from domain search` in `0`–`4`, an earlier `Iteration` in `5` and `13`–`16`, before protein rows in tabular/Seq-annot outputs; omitted from `11` at `-num_iterations 1`, while pairwise domain hits precede archives when `-num_iterations != 1`; all batch queries' domain hits come first at `-num_iterations 0`) and names `Conserved Domain Database:` in header and footer. With `-num_iterations` other than 1, a `PRE_FETCH_SEQS_LIMIT` that is not a number comes after the batch's domain reports, as in NCBI BLAST+; `13`–`16`, which write a query's report only when the next query's results come, leave out the domain hits of the batch's last query (and of any queries right before it with the same whole ID, which share its report).
- `-query_loc START-STOP` reports subrange coordinates with full record length (range length in `-outfmt 5`), stores the whole record with `RequiredStart`/`RequiredEnd` in archives and strategies, and prints domain hits in record coordinates.

## Differences from NCBI BLAST+

- **`-outfmt 13`–`16` with `-db`.** LOSAT heads every query with its own ID, title and length and writes each alignment with its coordinates and letters in every round, as in `-outfmt 5`; for the last query of a query batch, NCBI BLAST+ 2.17.0 omits the query title, coordinates and aligned letters, or with `-parse_deflines` writes those of a database sequence with the query's ID or of a query of the next batch ([Differences from NCBI BLAST+](../differences.md#psiblast-and-deltablast-with--db-in--outfmt-13-to-16), [exception #NNNN](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/NNNN.md)).
- **Hit sequence identity and metadata.** LOSAT shows every hit in `deltablast` with the sequence (or domain profile, with `-show_domain_hits`) that was hit, in every output format and every round, with `-db` and `-subject` (also: the domain PSSM of round 1 and the PSSMs of the later rounds); NCBI BLAST+ looks each hit and domain up again by its ID ([Each hit shows the sequence that was hit](../differences.md#each-hit-shows-the-sequence-that-was-hit)).
- **Tied domain hits**: stable sorting keeps equal-E-value hits of one domain in domain-search order, whereas NCBI's unstable sort can trim overlaps differently and change the PSSM and results ([Differences from NCBI BLAST+](../differences.md#deltablast-domain-hits-that-tie)).
- **`-query_loc` with domain hits past the subrange length**: completes the search of the part, where NCBI writes outside its memory and usually crashes ([Differences from NCBI BLAST+](../differences.md#deltablast-a--query_loc-part-that-ncbi-crashes-on)).

## What LOSAT refuses

Not yet supported: `deltablast` in LOSAT Web and the `losat` npm package (runs on the command line, in the Rust library and in `pylosat`). `-outfmt` `17`, `19`, `21`, and `13`/`14` without `-out` give NCBI's errors. Refused inputs (full list on [What LOSAT refuses](../refusals.md#deltablast)):

- `-remote`, `-entrez_query`, `-import_search_strategy`, and multi-volume `-rpsdb` domain databases.
- `-use_sw_tback` non-terminating pairs or crashing queries/rounds, including a failed last alignment after keeping one (prior batches/rounds written; [Rare and pathological inputs](../refusals-edge-cases.md#deltablast)).
- `-window_size 0` with low `-threshold` negative-length one-hit 11-letter windows passing a PSSM's end (prior reports written), and some multi-query runs where NCBI crashes.
- **`-outfmt` `13`–`16` with `-db` and `-show_domain_hits`**: damaged taxonomy DBs logging messages on `-rpsdb` (or `-db` with rounds), except when [the last entry begins past the end of a non-empty `taxdb.btd`](../differences.md#a-taxonomy-database-whose-taxdbbtd-is-too-short), where the report is written.
- **`-outfmt` `13`–`16` with `-db`, `-parse_deflines` and `-num_iterations` other than `1`**: a multi-batch run where a batch's first query has the same whole ID as the prior batch's first query or trailing same-ID run and one of the two batches holds several queries ([What LOSAT refuses](../refusals.md#deltablast)).

## Examples

Run three rounds against a protein database:

```bash
losat deltablast -query query.faa -db proteins -num_iterations 3 -outfmt 6
```

Use a custom domain database path and save the domain PSSM:

```bash
losat deltablast -query query.faa -db proteins -rpsdb /data/cdd_delta -out_ascii_pssm query.pssm.txt
```

## See also

- [psiblast](psiblast.md), [rpsblast](rpsblast.md), [makeprofiledb](makeprofiledb.md), [makeblastdb](makeblastdb.md), [Output formats](../output-formats.md)
