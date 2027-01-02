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

Writes `-outfmt` `0`–`16`, `18`, and `20` (custom fields on `6`, `7`, `10`, `20`; `-html` on `0`–`4` and `18`), matching NCBI BLAST+ 2.17.0 `deltablast -num_threads 1` across stdout, stderr, exit status, strategies, and PSSM files at every thread count (apart from tied domain hits and thread-dependent DB errors), with `DELTABLAST (LOSAT 0.2.0)`, `ident` `LOSAT 0.2.0` in `-outfmt 11` and `-export_search_strategy`, and `LOSAT ...` error prefixes; see [Output formats](../output-formats.md).

- Per-round layout follows [psiblast](psiblast.md#output) (`8`, `9`, `11`, `12`, `18` per round; `-outfmt 11` honors `ARCHIVE_FORMAT` for ASN.1 text/binary/XML and round-trips through [blast_formatter](blast_formatter.md), except with `-show_domain_hits` and `-num_iterations` other than `1`). In `13`–`16` (`13`/`14` need `-out` and write one file per report beside it), with `-num_iterations 0` and several queries read together, the batch's first query gets two reports: its round 1 among the others' and its later rounds last (where its Seq-id matches that of the first query of the batch's trailing run of matching Seq-ids, its later rounds join that run's report).
- `-show_domain_hits` prepends `rpsblast`-style domain hits (`Results from domain search` in `0`–`4`, an earlier `Iteration` in `5` and `13`–`16`, before protein rows in tabular/Seq-annot outputs; omitted from `11` at `-num_iterations 1`, while pairwise domain hits precede archives when `-num_iterations != 1`; all batch queries' domain hits come first at `-num_iterations 0`) and names `Conserved Domain Database:` in header and footer. With `-num_iterations` other than 1, an error of the first round's prefetch (a failed load from `-db` or a `PRE_FETCH_SEQS_LIMIT` that is not a number) comes after the batch's domain reports, as in NCBI BLAST+; `13`–`16`, which write a query's report only when the next query's results come, leave out the domain hits of the batch's last query (and of any queries right before it with a matching ID, which share its report).
- `-query_loc START-STOP` reports subrange coordinates with full record length (range length in `-outfmt 5`), stores the whole record with `RequiredStart`/`RequiredEnd` in archives and strategies, and prints domain hits in record coordinates.

## Differences from NCBI BLAST+

- **Tied domain hits**: stable sorting keeps equal-E-value hits of one domain in domain-search order, whereas NCBI's unstable sort can trim overlaps differently and change the PSSM and results ([Differences from NCBI BLAST+](../differences.md#deltablast-domain-hits-that-tie)).
- **`-query_loc` with domain hits past the subrange length**: completes the search of the part, where NCBI writes outside its memory and usually crashes ([Differences from NCBI BLAST+](../differences.md#deltablast-a--query_loc-part-that-ncbi-crashes-on)).

## What LOSAT refuses

Not yet supported: `deltablast` in LOSAT Web and the `losat` npm package (runs on the command line, in the Rust library and in `pylosat`). `-outfmt` `17`, `19`, `21`, and `13`/`14` without `-out` give NCBI's errors. Refused inputs (full list on [What LOSAT refuses](../refusals.md#deltablast)):

- `-remote`, `-entrez_query`, `-import_search_strategy`, and multi-volume `-rpsdb` domain databases.
- `-use_sw_tback` non-terminating pairs or crashing queries/rounds, including a failed last alignment after keeping one (prior batches/rounds written; [Rare and pathological inputs](../refusals-edge-cases.md#deltablast)).
- `-window_size 0` with low `-threshold` negative-length one-hit 11-letter windows passing a PSSM's end (prior reports written), and some multi-query runs where NCBI crashes.
- **`-outfmt` `13`–`16` with `-db`**, for a query whose report NCBI makes after it drops the query: the ID-collision and scope cases of [psiblast](psiblast.md#what-losat-refuses) across single/multiple query batches and batch-ending reports (the trailing matching-Seq-id run; for `-num_iterations 0`, see [What LOSAT refuses](../refusals.md#deltablast)), plus:
  - under `-show_domain_hits`:
    - `-rpsdb` ID collisions: refused after the domain search, before round 1's reports (only the prolog is written), when `-db` holds an unserved matching or equivalent ID; at batch end in one-batch runs only when the batch's domain loads hold another `-rpsdb` sequence (other than the one `-rpsdb`'s lookup gives) with a matching or equivalent ID; before round 1 in multi-batch runs; or in a batch-ending report when a hit ID may be served by `-rpsdb` and matches a batch query (first lookup hit holding it, or unreadable lookup; where another `-rpsdb` sequence has the ID, one-batch runs are refused only at batch end and only when the batch's domain loads hold that other sequence, else the hit is written; multi-batch runs are refused before round 1), except where `-rpsdb`'s and `-db`'s loads both fail. Other `-rpsdb`-held hits write the domain sequence.
    - damaged taxonomy DBs logging messages on `-rpsdb` (or `-db` with rounds), except when [the last entry begins past the end of a non-empty `taxdb.btd`](../differences.md#a-taxonomy-database-whose-taxdbbtd-is-too-short), where the report is written.
    - failed `-rpsdb` loads in deferred reports: written where `-db`'s own load fails alike, and still refused where `-db`'s load succeeds.
  - in a batch-ending report showing the query as a `-db` sequence: a reported `-db` hit matching a next-batch query ID;
  - with rounds and `-parse_deflines`: a batch whose first query shares the ID of the prior batch's first query or trailing matching-Seq-id run when either batch holds multiple queries.
- **`-show_domain_hits`, a hit whose sequence cannot be loaded by its ID** (any `-outfmt`; full rule on [Rare and pathological inputs](../refusals-edge-cases.md#shared-query-and-subject-ids--parse_deflines)):
  - a domain section's hit whose `-rpsdb` lookup gives its own sequence that `-rpsdb` does not keep and whose `-db` load fails, with no query in the report's scope holding its ID and prefetch not loading it: refused in `-outfmt 0`–`4`, `-outfmt 11` with `-num_iterations` other than `1`, the default `-outfmt 6`, `7`, `10` and `20`, tables with `sacc` or `saccver`, tables that read the subject's letters or identities and none of its IDs, titles, taxonomy, or strand, and `staxid` in the first row of a query's report. The other formats write the failed load as NCBI does. Every format is refused where `-rpsdb`'s lookup gives another sequence, or where the prefetch loads the ID (unless the `-db` report's prefetch stops the run first, as in NCBI);
  - a hit of either report that would be written as a failed load, as a sequence that neither database gives, or as a `-db` sequence in the domain section, where another sequence of `-rpsdb` or `-db` holds its ID (only `-rpsdb`'s other sequences count for a domain section's hit whose own `-rpsdb` load fails, for a `-db` hit where the lookup of the ID in `-db` itself fails, and for a `-db` hit that neither database gives where the lookup of the ID in `-db` gives another sequence first; for a domain section's hit that `-rpsdb` does not give and `-db` does, only another sequence of `-db` that holds the ID and another ID counts), whether or not that other sequence is loaded first. Formats that load no sequence (such as `-outfmt 8`, or a table of `slen` alone) are still written for a domain section's hit, and for a `-db` hit when the run builds no profile from its hits; but with `-num_iterations 1` and prefetch on, a table of `slen` alone is refused at a domain section's hit that neither database gives. There is one exception, with `-num_iterations 1` and prefetch on: at a domain section's hit or a `-db` hit that neither database gives, a table that reads nothing of the sequence (such as `-outfmt "6 qseqid evalue"`) is refused too where the other sequence (or the hit's own `-rpsdb` sequence with a different ID) cannot be loaded by the hit's ID, because NCBI BLAST+ can then stop with `exit status 2`. `-outfmt 8`, `9` and `12`, which do not prefetch by default, are still written.
  - a hit whose description line (`-outfmt 0`–`4`, also with `-html`, and the domain sections of `-outfmt 11` with `-num_iterations` other than `1`) lists it by another of its sequence's IDs: refused (unless `-num_descriptions 0`) for a domain section's hit that `-db` serves where another sequence of `-rpsdb` or `-db` holds the listed ID, for a `-db` hit that `-rpsdb` serves where another sequence of `-rpsdb` holds it, and for a `-db` hit that `-db` serves where a sequence of `-rpsdb` holds the listed ID or another `-db` sequence also holds the hit's ID and would be listed by an ID that a sequence of `-rpsdb` holds (the same accession and version with and without a name count as one ID). Otherwise LOSAT writes the title of the listed ID, as NCBI does except in the rare cases listed under **Another sequence with the same ID, not refused** in [Rare and pathological inputs](../refusals-edge-cases.md#shared-query-and-subject-ids--parse_deflines).
  - a `-db` sequence that a domain section's hit loads, or an `-rpsdb` sequence that any hit loads: refused, in every format that shows the sequence, where it holds, in any of its definition lines, the ID of another hit that LOSAT would write as another sequence (the same accession and version with and without a name count as one ID), because NCBI can show the loaded sequence at that hit; a hit that certainly comes before the load, a hit that `-rpsdb` serves where the loaded sequence is from `-db`, and two domain section hits that `-rpsdb` serves, are not refused.
  - rare cases of two sequences that share an ID where LOSAT writes another title, length or sequence than NCBI with `exit status 0`: see [Rare and pathological inputs](../refusals-edge-cases.md#shared-query-and-subject-ids--parse_deflines).
- **`-outfmt` `6`, `7`, `10`, and `20` with `-db` and `-show_domain_hits`**: an `slen` row (with no field that names the subject or reads its title, taxonomy, or strand) on a `-db` hit that loads normally from `-db` while `-rpsdb`'s lookup of its ID gives a sequence of another length (including a `-db` sequence without parsed IDs, `gnl|BL_ORD_ID|N`, using `-rpsdb` sequence `N`), or on a domain section's own row whose subject is held by a `-db` record of another length, for a sequence that no earlier round of the query included, when the report's own prefetch fails, or when the report's own prefetch is off (such as `PRE_FETCH_SEQS_LIMIT=0`, or a limit below the report's number of hits) and either the row also has a field that reads the aligned letters (such as `qseq`, `sseq`, `pident`, `mismatch`, `positive`, `ppos`, `btop`, or `nident`) or it is a later round (`-num_iterations` 2 or more, including later rounds of `-num_iterations 0`); on a domain section's row in a run with `-num_iterations` other than 1 (2 or more, or 0), which NCBI writes before any prefetch whatever `PRE_FETCH_SEQS_LIMIT` says, when the row also has a field that reads the aligned letters (otherwise `slen` alone writes the `-rpsdb` length); on a `-db` report's row in a one-round run where that report's own prefetch is off while the domain results' may have run (a limit below the `-db` report's number of hits but not below the domain results') when the domain results' prefetch fails, is not known to LOSAT, loaded the row's ID for another `-db` sequence or as another ID of a loaded one, or loaded any `-db` sequence where the row's ID has no fixed handle (any accession-type ID — GenBank, EMBL, DDBJ, RefSeq, Swiss-Prot, PIR, and the others — with neither accession nor name, or a `giim` ID; where that prefetch loaded none, `slen` alone writes the `-rpsdb` length); or on a domain section's row in a one-round run where that section's own prefetch is off while the `-db` prefetch may have run (a limit below the section's number of hits but not below the `-db` report's) when the batch's `-db` prefetch (which NCBI runs before it) ran, failed, or is not known (full rule on [Rare and pathological inputs](../refusals-edge-cases.md#databases-with-parsed-ids)).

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
