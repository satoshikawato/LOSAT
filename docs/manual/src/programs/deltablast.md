# deltablast

`losat deltablast` finds distant relatives of a protein. It first looks for conserved domains in your query by searching a domain database, builds a position-specific scoring matrix (PSSM) from the domains it finds, and searches a protein database with that matrix. Further rounds work as in [psiblast](psiblast.md).

## Synopsis

```bash
losat deltablast -query QUERY.faa -db DB [options]
losat deltablast -query QUERY.faa -subject SUBJECT.faa [options]
```

With the NCBI names installed (see [Coming from NCBI BLAST+](../from-ncbi-blast.md)): `deltablast -query QUERY.faa -db DB [options]`.

## Input

- **Query.** A protein FASTA file with `-query` (`-query -` reads the standard input). It can hold several queries.
- **Database or subject.** `-db` names a protein BLAST database (see [BLAST databases](../databases.md)). `-subject` searches a protein FASTA file instead, and `-subject_loc START-STOP` searches part of the subject. With several subject records, round 1 searches them together, as NCBI does, and reports each subject in a report of its own.
- **Domain database.** `-rpsdb NAME` names the database of conserved domains (default `cdd_delta`). LOSAT finds it as it finds `-db`: in the current folder, then in the folders of `BLASTDB`. It must be a DELTA-BLAST domain database: NCBI's `cdd_delta`, which you can download from NCBI's FTP site (`blast/db/cdd_delta.tar.gz`), or one built by `losat makeprofiledb -dbtype delta` or NCBI's `makeprofiledb -dbtype delta`. Besides the files of an RPS database it needs the `.freq`, `.wcounts` and `.obsr` files; where one is missing you get NCBI's error. See [BLAST databases](../databases.md).
- **Database filters.** `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion`, `-seqidlist` and `-negative_seqidlist` keep every round to the sequences they select.

## Rounds and PSSMs

Round 1 searches the PSSM of the conserved domains that the domain database finds in your query. A domain counts when its E-value is below `-domain_inclusion_ethresh` (default 0.05). A query without domain hits starts from the scoring matrix's scores.

`-num_iterations N` sets the largest number of rounds (default 1). `0` runs until the search converges. After round 1, the rounds are those of `psiblast`: LOSAT builds a PSSM from the alignments with an E-value below `-inclusion_ethresh` (default 0.002) and uses it in the next round. With `-num_iterations 0`, queries are read together up to 10,000 letters, as with one round: each of them gets round 1, and the first of them goes on to the later rounds, as in NCBI BLAST+.

The PSSM files are written as in `psiblast`; the PSSM of round 1 is the PSSM of the domains:

- `-out_pssm FILE` and `-out_ascii_pssm FILE` get the PSSM of the domains first at every `-num_iterations` (one round included), then each later round's PSSM.
- `-save_pssm_after_last_round` also saves the PSSM built from the last round's hits.
- `-save_each_pssm` saves the PSSM of every round as `FILE.1`, `FILE.2` and so on.

`-comp_based_stats` takes 0 to 3 (default 1; `psiblast`'s default is 2) and NCBI's letters (`D`, `d`, `T` and `t` mean 1, `F` and `f` mean 0). Because round 1 already searches a PSSM, every round (round 1 included) runs mode 2 and mode 3 as mode 1, and LOSAT prints NCBI's warning once on the first PSSM search, as NCBI BLAST+ does.

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-query FILE` | `-` | Protein FASTA query |
| `-db NAME` | | Protein database |
| `-subject FILE` | | Protein FASTA file to search instead of a database |
| `-rpsdb NAME` | `cdd_delta` | Domain database |
| `-num_iterations N` | 1 | Number of rounds; 0 means until convergence |
| `-domain_inclusion_ethresh E` | 0.05 | E-value a domain must beat to enter the PSSM of round 1 |
| `-inclusion_ethresh E` | 0.002 | E-value a hit must beat to enter the PSSM of a later round |
| `-pseudocount N` | 0 | Pseudocount used when building the PSSM |
| `-evalue E` | 10 | Report hits with an E-value up to this |
| `-out_pssm FILE` | | Write the PSSM (ASN.1 text) |
| `-out_ascii_pssm FILE` | | Write the PSSM as a readable matrix |
| `-save_pssm_after_last_round` | off | Also save the PSSM built after the last round |
| `-save_each_pssm` | off | Save the PSSM of every round |
| `-comp_based_stats N` | 1 | Composition-based statistics, 0 to 3 |
| `-matrix NAME` | BLOSUM62 | Scoring matrix |
| `-gapopen N`, `-gapextend N` | 11, 1 | Gap costs (the matrix's own values for other matrices) |
| `-max_target_seqs N` | 500 | Number of subject sequences to keep |
| `-query_loc START-STOP` | | Search this part of each query |
| `-show_domain_hits` | off | Also print the domain search's hits of each query, before its results |
| `-seg yes\|no\|"W L H"` | no | Filter low-complexity regions of the query |
| `-lcase_masking`, `-soft_masking` | off | Use lower-case letters of the query and subjects as masks; apply filters as soft masks |
| `-num_threads N` | 1 | Number of threads; the output is the same at every value, except for some database errors (an empty database, an alias range or list that selects no sequence, conflicting membership bits, a volume that cannot be read), where the message can depend on the thread count (see [What LOSAT refuses](../refusals.md#psiblast)) |
| `-outfmt FORMAT` | 0 | Output format |
| `-html` | off | Produce HTML output (formats `0` to `4` and `18`) |
| `-export_search_strategy FILE` | | Write the search strategy as ASN.1 text (`Blast4-request`) |
| `-out FILE` | standard output | Output file |

The other options of NCBI's `deltablast` that `psiblast` also has work as they do in LOSAT's `psiblast` (`-word_size`, `-threshold`, `-gap_trigger`, the X-drop values, `-qcov_hsp_perc`, `-max_hsps` and so on). For every option: `losat deltablast -help`.

## Output

`losat deltablast` writes `-outfmt` `0` to `16`, `18` and `20`, and `-html` (with `-outfmt` `0` to `4` and `18`). Formats `6`, `7`, `10` and `20` take a custom field list, for example `-outfmt "6 qseqid sseqid evalue"`. With `-outfmt 0` to `4`, the report shows each round. With `-outfmt 5`, the BLAST XML holds one `Iteration` per round, and so does each query's report in `-outfmt` `13` to `16` (BLAST JSON and XML2; `13` and `14` need `-out` and write one file per report beside it), except that with `-num_iterations 0` and several queries read together the first query of each batch gets two reports there, its round 1 among the others' and its later rounds last (where its Seq-id matches that of the first query of the batch's trailing run of queries whose Seq-ids match, its later rounds join that run's report), as in NCBI BLAST+. With `-outfmt 7`, the comment lines count rounds. With `-outfmt 8`, `9`, `11`, `12` and `18`, each round writes its Seq-annot, BLAST archive (ASN.1 text, ASN.1 binary or XML via `ARCHIVE_FORMAT`), JSON Seq-align set or organism report; `-outfmt 11` archives round-trip through [`blast_formatter`](blast_formatter.md). `-export_search_strategy` writes one `Blast4-request` per query batch. See [Output formats](../output-formats.md).

With `-show_domain_hits`, each query's results start with the hits of its domain search, as `rpsblast` reports them against the domain database (under the heading `Results from domain search` in `-outfmt 0` to `4`, as an earlier `Iteration` in `-outfmt 5` and `13` to `16`, and before the protein rows in tabular and Seq-annot outputs; with `-num_iterations 1` and `-outfmt 11` the archive holds no domain hits, while with `-num_iterations` other than `1` the pairwise domain section precedes the archives, as in NCBI BLAST+), and the report's first and last lines name the domain database too (`Conserved Domain Database:`). With `-num_iterations 0` and several queries read together, the domain hits of all of them come first.

With `-query_loc START-STOP`, each query is searched over that part, as in `psiblast`: the reports give the part's coordinates and the record's length (the range's length in `-outfmt 5`), the archive and search strategy store the whole record with `RequiredStart` and `RequiredEnd`, and the domain hits are shown in the record's coordinates.

The output is the same as NCBI BLAST+ 2.17.0's `deltablast -num_threads 1` (standard output, error messages, exit status, search strategy and PSSM files), at every thread count, apart from the tied-domain-hit order noted below and some database errors (an empty database, an alias range or list that selects no sequence, conflicting membership bits, a volume that cannot be read), where the message can depend on the thread count (see [What LOSAT refuses](../refusals.md#psiblast)). The program line says `DELTABLAST (LOSAT 0.2.0)`, `ident` in `-outfmt 11` and `-export_search_strategy` reads `LOSAT 0.2.0`, and error messages start with `LOSAT ...`, as in the other programs.

## Differences from NCBI BLAST+

- **Domain hits that tie in E-value.** Before building a query's round-1 PSSM, LOSAT sorts the domain hits with a stable sort, so two hits of the same domain with equal E-value keep their order from the domain search. NCBI's `deltablast` sorts them with its C++ library's unstable sort, which can trim overlapping hits of that domain differently and change the query's PSSM and search results. See [Differences from NCBI BLAST+](../differences.md#deltablast-domain-hits-that-tie).
- **A `-query_loc` part that NCBI crashes on.** Where a query's domain hits reach past the end of the part in the record, NCBI BLAST+ writes outside its memory and usually crashes; LOSAT completes the search of the part. See [Differences from NCBI BLAST+](../differences.md#deltablast-a--query_loc-part-that-ncbi-crashes-on).
- `deltablast` is not in LOSAT Web (the browser refuses it), and not in the library API or `pylosat`.

## What LOSAT refuses

`-outfmt` 17, 19 and 21, and 13 and 14 without `-out`, get NCBI's own errors. LOSAT refuses:

- `-remote`, `-entrez_query` and `-import_search_strategy`.
- With `-use_sw_tback`, a query and subject whose Smith-Waterman alignment NCBI BLAST+ never finishes, and a query or round on which it crashes, one whose last alignment fails after the query has kept one. The results of the query batches and rounds before are written. See [Rare and pathological inputs](../refusals-edge-cases.md#deltablast).
- A domain database of several volumes.
- `-outfmt` `13` to `16` with `-db` in a few cases: a query whose report NCBI makes after it drops the query and whose id is also that of a database sequence (with `-show_domain_hits`, also that of a domain database sequence) that LOSAT cannot write exactly (one without a parsed definition line that holds the id, one whose title NCBI makes from the taxonomy database's name of its source or cannot generate, one with a letter outside NCBIstdaa, a database whose lookup fails or whose lookup files do not open, and a loader read of a header that holds a UTF8String before the run has posted NCBI's warning `(803.10)`, and a sequence whose Bioseq NCBI's scope gets for the id only by a name alone on its line, such as `gb||AB12` for `pir|AB12|`; where the loader serves the sequence (the first one that the database's lookup gives for the id, where it holds the id) and it can be written exactly, LOSAT writes it for the query as NCBI does, and a first sequence that a database's lookup gives but that does not hold the id, such as `lcl|AB000001` for `gb|AB000001|`, is not taken for the query, as in NCBI; in a run of several query batches, also another database sequence that holds the id, or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, where the loader does not give it for the id; in a run of one batch, after the search, a `-db` sequence that holds the id, or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, and that the loader does not serve, where the reports of the batch's queries load it (NCBI's data loader gives a sequence that it has loaded before its lookup)); with `-show_domain_hits` in a run of one batch, before the search, a query whose id (or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ) a sequence of the domain database or of `-db` holds that its loader does not serve (the loads of the domain reports are not recorded); or, with `-parse_deflines`, one that NCBI's scope matches with a query in the batch of the first later query of another id; in the report that ends a batch (that of the batch's trailing run of queries whose Seq-ids match; with `-num_iterations 0`, see [What LOSAT refuses](../refusals.md#deltablast)), where NCBI shows the batch's query as a database sequence, a reported database sequence with the id of a query of the next batch, which NCBI searches just before it writes that report (the id that `-parse_deflines` reads, or without it `lcl|Query_N`; in the other such reports LOSAT writes that query for it, as NCBI does); with `-show_domain_hits`, in such a report, a reported database sequence for whose id the domain database's loader may serve a sequence (the first one that its lookup gives where it holds the id, another that holds the id or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, or a lookup that LOSAT cannot read) and that is also the id of a query of its batch (other such sequences are written as the domain database's sequence, as NCBI writes them); with rounds and `-parse_deflines`, a batch whose first query has the id of the first query of the batch before or of the first query of that batch's trailing run of queries of one Seq-id, where either batch holds several queries; and, with `-show_domain_hits`, a damaged taxonomy database on the search path whose lookups write messages for the domain database's sequences (with rounds, also for the database's), or a domain database sequence whose load fails in a report that a later query's domain section or the end of the run makes.
- Some runs of several queries, where NCBI crashes.
- With `-window_size 0` and a low `-threshold`, a one-hit alignment of negative length whose window of 11 letters passes the last position of the PSSM that a round searches. NCBI BLAST+ reads past its PSSM there and crashes. LOSAT writes the reports before it and then stops with the error.

See [What LOSAT refuses](../refusals.md#deltablast) for the full list.

## Examples

Search a database for three rounds and print a table:

```bash
losat deltablast -query query.faa -db proteins -num_iterations 3 -outfmt 6
```

Use a domain database in another folder and keep the PSSM of the domains:

```bash
losat deltablast -query query.faa -db proteins -rpsdb /data/cdd_delta -out_ascii_pssm query.pssm.txt
```

## See also

- [psiblast](psiblast.md), whose later rounds `deltablast` runs
- [rpsblast](rpsblast.md), the search of the domain database
- [makeblastdb](makeblastdb.md), to build a protein database
- [Output formats](../output-formats.md)
