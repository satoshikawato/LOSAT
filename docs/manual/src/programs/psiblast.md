# psiblast

`losat psiblast` finds distant relatives of a protein. It searches a protein database with your query, builds a position-specific scoring matrix (PSSM) from the hits it trusts, and searches again with that matrix. You can repeat this for several rounds, or until no new sequences appear.

## Synopsis

```bash
losat psiblast -query QUERY.faa -db DB [options]
losat psiblast -query QUERY.faa -subject SUBJECT.faa [options]
losat psiblast -in_pssm QUERY.pssm -db DB [options]
losat psiblast -in_msa ALIGNMENT.aln -db DB [options]
```

With the NCBI names installed (see [Coming from NCBI BLAST+](../from-ncbi-blast.md)): `psiblast -query QUERY.faa -db DB [options]`.

## Input

- **Query.** A protein FASTA file with `-query` (`-query -` reads the standard input), a saved PSSM with `-in_pssm`, or an alignment with `-in_msa`, in place of `-query`. `-in_pssm -` reads the PSSM from the standard input, and `-in_msa -` the alignment. `-query_loc START-STOP` searches part of the query.
- **Several queries.** Each query runs its own rounds, one query after another.
- **Database or subject.** `-db` names a protein BLAST database, with or without parsed sequence IDs (see [BLAST databases](../databases.md)). `-db "a b"` searches several databases at once. `-subject` searches a protein FASTA file instead. `-subject_loc START-STOP` searches part of the subject.
- **Database filters.** `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion`, `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-ipglist` and `-negative_ipglist` keep every round to the sequences they select.
- **Alignment.** `-in_msa FILE` starts from a multiple sequence alignment in Clustal, FASTA (with gaps), PHYLIP, NEXUS, Sequin or MultAlin format; LOSAT finds the format as NCBI BLAST+ does, from the first lines of the file. LOSAT builds the PSSM from the alignment as NCBI BLAST+ does, and searches it as it searches an `-in_pssm` PSSM, with the same rounds and PSSM files. The first sequence is the query. `-msa_master_idx N` takes the N-th sequence instead (1 is the first), and `-ignore_msa_master` builds the PSSM without counting the query sequence. A lower-case letter of the query sequence is left out of the alignment. The PSSM from the alignment is built with a pseudocount of 0; `-pseudocount` applies to the PSSMs of later rounds. `-matrix` and the gap costs name the scoring of the PSSM. The text after the sequence name in a FASTA, PHYLIP or NEXUS file is the sequence's title: it appears in the `# Query:` line, in the PSSM file and in the messages, without its `[name=value]` modifiers. The modifiers are read as NCBI reads them (a warning for one it does not know or that is discouraged, an error for a value it rejects), and what they set (organism, molecule type, comments, publications, protein names, strand and topology) is written with the query in the PSSM file and the search strategy as NCBI writes it. With a `molecule` or `mol-type` modifier that sets the query's molecule to `other`, the search is as for a protein, `-outfmt 0` writes the whole report with a line in place of each alignment (`Sequence with id <id> no longer exists in database...alignment skipped`, one for each HSP, no heading and no score lines, the id being the subject's: its own id, `BL_ORD_ID:<oid>` for a database sequence without ids, `Subject_N` for the N-th `-subject` record), as NCBI does, and a tabular report (`-outfmt 6` or `7`) whose fields read the query's letters (the default fields do) ends at its first row with NCBI's `CSeqVectorException`, exit status 255, after the rows and comment lines before it, as NCBI does. A master sequence that is the start of a longer sequence above it in the file is refused: put the master above the longer one (see [Refusals](../refusals.md)). In the Rust library (`Inputs::msa` / `Inputs::msa_database`) and `pylosat` (`Alignment.from_file`), pass the alignment as the query; see [Using LOSAT as a library](../library.md).
- **PSSM file.** `-in_pssm` reads a PSSM in NCBI's ASN.1 text form, the form `-out_pssm` writes, in its ASN.1 binary form, or in NCBI's XML form (as `datatool -px` writes it), with NCBI's messages and errors for each form. `-matrix`, `-gapopen` and `-gapextend` apply as in NCBI BLAST+ (BLOSUM62 11/1 by default).
  - The file's Karlin-Altschul values are used as they are, also when they are negative, infinite (`PLUS-INFINITY`) or not a number (`NOT-A-NUMBER`): E-values then print `0.0` and bit scores `inf` or `-1.0`, as in NCBI BLAST+. A query whose Seq-inst omits `length` stops with NCBI BLAST+'s query set-up error (`Warning: Cannot get sequence length `, exit status 3), as in NCBI BLAST+. A query whose Seq-inst `length` is one less than its letters is searched as its first `length` letters, as in NCBI BLAST+. A PSSM of frequency ratios only whose `length` is one less than its letters or more stops with NCBI BLAST+'s PSSM engine error (exit status 3), as in NCBI BLAST+. Other lengths are refused. With a gapped Lambda so small that NCBI BLAST+'s search for the hit-saving cutoff passes 32-bit integers (such as 1e-9), or a gapped Lambda below 0, no score reaches the cutoff and the report has no hits; NCBI BLAST+ never ends there, or writes the same report (see [Differences from NCBI BLAST+](../differences.md#-in_pssm-with-a-very-small-or-negative-gapped-lambda)).
  - The reports show the PSSM's query as the file holds it: lower-case letters stay lower case and match no subject letter, and a gap residue (`-`) is shown as `-`. NCBI BLAST+ shows the same.
  - A query residue that its coding does not have (such as `*` in `iupacaa`) stops the run with `LOSAT engine error: Warning: Invalid residues found at positions ...` and exit status 3, as in NCBI BLAST+ (which starts the message with `BLAST engine error:`). [tblastn](tblastn.md) `-in_pssm` does the same.

## Rounds and PSSMs

Round 1 is a protein search of your query, as in `blastp`. After each round, LOSAT builds a PSSM from the alignments with an E-value below `-inclusion_ethresh` and uses it in the next round.

`-num_iterations N` sets the largest number of rounds (default 1). `0` runs until the search converges. A run ends when a round finds no hits, when no sequence has newly entered the model (the report says `Search has CONVERGED!`), or when N rounds are done.

The PSSM files are written like this:

- `-out_pssm FILE` and `-out_ascii_pssm FILE` get the PSSM at the start of each later round. With `-in_pssm` or `-in_msa`, they get the input PSSM first.
- `-save_pssm_after_last_round` also saves the PSSM built from the last round's hits.
- `-save_each_pssm` saves the PSSM of every round as `FILE.1`, `FILE.2` and so on, where `FILE` is the name given to `-out_pssm` or `-out_ascii_pssm`.

`-comp_based_stats` takes 0 to 3 (default 2). Round 1 runs in the mode you give. Later rounds, and any `-in_pssm` or `-in_msa` search, run mode 2 and mode 3 as mode 1, and LOSAT prints NCBI's warning once per query.

## Pattern search (PHI-BLAST)

`-phi_pattern FILE` keeps only the alignments that contain a protein pattern found in the query, as NCBI BLAST+'s PHI-BLAST does. The file gives the pattern in PROSITE syntax on a `PA` line, after an `ID` line that names it:

```text
ID  P-loop
PA  [AG]-x(4)-G-K-[ST]
```

```bash
losat psiblast -query QUERY.faa -db DB -phi_pattern PATTERN.txt
```

Each place where the pattern occurs in the query is searched on its own, and its E-values come from NCBI's statistics for patterns. With `-outfmt 0`, the report lists these places and the pattern's probability, then, for each place, a table of hits and the alignments, with a `pattern` line that marks the pattern's letters with `*`; `-outfmt` 1 to 4 show that line above the query in their query-anchored sections, and `-html` writes the report as NCBI's HTML. Formats 6, 7, 10 and 20 write the rows of each place in turn, and `-outfmt 7` writes a header for each place. `-outfmt 5` writes one `Iteration` per place, `-outfmt 18` the organism report of each place under one caption, and `-outfmt 11` the report of `-outfmt 0` without its header and footer. A query that does not contain the pattern stops the run with NCBI's message and exit status 3, as in NCBI BLAST+. With `-outfmt` 13 to 16, each place is a report of its own against a database, and a `Search` of the query's report with `-subject`; the parameters give the pattern as the file writes it. A query that does not contain the pattern stops the run with NCBI's message and exit status 3, as in NCBI BLAST+.

A query record without letters is searched with the next query, as in NCBI BLAST+: the report is headed by the empty record, with its message, and its alignments show `-` for the query's letters. A query of `X` alone is searched too. A last record without letters stops the run with NCBI's message `Sequence contains no data` and exit status 3.

The pattern search is round 1 (`-num_iterations 1`, the default). With more rounds, round 2 and the rounds after it are PSI-BLAST rounds, as in NCBI BLAST+: the PSSM comes from the hits of the pattern's first place, the reports of the later rounds say `PHIBLASTP`, `-outfmt 5` numbers their `Iteration`s after the places of round 1, `-outfmt 11` writes an archive for each later round, and `-outfmt` 13 to 16 write each later round's report as PHI-BLAST's (program `phiblastp`, with the pattern) after the reports of round 1's places (13 and 14: one file for each report). `-use_sw_tback` applies to round 2 and the rounds after it, as in NCBI BLAST+; round 1, the pattern search, takes no Smith-Waterman traceback. Two or more queries with more than one round are refused: NCBI BLAST+ crashes there. With `-subject`, a run of more rounds stops after the header with NCBI's error `Empty CBlastQueryVector` (exit status 3), as NCBI BLAST+ does. With a matrix and gap costs for which NCBI BLAST+ has no pattern statistics (`-matrix PAM250`, or `-gapopen 10 -gapextend 2` with BLOSUM62), LOSAT writes NCBI's message for each query and reports no hits in one round, as NCBI BLAST+ does.

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-query FILE` | `-` | Protein FASTA query |
| `-in_pssm FILE` | | Start from a saved PSSM instead of `-query` |
| `-in_msa FILE` | | Start from a multiple sequence alignment (Clustal, FASTA, PHYLIP, NEXUS, Sequin or MultAlin) instead of `-query` |
| `-msa_master_idx N` | 1 | With `-in_msa`: the sequence that is the query (1 is the first) |
| `-ignore_msa_master` | off | With `-in_msa`: build the PSSM without counting the query sequence |
| `-db NAME` | | Protein database |
| `-subject FILE` | | Protein FASTA file to search instead of a database |
| `-num_iterations N` | 1 | Number of rounds; 0 means until convergence |
| `-inclusion_ethresh E` | 0.002 | E-value a hit must beat to enter the PSSM |
| `-pseudocount N` | 0 | Pseudocount used when building the PSSM |
| `-evalue E` | 10 | Report hits with an E-value up to this |
| `-out_pssm FILE` | | Write the PSSM (ASN.1 text) |
| `-out_ascii_pssm FILE` | | Write the PSSM as a readable matrix |
| `-save_pssm_after_last_round` | off | Also save the PSSM built after the last round |
| `-save_each_pssm` | off | Save the PSSM of every round |
| `-comp_based_stats N` | 2 | Composition-based statistics, 0 to 3 |
| `-use_sw_tback` | off | Align the final results again with Smith-Waterman |
| `-matrix NAME` | BLOSUM62 | Scoring matrix |
| `-gapopen N`, `-gapextend N` | 11, 1 | Gap costs (the matrix's own values for other matrices) |
| `-phi_pattern FILE` | | Search for a pattern (PROSITE syntax) found in the query (PHI-BLAST) |
| `-max_target_seqs N` | 500 | Number of subject sequences to keep |
| `-seg yes\|no\|"W L H"` | no | Filter low-complexity regions of the query |
| `-num_threads N` | 1 | Number of threads; the output is the same at every value, except for some database errors (an empty database, an alias range or list that selects no sequence, conflicting membership bits, a volume that cannot be read), where the message can depend on the thread count (see [What LOSAT refuses](../refusals.md#psiblast)) |
| `-outfmt FORMAT` | 0 | Output format |
| `-out FILE` | standard output | Output file |

For every option: `losat psiblast -help`.

## Output

| Search | Supported `-outfmt` |
| --- | --- |
| FASTA query (`-query`) | 0 to 16, 18, 20 |
| PSSM or alignment query (`-in_pssm`, `-in_msa`) | 0 to 16, 18, 20 |
| Pattern search (`-phi_pattern`) | 0 to 16, 18, 20 (8, 9 and 12: NCBI's own error where an alignment is found) |

Formats 6, 7, 10 and 20 take a custom field list, for example `-outfmt "6 qseqid sseqid evalue"`. As in NCBI's `psiblast`, `delim=` is read and checked but the columns keep their tab or comma. With `-outfmt 0`, the report shows each round, and the description table of a later round has NCBI's two parts: sequences used in the model and found again, and sequences not found before or not below the threshold before. With `-html`, `-outfmt` 0 to 4 and 18 are written as NCBI's HTML across rounds, and the other supported formats are the same as without `-html`. With `-outfmt 7`, the comment lines count rounds. With `-outfmt 5`, one XML document holds every round, one `Iteration` per round. With `-outfmt 1` to `4`, each round's report has its query-anchored section in place of the alignments of `-outfmt 0`, and the report ends with the footer of `-outfmt 0`. With `-outfmt 8`, `9` and `12`, each round writes its own Seq-annot or Seq-align set. With `-outfmt 18`, each round writes its organism report, from every hit of the round: as in NCBI, that report is not cut to `-max_target_seqs`, so a round can show more subjects than the other formats. A PSSM whose query has the molecule `other` is searched as a protein, as in NCBI: the alignments of `-outfmt 0` are NCBI's line `Sequence with id ... no longer exists in database...alignment skipped`, and the query-anchored section of `-outfmt 1` to `4` is an empty line. NCBI reads such a query as a nucleotide sequence when it merges a round's alignments for that section; at a round whose merge throws NCBI's `CAlnException`, LOSAT stops with NCBI's exception (exit status 255) after the report before the section, and at a round where NCBI reads past the end of a row's starts, crashes, reads memory it has freed or computes a length below zero, LOSAT refuses that round, after the report before it. With `-outfmt` 13 to 16, each query's report holds every round: one `Iteration` per round against a database, one `Search` per round with `-subject`. As in NCBI, the report of a FASTA query against a database is written after the query's rounds, without its title and with the scores of each alignment but not its rows. With `-outfmt 11`, each round writes its own archive, and the archive of a later round holds the PSSM that the round searched. With `-subject`, `-outfmt 11` stops at the first round that searches a PSSM (round 2 for a FASTA query, round 1 for `-in_pssm` or `-in_msa`), after the archives of the rounds before it, with NCBI's error, in LOSAT's words `Empty reference for the search database.`, and exit status 3, as NCBI BLAST+ does. See [Output formats](../output-formats.md).

## Differences from NCBI BLAST+

- Where NCBI's result depends on undefined behavior, LOSAT computes the value without it or refuses the input ([the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)).

## What LOSAT refuses

Not yet supported:

- `-outfmt` 17, 19 and 21, and 13 and 14 without `-out`, get NCBI's own errors.
- `-outfmt` 13 to 16 with FASTA queries and `-db`, where the database holds the id of a query (`lcl|Query_1`, or the id that `-parse_deflines` reads) in a sequence that LOSAT cannot write exactly (one without a parsed definition line that holds the id, one whose title NCBI makes from the taxonomy database's name of its source or cannot generate, one with a letter outside NCBIstdaa, or one whose Bioseq NCBI's scope gets for the id only by a name alone on its line, such as `gb||AB12` for `pir|AB12|` (it gets it or not by the other Seq-ids that the run holds, which LOSAT does not know)), where the database's lookup fails or its lookup files do not open, or where NCBI's data loader reads a header that holds a UTF8String before the run has posted NCBI's warning `(803.10)`: NCBI shows that database sequence in the query's report. NCBI's data loader serves the first sequence that the database's lookup gives for the id, and no other where the lookup gives several, unless it has loaded another sequence that holds the id (below); that sequence holds the id where one of its ids is the id and the definition line that NCBI builds its Bioseq from (the first one that holds the id or its local form) holds it too (not `gi|888` of `lcl|888 ^A gi|888`). Where the served sequence can be written exactly, LOSAT writes it for the query as NCBI does, also where the database holds the id in several sequences. Where the query's batch loads, for its reports, a `-db` sequence that holds the id (or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ) and that is not the sequence that the lookup serves, or where the lookup serves none, LOSAT refuses after the search: NCBI's data loader gives a sequence that it has loaded for each id that it holds before it uses its lookup, and NCBI can then show that loaded sequence for the query. LOSAT makes this check once for the batch, when the batch ends, against the sequences that every report of the batch has loaded. A first sequence that the lookup gives for the id but that does not hold it (`lcl|AB000001` for `gb|AB000001|`) is not served: NCBI's data loader serves no sequence for the id there, even where a later sequence holds it (unless the query's batch loads that sequence: refused after the search, above), and LOSAT writes the query as one that no database holds, as NCBI does. NCBI posts its warning `(803.10)` at the read of a header that holds a UTF8String, whether its loader then serves the sequence or not (the read of the first sequence that the lookup gives, or the version check of a version 4 database's lookup, which reads the header of a sequence that holds the accession under another version); LOSAT does not post it there, and refuses a query whose loader read meets such a header while the run has not posted it. A library call that writes XML2 or JSON together with BLAST XML (`-outfmt 5`) is refused after the search, where a reported database sequence is found as a query: BLAST XML shows that query, the XML2 or JSON report the database sequence, and the two cannot both be exact from the one search that they share (the library writes the other formats from a search of their own, each as its call alone). Where a query's id (the one that `-parse_deflines` reads, or `lcl|Query_N`) differs from a database sequence's id in letter case alone, a run of one query is written as NCBI writes it (the query under its own id, and that sequence's Hit with its id and length only, without its accession and title), unless the query's batch loads another sequence that holds the id or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ (refused after the search, above); a run of several queries is refused where another sequence of the database holds the id, or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, and the loader does not give that sequence for the id, because NCBI then shows the database sequence for the query once the search of another query has found that sequence (where none has, NCBI writes as with one query: an over-refusal there). A reported database sequence with the id of the next query is refused, because NCBI writes a query's report after it searches the next query (of another id) and shows that query for the sequence: by the id that `-parse_deflines` reads, or without it by `lcl|Query_N` in any letter case.
- `-outfmt` 13 to 16 with FASTA queries, `-db` and `-parse_deflines`, where the next query of another Seq-id has an id by which NCBI's scope finds the query before it (the same accession and version under another type, such as `gb|AB000001.1|` and `ref|AB000001.1|`): NCBI shows the next query in the earlier query's report.
- `-outfmt` 13 to 16 with `-db` and a damaged taxonomy database on the search path whose lookups write messages (such as `Offset error at end of taxdb file.`) or fail: refused before the search, because NCBI writes those messages when it makes a query's report.
- With `-phi_pattern`: two or more queries with more than one round (NCBI BLAST+ crashes). NCBI's own errors come before these refusals.

Also refused:

- `-remote`, `-entrez_query` and `-import_search_strategy`.
- With `-use_sw_tback`, a query and subject whose Smith-Waterman alignment NCBI BLAST+ never finishes, and a query or round on which it crashes. The results of the queries and rounds before are written. See [Rare and pathological inputs](../refusals-edge-cases.md#psiblast).
- With `-in_msa`, where NCBI BLAST+ crashes: a query sequence of X or O alone, and `-matrix IDENTITY`.
- With `-in_msa`, where NCBI BLAST+ crashes or reads memory that the file does not give: a PHYLIP header with 0 sequences, an empty command (a lone `;`) in a NEXUS file, a FASTA alignment whose rows have different lengths where the shorter row is read past its end, a `secondary-accession` range that runs backwards or has a number of more than 18 digits. See [Refusals](../refusals.md).
- A `-subject` file whose sequences all have no letters.
- With `-window_size 0` and a low `-threshold`, a one-hit alignment of negative length whose window of 11 letters passes the last position of the PSSM that a round searches (round 2 and later, `-in_pssm`, `-in_msa`). NCBI BLAST+ reads past its PSSM there and crashes. LOSAT writes the reports before it and then stops with the error. See [Rare and pathological inputs](../refusals-edge-cases.md#psiblast).
- A `-phi_pattern` pattern that NCBI BLAST+ cannot read without going past its memory: more than 330 positions, an unterminated `(`, `{` or `x(`, `x(n,m)` without two numbers, a count outside 32-bit integers, a byte that is not ASCII (outside `[]`), and, in a pattern that needs more than two machine words, two variable wildcards in a row or more than 100 words. Also a sequence with more than 10,000 hits of such a long pattern, an alignment with more hits of it than NCBI's arrays hold, and, on a subject of more than 5,000,000 residues, an alignment whose pattern region runs more than two letters past the end of the query or more than one past the end of the subject. See [Refusals](../refusals.md).
- `-outfmt` 1 to 4 with a PSSM whose query has the molecule `other`, at a round whose merge reads past the end of a row's starts, crashes, reads memory it has freed or computes a length below zero in NCBI BLAST+. The rounds before it are written.

`psiblast` has no `-task` and no `-ungapped`. For the full list, see [What LOSAT refuses](../refusals.md).

## Examples

Search a database for three rounds and print a table:

<!-- example: psiblast-1 -->
```bash
losat psiblast -query query.faa -db proteins -num_iterations 3 -outfmt 6
```

Iterate until convergence, keep the final PSSM, then search again from that PSSM:

<!-- example: psiblast-2 -->
```bash
losat psiblast -query query.faa -db proteins -num_iterations 0 -out_pssm query.pssm -out_ascii_pssm query.pssm.txt -save_pssm_after_last_round -outfmt 7
losat psiblast -in_pssm query.pssm -db proteins -comp_based_stats 1 -outfmt 6
```

Search a FASTA file instead of a database:

<!-- example: psiblast-3 -->
```bash
losat psiblast -query query.faa -subject subjects.faa -outfmt 6
```

## See also

- [blastp](blastp.md), the search that round 1 runs
- [makeblastdb](makeblastdb.md), to build a protein database
- [rpsblast](rpsblast.md), to search a database of profiles with a protein query
- [Output formats](../output-formats.md)
