<!-- description: LOSAT psiblast finds distant protein homologs with iterative PSI-BLAST searches, saved PSSM checkpoints (-in_pssm, -out_pssm), -in_msa input, and PHI-BLAST. -->

# psiblast

`losat psiblast` finds distant protein homologs: it searches a protein database or FASTA file, builds a position-specific scoring matrix (PSSM) from the hits below `-inclusion_ethresh`, and can search again with that PSSM for more rounds or until convergence.

## Synopsis

```bash
losat psiblast -query QUERY.faa -db DB [options]
losat psiblast -query QUERY.faa -subject SUBJECT.faa [options]
losat psiblast -in_pssm QUERY.pssm -db DB [options]
losat psiblast -in_msa ALIGNMENT.aln -db DB [options]
```

With the NCBI names installed (see [Coming from NCBI BLAST+](../from-ncbi-blast.md)): `psiblast -query QUERY.faa -db DB [options]`.

## Input

- **Query.** Pass `-query FILE` (protein FASTA; default `-` for stdin), `-in_pssm FILE`, or `-in_msa FILE` (`-` reads stdin for each). `-query_loc START-STOP` searches part of the query. Multiple queries run their rounds sequentially.
- **Database or subject.** `-db NAME` searches one or more (`-db "a b"`) protein BLAST databases, with or without parsed IDs (see [BLAST databases](../databases.md)). `-subject FILE` searches a protein FASTA file instead (`-subject_loc START-STOP` searches part of it).
- **Database filters.** `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion`, `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-ipglist`, and `-negative_ipglist` apply in every round.
- **Alignment (`-in_msa`).** Reads Clustal, gapped FASTA, PHYLIP, NEXUS, Sequin, or MultAlin (auto-detected from the opening lines), builds a PSSM with pseudocount `0` (`-pseudocount` applies to round 2+) scored by `-matrix`, `-gapopen`, and `-gapextend`, and searches it like `-in_pssm`. Sequence 1 is the query (`-msa_master_idx N` picks sequence `N`; `-ignore_msa_master` omits the query from PSSM counts; lower-case query letters are left out of the alignment). Text after the sequence name in FASTA, PHYLIP, or NEXUS becomes the title in `# Query:`, PSSM files, and messages after stripping `[name=value]` modifiers; modifiers warn on unknown or discouraged keys, error on invalid values, and store organism, molecule type, comments, publications, protein names, strand, and topology in the PSSM and search strategy (for a `molecule` or `mol-type` modifier that sets the query's molecule to `other`, see [Output](#output)). In Rust (`Inputs::msa`, `Inputs::msa_database`) and `pylosat` (`Alignment.from_file`), pass the alignment as the query; see [Using LOSAT as a library](../library.md).
- **PSSM checkpoint (`-in_pssm`).** Reads `PssmWithParameters` in ASN.1 text (written by `-out_pssm`), ASN.1 binary, or NCBI XML (`datatool -px`), with NCBI's messages and errors for each form; `-matrix`, `-gapopen` and `-gapextend` apply (default `BLOSUM62`, `11`/`1`).
  - File Karlin-Altschul values apply as-is, including negative values, `PLUS-INFINITY`, and `NOT-A-NUMBER` (E-values `0.0`, bit scores `inf` or `-1.0`).
  - Missing `Seq-inst` `length` stops with `Warning: Cannot get sequence length ` (exit 3). `length` equal to `letters - 1` searches the first `length` letters; a ratios-only PSSM with mismatched `length >= letters - 1` stops with NCBI's PSSM engine error (exit 3); other mismatches are refused.
  - Lower-case query letters stay lower case and match nothing; gap residues (`-`) print as `-`.
  - Invalid residues for the coding (e.g. `*` in `iupacaa`) stop with `LOSAT engine error: Warning: Invalid residues found at positions ...` (exit 3), as in [tblastn](tblastn.md) `-in_pssm`.

## Rounds and PSSMs

Round 1 runs `blastp` on `-query` (or searches the input PSSM for `-in_pssm`/`-in_msa`). `-num_iterations N` caps the rounds (default `1`; `0` runs until convergence), stopping after `N` rounds, on zero hits, or when no new sequences beat `-inclusion_ethresh` (`Search has CONVERGED!`).

- `-out_pssm FILE` (ASN.1 text) and `-out_ascii_pssm FILE` (readable matrix) save the PSSM entering each later round (and the input PSSM first for `-in_pssm`/`-in_msa`); `-save_pssm_after_last_round` also saves the PSSM built from the last round's hits; `-save_each_pssm` saves the PSSM of every round as `FILE.1`, `FILE.2`, ..., where `FILE` is the name given to `-out_pssm` or `-out_ascii_pssm`.
- `-comp_based_stats` (`0`–`3`, default `2`) runs as given in round 1; round 2+ and `-in_pssm`/`-in_msa` run `2` and `3` as `1`, warning once per query.

## Pattern search (PHI-BLAST)

`-phi_pattern FILE` restricts round 1 to alignments containing a PROSITE pattern (`ID` line then `PA` line):

```text
ID  P-loop
PA  [AG]-x(4)-G-K-[ST]
```

```bash
losat psiblast -query QUERY.faa -db DB -phi_pattern PATTERN.txt
```

Each query occurrence is searched separately with pattern statistics: `-outfmt 0` lists occurrences, pattern probability, hit tables, and alignments with a `pattern` `*` line (`1`–`4` place it above the query; `-html` writes this report as NCBI's HTML); `6`, `7`, `10`, `20` emit rows per occurrence (`7` adds per-occurrence headers); `5` writes one `Iteration` per occurrence; `18` groups occurrences under one caption; `11` omits `0`'s header and footer; `13`–`16` write one report (`-db`) or `Search` (`-subject`) per occurrence with the pattern in parameters.

Queries lacking the pattern stop with NCBI's message (exit 3). With one round, an empty record before another query has its own report without hits and with the message `Sequence contains no data`, and the next query has its own report with its hits ([Differences from NCBI BLAST+](../differences.md#psiblast--phi_pattern-a-query-after-a-query-without-letters)); all-`X` queries are searched; a trailing empty record stops with `Sequence contains no data` (exit 3). Matrix/gap pairs without pattern statistics (e.g. `-matrix PAM250`, or `-gapopen 10 -gapextend 2` with BLOSUM62) print NCBI's message per query and zero hits in one round. With more rounds, round 2+ run PSI-BLAST from the first occurrence's hits and their reports say `PHIBLASTP` (`5` numbers `Iteration`s after round-1 occurrences; `11` writes one archive per later round; `13`–`16` write `phiblastp` reports with the pattern after round-1 occurrences, one file per report in `13`/`14`; `-use_sw_tback` applies to round 2+ only; with `-subject`, the run stops after the header with `Empty sequence list`, exit 3).

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-query FILE` | `-` | Protein FASTA query |
| `-in_pssm FILE` / `-in_msa FILE` | | Start from a saved PSSM or an alignment instead of `-query` |
| `-msa_master_idx N`, `-ignore_msa_master` | `1`, off | 1-based query index in `-in_msa`; omit query from PSSM counts |
| `-db NAME` / `-subject FILE` | | Protein BLAST database(s) or FASTA file |
| `-num_iterations N` | `1` | Maximum rounds (`0` = until convergence) |
| `-inclusion_ethresh E`, `-pseudocount N` | `0.002`, `0` | Hit E-value cutoff for PSSMs; PSSM pseudocount |
| `-evalue E`, `-max_target_seqs N` | `10`, `500` | Report E-value threshold and kept subjects per query |
| `-out_pssm FILE`, `-out_ascii_pssm FILE` | | Save ASN.1 text or readable ASCII PSSM |
| `-save_pssm_after_last_round`, `-save_each_pssm` | off, off | Also save post-final PSSM; number files `FILE.1`, `FILE.2`, ... |
| `-comp_based_stats N`, `-use_sw_tback` | `2`, off | Composition-based statistics (`0`–`3`); align the final results again with Smith-Waterman |
| `-matrix NAME`, `-gapopen N`, `-gapextend N` | `BLOSUM62`, `11`, `1` | Scoring matrix and gap costs (other matrices: the matrix's own gap costs) |
| `-phi_pattern FILE` | | PROSITE pattern file (PHI-BLAST) |
| `-seg yes\|no\|"W L H"` | `no` | SEG low-complexity filter on query |
| `-num_threads N` | `1` | Threads; output is identical except on empty-DB, empty-selection alias, conflicting-membership-bit, or unreadable-volume errors ([What LOSAT refuses](../refusals.md#psiblast)) |
| `-outfmt FORMAT`, `-out FILE` | `0`, stdout | Output format (`0`–`16`, `18`, `20`) and output file |

For every option: `losat psiblast -help`.

## Output

Supports `-outfmt` `0`–`16`, `18`, and `20` (with `-phi_pattern`, `8`, `9`, and `12` give NCBI's error if an alignment is found). Formats `6`, `7`, `10`, and `20` take custom fields (e.g. `-outfmt "6 qseqid sseqid evalue"`); `delim=` is checked while columns keep tabs or commas.

- `0` shows each round and splits round 2+ descriptions into model sequences versus newly found or previously above-threshold sequences; `1`–`4` replace alignments with query-anchored blocks plus `0`'s footer (`-html` formats `0`–`4` and `18`, and the round-1 pairwise report that `11` writes with `-phi_pattern`, leaving archives and other formats unchanged).
- `5` writes one `Iteration` per round in one XML document; `7` counts rounds in comments; `8`, `9`, `12` emit one Seq-annot or Seq-align set per round; `18` lists every hit per round without cutting to `-max_target_seqs`.
- `13`–`16` group rounds per query (`Iteration` with `-db`, `Search` with `-subject`); FASTA queries against `-db` emit after all rounds without query title and with scores only (no rows).
- `11` writes one archive per round (round 2+ embed the searched PSSM); with `-subject`, it stops at the first PSSM round (round 2 for FASTA, round 1 for `-in_pssm`/`-in_msa`) after prior archives with `Empty reference for the search database.` (exit 3).
- Molecule-`other` PSSMs (`-in_pssm` or `-in_msa`): searched as protein; `0` prints `Sequence with id <id> no longer exists in database...alignment skipped` per HSP (`<id>` = the subject's own ID, `BL_ORD_ID:<oid>` for a database sequence without IDs, or `Subject_N` for the N-th `-subject` record; no heading or score lines); `6`/`7` reading query letters (default fields included) stop at row 1 with `Error: Incompatible sequence codings: <coding> -> 1` (exit 255) after prior lines; `1`–`4` write an empty query-anchored line, stop with the alignment-merge error (exit 255) after prior output where NCBI throws, or, where NCBI's merge hits invalid/freed memory or negative lengths, refuse the round after the output before it.

Details on formats: [Output formats](../output-formats.md).

## Differences from NCBI BLAST+

- **`-in_pssm` with a very small or negative gapped Lambda** (such as `1e-9`, where NCBI's search for the hit-saving cutoff passes 32-bit integers, or below 0): the report has no hits; NCBI BLAST+ never ends there, or writes the same report ([Differences from NCBI BLAST+](../differences.md#-in_pssm-with-a-very-small-or-negative-gapped-lambda)).
- **`-outfmt 5` with several queries, `-parse_deflines` and two or more rounds** against a database made with `-parse_seqids`: when a query of more than 1,024 letters is the exact record (same Seq-id, title and letters; one definition line without a taxid) of a database sequence that an earlier query has reported as a hit, LOSAT writes the complete report (exit status 0); NCBI BLAST+ stops after that query's first round with `Cannot get sequence data` (exit status 3). Where the Seq-id is the same but the database record has another title, a taxid or a second definition line, LOSAT refuses the run (exit status 1, no output) ([Rare and pathological inputs](../refusals-edge-cases.md#shared-query-and-subject-ids--parse_deflines), [Differences from NCBI BLAST+](../differences.md#psiblast--outfmt-5-a-long-query-whose-database-record-an-earlier-query-has-reported)).
- **Other NCBI undefined behavior** is computed without it or refused ([decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)). Some messages are in LOSAT's words, such as `Empty sequence list` where NCBI writes `Empty CBlastQueryVector` ([Differences from NCBI BLAST+](../differences.md#wording-of-messages)).

## What LOSAT refuses

Not yet supported: `-outfmt` `17`, `19`, `21`, and `13`/`14` without `-out` (NCBI's errors), and, below, the two `-outfmt` `13`–`16` items with FASTA queries and `-db` and `-phi_pattern` with 2+ queries and >1 round; `psiblast` has no `-task` or `-ungapped`. Refused inputs (full list on [What LOSAT refuses](../refusals.md#psiblast)):

- `-remote`, `-entrez_query`, and `-import_search_strategy`.
- **`-outfmt` `13`–`16` with FASTA queries and `-db` on ID collisions.** When `-db` holds a query ID (`lcl|Query_1`/`lcl|Query_N` or `-parse_deflines`), LOSAT writes the first lookup sequence when it holds the ID (one of its IDs is the ID, and the defline NCBI builds its Bioseq from, the first that holds the ID or its local form, holds it too: not `gi|888` of `lcl|888 ^A gi|888`) and can be written verbatim (a first lookup sequence that does not hold the ID, e.g. `lcl|AB000001` for `gb|AB000001|`, is not served, even where a later sequence holds it, and the query is written as one that no database holds; a single-query case-only match writes the Hit with ID and length only, without accession or title; a reported hit matching the next query's ID writes that next query's IDs, title, and length). Refused when:
  - the served sequence lacks a parsed defline holding the ID, builds its title from taxonomy source names or cannot generate one, has non-NCBIstdaa letters, or matches only a bare name (`gb||AB12` for `pir|AB12|`);
  - lookup fails or cannot open, or the loader's read (of the first lookup sequence, or the version check of a version 4 database's lookup) meets a `UTF8String` header before the run has posted warning `(803.10)` (LOSAT does not post that warning at such a read);
  - the batch's reports load an unserved `-db` sequence holding the ID (or a case-only or GenBank/EMBL/DDBJ equivalent): refused after the search, checked once when the batch ends; or a multi-query run has such an unserved sequence;
  - a query written as a `-db` sequence reports a hit matching the next query's ID.
- **`-outfmt` `13`–`16` with FASTA queries, `-db` and `-parse_deflines`**, where the next query of another Seq-id has an ID by which NCBI's scope finds the query before it (the same accession and version under another type, such as `gb|AB000001.1|` and `ref|AB000001.1|`).
- **`-phi_pattern`** (NCBI's own errors come before these refusals): 2+ queries with >1 round; >330 positions; unterminated `(`, `{`, `x(`; `x(n,m)` without two numbers; counts outside 32-bit integers; non-ASCII bytes outside `[]`; (>2 machine words) adjacent variable wildcards or >100 words; >10,000 multi-word hits in a sequence; alignments overflowing hit arrays; subjects >5,000,000 residues where a pattern region runs >2 letters past the query or >1 past the subject.
- **`-in_msa`**: master prefixing an earlier longer sequence (place master first); master of `X` or `O` alone; `-matrix IDENTITY`; PHYLIP `0` sequences; empty NEXUS `;`; unequal FASTA rows reading past a shorter row; backwards or >18-digit `secondary-accession` ranges.
- **`-use_sw_tback`** non-terminating pairs or crashing queries/rounds, **`-window_size 0` with low `-threshold`** negative-length one-hit 11-letter windows passing a PSSM's end (round 2+, `-in_pssm`, `-in_msa`) (prior outputs written; [Rare and pathological inputs](../refusals-edge-cases.md#psiblast)), or `-subject` files with zero letters throughout.

## Examples

Search a database for three rounds:

<!-- example: psiblast-1 -->
```bash
losat psiblast -query query.faa -db proteins -num_iterations 3 -outfmt 6
```

Converge, save the final PSSM, and search from it:

<!-- example: psiblast-2 -->
```bash
losat psiblast -query query.faa -db proteins -num_iterations 0 -out_pssm query.pssm -out_ascii_pssm query.pssm.txt -save_pssm_after_last_round -outfmt 7
losat psiblast -in_pssm query.pssm -db proteins -comp_based_stats 1 -outfmt 6
```

Search a protein FASTA file:

<!-- example: psiblast-3 -->
```bash
losat psiblast -query query.faa -subject subjects.faa -outfmt 6
```

## See also

- [blastp](blastp.md), [deltablast](deltablast.md), [rpsblast](rpsblast.md), [makeblastdb](makeblastdb.md), [Output formats](../output-formats.md)
