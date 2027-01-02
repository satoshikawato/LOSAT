- Date: 2027-01-03
- Entry: approved exception #NNNN, `psiblast` and `deltablast`, a hit whose Seq-id another sequence, a domain profile or a
  query also has, or whose Seq-id NCBI's lookup does not find: LOSAT writes the record of the sequence that was hit, and
  makes the next round's PSSM of its letters (the Owner, 2026-12-30, `Q-OTHER-RECORD=C`:
  「いつでも本当にヒットした配列の値、題名、ID を書きます。」, and
  「NCBI側のバグは再現しなくていい。Ownerの裁量で決定したDifferenceに加えて」, for the whole of LOSAT; the cases below are
  Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07)

## Approved exception #NNNN (`psiblast` and `deltablast`, a hit is its own sequence in every round)

`psiblast` and `deltablast`, with `-db` or `-subject`, `-in_pssm`, `-in_msa`, `-phi_pattern` and `-show_domain_hits`
included, write each hit with its own title, ids, tax ids, length and letters in every output format and every round. They are
the last two search programs to do so, after #2579 (`tblastx`), #2700 (`blastn`), #2707 (`blastx`, `rpstblastn`), #2709
(`blastp`, `rpsblast`) and #2736 (`tblastn`). `blast_formatter` does not change with this entry.

The E-values, scores and hits of round 1 are those of NCBI's search (but see class 6 for `deltablast`). From round 2 on all
numbers follow the PSSM, so they differ from NCBI's where NCBI made the PSSM of another sequence's letters.

Paths are in `c++/src/` of NCBI BLAST+ 2.17.0. "NCBI with other ids" is NCBI's own run of the same search after the ids that
meet were made distinct, with the old ids put back in its output. The runs named below are of 2027-01-02.

### An example: the search ends before a new sequence is in the model

`LOSAT/tests/fixtures/psiblast_own_records/late`: `gb|SAA00001.1|` is `first` in `a.fa` and another sequence, `second late`,
in `b.fa`, both made into databases with `makeblastdb -dbtype prot -parse_seqids`.

```
psiblast -query q.fa -db "a b" -num_iterations 5 -dbsize 100000 -evalue 10 -outfmt 7
```

The row of `second late` in each round, default fields without the query:

```
round  NCBI BLAST+ 2.17.0                                 LOSAT
1      42.408 %, E-value 0.54                             26.178 %, E-value 0.54
2      61.026 %, E-value 4.80e-15                         25.128 %, E-value 4.80e-15
       Search has CONVERGED!
3      (no round 3)                                       25.128 %, E-value 4.80e-74
                                                          Search has CONVERGED!
```

LOSAT's bytes are those of NCBI with `gb|SAA00009.1|` in `b.fa` (test
`a_new_sequence_of_a_known_id_does_not_end_the_rounds`). In `-outfmt 0` NCBI lists the sequence in round 2 as `first`, under
"Sequences used in model and found again"; with the other id it stands as `second late` under "Sequences not found previously".

### The classes of the reports

Classes 1 to 8 of `2579.md`, with what `2709.md` adds for the protein programs (sections 2 and 9), hold here with the causes given
there: `psiblast` and `deltablast` use the same formatters. The rest of this entry is what the rounds and the domains add.

### 1. A round knows a sequence by its Seq-id: convergence and the two-part table

- Cause: the sequences that a round includes are a set of Seq-id handles (`c++/include/algo/blast/api/psiblast_iteration.hpp:89`,
  filled in `algo/blast/api/psiblast_aux_priv.cpp:549-566`). The search has converged when each handle of the new set is in the one
  before (`algo/blast/api/psiblast_iteration.cpp:68-93`), and `-outfmt 0` splits its table by the same set
  (`algo/blast/format/blast_format.cpp:529-556`).
- Why it is a bug: PSI-BLAST goes on until a round finds no new sequence. Here one was found, and the search stops before the
  model has it.
- Right value: NCBI with other ids, as in the example. A copy of a record that the set holds is still "found again", and ends no
  search later, as in NCBI.

### 2. Rows of the PSSM: two sequences share one, or NCBI writes past the last

- Cause: the number of rows is the number of different handles (`algo/blast/api/psi_pssm_input.cpp:177-184`), but the row
  index moves on at each included alignment whose id does not `Match()` the one before (`:293-322`). Two neighbours of one id, or
  `gb||NAME` and `emb||NAME`, fill one row: the second only the columns that the first leaves open. With a sequence between two of
  one id the index passes the last row, and `x_ProcessDenseg` writes outside the array (`:358`, `:387`, `:398`).
- NCBI's runs: two neighbours, round 2: 4.18e-124 for a hit that has 8.14e-126 with other ids (class 3 has a part in it). With a
  sequence between them: signal 11, and the report ends after round 1. LOSAT refused the second case before.
- Right value: a row for each sequence. NCBI with other ids ends with exit status 0, and LOSAT's PSSM files are its bytes
  (test `each_sequence_of_an_id_is_a_target`).
- Copies of one record that follow each other share a row, as in NCBI. NCBI ends with signal 11 also at a copy that stands apart from the
  first; LOSAT gives it a row. In NCBI's runs the PSSM files with such a copy, without it and in two other orders are the same bytes:
  a repeated row is purged.

### 3. Letters of the PSSM: another sequence's, the query's, or none

- Cause: the letters of a row are read from the scope by the Seq-id of the alignment (`psi_pssm_input.cpp:410-452`). The scope
  answers as in class 1 of `2579.md`: the query first, then the database's first sequence of that id. With `-in_pssm` and
  `-in_msa` the PSSM's query is in the scope with its own id (`app/blast/psiblast_app.cpp:534-545`). Where the lookup throws,
  NCBI warns "Failed to retrieve sequence" and puts the query's letters into the row, which the purge then removes (`:343-355`).
- Why it is a bug: the model is made of letters that the search did not align.
- NCBI's runs, two rounds:

  | the hit's id | NCBI | NCBI with other ids, and LOSAT |
  |---|---|---|
  | is another database sequence's | 67.5 % identity in round 1; first row of round 2 2.21e-116 | 64.5 %; 3.61e-109 |
  | is the query's (`-parse_deflines`), or `lcl\|Query_1` without it | 100 %, its row is purged; round 2 3.01e-78 | 67.8 %; 2.37e-116 |
  | is that of the query of `-in_pssm` or `-in_msa` | 100 % | 67.8 %; round 2 1.17e-116 with `-in_pssm` |
  | `gnl\|PIG\|abc`, which the lookup throws on (`-outfmt "6 qseqid evalue"`) | two messages, its row is purged; 3.01e-78 | no message; 3.80e-108 (NCBI with `gnl\|PIH\|abc`) |

- So the files of `-out_pssm`, `-out_ascii_pssm`, `-save_each_pssm` and `-save_pssm_after_last_round` and the PSSM in an archive differ
  too, also in a search of one round whose report is the same.
- The query's own record as a hit has the query's letters: nothing changes there.
- `-subject_loc`: the letters are the record's at the alignment's place in the whole record. Query and subject `gb|SAA00001.1|`,
  `-subject_loc 31-170`: NCBI 100 % and 1.32e-47 in round 2, with another query id 65 % and 5.91e-77 (test
  `the_pssm_reads_a_subject_of_the_querys_id_at_its_own_place`). LOSAT wrote neither before (1.12e-37).

### 4. `-max_target_seqs`: two sequences of one id count as one target

- Cause: `PruneSeqalign`, as in section 11 of `2709.md`. NCBI's list is longer than asked for.
- NCBI's run, `-max_target_seqs 3`, two sequences of one id at places 1 and 2: 4 rows in round 1 and 3 in round 2; with other
  ids 3 and 3. LOSAT refused it before. Copies that follow each other count as one, as in NCBI.
- The included set and the PSSM are made of the list before this cut, in NCBI and in LOSAT.

### 5. `deltablast -show_domain_hits`: a profile is shown for a database sequence

- Cause: the domain database's loader has a better priority than that of `-db` (`app/blast/deltablast_app.cpp:255-256`,
  `c++/include/algo/blast/blastinput/blast_args.hpp:886`), so a `-db` hit whose id a profile has is read from the profile. No id of the
  user's is needed: every database made without `-parse_seqids` has the ids `gnl|BL_ORD_ID|0`, `1` and so on.
- NCBI's run: 11.8 % identity in round 1 and 2.01e-107 in round 2; with other ids 63.9 %. In the domain section a profile with the
  query's id has 100 %, with another query id 80.165 %.
- Right value: NCBI with other ids, in the domain section and in the main report.

### 6. `deltablast`: two profiles of one id are one domain, or give each other's columns

- Cause: hits on one domain are trimmed so that no part of it counts twice, and "one domain" is `Match()` of two ids
  (`algo/blast/api/cdd_pssm_input.cpp:168-218`). `gb|X.1|` and `gb|X|` are one to it. The columns of a hit's profile are then
  looked up by id (`:417-428`), which gives the first profile of that id for both.
- Why it is a bug: a hit is cut by another domain's hit, or adds another domain's numbers to the model. `deltablast` searches with this
  PSSM from the first round on, so here round 1 differs too.
- NCBI's runs: with two profiles `gb|X.1|` and `gb|X|`, which `makeblastdb` takes, the PSSM of round 1 is not the one of other ids. With two
  profiles of the same id NCBI's PSSM depends on which of them comes first in the index; with other ids it does not. That second case was
  shown only on database files changed by hand, as `makeblastdb` refuses it.
- Right value: NCBI with other ids. Each profile is a domain and gives its own columns; hits on one profile, and on copies of it, are
  trimmed as in NCBI. LOSAT refused these searches before, and those with patent ids that NCBI orders by their addresses in memory: such
  domains are now ordered by their place in the database.
- A profile whose id the lookup does not find is used as itself too. NCBI's runs of 2027-01-03: `gnl|PIG|abc` in `-rpsdb` ends the search
  with exit status 255 (rows `db.dlz.pig.*`), and a hit profile that `FIRST_OID`, `LAST_OID` or `OIDLIST` of a `-rpsdb` alias file leaves
  out, which the RPS search does not ask (section 10 of `2709.md`), ends it with signal 11. LOSAT refused the second case before; now the
  report is the one without `FIRST_OID` (45 runs).

### 7. PHI-BLAST: the stars of the pattern stand on the query's row alone (`-outfmt 0` to `4`)

- Cause: the feature "pattern" holds positions of the query (`blast_format.cpp:2142-2150`), but is drawn on each row whose id
  `Match()`es the query's (`objtools/align_format/showalign.cpp:4349-4352`).
- Why it is a bug: on a subject's row these positions are not the pattern's. In NCBI's run the stars stand under letters that do not
  match the pattern; with another query id the row has none.
- The same rule holds for a hit on the query's own record, where the letters under NCBI's stars are right: NCBI with another query id draws
  none there either. NCBI's stop where the pattern starts right of such a row (#2276) is a part of this class.

### 8. Queries that share an accession, `-db`, `-outfmt 13` to `16`

Each query heads its own report, as `2558.md` says for the other programs and formats. That entry left these two programs as in NCBI because
the report's hits had to be their own sequences first. Two queries of one Seq-id, as `2558.md` defines it, still share a report.

### What stays as in NCBI

- Copies of one record that follow each other in the list are one hit, one target and one row, named as in `2579.md`.
- A taxonomy file that cannot be opened (`taxdb.btd` without read permission) makes NCBI's load of each sequence with a tax id throw. NCBI
  does the same with ids that do not meet, so LOSAT keeps it: a warning, and the row is purged. Other damage to that file does not
  stop the read.
- `-outfmt 11` with `-subject` ends in round 2 with exit status 3 ("Empty reference for CSearchDatabase"). The archive of round 1
  has the subject's own record now, no longer the query's.
- A `-phi_pattern` hit past the subject's end, where the subject's id is a shorter form of the query's: NCBI cuts such a hit back
  for other `-subject` records, but not for this pair. LOSAT keeps the uncut row, with the subject's own id and length, so `send` can be
  greater than `slen` (5000024 and 5000013, test file `LOSAT/tests/psiblast_phi_long.rs`). NCBI writes that `send` and score for a database of
  the same sequence. `blastp` keeps such a pair in the same way (`2709.md`, class 7).

### What stays refused

- Two records of one `-subject` file that share an id, under `-parse_deflines`, as in `2579.md`. NCBI searches the letters of the first one
  twice there, so its round 1 is wrong too. The reader is shared by all programs.
- A PSSM whose first included subject comes after one that is not included. NCBI's row index passes the array there as well (class 2), whatever the ids.
  It needs E-values below 1e-180, which the list does not order among themselves.
- `deltablast -db -parse_deflines` with `-num_iterations` other than 1 in `-outfmt` 13 to 16, where the first query of a batch has the
  Seq-id of a query of the batch before that can lead its last report (rows `db.dl15b6.r.dup.join1.it0.15`,
  `db.dl15b6.r.dup.last.it0.15`): a question of two queries of one Seq-id and of the order of their reports, not of a hit.

Rows: @@ROWS@@

### What this reverses

- `Q-X76-15=A` (the Owner, 2026-11-30, #1991), for these two programs too: a `-subject` record with a query's id was written as that query.
  `Q-OTHER-RECORD=C` is the later word.
- `Q-PXABORT=A` (the Owner, 2026-12-24, #2276) stays true in its result, no stars for that row and no stop; LOSAT now writes none on any
  subject's row.

Rejected: stars on the query's own record as an exception (a second rule); NCBI's result where ids meet in round 2 and later (it is the
model of other sequences); to lift the refusal of two `-subject` records of one id for two programs only.

### Older entries that no longer hold for `psiblast` and `deltablast`

- Those that `2579.md`, `2709.md` and `2736.md` list at their ends, for these two programs as well. With them no search program
  follows NCBI's lookup of a hit any more; what these entries say of `blast_formatter` stays.
- `PD-LOSAT-NCBI-DEFECTS`: #1935 and #1988 (a dropped query's report, whose hits were shown as a later query or as a database sequence), #2070
  (the refusal in `-outfmt 1` to `4`), #2096 (the archive), #2498 for these programs.
- `PD-LOSAT-DATABASE-SEARCH`: #2022, #2303 (the PSSM's letters), #2206 (the cut of `-subject` records whose ids match), #2087 and
  #2266 (a domain profile, or a throwing lookup, in the place of a `-db` sequence; the refused order of domains), and in the main file's table the
  rows on `psiblast`'s PSSM with two copies apart and on hits that its cut to `-max_target_seqs` counts as one.
