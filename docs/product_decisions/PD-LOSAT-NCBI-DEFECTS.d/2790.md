- Date: 2027-01-02
- Entry: `psiblast -phi_pattern` with one round and a query without letters before another query: LOSAT
  writes the hits under the query that has them, and gives the query without letters a report of its own
  without hits. NCBI BLAST+ 2.17.0 writes the hits under the query without letters (a bug of NCBI's in the
  sense of `AGENTS.md` rule 3; line RG-ID, item phi-empty-query-report). Owner-delegated (standing
  instruction 2026-09-29, restated 2026-10-07), on the Owner's words of 2026-12-30:
  「NCBI側のバグは再現しなくていい。」

## A PHI-BLAST hit stands under its own query, also after a query without letters

```
>q1
>q2
MSSTTSPSSLWDDDDDDDEEDEKDVKQEVSNRPPIFSYMETV...
```

NCBI writes the hits of `q2` with `Query= q1`, `Length=0`, `Identities = 0/30`, `Expect = 2e-14`, and a gap
character in the place of each letter of `q2`. No report names `q2`.

### The cause in NCBI's source

- psiblast reads its queries in batches of one letter. A record without letters adds none, so it shares a
  batch with the next query that has letters. With a pattern and one round this batch goes to `CLocalBlast`
  (`c++/src/app/blast/psiblast_app.cpp:253-258`).
- The results of such a search are made for the first query of the batch alone: "PHI BLAST does not work with
  multiple queries, so we only need to look at the first hit list"
  (`c++/src/algo/blast/api/blast_seqalign.cpp:1652-1712`, `PhiBlastResults2SeqAlign_OMF`:
  `query.GetSeq_loc(0)`, `GetSeqLength(0)`). The hits were found with the other query's letters.
- The report is one per batch, made from the first result
  (`c++/src/algo/blast/format/blast_format.cpp:2068-2199`, `PrintPhiResult`).
- The check that a pattern does not cover the whole query reads the length of the first query, 0
  (`c++/src/algo/blast/core/pattern.c:553-596`), so its error is lost.

It is a bug: the id, length, coordinates and letters of the report belong to a sequence that was not aligned,
and the same query without the record before it is reported right.

### The right value

Each query is searched and reported as if it were alone in its batch. The bytes come from NCBI's own runs:

- a query with letters: NCBI's run of the same file without the records that have no letters. Only the numbers
  that count the queries change (`Query_N`, the iteration numbers of BLAST XML, the file numbers of `-outfmt` 13
  and 14);
- a query without letters: NCBI's `blastp` writes its report (`Length=0`, no hits, the message
  `Sequence contains no data`), put under the headings of PHI-BLAST. `psiblast` writes none by itself: a file of
  such queries alone ends with exit status 3.

| case | NCBI | LOSAT |
|---|---|---|
| the record without letters first, between two queries, or two in a row; `-db` and `-subject`; all formats | the later query's hits under the record without letters | each query has its report |
| `-parse_deflines`, `>q1` without letters, `>Q1` and `>q2` with letters (ids that differ in case alone) | writes the hits of `q2` under `q1`; `Q1` is never searched | `q1` without hits, then `Q1` and `q2`, each with its hits. LOSAT refused this file before |
| the same with `>Q1` as the record without letters | `-db`: the hits of `q2` under `Q1`; `-subject`: exit status 3 after the first report | as above |
| a pattern as long as the query after a record without letters | goes on with the search, no hits | the error that NCBI gives for the query alone (`may not cover the entire query`, exit status 3), once for each query of the batch, as NCBI writes an error of a batch's set-up |
| no pattern statistics for the matrix and gap costs, `-outfmt` 0 to 4 | one report for the batch; the report of the query with letters is missing | both reports. NCBI's run without the empty record shows the missing one |

### What stays as in NCBI

- Without pattern statistics, `-outfmt` 5, 7, 11, 15 and 16 hold a report for every query in NCBI too. Their bytes
  are NCBI's, and so is the order of the messages: those of the whole batch come before its first report, in
  `-outfmt` 0 to 4 also.
- A record without letters at the end of the file is a batch alone: the error `Sequence contains no data` and exit
  status 3 after the reports before it.
- `psiblast` without a pattern, and the rounds of `-num_iterations` above 1, do not take a batch with a record
  without letters. Nothing changes there, nor in the ids of such a record.
- The search space in the file of `-export_search_strategy` is the one of the query with letters, NCBI's bytes.

Rows: `db.phi.e1.0`, `db.phi.e1.10f`, `db.phi.st.e1q3`, `db.phi.b.eo2.5`, `db.phi.b.tx.eo2.*`, `db.phi.b.x2.*.eo2.it1.*`, `db.phi.msg.o.0`,
`db.phi.msg.whole.7`, `db.phi.own.*` in `LOSAT/tests/db_search_manifest/psiblast.phi.tsv`, `db.ps15b4.h1.gap.*` in
`psiblast.ps15b4.tsv` and `db.hlb.ps.phi.o2.qe12.6` in `psiblast.hlb.tsv`. `db.phi.e1.pam.7` keeps NCBI's bytes.

Rejected: NCBI's single report in `-outfmt` 0 to 4 without pattern statistics (a query has no report), and the rule
for the ids of records without letters in every `psiblast` search (it changes runs without a pattern).
