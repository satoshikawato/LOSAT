- Date: 2026-12-24
- Entry: blastp, rpsblast, psiblast, deltablast, tblastx and blastn write their prolog, and make
  the checks before it that need no query, before they read their queries, as NCBI BLAST+ 2.17.0
  does; the refusal of a PSSM file that LOSAT cannot write as NCBI does, in psiblast with `-query`
  and in deltablast, follows the prolog on the command line, in the library and in LOSAT Web,
  and tblastx's refusals of an IDENTITY-named matrix and of a `BLASTMAT` matrix file follow it on
  the command line and in the library (line WQA-LOG item D35-E1-PROLOG; decisions 1 to 4 below,
  Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07)

## Database search: the prolog before the query read (`PD-LOSAT-DATABASE-SEARCH #PROLOG`)

NCBI's blastp, rpsblast, psiblast (with `-query`), deltablast, tblastx and blastn write their
prolog (`PrintProlog`, flushed by its `NcbiEndl` pair, `blast_format.cpp:118-119/393`) before they
read their first batch of queries (`blastp_app.cpp:253/259`, `rpsblast_app.cpp:191/196`,
`psiblast_app.cpp:506/515`, `deltablast_app.cpp:288/293`, `tblastx_app.cpp:173/178`,
`blastn_app.cpp:258/279`); nothing NCBI does before `PrintProlog` needs a query. LOSAT made its
formatter before the read (`#ORDER`, decision 10 of #2207) but still read every query before the
prolog, so a run that ends there (a failed write such as `-out /dev/full`, the prolog's error of a
malformed `./.ncbirc` under `-html`, outfmt 20's warning of its header line) read its whole query
input before it ended. The command lines now write the prolog after the formatter and read the
queries after it; a run that ends at the prolog leaves a query on standard input unread, as NCBI
leaves it. A run that goes on reads the same files and writes the same bytes.

1. One form per program, no switch: the steps between the formatter and the first query batch
   that read no query (outfmt 20's warning of the taxonomy database, LOSAT's refusals of the
   masked search and of its environment, and the prologs) move unchanged into one step before the
   read: `write_prolog` (blastp family), the prolog part of tblastx's `search_after_formatter`,
   `write_run_prolog` (blastn, out of `run_in_pool`). `search` stays the wrapper for the records
   that the library entries read before (web_api, the Web adapter, `run_local*`). The masked
   search's refusal of a word with the residue 0 needs a query holding `-`; the FASTA reader drops
   `-`, so the command line's queries never hold one, and `search`'s records are checked as
   searched (their `-query_loc` intervals). Not taken: reading the first batch only before the
   prolog (the batch loop does not split today), or a second order for the library entries.
2. The check of the PSSM files of psiblast with `-query` and of deltablast (`-out_pssm`,
   `-out_ascii_pssm`, `-save_each_pssm`, whose names count the queries) stays where the queries are
   read, which now follows the prolog: a refused name comes after the prolog's bytes (outfmt 0 to 4
   and 20), before the first batch's request and reports, as the refusal of a strategy file on the
   report stream already does, and as the manual classes it (a refusal at batch time). The refusal
   itself is LOSAT's (NCBI goes on); no run that LOSAT accepts changes; its standard output prefix
   moves toward NCBI's. The library's `search` makes the check at the same point, after its prologs,
   so that the command line and the library give the same refusal when a PSSM refusal and a refusal
   of the masked search or of the environment both apply (both LOSAT's own). LOSAT Web runs that
   `search`: in a run with `-query`, its own refusals of a PSSM name, made in this check
   (`RunFiles::pssm_refusal`, such as a name of a file of the run's database or of the taxonomy
   database, or with `-save_each_pssm` a numbered name that is the `-query` file), come after the
   prolog of the search that makes the check too, where the command line's do. NCBI, which goes on
   with these names, writes its prolog (`psiblast_app.cpp:506`) before its first PSSM
   (`SavePssmToFile` is called only within `DoIterations`, 517 and 548). Not taken: the part of the
   check without the query count before the prolog and the numbered part after the read (two places
   for one check); checking each name where it is written (`F` would move after the first query's
   report); reading before the prolog when `-save_each_pssm` is given (a rule on options: two
   orders). A run of a PSSM (psiblast's `-in_pssm` or `-in_msa`) still checks its PSSM files before
   its formatter and prolog, on the command line, in the library and in LOSAT Web alike
   (`search_pssm_query`, decision 3 of `#ORDER`): a name refused there comes before the prolog (in
   LOSAT Web, format 0 stays empty) until item D35-E1-INPSSM of line WQA-LOG moves that check to
   NCBI's place (after `PrintProlog` at 506, before `DoIterations` at 548).
3. tblastx's refusals of a matrix named IDENTITY without its statistics and of a `BLASTMAT` matrix
   file come after the prolog, before the first batch, where NCBI's run aborts (exit status 134 at
   the first batch's set-up, after its prolog): standard output gains the prolog before LOSAT's
   refusal, the exit status stays 1. A run without a query record still ends with the prolog and
   no refusal, as before.
4. blastx and rpstblastn already read their queries batch by batch after their prolog. tblastn
   still reads every query before its prolog (`tblastn_app.rs`); item D35-E1-PROLOG-TN of line
   WQA-LOG, after this change (its own engine).

Tests: `tests/prolog_before_query_read.rs` (one test for each of blastn, blastp, psiblast,
rpsblast, deltablast and tblastx: 4 MiB of query records on a pipe with `-outfmt 0 -out
/dev/full` end as the run of the same records in a file, with the same exit status and standard
error, and leave the pipe unread); `tests/tblastx_matrix.rs` and `tests/ncbi_lookup_paths.rs` (the
refused matrix runs write the prolog of the run without a query first);
`web/adapter/src/run_strategy_tests.rs` (LOSAT Web's refused PSSM names: no query's report; with
`-query`, where the search of format 0 makes the check, format 0 holds the prolog of the same run
with an accepted name; with `-in_pssm`, format 0 stays empty).
