- Date: 2026-12-23
- Entry: blastp, rpsblast, psiblast, deltablast and tblastx make their formatter before they read
  their queries, as NCBI BLAST+ 2.17.0 does, as blastn does since decision 10 of #2207; psiblast's
  and deltablast's refusal of a PSSM file that LOSAT cannot write as NCBI does follows the
  formatter, on the command line and in the library (line WQA-LOG item D35-E1-ORDER; decisions 1
  to 3 below, Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07)

## Database search: the blastp family and TBLASTX read their queries after their formatter (`PD-LOSAT-DATABASE-SEARCH #ORDER`)

NCBI's blastp, rpsblast, psiblast (with `-query`), deltablast and tblastx check `Query is Empty!`,
take the batch size, make their formatter (`CBlastFormat`), check the formats that need a file
name (`UseXInclude`) and write the prolog before they read their first batch of queries
(`blastp_app.cpp:211/225/250/253/259`, `rpsblast_app.cpp:154/167/188/191/196`,
`psiblast_app.cpp:461/482/503/506/515`, `deltablast_app.cpp:231/263/285/288/293`,
`tblastx_app.cpp:132/145/170/173/178`). LOSAT read every query first, then made the formatter, so
a run that ends there (a format that needs a file name, the refusal of a `SEQ_ID_` variable, an
error of the database's masks or of the opening of each name again, a refusal of the list's
totals, deltablast's batch size and `-show_domain_hits` database, tblastx's checks of the report
formats) read its whole query input before it ended. Both programs' command lines now make the
formatter (`make_formatter`) right after `Query is Empty!` and read the queries after it; a run that
ends there leaves a query on standard input unread, as NCBI leaves it. A run that goes on reads the
same files and writes the same bytes: the read writes nothing itself, and LOSAT's limits where NCBI
starts the search stay after the read, as before.

1. One form per program, no switch: the formatter's steps move unchanged from `search` into
   `make_formatter`, the rest of the search into `search_after_formatter`, and `search` stays the
   wrapper for the records that the library entries read before (`Query is Empty!` of those
   records, both halves). Not taken: a second order for the library entries; reading the first
   batch only, which the batch loop does not split today.
2. psiblast's and deltablast's check of the PSSM files (`-out_pssm`, `-out_ascii_pssm`,
   `-save_each_pssm`, which names one file per query, so the check needs the queries) follows the
   read, and so the formatter, on the command line and in the library entries (inside `search`,
   after `make_formatter`): CLI and library keep one order. NCBI writes no PSSM file before
   `DoIterations`, after its formatter and prolog (`psiblast_app.cpp:503-517`), so a run with a
   PSSM file that LOSAT refuses and an end at the formatter now ends as NCBI's run ends, and the
   formatter's messages (an unknown mask name's warning, the empty subjects' warnings, deltablast's
   domain database lines) come before LOSAT's refusal, as NCBI writes them before its run goes on.
   The check's exception for the XInclude error, which came before it, is gone: that error now
   always comes first. Not taken: splitting the check into a part without the query count before
   the formatter and a numbered part after it (two places for one check).
3. psiblast's `-in_pssm` and `-in_msa` read no query input (they exclude `-query`,
   `blast_args.cpp:1172-1191`, 1242-1247), so the order of the query read does not apply there; their
   refusals of the PSSM files and of the options stay where decision 6 of #2207 put them, before the
   formatter and after only the XInclude error. Not taken in this change: moving them after the
   formatter (NCBI reads the PSSM with its arguments, `blast_args.cpp:1319-1340`, and writes the
   files only in `DoIterations`, `psiblast_app.cpp:535-550`); a later item of line WQA-LOG.

Tests: `tests/seq_id_variable_at_formatter.rs` (one test of a query input on a pipe that ends at
the formatter for each of blastn, blastp, psiblast, rpsblast, deltablast and tblastx: the run ends
as the run of the same records in a file and leaves the pipe unread).
