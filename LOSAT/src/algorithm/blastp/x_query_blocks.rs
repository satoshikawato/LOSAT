//! EXPERIMENT (LOSAT_X_BPQBLOCK): blastp searches its queries in blocks of whole query batches,
//! each block a search of its own (its lookup table, its diagonal table, its hit lists, its
//! rows), in query order. So does rpsblast, whose blocks differ in what the section "rpsblast"
//! below says.
//!
//! The reference path searches every query of the batches that NCBI does not split at once:
//! one lookup table and one diagonal table for all queries, then the hit lists of all queries
//! until the rows are written. The lookup table of a whole proteome holds about 35 entries of
//! 4 bytes per query letter (7.5 million letters: about 1 GB, 2.7 GB while it is built), and the
//! diagonal table of 2^23 entries does not fit in a cache. NCBI reads one batch of about 10,000
//! letters at a time and searches it (`blastp_app.cpp` below), so its tables stay small.
//!
//! Why the rows are the reference's: a blastp query's hit list does not depend on the other
//! queries of the search (`blast_engine.rs` `search_split_query_batches`), so a block of whole
//! queries finds the hit lists that the search of all queries finds for them:
//! - the two-hit test of a hit reads and writes only the entry of its diagonal. Two queries
//!   share an entry when a diagonal runs from the end of one query into the next one, or when
//!   two diagonals are `diag_mask + 1` apart. In the first case an extension stops at the
//!   sentinel between the queries (the sentinel is NCBISTDAA 0, `-`, whose scores are
//!   `BLAST_SCORE_MIN`, so the walk breaks there), and the next query's first hit on the
//!   diagonal finds either a flag whose `last_hit` lies before the sentinel (a new hit), a
//!   `last_hit` at least `window` letters back (a new hit), or a `last_hit` of the other query
//!   at least one word and the sentinel back, which the context check turns into a new hit: in
//!   every case the entry becomes (this hit, no flag), as on a table that never saw the other
//!   query. In the second case the later hit is more than `window` letters further along the
//!   subject than the earlier one, and an extension on the earlier diagonal ends before the
//!   query set does, so the later hit again starts a new hit.
//! - the gapped stage keeps its state per query (`found_high_score`, `restricted_align_array`,
//!   the redo of one query) and the interval tree holds HSPs in disjoint query ranges.
//! - the three things that do depend on NCBI's batches are the batches' own: the split of a
//!   long batch, the heaps that the composition-based redo of a query reads
//!   (BlastCompo_EarlyTermination: the queries of its batch), and a batch of invalid queries
//!   only. A block is made of whole batches, and the batches inside a block are those of the
//!   whole input (they are counted greedily from the block's first record, which starts a
//!   batch of the whole input).
//!
//! The rows of tabular format 6 depend only on each query's hit list and come in query order,
//! so the blocks' rows written one after the other are the rows of the whole search. The block
//! search is used only where the blocks' reports written one after the other are the report of
//! the whole search (see `blast_engine.rs` `search_after_formatter` and `x_query_block_plan`);
//! everything else takes the reference path.
//!
//! The block search also takes outfmt 0 and 7, whose reports
//! hold more than the rows (NCBI prints the prolog, then each batch's result sets in its batch
//! loop, then the epilog: `blastp_app.cpp` below):
//! - each query's part depends only on that query's final list and on fixed inputs: outfmt 7's
//!   header (program, version, the query's title, the `# Database:` name, the query's hit count)
//!   and outfmt 0's section (the query's title and length, its description table and alignments,
//!   the subjects' titles, the footer with the Karlin-Altschul block of the query's context and its
//!   search space, its validity and whether its batch was searched: a batch property, and blocks
//!   are whole batches). With `-db` a reported sequence is numbered by its rank among the
//!   sequences that the call's lists name; the rank only indexes the call's records and titles,
//!   so a rank among one block's sequences writes the same bytes as one among all. A query's
//!   warnings come before its part in both (`QueryWarnings`, the block's reader messages).
//! - what is not per query: the outfmt 0 prolog (the program, the `Database:` header of the subject
//!   set or the database: fixed inputs) is written before the search, as on the reference path
//!   (`write_pairwise_prologs`, with outfmt 20's line of the field names), and the other formats'
//!   prologs by the first block only (`BlastpReports::x_prolog`); the outfmt 0 epilog (the database
//!   lines, the gapped Karlin-Altschul and Gumbel blocks of the scoring and the database length,
//!   the options: fixed inputs) by the last block only, as before; outfmt 7's last line counts the
//!   queries formatted (NCBI's `m_QueriesFormatted`), so the last block adds the queries of the
//!   blocks before (`BlastpReports::x_queries_before`).
//! - the refusals of the reference path that come before it writes anything and depend on the
//!   hits are, for outfmt 0, those of a shown subject's title (a title of punctuation that NCBI's
//!   `x_CleanAndCompress` reads past): with `-subject` the blocks are searched only when no
//!   subject's title is refused (`blast_engine.rs` `x_block_shown_titles_allowed`), so that none
//!   comes after the reports of the blocks before. With `-db` each block's call checks the
//!   subjects it reports itself, before its own first byte (`ListedTitles::check_shown_titles`),
//!   so that a refusal in a later block comes after the reports of the blocks before (decision
//!   X-98-1: the form the Owner chose for every refusal, Q-F1-REFUSAL = A). A `-db` block that
//!   LOSAT refuses does not end the run (X-166-1, X-168-1): the blocks end, the run goes back to
//!   its start and the search of all queries writes the output, whose first writes the blocks made
//!   (`blast_engine/x_hand_over.rs`), so that only what that search refuses is refused. The bytes
//!   made again must be those written, or the run ends there as a LOSAT internal error, and a
//!   failed write fails again at the same byte (X-170-1, X-171-3). The other refusals
//!   are those of outfmt 6 above. One refusal of a query's record is made per block in the same
//!   way, in the call of the block that holds the query, before that block's first byte and after
//!   the reports of the blocks before (`run_call`): outfmt 1 to 4's refusal of the section of a
//!   record that is both a query and a subject under `-parse_deflines` that NCBI BLAST+ aborts on
//!   (`pairwise::blastp_section_aborts`; what NCBI writes before its abort depends on its
//!   buffers). The refusals of a database sequence that NCBI shows as a query
//!   (`ListedTitles::refuse_generated_ids`, `refuse_display_ids_of_queries`) sit at the same
//!   place, each block's call making them for the subjects it reports.
//! - nothing else is written to standard error while a block is searched (only the debug trace and
//!   `LOSAT_TIMING`'s lines, which each block prints for itself). NCBI's warning of a header record
//!   with a UTF8String where a VisibleString is expected (once per run) comes from the block whose
//!   call first reads such a record, in the first query of the batch that reads it, where the
//!   search of all queries posts it (`common::database::Utf8Read`; RG-T5d fix 2: such a database
//!   no longer keeps the block search off).
//!
//! With `-db` the kernel runs over the database's subjects one after the other on one diagonal
//! table (`blast_engine/database.rs` `search_blocks`, whose blocks start at the one-thread
//! offset). From one subject to the next NCBI's offset grows by the subject's length plus
//! `window`, and the table is cleared where the offset reaches INT4_MAX / 4
//! (`Blast_ExtendWordExit` below), so an entry left by an earlier subject lies at least `window`
//! letters behind every hit of a later one: without its flag it gives `diff >= window`, with its
//! flag the hit is not behind it; in both cases the entry becomes (this hit, no flag), whatever
//! query wrote it, as a cleared entry would. A subject's hits therefore depend on that subject
//! only, and the argument above holds subject by subject. The batches of `-db` are those of
//! `-subject`. A database search can also fail after the rows of some batches where it reads the
//! definition lines of the reported subjects (NCBI's reader error: the batch of the query that
//! reaches it fails after the reports of the batches before, `ErrorAfterBatchReports`). A block's
//! call makes that failure for its own batches; where the failed batch is not the run's first,
//! the driver then takes the run back to the block's start (`BlastpDatabase::run_mark`: the
//! taxonomy run, the header reads, the load texts and the run's records of loads, as
//! `BlastpDatabase::restart_taxonomy` resets them for a search again), searches the block's
//! batches before the failed one again as one call and writes the failure as the search of all
//! queries does (`run_one_block`, `x_search_block_again`, `XBlockFailure`): the bytes are those
//! of the run that searches all queries at once, whatever block the failing batch falls in.
//!
//! What a `-db` block's call reads of the run beyond its own batches is what NCBI's scope and
//! data loader carry from batch to batch, and the blocks hand it on in batch order: the run's
//! `BlastpDatabase` is the same for every block, so its `TaxdbRun` (the taxonomy database opened
//! once, the (volume, taxid) lookups made, the texts already written) and its `SeqDb`'s header
//! reads and title caches reach a block's first batch as the batches before left them. The
//! loads of the batches before, which the search of all queries' one walk holds in hand (the
//! loader's `m_Ids`, the blobs it loaded, outfmt 5's run scope), are the run's record of loads
//! (`TaxdbRun::loaded`): it takes the state of each block call's walk at its end as it is
//! (`report_prep::record_loads`, `ScopeRecord::take_walk`), and the next block's walks and
//! prefetch stops start from it (`TaxdbRun::loads_before`,
//! `TaxdbRun::loads_at_stop`); the block's mark copies it
//! (`TaxdbRun::mark`). The queries' scopes (`QueryScopes`, which the refusals of a subject shown
//! as a query and the found query records read) are made from every query record before the
//! first block and handed to each block numbered from its first query
//! (`QueryScopes::numbered_from`), and a block call's batch scopes number their input records
//! in the run (`XRunQueries::input_base`, `report_prep::BatchScopes::batch_input`), so a block's
//! call sees the queries of the batches before it, and its own batch's, as the search of all
//! queries does. The query numbering, the counts of outfmt 7, 5 and 13 to 16 and the archive
//! handle of outfmt 11 move as above.
//!
//! With the compressed lookup table of blastp-fast (`CompressedAaLookupTable`), the hits of a
//! block's scan reach the two-hit test in another order within a subject offset, and that order
//! changes nothing:
//! - a cell of the block's table holds the offsets of the block's queries, added in the order of
//!   the whole table (the order of the queries' offsets, shifted by the block's start), but the
//!   scan reads a cell of more than 5 offsets as NCBI does: the first three, then the others in
//!   groups of four, the group added last first (`query_offsets_in_scan_order`; blast_aalookup.c
//!   and blast_aascan.c below). Where the groups fall depends on the cell's count, so a block's
//!   hits at one subject offset do not always come in the whole search's order.
//! - the scan stops where the offset-pair array cannot take the next cell's hits and resumes at
//!   that subject offset. The array's size (`OFFSET_ARRAY_SIZE` plus the table's longest chain)
//!   and the offsets where the scan stops depend on the other queries' hits, but a cell is never
//!   split (the array takes the longest cell), and the resumed scan reads the same word there (a
//!   word that hit has no letter outside the compressed alphabet, so the priming stops at once,
//!   and its index is the one the rolling index gives). So both searches give the block's
//!   queries the same hits per subject offset, the offsets in increasing order.
//! - the hits of one subject offset lie on different diagonal entries: their query offsets differ
//!   by less than the concatenated query's length, and the diagonal table has at least that many
//!   entries (blast_extend.c below). The test of a hit reads and writes only its entry and reads
//!   no other state that a hit changes, so their order changes no test and no extension, only the
//!   order in which their ungapped alignments are saved.
//! - those alignments are sorted before anything reads them (`ncbi_qsort_init_hsps_by_score`,
//!   stable as glibc's qsort, by score, subject start, length and query start). Two alignments
//!   that tie have the same subject start and query start, so the same diagonal, and come from
//!   hits at different subject offsets, saved in the same order in both searches; the sorted list
//!   is the reference's (its query starts shifted by the block's start).
//!
//! The same argument covers the reference path's one table of all queries against NCBI's table
//! per query batch. A block's table keeps the lookup segments of the block's own batches
//! (`blast_engine.rs` `call_table_segments`) and takes as many overflow banks as their words need
//! (approved exception Q-BANK), so its build refuses nothing. The words of each batch's offsets
//! close a block before a batch whose words would take the block's table past the slots of NCBI's
//! largest batch table (`x_word_blocks`): NCBI holds one batch's table at a time, so with a lowered threshold a
//! block of 50,000 letters would hold several times NCBI's table. A block is still made of whole
//! batches of the whole input, so the argument above holds for it.
//!
//! It also takes the other formats of one blastp report (outfmt 8, 9, 11 and 12, and outfmt 5):
//! - outfmt 8, 9 and 12 (Seq-annot of Seq-aligns as ASN.1 text, BER and JSON): NCBI writes one
//!   self-contained Seq-annot per query that has alignments, at once, a new object stream for each,
//!   and writes no prolog and no epilog for them. LOSAT's writer keeps nothing from one query to the
//!   next (new encoder per query); what it reads is the query's final list and fixed inputs (the
//!   program, the database title, the ids `Query_N` and `Subject_N` of the records, the oid of a
//!   `-db` subject). So the blocks' documents written one after the other are the documents of
//!   the whole search. The refusals that depend on the hits are those of a `-db` definition line
//!   of a reported subject (one that does not read, or holds a byte outside ' ' ..= '~'), which
//!   each block's call makes for the subjects it reports before its own first byte, after the
//!   reports of the blocks before (decision X-98-1); a `-subject` search reads no title, and an
//!   encoder's real (e-value, bit score) is finite.
//! - outfmt 5 (BLAST XML): NCBI makes one formatter for the run; its first formatted query writes
//!   the header (from that query), each query appends an Iteration numbered over the run, and the
//!   epilog writes the end once. The writer takes the count of the queries before its block
//!   (`BlastpReports::x_queries_before`, which starts the header and `iter-num`) and the epilog
//!   flag (the last block), as outfmt 7's count does; the run values (program, version,
//!   `BlastOutput_db`, matrix, gap costs, filter, `db-num`, `db-len`, kappa, lambda, entropy) are
//!   fixed inputs; `hsp-len`, `eff-space`, the masks and the message are the query's own. The
//!   writer refuses a title that NCBI crashes on (`names::Refusal::ReadsPastEnd`) before its first
//!   byte, which in a later block would come after the earlier blocks' bytes; every other byte
//!   (>= 0x80, a control byte) NCBI's stream writes or fails at by itself, the same in a block. So
//!   the block search is taken only when none is refused, checked with the writer's own functions
//!   before the first block: every query's definition line (`x_block_xml_run_allowed`), every
//!   `-subject` record's names (`x_block_xml_subjects_allowed`; conservative, the writer refuses
//!   only a subject with hits); with `-db` each block's call checks the definition lines of the
//!   subjects it reports, as for outfmt 8. Otherwise the search of all queries refuses where it
//!   does today; the file sink is not created before then.
//! - outfmt 13 to 16 (BLAST JSON and XML2, single
//!   stream (15, 16) or side files and a master file (13, 14)):
//!   NCBI writes one complete document per query (`x_PrintXML2Report`), `PrintProlog` the start of the
//!   whole document and `PrintEpilog` its end; JSON joins the documents with `,\n`; a `-subject`
//!   run (`m_IsBl2Seq`) holds each document until the next arrives and writes the last in
//!   `PrintEpilog`. Nothing else in a document depends on another query: the values are those of
//!   outfmt 5's records (run values fixed, the query's statistics, messages and masks its own;
//!   the `searched` flag of the query's batch, a batch property, and blocks are whole batches).
//!   The framing state that outlives a report (the count of documents written, whether the start
//!   was written, the held document) moves from block to block (`Xml2Carry`, taken from a block's
//!   document and put into the next block's, `BlastpReports::xml2_carries`); the epilog flag is
//!   the last block's, as for outfmt 5. psiblast's one round, which holds its reports with `-db` too,
//!   takes the blocks only against a database of which no sequence has parsed Seq-ids and no taxid's
//!   lookup can be refused (`x_handed_on_loads`: NCBI loads a held report's `Hit`s after the next
//!   batch's prefetch). The
//!   refusals before the first byte are those of outfmt 5
//!   (the same `x_block_xml_run_allowed` and `x_block_xml_subjects_allowed`; with `-db` the
//!   block's own reported subjects, as for outfmt 5) and the taxid and taxonomy database ones of
//!   the two formats, which each block's call makes for the taxids of the subjects it reports
//!   (a taxid that does not decode, a lookup of the taxonomy database that is refused), before
//!   its own first byte (decision X-98-1). The taxonomy database's messages on standard error are written at the first `Hit`
//!   that needs them (`TaxdbNotes`): the run's `TaxdbRun` (the database opened once, the (volume,
//!   taxid) lookups already made) lives on the `-db` database, so a block writes the messages
//!   that no block before it wrote, at the `Hit` that first needs them, which is the place in
//!   the search of all queries.
//!   Outfmt 13 and 14 write the n-th report to the side file `<base>_<n>.json` / `.xml` next to `-out`
//!   (`FsSideFiles`) and, in the epilog, the master file on `-out` that lists files `1..=written`.
//!   The side files and the master are made by the same `Xml2Document` as outfmt 15 and 16, and the
//!   only state of it that outlives a report (the number `written`, which numbers the next side file
//!   and ends the master's list, `started`, and the held report of a `-subject` run) is in `Xml2Carry`;
//!   `FsSideFiles` keeps nothing between calls (`create(n)` truncates `<base>_<n>.ext`, `listed(n)`
//!   drops the directory, both from `-out`, which is the run's). So the blocks' side files are those of
//!   the search of all queries, numbered over the run (a held `-subject` report is written as the next
//!   number when the next report arrives, in the next block), and the last block's epilog writes the
//!   same master. The refusals before the first byte are those of outfmt 15 and 16 (the report bytes
//!   are the same); the names of the side files depend on `-out` only, not on the hits. The failures
//!   are the same in both searches because the reports are written one after the other in query order
//!   and a report's write is the only place that opens or writes a side file: a side file n that cannot
//!   be opened stops the run at report n ("Command line argument error: Cannot open output file",
//!   status 1), and a write error on it ("BLAST failed to write output", status 6, DECISIONS 35), with
//!   side files `1..n-1` written and the master empty (it is written in the epilog only); nothing else
//!   reaches standard error between the reports (the taxonomy database's messages come at the `Hit` that
//!   needs them, in query order; a query's warnings before its report). The input files (queries,
//!   subjects, lists) are read before the first block, so a side file that has the name of one of
//!   them does not change what a later block reads.
//! - outfmt 11 (the BLAST archive): NCBI writes one
//!   `Blast4-archive` per query batch, straight after the batch's search (`blastp_app.cpp`), and
//!   no prolog or epilog. A batch's document is made from the batch's own data: its queries'
//!   Bioseqs, the Seq-aligns of its final hit lists (as outfmt 8), the SEG masks of its queries,
//!   the blocks and search space of its first query, the `-subject` Bioseqs or the `-db` name
//!   (fixed inputs), the request's options (fixed inputs) and, as options of the request, the
//!   `EffectiveSearchSpace` of the batch. Blocks are whole batches (above) and the batches in a
//!   block are those of the whole input, so every document the block search writes is the one the
//!   search of all queries writes. The run-level state is the `ArchiveHandle`, one per run and
//!   shared by the blocks (`ResolvedBlastpArgs::archive` is an `Arc`): it carries (1) the
//!   `EffectiveSearchSpace` of the last searched batch, which an unsearched batch (every query
//!   invalid) repeats and which is absent before the first searched one, and (2) the messages
//!   saved since the last archive (the diagnostics stream is a `DiagTee`; each batch's reader
//!   messages are written, so saved, just before the batch's document, and the messages an option
//!   handler or the subject reader wrote before the first batch go to the first document). Both
//!   are updated by a document in the order the documents are written, which is the order of the
//!   blocks, so a block sees what the search of all queries has at that batch. The refusals
//!   that depend on the hits are those of outfmt 8 (with `-db` the definition lines of the
//!   block's reported subjects, made by the block's call: the archive reads the same Seq-ids). A string with a
//!   byte that the archive's stream replaces is written with NCBI's posts where its document is
//!   written (`write_archive`), in a block as in the search of all queries. The errors that NCBI
//!   turns into an error archive (`run`) come after the documents of the batches before, from the
//!   same handle. In a call of several outputs, hit records or an observer the plan is refused for
//!   11 as for 15 and 16: the handle's muting and messages with several formats were argued for
//!   the CLI's shape.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-698
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:360-368,2232-2246
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:725-744
//!
//! The block search also takes a
//! `run_local` call with several outputs, the hit records or an observer (ABI v2 of the Web build
//! asks for outfmt 0, 6 and 7, the records and the byte ranges of each HSP in each output), when
//! every output of several is a writer of the caller, no `-db` is searched and an observer comes
//! with the records. Each block's call writes all the outputs, in the order asked:
//! - each output's bytes are those of the one-output case above: what is not per query (the prolog,
//!   the epilog, the counts of outfmt 7 and 5) is set per block for every output alike
//!   (`BlastpReports`), each output's writer writes only to its own sink, and with several outputs
//!   the sinks are the caller's writers, unbuffered. Several outputs need writers: the search of
//!   all queries writes each output's whole report in turn, so two outputs on standard output or to
//!   one file (one handle, `KeptFile`) would get each block's formats in turn, and a file that
//!   cannot be created would stop the run after the first block's part of the outputs before it
//!   (`x_query_block_plan`); one output may also be standard output or a file, as above. The checks of the refusals that depend on the hits are made for every kind of report
//!   among the outputs before the first block. The warnings go with the first
//!   output, query by query, in every block.
//! - the final list of all queries is the blocks' lists one after the other: it is ordered by query,
//!   then by subject, then by HSP (`hsp.rs`'s final sort), and a query's list does not depend on the
//!   other queries (above). A record's `q_idx` is its block's first query plus its index in the
//!   block; `s_idx` and the subject's length come from the call's one subject set (`-subject` only:
//!   with `-db` they would rank the subjects that the call's lists name); no other field holds a
//!   value of the whole search. The block search hands the records of all blocks to the caller's
//!   sink once, after the last block, as the search of all queries hands its one list once (before
//!   its reports; no caller reads the records before the reports).
//! - an observer event's index is that of the HSP in the final list: the block's index plus the
//!   number of HSPs of the blocks before (`XOffsetObserver`, counted from the block's records, which is
//!   why an observer needs them); its position is read by the caller from its own writer, whose bytes
//!   are those of the search of all queries. Each format's events come in the same order as in the
//!   search of all queries; between formats they alternate block by block, and an observer reads
//!   each format's events apart (the ABI orders the events within a stream only).
//! - the values of the description table (`FormatObserver::subject_scores`) read one query's HSPs, its
//!   length and the call's one subject set: the blocks' lists one after the other are those of the
//!   search of all queries, and go to the observer once, after the records.
//! - psiblast's PHI-BLAST call (`-phi_pattern`) searches each query batch alone, and a block holds
//!   whole batches: a batch's pattern positions (`FormatObserver::phi_pattern_positions`) come from
//!   its block's call, with the query's number in the run, and the occurrence of each record
//!   (`FormatObserver::phi_occurrences`) goes to the observer once, before the records.
//!
//! An outfmt 13 to 16 output does not take blocks in such a call: the
//! document's run-level frame and `Xml2Carry` were argued and checked for a call of one output
//! (the CLI's shape) only, so `x_query_block_plan` refuses the plan when the call has several
//! outputs, hit records or an observer; the search of all queries runs (Owner-delegated 2026-10-22).
//!
//! The search of all queries, which writes the reports that the block search does not take (outfmt
//! 10, 18 and 20, custom tabular fields that read more of `-db`'s definition lines, `-query_loc`,
//! several outputs with `-db`, a run that a check before the first block leaves to it), runs its
//! preliminary stage in the same blocks of whole batches (`blast_engine.rs` `x_prelim_block_plan`
//! and the block loop of `run_preliminary`, `blast_engine/prelim_run.rs`, item SC8b-2; blastp
//! only): each block is a call of the preliminary stage only (`PrelimOnly::Block`) with its own
//! lookup table, diagonal table and scratch, freed when it returns, and its compact hit lists move
//! to their queries among all queries (`query_split::rebase_hit_list`: only the query's index
//! moves, the HSPs' query coordinates are relative to their context). The argument above is the
//! preliminary stage's: a query's preliminary hit list is the same in a block as in the search of
//! all queries, whatever report follows. The redo, the traceback and the reports then run once over
//! all queries, with the contexts, search spaces, cutoffs and batches of all queries, as after one
//! table (the contexts without a table, `x_blocks_contexts`, are each builder's), so no report
//! byte, report order or error order depends on the blocks: nothing is written before the hit lists
//! are joined, the set-up's checks and refusals come before the first block, and a sequence file
//! that a block cannot read is the error of the search of all queries (`preliminary_search_error`).
//! The plan is made by the search of all queries only (`BlastpReports::x_plan_blocks`), never again
//! inside a block (whose words would close it on a smaller most).
//!
//! rpsblast (always `-db`) takes the block search for the same reports, and what is said above of
//! the reports, the refusals and the state that the blocks hand on holds for it. What differs:
//! - A block builds no table of its queries: the scan reads the lookup table of each profile volume
//!   (`blast_engine.rs` `x_block_table`). So no block closes on its words and none is built ahead.
//! - Each query is searched against each volume alone (`rps_search::engine`). What a query's report
//!   takes from other queries, it takes from those of its query batch: the gapped K of the footer
//!   (`batch_gapped_k`), the effective lengths that the first valid query's search moved
//!   (`MovedLengths`), the first query's length and the batch's Karlin block. A block holds whole
//!   batches.
//! - A block's queries are searched against every volume and their lists merged (`merge_volume`,
//!   query by query) before the next block's search, as NCBI does it for each batch.
//! - A batch that fails, or that LOSAT refuses, in its search or in the merge of the volumes ends the
//!   run after the reports of the batches before (`rps_hooks::batch_report_error`,
//!   `ErrorAfterBatchReports`), as a batch of blastp's does. A volume's file that cannot be opened
//!   ends the first block: every block opens the same files.
//! - From block to block the database keeps what the searches have checked of the volumes
//!   (`RpsRunState`). Each block opens and maps the volumes' files again and has its own worker
//!   scratch (`RpsWorkers`).
//! - A block closes at the first batch end at or past four query batches of letters for each thread
//!   (`blast_engine.rs` `x_block_letters`), the size of rpstblastn's windows (`rpstblastn::search`).
//!   The threads share out the queries of a block, not the subjects as in blastp, so they wait for
//!   the last query at each block's end: with 50,000 letters, five batches, many threads would wait
//!   often. The memory for hit lists and reports is then that of the block searched and of the block
//!   before, whose reports are written meanwhile (`blast_engine/x_block_overlap.rs`), whatever the
//!   number of queries.
//! - The search of all queries, for the reports and options that the block search does not take, has
//!   no blocks in rpsblast.
//!
//! `LOSAT_X_BPQBLOCK` is a value switch of the strict set (`utils/xswitch.rs`): a positive number
//! of query letters (the block closes at the first batch end at or past it; also before a batch
//! whose words would take the block's words past its most, `blast_engine.rs` `x_word_blocks`).
//! When it is not set or is not a positive number, the block is 50,000 letters in blastp and four
//! query batches for each thread in rpsblast. `0` turns both block paths off (the block search and
//! the preliminary stage in blocks).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-295
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1430,2235
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:562-572
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1559-1575
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:859-860
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:167-173
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:831-840
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-284
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:384-405
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-56
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:234

use std::io::{self, BufWriter, Write};
use std::ops::Range;

use super::blast_engine::x_hand_over::XWritten;
use super::encoding::EncodedProtein;
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::{
    x_bpclut_on, x_bplkpflat_mode, x_pool_builds, XFlatArgs, XFlatSpare, XLkpFlat, XSegmentPool,
};
use crate::algorithm::tblastx::lookup::{QueryContext, XAaSpares};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::api::local_blast::{FormatObserver, HspIndex, OutputSink, PhiOccurrence};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::RangedBatch;
use crate::config::ScoringMatrix;
use crate::report::subject_scores::SubjectScores;
use crate::utils::threading::SearchPool;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use {
    crate::algorithm::tblastx::lookup::compressed::x_clut_direct::XExtraTasks,
    crate::algorithm::tblastx::lookup::XBlosum62LookupQuery, crate::stats::KarlinParams,
    std::sync::OnceLock,
};

// No NCBI counterpart: reads the LOSAT_X_BPQBLOCK switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the number of query letters of a block of blastp's, or `None`
/// (off). A strict-set value switch: the positive integer given, else 50,000; `None` for `0`.
/// `blast_engine.rs` `x_block_letters` asks for the search's own number.
pub(crate) fn x_bp_qblock() -> Option<usize> {
    x_qblock_or(50_000)
}

// No NCBI counterpart: reads the LOSAT_X_BPQBLOCK switch once; it does not change any value NCBI
// computes.
/// `x_bp_qblock` with `builtin` letters where the variable gives no number.
pub(crate) fn x_qblock_or(builtin: usize) -> Option<usize> {
    use std::sync::OnceLock;
    // 0: no number given (a number given is 1 or more).
    static GIVEN: OnceLock<Option<usize>> = OnceLock::new();
    GIVEN
        .get_or_init(|| crate::utils::xswitch::value("LOSAT_X_BPQBLOCK", 1..=usize::MAX, 0))
        .map(|given| if given == 0 { builtin } else { given })
}

// No NCBI counterpart: the reports the block search writes; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): which report the block search writes, which the driver's checks
/// before the first block depend on.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum XBlockReport {
    /// Outfmt 6 and 7.
    Tabular,
    /// Outfmt 0.
    Pairwise,
    /// Outfmt 8, 9, 11 and 12.
    Seqalign,
    /// Outfmt 5.
    Xml,
    /// Outfmt 13 to 16. The framing state (the count of reports, which
    /// numbers the side files of 13 and 14) moves from block to block (`Xml2Carry`).
    Xml2,
}

impl XBlockReport {
    /// Whether the report is a BLAST XML document of outfmt 5, 15 or 16, whose names the writer
    /// refuses before its first byte.
    pub(crate) fn is_xml(self) -> bool {
        matches!(self, XBlockReport::Xml | XBlockReport::Xml2)
    }
}

// No NCBI counterpart: records which side the block search took; it does not change any value NCBI
// computes.
/// `LOSAT_X_REACH`: the search took the block search (`own`) or the search of all queries, while
/// LOSAT_X_BPQBLOCK is on.
pub(crate) fn x_reach_block_search(own: bool) {
    if x_bp_qblock().is_some() {
        crate::utils::xreach::x_reach!("LOSAT_X_BPQBLOCK", own);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:725-733
// The refusals of the XML report (`write_blastp_xml`) come before its first byte; a block would
// make them after the bytes of the blocks before. These are the writer's own checks, made for the
// whole run before the first block (`names::xml_query_title`, `names::xml_subject_names`: a title
// NCBI crashes on, `names::Refusal`); when one fails the search of all queries runs and refuses
// where it does today. Every other text reaches NCBI's stream, which writes it or fails at its own
// level (`report::serial::xml`), the same in a block.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): whether no query's definition line is refused by the XML report.
pub(crate) fn x_block_xml_run_allowed(queries: &[FastaRecord], pool: &SearchPool<'_>) -> bool {
    use crate::report::blast_xml::names;
    x_all_in_groups(queries.len(), pool, |range| {
        queries[range]
            .iter()
            .all(|record| names::xml_query_title(&record.title, true).is_ok())
    })
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): whether no `-subject` record's names are refused by the XML
/// report (`names::xml_subject_names`; the report refuses only a subject with hits, so this is
/// conservative).
pub(crate) fn x_block_xml_subjects_allowed(
    subjects: &[FastaRecord],
    pool: &SearchPool<'_>,
) -> bool {
    x_all_in_groups(subjects.len(), pool, |range| {
        subjects[range].iter().all(|record| {
            crate::report::blast_xml::names::xml_subject_names(
                record.local_id.as_bytes(),
                &record.title,
                true,
            )
            .is_ok()
        })
    })
}

// No NCBI counterpart: runs a check over groups of consecutive records, on the pool's threads
// when it has more than one; the outcome is whether all pass.
fn x_all_in_groups(
    count: usize,
    pool: &SearchPool<'_>,
    allowed: impl Fn(Range<usize>) -> bool + Sync,
) -> bool {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if pool.enabled() && pool.threads() > 1 {
        use rayon::prelude::*;
        let group = count.div_ceil(pool.threads()).max(1);
        return pool.install(|| {
            (0..count)
                .into_par_iter()
                .step_by(group)
                .all(|start| allowed(start..(start + group).min(count)))
        });
    }
    let _ = pool;
    allowed(0..count)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
// Every format prints from the final result set of its call; a block's call numbers the HSPs of
// its own list from 0. No NCBI counterpart for the offset: it maps a block's numbers to those of
// the list of all queries, the blocks' lists one after the other.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the caller's observer for one block, whose HSP indices are
/// those of the block's list plus `base`, the number of HSPs of the blocks before. The events that
/// it leaves out never come from a block's call: those of a database, of a PSSM query and of
/// subjects that the scope finds as queries, whose searches take no blocks (`blast_engine.rs`
/// `x_query_block_plan`), and those of psiblast's rounds, whose driver runs before that plan
/// (`psi_round::search_rounds`).
pub(crate) struct XOffsetObserver<'a> {
    pub(crate) inner: &'a mut (dyn FormatObserver + Send),
    pub(crate) base: HspIndex,
    /// The block's first query among the call's queries (a record's `q_idx` is this plus its
    /// index in the block).
    pub(crate) first_query: usize,
    /// Where the blocks' values of the whole hit list go, for one call after the last block.
    pub(crate) list_values: &'a mut XListValues,
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): what the blocks' calls tell the observer of the whole hit list
/// (`ReportOutputs::hits`), gathered with the blocks' hit records and handed over with them, once,
/// as the search of all queries does (`blast_engine.rs` `x_hand_block_records`).
#[derive(Default)]
pub(crate) struct XListValues {
    /// `FormatObserver::subject_scores`; `None`: the caller's observer reads none.
    pub(crate) subject_scores: Option<Vec<SubjectScores>>,
    /// `FormatObserver::phi_occurrences`, one for each hit record; `None`: no PHI-BLAST call.
    pub(crate) phi_occurrences: Option<Vec<PhiOccurrence>>,
}

impl FormatObserver for XOffsetObserver<'_> {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        self.inner.hsp_begin(format, self.base + hsp);
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        self.inner.hsp_end(format, self.base + hsp);
    }

    fn subject_begin(&mut self, format: usize, first_hsp: HspIndex) {
        self.inner.subject_begin(format, self.base + first_hsp);
    }

    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        self.inner.subject_end(format, self.base + first_hsp);
    }

    fn query_stats(&mut self, q_idx: usize, stats: crate::report::blast_xml::XmlStats) {
        self.inner.query_stats(self.first_query + q_idx, stats);
    }

    fn search_messages(
        &mut self,
        q_idx: usize,
        messages: Vec<crate::report::query_warnings::SearchMessage>,
    ) {
        self.inner
            .search_messages(self.first_query + q_idx, messages);
    }

    fn queries_begin(&mut self) {
        self.inner.queries_begin();
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.inner.batch_extensions(extensions);
    }

    fn wants_subject_scores(&self) -> bool {
        self.list_values.subject_scores.is_some()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        if let Some(all) = self.list_values.subject_scores.as_mut() {
            all.extend(scores.into_iter().map(|mut scores| {
                scores.q_idx += self.first_query as u32;
                scores
            }));
        }
    }

    fn phi_pattern_positions(&mut self, query: usize, positions: Vec<u64>) {
        self.inner
            .phi_pattern_positions(self.first_query + query, positions);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        let all = self.list_values.phi_occurrences.get_or_insert_default();
        // A block searched again (`x_search_block_again`) gives its occurrences anew: an HSP's
        // index in the list of all queries is that of its occurrence.
        all.truncate(self.base);
        all.extend(occurrences.into_iter().map(|mut occurrence| {
            occurrence.query += self.first_query as u32;
            occurrence
        }));
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-287
// NCBI searches and reports one batch at a time; a block is one or more whole batches.
/// The blocks of searched queries: consecutive batches (`batches`, of the whole input), each
/// block closed at the first batch end where its letters (`lengths` of the searched queries)
/// reach `block_letters`. With `words` (the words of each batch's compressed table, one per
/// batch, and the most a block may hold: `blast_engine.rs` `x_word_blocks`), a block is also
/// closed before a batch whose words would take the block's past the most; a batch is never
/// split, so a block holds at least one. `None` when a batch has no searched query, the batches
/// do not cover the searched queries in order, or `words` does not have one count per batch.
pub(crate) fn x_query_blocks(
    batches: &[RangedBatch],
    lengths: &[usize],
    block_letters: usize,
    words: Option<(&[u64], u64)>,
) -> Option<Vec<Range<usize>>> {
    if words.is_some_and(|(batch_words, _)| batch_words.len() != batches.len()) {
        return None;
    }
    let mut blocks = Vec::new();
    let mut start = 0usize;
    let mut end = 0usize;
    let mut letters = 0usize;
    let mut block_words = 0u64;
    for (index, batch) in batches.iter().enumerate() {
        if batch.searched.is_empty() || batch.searched.start != end {
            return None;
        }
        if let Some((batch_words, most)) = words {
            let added = batch_words[index];
            if start < end && block_words.saturating_add(added) > most {
                blocks.push(start..end);
                start = end;
                letters = 0;
                block_words = 0;
            }
            block_words = block_words.saturating_add(added);
        }
        end = batch.searched.end;
        letters += lengths.get(batch.searched.clone())?.iter().sum::<usize>();
        if letters >= block_letters {
            blocks.push(start..end);
            start = end;
            letters = 0;
            block_words = 0;
        }
    }
    if end != lengths.len() {
        return None;
    }
    if start < end {
        blocks.push(start..end);
    }
    Some(blocks)
}

/// The output of the block search: the one sink of the format, opened once for all blocks. A
/// library `File` sink is its run's file (`OutputSink::Kept`, `api::local_blast::KeptFile`),
/// created at its first write or flush: the prolog before the search or the first block's report.
pub(crate) enum XBlockSink<'a> {
    Stdout(BufWriter<io::Stdout>, &'a XWritten),
    Writer(&'a mut (dyn Write + Send), &'a XWritten),
    /// The command line's report stream, which every block's output writes as NCBI's
    /// (`OutputSink::Report`: its regions and flushes).
    Report(&'a mut crate::report::ostream::ReportStream),
    /// The `-out` file of `run_to_file`, written as the command line's (`OutputSink::Out`).
    Out(&'a mut crate::api::local_blast::OutFile),
}

impl<'a> XBlockSink<'a> {
    // No NCBI counterpart: the destination of `OutputSink::open`, kept open across the blocks.
    /// `written` journals what the blocks write where the sink has no report stream.
    pub(super) fn new(sink: &'a mut OutputSink<'_>, written: &'a XWritten) -> Self {
        match sink {
            OutputSink::Stdout => Self::Stdout(BufWriter::new(io::stdout()), written),
            OutputSink::Writer(writer) | OutputSink::Files(writer, _) => {
                Self::Writer(&mut **writer, written)
            }
            OutputSink::Out(out) => Self::Out(out),
            OutputSink::Report(stream) => Self::Report(stream),
            OutputSink::Kept(kept) => Self::Writer(&mut **kept, written),
            // The block search runs inside its run (`ReportOutputs::run_records`), which gives it
            // every `File` sink as `Kept`.
            OutputSink::File(_) => unreachable!("a run sees a File sink as Kept (run_records)"),
        }
    }

    /// The sink of one block's output of a format (`side`: the caller's receiver of the side
    /// files of outfmt 13 and 14).
    pub(crate) fn block_sink(
        &mut self,
        side: Option<&crate::report::blast_xml2::SideFileSink>,
    ) -> OutputSink<'_> {
        match (self, side) {
            (Self::Report(stream), _) => OutputSink::Report(stream),
            (Self::Out(out), _) => OutputSink::Out(out),
            (output, Some(side)) => OutputSink::Files(output, side.clone()),
            (output, None) => OutputSink::Writer(output),
        }
    }

    fn writer(&mut self) -> (&mut dyn Write, Option<&'a XWritten>) {
        match self {
            Self::Stdout(stdout, written) => (stdout, Some(*written)),
            Self::Writer(writer, written) => (&mut **writer, Some(*written)),
            Self::Report(stream) => (&mut **stream, None),
            Self::Out(out) => (&mut **out, None),
        }
    }
}

impl Write for XBlockSink<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self.writer() {
            (writer, Some(written)) => written.over(writer, |writer| writer.write(buf)),
            (writer, None) => writer.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self.writer() {
            (writer, Some(written)) => written.over(writer, |writer| writer.flush()),
            (writer, None) => writer.flush(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1426
// NCBI reads each subject again for each query batch; what is held here of a subject is a function
// of its record only, so one value serves every block. Reuse only.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): what the blocks share of the subject set (attached to the search's
/// pool, `SearchPool::x_with_ext`): the set's tabular IDs and the SEG-masked ranges of
/// its coded letters (`coded_subjects::FastaSubjects::encoded`); and the vectors of the last
/// block's flat lookup table, for the next block's build (LOSAT_X_BPLKPFLAT, `x_bp_lookup_spare`),
/// and those of exact blastp's tables built ahead (LOSAT_X_BPLKPAHEAD, `x_bp_aa_spares`) or by the
/// next block (LOSAT_X_BPLKREUSE, `x_bp_aa_block_spare`).
pub(crate) struct XBlockSubjects {
    /// The address and count of the set's records.
    records: (usize, usize),
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the records' tabular IDs (`None` for `-db`).
    x_meta: Option<super::blast_engine::x_subject_meta::XSubjectMeta>,
    /// The address and count of the records' coded letters.
    encoded: (usize, usize),
    x_lookup_spare: XFlatSpare,
    /// Item SC2d-2: the record buffers kept from one flat build to the next (`x_bp_segments`), and
    /// the lender of `x_lookup_spare`'s hits (`XSegmentPool::dead`, `XDeadHits`): beside the spare,
    /// dropped with it.
    x_segments: XSegmentPool,
    /// EXPERIMENT (LOSAT_X_BPLKPAHEAD): the vectors and neighbour lists of exact blastp's tables
    /// built ahead of their blocks (`x_bp_aa_spares`); EXPERIMENT (LOSAT_X_BPLKREUSE): or the
    /// vectors of the last block's table, for the next block's own build (`x_bp_aa_block_spare`).
    x_aa_spares: XAaSpares,
    /// Each block's queries (`x_key`: the address and count of its records) and words
    /// (`blast_engine.rs` `x_word_blocks`), for its table's build (`x_block_appends`).
    x_block_words: Vec<((usize, usize), u64)>,
    /// The SEG-masked subject ranges of the redo of `encoded`, kept from block to block
    /// (`x_block_seg_store`).
    x_seg_store: std::sync::Arc<super::kappa::XSharedSubjectRanges>,
}

impl XBlockSubjects {
    // No NCBI counterpart: LOSAT's own store between blocks.
    /// The shared values of the subjects `records`, whose coded letters are `encoded`.
    pub(crate) fn new(records: &[FastaRecord], encoded: &[EncodedProtein]) -> Self {
        assert_eq!(records.len(), encoded.len());
        Self {
            records: (records.as_ptr() as usize, records.len()),
            x_meta: super::blast_engine::x_subject_meta::XSubjectMeta::x_for_block_search(records),
            encoded: (encoded.as_ptr() as usize, encoded.len()),
            x_lookup_spare: XFlatSpare::default(),
            x_segments: XSegmentPool::default(),
            x_aa_spares: XAaSpares::default(),
            x_block_words: Vec::new(),
            x_seg_store: std::sync::Arc::new(super::kappa::XSharedSubjectRanges::new()),
        }
    }

    // No NCBI counterpart: the reserve of the builds (`x_block_appends`); it changes no value NCBI
    // computes.
    /// Keeps each block's words: `blocks` gives the block's queries (a slice of the searched
    /// records, as the block search passes them) and its words.
    pub(crate) fn x_set_block_words<'r>(
        &mut self,
        blocks: impl Iterator<Item = (&'r [FastaRecord], u64)>,
    ) {
        self.x_block_words = blocks
            .map(|(queries, words)| ((queries.as_ptr() as usize, queries.len()), words))
            .collect();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1635-1636
// NCBI masks a subject range in each batch that reaches it. Reuse of an identical result only: an
// entry is a function of its key where the key names the same subject in every block.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the store of SEG-masked subject ranges that the blocks' redos
/// share (`x_redo_par.rs` `x_redo`, which empties it after a block as LOSAT_X_BPSEGWIN empties it
/// after a window), where the redo's `subjects` are the set's coded subjects, which every block
/// reads (`XBlockSubjects` holds their address and count); `None` outside the block search and for
/// other subjects. The store's key names a subject by its index in the redo's subjects (`kappa.rs`
/// `BlastpKappaSubjectRangeCache`), the same subject in every block only there: a `-db` search's
/// redo names a subject by its rank among the block's listed subjects (`x_redo_subjects.rs`),
/// another subject in another block, so each block of a `-db` search keeps its own store, as the
/// search of all queries.
pub(crate) fn x_block_seg_store(
    pool: &SearchPool<'_>,
    subjects: super::x_redo_subjects::XRedoSubjects<'_>,
) -> Option<std::sync::Arc<super::kappa::XSharedSubjectRanges>> {
    let super::x_redo_subjects::XRedoSubjects::Encoded(encoded) = subjects else {
        return None;
    };
    pool.x_ext::<XBlockSubjects>()
        .filter(|block| block.encoded == (encoded.as_ptr() as usize, encoded.len()))
        .map(|block| block.x_seg_store.clone())
}

// No NCBI counterpart: the reserve of a build (`x_clut_direct.rs` `x_try_build_flat_reserving`); it
// changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the words of the block whose queries are `query_records` (the
/// same slice), the most appends of its compressed table's build (a table of a block holds at most
/// the words its batches' offsets add, `CompressedWordCount`), or the most overflow entries of its
/// standard table (`XWideWordCount`; LOSAT_X_BPLKPAHEAD's room for either,
/// `blast_engine/x_lookup_ahead.rs` `x_room_of`); 0 outside the block search or for a slice that is
/// no block's.
pub(crate) fn x_block_appends(pool: &SearchPool<'_>, query_records: &[FastaRecord]) -> usize {
    let key = (query_records.as_ptr() as usize, query_records.len());
    pool.x_ext::<XBlockSubjects>()
        .and_then(|subjects| {
            subjects
                .x_block_words
                .iter()
                .find(|(block, _)| *block == key)
        })
        .map_or(0, |&(_, words)| {
            usize::try_from(words).unwrap_or(usize::MAX)
        })
}

// No NCBI counterpart: reads back the IDs attached by the block search (reuse only).
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the subjects' tabular IDs attached to `pool`
/// (`blast_engine/x_subject_meta.rs`), when they are those of `records`
/// (the same slice).
pub(crate) fn x_block_subject_meta<'p>(
    pool: &SearchPool<'p>,
    records: &[FastaRecord],
) -> Option<&'p super::blast_engine::x_subject_meta::XSubjectMeta> {
    pool.x_ext::<XBlockSubjects>()
        .filter(|subjects| subjects.records == (records.as_ptr() as usize, records.len()))
        .and_then(|subjects| subjects.x_meta.as_ref())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2803 (the contexts' Karlin
// blocks, `x_prepare_blosum62_lookup_query_in_pool`)
/// EXPERIMENT (LOSAT_X_BPQBLOCK): `prepare_blosum62_lookup_query_for_word_size(query_frames,
/// word_size, false)`, with the contexts' Karlin blocks computed on `pool`'s threads when the switch
/// is set and the pool has more than one thread (the same values).
pub(crate) fn x_bp_lookup_query(
    query_frames: &[Vec<QueryFrame>],
    word_size: usize,
    pool: &SearchPool<'_>,
) -> (Vec<u8>, Vec<(i32, i32)>, Vec<QueryContext>) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if x_bp_qblock().is_some() && pool.enabled() && pool.threads() > 1 {
        return crate::algorithm::tblastx::lookup::x_prepare_blosum62_lookup_query_in_pool(
            query_frames,
            word_size,
            false,
            pool,
        );
    }
    let _ = pool;
    crate::algorithm::tblastx::lookup::prepare_blosum62_lookup_query_for_word_size(
        query_frames,
        word_size,
        false,
    )
}

// No NCBI counterpart: where LOSAT_X_BPLKPFLAT acts; it reads switches and changes no value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPLKPFLAT): the switch's mode (`x_bplkpflat_mode`) where `pool` builds
/// blastp-fast's flat table (`LOSAT_X_BPCLUT`, and `x_pool_builds`: a pool
/// of more than one thread, `lookup/x_clut_par.rs`), else `Off`.
fn x_lkpflat_mode_for_pool(pool: &SearchPool<'_>) -> XLkpFlat {
    if x_bpclut_on() && x_pool_builds(pool) {
        x_bplkpflat_mode()
    } else {
        XLkpFlat::Off
    }
}

// No NCBI counterpart: buffer reuse between the blocks' lookup tables (`XFlatSpare`).
/// EXPERIMENT (LOSAT_X_BPLKPFLAT): the block search's spare vectors of the flat tables
/// (`XBlockSubjects`), where the switch acts: the search of a block gives its table's vectors back
/// here, and the next block's build takes them.
pub(crate) fn x_bp_lookup_spare<'p>(pool: &SearchPool<'p>) -> Option<&'p XFlatSpare> {
    if x_lkpflat_mode_for_pool(pool) == XLkpFlat::Off {
        return None;
    }
    pool.x_ext::<XBlockSubjects>()
        .map(|subjects| &subjects.x_lookup_spare)
}

// No NCBI counterpart: buffer reuse between the blocks' flat builds (`XSegmentPool`).
/// Item SC2d-2: the block search's kept buffers, where its flat tables take spare
/// vectors (`x_bp_lookup_spare`): each build takes them and keeps its own when within
/// `X_MAPPED_BYTES`.
pub(crate) fn x_bp_segments<'p>(pool: &SearchPool<'p>) -> Option<&'p XSegmentPool> {
    x_bp_lookup_spare(pool)?;
    pool.x_ext::<XBlockSubjects>()
        .map(|subjects| &subjects.x_segments)
}

// No NCBI counterpart: where LOSAT_X_BPLKPAHEAD acts for exact blastp, and buffer reuse between its
// tables (`XAaSpares`); it reads switches and changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): the block search's spares of exact blastp's tables
/// (`XAaSpares`), where the switch builds them ahead of their blocks
/// (`blast_engine/x_lookup_ahead.rs`): the switch is on, the table is built in place
/// (`XAaSpares::x_applies`), and the pool has more than one thread (`x_pool_builds`).
pub(crate) fn x_bp_aa_spares<'p>(pool: &SearchPool<'p>) -> Option<&'p XAaSpares> {
    use super::blast_engine::x_lookup_ahead::x_bp_lkp_ahead;
    if !x_bp_lkp_ahead() || !XAaSpares::x_applies() || !x_pool_builds(pool) {
        return None;
    }
    pool.x_ext::<XBlockSubjects>()
        .map(|subjects| &subjects.x_aa_spares)
}

// No NCBI counterpart: reads the LOSAT_X_BPLKREUSE switch once; it changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPLKREUSE): a strict-set switch, on unless it is `0`.
pub(crate) fn x_bp_lkreuse() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPLKREUSE"))
}

// No NCBI counterpart: where LOSAT_X_BPLKREUSE acts, and buffer reuse between exact blastp's
// tables (`XAaSpares`); it reads switches and changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPLKREUSE): the block search's spares of exact blastp's tables where the
/// blocks build their own tables (no build ahead, `x_bp_aa_spares` is `None`: one thread, or
/// `LOSAT_X_BPLKPAHEAD=0`) and the table is built in place (`XAaSpares::x_applies`): each block's
/// search gives its table's vectors back here and the next block's build takes them
/// (`XAaSpares::x_build_on_block_spare`), so the block search allocates and frees one table, not
/// one per block.
pub(crate) fn x_bp_aa_block_spare<'p>(pool: &SearchPool<'p>) -> Option<&'p XAaSpares> {
    if !x_bp_lkreuse() || !XAaSpares::x_applies() || x_bp_aa_spares(pool).is_some() {
        return None;
    }
    pool.x_ext::<XBlockSubjects>()
        .map(|subjects| &subjects.x_aa_spares)
}

/// EXPERIMENT (LOSAT_X_BPLKPFLAT): which build of a block search the lookup query
/// is for, which decides the spare vectors the pool's build of the flat table takes (`XLookupFlat`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum XLookupFor {
    /// A block's (or a search's) own build or its post-prelim build ahead: the block spare.
    Search,
    /// A query chunk of a split batch (`x_query_chunk`): no spare vectors (the kept segments, as
    /// every build).
    QueryChunk,
}

/// EXPERIMENT (LOSAT_X_BPLKPFLAT): the lookup query of blastp-fast's compressed table and what the
/// pool's build of its flat table gets with the switch (`lookup/x_clut_direct.rs`, `x_clut_par.rs`):
/// the block search's spare vectors, and for BLOSUM62 with `LOSAT_X_BPQBLOCK` the contexts' Karlin
/// blocks as extra tasks of the build's appends pass, in place of their own pass on the pool
/// (`x_bp_lookup_query`).
pub(crate) struct XLookupFlat<'a> {
    mode: XLkpFlat,
    spare: Option<&'a XFlatSpare>,
    /// Item SC2d-2: the block search's kept record buffers (`x_bp_segments`).
    segments: Option<&'a XSegmentPool>,
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    karlin: Option<XKarlinTasks<'a>>,
}

impl<'a> XLookupFlat<'a> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2803 (the contexts'
    // Karlin blocks, `x_bp_lookup_query`)
    /// The values of `x_bp_lookup_query(query_frames, word_size, pool)` for BLOSUM62, and of
    /// `prepare_matrix_lookup_query_for_word_size` (the contexts' Karlin blocks on `pool` where it
    /// has more than one thread) for another search matrix `matrix` (item SC2b). For BLOSUM62, where
    /// the switch acts with `LOSAT_X_BPQBLOCK`, the contexts come without their Karlin blocks, which
    /// `finish` sets after the build (`XKarlinTasks`); another matrix's come with theirs, before the
    /// build (no extra tasks). The spare vectors are the same for every matrix (item SC2d-2): a query
    /// chunk of a split batch (`XLookupFor::QueryChunk`, a search that ends after its preliminary
    /// stage, inside its block's search, and drops its table there, or gives its vectors to the next
    /// block's build where it is the block's last table, `XAheadBlock::x_last_table`) takes none.
    /// Every build takes the block search's kept segments (`x_bp_segments`).
    pub(crate) fn lookup_query<'p: 'a>(
        query_frames: &'a [Vec<QueryFrame>],
        word_size: usize,
        matrix: ScoringMatrix,
        pool: &SearchPool<'p>,
        x_for: XLookupFor,
    ) -> (Self, Vec<u8>, Vec<(i32, i32)>, Vec<QueryContext>) {
        let mode = x_lkpflat_mode_for_pool(pool);
        if x_bplkpflat_mode() != XLkpFlat::Off {
            crate::utils::xreach::x_reach!("LOSAT_X_BPLKPFLAT", mode != XLkpFlat::Off);
        }
        let spare = match x_for {
            XLookupFor::Search => x_bp_lookup_spare(pool),
            XLookupFor::QueryChunk => None,
        };
        // Item SC2d-2: every flat build of the block search takes the kept segments, a query chunk's
        // too (its build is the only one running: the next block's build starts after the block's
        // last preliminary stage, `XAheadBlock::x_last_table`), so no chunk writes fresh pieces
        // while the segments of the build before stay resident.
        let segments = x_bp_segments(pool);
        if matrix != ScoringMatrix::Blosum62 {
            let (query, locations, contexts) =
                crate::algorithm::tblastx::lookup::prepare_matrix_lookup_query_for_word_size(
                    query_frames,
                    word_size,
                    false,
                    matrix,
                    Some(pool),
                );
            let flat = Self {
                mode,
                spare,
                segments,
                #[cfg(all(
                    feature = "parallel",
                    any(not(target_arch = "wasm32"), feature = "wasm-threads")
                ))]
                karlin: None,
            };
            return (flat, query, locations, contexts);
        }
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if mode != XLkpFlat::Off && x_bp_qblock().is_some() {
            let (mut flat, query, locations, contexts) =
                Self::with_karlin_tasks(query_frames, word_size, mode, spare);
            flat.segments = segments;
            return (flat, query, locations, contexts);
        }
        let (query, locations, contexts) = x_bp_lookup_query(query_frames, word_size, pool);
        let flat = Self {
            mode,
            spare,
            segments,
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            karlin: None,
        };
        (flat, query, locations, contexts)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2781
    // NCBI makes the lookup segments (c++/src/algo/blast/core/blast_setup.c:635) before these
    // blocks (BlastSetup_ScoreBlkInit, blast_setup.c:652); the blocks are left to the build's tasks.
    /// The lookup query without the contexts' Karlin blocks, which become the build's extra tasks.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn with_karlin_tasks(
        query_frames: &'a [Vec<QueryFrame>],
        word_size: usize,
        mode: XLkpFlat,
        spare: Option<&'a XFlatSpare>,
    ) -> (Self, Vec<u8>, Vec<(i32, i32)>, Vec<QueryContext>) {
        let lookup_query = XBlosum62LookupQuery::new(false);
        let (query, locations, contexts) = lookup_query.without_karlin(query_frames, word_size);
        let frames: Vec<&QueryFrame> = query_frames.iter().flatten().collect();
        let karlin = XKarlinTasks {
            done: frames.iter().map(|_| OnceLock::new()).collect(),
            frames,
            lookup_query,
        };
        let flat = Self {
            mode,
            spare,
            segments: None,
            karlin: Some(karlin),
        };
        (flat, query, locations, contexts)
    }

    // No NCBI counterpart: flat-build arguments when continuing an already-prepared letter-window
    // after an in-build block cut (`x_lookup_ahead.rs`), where Karlin blocks are already filled.
    pub(crate) fn reuse_args<'p>(pool: &SearchPool<'p>) -> XFlatArgs<'p> {
        let mode = x_lkpflat_mode_for_pool(pool);
        if x_bplkpflat_mode() != XLkpFlat::Off {
            crate::utils::xreach::x_reach!("LOSAT_X_BPLKPFLAT", mode != XLkpFlat::Off);
        }
        XFlatArgs {
            mode,
            spare: x_bp_lookup_spare(pool),
            segments: x_bp_segments(pool),
            extra: None,
            appends: 0,
        }
    }

    // No NCBI counterpart: the arguments of the build (`x_bp_build_compressed_lookup`).
    /// The switch's mode, the spare vectors and the extra tasks, for the build, with `appends`
    /// (`x_block_appends`) for the serial builders' reserve.
    pub(crate) fn build_args(&self, appends: usize) -> XFlatArgs<'_> {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        let extra = self
            .karlin
            .as_ref()
            .map(|karlin| karlin as &dyn XExtraTasks);
        #[cfg(any(
            not(feature = "parallel"),
            all(target_arch = "wasm32", not(feature = "wasm-threads"))
        ))]
        let extra = None;
        XFlatArgs {
            mode: self.mode,
            spare: self.spare,
            segments: self.segments,
            extra,
            appends,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2803
    /// After the build: with Karlin tasks (`lookup_query`), sets the contexts' validity and Karlin
    /// blocks that the build's tasks computed and computes the others here; the tasks do not run
    /// where the pool's build falls back to the serial builder (a backbone too large for its
    /// stripes, `x_try_build_flat_parallel_with`); a build that fails before its passes ends the search before
    /// this call. Without Karlin tasks it does nothing. Returns the number of contexts the tasks
    /// computed (for the tests).
    pub(crate) fn finish(self, contexts: &mut [QueryContext]) -> usize {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if let Some(karlin) = self.karlin {
            return karlin.fill(contexts);
        }
        let _ = contexts;
        0
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2762-2803
// NCBI computes the contexts' Karlin blocks one after the other; each reads only its own context's
// letters, so computing them as tasks of the lookup build (on any thread, in any order) gives each
// context the same block (`XBlosum62LookupQuery`). The table's build reads only the query, the
// segments and the contexts' `q_idx` and `frame_base` (`call_table_segments`), never a
// Karlin block, and the computation has no error path (an invalid context is a flag), so no error
// moves. Scheduling only.
/// EXPERIMENT (LOSAT_X_BPLKPFLAT): the contexts' Karlin blocks as extra tasks of the build
/// (`XExtraTasks`), one per context.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XKarlinTasks<'a> {
    /// The frames in the order of the contexts.
    frames: Vec<&'a QueryFrame>,
    lookup_query: XBlosum62LookupQuery,
    /// Each context's validity and Karlin block, once its task has run.
    done: Vec<OnceLock<(bool, KarlinParams)>>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl XExtraTasks for XKarlinTasks<'_> {
    fn count(&self) -> usize {
        self.frames.len()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2778-2782
    fn run(&self, index: usize) {
        let karlin = self.lookup_query.context_karlin(self.frames[index]);
        let stored = self.done[index].set(karlin).is_ok();
        assert!(stored, "the Karlin block of context {index} computed twice");
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl XKarlinTasks<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2782-2784
    /// Sets each context's validity and Karlin block from its task, or computes it here when its
    /// task has not run. Returns the number of contexts set from the tasks.
    fn fill(&self, contexts: &mut [QueryContext]) -> usize {
        assert_eq!(contexts.len(), self.frames.len());
        let mut from_tasks = 0usize;
        for ((context, frame), done) in contexts.iter_mut().zip(&self.frames).zip(&self.done) {
            let (is_valid, karlin_params) = match done.get() {
                Some(&computed) => {
                    from_tasks += 1;
                    computed
                }
                None => self.lookup_query.context_karlin(frame),
            };
            context.is_valid = is_valid;
            context.karlin_params = karlin_params;
        }
        from_tasks
    }
}

#[cfg(test)]
#[path = "x_query_blocks_tests.rs"]
mod tests;
