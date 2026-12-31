//! Defaults of the performance switches (`LOSAT_X_*`; list and descriptions in
//! docs/agents/diagnostics.md, "Performance switches").
//!
//! Until main 62102f7a every switch of the strict set was off unless its variable was set to any
//! value. The set is now on by default. Each switch keeps its variable, and `0` turns it off:
//!
//! | `LOSAT_X_<NAME>` | the switch is |
//! | --- | --- |
//! | `0` | off |
//! | not set, empty, or any other value | on (for a value switch, the number given or the built-in value) |
//!
//! White space around a value is ignored (`set LOSAT_X_BPSUBJRUN=0 && ...` in cmd.exe stores `0 `),
//! so a value of spaces only counts as empty. Only `0` means off: `00`, `false` or `off` are "any
//! other value".
//!
//! `LOSAT_X_DEFAULT`, which turned every switch of the set off at once (the previous paths), was
//! removed on 2026-10-23 (switch-tidy item 3); a run ignores it. The shadow and verify switches,
//! the counters and the tuning variables are not part of the set and keep "set to any value".
//!
//! A switch that graduated has no variable any more, so its previous path is not reachable: an
//! always-on switch lost that code, and a conditional or platform switch (`GRADUATED`) runs its
//! fallback only where its rule sends the work.
//!
//! Every switch of the set gives the reference result by construction, so no variable of the set
//! changes the output.
//!
//! No NCBI counterpart: these are LOSAT variables that choose between two LOSAT code paths with
//! the same result. NCBI BLAST+ has no equivalent, and this module computes no value NCBI
//! computes.

use std::ffi::OsStr;
use std::ops::RangeInclusive;

/// No NCBI counterpart: the switches of the strict set, the variables that are on by default,
/// sorted by name. A switch joins the set with its name in order here and its `export` line in
/// order in the block of `docs/agents/diagnostics.md` ("Performance switches"; a test below
/// compares the two), and its entry there says since when it is in the set and on what evidence.
/// The size of the set is written nowhere, and a joining switch adds nothing at the end of a
/// shared list, so two pull requests that each add a switch change different lines.
///
/// The switches that joined after the set became the default, until this rule (2026-10-17):
/// `LOSAT_X_PAIRLUT` and
/// `LOSAT_X_HSPINPLACE` were added after the change as switches that are off unless set and
/// joined the set once they were verified with it on. `LOSAT_X_SEEDBUCKET` was left out at the
/// change: it numbered the lookup hits of a chunk scan in a `u32`, exact only up to 2^32 hits
/// per scan. It now numbers them per flush (`tblastx/x_seed_bucket.rs`) and joined the set once
/// it was timed on the searches it acts on with the set on (the TBLASTX searches that
/// `LOSAT_X_PAIRPAR` leaves to the scan loop). `LOSAT_X_TBNOIDCHUNK` (one entry into the TBLASTN
/// search pool takes four chunks of subjects per thread, cut by residues as NCBI's database
/// reader cuts them for its search threads, `tblastn/stage_d_pipeline.rs`),
/// `LOSAT_X_SEEDRELEASE` (when TBLASTX frees the tables of its seed stage,
/// `tblastx/x_seed_release.rs`) were added after the change as switches that are off unless set
/// and joined the set once they were verified with it on. `LOSAT_X_GREEDYFUSE` (the fused loop
/// of megablast's score-only greedy alignment, `blastn/alignment/x_greedy_fused.rs`) and
/// `LOSAT_X_LINKSORT` (the index sorts of the TBLASTX linking call, `tblastx/x_link_sort.rs`) were
/// added after the change as switches that are off unless set and joined the set once they were
/// verified with it on. `LOSAT_X_NEWTONLANES8` (eight Newton problems per round in the lanes of
/// `LOSAT_X_NEWTONLANES`, `composition_adjustment/x_newton_lanes.rs`; it acts on aarch64 only)
/// was added after the change as a switch that is off unless set and joined the set once it was
/// verified on the arm64 runners with it on. `LOSAT_X_TBNSTATE` and `LOSAT_X_TBNXLATE` (TBLASTN's
/// kept scan state and table translation) joined the set together the same way. Both graduated
/// on 2026-10-22: they left `STRICT_SET` and their old code was deleted.
/// `LOSAT_X_TBNOIDNEXT` (the threads take the next chunk of subjects when they are free,
/// `tblastn/x_oid_flow.rs`) and `LOSAT_X_TBNOIDUNITS` (the units of a subject longer than a
/// chunk's budget on the pool, `tblastn/stage_d_pipeline.rs`) joined the same way, together,
/// after them. `LOSAT_X_TBNOIDCHUNK`,
/// `LOSAT_X_TBNOIDNEXT`, `LOSAT_X_TBNOIDUNITS`, `LOSAT_X_TBNSSIDE`, `LOSAT_X_TBNBATCH`,
/// `LOSAT_X_SEGSHARE` and `LOSAT_X_DEKKER` graduated on 2026-10-22 (see `GRADUATED`).
/// `LOSAT_X_ERFABSORB` (Spouge's ErfC returns 2.0 below -6 without evaluating ErfImpl,
/// `stats/spouge.rs`) and `LOSAT_X_SEGTRIMMEMO` (the SEG trim of a segment kept for the maskers
/// that repeat segments, `utils/x_seg_trim_memo.rs`) graduated on 2026-10-26: they left
/// `STRICT_SET` and their previous code was deleted (the maskers that do not ask for the memo keep
/// trimming every segment, a rule of the masker and not a switch).
/// `LOSAT_X_BPCOMPOREUSE`, `LOSAT_X_BPLUT`, `LOSAT_X_BPPCOMPACT`, `LOSAT_X_BPPFREE`,
/// `LOSAT_X_BPREDOFIT`, `LOSAT_X_BPSCANBF`, `LOSAT_X_BPSEED` and `LOSAT_X_BPUNGAP` (all always on)
/// graduated on 2026-10-26: they left `STRICT_SET` and their old code was deleted; nothing
/// chooses any more, so they are not in `GRADUATED`.
/// `LOSAT_X_TBNFRAMEREUSE` (a dropped subject plan gives its frames to the next plan of its thread,
/// `tblastn/x_subject_translate.rs`) and `LOSAT_X_TBNDBSTREAM` (TBLASTN `-db` sequences read where
/// they are searched, `tblastn/x_db_stream.rs`; its shadow variable `LOSAT_X_TBNDBSTREAMSHADOW` went
/// with it) graduated on 2026-10-27 the same way: both were always on, they left `STRICT_SET`, and
/// the frames allocated new for every plan and the copy of the whole database
/// (`TblastnDatabase::read_stores`) were deleted.
/// `LOSAT_X_BPQBLOCKFMT`, `LOSAT_X_BPQBLOCKSA`, `LOSAT_X_BPQBLOCKWEB`, `LOSAT_X_BPQBLOCKXML`,
/// `LOSAT_X_BPQBLOCKXML2` and `LOSAT_X_BPSUBJMETA` (which reports and calls the block search of
/// `LOSAT_X_BPQBLOCK` takes, and its subjects' IDs and titles made once) were folded into it on
/// 2026-10-31 (structural line S3): they only cut the block search off (`LOSAT_X_BPSUBJMETA` made
/// the IDs and titles once per block instead), so they left `STRICT_SET` and nothing chooses any
/// more; the refusals of the writers stay as rules of its plan.
/// `LOSAT_X_BPREDODBSUBJ` (the composition redo of a `-db` search reads each match's subject from
/// the database, `blastp/x_redo_subjects.rs`) and `LOSAT_X_BPREDOWINEXPAND` (the windows of the
/// redo expand the compact preliminary lists as they reach them, `blastp/x_redo_par.rs`) graduated
/// on 2026-10-27 the same way: both were always on, they left `STRICT_SET`, and the copy of the
/// listed subjects and the expansion of all lists before a windowed redo were deleted.
/// `LOSAT_X_LINKSLICES` (the groups of the TBLASTX linking call linked as slices of its one list,
/// `tblastx/x_link_slices.rs`) was added after the change as a switch that is off unless set and
/// joined the set once it was verified with it on.
/// `LOSAT_X_BPSUBJRUN` (BLASTP's parallel `-subject` loop searches the subjects in runs of
/// consecutive subjects, each run with one diagonal table that is cleared once,
/// `blastp/blast_engine/x_subject_runs.rs`) was added after the change as a switch that is off
/// unless set and joined the set once it was verified and timed with it on.
/// `LOSAT_X_TBNSTORE` (TBLASTN `-subject` records held packed, `tblastn/x_subject_store.rs`) was
/// added after the change as a switch that is off unless set and joined the set once it was
/// verified and timed with it on.
/// `LOSAT_X_DPNEON` (the NEON build of the vector X-drop kernels on aarch64, `utils/xdrop_simd.rs`)
/// was added after the change as a switch that is off unless set and joined the set once it was
/// verified with it on the Linux and macOS arm64 runners.
/// `LOSAT_X_DPNEON2` (the X-drop kernels of `LOSAT_X_DPAVX2` on aarch64 NEON in register pairs,
/// `utils/x_xdrop_neon2.rs`) was added on 2026-10-15 as a switch that is off unless set and joined
/// the set on 2026-10-24 (Owner 2026-10-23), after the arm64 platform checks hashed it in every
/// run since it was added.
/// `LOSAT_X_TBNBATCHRULE` (which query batches `LOSAT_X_TBNBATCH` searches side by side, only the
/// full waves of a small subject set, `tblastn/stage_d_pipeline.rs`) was added after the change as
/// a switch that is off unless set and joined the set once it was verified and timed with it on.
/// The eight blastp switches of the OrthoFinder work (`LOSAT_X_BPSEED`,
/// `LOSAT_X_BPUNGAP`, `LOSAT_X_BPGAP`, `LOSAT_X_BPLUT`, `LOSAT_X_BPPFREE`, `LOSAT_X_BPPCOMPACT`,
/// `LOSAT_X_BPREDOFIT` and `LOSAT_X_BPQBLOCK`) joined after a 49-job full-scale run with all of
/// them on: the outputs equal NCBI's and the max RSS is below NCBI's on every job.
/// `LOSAT_X_BNSTREAM` (BLASTN hands each subject's HSPs to the hit lists in OID order from a
/// bounded window while the threads search, `blastn/blast_engine/x_bnstream.rs`) was added after
/// the change as a switch that is off unless set and joined the set once it was verified and timed
/// with it on.
/// `LOSAT_X_TBXNEXT` (the threads of TBLASTX's subject loop take the next subject when
/// they are free, `tblastx/x_subject_next.rs`) and `LOSAT_X_TBXFRAMES` (a TBLASTX subject's frames
/// made when they are read and freed when they are no longer read, `tblastx/subjects.rs`) were
/// added after the change as switches that are off unless set and joined the set together once
/// they were verified and timed with it on.
/// `LOSAT_X_TBXFRAMES` and `LOSAT_X_TBXUNGAP` (the byte table of TBLASTX's two-hit ungapped
/// extension, `tblastx/extension/x_two_hit_fast.rs`) graduated on 2026-10-26: they left
/// `STRICT_SET` and their previous code was deleted (the calls the byte table does not cover
/// still run `extend_hit_two_hit_reference`, a rule of the table walks and not a switch).
/// `LOSAT_X_TBNHITBF` (the branch-free two-hit loop of TBLASTN's unit path,
/// `tblastn/x_tbn_hitbf.rs`), `LOSAT_X_TBNLINKWIN` (the linking candidates of a head chosen by
/// subject position, `tblastn/stage_d_linking/x_link_window.rs`) and `LOSAT_X_TBNSCANBF` (the
/// lookup scan without a branch on the presence vector, `tblastx/x_aascan_bf.rs`) graduated on
/// 2026-10-26: they left `STRICT_SET` and their previous code was deleted (NCBI's whole-window
/// loop of the linking call stays as the reference of a unit test, and `XTwoHit::pairs` stays as
/// the body that the branch-free loop hands the other hits to).
/// `LOSAT_X_BPDIAG` (the two-hit diagonal test of a lookup cell eight hits at a time,
/// `blastp/x_seed_fused.rs`) joined after a second run of the same jobs with it on as well.
/// `LOSAT_X_SEEDCOMPACT` (TBLASTX's unit path keeps the saved init HSPs of a unit as 28-byte
/// records copied out at their exact length, `tblastx/x_pair_par.rs`) was added after the change as
/// a switch that is off unless set and joined the set once it was verified and timed with it on.
/// `LOSAT_X_BPCLUT` (the compressed lookup table of `blastp-fast` built flat, in three passes, by
/// the search's pool at more than one thread, `tblastx/lookup/x_clut_direct.rs`; the compressed
/// tables of TBLASTN and BLASTX take it too, built on one thread) and
/// `LOSAT_X_BPLKPFLAT` (how that build is scheduled and where its vectors come from, which acts
/// only where `LOSAT_X_BPCLUT` builds the table on the pool, `tblastx/lookup/x_clut_par.rs`) were
/// added after the change as switches that are off unless set and joined the set together once
/// they were verified and timed with them on.
/// `LOSAT_X_BPDEFER` (the candidates of a lookup cell called after all its hits are tested, on
/// CPUs with AVX2, `blastp/x_seed_fused.rs`) joined after a third run of the same jobs with it on
/// as well.
/// `LOSAT_X_TBNOWNPOOLS` (the query batches `LOSAT_X_TBNBATCHRULE` leaves one after another
/// searched at the same time, each on a pool of its own, `tblastn/stage_d_pipeline.rs`) was added
/// after the change as a switch that is off unless set and joined the set once it was verified
/// and timed with it on.
/// `LOSAT_X_TBNFLOWHELP` (a thread that waits in TBLASTN's subject flow runs the pool's jobs
/// meanwhile, `tblastn/x_oid_flow.rs`) joined the set in the pull request that added it, after it
/// was verified and timed with it on and off.
/// `LOSAT_X_TBNUNITXLATE` (a long packed TBLASTN subject whose plan is made for its search alone
/// gets a plan without residues, and each unit translates the residues it reads,
/// `tblastn/x_subject_translate.rs`) joined the set in the pull request that added it, after it
/// was verified and timed with it on and off.
/// `LOSAT_X_BXSUBJFLOW` (BLASTX's subject loop of a query chunk as a flow of tasks of 64 subjects
/// searched ahead by the pool's other threads, `blastx/x_subject_flow.rs`) joined the set in the
/// pull request that added it (Owner 2026-10-17: speed-ups land default ON), after it was
/// verified and timed with it on and off.
/// `LOSAT_X_BNTABPAR` (the rows of BLASTN's tabular reports formatted in pieces on the search's
/// pool, `blastn/x_tab_par.rs`) joined the set in the pull request that added it, after it
/// was verified and timed with it on and off. It reached outfmt 6 / 7 with the default fields; the
/// pull request that folded the field-list writer into it (PAUD-D1B, one pool writer, one cut by
/// estimated bytes) widened it to every BLASTN field list, delimiter, outfmt 10 and 20 (`=0` runs
/// the serial writer for all of them), with no new entry: the set keeps one name for it.
/// `LOSAT_X_BNCSR` (the chains of BLASTN's contiguous lookup tables of word sizes 9 to 11 laid out
/// as CSR and scanned through a prefetch ring, `blastn/x_bn_csr.rs`) joined the set in the pull
/// request that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BNCSRPACK` (the head of a CSR table of BLASTN whose chains list their words newest
/// first packed as presence bits, ranks and one offset per non-empty cell, `blastn/x_bn_csr.rs`)
/// joined the set in the pull request that added it, after it was verified and timed with it on
/// and off.
/// `LOSAT_X_MBCSR` (megablast's tables of 4^12 cells laid out as packed CSR and scanned through the
/// prefetch ring when the search scans at least 8 subject letters per position of the word loop
/// and one per cell,
/// `blastn/x_bn_csr.rs`) joined the set in the pull request that added it, after it was verified
/// and timed with it on and off.
/// `LOSAT_X_BNDBWIDE` (BLASTN `-db`'s window of 16 blocks per thread while few bytes of results
/// wait for the owner, `blastn/blast_engine/x_db_stream.rs`) joined the set in the pull request
/// that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BPDBWIDE` (BLASTP `-db`'s window of 64 blocks per thread while few bytes of results
/// wait for the merge, `blastp/blast_engine/database/x_db_window.rs`) joined the set in the pull
/// request that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_MBHITPF` (BLASTN's loop over the offset pairs prefetches the query line of the hit 16
/// places on, `blastn/blast_engine/run.rs`) joined the set in the pull request that added it, after
/// it was verified and timed with it on and off.
/// `LOSAT_X_BNPVONCE` (the scan of a packed CSR table of 4^11 cells or fewer tests each word once,
/// in the head's presence bits, `blastn/blast_engine/run.rs`) joined the set in the pull request
/// that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BNSCANTILE` (the serial scan of a packed CSR table tests each word in the head's bits
/// with one branch per tile of words, `blastn/blast_engine/two_stage_scan.rs`) joined the set in the
/// pull request that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_MBFLANK` (the scan of a packed CSR table tests the letters beside a lookup hit before it
/// reads the hit's query offsets, `blastn/x_mb_flank.rs`) joined the set in the pull request that
/// added it, after it was verified and timed with it on and off.
/// `LOSAT_X_QGROUPPAR` (BLASTN's preliminary gapped loop and traceback of a subject that its owner
/// searches while the pool has nothing else run per query on the pool,
/// `blastn/blast_engine/x_qgroup_par.rs`) joined the set in the pull request that added it, after
/// it was verified and timed with it on and off.
/// `LOSAT_X_BNQGANY` (also while the pool searches subjects in parallel, or a long subject's chunks
/// as tasks: the traceback per query, and the preliminary gapped loop per query once another thread
/// of the pool is idle, `blastn/blast_engine/x_qgroup_par.rs`, `x_ask.rs`)
/// joined the set in the pull request that added it, after it was verified and timed with it on and
/// off.
/// `LOSAT_X_BNSEEDBOUND` (BLASTN's seeds of a table whose key is the whole word, not two-stage:
/// blastn-short and the other word sizes 4 to 8 when the query block is large enough for a
/// full-width table; a seed whose exact ungapped extension cannot reach the cutoff, by a bound
/// on the eight letters on each side of its word, fails without the walk, and the walk of the
/// others adds the word's cells without reading them, `blastn/x_ungap_count.rs`) joined the set in
/// the pull request that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BNFLANKS` (the seeds of those tables: the eight letters on each side of a subject word
/// unpacked once for its query offsets, and that bound tried with the largest X-drop and the
/// smallest cutoff of the batch before a seed's context is looked up, `blastn/x_ungap_count.rs`)
/// joined the set in the pull request that added it, after it was verified and timed with it on and
/// off.
/// `LOSAT_X_BXGAPKEEP` (BLASTX's interval tree and DP memory of the gapped stage kept by each worker
/// for the subjects of a query batch or chunk, `blastx/preliminary.rs` `XGapped`) joined the set in
/// the pull request that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BXCHUNKFLOW` (BLASTX's chunks of a split query searched one after another, each chunk's
/// subjects as the subject flow on the whole pool, where each chunk has enough tasks for the pool,
/// `blastx/x_subject_flow.rs`) joined the set in the pull request that added it, after it was
/// verified and timed with it on and off; since #2077 its chunks run as one flow of tasks
/// across the chunks (`LOSAT_X_BXCHUNKCROSS` folded into it).
/// `LOSAT_X_BXDIAGKEEP`, `LOSAT_X_BXLUTPOOL` and `LOSAT_X_BXUNITCAP` (BLASTX's memory at many
/// threads: the workers' diagonal tables kept one per thread, the lookup tables' neighbour lists
/// shared and their vectors kept between builds, at most K query batches or chunks searched at a
/// time, `blastx/x_bx_mem.rs`, `tblastx/lookup/x_lut_direct.rs`) joined the set in the pull
/// request that added them, after they were verified and timed with them on and off.
/// `LOSAT_X_BXCAPFILL` (BLASTX's capped units fill the threads with few subjects too: tasks of
/// fewer subjects, each query batch prepared outside the cap, `blastx/x_bx_mem.rs`) joined the set
/// in the pull request that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BXCLUTCAP` (BLASTX's units with a compressed lookup table searched at most K at a time,
/// `blastx/x_bx_mem.rs`) joined the set in the pull request that added it, after it was verified
/// and timed with it on and off; it left the set on 2026-11-30, folded into `LOSAT_X_BXW4CAP`
/// (Owner: the compressed table keeps to K = 1 as the 4-letter table; line RG item X-bxmem-r).
/// `LOSAT_X_BXW4CAP` (BLASTX's units with the 4-letter lookup table of `-word_size 4`, and since
/// 2026-11-30 with the compressed lookup table, searched at most K at a time, built-in K = 1, each
/// built on the threads K leaves it, `blastx/x_bx_mem.rs`) joined the set in the pull request that
/// added it, after it was verified and timed with it on and off; a rule the Owner approved as a
/// deadline fallback (`docs/decisions/SWITCH_APPROVALS.md`).
/// `LOSAT_X_BXCLUTPOOL` (BLASTX's flat compressed lookup tables built on vectors kept between
/// builds, `tblastx/lookup/x_clut_direct.rs`) joined the set in the pull request that added it,
/// after it was verified and timed with it on and off.
/// `LOSAT_X_BXENDMEM` (BLASTX's end of a query batch without a table of word hashes per context and
/// without a copy of the residues, `blastx/x_bx_mem.rs`) joined the set in the pull request that
/// added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BXCHUNKSLICE` (BLASTX's chunks of a split query prepared without a copy of the whole
/// query, `blastx/split.rs`) joined the set in the pull request that added it, after it was verified
/// and timed with it on and off.
/// `LOSAT_X_BXBUILDPAR` (BLASTX's lookup table of a capped unit built on the threads the cap
/// leaves it, in parts by ranges of source cells, `blastx/x_bx_mem.rs`,
/// `tblastx/lookup/x_lut_direct.rs`; in the flow across chunks, each chunk's table and its
/// contexts' Karlin blocks as passes on the flow's build board)
/// joined the set in the pull request that added it, after it was verified and timed with it on
/// and off.
/// `LOSAT_X_WIDEPOOL` (the lists of the joint builder of 4-letter lookup tables, BLASTX, BLASTP,
/// TBLASTN and TBLASTX `-word_size 4`, in buffers of a pool shared by the threads during a build's
/// step 2, its cells and counts at their own size and freed as soon as they are used, the full
/// table's backbone and overflow heap vectors (`utils/x_regions.rs` `XStore`) at a capacity glibc
/// maps from 1 MiB (`x_mapped_capacity`) and kept, when the table is dropped, for the next build
/// (`X_WIDE_BLOCKS`; TBLASTX's group tables carve theirs from their batch's regions, as with the
/// switch off), every free on the threads that run the build (no thread of its own),
/// `tblastx/lookup/x_pair_lut_wide.rs`) joined
/// the set in the pull request that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BXCTXONCE` (BLASTX's context table of a query batch made once per lookup table and kept
/// with it instead of once per thread, `blastx/x_seed_diag.rs`) joined the set in the pull request
/// that added it, after it was verified and timed with it on and off.
/// `LOSAT_X_BXCHUNKCROSS` (BLASTX's chunks of a split query searched one after another with the
/// subject flow run as one flow of tasks across the chunks, each chunk's setup made by the loop's
/// thread when it reaches the chunk, one alive at a time, its lookup table built in parts on a
/// build board by that thread and the helpers waiting for the setup, `blastx/x_subject_flow.rs`)
/// joined the set in the pull request that added it, after it was verified and timed with it on
/// and off; it left the set with #2077, folded into `LOSAT_X_BXCHUNKFLOW` (line SPD-S3: the flow
/// across chunks is that switch's own path; the chunks' flows one after another are gone).
/// `LOSAT_X_BXTASKRES` (BLASTX's subject flow cutting its tasks by residues as well as by subjects,
/// `blastx/x_subject_flow.rs`) joined the set in the pull request that added it, after it was
/// verified and timed with it on and off.
/// `LOSAT_X_BXKAPPAFIT` (BLASTX's batch end making no more composition-redo workers than it has
/// matches instead of one per thread, `blastx/runtime.rs`) joined the set in the pull request that
/// added it, after it was verified, timed and its memory measured with it on and off.
/// `LOSAT_X_BXREDOFLOW` (BLASTX's composition redo making its matches ahead as a flow instead of
/// in fork-join batches, `blastx/runtime/kappa_batch.rs`) joined the set in the pull request that
/// added it, after it was verified and timed with it on and off (workstation, 2026-11-24; the
/// numbers in `docs/agents/diagnostics.md`).
/// `LOSAT_X_TBXLUT` (the reference loop's full lookup table filled in place from per-cell counts,
/// `tblastx/lookup/x_lut_direct.rs`) was added after the change as a switch that is off unless set
/// and joined the set once it was verified and timed with it on and off.
/// `LOSAT_X_BXSCANBF` (BLASTX's seed scans find the subject words with lookup hits by tblastn's
/// branch-free candidate loop, `blastx/x_seed_scan.rs`) graduated on 2026-10-26: it left
/// `STRICT_SET` and the scan on the presence test was deleted (the compressed lookup table keeps
/// its own scan, a rule of the table and not a switch).
/// `LOSAT_X_BNLUTDROP` (a query batch's lookup tables dropped when its preliminary stage ends,
/// `blastn/blast_engine/x_lut_drop.rs`), `LOSAT_X_BNUNGAPCOUNT` (the exact ungapped extension with
/// its step counts worked out first, `blastn/x_ungap_count.rs`) and `LOSAT_X_CTXO1` (the query
/// context of a lookup hit in constant time, `blastn/blast_engine/x_ctx_o1.rs`) graduated on
/// 2026-10-27: they left `STRICT_SET` and their previous code was deleted (the loop-for-loop port
/// of the exact extension stays as the reference of a unit test, and the binary search over the
/// contexts still answers where the layout does not allow the constant-time form, a rule of the
/// layout and not a switch).
/// `LOSAT_X_BXDBSTREAM` (BLASTX's `-db` read in blocks where it is searched, with the block size
/// as its value, `blastx/x_db_stream.rs`), `LOSAT_X_BXEVALEMPTY` (a subject without HSPs gets its
/// empty list at once in the gapped evaluation, `blastx/statistics.rs`) and `LOSAT_X_BXLUTPOOL`
/// (BLASTX's lookup tables built on shared neighbour lists and kept vectors,
/// `tblastx/lookup/x_lut_direct.rs`; the one-thread build without the pool stays, chosen by
/// `LOSAT_X_BXPOOLN1`) graduated on 2026-10-27: they left `STRICT_SET` and their previous code
/// was deleted (the copy of the whole database and the shadow modes of the first two went with
/// them; a pass reads blocks of 256 KiB).
/// `LOSAT_X_DISPTABLE` (the displayed residues of TBLASTX's and TBLASTN's rows read from a per-code
/// table of 4-bit codons, `tblastx/report.rs`) and `LOSAT_X_TBXMASKSEEK` (the scan of a frame's SEG
/// masks in an outfmt 0 row starts at the first mask range that reaches the row,
/// `tblastx/report.rs`) graduated on 2026-10-27: they left `STRICT_SET` and their previous code was
/// deleted (the scan of each codon's bases and the scan of all the ranges stay as the references of
/// unit tests).
/// `LOSAT_X_SUMPMEMO` (the sum P-value of a linked set kept from the thread's last two calls,
/// `stats/sum_statistics.rs`) graduated on 2026-10-27: it left `STRICT_SET` and the call that
/// integrates every time was deleted.
/// `LOSAT_X_QBATCHPAR` (BLASTN's query-batch slots) and the switches that acted only on the slots,
/// `LOSAT_X_DCTWOSLOTS`, `LOSAT_X_BNEIGHTSLOTS` and `LOSAT_X_BNQSLOTS`, were removed on 2026-10-28
/// with the slot code (Owner decision: at 16 threads the slots' max RSS rise exceeded their time
/// saving); a run ignores their variables.
/// `LOSAT_X_BPQSLOTS` (blastp-fast's query blocks searched two at a time on the pool,
/// `blastp/x_query_slots.rs`) was removed on 2026-10-28 (Owner): at 16 threads it saved 7.0 % of
/// the time and raised the max RSS by 9.1 %. It left `STRICT_SET` and its code was deleted; a run
/// ignores the variable and searches the blocks one at a time, as it did with `=0`.
/// `LOSAT_X_BNRANKONCE` (the scans of a contiguous table laid out as CSR take each word's run from
/// the head's element their ring hands over, `blastn/x_dc_csr.rs` `XHead::run_at`) merged into
/// `LOSAT_X_BNCSR` with #2294: it had no rule of its own (a table with chains has no run to
/// rank), so it left `STRICT_SET`, its form is the CSR scans' only form and the run read again
/// from the cell at the ring's exit was deleted; a run ignores the variable, and
/// `LOSAT_X_BNCSR=0` (the chains) is the other side.
pub(crate) const STRICT_SET: &[&str] = &[
    "LOSAT_X_ARCHDUST",
    "LOSAT_X_ARCHPACK",
    "LOSAT_X_BNCSR",
    "LOSAT_X_BNCSRPACK",
    "LOSAT_X_BNDBCUT",
    "LOSAT_X_BNDBSMALL",
    "LOSAT_X_BNDBSTREAM",
    "LOSAT_X_BNDBWIDE",
    "LOSAT_X_BNDCONE",
    "LOSAT_X_BNDECODE",
    "LOSAT_X_BNEXTFIRST",
    "LOSAT_X_BNFEWSUBJ",
    "LOSAT_X_BNFLANKS",
    "LOSAT_X_BNHITGROUP",
    "LOSAT_X_BNHLGROW",
    "LOSAT_X_BNMAPPED",
    "LOSAT_X_BNPACKPAR",
    "LOSAT_X_BNPOPCNT",
    "LOSAT_X_BNPVONCE",
    "LOSAT_X_BNQGANY",
    "LOSAT_X_BNQPACK",
    "LOSAT_X_BNQPARTS",
    "LOSAT_X_BNREAD",
    "LOSAT_X_BNSCANTILE",
    "LOSAT_X_BNSEEDBOUND",
    "LOSAT_X_BNSEEDLISTS",
    "LOSAT_X_BNSORTINPLACE",
    "LOSAT_X_BNSTORE",
    "LOSAT_X_BNSTREAM",
    "LOSAT_X_BNTABPAR",
    "LOSAT_X_BNTBRANGE",
    "LOSAT_X_BPCELL128",
    "LOSAT_X_BPCLUT",
    "LOSAT_X_BPCLUTSCANBF",
    "LOSAT_X_BPDBCUT",
    "LOSAT_X_BPDBKEEP",
    "LOSAT_X_BPDBWIDE",
    "LOSAT_X_BPDEFER",
    "LOSAT_X_BPDIAG",
    "LOSAT_X_BPFFILL",
    "LOSAT_X_BPGAP",
    "LOSAT_X_BPGAP128",
    "LOSAT_X_BPGAP16",
    "LOSAT_X_BPGAPBAND",
    "LOSAT_X_BPHITBF",
    "LOSAT_X_BPHITSFLAT",
    "LOSAT_X_BPIHPOOL",
    "LOSAT_X_BPLISTEDLEAN",
    "LOSAT_X_BPLK16",
    "LOSAT_X_BPLKDROP",
    "LOSAT_X_BPLKPAHEAD",
    "LOSAT_X_BPLKPFLAT",
    "LOSAT_X_BPLKREUSE",
    "LOSAT_X_BPQBLOCK",
    "LOSAT_X_BPRECOUNTO",
    "LOSAT_X_BPREDOLPT",
    "LOSAT_X_BPREDOPAR",
    "LOSAT_X_BPSEGWIN",
    "LOSAT_X_BPSTRIPEFILL",
    "LOSAT_X_BPSUBJRUN",
    "LOSAT_X_BPTREECELLS",
    "LOSAT_X_BPUNGAPSENT",
    "LOSAT_X_BXBUILDPAR",
    "LOSAT_X_BXCAPFILL",
    "LOSAT_X_BXCHUNKFLOW",
    "LOSAT_X_BXCHUNKSLICE",
    "LOSAT_X_BXCLUTPOOL",
    "LOSAT_X_BXCROSS",
    "LOSAT_X_BXCROSS128",
    "LOSAT_X_BXCROSSDEFER",
    "LOSAT_X_BXCTXONCE",
    "LOSAT_X_BXDIAG",
    "LOSAT_X_BXDIAGKEEP",
    "LOSAT_X_BXENDMEM",
    "LOSAT_X_BXFLOW",
    "LOSAT_X_BXGAPKEEP",
    "LOSAT_X_BXHITBF",
    "LOSAT_X_BXKAONCE",
    "LOSAT_X_BXKAPPAFIT",
    "LOSAT_X_BXPOOLN1",
    "LOSAT_X_BXREDOFLOW",
    "LOSAT_X_BXSCANBYTE",
    "LOSAT_X_BXSUBJFLOW",
    "LOSAT_X_BXTASKRES",
    "LOSAT_X_BXUNGAPSENT",
    "LOSAT_X_BXUNITCAP",
    "LOSAT_X_BXW4CAP",
    "LOSAT_X_CHAINRUN",
    "LOSAT_X_CLUTBLOCK",
    "LOSAT_X_CLUTPAIRS",
    "LOSAT_X_COPYHOLD",
    "LOSAT_X_CSRQSKEEP",
    "LOSAT_X_DBIDXREAD",
    "LOSAT_X_DCCSR",
    "LOSAT_X_DCEMITHOIST",
    "LOSAT_X_DCFOLDREG",
    "LOSAT_X_DCLATEST",
    "LOSAT_X_DCQSAHEAD",
    "LOSAT_X_DCSEEDLEAN",
    "LOSAT_X_DIAGLV",
    "LOSAT_X_DIAGLV2",
    "LOSAT_X_DISCLUTPAR",
    "LOSAT_X_DP32",
    "LOSAT_X_DPEDGE",
    "LOSAT_X_DPEMASK",
    "LOSAT_X_DPNEON2",
    "LOSAT_X_DPNIBBLE",
    "LOSAT_X_DPNTSO",
    "LOSAT_X_DUSTREG",
    "LOSAT_X_FOLDLEAN",
    "LOSAT_X_GREEDYROWFUSE",
    "LOSAT_X_LISTSTEP",
    "LOSAT_X_MB24",
    "LOSAT_X_MBCSR",
    "LOSAT_X_MBFILL",
    "LOSAT_X_MBFLANK",
    "LOSAT_X_MBHITPF",
    "LOSAT_X_MBLUTKEEP",
    "LOSAT_X_MBLUTONCE",
    "LOSAT_X_MBLUTPREFAULT",
    "LOSAT_X_MBONCEBAR",
    "LOSAT_X_NEWTONBATCH",
    "LOSAT_X_NEWTONDROP",
    "LOSAT_X_PAIRPARDISC",
    "LOSAT_X_PAIRPARDISCARR",
    "LOSAT_X_PAIRPARFOLD",
    "LOSAT_X_PAIRPARHOME",
    "LOSAT_X_PAIRPARMERGE",
    "LOSAT_X_PAIRPARNA",
    "LOSAT_X_PAIRWISEPAR",
    "LOSAT_X_PSIARCH",
    "LOSAT_X_PSSMCELL",
    "LOSAT_X_QGROUPPAR",
    "LOSAT_X_QPREPPAR",
    "LOSAT_X_QSTREAM",
    "LOSAT_X_REDOCONTAINIDX",
    "LOSAT_X_RPSPAIR",
    "LOSAT_X_RPSSEGONCE",
    "LOSAT_X_RPTSTREAM",
    "LOSAT_X_SEEDCOMPACT",
    "LOSAT_X_SEEDPIECE",
    "LOSAT_X_SEEDUNMAP",
    "LOSAT_X_SWINC",
    "LOSAT_X_TBNBATCHRULE",
    "LOSAT_X_TBNDIAGPACK",
    "LOSAT_X_TBNFLOWHELP",
    "LOSAT_X_TBNHITSTEP",
    "LOSAT_X_TBNKEEPFEW",
    "LOSAT_X_TBNLINKCTX",
    "LOSAT_X_TBNLINKSETS",
    "LOSAT_X_TBNLOOPFREE",
    "LOSAT_X_TBNLUTLEAN",
    "LOSAT_X_TBNOWNPOOLS",
    "LOSAT_X_TBNPAGES",
    "LOSAT_X_TBNPAIRCAP",
    "LOSAT_X_TBNREAPIDX",
    "LOSAT_X_TBNREDOLPT",
    "LOSAT_X_TBNSCANBYTE",
    "LOSAT_X_TBNSCANRESUME",
    "LOSAT_X_TBNSTAGEDROP",
    "LOSAT_X_TBNSTORE",
    "LOSAT_X_TBNUNGAP",
    "LOSAT_X_TBNUNITXLATE",
    "LOSAT_X_TBNXLATE128",
    "LOSAT_X_TBNXLATESIMD",
    "LOSAT_X_TBXBAND",
    "LOSAT_X_TBXBOARD",
    "LOSAT_X_TBXCTXTABLE",
    "LOSAT_X_TBXEXTBATCH",
    "LOSAT_X_TBXFEWGROUPS",
    "LOSAT_X_TBXFRAMEPAR",
    "LOSAT_X_TBXHITBF",
    "LOSAT_X_TBXHITSTEP",
    "LOSAT_X_TBXKMERGE",
    "LOSAT_X_TBXLUT",
    "LOSAT_X_TBXNEXT",
    "LOSAT_X_TBXPACKXLATE",
    "LOSAT_X_TBXPIPE",
    "LOSAT_X_TBXPREFETCH",
    "LOSAT_X_TBXQFRAMES",
    "LOSAT_X_TBXQSLICE",
    "LOSAT_X_TBXRESOLVE",
    "LOSAT_X_TBXRPTPAR",
    "LOSAT_X_TBXSCANBF",
    "LOSAT_X_TBXSCANBYTE",
    "LOSAT_X_TBXSTORE",
    "LOSAT_X_TBXUNGAPSENT",
    "LOSAT_X_TBXUNITMASK",
    "LOSAT_X_WIDEPOOL",
];

/// No NCBI counterpart: the conditional and platform switches that left the strict set when they
/// graduated (on dev at least 7 days and in two full-set platform-checks runs with equal outputs
/// and no failed test, 2026-10-22), sorted by name. Their variables are gone; their rules (input
/// sizes, threads, options, memory, CPU) still choose between their own path and the fallback, so
/// the names stay as the keys of `x_reach!` (`utils/xreach.rs`) and of the rows of
/// `LOSAT/tests/switch_reach_expected.tsv`. An always-on switch that graduates leaves both lists:
/// nothing chooses any more.
pub(crate) const GRADUATED: &[&str] = &[
    "LOSAT_X_AHEAD",
    "LOSAT_X_BXBATCH",
    "LOSAT_X_BXCHUNK",
    "LOSAT_X_BXPAR",
    "LOSAT_X_BXPOOL",
    "LOSAT_X_DEKKER",
    "LOSAT_X_DPAVX2",
    "LOSAT_X_DPNEON",
    "LOSAT_X_DPW128",
    "LOSAT_X_GREEDYSPEC",
    "LOSAT_X_MBBATCH",
    "LOSAT_X_MBDELAY",
    "LOSAT_X_NEWTONLANES",
    "LOSAT_X_NEWTONLANES8",
    "LOSAT_X_PAIRLUT",
    "LOSAT_X_PAIRPAR",
    "LOSAT_X_SEEDBUCKET",
    "LOSAT_X_SEGSHARE",
    "LOSAT_X_TBNBATCH",
    "LOSAT_X_TBNOIDCHUNK",
    "LOSAT_X_TBNOIDNEXT",
    "LOSAT_X_TBNOIDUNITS",
    "LOSAT_X_TBNSSIDE",
];

/// No NCBI counterpart: the table in the module header, for one variable's value. A value that
/// is not UTF-8 is "any other value".
fn state(value: Option<&OsStr>) -> bool {
    !matches!(value.map(|v| v.to_str().map(str::trim)), Some(Some("0")))
}

/// No NCBI counterpart: whether the strict-set switch `name` is on. Reads the environment on
/// every call, as the direct reads it replaces did; callers keep the result where it matters.
pub(crate) fn on(name: &str) -> bool {
    debug_assert!(
        STRICT_SET.contains(&name),
        "{name} is not a strict-set switch"
    );
    state(std::env::var_os(name).as_deref())
}

/// No NCBI counterpart: a strict-set switch that carries a number. `None` when the switch is off;
/// otherwise the number given if it lies in `range`, and `builtin` if the variable is not set or
/// holds anything else.
pub(crate) fn value(name: &str, range: RangeInclusive<usize>, builtin: usize) -> Option<usize> {
    debug_assert!(
        STRICT_SET.contains(&name),
        "{name} is not a strict-set switch"
    );
    let raw = std::env::var_os(name);
    if !state(raw.as_deref()) {
        return None;
    }
    Some(given(raw.as_deref(), &range).unwrap_or(builtin))
}

/// No NCBI counterpart: the number in a value switch's variable, if it is one within `range`.
fn given(value: Option<&OsStr>, range: &RangeInclusive<usize>) -> Option<usize> {
    value?
        .to_str()?
        .trim()
        .parse::<usize>()
        .ok()
        .filter(|n| range.contains(n))
}

#[cfg(test)]
#[path = "xswitch_tests.rs"]
mod tests;
