# AGENTS.md

Instructions for coding agents working in this repository. This file is the
authoritative, current guidance for agent behavior in LOSAT.

---

## Mandatory Compliance Requirements (Absolute)

1. NCBI BLAST is the only source of truth.
   - Use the NCBI C/C++ implementation as the sole authoritative reference.
   - Do not assume or guess behavior; always refer to the NCBI source code.
   - If the corresponding NCBI code cannot be found, the feature must not exist.

2. NCBI BLAST is reference-only, never an implementation dependency.
   - NCBI BLAST+ binaries, libraries, FFI bindings, and subprocess calls may be
     used only for source inspection, comparison tests, diff analysis, and
     validation-oracle runs.
   - Do not invoke `blastp`, `blastn`, `tblastx`, or any other NCBI executable
     from LOSAT runtime code, build scripts, feature code paths, or fallback
     paths.
   - Do not delegate unsupported, unported, or partially ported behavior to
     NCBI BLAST. If LOSAT does not implement a feature in Rust yet, it must
     fail fast with an explicit unsupported/unimplemented error and remain on
     the Rust porting backlog.
   - Do not link against, embed, or otherwise depend on NCBI BLAST code as a
     runtime implementation component. Reference the source; do not ship the
     behavior by calling out to NCBI.

3. Bit-perfect output parity is required.
   - Output must match NCBI BLAST+ exactly, apart from the recorded differences below and the
     statement of the
     program's version, which names LOSAT (`BLASTP (LOSAT 0.2.0)` where NCBI
     writes `BLASTP 2.17.0+`; `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 14):
     comparisons map NCBI's freezes through `LOSAT/src/wording.rs` (rule 8).
   - Do not simplify algorithms if it changes output.
   - Use the same floating-point precision as NCBI.
   - Approved project exception: for TBLASTX local `-s/--subject` searches,
     LOSAT must respect `--db-gencode` for subject translation/search/reporting
     for every non-default genetic code. This local-subject non-default
     `db_gencode` behavior is intentional even where NCBI BLAST+ local
     `-subject` semantics differ. Do not count those subject-genetic-code-only
     differences as LOSAT parity defects. This exception is narrow and does not
     permit any other deviation from NCBI timing, ordering, scoring, filtering,
     statistics, pruning, or output formatting.
   - Approved TBLASTN-only product decision (`PD-TLOSAN-LOCAL-GENCODE-32`):
     local `-subject` searches must apply the selected `-db_gencode` to subject
     translation, candidate search, HSP re-evaluation, scoring, statistics,
     coordinates, and `outfmt 0/6/7` reporting for all 27 NCBI `gc.prt`
     genetic-code IDs. The TBLASTN CLI must accept ID 32 even though the pinned
     NCBI BLAST+ CLI rejects it; verify ID 32 with a comparison-only NCBI C++
     API oracle using `FindGeneticCode(32)` through search and formatting.
     Reject invalid IDs explicitly. Differences from NCBI local `-subject`
     caused solely by honoring a non-default subject code are permitted; no
     difference in call timing, ordering, candidate rules, linking, filtering,
     statistical formulas, or formatting is permitted. This does not expand
     the TBLASTX exception or authorize NCBI as a runtime/build dependency.
   - Approved CLI exceptions outside the search results, for every program
     (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`; an exception approved since the record took fragments
     is summarised in its own fragment, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.d/<PR number>.md` in
     `docs/product_decisions/`, not appended here): with `-subject`, LOSAT honors `-num_threads` and does not print NCBI's
     two thread warnings; an allocation failure aborts (NCBI: "BLAST ran out of
     memory", exit 4); a write to a closed pipe, where NCBI is ended by SIGPIPE, ends as
     that format's failed write on standard output (outfmt 0-4 and 18: "BLAST failed to
     write output", exit 6, outfmt 0-4 abort where the alignments' flush fails; 5, 8, 9,
     11, 12, 15, 16 and 6/7/10 abort; SAM too: "BLAST failed to write output", exit 6), a
     closed pipe on standard error as NCBI's failed write there (the messages are lost
     and the run goes on), and a closed
     pipe that LOSAT's completed writes do not reach ends LOSAT with exit 0 (timing: a
     write fails only when it comes after the reader closes, and LOSAT makes up to 8 KiB
     of NCBI's writes together, so a short report is one write at the run's end, which
     succeeds when it lands before the close); a failed write of a report or a
     tool's output that NCBI ends with exit 0 (SAM's records, the writes after the
     formatter, where NCBI does not report a failed device), and a closed pipe that
     the tools' outputs meet, end with `BLAST failed to write output`, exit 6, as the
     searches do (exceptions 5, 9, 10 and 17 name any path not yet so);
     a standard output closed at the start (`>&-`), where NCBI's first write
     fails (outfmt 0 exit 6, outfmt 6/7 abort), is the `/dev/null` that the
     Rust runtime opens before `main`, so LOSAT discards the report and exits
     as the search ends; a `-query` or `-subject` whose name ends in `.gz`,
     `.bz2` or `.zst` is inflated before it is read (NCBI reads the file as
     text and stops at its first line; exception 8); exception 9 is withdrawn (PD 1.38:
     `losat rpsbproc`'s failed writes are NCBI's, but a run that NCBI ends with exit 0
     ends with exit 6, PD 1.50); a closed pipe in the tools' outputs and messages
     (`blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`,
     makeblastdb, `makembindex`, `makeprofiledb`, `rpsbproc`, `blastdb_aliastool`,
     `blastdbcheck`) and in every program's version and help texts ends the run at
     once with exit 6 (exception 10); on a terminal, the command line's
     `blastn` draws a progress bar on the standard error while it searches with `-num_threads` 2
     or more against two subjects or more and clears it when each batch's search ends; a standard
     error sent to a file or a pipe gets none of it (exception 11); messages use
     LOSAT's words, not NCBI's product or toolkit: `Please refer to the LOSAT user manual.`
     in place of `Please refer to the BLAST+ user manual.`, and NCBI's exception reports
     reduced to their messages (no `NCBI C++ Exception:`, thread, NCBI source path and line,
     `(<class>::<code>)` or C++ function; `(m_Pos = N)` reads `(position N)`), in standard
     error and in an archive's messages, while NCBI's diagnostic codes such as `(106.15)`
     and the message bodies stay NCBI's, except that a body that names an NCBI C++ function,
     method or class (or another name of NCBI's C++ Toolkit) reads in LOSAT's own words, one
     table in `LOSAT/src/wording.rs` (exception 12); the error prefixes read
     `LOSAT query/options error:`, `LOSAT engine error:`, `LOSAT database error:`,
     `LOSAT database creation error:`, `LOSAT options error:`, `LOSAT query error:` and
     `LOSAT indexed database error:` (NCBI's `BLAST ... error:` and `Indexed BLAST database
     error:`, same length), and wherever LOSAT states the running
     program's version it states LOSAT's: `BLASTP (LOSAT 0.2.0)` in a search output's
     header (outfmt 0 line 1, outfmt 7 `# BLASTP (LOSAT 0.2.0)`, `BlastOutput_version`,
     the XML2 and JSON `version`), `LOSAT 0.2.0` where NCBI writes `2.17.0+` alone (an
     archive's or strategy's `ident`, SAM `@PG VN:`), `0.2.0` in `-xmlhelp`'s
     `<version>`, `-version`'s and `-version-full`'s first line reading
     `<program>: 2.17.0+ compatible (LOSAT 0.2.0)` (the version NCBI's own line 1 states,
     exception 14, 「Q-VERLINE=A」), and in the descriptions of
     NCBI's frozen `-help` and `-xmlhelp` texts and rpsbproc's banner; the XML and JSON
     structure, DOCTYPE, namespaces and schema locations stay NCBI's (exception 14; one
     producer and one mapping, `LOSAT/src/wording.rs`). Errors raised after argument parsing, the outfmt 0 write
     failure ("BLAST failed to write output", exit 6), all other warnings, and
     every other byte of every search result must still match NCBI, apart from what the items below
     on NCBI's bugs (the number and place of a repeated message, for example), on damaged files and
     on hand-made input allow. Non-UTF-8
     file names and `.ncbirc` keys that change output are explicit rejections, not
     exceptions. `-version` and `-version-full*` (NCBI's forms, LOSAT's version and package),
     argument errors (NCBI's usage and messages, exit 1), `-help` and `-h` (NCBI's texts in
     LOSAT's words, since line RG item K4i-2b), `-help-full` (the text of `-help`;
     makeblastdb's also lists `-randomize`), and on the command line `-xmlhelp` (NCBI's XML
     without the options LOSAT refuses by name), `-logfile`, `-conffile` and `-dryrun`,
     run as in NCBI (README, NCBI C++ Toolkit options).
   - Approved exceptions for NCBI defects (`PD-LOSAT-NCBI-DEFECTS`; an exception approved since the
     record took fragments is summarised in its own fragment, `PD-LOSAT-NCBI-DEFECTS.d/<PR number>.md`
     in `docs/product_decisions/`, not appended here): where
     NCBI BLAST+ fails (a crash, a debug-only assumption, a read past a buffer)
     and LOSAT's result was shown to equal NCBI's output for a nearby input
     that does not reach the defect. BLASTN: a query chunk that NCBI would
     split again (CHUNK_SIZE/OVERLAP_CHUNK_SIZE; NCBI stops with a
     CCoreException) is searched once. BLASTN, TBLASTX and TBLASTN: outfmt 0
     titles made only of punctuation stop at the end of the string (NCBI
     reads past it and crashes), and so does the tabular first word of such a
     title for an `lcl|Subject_N` id of a database (version 1.10). BLASTP,
     PSIBLAST round 1 (BLASTP's search of a FASTA query; the Owner's
     decision of 2026-11-30, `Q-PSP1-R1=A`, version 1.142), TBLASTN and
     BLASTX (version 1.48 for the last two): a one-hit gapped
     start whose window of 11 letters passes the end of a sequence reads the
     letters past it as the sentinel (NCBI reads past its buffer and can
     crash; in the searches LOSAT runs that NCBI finishes under valgrind,
     NCBI's output equals LOSAT's). Taxid lists with `-db`: a taxid whose
     ancestors form a cycle (the root, its own parent in
     `taxonomy4blast.sqlite3`) expands to every taxid below it, each visited
     once (NCBI's recursive query does not end; LOSAT's `-taxids 1` equals
     NCBI's `-taxids` of the root's children). Seqid lists with `-db`: an
     accession stored under more than about 500 sequences of a version 5
     database selects its first sequence (NCBI's LMDB lookup fails with
     `Accessions to Oids lookup error`). TBLASTX: a cutoff whose quotient
     `K * searchsp / E` passes the range of a double keeps the finite cutoff of
     `ln K + ln searchsp - ln E` (NCBI's undefined conversion gives a cutoff of
     1; version 1.12). rpsbproc: PSSM-IDs of 2^31 and more are
     compared as signed 32-bit values without NCBI's `int` overflow, so every row
     of the data is found (version 1.13); a motif check that reads the stored list of
     motif positions past its end counts as failed (version 1.14); coordinate
     arithmetic that overflows NCBI's signed `int` (a hit, site or motif at 2^31,
     an XML coordinate of -2^31, protein and nucleotide queries alike) is computed
     as its mathematical value, NCBI's later conversions kept (version 1.26).
     An NCBI failure without a checkable valid result is an explicit rejection. One such
     failure is an approved exception all the same, by the Owner's decision of 2026-11-21:
     TBLASTX's linking of a query batch whose average query length is 0 against one subject,
     where NCBI's `Int4` sums overflow and it crashes, adds them in 64 bits
     (PD-LOSAT-NCBI-DEFECTS exception 20, version
     1.68); so do the ungapped linking of TBLASTX, TBLASTN and BLASTX of a short query against a
     short subject, whose expected length of 0 or less gives NCBI the same big-gap cutoff
     (`INT_MIN + 1`) and crash, with one subject or several (version 1.99, the Owner's decisions
     of 2026-11-24). A sequence that a seqid list keeps without a definition line is
     reproduced, not rejected: NCBI drops its hits at the
     Seq-aligns (a positive list, PD-LOSAT-NCBI-DEFECTS 1.32) or where its search
     fetches the subject again (a negative list, 1.34); this stands until a pull request changes
     it (next item). Approved
     difference: a `gb`, `emb` or `dbj` id prints the stored type, where NCBI's
     process-wide id table can print the type of another id of the same prefix,
     digit count and version (maintainer, 2026-10-21, for the tabular `sseqid`
     with `-db`; the other places accepted on 2026-11-02, PD-LOSAT-NCBI-DEFECTS 1.10).
     Approved difference: `losat rpsbproc` sorts with Rust's standard sort, so hits equal in
     E-value and bit score, and data rows of one key, keep their input order, where NCBI's
     `std::sort` leaves an order of its own (Owner, 2026-11-20, PD-LOSAT-NCBI-DEFECTS 1.67); a
     NaN E-value or bit score sorts after every number of its key (Owner-delegated, 2026-11-20).
   - NCBI's bugs need not be reproduced (Owner, 2026-10-10 on an overflow, 2026-12-30 for the
     whole of LOSAT). How LOSAT applies it is a work session's text, put to the Owner with pull
     request #2555 (`docs/decisions/OWNER_DECISIONS.d/2555.md`), in five steps:
     - Not a bug, and this list goes before the signs of one: seeds, extension, cutoffs,
       statistics and limits as NCBI's source means them, with a value that is taken from the
       whole query batch on purpose (TBLASTX links with the batch's average query length) and
       what follows from where NCBI cuts query batches and chunks; the hits that
       `-max_target_seqs` drops; tie orders, rounding, defined truncation, formats and layout,
       option checks and their errors; copies of one record (the same definition lines but for
       their tax ids, and the same letters) in one hit. These stay byte-identical. Where
       `-num_threads` changes NCBI's result, its one-thread result is the reference. An Owner's
       decision on a named case stands before this rule until the Owner changes it.
     - A bug is a result of NCBI BLAST+ 2.17.0 that is wrong for the user's input, where NCBI's
       source shows why: a wrong lookup or index makes it show, or compute with, the values,
       title, id or letters of another sequence or query (blastp `-comp_based_stats 1u` to `3u`
       take the next query's length); it gives values of one alignment that cannot all be true
       (2.000 % identity beside an E-value of 4.53e-119); it goes against what NCBI documents,
       and the source shows that the documented result was meant; it crashes, hangs or stops on
       sound input that NCBI's option checks accept, and the right result can be checked
       (`PD-LOSAT-NCBI-DEFECTS` rule 1); or it changes from run to run, with memory addresses,
       cache sizes, or the order or number of loads. The number and place of a message that is
       repeated at such loads are one: LOSAT writes it once for a sequence and query batch, or
       once a run where it is not about a sequence.
     - In a bug's place LOSAT writes the right result: a hit shows the record of the sequence it
       is aligned to, a query its own, and two different sequences are two hits. It ends with an
       error only where no right result can be told, and never writes output that is wrong in a
       new way.
     - Until a pull request changes a case, what LOSAT does today stands: the copies and the
       rejections that the PD records list are no defects. No new code copies a bug, and a copy
       that stands is taken out where that removes code.
     - A difference is recorded (`PD-LOSAT-NCBI-DEFECTS.d/`) and listed in the manual's
       differences page by the pull request that makes it, or that finds it on dev; without a
       record it is a discrepancy (rule 6). The pull request proves it: the cause in NCBI's
       source by path and lines (cited in the code, rule 4), the right value, and a run of NCBI's
       that gives it (for example the same input with unique ids). A reviewer who did not write
       it checks the proof. With that proof and check the pull request needs no further word of
       the Owner's. It waits for the Owner's merge where it changes an Owner's decision on a
       named case that the records on dev, before the pull request, do not mark as superseded, or
       where the reviewer doubts that the result is a bug. A difference whose cause is not found
       is a LOSAT defect.
   - A damaged file is refused (Owner, 2026-12-31; the wording is a work session's): a file cut
     short, or one whose bytes or structure its format does not allow (a checksum that does not match
     included). LOSAT does not copy what NCBI makes of the damage.
     - Not damage: text that NCBI's reader skips or takes with a warning (letters that are no
       residues in a FASTA file), and any file that NCBI's or LOSAT's own programs write in ordinary
       use, however unusual. What a killed run or a full disk leaves is damaged.
     - Damage in what a run reads for its result, a compressed input included, ends the run with an
       error and a nonzero exit code. The message names the file and says what to do. Where a report
       is already partly written, the run ends there.
     - Where only names beside the result are missing (`taxdb.bti` or `taxdb.btd` is damaged), the
       run writes one warning and goes on.
     - Damage is found where the damaged part is read. Add no check that reads a whole database first
       (`blastdbcheck` does that, and goes on writing NCBI's report of the damage). A run that never
       uses the damaged part need not notice it.
     - No new code copies NCBI on a damaged file. Code kept only for that is taken out in small pull
       requests of its own, after those that change the engines one by one for v0.3.0; code that
       sound files use too stays. Until then what LOSAT does today stands, and a copy of NCBI's
       result with exit code 0 is no finding. Other output that is silently wrong, a panic and a hang
       are defects: end them with an error.
     - Open no item, review finding or pull request because LOSAT's error, warning or messages differ
       from NCBI's there, or because NCBI itself fails there.
     - `docs/decisions/OWNER_DECISIONS.d/2584.md` says which earlier decisions on damaged files stand.
   - Hand-made input (Owner, 2026-12-29): a sound input that exists only because somebody edited it by
     hand (a hand-written archive, one Seq-id written twice on purpose, a test-only environment
     variable) need not match NCBI where LOSAT ends with an error and a nonzero exit code, where only
     the words or the order of messages differ, or where NCBI itself fails. Open no item, review
     finding or pull request for such a case. Output that differs with exit code 0, a panic and a hang
     stay defects there, except the right result in the place of a bug of NCBI (item above): end them
     with NCBI's output or with an error, whichever takes less code.
   - Input that ordinary use makes is neither damaged nor hand-made: one record in two databases
     searched together, two versions of a record in one file, one name for a gene and its protein, any
     command-line option, any file that NCBI's or LOSAT's own programs write, and what shows with a
     small `BATCH_SIZE` alone, since a large query file reaches it too.

4. NCBI references are mandatory for modifications.
   - Every code change must cite the NCBI C/C++ source it follows, by path and line numbers
     in the pinned tree, immediately above the Rust code:
     `// NCBI reference (598d8ae6): c++/<path>:<first>-<last>` (rpsbproc:
     `// NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/<path>:<lines>`).
   - Do not copy source text into comments, NCBI's included: cite the lines and say in your
     own words what the Rust code follows (maintainer, 2026-11-20).
     `scripts/ncbi_ref.py <file>[:<line>]` prints the cited lines from `$NCBI_SRC`.
   - Cite the code of any other project by `<project> <version>: <path>:<lines>`: GPL and
     LGPL code (libstdc++, glibc), Microsoft's sources, permissively licensed code (LMDB,
     Boost, BitMagic, Rust crates), and the copies of such code in NCBI's tree
     (`LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/...`; never "NCBI reference" for
     them). Use no GPL-mixed code: none taken from GPL or LGPL sources (libstdc++, glibc) or
     from Microsoft source whose license does not allow redistribution (maintainer,
     2026-11-20).
   - `LOSAT/tests/check_foreign_quotes.py` (CI `rust lint`) fails on source text in a
     comment, on an NCBI citation that does not name the pinned tree, and on a cited path or
     line range that is not in it (`LOSAT/tests/ncbi_source_lines.tsv`); it holds the one
     list of what in NCBI's tree is not NCBI's.
   - If you cannot add the NCBI reference, do not write the code.

5. No unauthorized features.
   - Never introduce functionality that does not exist in NCBI.
   - If a feature lacks an NCBI equivalent, delete it immediately.

6. Exhaustive difference resolution.
   - Identify and fix every discrepancy between LOSAT and NCBI BLAST, except the recorded
     differences of rule 3.
   - Patch every offender in one sweep, then fix compile issues.

7. No assumptions or guessing.
   - Read the NCBI source; never speculate.

8. Correct timing, order, and context.
   - Call algorithms at the exact same timing and order as NCBI.
   - Input/output data must match NCBI exactly, apart from the recorded differences of rule 3.
   - Frozen outputs are never rewritten. A row in which NCBI shows a bug (rule 3) no
     longer judges LOSAT: its expectation comes from an NCBI run of a near input, in a form that
     `LOSAT/tests/db_search_manifest/README.md` describes (`ncbi-near` where that run writes the
     same bytes, `ncbi-copies`), and the record of the difference shows NCBI's own output. A row of
     a damaged file that LOSAT refuses becomes a `losat-rejection` row in the pull request that
     changes it.
     The comparisons skip or replace only what their tools name: the CL tag of SAM's @PG line
     (OWNER_DECISIONS 7, `db_search_fixtures.strip_sam_cl`), the database lines of the approved
     TBLASTX `-db_gencode` rows (`check_losat.py` `normalize_database_lines`),
     the run directory and makeblastdb's time and path lines of the drop-in
     corpus (`dropin_corpus.py`), the `-out` and binary paths in captured stderr
     (`capture_outputs.py`), and one checkout-path prefix. The TBLASTN Stage G
     cases name inputs under the developer machine's checkout
     `/mnt/c/Users/genom/GitHub/LOSAT` (Owner 2026-11-05: replace the prefix
     when comparing): they run with a relative run root of the same length
     (outfmt 0 wraps the path at 68 columns), and the run root in their output
     and stderr is replaced by that prefix before hashing
     (`LOSAT/tests/frozen_paths.py`). That is the one replacement of a
     checkout-path prefix. LOSAT's words (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`
     exceptions 12 and 14: messages, error prefixes and the version statement of every
     output) are compared through one mapping of the freeze, the function that makes
     them: `losat_output_bytes` / `losat_bytes` of `LOSAT/src/wording.rs` (Rust tests:
     `losat::wording`, `temp_support::expected_losat_bytes`; Python harnesses:
     `LOSAT/tests/losat_wording.py`, which reads that file's constants, LOSAT's version
     from `LOSAT/Cargo.toml` and checks its samples,
     `LOSAT/tests/fixtures/wording/samples.tsv`; an ad-hoc comparison with an NCBI run:
     `python3 -I LOSAT/tests/losat_wording.py map-output <ncbi-output>`). A comparison of
     LOSAT's output with NCBI's, freeze or live run, without that mapping is a harness bug.

9. Algorithmic fidelity over aesthetics.
   - Do not refactor for readability if it changes logic.
   - Rust-specific deviations are allowed only to satisfy the memory model or
     performance while preserving behavior and Big O complexity.

10. Testing discipline.
   - Do not run "maybe helpful" tests while known NCBI divergences remain.
   - Run tests only when requested or after completing a parity sweep.

---

## Parity boundaries and regression targets

### Program and target boundaries
- PR 6 native certification has two non-interchangeable contracts under
  `PD-NCBI-PLATFORM-VARIANCE`: Gate A requires every LOSAT result to match the
  raw bytes of `LOSAT/tests/platform_native_v011_canonical.tsv` (the frozen
  PR 5 hashes with the approved Sakai output, PD 1.3; never edit a manifest in
  place, add a version), except that a case listed in
  `LOSAT/tests/frozen_mismatch_allowlist.json` (empty since 1.3) must match its
  listed actual output instead (the same bytes on every platform, reported as
  an allowed known mismatch; the manifest bytes then fail as a stale entry);
  Gate B requires
  each of six official NCBI searches to match its exact registered platform
  fingerprint in `LOSAT/tests/ncbi_platform_variance_v011.json` (Windows x64,
  macOS arm64, macOS x64 and Linux arm64; v0.1.0's file stays unedited). Never
  restore the old
  requirement that LOSAT equal platform-local NCBI bytes when those registered
  fingerprints differ. Native fingerprints never become LOSAT expected output,
  never authorize platform-specific LOSAT behavior, and never create a new
  parity exception. An unknown native fingerprint hard-fails and requires a new
  characterized authority version and review.
- Re-run current comparison fixtures before diagnosing BLASTN. Do not rely on
  old hit-count percentages or session notes. Start from one reproducible
  current fixture and the corresponding NCBI source path.
- BLASTP is secondary to TBLASTX and BLASTN. A current comparison fixture must
  prove the exact behavior being changed. Unsupported or incomplete BLASTP
  behavior must fail fast; never delegate it to external BLASTP.
- Wasm/threading work is implementation-level only. Plain `wasm32-wasip1` builds
  are intentionally serial; real command-Wasm threading requires the
  `wasm32-wasip1-threads` target and `wasm-threads` feature. Any native or Wasm
  work partitioning must reduce results back into the NCBI order.

### Resolved regression targets
- The TBLASTX long-sequence AP027131/AP027133 gencode-4 local `-subject` 2x-hit
  issue is resolved for the approved local-subject `db_gencode` behavior. Keep
  this as a regression fixture; do not reopen the old extension-boundary or
  reevaluation hypothesis without a new current diff.
- The short LC738874/LC738875 TBLASTX threshold sweep reached exact NCBI parity
  for hit counts, coordinates, E-values, and bit scores at `-evalue 10`, `100`,
  and `10000`. Do not create a generic active TBLASTX chaining issue unless a
  new fixture reproduces one.
- Chain member filtering remains a critical parity rule, not an open issue:
  filter `linked_set && !start_of_chain` during output, not during linking.

### Performance work boundaries
- External implementations such as DIAMOND may be read for data layout,
  scheduling, cache locality, and SIMD implementation ideas only. They are not
  parity or behavior authorities.
- Do not import DIAMOND-style spaced seeds, minimizers, frequency masking,
  sensitivity rounds, ungapped prefilters, or candidate-pruning heuristics into
  LOSAT unless NCBI BLAST has the same behavior for the same program/task.
- Performance changes must preserve the same candidate set, HSP construction,
  pruning, ordering, statistics, and formatting as NCBI. If a faster path cannot
  be proven byte-identical on the relevant fixtures, keep it disabled or remove
  it.
- Forbidden optimizations include approximations in mathematical calculations
  and skipping validation or edge-case handling.
- For performance paths, rule 8 ("Correct timing, order, and context") binds the
  values and the order that reach the output: work may run earlier, in another
  order or on other threads when every value and every decision the output
  depends on is the same, as in the default unit path of TBLASTX
  (`tblastx/x_pair_par.rs`: units of one subject searched in parallel, results put
  back in scan order). Owner approval 2026-10-15.
- Rule 9's "preserving ... Big O complexity" means not making it worse: a path
  may do less work than NCBI's, as the default incremental TBLASTX linking
  kernel (`sum_stats_linking/linking_incr.rs`) replaces NCBI's rescans with an
  index. Owner approval 2026-10-15.

### Speed-up switches (`LOSAT_X_*`)
- A speed-up that keeps every output byte lands on by default, in its own pull request: its
  `LOSAT_X_<NAME>` joins `STRICT_SET` in `LOSAT/src/utils/xswitch.rs` and the `export` block of
  `docs/agents/diagnostics.md` (both sorted), its entry there says since when and on what evidence,
  and `LOSAT_X_<NAME>=0` runs the previous path. Owner, 2026-10-17.
- A switch whose path runs only under a rule (input sizes, threads, options, memory) marks the
  decision with `x_reach!("LOSAT_X_<NAME>", own_path)`, never inside a per-hit loop, and adds its
  row to `LOSAT/tests/switch_reach_expected.tsv` (class `conditional`; `platform` for a CPU or
  target rule; `always` without a rule).
- Tests of both sides, narrow: a unit test compares the new function with the one `=0` runs in the
  same process (random and edge inputs, every field or table cell, not only what a report prints);
  an integration test compares the default's report with `=0`'s (and with the frozen NCBI bytes
  where the file has them) and shows that the new path ran (`LOSAT_X_REACH`, or a counter of the
  live path printed with `LOSAT_X_STATS` or `LOSAT_TIMING`).
- No run-time comparison modes: no `LOSAT_X_<NAME>SHADOW` or `...VERIFY` variable. A check of the
  new path against the old one is a unit test.
- Lifetime: a switch graduates at the first graduation round after it reaches `main`: on `dev` for 7
  days and in two full-set platform-checks runs (push to `main`, weekly or dispatch) in which every
  `outputs (<id>)` job and the cross-platform compare passed and no `cargo test (<id>)` job failed.
  One that became `always` counts from that change: its always-on form has to reach `main`. Each
  promotion to `main` is followed by one round (Owner, 2026-12-31); `python3
  scripts/graduation_round.py` lists the switches that are due.
  Graduation removes the variable and the tests' `=0` arms; an always-on switch also loses its
  previous code; a conditional or platform switch keeps its rule and fallback and moves to
  `GRADUATED` (its `x_reach!` marks and TSV row stay).
- A switch's tuning variables (`LOSAT_X_<NAME>MIN`, `..._POOL`, a value switch's number) become
  constants with their built-in values when the switch graduates. Diagnostic variables
  (`LOSAT_X_STATS`, `LOSAT_X_REACH`, `LOSAT_TIMING`; `docs/agents/diagnostics.md`) change no output
  and are not switches.

- A speed-up pull request's body names the structural cause the change removes (what allocates,
  copies, waits or rescans, and why), says whether the new form holds for every input, and lists the
  inputs where it does not with their ratios. A body that only says "X is slow" or "X uses memory"
  is not ready for review. Owner, 2026-10-27.
- No new conditional switch (a path that runs only under a rule) while these structural items are
  open: one lookup table per parallel unit in blastx and tblastx, and tblastn's OID-order hand-back
  waits (blastn's QBATCHPAR slots, each holding a lookup table and a query-batch copy, were removed
  on 2026-10-28). A rule-limited path lands only as a deadline fallback that its body names as such
  and the Owner approves. An Owner-delegated decision (a working session's choice under the
  Owner's standing delegation) is not that approval (Owner, 2026-11-05).
  Thresholds (`..MIN`, capacities, backoffs) and stacked variants of one loop are folded to one form
  per family before graduation freezes them as constants. Owner, 2026-10-27 (audit of #329-#553
  after #554 was closed).

### Benchmark target protocol
- Treat repository benchmark figures as compute-program benchmarks, not as
  biological interpretation or downstream bioinformatics analysis.
- While a long benchmark command is running, poll its status at ten-minute
  intervals to conserve agent/tool tokens. Short expected completions and
  immediate failure diagnosis are the only exceptions; do not busy-poll.
- The standard formal benchmark protocol is one untimed warmup followed by
  exactly three retained timed repetitions for every case and execution mode.
  Report the median and the full three-sample min-max range; never select the
  fastest sample. Add repetitions only when the user explicitly requests them
  or the three retained samples are demonstrably inconclusive.
- For NCBI BLAST+ execution-time measurements, prepare the subject with
  `makeblastdb` before timing and run every timed BLASTN, BLASTP, and TBLASTX
  search with `-db`. Exclude database-construction time from search wall time and
  retain the database-build command, version, input checksum, and elapsed time as
  separate provenance. Do not use `-subject` timings as multithreaded NCBI
  results: NCBI reduces local-subject searches to one thread.
- For hit-distribution figures, use NCBI `-subject` output for BLASTN and BLASTP,
  but use NCBI `-db` output for TBLASTX. TBLASTX database searches must pass the
  matching `-db_gencode`, including genetic code 4, so the plotted NCBI subject
  translation is comparable to LOSAT's intentional local-subject behavior.
- Keep timing targets and distribution targets in separately named outputs and
  metadata. Never relabel a local-subject NCBI output as a threaded timing or a
  BLASTN/BLASTP database output as the local-subject distribution oracle.

---

## Critical Parity Notes (TBLASTX)

- Sequence encoding: nucleotides are 2-bit packed; amino acids use NCBISTDAA with
  sentinel byte 0 (NULLB); BLOSUM62 is the scoring matrix.
- Local `-s/--subject` TBLASTX searches intentionally honor `--db-gencode` for
  translated subject search/reporting for every non-default genetic code. Do not
  use NCBI BLAST+ local `-subject` non-default `db_gencode` output as a failure
  oracle for that subject-genetic-code behavior; use NCBI as the oracle for all
  other behavior in the same run.
- Frame concatenation shares boundary sentinels; frame offset advances by
  `aa_len + 1`, not `aa_len + 2`.
- Offsets are frame-relative and 0-based on both sides: each subject frame is
  searched as its own sequence (`blast_engine.c:811-812`) and
  `s_AdjustInitialHSPOffsets` (`blast_gapalign.c:2384-2392`) subtracts the query
  context start; linking compares these offsets, never concatenated-buffer ones.
- Length adjustment asymmetry: query uses full adjustment, subject uses one third;
  effective search space uses full adjustment for both.
- Masking: SEG applies to query only; extension uses masked sequence while identity
  uses unmasked sequence.
- Subject frame sort order: negative frames come first (ascending frame value).
- Chain member filtering: filter `linked_set && !start_of_chain` during output,
  not during linking.
- Cutoff score capping: `min(BLAST_Cutoffs, gap_trigger, cutoff_score_max)`;
  tblastx uses `scale_factor = 1.0`.
- The per-subject cutoff update uses the search space
  `MIN(subject length, query context length) * subject length` with the
  untranslated (nucleotide) subject length, an amino-acid query frame length and
  no length adjustment (`blast_parameters.c:360-362`); with `-subject` it runs
  for each subject (`blast_engine.c:1439-1440`), with `-db` once, from the
  average subject length (`blast_engine.c:1372-1374`, `blast_parameters.c:233-234`).
  `cutoff_score_max` and E-values use the length-adjusted `eff_searchsp`.

---

## Critical Parity Notes (BLASTN)

- Query contexts: blastn uses plus and minus per query; context index is
  `q_idx * 2 + strand`, and context offset advances by `query_len + 1`.
- Total query length for interval tree and offsets is `2 * query_len + 1`.
- Subject is plus-only for blastn (no reverse-complement subject).
- Output coordinates must follow `Blast_HSPGetAdjustedOffsets` logic; when query
  is minus, flip subject coords while keeping internal subject offsets canonical.
- HSP pruning/comparisons use internal (contexted) offsets; adjust to output
  coords after pruning.
- Gapped DP x-drop uses `min(x_dropoff, ungapped_score)` for the trace cutoff.
- Hitlist pruning follows NCBI: trim by `max_hsps_per_subject`, then apply
  `min(hitlist_size, max_target_seqs)` with NCBI score/evalue ordering.
- `SCAN_RANGE_BLASTN` is 0 (no scan range for blastn tasks).
- Common-endpoint purge pass-1 uses `s_QueryOffsetCompareHSPs` tie-breaker
  (query/subject end DESC on score ties) to keep longer HSPs.
- Post-traceback filtering mirrors `blast_traceback.c`: re-sort by
  `ScoreCompareHSPs`, then interval-tree containment purge
  (`BlastIntervalTreeContainsHSP`).
- Re-evaluation uses canonical (plus) subject sequence even when output
  coordinates are on the minus strand.

---

## Debug/Diagnostics Environment Variables

The `LOSAT_TRACE_*`, `LOSAT_DEBUG_*`, `LOSAT_TIMING`, `LOSAT_DIAGNOSTICS` and related
variables are listed in [`docs/agents/diagnostics.md`](docs/agents/diagnostics.md).
A new diagnostic variable that no test, script or CI step sets is read through `utils/xdiag.rs` (the
`diagnostics` feature) and listed in `xdiag::NAMES` and in the "Diagnostic build" block of
docs/agents/diagnostics.md; one that
tests or scripts set is read directly, once per process when it sits on a per-subject or per-hit path,
unless a test changes it in its own process.

---

## Build, Lint, Format (from repo root)

```bash
cd LOSAT && cargo build --release
cd LOSAT && cargo test
cd LOSAT && cargo clippy
cd LOSAT && cargo fmt
python3 LOSAT/tests/run_checks.py          # the read-only checks of CI (`rust lint`), side by side
python3 LOSAT/tests/run_checks.py --tests  # the tests of the Python tools
```

A new check is a row of `CHECKS` in `LOSAT/tests/run_checks.py`; a new `test_*.py` file of
`LOSAT/tests/` or `tests/` needs no row (neither needs a workflow edit).

## Testing Expectations

- Use `$verify-ncbi-parity-and-speed` for parity, benchmark, native/Wasm, and
  release-evidence work (Claude Code: skill `verify-ncbi-parity-and-speed`).
- Ask the `ncbi_parity_auditor` custom agent for an independent read-only check
  before accepting a release-facing parity or performance claim (Claude Code:
  agent `losat-reviewer`, independent audit).
- Choose verification by what the change touches; Claude Code's tiers (quick,
  standard, full) are in the skill `losat-gates`. Rule 10 above governs parity test
  runs; `web/AGENTS.md` governs checks for application commits.
- Add unit tests for NCBI-ported functions, including edge cases and boundaries.
- Reference NCBI unit tests when available:
  `c++/src/algo/blast/unit_tests/`.
- Port the NCBI unit-test cases of a ported function one case at a time, inside the parity
  sweep of the module that owns it (rule 10). The test lives next to the implementation, in
  a sibling `<stem>_tests.rs` declared with
  `#[cfg(test)] #[path = "<stem>_tests.rs"] mod tests;` (no inline `#[cfg(test)] mod tests { ... }`
  in a `LOSAT/src` file: the published crate would carry it, and crates.io takes 10 MiB;
  `python3 LOSAT/tests/check_inline_test_modules.py --root . [--fix]` checks it and moves
  such a module, `--fix` after merging a dev that has one), with the line
  `// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/<dir>/<file>:<lines> <Case>`
  above it and a row in `docs/evidence/ncbi_unit_cases/LEDGER.tsv` (statuses: ported,
  partial, e2e, to-port, n-a, superseded; `python3 LOSAT/tests/ncbi_unit_case_ledger.py`).
  Do not add integration-test files under `LOSAT/tests/` for unit tests (an integration test sees
  only `pub` items, and each file adds to its suite's build) and do not make private items `pub`
  for a test. Cases that need the object manager, sequences fetched by id (GenBank, or a BLAST
  database as a data loader), or a program LOSAT lacks or an option it refuses (deltablast,
  rpstblastn, psiblast `-phi_pattern`, ...) are `n-a`; whole-search cases (bl2seq) become
  fixture rows, not unit tests.
- A new integration-test file `LOSAT/tests/<file>.rs` goes into its suite: its program's (`blastn`,
  `blastp`, `blastx`, `tblastn`, `tblastx`) or `common` (the command line, the output formats and
  shared parts): two lines in `LOSAT/tests/suites/<suite>.rs`; run it as
  `cargo test --test <suite> <file>::`. A file that changes the process environment or process-wide
  state (`set_var`, `remove_var`, `set_current_dir`, `set_hook`, `take_hook`, rayon's
  `build_global`, the global allocator `#[global_allocator]`) gets its own `[[test]]` in `LOSAT/Cargo.toml` instead, since the tests of a suite
  share one process; `tests/suite_layout.rs` checks both. An integration test reaches the engine
  through `losat::api` and the `losat` binary only (every other module is `pub(crate)`); a test of
  an engine item that `api` does not expose lives in the crate, as above. A new test file starts `losat`
  through `crate::support::losat()` (`LOSAT/tests/support`), not with its own `env!("CARGO_BIN_EXE_losat")` or an older
  `*_support` module; only the files that did so on dev may keep it (`check_support_module.py` compares with the base commit).
- Integration tests must compare output with NCBI BLAST+ and verify hit counts,
  bit scores, E-values, and coordinates, on real short and long sequences.
- NCBI BLAST+ execution is allowed only as a comparison oracle during testing
  and diagnostics; it must not be part of LOSAT's feature implementation,
  runtime execution, build pipeline, fallback handling, or unsupported-feature
  path.
- Hit-count deltas are a diagnostic only; if tracked, use <0.2% as a trend
  threshold, but acceptance still requires bit-perfect parity.

## Integration and Comparison Scripts

```bash
cd LOSAT/tests && bash run_comparison.sh
cd LOSAT/tests && bash run_all_tests.sh
bash tests/compare_self_tblastx.sh
bash tests/compare_long_sequences_debug.sh
```

---

## Repository Layout (Concise)

```
LOSAT/                     # Rust crate root: library `LOSAT`, command `losat`
├── Cargo.toml             # Test targets are listed by hand (`autotests = false`)
├── build.rs               # Writes NCBI's argument tables (build/ncbi_args.rs); wasm32 without `no-web-abi-v1`: sets `losat_web_abi_v1`; `wasm32-wasip1-threads`: sets `losat_wasi_threads` (the scripts that build the reactors link the start file)
├── src/
│   ├── lib.rs             # Module list; `api` is the public surface, the others are `pub(crate)` but the hidden `web_adapter` and `main_entry`
│   ├── main.rs            # The binary `losat`: calls `main_entry` (cli/main_entry.rs) and nothing else
│   ├── cli.rs             # CLI v2 boundary: NCBI's single-dash options and the top-level -help
│   ├── cli/main_entry.rs  # Command entry: blastn, blastp, blastx, tblastn, tblastx, psiblast, rpsblast, makeblastdb, blastdbcmd, rpsbproc
│   ├── cli/reader.rs      # NCBI's argument reader for the programs whose option types read its `Args` (`from_args`; all above but blastdbcmd, plus rpstblastn)
│   ├── common.rs          # Shared hit type, gap edit operations and the HSP comparators
│   ├── algorithm/         # One directory per program (blastn, blastp, blastx, tblastn, tblastx, psiblast) and common/
│   ├── api/               # Library API: FASTA records in memory, `run_collect`, `run_batches` (library surface plan)
│   ├── blastinput/        # Application layer, FASTA and compressed input, shared value parsers;
│   │                      # per-program args in `algorithm/<program>/args.rs`
│   ├── core/              # NCBI core/ ports shared by several programs (encoding, HSP lists, SEG, composition adjustment)
│   ├── stats/             # Karlin-Altschul (incl. composition lambda), Spouge, length adjustment and sum statistics
│   ├── report/            # Output formats: pairwise, tabular, XML, XML2, JSON, ASN.1 archive, SAM
│   ├── seqdb/             # Reader of BLAST database volumes (NCBI CSeqDB), for `-db`
│   ├── seqid/             # Seq-ids of database sequences (CSeq_id, deflines, id formatting)
│   ├── writedb/           # Writer of BLAST database volumes (NCBI CWriteDB) and `losat makeblastdb`
│   ├── blastdbcmd/        # `losat blastdbcmd`: -info and sequence retrieval
│   ├── rpsbproc/          # `losat rpsbproc`: NCBI's rpsbproc 0.5.1 (archives of rpsblast -outfmt 11, CDD data; protein queries: domain hits, sites, motifs; not yet nucleotide queries (PS16c) and XML input (PS16d))
│   ├── utils/             # DUST, SEG, WindowMasker, matrices, genetic codes, threading, switches (`xswitch`)
│   ├── sequence/          # Sequence storage and 2-bit packed nucleotides
│   ├── config/            # Scoring matrix and scoring specs (`ScoringMatrix`, `*ScoringSpec`)
│   ├── web_api.rs         # wasm32 only, not the WASI command line (`no-web-abi-v1`): Wasm ABI v1 exports and their dispatch to the programs
│   ├── web_v1_argv.rs     # ABI v1's frozen clap builder (wasm32 builds except the WASI command line, and its native tests), the only clap left: a new option reads `Args` in its type's `from_args`
│   ├── web_api/           # ABI v1 searches of BLASTN, BLASTP, TBLASTX and their input reader
│   └── web_adapter.rs     # Hidden façade: the engine items that web/adapter names, each named on its own
└── tests/
    ├── suites/            # Six test targets (five programs and common); each includes its files by `#[path]`
    ├── unit/              # Data only: `.tsv` files read by in-crate tests, NCBI reference outputs (`helpers/`)
    ├── *.rs               # Test files of the suites, and two targets of their own: `blastn_report_stream_api`, `thread_memory` (`suite_layout.rs` checks)
    ├── fixtures/ db_search/ blastdbcmd/ seqdb/ fasta/ ...   # Inputs and frozen NCBI outputs
    ├── *.py               # Gate scripts (fast regressions, platform checks, switch reach)
    └── *.sh               # Older comparison scripts (run_comparison.sh, run_all_tests.sh)
```

More comparison scripts live in `tests/` at the repo root.

```
web/                       # LOSAT Web (browser application)
├── AGENTS.md              # Rules for code under web/
├── adapter/               # Rust crate: Wasm ABI v2 over the LOSAT library (added in session S05)
└── app/                   # Vite + Vue 3 + TypeScript application

python/                    # pylosat: the Python binding of losat::api (PyO3, its own Cargo root)
├── AGENTS.md              # Rules for code under python/
├── src/                   # Rust crate: the extension module
├── pylosat/               # Python package
└── tests/                 # pytest, against the losat executable of the same commit
```

### Scope of these rules for `web/`

Code under `web/` follows [`web/AGENTS.md`](web/AGENTS.md) under
[`PD-LOSAT-WEB-APP-BOUNDARY`](docs/product_decisions/PD-LOSAT-WEB-APP-BOUNDARY.md).
Application code there must not compute or change BLAST behavior or compatibility
outputs; it therefore does not carry NCBI reference comments, and application features
permitted by that decision are not "unauthorized features" under requirement 5. Every
change under `LOSAT/`, including one made for LOSAT Web, remains subject to all the
requirements above.

### Scope of these rules for `python/`

Code under `python/` follows [`python/AGENTS.md`](python/AGENTS.md) under
[`PD-LOSAT-PYTHON-BINDING-BOUNDARY`](docs/product_decisions/PD-LOSAT-PYTHON-BINDING-BOUNDARY.md),
as `web/` does under its decision: it computes no BLAST behavior or compatibility output, so it
carries no NCBI reference comments, and what that decision permits there is not an "unauthorized
feature" under requirement 5. Every change under `LOSAT/`, including one made for the binding,
remains subject to all the requirements above.

---

## Evidence and Run Output

- `docs/evidence/` keeps summaries, scripts, and small records (manifests, hashes, short logs).
  Output of one run (a gate, sweep, capture, or benchmark) that is over 1 MiB in total or has
  over 100 files goes to a GitHub release asset with a manifest, not into the tree; the evidence
  directory keeps `README.md` (release, asset name, asset sha256, file count, bytes) and
  `MANIFEST.tsv` (path, bytes, sha256 per file). Owner, 2026-10-22: evidence that nothing reads
  goes to release assets (first release: `evidence-archive-20261022`). Files that code, tests,
  CI, scripts, or skills read stay in the tree.

---

## Entry Points

- CLI: `LOSAT/src/cli/main_entry.rs` (`main_entry`, which `LOSAT/src/main.rs` calls)
- TBLASTX engine: `LOSAT/src/algorithm/tblastx/blast_engine/run_impl.rs`
- BLASTN engine: `LOSAT/src/algorithm/blastn/blast_engine/run.rs`
- BLASTP engine: `LOSAT/src/algorithm/blastp/blast_engine.rs`
- rpsbproc: `LOSAT/src/rpsbproc/mod.rs` (`run`)

---

## Key References

### NCBI Source Locations
- Pinned NCBI C/C++ source: `satoshikawato/ncbi-blast` at commit
  `598d8ae6a72b923127ba2fbfaffd48e4c83bfbf4` (NCBI BLAST+ 2.17.0). The local
  checkout path is machine-specific (Claude Code: `$NCBI_SRC` in `CLAUDE.local.md`).

### NCBI Source Files (examples)
- `c++/src/algo/blast/core/aa_ungapped.c`
- `c++/src/algo/blast/core/link_hsps.c`
- `c++/src/algo/blast/core/blast_parameters.c`
- `c++/src/algo/blast/core/blast_query_info.c`
- `c++/src/algo/blast/core/blast_stat.c`
- `c++/src/algo/blast/core/greedy_align.c`
- `c++/src/algo/blast/core/blast_gapalign.c`

---

## Conventions and Porting Notes

- Match NCBI function names when porting (example: `s_BlastAaScanSubject` ->
  `s_blast_aa_scan_subject`).
- Keep NCBI terminology in comments: query_offset, subject_offset, context, frame.
- Use `#[inline]` for hot-path functions; use `unsafe` only when necessary and
  always add safety comments.
- Prefer `cargo fmt` and `cargo clippy` conventions for Rust style.
- Prefer explicit types over inference in public APIs.
- Explain every deviation from the NCBI implementation, and every performance
  optimization and why it is safe, in a code comment.
- Beyond citations (rule 4), safety comments and the public API's documentation, say in a new
  comment only why the code is as it is, briefly (Owner 2026-12-26); existing comments stay. The
  Rust source of a release's packages, their examples aside, has no other comments than those and
  license notices (`scripts/release_source.py`): the reasons are read in the repository, on the
  tag's parent.
- A line or stage ID (`DI-8f`, `SF S3`) or an Owner decision that the repository cites for the
  first time gets its row in the same pull request, in that pull request's own file next to the
  registry: `docs/decisions/LINE_IDS.d/<PR number>.md` or `docs/decisions/OWNER_DECISIONS.d/<PR number>.md`
  (open the draft pull request first to know its number; `docs/decisions/README.md`). A Product
  Decision's new entry goes the same way into `docs/product_decisions/<record>.d/<PR number>.md`
  (`docs/product_decisions/README.md`).

---

## Other Guidance Files (Reference Only)

- `CLAUDE.md`

`CLAUDE.md` imports this file; if they conflict, follow this file.

---

## Project Summary

LOSAT is a Rust reimplementation of NCBI BLAST targeting bit-perfect parity
(the version statement names LOSAT; rule 3).
Primary focus: TBLASTX and BLASTN. BLASTP support exists but remains secondary
and must be treated as ongoing parity/performance work unless the touched path is
covered by current comparison fixtures. The Rust crate root is `LOSAT/`.
Incomplete areas must not be filled by delegating to external NCBI BLAST
executables or libraries.
