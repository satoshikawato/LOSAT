//! The library API: a search of FASTA records in memory, with the command line's options and
//! the command line's output bytes.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/ (`CLocalBlast`, `CSearchResultSet`); the plan
//! is `docs/losat_library_surface_plan.md`.
//!
//! # Use
//!
//! ```no_run
//! use losat::api::{read_fasta, run_collect, validate, Inputs, Program, Role};
//!
//! # fn main() -> Result<(), losat::api::Error> {
//! // Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
//! let query = read_fasta(Program::Blastp, Role::Query, b">q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n")?;
//! let subject = read_fasta(Program::Blastp, Role::Subject, b">s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n")?;
//! let search = validate(Program::Blastp, &["-evalue", "1e-5", "-num_threads", "2"])?;
//! let outcome = run_collect(&search, Inputs::new(&query, &subject), &["6", "0"])?;
//! // outcome.reports[0].bytes: the outfmt 6 rows; outcome.hsps: one record per HSP;
//! // outcome.query_stats: the search space and Karlin-Altschul values of each query.
//! for query in outcome.queries() {
//!     for subject in query.subjects() {
//!         println!("{} {}: {} HSPs", query.q_idx, subject.s_idx, subject.hsps.len());
//!     }
//! }
//! # Ok(()) }
//! ```
//!
//! A BLAST database in place of the subject records (the command line's `-db`, found on the
//! `BLASTDB` search path):
//!
//! ```no_run
//! # use losat::api::{read_inputs, run_collect, validate, Error, Inputs, Program};
//! # fn use_it(fasta: &[u8]) -> Result<(), Error> {
//! let search = validate(Program::Blastn, &["-taxids", "9606", "-evalue", "1e-5"])?;
//! let (query, _) = read_inputs(&search, fasta, b"")?;
//! let outcome = run_collect(&search, Inputs::database(&query, "core_nt"), &["6"])?;
//! # Ok(()) }
//! ```
//!
//! Many queries, one of NCBI's query batches in memory at a time:
//!
//! ```no_run
//! # use losat::api::{run_batches, Error, Inputs, Search};
//! # fn use_it(search: &Search, inputs: Inputs<'_>) -> Result<(), Error> {
//! let batches = run_batches(search, inputs)?;
//! let total = batches.query_count();
//! for batch in batches {
//!     let batch = batch?;
//!     println!("{} of {total} queries, {} HSPs", batch.query_indices.end, batch.hsps.len());
//!     // Leaving the loop stops the search: no further batch is searched.
//! }
//! # Ok(()) }
//! ```
//!
//! Many searches of one database, which is opened once:
//!
//! ```no_run
//! # use losat::api::{open_session, read_input_records, validate, Error, Program};
//! # fn use_it(fastas: &[&[u8]]) -> Result<(), Error> {
//! let search = validate(Program::Blastp, &["-evalue", "1e-5"])?;
//! let mut session = open_session(&search, "swissprot", &mut std::io::stderr())?;
//! for fasta in fastas {
//!     let records = read_input_records(&search, fasta, b"")?;
//!     let outcome = session.run_collect(records.queries(), &["6"])?;
//!     println!("{} HSPs", outcome.hsps.len());
//! }
//! // Dropping the session closes the database.
//! # Ok(()) }
//! ```
//!
//! # Contract
//!
//! - The options are one argv, parsed by the command line's parser ([`validate`]). The inputs
//!   (`-query`, `-subject`, `-db`), the output file and the output format are not options here:
//!   the records come from [`read_fasta`] in an [`Inputs`] (or, for blastn, from
//!   [`PackedRecords`], which hold them in less memory), a database by its name
//!   ([`Inputs::database`]), the formats are arguments of [`run_collect`] and [`run`](run()).
//!   [`validate`] holds an argv for either kind of subject; the search of the inputs fails with
//!   the parser's message on an option of the other kind (`-subject_loc` excludes a database,
//!   `-taxids` needs one).
//! - Each report of [`run_collect`] is byte for byte what the command line writes to `-out` for
//!   that `-outfmt` alone, with the inputs' names where the command line shows its file names.
//!   [`Report`] tells where each HSP lies in its bytes. The HSP records ([`HspRecord`]) are the
//!   engine's values: each number that names a `-outfmt` column is the column's value for the
//!   HSP's row, not rounded, and each id the column's bytes ([`Id`]). Text to show is read
//!   from a report, never formatted here.
//! - An E-value is a value of the whole search, not of the pair: the same pair has another
//!   E-value among other subjects. [`QueryStats`] holds what fixed it, and `-dbsize` or
//!   `-searchsp` fix it across searches.
//! - The search messages of each query (a query of no letters or of `N` only, an `O` replaced by
//!   `X`) are [`Outcome::query_messages`] and [`Batch::query_messages`], one value per message
//!   ([`QueryMessage`]), in the words of the query's warning in the diagnostics. A query that was
//!   not searched has no statistics ([`Outcome::query_stats`]); its message
//!   ([`Outcome::messages_of`]), where NCBI has one, says why. One searched without a hit has
//!   statistics, and may have a message too.
//! - A search writes nothing to the process's standard output or error and never ends the
//!   process; the command line's warnings come back as `Outcome::diagnostics`, its errors as
//!   [`Error`], whose message is made from the command line's text for the same failure by the
//!   rules that [`Error`] states (a search's NCBI message keeps its newlines, and an input's, a
//!   tool's and that of a start that ends the program lose their last ones; LOSAT's own refusals
//!   have no `Error: `; text that a search writes before the failure is not in it). What a call
//!   wrote before its error, the bytes of each report and the diagnostics, is what the writers of
//!   [`run()`] hold when it returns the error: [`run_collect_written`] and
//!   [`run_batches_written`] return it with the error, as a [`Failed`] (the batches write no
//!   report, and an error of their query batch size from the environment, `BATCH_SIZE` or
//!   blastn's `CHUNK_SIZE`, comes without the run's warnings that `run` writes before it; a
//!   `Failed` displays as its error and is a `std::error::Error` over it, so
//!   `?` takes it into a `Box<dyn std::error::Error>`), and a batch that fails leaves its own in
//!   [`Batches::failed_diagnostics`]; [`run_collect`] and [`run_batches`] return the error alone.
//! - `-num_threads` is an option like any other, checked as on the command line. A search of
//!   two or more threads builds its own thread pool for the call and cannot start from inside
//!   a Rayon worker; one of one thread can. Searches may run on several threads of a process at
//!   once; each has its own pool and its own outputs.
//! - A call that searches a database opens it once: the searches of its formats, a format's or an
//!   archive's run alone and its query batches ([`run_batches`]) read that one opening, as the
//!   command line's run reads one opening for all its query batches. A search that is refused right
//!   after its opening, before it starts, can close the database; the call's next search then opens
//!   it again.
//! - A [`Session`] ([`open_session`]) keeps the database open between calls. The opening makes the
//!   application start, checks the options and opens the database, and fails there with the
//!   message of [`run`](run()). Each call searches its [`Queries`] and gives what the function of its
//!   name gives for the same search, database and queries: [`Session::run`],
//!   [`Session::run_collect`], [`Session::run_to_file`] and [`Session::batches`], with the `_written`
//!   forms. The messages about the registry files come once, with the opening; those of the options
//!   and of the database come with every call, and `-logfile`'s file is appended to by the opening
//!   and by each call. The registry files and the environment settings that the start reads
//!   (`BLASTDB`) are those of the opening, as is the working directory of a relative database
//!   name; a relative directory in `BLASTDB` follows the process's working directory where its
//!   files are asked for. The variables that a search reads (`BATCH_SIZE`) are read by each
//!   call; of the `LOSAT_X_*` switches some are, others once in a process. An option that only some
//!   queries or formats refuse fails in the calls that refuse it, not in the opening. A call that
//!   finds a file of the database changed on disk, or that follows one in which the system refused
//!   a file, opens the database again. With `-dryrun` no database is opened. The calls run one at a
//!   time, each with its own thread pool.
//! - The environment variables that the command line reads (`LOSAT_X_*` performance switches,
//!   which change no output; the diagnostic variables of `docs/agents/diagnostics.md`) are read
//!   here too. Each search call runs NCBI's application start at its beginning, as the command
//!   line runs it at its own: it reads the registry files (`.ncbirc`, the program's `.ini` or the
//!   file of `-conffile`) and NCBI's environment settings, which the search reads where the
//!   command line reads them: to find a database (`BLASTDB`), and where NCBI's library looks one
//!   up itself (blastn's `-window_masker_taxid`, the taxonomy database of the organism report of
//!   outfmt 18 and of the plural taxonomy names (`sscinames`, `scomnames`, `sblastnames`,
//!   `sskingdoms`), and the file of a `-matrix` that NCBI's tables do not have: tblastx, blastx
//!   `-ungapped`). Every search reads the query batch and archive settings (`BATCH_SIZE`,
//!   `ARCHIVE_FORMAT`, ...) as the command line does, of a database or of records.
//! - The start's messages about the registry files go where the command line writes them (the
//!   call's diagnostics stand for its standard error), `-logfile`'s file gets what the command line
//!   writes there (with tblastx, rpsblast and rpstblastn, the messages and the errors of its run
//!   too, which are then not in the call's diagnostics), and a start that ends the command line's
//!   program is an [`Error::Search`] with its text. The registry and environment settings that the
//!   command line refuses after its start (an entry or a variable that LOSAT does not take) are the
//!   call's [`Error::Search`] then, with the command line's text after `Error: `, whatever the
//!   call's inputs. With `-dryrun` ([`Search::dry_run`]) a call ends after the start, the settings
//!   and the parse of the argv with the call's kind of subject (`-subject_loc` with a database
//!   fails as without `-dryrun`): no record or `-outfmt` value is read, no report is written
//!   ([`resolve_database`], which searches nothing, finds the database all the same). The versions
//!   and `-xmlhelp`, whose texts only the command line writes, are refused ([`validate`]); the
//!   tools print the versions. [`validate`] parses the argv without the start, which runs with each
//!   search: an argv that the parser refuses makes no `-logfile` file (the command line's start has
//!   made it before its parser's error), and one whose start ends the command line's program before
//!   its arguments are read (a missing `-conffile` file) and that the parser refuses too (two
//!   `-conffile`) gets the parser's error there. As any error, one of the start carries its message
//!   alone: any start messages before it are in the call's diagnostics, which [`run()`] has written
//!   to its writer and [`run_collect_written`] and [`run_batches_written`] return with the error
//!   ([`Failed`]); [`run_collect`] and [`run_batches`] return the error alone.
//! - [`run_batches`] searches one of NCBI's query batches at a time: the host reports progress
//!   between batches and stops the search by not asking for the next one. Any search call stops
//!   inside a batch with a [`StopSignal`] ([`Inputs::stop`], and [`Queries::stop`] of a session's
//!   call), and gives [`Error::Stopped`]. A run that ends with exit status 0 and no message in a
//!   batch (a database header record that ends before NCBI's read enters its elements) ends with
//!   that batch: it carries no HSPs and its diagnostics.
//! - The records are read before the search. [`read_inputs`] reads every query record or fails
//!   with the reader's error ([`Error::Input`]) before any report. [`read_input_records`] keeps
//!   the query records read before a reader error and the error ([`QueryEnd`]), and a search of
//!   them ([`InputRecords::inputs`], [`Inputs::query_end`]) ends with that error where the
//!   command line does: in the query batch that reads the record, after the reports of the
//!   batches before (and, with `-out`, after making the file, as [`run_to_file`] makes it where
//!   the command line makes `-out`). A subject's reader error fails the reading, as the command
//!   line reads every subject before the first query. Subject records of
//!   one weak id family (an accession with and without a version, a name with and without an
//!   accession) and records of a first word with a range are read, as NCBI's reader reads them,
//!   and searched for every format, except that a format whose report makes a title for a record
//!   without one (outfmt 0 to 5, 13 to 16 and 18, and psiblast's archive with `-phi_pattern`)
//!   refuses such a pair with an untitled record, and an untitled query whose id matches a record
//!   of a pair; [`Program::Blastn`], [`Program::Blastp`], [`Program::Blastx`] and
//!   [`Program::Tblastx`] refuse neither, as they show every record as itself.
//! - Outfmt 13 and 14 write side files next to their report, so they come through
//!   [`run_to_file`] only; a report in memory has no place for them (the in-memory search under
//!   the API, `local_blast`, takes a receiver of them, `OutputSink::Files`, which LOSAT Web gives).
//! - [`Program::Psiblast`] is the search of LOSAT's `psiblast`, with its rounds
//!   (`-num_iterations`) and the formats it writes: the reports hold every round as the command
//!   line writes them, each HSP record its round ([`HspRecord::round`]) and each query the
//!   statistics of each round and whether its rounds converged ([`QueryRounds`],
//!   [`QueryHits::rounds`]). Its PSSM files (`-out_pssm`, `-out_ascii_pssm`, with
//!   `-save_pssm_after_last_round` and `-save_each_pssm`) are written where the command line
//!   writes them, with the argv's names: `-save_each_pssm` numbers them over the call, and over
//!   the batches of [`run_batches`] as over the command line's run; a call of [`run`](run()) or
//!   [`run_collect`] whose formats take two searches and that writes them is refused (outfmt 11
//!   after a tabular or pairwise format shares that format's search, except with outfmt 18 in the
//!   call, a PHI-BLAST pattern, one round of FASTA queries with `-save_pssm_after_last_round`, or a
//!   PSSM or alignment query against subject records).
//! - [`Program::Deltablast`] is the search of LOSAT's `deltablast`, with psiblast's rounds, records
//!   and PSSM files. The domain hits of `-show_domain_hits` are in the reports only, neither in the
//!   HSP records nor in the statistics, and its outfmt 11 shares no other format's search.
//! - [`Program::Rpsblast`] and [`Program::Rpstblastn`] search a database of profiles, so their
//!   subject is a database only
//!   ([`Inputs::database`]): subject records fail with the parser's message, as `-subject` does on
//!   the command line.
//! - A PSSM query of psiblast and tblastn (the command line's `-in_pssm`) is an input:
//!   [`Inputs::pssm`] and [`Inputs::pssm_database`] name the file, which the search reads; its one
//!   query is the PSSM's sequence, query 0 of the results, in one batch of [`run_batches`].
//! - A query alignment of psiblast (the command line's `-in_msa`) is an input the same way:
//!   [`Inputs::msa`] and [`Inputs::msa_database`] name the alignment file, which the search reads
//!   as the command line reads it, errors included; its one query is the alignment's master,
//!   query 0 of the results, in one batch of [`run_batches`]. `-msa_master_idx` and
//!   `-ignore_msa_master` are options of the argv ([`validate`] takes them; a search of other
//!   inputs fails with the parser's message, as the command line does without `-in_msa`).
//! - psiblast's PHI-BLAST pattern (the command line's `-phi_pattern FILE`) is an input too:
//!   [`Inputs::phi_pattern`] gives the pattern file's bytes, which the search reads as the command
//!   line reads the file; round 1 reports one result per pattern occurrence of the query, and
//!   each of its HSP records names its occurrence ([`HspRecord::occurrence`]).
//! - The API writes no search strategy file either: every program refuses
//!   `-export_search_strategy` ([`validate`]); the command line writes it.
//!   A search strategy file is an input of the API: [`Search::read_strategy`] reads its bytes (the
//!   command line's `-import_search_strategy FILE`, through the same import), [`Inputs::strategy`]
//!   gives the queries and the subjects (or the database) that it carries, and
//!   `-import_search_strategy` in an argv is refused ([`validate`]).
//! - The tools have functions of their own: [`run_makeblastdb`] builds databases and
//!   [`run_blastdbcmd`] reads them; [`run_dustmasker`] and [`run_segmasker`] are the maskers of
//!   low-complexity regions (nucleotide, protein), [`run_windowmasker`] the masker of
//!   over-represented nucleotide regions, [`run_convert2blastmask`] the converter of lower case
//!   masks, [`run_makembindex`] the writer of megablast indices, [`run_makeprofiledb`] the builder
//!   of databases of profiles, [`run_blastdb_aliastool`] the writer of alias files and binary id
//!   lists, [`run_blastdbcheck`] the check of databases, [`run_blast_formatter`] the formatter of
//!   BLAST archives and [`run_rpsbproc`] the finder of the conserved domains in rpsblast's results:
//!   the command line's words, with the caller's reader and writers for its standard streams.
//!
//! # Items
//!
//! - The program: [`Program`], [`describe`](describe()), [`Description`], [`Parameter`],
//!   [`ValueKind`]
//! - The inputs: [`read_input_file`], [`read_fasta`], [`read_inputs`], [`read_input_records`],
//!   [`Role`], [`FastaRecord`], [`PackedRecords`], [`Inputs`], [`InputRecords`], [`QueryEnd`],
//!   [`QueryError`]
//! - The options: [`validate`], [`Search`], [`API_OWNED`], [`Strategy`]
//! - The database of a search before it runs: [`resolve_database`], [`ResolvedDatabase`],
//!   [`Molecule`]
//! - The search: [`run_collect`], [`run_collect_written`], [`run`](run()), [`run_to_file`],
//!   [`run_batches`], [`run_batches_written`], [`StopSignal`]
//! - The session: [`open_session`], [`Session`], [`Queries`]
//! - The results: [`Outcome`], [`Batches`], [`Batch`], [`Report`], [`HspRecord`], [`Id`],
//!   [`QueryStats`], [`QueryRounds`], [`QueryMessage`], [`MessageSeverity`], [`Strand`],
//!   [`QueryHits`], [`SubjectHits`], [`TableRow`], [`TableRowText`]
//! - The columns of `-outfmt 6` that the records do not hold, with [`Batches::with_columns`]:
//!   [`Columns`], [`Column`], [`ColumnValues`], [`ColumnData`], [`TextColumn`]
//! - The tools: [`run_makeblastdb`], [`run_blastdbcmd`], [`run_dustmasker`], [`run_segmasker`],
//!   [`run_windowmasker`], [`run_convert2blastmask`], [`run_makembindex`],
//!   [`run_makeprofiledb`], [`run_blastdb_aliastool`], [`run_blastdbcheck`],
//!   [`run_blast_formatter`], [`run_rpsbproc`]
//! - The failures: [`Error`], [`Failed`]
//! - The engine's version: [`VERSION`]

pub(crate) mod alone;
mod batches;
mod columns;
mod describe;
pub(crate) mod error;
#[cfg(any(test, losat_fuzz))]
pub(crate) mod exercise_tests;
mod id;
pub(crate) mod input;
pub(crate) mod packed;
mod parts;
// The shared local search entry of the command line and the web ABIs: each program's `run_local`
// and the routing of its outputs. It speaks the engine's types, so it stays outside the API.
pub(crate) mod held;
pub(crate) mod local_blast;
mod program;
mod resolve;
mod run;
mod search;
mod session;
pub(crate) mod start;
pub(crate) mod strategy;
pub(crate) mod tools;
mod view;

pub use crate::record::FastaRecord;
pub use crate::report::query_warnings::MessageSeverity;
pub use crate::report::subject_scores::{TableRow, TableRowText};
pub use batches::{run_batches, run_batches_written, Batch, Batches};
pub use columns::{Column, ColumnData, ColumnValues, Columns, TextColumn};
pub(crate) use describe::parameters as described_parameters;
pub use describe::{describe, Description, Parameter, ValueKind};
pub use error::Error;
pub use id::Id;
pub use input::{
    read_fasta, read_input_file, read_input_records, read_inputs, InputRecords, Inputs, QueryEnd,
    QueryError, Role,
};
pub use packed::PackedRecords;
pub use program::Program;
pub use resolve::{resolve_database, Molecule, ResolvedDatabase};
pub(crate) use run::{report_counts_of, search_database, search_groups};
pub use run::{
    run, run_collect, run_collect_written, run_to_file, Failed, HspRecord, Outcome, QueryMessage,
    QueryRounds, QueryStats, Report, Strand,
};
pub use search::{validate, Search, API_OWNED};
pub use session::{open_session, Queries, Session};
pub use strategy::Strategy;
pub use tools::{
    run_blast_formatter, run_blastdb_aliastool, run_blastdbcheck, run_blastdbcmd,
    run_convert2blastmask, run_dustmasker, run_makeblastdb, run_makembindex, run_makeprofiledb,
    run_rpsbproc, run_segmasker, run_windowmasker,
};
pub use view::{QueryHits, SubjectHits};
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
pub use crate::utils::stop::StopSignal;

// NCBI reference (598d8ae6): c++/include/algo/blast/api/version.hpp:49-57
/// The version of the engine: what `losat --version` prints after the name.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
