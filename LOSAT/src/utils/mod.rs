// No NCBI counterpart: the searches of a byte string that the ports share (cited in the module).
pub(crate) mod byte_search;
// No NCBI counterpart: a call boundary that keeps a closure's code out of its caller.
pub(crate) mod call_boundary;
// No NCBI counterpart: decimal digits appended without `core::fmt` (cited in the module).
pub(crate) mod decimal;
pub mod dust;
pub mod entry_names;
// NCBI reference (598d8ae6): c++/src/util/format_guess.cpp (`CFormatGuess`, cited in the module).
pub(crate) mod format_guess;
// No NCBI counterpart: the files that a library session's open database was made from.
pub(crate) mod files_read;
pub mod genetic_code;
pub mod glibc_fma_libm;
// NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:331-334 (and the other calls of
// `lower_bound` named in the module): the position, asked in the order observed of
// `std::lower_bound`.
pub(crate) mod lower_bound;
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:252-262 (`CRpsMmappedFile`,
// cited in the module).
pub(crate) mod mapped_file;
pub mod matrix;
// No NCBI counterpart: whether the file system lets the process open a file, asked without the
// open (cited in the module).
#[cfg(unix)]
pub(crate) mod open_access;
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:95-99, 615-621 (a file name's bytes in
// NCBI's messages, cited in the module).
pub(crate) mod os_bytes;
// No NCBI counterpart: the C library's text of an operating system error, which NCBI's messages
// end with, as NCBI BLAST+ 2.17.0 wrote it on Linux (cited in the module).
pub(crate) mod os_error_text;
pub(crate) mod process_id;
// NCBI reference (598d8ae6): c++/include/util/random_gen.hpp:51-175,217-241
// NCBI reference (598d8ae6): c++/src/util/random_gen.cpp:98,215-264,287-309
pub(crate) mod random_gen;
// No NCBI counterpart: whether two names are one file where there are no inode numbers (WASI).
pub(crate) mod same_file;
pub mod seg;
mod seg_lnfact;
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:665-674 (`-randomize`, cited
// at `writedb::raw_source::RawSeqDbSource::new`): `std::shuffle` with a `std::mt19937`, in the
// order observed of NCBI's Linux builds.
pub(crate) mod std_shuffle;
// No NCBI counterpart: test plumbing; the tests' temporary directory and process id
// (`std::env::temp_dir()` and `std::process::id()` panic on WASI), a copy of a fixture database
// with a UTF8String title, the name NCBI's database reader gives such a directory
// (`test_dir::ncbi_dir`, cited there), and a path of NCBI's text from Linux as NCBI's code writes
// it on the platform (`test_dir::ncbi_platform_path`, cited there).
#[cfg(any(test, losat_fuzz))]
pub(crate) mod test_dir;
// No NCBI counterpart: test plumbing; the generators of the pseudorandom numbers that the tests
// make their inputs with (`random_tests::Random`).
#[cfg(test)]
pub(crate) mod random_tests;
// No NCBI counterpart: test plumbing; the reader of the recorded cases that the tests keep in
// `LOSAT/tests/unit/*_cases/*.tsv` (`case_file_tests::CaseFile`).
#[cfg(test)]
pub(crate) mod case_file_tests;
// No NCBI counterpart: test plumbing; a test thread's wait for a step of another thread, which
// gives up only after a minute and then fails the test (`thread_wait_tests::Signal`), for the
// thread-loop tests.
#[cfg(all(test, feature = "parallel"))]
pub(crate) mod thread_wait_tests;
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:177-188
pub mod threading;
pub mod winmask;
pub(crate) mod x87;
pub(crate) mod x_block;
pub(crate) mod x_frame;
pub(crate) mod x_hint;
pub(crate) mod x_kept;
pub mod x_logclone;
pub(crate) mod x_mapped;
pub(crate) mod x_order;
// No NCBI counterpart: the score-only packed-nucleotide X-drop kernel (cited in the module).
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
pub(crate) mod x_xdrop_ntso;
// No NCBI counterpart: where the arrays of a lookup table lie (cited in the module).
pub(crate) mod x_regions;
pub mod x_seg_trim_memo;
pub(crate) mod xahead;
// No NCBI counterpart: the board of a search's open look-ahead loops, whose indexes the pool's free
// threads evaluate (scheduling only, cited in the module).
#[cfg(feature = "parallel")]
pub(crate) mod xahead_board;
pub mod xdiag;
pub(crate) mod xdrop_simd;
pub(crate) mod xenv;
// No NCBI counterpart: the reports of a run's end, only where a variable asks for one (cited in
// the module).
pub(crate) mod xexit;
// No NCBI counterpart: item sets run by their owner and the pool's idle threads, no thread waiting
// in the pool (scheduling only, cited in the module).
pub(crate) mod xitems;
pub mod xreach;
pub mod xstats;
pub(crate) mod xswitch;
pub mod xtiming;
