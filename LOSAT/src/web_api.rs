use std::path::PathBuf;
use std::slice;
use std::sync::{Mutex, OnceLock};

// ABI v1's searches of BLASTN, BLASTP and TBLASTX (plan TD-1): the v1 layer makes its frozen
// checks of the request and reads its inputs with NCBI's reader (`v1_input`).
mod v1_blastn;
mod v1_blastp;
mod v1_input;
mod v1_tblastx;

use crate::algorithm::blastp::args::{BlastpCompBasedStats, BlastpSegSpec};
use crate::algorithm::{blastn, blastp, tblastn, tblastx};
use crate::report::archive::read::import::StrategyArgs;

static LAST_RESULT: OnceLock<Mutex<Vec<u8>>> = OnceLock::new();
static LAST_ERROR: OnceLock<Mutex<Vec<u8>>> = OnceLock::new();

fn last_result() -> &'static Mutex<Vec<u8>> {
    LAST_RESULT.get_or_init(|| Mutex::new(Vec::new()))
}

fn last_error() -> &'static Mutex<Vec<u8>> {
    LAST_ERROR.get_or_init(|| Mutex::new(Vec::new()))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:260-266
// Catch standard exceptions and report their message through `LOG_POST`.
// Preserve the Rust engine context and its underlying cause across the ABI.
// NCBI's texts that name NCBI's C++ Toolkit leave in LOSAT's words
// (`wording::internal_names_text`, PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12).
fn engine_error(err: anyhow::Error) -> String {
    crate::wording::internal_names_text(&format!("{err:#}")).into_owned()
}

fn set_result(bytes: Vec<u8>) {
    *last_result().lock().expect("result mutex poisoned") = bytes;
    last_error().lock().expect("error mutex poisoned").clear();
}

fn set_error(message: impl AsRef<str>) -> i32 {
    last_result().lock().expect("result mutex poisoned").clear();
    *last_error().lock().expect("error mutex poisoned") = message.as_ref().as_bytes().to_vec();
    -1
}

unsafe fn read_str<'a>(ptr: *const u8, len: usize, name: &str) -> Result<&'a str, String> {
    if ptr.is_null() {
        if len == 0 {
            return Ok("");
        }
        return Err(format!("{name} pointer is null"));
    }
    // Safety: JS passes pointers allocated in this module's linear memory along
    // with their byte lengths; null is handled above and UTF-8 is validated below.
    let bytes = slice::from_raw_parts(ptr, len);
    std::str::from_utf8(bytes).map_err(|err| format!("{name} is not valid UTF-8: {err}"))
}

fn parse_extra_args(raw: &str) -> Vec<&str> {
    raw.split('\0').filter(|value| !value.is_empty()).collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:36-37
//
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
fn web_outfmt_or_default(outfmt: &str) -> &str {
    if outfmt.trim().is_empty() {
        "6"
    } else {
        outfmt
    }
}

fn next_arg<'a>(args: &'a [&str], index: &mut usize, flag: &str) -> Result<&'a str, String> {
    *index += 1;
    args.get(*index)
        .copied()
        .ok_or_else(|| format!("{flag} requires a value"))
}

fn parse_num_threads_arg(value: &str, flag: &str) -> Result<usize, String> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/cmdline_flags.cpp:46-94
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
    value
        .parse()
        .map_err(|err| format!("{flag} parse error: {err}"))
}

/// `-searchsp` and `-dbsize` of ABI v1's BLASTN, TBLASTX and BLASTP, as the CLI reads them (added
/// on gbdraw's request, 2026-11-10: a comparison's E-values take the scale of its genomes). The
/// value is the CLI's own parser's, in the two spellings of the other options of ABI v1 (the next
/// word, or joined with `=`), and goes to the same field of the args structure as on the CLI.
/// `Ok(true)` when the word at `index` was one of them (the value is consumed); `Ok(false)` for
/// any other word.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:234-238
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2234-2236,2570-2572
fn take_search_space_arg(
    args: &[&str],
    index: &mut usize,
    searchsp: &mut Option<i64>,
    dbsize: &mut Option<i64>,
) -> Result<bool, String> {
    use crate::web_v1_argv::ncbi_int8;
    use crate::web_v1_argv::nonnegative_ncbi_int8;
    let flag = args[*index];
    let (name, joined) = match flag.split_once('=') {
        Some((name, value)) => (name, Some(value)),
        None => (flag, None),
    };
    let (target, parse): (&mut Option<i64>, fn(&str) -> Result<i64, String>) = match name {
        "-searchsp" => (searchsp, nonnegative_ncbi_int8),
        "-dbsize" => (dbsize, ncbi_int8),
        _ => return Ok(false),
    };
    let value = match joined {
        Some(value) => value,
        None => next_arg(args, index, flag)?,
    };
    *target = Some(parse(value).map_err(|err| format!("{name} parse error: {err}"))?);
    Ok(true)
}

// ABI v1's options start from the program's defaults on the command line (`StrategyArgs::defaults`),
// so that an option new there needs nothing here; each reader sets what v1 states otherwise.

/// v1's `-query`, `-subject` and `-out`: a request holds the sequences and takes the report, so the
/// three names are empty.
fn v1_paths() -> (PathBuf, Option<PathBuf>, Option<PathBuf>) {
    (PathBuf::new(), Some(PathBuf::new()), Some(PathBuf::new()))
}

fn parse_blastn_args(extra_args: &[&str]) -> Result<blastn::BlastnArgs, String> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/cmdline_flags.cpp:46-94
    let mut args = blastn::BlastnArgs::defaults().map_err(engine_error)?;
    (args.query, args.subject, args.out) = v1_paths();
    args.outfmt = "6".into();
    // The default of v1's two tasks, which v1 states.
    args.evalue = Some(10.0);

    let mut index = 0;
    while index < extra_args.len() {
        let flag = extra_args[index];
        if take_search_space_arg(extra_args, &mut index, &mut args.searchsp, &mut args.dbsize)? {
            index += 1;
            continue;
        }
        if let Some(value) = flag.strip_prefix("-task=") {
            args.task = value.to_string();
        } else if flag == "-task" {
            args.task = next_arg(extra_args, &mut index, flag)?.to_string();
        } else if flag == "-outfmt" {
            args.outfmt = next_arg(extra_args, &mut index, flag)?.into();
        } else if let Some(value) = flag.strip_prefix("-outfmt=") {
            args.outfmt = value.into();
        } else if flag == "-word_size" {
            args.word_size = v1_blastn_word_size(
                next_arg(extra_args, &mut index, flag)?
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-word_size=") {
            args.word_size = v1_blastn_word_size(
                value
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if flag == "-num_threads" {
            args.num_threads =
                parse_num_threads_arg(next_arg(extra_args, &mut index, flag)?, flag)?;
        } else if let Some(value) = flag.strip_prefix("-num_threads=") {
            args.num_threads = parse_num_threads_arg(value, flag)?;
        } else if flag == "-evalue" {
            // The forms that NCBI's CArg_Double reads, as the CLI (`blastn_evalue`).
            args.evalue = Some(
                crate::web_v1_argv::ncbi_double(next_arg(extra_args, &mut index, flag)?)
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-evalue=") {
            args.evalue = Some(
                crate::web_v1_argv::ncbi_double(value)
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else {
            return Err(format!("unsupported blastn argument for web API: {flag}"));
        }
        index += 1;
    }
    // Plan TD-1 (a fail-fast fix): the engine implements the tasks of the CLI only; v1
    // ran other names with LOSAT's own scoring, which NCBI does not use.
    if !matches!(args.task.as_str(), "megablast" | "blastn") {
        return Err(format!(
            "unsupported blastn task for web API: {}",
            args.task
        ));
    }

    Ok(args)
}

/// The v1 word size: plan TD-1 freezes v1, whose engine took a word size of 28 for the
/// megablast default and so gave `-task blastn -word_size 28` the blastn default (11).
fn v1_blastn_word_size(word_size: usize) -> Option<usize> {
    (word_size != 28).then_some(word_size)
}

fn parse_tblastx_args(extra_args: &[&str]) -> Result<tblastx::TblastxArgs, String> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/tblastx_args.cpp:66-118
    let mut args = tblastx::TblastxArgs::defaults().map_err(engine_error)?;
    (args.query, args.subject, args.out) = v1_paths();
    args.outfmt = "6".into();
    // `-seg`'s default (12 2.2 2.5) in v1's word.
    args.seg = "yes".into();

    let mut index = 0;
    while index < extra_args.len() {
        let flag = extra_args[index];
        if take_search_space_arg(extra_args, &mut index, &mut args.searchsp, &mut args.dbsize)? {
            index += 1;
            continue;
        }
        if flag == "-query_gencode" {
            args.query_gencode = next_arg(extra_args, &mut index, flag)?
                .parse()
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else if let Some(value) = flag.strip_prefix("-query_gencode=") {
            args.query_gencode = value
                .parse()
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else if flag == "-db_gencode" {
            args.db_gencode = next_arg(extra_args, &mut index, flag)?
                .parse()
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else if let Some(value) = flag.strip_prefix("-db_gencode=") {
            args.db_gencode = value
                .parse()
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else if flag == "-num_threads" {
            args.num_threads =
                parse_num_threads_arg(next_arg(extra_args, &mut index, flag)?, flag)?;
        } else if let Some(value) = flag.strip_prefix("-num_threads=") {
            args.num_threads = parse_num_threads_arg(value, flag)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2657-2660
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
        // Plan TD-1 freezes ABI v1, whose TBLASTX wrote only outfmt 6: it keeps rejecting
        // any other format with the error that it gave before the engine implemented
        // outfmt 0 and 7 (session S08).
        } else if flag == "-outfmt" {
            args.outfmt = crate::blastinput::value_parsers::tblastx_v1_outfmt(next_arg(
                extra_args, &mut index, flag,
            )?)?
            .into();
        } else if let Some(value) = flag.strip_prefix("-outfmt=") {
            args.outfmt = crate::blastinput::value_parsers::tblastx_v1_outfmt(value)?.into();
        } else if flag == "-evalue" {
            // The forms that NCBI's CArg_Double reads, as the CLI and v1's other programs
            // (`web_v1_argv::ncbi_double`; line RG item X-evalue-nan).
            args.evalue = crate::web_v1_argv::ncbi_double(next_arg(extra_args, &mut index, flag)?)
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else if let Some(value) = flag.strip_prefix("-evalue=") {
            args.evalue = crate::web_v1_argv::ncbi_double(value)
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else {
            return Err(format!("unsupported tblastx argument for web API: {flag}"));
        }
        index += 1;
    }

    // Plan TD-1 (a fail-fast fix): the code that the search takes, the last one given, has a table, as
    // v1's TBLASTN asks (`web_v1_argv`); the search would panic without it and end the engine.
    for (flag, id) in [
        ("-query_gencode", args.query_gencode),
        ("-db_gencode", args.db_gencode),
    ] {
        crate::utils::genetic_code::GeneticCode::try_from_id(id)
            .map_err(|err| format!("{flag} parse error: {err}"))?;
    }

    Ok(args)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:825-886
fn parse_blastp_comp_based_stats(value: &str) -> Result<BlastpCompBasedStats, String> {
    crate::algorithm::blastp::args::parse_comp_based_stats(value)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:386-407
fn parse_blastp_seg(value: &str) -> Result<BlastpSegSpec, String> {
    crate::blastinput::value_parsers::parse_seg_filtering(value)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastp_args.cpp:71-115
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:85-148
fn parse_blastp_args(extra_args: &[&str]) -> Result<blastp::BlastpArgs, String> {
    let mut args = blastp::BlastpArgs::defaults().map_err(engine_error)?;
    (args.query, args.subject, args.out) = v1_paths();
    args.outfmt = "6".into();

    let mut index = 0;
    while index < extra_args.len() {
        let flag = extra_args[index];
        if take_search_space_arg(extra_args, &mut index, &mut args.searchsp, &mut args.dbsize)? {
            index += 1;
            continue;
        }
        if let Some(value) = flag.strip_prefix("-task=") {
            args.task = value.to_string();
        } else if flag == "-task" {
            args.task = next_arg(extra_args, &mut index, flag)?.to_string();
        } else if flag == "-outfmt" {
            args.outfmt = next_arg(extra_args, &mut index, flag)?.into();
        } else if let Some(value) = flag.strip_prefix("-outfmt=") {
            args.outfmt = value.into();
        } else if flag == "-evalue" {
            // The forms that NCBI's CArg_Double reads, as the CLI and v1's other programs
            // (`web_v1_argv::ncbi_double`; line RG item X-evalue-nan).
            args.evalue = Some(
                crate::web_v1_argv::ncbi_double(next_arg(extra_args, &mut index, flag)?)
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-evalue=") {
            args.evalue = Some(
                crate::web_v1_argv::ncbi_double(value)
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if flag == "-threshold" {
            args.threshold = Some(
                next_arg(extra_args, &mut index, flag)?
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-threshold=") {
            args.threshold = Some(
                value
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if flag == "-word_size" {
            args.word_size = Some(
                next_arg(extra_args, &mut index, flag)?
                    .parse::<usize>()
                    .map_err(|err| format!("{flag} parse error: {err}"))?
                    .min(i32::MAX as usize) as i32,
            );
        } else if let Some(value) = flag.strip_prefix("-word_size=") {
            args.word_size = Some(
                value
                    .parse::<usize>()
                    .map_err(|err| format!("{flag} parse error: {err}"))?
                    .min(i32::MAX as usize) as i32,
            );
        } else if flag == "-num_threads" {
            args.num_threads = next_arg(extra_args, &mut index, flag)?
                .parse()
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else if let Some(value) = flag.strip_prefix("-num_threads=") {
            args.num_threads = value
                .parse()
                .map_err(|err| format!("{flag} parse error: {err}"))?;
        } else if flag == "-max_target_seqs" {
            args.max_target_seqs = Some(
                next_arg(extra_args, &mut index, flag)?
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-max_target_seqs=") {
            args.max_target_seqs = Some(
                value
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if flag == "-max_hsps" {
            args.max_hsps_per_subject = Some(
                next_arg(extra_args, &mut index, flag)?
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-max_hsps=") {
            args.max_hsps_per_subject = Some(
                value
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if flag == "-window_size" {
            args.window_size = Some(
                next_arg(extra_args, &mut index, flag)?
                    .parse::<usize>()
                    .map_err(|err| format!("{flag} parse error: {err}"))?
                    .min(i32::MAX as usize) as i32,
            );
        } else if let Some(value) = flag.strip_prefix("-window_size=") {
            args.window_size = Some(
                value
                    .parse::<usize>()
                    .map_err(|err| format!("{flag} parse error: {err}"))?
                    .min(i32::MAX as usize) as i32,
            );
        } else if flag == "-matrix" {
            args.matrix = Some(next_arg(extra_args, &mut index, flag)?.into());
        } else if let Some(value) = flag.strip_prefix("-matrix=") {
            args.matrix = Some(value.into());
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/cmdline_flags.cpp:93-94:
        } else if flag == "-gapopen" {
            args.gap_open = Some(
                next_arg(extra_args, &mut index, flag)?
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-gapopen=") {
            args.gap_open = Some(
                value
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if flag == "-gapextend" {
            args.gap_extend = Some(
                next_arg(extra_args, &mut index, flag)?
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if let Some(value) = flag.strip_prefix("-gapextend=") {
            args.gap_extend = Some(
                value
                    .parse()
                    .map_err(|err| format!("{flag} parse error: {err}"))?,
            );
        } else if flag == "-comp_based_stats" {
            let value = next_arg(extra_args, &mut index, flag)?;
            parse_blastp_comp_based_stats(value)?;
            args.comp_based_stats = value.into();
        } else if let Some(value) = flag.strip_prefix("-comp_based_stats=") {
            parse_blastp_comp_based_stats(value)?;
            args.comp_based_stats = value.into();
        } else if flag == "-seg" {
            let value = next_arg(extra_args, &mut index, flag)?;
            parse_blastp_seg(value)?;
            args.seg = Some(value.into());
        } else if let Some(value) = flag.strip_prefix("-seg=") {
            parse_blastp_seg(value)?;
            args.seg = Some(value.into());
        } else if flag == "-ungapped" {
            args.ungapped = true;
        } else if let Some(value) = flag.strip_prefix("-ungapped=") {
            args.ungapped = value.eq_ignore_ascii_case("true") || value == "1";
        } else if flag == "-use_sw_tback" {
            args.use_sw_tback = true;
        } else if let Some(value) = flag.strip_prefix("-use_sw_tback=") {
            args.use_sw_tback = value.eq_ignore_ascii_case("true") || value == "1";
        } else {
            return Err(format!("unsupported blastp argument for web API: {flag}"));
        }
        index += 1;
    }

    Ok(args)
}

fn run_pair(
    program: &str,
    query_fasta: &str,
    subject_fasta: &str,
    outfmt: &str,
    extra_args: &str,
) -> Result<Vec<u8>, String> {
    let mut extra = parse_extra_args(extra_args);
    let outfmt = web_outfmt_or_default(outfmt);
    extra.push("-outfmt");
    extra.push(outfmt);

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:485-651
    match program {
        "blastp" => {
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastp_args.cpp:71-115
            v1_blastp::run_web_pair(parse_blastp_args(&extra)?, query_fasta, subject_fasta)
                .map_err(engine_error)
        }
        "blastn" => v1_blastn::run_web_pair(parse_blastn_args(&extra)?, query_fasta, subject_fasta)
            .map_err(engine_error),
        "tblastx" => {
            v1_tblastx::run_web_pair(parse_tblastx_args(&extra)?, query_fasta, subject_fasta)
                .map_err(engine_error)
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:213-219
        // Added to ABI v1 on the Owner's request (2026-11-04): the CLI's parser and run over
        // the call's bytes (`tblastn::web`).
        "tblastn" => tblastn::web::run_pair(
            tblastn::web::parse_args(&extra).map_err(engine_error)?,
            query_fasta.as_bytes(),
            subject_fasta.as_bytes(),
        )
        .map_err(engine_error),
        other => Err(format!("unsupported LOSAT program: {other}")),
    }
}

#[no_mangle]
pub extern "C" fn losat_web_alloc(len: usize) -> *mut u8 {
    let mut buffer = Vec::<u8>::with_capacity(len);
    let ptr = buffer.as_mut_ptr();
    std::mem::forget(buffer);
    ptr
}

#[no_mangle]
pub unsafe extern "C" fn losat_web_dealloc(ptr: *mut u8, len: usize) {
    if ptr.is_null() {
        return;
    }
    // Safety: `ptr` must come from `losat_web_alloc(len)`, which creates a Vec
    // with capacity `len` and transfers ownership to the caller.
    drop(Vec::from_raw_parts(ptr, 0, len));
}

#[no_mangle]
pub unsafe extern "C" fn losat_web_run_pair(
    program_ptr: *const u8,
    program_len: usize,
    query_ptr: *const u8,
    query_len: usize,
    subject_ptr: *const u8,
    subject_len: usize,
    outfmt_ptr: *const u8,
    outfmt_len: usize,
    extra_args_ptr: *const u8,
    extra_args_len: usize,
) -> i32 {
    let program = match read_str(program_ptr, program_len, "program") {
        Ok(value) => value,
        Err(err) => return set_error(err),
    };
    let query = match read_str(query_ptr, query_len, "query FASTA") {
        Ok(value) => value,
        Err(err) => return set_error(err),
    };
    let subject = match read_str(subject_ptr, subject_len, "subject FASTA") {
        Ok(value) => value,
        Err(err) => return set_error(err),
    };
    let outfmt = match read_str(outfmt_ptr, outfmt_len, "outfmt") {
        Ok(value) => value,
        Err(err) => return set_error(err),
    };
    let extra_args = match read_str(extra_args_ptr, extra_args_len, "extra args") {
        Ok(value) => value,
        Err(err) => return set_error(err),
    };

    match run_pair(program, query, subject, outfmt, extra_args) {
        Ok(output) => {
            set_result(output);
            0
        }
        Err(err) => set_error(err),
    }
}

#[no_mangle]
pub extern "C" fn losat_web_result_ptr() -> *const u8 {
    last_result()
        .lock()
        .expect("result mutex poisoned")
        .as_ptr()
}

#[no_mangle]
pub extern "C" fn losat_web_result_len() -> usize {
    last_result().lock().expect("result mutex poisoned").len()
}

#[no_mangle]
pub extern "C" fn losat_web_error_ptr() -> *const u8 {
    last_error().lock().expect("error mutex poisoned").as_ptr()
}

#[no_mangle]
pub extern "C" fn losat_web_error_len() -> usize {
    last_error().lock().expect("error mutex poisoned").len()
}

#[no_mangle]
pub extern "C" fn losat_web_clear() {
    last_result().lock().expect("result mutex poisoned").clear();
    last_error().lock().expect("error mutex poisoned").clear();
}

#[cfg(test)]
#[path = "web_api_tests.rs"]
mod tests;
