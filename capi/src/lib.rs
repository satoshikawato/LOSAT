//! The C interface of `include/losat.h` over `losat::api`'s session. The header says what each
//! function does for its caller; here is how.
//!
//! - Reaches the engine through `engine::api` only, and computes and formats nothing of BLAST's
//!   (python/AGENTS.md, rules 1 to 5, hold here).
//! - Every function that runs code of the engine or frees its values is inside `catch_unwind`: a
//!   panic may not leave an `extern "C"` function (it would end the process).
//! - A session is behind a lock, as `api::Session` searches one call at a time.
//! - The result of a call, good or bad, is one value (`losat_result`), so there is no state of the
//!   library's or the thread's that holds "the last error".

#![warn(missing_docs)]
#![allow(non_camel_case_types)]

mod table;

use std::any::Any;
use std::ffi::{c_char, CStr};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::ptr;
use std::slice;
use std::sync::{Mutex, PoisonError};

use arrow_array::ffi::{FFI_ArrowArray, FFI_ArrowSchema};
use engine::api::{self, Error, HspRecord, Program, Search};

/// `losat_status`: 0 to 255 are exit statuses of the command line.
pub type losat_status = i32;

const OK: losat_status = 0;
/// The command line's exit status for its arguments and its inputs.
const ARGUMENTS: losat_status = 1;
/// A failure of the search whose exit status `api::Error` does not hold.
const SEARCH_FAILED: losat_status = 256;
/// A call that breaks a rule of the header.
const BAD_CALL: losat_status = 257;
/// A panic: a defect of LOSAT's.
const PANICKED: losat_status = 258;

/// `LOSAT_ABI_VERSION` of the header.
const ABI_VERSION: u32 = 1;

/// Bytes that a result owns.
#[repr(C)]
pub struct losat_bytes {
    data: *const u8,
    size: usize,
}

impl losat_bytes {
    const NONE: Self = Self {
        data: ptr::null(),
        size: 0,
    };

    fn of(bytes: &[u8]) -> Self {
        Self {
            data: bytes.as_ptr(),
            size: bytes.len(),
        }
    }
}

/// An open database and the search that its calls make.
pub struct losat_session(Mutex<Held>);

struct Held {
    search: Search,
    session: api::Session,
}

/// What a call gave.
#[derive(Default)]
pub struct losat_result {
    status: losat_status,
    message: Vec<u8>,
    diagnostics: Vec<u8>,
    reports: Vec<Vec<u8>>,
    hsps: Vec<HspRecord>,
}

impl losat_result {
    fn bad_call(message: impl Into<String>) -> Self {
        Self {
            status: BAD_CALL,
            message: message.into().into_bytes(),
            ..Self::default()
        }
    }

    fn failed(error: &Error) -> Self {
        let status = match error {
            Error::Argv(_) | Error::Input(_) => ARGUMENTS,
            _ => SEARCH_FAILED,
        };
        Self {
            status,
            message: error.message().to_vec(),
            ..Self::default()
        }
    }

    fn panicked(payload: &(dyn Any + Send)) -> Self {
        let text = payload
            .downcast_ref::<&str>()
            .copied()
            .or_else(|| payload.downcast_ref::<String>().map(String::as_str))
            .unwrap_or("no text");
        Self {
            status: PANICKED,
            message: format!("LOSAT panicked: {text}").into_bytes(),
            ..Self::default()
        }
    }
}

/// Runs `body`, hands its result to the caller and returns its status.
///
/// # Safety
/// `result` is null or a place for a pointer.
unsafe fn answer(
    result: *mut *mut losat_result,
    body: impl FnOnce() -> losat_result,
) -> losat_status {
    if result.is_null() {
        return BAD_CALL;
    }
    let given = catch_unwind(AssertUnwindSafe(body))
        .unwrap_or_else(|payload| losat_result::panicked(payload.as_ref()));
    let status = given.status;
    result.write(Box::into_raw(Box::new(given)));
    status
}

/// The text of a C string.
///
/// # Safety
/// `text` is null or a C string that lives as long as the returned text is used.
unsafe fn text<'a>(text: *const c_char, what: &str) -> Result<&'a str, losat_result> {
    if text.is_null() {
        return Err(losat_result::bad_call(format!("{what} is NULL")));
    }
    CStr::from_ptr(text)
        .to_str()
        .map_err(|_| losat_result::bad_call(format!("{what} is not UTF-8")))
}

/// The texts of an array of `count` C strings.
///
/// # Safety
/// `texts` is null or an array of `count` pointers that `text` takes.
unsafe fn words<'a>(
    texts: *const *const c_char,
    count: usize,
    what: &str,
) -> Result<Vec<&'a str>, losat_result> {
    if count == 0 {
        return Ok(Vec::new());
    }
    if texts.is_null() {
        return Err(losat_result::bad_call(format!("{what} is NULL")));
    }
    slice::from_raw_parts(texts, count)
        .iter()
        .map(|&word| text(word, &format!("a string of {what}")))
        .collect()
}

/// `LOSAT_ABI_VERSION` of the library.
#[no_mangle]
pub extern "C" fn losat_abi_version() -> u32 {
    ABI_VERSION
}

/// The version of LOSAT.
#[no_mangle]
pub extern "C" fn losat_version() -> *const c_char {
    static VERSION: &str = concat!(env!("CARGO_PKG_VERSION"), "\0");
    VERSION.as_ptr().cast()
}

/// Opens a database.
///
/// # Safety
/// The header's rules for the arguments.
#[no_mangle]
pub unsafe extern "C" fn losat_session_open(
    program: *const c_char,
    argc: usize,
    argv: *const *const c_char,
    database: *const c_char,
    session: *mut *mut losat_session,
    result: *mut *mut losat_result,
) -> losat_status {
    if !session.is_null() {
        session.write(ptr::null_mut());
    }
    answer(result, || {
        if session.is_null() {
            return losat_result::bad_call("session is NULL");
        }
        let arguments = || {
            Ok((
                text(program, "program")?,
                words(argv, argc, "argv")?,
                text(database, "database")?,
            ))
        };
        let (program, argv, database) = match arguments() {
            Ok(arguments) => arguments,
            Err(refused) => return refused,
        };
        let mut diagnostics = Vec::new();
        let opened = Program::parse(program)
            .and_then(|program| api::validate(program, &argv))
            .and_then(|search| {
                let session = api::open_session(&search, database, &mut diagnostics)?;
                Ok(Held { search, session })
            });
        let given = match opened {
            Ok(held) => {
                session.write(Box::into_raw(Box::new(losat_session(Mutex::new(held)))));
                losat_result::default()
            }
            Err(error) => losat_result::failed(&error),
        };
        losat_result {
            diagnostics,
            ..given
        }
    })
}

/// Runs `call` with the session, after the calls of other threads that came before.
///
/// # Safety
/// `session` is null or an open session.
unsafe fn in_session(
    session: *mut losat_session,
    result: *mut *mut losat_result,
    call: impl FnOnce(&mut Held) -> losat_result,
) -> losat_status {
    answer(result, || {
        let Some(session) = session.as_ref() else {
            return losat_result::bad_call("session is NULL");
        };
        // A call that panicked leaves the session usable (`api::session`'s "A call that fails"), so
        // a poisoned lock says nothing.
        let mut held = session.0.lock().unwrap_or_else(PoisonError::into_inner);
        call(&mut held)
    })
}

fn search(held: &mut Held, query: &[u8], formats: &[&str]) -> losat_result {
    let records = match api::read_input_records(&held.search, query, b"") {
        Ok(records) => records,
        Err(error) => return losat_result::failed(&error),
    };
    let bytes = |reports: Vec<api::Report>| reports.into_iter().map(|report| report.bytes);
    match held.session.run_collect_written(records.queries(), formats) {
        Ok(outcome) => losat_result {
            diagnostics: outcome.diagnostics,
            reports: bytes(outcome.reports).collect(),
            hsps: outcome.hsps,
            ..losat_result::default()
        },
        Err(failed) => losat_result {
            diagnostics: failed.diagnostics,
            reports: bytes(failed.reports).collect(),
            ..losat_result::failed(&failed.error)
        },
    }
}

/// Searches the open database.
///
/// # Safety
/// The header's rules for the arguments.
#[no_mangle]
pub unsafe extern "C" fn losat_session_search(
    session: *mut losat_session,
    query: *const c_char,
    query_size: usize,
    format_count: usize,
    formats: *const *const c_char,
    result: *mut *mut losat_result,
) -> losat_status {
    in_session(session, result, |held| {
        let query: &[u8] = match (query.is_null(), query_size) {
            (_, 0) => b"",
            (true, _) => return losat_result::bad_call("query is NULL"),
            (false, size) => slice::from_raw_parts(query.cast(), size),
        };
        match words(formats, format_count, "formats") {
            Ok(formats) => search(held, query, &formats),
            Err(refused) => refused,
        }
    })
}

/// Closes the database.
///
/// # Safety
/// `session` is null or an open session that no other call uses.
#[no_mangle]
pub unsafe extern "C" fn losat_session_close(session: *mut losat_session) {
    if !session.is_null() {
        let _ = catch_unwind(AssertUnwindSafe(|| drop(Box::from_raw(session))));
    }
}

/// Why the call failed.
///
/// # Safety
/// `result` is null or a result.
#[no_mangle]
pub unsafe extern "C" fn losat_result_message(result: *const losat_result) -> losat_bytes {
    match result.as_ref() {
        Some(result) => losat_bytes::of(&result.message),
        None => losat_bytes::NONE,
    }
}

/// What the command line writes to its standard error beside the message.
///
/// # Safety
/// `result` is null or a result.
#[no_mangle]
pub unsafe extern "C" fn losat_result_diagnostics(result: *const losat_result) -> losat_bytes {
    match result.as_ref() {
        Some(result) => losat_bytes::of(&result.diagnostics),
        None => losat_bytes::NONE,
    }
}

/// A report.
///
/// # Safety
/// `result` is null or a result.
#[no_mangle]
pub unsafe extern "C" fn losat_result_report(
    result: *const losat_result,
    index: usize,
) -> losat_bytes {
    match result.as_ref().and_then(|result| result.reports.get(index)) {
        Some(report) => losat_bytes::of(report),
        None => losat_bytes::NONE,
    }
}

/// The HSPs as an Arrow struct array.
///
/// # Safety
/// `result` is null or a result; `schema` and `array` are null or places for a value.
#[no_mangle]
pub unsafe extern "C" fn losat_result_hsps(
    result: *const losat_result,
    schema: *mut FFI_ArrowSchema,
    array: *mut FFI_ArrowArray,
) -> losat_status {
    let Some(result) = result.as_ref() else {
        return BAD_CALL;
    };
    if schema.is_null() || array.is_null() || result.status != OK {
        return BAD_CALL;
    }
    match catch_unwind(AssertUnwindSafe(|| table::of_records(&result.hsps))) {
        Ok(Ok((values, of_type))) => {
            schema.write(of_type);
            array.write(values);
            OK
        }
        _ => PANICKED,
    }
}

/// Frees a result.
///
/// # Safety
/// `result` is null or a result.
#[no_mangle]
pub unsafe extern "C" fn losat_result_free(result: *mut losat_result) {
    if !result.is_null() {
        let _ = catch_unwind(AssertUnwindSafe(|| drop(Box::from_raw(result))));
    }
}

#[cfg(test)]
mod tests;
