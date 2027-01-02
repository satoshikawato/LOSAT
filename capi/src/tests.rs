//! The boundary at a panic, which no input of the C program makes.

use std::ffi::CString;
use std::fs;
use std::ptr;

use super::*;

const PROTEIN: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

unsafe fn bytes(bytes: losat_bytes) -> Vec<u8> {
    slice::from_raw_parts(bytes.data, bytes.size).to_vec()
}

#[test]
fn a_panic_is_a_status_and_the_session_searches_on() {
    let dir = std::env::temp_dir().join(format!("losat-capi-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let database = dir.join("db");
    let fasta = format!(">s1\n{PROTEIN}\n");
    let argv = [
        "-dbtype",
        "prot",
        "-title",
        "t",
        "-out",
        database.to_str().unwrap(),
    ];
    let mut none = std::io::sink();
    api::run_makeblastdb(&argv, &mut fasta.as_bytes(), &mut none, &mut Vec::new()).unwrap();

    let program = CString::new("blastp").unwrap();
    let name = CString::new(database.to_str().unwrap()).unwrap();
    let format = CString::new("6").unwrap();
    let formats = [format.as_ptr()];
    let query = format!(">q1\n{PROTEIN}\n");
    unsafe {
        let (mut session, mut result) = (ptr::null_mut(), ptr::null_mut());
        let opened = losat_session_open(
            program.as_ptr(),
            0,
            ptr::null(),
            name.as_ptr(),
            &mut session,
            &mut result,
        );
        assert_eq!(
            opened,
            OK,
            "{:?}",
            String::from_utf8(bytes(losat_result_message(result)))
        );
        losat_result_free(result);
        let report = || {
            let mut result = ptr::null_mut();
            let (data, size) = (query.as_ptr().cast(), query.len());
            let status =
                losat_session_search(session, data, size, 1, formats.as_ptr(), &mut result);
            assert_eq!(status, OK);
            let report = bytes(losat_result_report(result, 0));
            losat_result_free(result);
            report
        };
        let before = report();
        assert!(before.starts_with(b"q1\ts1\t100.000\t"));

        // With the session's lock held, as a panic of the engine's comes.
        let status = in_session(session, &mut result, |_| panic!("a {}", "defect"));
        assert_eq!(status, PANICKED);
        assert_eq!(
            bytes(losat_result_message(result)),
            b"LOSAT panicked: a defect"
        );
        let mut schema = FFI_ArrowSchema::empty();
        let mut array = FFI_ArrowArray::empty();
        assert_eq!(losat_result_hsps(result, &mut schema, &mut array), BAD_CALL);
        losat_result_free(result);

        assert_eq!(report(), before);
        losat_session_close(session);
    }
    fs::remove_dir_all(&dir).unwrap();
}
