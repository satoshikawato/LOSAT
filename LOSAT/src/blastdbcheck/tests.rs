//! The rows of `tests/fixtures/blastdbcheck` whose output depends on the time-seeded random sample
//! (`seed` not `-` in `cases.tsv`): run in the process with NCBI's seed (`run_seeded`), their lines
//! of the sample test against NCBI's. The other lines of these rows depend on the run's directory
//! and environment, which the fixture test (`tests/blastdbcheck_fixtures.rs`) controls for every
//! other row.

use std::ffi::OsString;
use std::path::Path;

/// The directory that stands for `<RUN>`: its `in` is the fixtures' base databases.
fn run_dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdb_aliastool")
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:300-306
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:85-97
/// A line of the sample test of NCBI's report from Linux as NCBI's code writes it on this platform:
/// the name of the volume that starts it (`GetDBNameList` of a volume that `FindVolumePaths`
/// gives, its name's separators the platform's: `FixDelimiters`) in the platform's form
/// (`ncbi_platform_path`).
fn on_this_platform(line: Vec<u8>) -> Vec<u8> {
    let line = String::from_utf8(line).unwrap();
    let (volume, rest) = line.split_once(" / ").unwrap();
    let volume = crate::utils::test_dir::ncbi_platform_path(volume);
    format!("{volume} / {rest}").into_bytes()
}

/// The lines of the sample test (`/ Sample: `) of a report.
fn sample_lines(report: &[u8]) -> Vec<Vec<u8>> {
    report
        .split(|&byte| byte == b'\n')
        .filter(|line| line.windows(11).any(|w| w == b" / Sample: "))
        .map(<[u8]>::to_vec)
        .collect()
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:609-656
#[test]
fn the_seeded_rows_draw_ncbis_sample() {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdbcheck");
    let table = std::fs::read_to_string(fixtures.join("cases.tsv")).unwrap();
    let run = run_dir();
    let run_text = run.to_str().unwrap();
    // The run's directory as LOSAT's report names it, in the platform's form.
    let run_name = crate::utils::test_dir::ncbi_platform_path(run_text);
    let mut checked = 0;
    for row in table.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = row.split('\t').collect();
        let (id, seed, args) = (fields[0], fields[3], fields[4]);
        if seed == "-" {
            continue;
        }
        let words: Vec<OsString> = args
            .split_whitespace()
            .map(|word| OsString::from(word.replace("../../in", &format!("{run_text}/in"))))
            .collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        super::run_seeded(&words, seed.parse().unwrap(), &mut out, &mut err);
        let got: Vec<Vec<u8>> = sample_lines(&out)
            .into_iter()
            .map(|line| {
                String::from_utf8(line)
                    .unwrap()
                    .replace(&run_name, "<RUN>")
                    .into_bytes()
            })
            .collect();
        let want: Vec<Vec<u8>> =
            sample_lines(&std::fs::read(fixtures.join(format!("ncbi/{id}.out"))).unwrap())
                .into_iter()
                .map(on_this_platform)
                .collect();
        assert!(!want.is_empty(), "{id}: no sample lines in NCBI's report");
        assert_eq!(
            got,
            want,
            "{id}: LOSAT's report {}\nerrors {}",
            String::from_utf8_lossy(&out),
            String::from_utf8_lossy(&err)
        );
        checked += 1;
    }
    assert_eq!(checked, 4, "the seeded rows");
}

/// A `-db` or `-dir` that is not UTF-8 is read by its bytes, as NCBI's `std::string`: the name
/// that is not found is written as it was given.
#[cfg(unix)]
#[test]
fn a_name_that_is_not_utf8_is_read_by_its_bytes() {
    use std::os::unix::ffi::OsStringExt;
    let name = b"no_such_d\xe9".to_vec();
    let run = |key: &str| {
        let words = vec![OsString::from(key), OsString::from_vec(name.clone())];
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = super::APP.run_with(&words, &mut std::io::empty(), &mut out, &mut err);
        (status, out, String::from_utf8_lossy(&err).into_owned())
    };
    let (status, out, err) = run("-db");
    assert_eq!(status, 1, "{err}");
    let line = [
        b"  [ERROR] could not find all volume or alias files referenced in ".as_slice(),
        &name,
        b", [skipped]\n",
    ]
    .concat();
    assert!(out.windows(line.len()).any(|w| w == line), "{err}");
    let (status, out, err) = run("-dir");
    assert_eq!(status, 0, "{err}");
    assert!(
        out.windows(19).any(|w| w == b"Testing 0 volume(s)"),
        "{err}"
    );
}
