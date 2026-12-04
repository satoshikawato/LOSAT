//! `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET` and `SERIAL_VERIFY_DATA_WRITE` are ignored
//! at any value (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` approved exception 16): every program keeps
//! NCBI BLAST+ 2.17.0's default ASN.1/XML data checks, producing the same exit status, stdout and
//! stderr as when those variables are unset.

use std::ffi::OsStr;
use std::fmt::Debug;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const READ: &str = "SERIAL_VERIFY_DATA_READ";
const GET: &str = "SERIAL_VERIFY_DATA_GET";
const WRITE: &str = "SERIAL_VERIFY_DATA_WRITE";

/// Representative values that change NCBI BLAST+'s checks (`NO`, `never`, `DefValue_Always`,
/// `ALWAYS`) alongside keeping/unknown values (`YES`, `""`).
const IGNORED_VALUES: [&str; 6] = ["NO", "never", "DefValue_Always", "ALWAYS", "YES", ""];

/// A directory of its own for one test.
fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat-serial-verify-read-{tag}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// One run of `losat <args>` from `LOSAT/` without the variables that change a run, plus
/// `variable`; the registry is the empty directory `dir`.
fn losat<S: AsRef<OsStr>>(dir: &Path, args: &[S], variable: Option<(&str, &str)>) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("NCBI_")
            || text.starts_with("SERIAL_")
            || text == "BLASTDB"
        {
            command.env_remove(&name);
        }
    }
    command
        .env("NCBI_CONFIG_PATH", dir)
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(args)
        .stdin(Stdio::null());
    if let Some((name, value)) = variable {
        command.env(name, value);
    }
    command.output().expect("run LOSAT CLI")
}

/// The output without makeblastdb's clock (its "current time" and "seconds" lines).
fn clocked(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes)
        .lines()
        .filter(|line| !line.contains("current time") && !line.contains(" seconds"))
        .collect::<Vec<_>>()
        .join("\n")
}

/// Checks that every `(name, value)` in `pairs` produces the same `(status, stdout, stderr)` as
/// `unset` (after `clocked`), calling `reset` before each run.
fn assert_same_as_unset<S: AsRef<OsStr> + Debug>(
    dir: &Path,
    args: &[S],
    unset: &Output,
    pairs: &[(&str, &str)],
    reset: &dyn Fn(),
) {
    for &(name, value) in pairs {
        reset();
        let run = losat(dir, args, Some((name, value)));
        assert_eq!(
            (
                run.status.code(),
                clocked(&run.stdout),
                clocked(&run.stderr)
            ),
            (
                unset.status.code(),
                clocked(&unset.stdout),
                clocked(&unset.stderr)
            ),
            "{args:?} {name}={value}"
        );
    }
}

/// Asserts that `variable` set to every value in [`IGNORED_VALUES`] produces the exact same
/// `(status, stdout, stderr)` as when unset, without any refusal.
fn assert_ignored<S: AsRef<OsStr> + Debug>(
    dir: &Path,
    args: &[S],
    variable: &str,
    expect_ok: bool,
    reset: &dyn Fn(),
) {
    reset();
    let unset = losat(dir, args, None);
    if expect_ok {
        assert_eq!(unset.status.code(), Some(0), "{args:?}");
    } else {
        assert_ne!(unset.status.code(), Some(0), "{args:?}");
    }
    let pairs: Vec<(&str, &str)> = IGNORED_VALUES
        .iter()
        .map(|&value| (variable, value))
        .collect();
    assert_same_as_unset(dir, args, &unset, &pairs, reset);
}

/// PSSM inputs that fail NCBI's default read/get checks or write checks (`-outfmt 5`, `-outfmt 11`)
/// run identically whether `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET`, or
/// `SERIAL_VERIFY_DATA_WRITE` is set or unset.
#[test]
fn pssm_runs_ignore_serial_verify_data_variables() {
    let dir = temp_dir("pssm");
    let valid = std::fs::read_to_string("tests/fixtures/db_search/db.ps.asn.rnd.6.asn").unwrap();
    assert_eq!(valid.matches("    numRows 28,\n").count(), 1);
    let norows = dir.join("norows.asn");
    std::fs::write(&norows, valid.replacen("    numRows 28,\n", "", 1)).unwrap();
    let annotated = std::fs::read_to_string("tests/fixtures/pssm/d3a_o03_annot_seqtable.asn")
        .expect("the D3a feature table fixture");
    let columns =
        "columns { { header { field-id partial }, data bit-bvector { size 1, data '80'H } }, \
         { header { field-id partial }, data bit-bvector { size 1, data '80'H } } }";
    assert_eq!(annotated.matches(columns).count(), 1);
    let get = dir.join("get.asn");
    std::fs::write(
        &get,
        annotated.replacen(
            columns,
            "columns { { header { field-id ext }, data string { \"v\" } } }",
            1,
        ),
    )
    .unwrap();
    let one = std::fs::read_to_string("tests/fixtures/pssm/ps9_one.xml").unwrap();
    let xml_rows = "      <Pssm_numRows>28</Pssm_numRows>\n";
    assert_eq!(one.matches(xml_rows).count(), 1);
    let norows_xml = dir.join("norows.xml");
    std::fs::write(&norows_xml, one.replacen(xml_rows, "", 1)).unwrap();
    let (norows, get) = (norows.to_str().unwrap(), get.to_str().unwrap());
    let norows_xml = norows_xml.to_str().unwrap();
    let psiblast = |pssm: &str, outfmt: &str| {
        [
            "psiblast",
            "-db",
            "tests/db_search/paja",
            "-in_pssm",
            pssm,
            "-comp_based_stats",
            "0",
            "-outfmt",
            outfmt,
            "-num_threads",
            "1",
        ]
        .map(String::from)
    };
    assert_ignored(
        &dir,
        &psiblast("tests/fixtures/pssm/d3a_c20_missing.asn", "6"),
        READ,
        false,
        &|| {},
    );
    assert_ignored(&dir, &psiblast(norows, "6"), READ, false, &|| {});
    assert_ignored(&dir, &psiblast(norows_xml, "6"), READ, false, &|| {});
    assert_ignored(&dir, &psiblast(get, "0"), GET, false, &|| {});
    // `SERIAL_VERIFY_DATA_WRITE` is also ignored on `-outfmt 5` and `-outfmt 11` (no refusal),
    // including a PSSM with a list element stated as `NULL` (produces NCBI's default exit-255
    // error identically to when the variable is unset).
    assert_ignored(
        &dir,
        &psiblast("tests/fixtures/db_search/db.ps.asn.rnd.6.asn", "5"),
        WRITE,
        true,
        &|| {},
    );
    assert_ignored(
        &dir,
        &psiblast("tests/fixtures/db_search/db.ps.asn.rnd.6.asn", "11"),
        WRITE,
        true,
        &|| {},
    );
    let hist_ids = dir.join("d3b_hist_ids.asn");
    let mut hist_ids_bytes = Vec::new();
    flate2::read::GzDecoder::new(
        std::fs::File::open("tests/fixtures/pssm/d3b_hist_ids.asn.gz").unwrap(),
    )
    .read_to_end(&mut hist_ids_bytes)
    .unwrap();
    std::fs::write(&hist_ids, &hist_ids_bytes).unwrap();
    assert_ignored(
        &dir,
        &psiblast(hist_ids.to_str().unwrap(), "11"),
        WRITE,
        false,
        &|| {},
    );
    let tblastn = |pssm: &str| {
        [
            "tblastn",
            "-db",
            "tests/db_search/tslice",
            "-in_pssm",
            pssm,
            "-outfmt",
            "6",
            "-num_threads",
            "1",
        ]
        .map(String::from)
    };
    assert_ignored(
        &dir,
        &tblastn("tests/fixtures/pssm/d3a_c20_missing.asn"),
        READ,
        false,
        &|| {},
    );
    assert_ignored(&dir, &tblastn(norows_xml), READ, false, &|| {});
    assert_ignored(&dir, &tblastn(get), GET, false, &|| {});
    assert_ignored(
        &dir,
        &tblastn("tests/fixtures/pssm/ps9_one.xml"),
        WRITE,
        true,
        &|| {},
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Profile (`makeprofiledb`) and mask data (`makeblastdb -mask_data`) runs ignore
/// `SERIAL_VERIFY_DATA_READ` at any value.
#[test]
fn profiles_and_mask_data_ignore_serial_verify_data_read() {
    let dir = temp_dir("profiles");
    let profile = std::fs::read_to_string("tests/fixtures/makeprofiledb/in/pc.smp").unwrap();
    assert_eq!(profile.matches("    numRows 28,\n").count(), 1);
    let smp = dir.join("norows.smp");
    std::fs::write(&smp, profile.replacen("    numRows 28,\n", "", 1)).unwrap();
    let list = dir.join("norows.lst");
    std::fs::write(&list, format!("{}\n", smp.display())).unwrap();
    let out = dir.join("p").display().to_string();
    assert_ignored(
        &dir,
        &["makeprofiledb", "-in", list.to_str().unwrap(), "-out", &out],
        READ,
        false,
        &|| {},
    );
    let built = dir.join("built");
    let reset_built = || {
        let _ = std::fs::remove_dir_all(&built);
        std::fs::create_dir_all(&built).unwrap();
    };
    reset_built();
    let out = built.join("m").display().to_string();
    let mask = |data: &str| {
        [
            "makeblastdb",
            "-in",
            "tests/seqdb/mask_nucl.fna",
            "-dbtype",
            "nucl",
            "-mask_data",
            data,
            "-out",
            &out,
        ]
        .map(String::from)
    };
    assert_ignored(
        &dir,
        &mask("tests/seqdb/mask_parse/h_member_missing_options.asnt"),
        READ,
        false,
        &|| {},
    );
    assert_ignored(
        &dir,
        &mask("tests/seqdb/mask_parse/dust.asnt"),
        READ,
        true,
        &reset_built,
    );
    let _ = std::fs::remove_dir_all(&dir);
}

const PROTEINS: &str = ">seqC protein C of test
YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAYMDLNLSMGSSGCKANPAVQNPWARCGYHEIRNTNTKREWNLCQDHMTYNFMKVDLMLGDF
>seqA protein A of test
LSGCDYVPCIYNKRQFCCSMHFWFQEGQNFCQLFRYGTRSMSKLSPFEPVGSMGDSKTVTNDNWCLNVKSKLMGWASVKMKRLTNNKNQNGRNMTFTGHNSLDQGYWTQLYVKAHGWRYG
";

const BASES: &str = ">seqC nucleotide C
AGCATCAATGATCGAGCCGTGGAAAAAACGTGACTCGCGGACCAGCCTTTAGGTCTTCTACTTAACTACAACTGTTCCGCGGCGGCATTGCC
CTTAACTAGCGTTACTAACTAGAGTTTTACTGACGGAAAGTGAGCAAAGGCTAACGTTATTCCGTGAGCACGGGACATCCATTCTTCGTGAG
>seqA nucleotide A
AACTTACATTTTACGCGCTAGCTTCGCTGGAACTAATATCCATGTCTCAGAACTAGCGGCCGAGAATGGGTTCCGAATCCTAAACTCCGACA
TGAGTTAAGGTTGCATACTAGGTCTGATACTAAAAGCGGGGTCAGGAGTCCGTCCAGAATATAATATTCAAAAATGAGATGGTGGAGTTTCC
";

/// A version 4 database of `fasta` (`dbtype` prot or nucl) at `dir/name`, built by LOSAT's
/// makeblastdb; with `cut`, the header record of OID 0 is rewritten at its length without its
/// Seq-ids (a longer title in their place), which NCBI's default read fails with "member seqid
/// expected".
fn database(dir: &Path, name: &str, fasta: &str, dbtype: &str, cut: bool) -> String {
    let input = dir.join(format!("{name}.fa"));
    std::fs::write(&input, fasta).unwrap();
    let out = dir.join(name).display().to_string();
    let built = losat(
        dir,
        &[
            "makeblastdb",
            "-in",
            input.to_str().unwrap(),
            "-dbtype",
            dbtype,
            "-blastdb_version",
            "4",
            "-out",
            &out,
        ],
        None,
    );
    assert_eq!(built.status.code(), Some(0), "{built:?}");
    if cut {
        let letter = &dbtype[..1];
        let index = std::fs::read(format!("{out}.{letter}in")).unwrap();
        let word = |at: usize| u32::from_be_bytes(index[at..at + 4].try_into().unwrap()) as usize;
        let mut at = 8;
        at += 4 + word(at);
        at += 4 + word(at);
        let first_end = word(at + 4 + 12 + 4);
        let path = format!("{out}.{letter}hr");
        let mut records = std::fs::read(&path).unwrap();
        let title = first_end - 14;
        assert!(title < 128, "{title}");
        let mut record = vec![0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, title as u8];
        record.extend(std::iter::repeat_n(b't', title));
        record.extend_from_slice(&[0; 6]);
        records[..first_end].copy_from_slice(&record);
        std::fs::write(&path, records).unwrap();
    }
    out
}

/// A database whose first header record lacks its seqid produces NCBI's default error across
/// searches, blastdbcmd, makeblastdb, maskers, and blastdbcheck regardless of
/// `SERIAL_VERIFY_DATA_READ`.
#[test]
fn header_records_ignore_serial_verify_data_read() {
    let dir = temp_dir("headers");
    let cut = database(&dir, "pc", PROTEINS, "prot", true);
    let whole = database(&dir, "pw", PROTEINS, "prot", false);
    let nucl = database(&dir, "nc", BASES, "nucl", true);
    let query = dir.join("q.faa");
    std::fs::write(
        &query,
        PROTEINS.split_inclusive('\n').take(2).collect::<String>(),
    )
    .unwrap();
    let nquery = dir.join("q.fna");
    std::fs::write(
        &nquery,
        BASES.split_inclusive('\n').take(3).collect::<String>(),
    )
    .unwrap();
    let (query, nquery) = (query.to_str().unwrap(), nquery.to_str().unwrap());
    for outfmt in ["0", "6"] {
        let blastp = [
            "blastp",
            "-db",
            &cut,
            "-query",
            query,
            "-outfmt",
            outfmt,
            "-num_threads",
            "1",
        ];
        assert_ignored(&dir, &blastp, READ, false, &|| {});
        let mut whole_args = blastp;
        whole_args[2] = &whole;
        assert_ignored(&dir, &whole_args, READ, true, &|| {});
    }
    assert_ignored(
        &dir,
        &[
            "blastn",
            "-db",
            &nucl,
            "-query",
            nquery,
            "-outfmt",
            "6",
            "-num_threads",
            "1",
        ],
        READ,
        false,
        &|| {},
    );
    assert_ignored(
        &dir,
        &[
            "blastdbcmd",
            "-db",
            &cut,
            "-dbtype",
            "prot",
            "-entry",
            "all",
            "-outfmt",
            "%t",
        ],
        READ,
        false,
        &|| {},
    );
    let copy = dir.join("copy").display().to_string();
    assert_ignored(
        &dir,
        &[
            "makeblastdb",
            "-input_type",
            "blastdb",
            "-in",
            &cut,
            "-dbtype",
            "prot",
            "-out",
            &copy,
        ],
        READ,
        false,
        &|| {},
    );
    assert_ignored(
        &dir,
        &["segmasker", "-in", &cut, "-infmt", "blastdb"],
        READ,
        false,
        &|| {},
    );
    assert_ignored(
        &dir,
        &[
            "dustmasker",
            "-in",
            &nucl,
            "-infmt",
            "blastdb",
            "-outfmt",
            "interval",
        ],
        READ,
        false,
        &|| {},
    );
    assert_ignored(
        &dir,
        &[
            "blastdbcheck",
            "-db",
            &cut,
            "-dbtype",
            "prot",
            "-full",
            "-verbosity",
            "4",
        ],
        READ,
        false,
        &|| {},
    );
    let check_whole = [
        "blastdbcheck",
        "-db",
        &whole,
        "-dbtype",
        "prot",
        "-full",
        "-verbosity",
        "4",
    ];
    let unset_whole = losat(&dir, &check_whole, None);
    let pairs: Vec<(&str, &str)> = IGNORED_VALUES.iter().map(|&value| (READ, value)).collect();
    assert_same_as_unset(&dir, &check_whole, &unset_whole, &pairs, &|| {});
    let _ = std::fs::remove_dir_all(&dir);
}

/// ASN.1 text and binary inputs for `makeblastdb -input_type asn1_txt|asn1_bin` ignore
/// `SERIAL_VERIFY_DATA_READ` and `SERIAL_VERIFY_DATA_GET` and produce NCBI's default error.
#[test]
fn asn1_inputs_ignore_serial_verify_data_read_and_get() {
    let dir = temp_dir("asn1");
    let txt = std::fs::read_to_string("tests/fixtures/asn1/e1.asn").unwrap();
    let bin = std::fs::read("tests/fixtures/asn1/e1.asnb").unwrap();
    assert_eq!(txt.matches("repr raw, ").count(), 1);
    assert_eq!(txt.matches("length 12, ").count(), 1);
    let strip_once = |haystack: &[u8], needle: &[u8]| {
        let pos = haystack
            .windows(needle.len())
            .position(|w| w == needle)
            .expect("needle present");
        assert!(
            !haystack[pos + 1..]
                .windows(needle.len())
                .any(|w| w == needle),
            "needle must occur once"
        );
        let mut out = Vec::with_capacity(haystack.len() - needle.len());
        out.extend_from_slice(&haystack[..pos]);
        out.extend_from_slice(&haystack[pos + needle.len()..]);
        out
    };

    let txt_no_repr = dir.join("no_repr.asn");
    let txt_no_len = dir.join("no_len.asn");
    let bin_no_repr = dir.join("no_repr.asnb");
    let bin_no_len = dir.join("no_len.asnb");
    std::fs::write(&txt_no_repr, txt.replacen("repr raw, ", "", 1)).unwrap();
    std::fs::write(&txt_no_len, txt.replacen("length 12, ", "", 1)).unwrap();
    std::fs::write(
        &bin_no_repr,
        strip_once(&bin, &[0xa0, 0x80, 0x0a, 0x01, 0x02, 0x00, 0x00]),
    )
    .unwrap();
    std::fs::write(
        &bin_no_len,
        strip_once(&bin, &[0xa2, 0x80, 0x02, 0x01, 0x0c, 0x00, 0x00]),
    )
    .unwrap();

    let built = dir.join("built");
    let reset_built = || {
        let _ = std::fs::remove_dir_all(&built);
        std::fs::create_dir_all(&built).unwrap();
    };
    reset_built();
    let out = built.join("db").display().to_string();
    let cmd = |input: &str, itype: &str| {
        [
            "makeblastdb",
            "-in",
            input,
            "-input_type",
            itype,
            "-dbtype",
            "nucl",
            "-title",
            "T",
            "-out",
            &out,
        ]
        .map(String::from)
    };

    // NCBI's error in LOSAT's words, from the start of its line: NCBI's own text has the getter
    // (`CSeq_inst::GetLength(): `) before `Attempt`, so a writer that does not map fails here.
    let unset_len_err = "Error: Attempt to get unassigned member NCBI-Sequence::Seq-inst.length\n";

    for (path, itype, variable, ncbi_substr) in [
        (&txt_no_repr, "asn1_txt", READ, "member repr expected"),
        (&bin_no_repr, "asn1_bin", READ, "member repr expected"),
        (&txt_no_len, "asn1_txt", GET, unset_len_err),
        (&bin_no_len, "asn1_bin", GET, unset_len_err),
    ] {
        let args = cmd(path.to_str().unwrap(), itype);
        let unset = losat(&dir, &args, None);
        let err = String::from_utf8_lossy(&unset.stderr);
        assert_eq!(unset.status.code(), Some(255), "{args:?}: {err}");
        assert!(err.contains(ncbi_substr), "{args:?}: {err}");
        assert_ignored(&dir, &args, variable, false, &|| {});
    }
    assert_ignored(
        &dir,
        &cmd("tests/fixtures/asn1/e1.asn", "asn1_txt"),
        READ,
        true,
        &reset_built,
    );
    assert_ignored(
        &dir,
        &cmd("tests/fixtures/asn1/e1.asnb", "asn1_bin"),
        GET,
        true,
        &reset_built,
    );
    let _ = std::fs::remove_dir_all(&dir);
}
