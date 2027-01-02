//! A session whose call meets a file that the system refuses (no descriptor left, an error of the
//! disk) and gives again later, and one whose opening fails: the failure stays in its call
//! (`utils::files_read`, `algorithm::common::held_database`).

use super::*;
use crate::seqdb::file::{failing_ranges, refused_reads};

/// Three calls of `session`, which has not read `file` yet, while it is refused (`refuse`) and two
/// after it can be read again (`give`), each as `run_collect` at the same moment
/// (`Compared::call`): the first reads the database that is open, or opens it where `refuse`
/// changes a file that the session has read (`opens`), each one after a refusal opens it again,
/// once, and the last opens nothing. What the first of them and the last gave.
fn refused_then_given(
    session: &mut Compared,
    file: &Path,
    opens: bool,
    refuse: impl FnOnce(&Path),
    give: impl FnOnce(&Path),
) -> [Result<Vec<String>, Error>; 2] {
    refuse(file);
    let refused = session.call(opens);
    for _ in 0..2 {
        let before = SEARCH_OPENINGS.load(Relaxed);
        assert_eq!(session.call(true), refused);
        // The call's and that of `run_collect`.
        assert_eq!(SEARCH_OPENINGS.load(Relaxed) - before, 2);
    }
    give(file);
    let given = session.call(true);
    assert_eq!(session.call(false), given);
    [refused, given]
}

/// Refuses the bytes of the file, its first one too.
fn no_bytes(file: &Path) {
    refused_reads::refuse(file, file.parent().unwrap());
}

// The run's one opening of the taxonomy database keeps its error (`seqdb::taxdb::TaxDbFiles`):
// where its second file does not open, and where a read of its first file fails after it opened.
#[test]
fn a_taxonomy_database_that_is_refused_is_opened_again() {
    let test = "a_taxonomy_database_that_is_refused_is_opened_again";
    let dir = TempDir::unique("session-taxdb-refused");
    if !in_child(module_path!(), test, &[("BLASTDB", text(&dir))]) {
        return;
    }
    // The files are refused by the names that the reader gives them, their links followed.
    let dir = ncbi_dir(Path::new(&std::env::var_os("BLASTDB").unwrap()));
    build(&dir.join("db"), &fasta(&[0], "first", false), false);
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    for name in ["taxdb.bti", "taxdb.btd"] {
        std::fs::write(dir.join(name), std::fs::read(taxdb.join(name)).unwrap()).unwrap();
    }
    let open = || {
        let mut session = Compared::open(Program::Blastp, &[], text(&dir.join("db")));
        session.formats = vec!["6 qaccver ssciname"];
        session
    };
    let btd = dir.join("taxdb.btd");
    let [refused, given] =
        refused_then_given(&mut open(), &btd, false, no_bytes, refused_reads::clear);
    assert!(refused.unwrap_err().to_string().contains("taxdb.btd"));
    assert_eq!(given.unwrap(), ["Homo sapiens"]);
    let bti = dir.join("taxdb.bti");
    let header = |file: &Path| failing_ranges::fail(file, 1, 8);
    let [refused, given] =
        refused_then_given(&mut open(), &bti, false, header, failing_ranges::clear);
    assert!(refused.unwrap_err().to_string().contains("taxdb.bti"));
    assert_eq!(given.unwrap(), ["Homo sapiens"]);
}

/// Builds the database `path` of two records with GIs (111 and 222) as `-blastdb_version` `version`.
fn build_with_gis(path: &Path, version: &str, nucleotide: bool) {
    let (dbtype, accession) = match nucleotide {
        true => ("nucl", "NM"),
        false => ("prot", "NP"),
    };
    let records: String = [(111, 0), (222, 1)]
        .iter()
        .map(|&(gi, at)| {
            let record = fasta(&[at], "", nucleotide);
            let record = String::from_utf8(record).unwrap();
            let letters = record.lines().nth(1).unwrap();
            format!(">gi|{gi}|ref|{accession}_00000{at}.1| title\n{letters}\n")
        })
        .collect();
    let argv = [
        "-dbtype",
        dbtype,
        "-out",
        text(path),
        "-title",
        "t",
        "-parse_seqids",
        "-blastdb_version",
        version,
    ];
    let mut none = std::io::sink();
    run_makeblastdb(&argv, &mut records.as_bytes(), &mut none, &mut Vec::new()).unwrap();
}

/// Every format that reads the hits' sequences or none.
const FORMATS: [&str; 6] = ["6", "0", "5", "11", "15", "7"];

// The headers of a volume, whose failed opening reads as no Seq-ids kept
// (`SeqDb::has_parsed_seqids`).
#[test]
fn a_volume_s_file_that_is_refused_is_opened_again() {
    let test = "a_volume_s_file_that_is_refused_is_opened_again";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    for version in ["4", "5"] {
        let temp = TempDir::unique("session-refused");
        let dir = ncbi_dir(&temp);
        let database = dir.join("db");
        build_with_gis(&database, version, false);
        let mut session = Compared::open(Program::Blastp, &[], text(&database));
        session.formats = FORMATS.to_vec();
        let file = dir.join("db.phr");
        let [refused, given] =
            refused_then_given(&mut session, &file, false, no_bytes, refused_reads::clear);
        assert!(refused.is_err(), "{version}");
        assert_eq!(given.unwrap().len(), 2, "{version}");
    }
}

// The index of the GIs of a volume, where a failed opening reads as no index
// (`seqdb::isam_num::NumericIsam::open_for_list`). A search reads it for a list of GIs alone, where
// it opens the database: the list is written again, so that the next call opens it.
#[test]
fn an_index_of_gis_that_is_refused_is_opened_again() {
    let test = "an_index_of_gis_that_is_refused_is_opened_again";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    for version in ["4", "5"] {
        for (name, program, nucleotide) in [
            ("db.nni", Program::Tblastn, true),
            ("db.pni", Program::Blastp, false),
        ] {
            let temp = TempDir::unique("session-refused-gis");
            let dir = ncbi_dir(&temp);
            let database = dir.join("db");
            build_with_gis(&database, version, nucleotide);
            let list = dir.join("gis");
            std::fs::write(&list, "111\n222\n").unwrap();
            let argv = ["-gilist", text(&list)];
            let mut session = Compared::open(program, &argv, text(&database));
            session.formats = FORMATS.to_vec();
            assert_eq!(
                session.call(false).unwrap().len(),
                2,
                "{version} {name}: before"
            );
            let refuse = |file: &Path| {
                next_tick();
                std::fs::write(&list, "222\n111\n").unwrap();
                no_bytes(file);
            };
            let file = dir.join(name);
            let [refused, given] =
                refused_then_given(&mut session, &file, true, refuse, refused_reads::clear);
            let refused = refused.unwrap_err().to_string();
            assert!(
                refused.contains("GI list specified but no ISAM file found for GI in"),
                "{version} {name}: {refused}"
            );
            assert_eq!(given.unwrap().len(), 2, "{version} {name}");
        }
    }
}

/// `count` nucleotide queries of 1,000 bases that find nothing.
fn random_queries(count: usize) -> Vec<FastaRecord> {
    let mut fasta = String::new();
    let mut state = 12345_u32;
    for number in 0..count {
        fasta += &format!(">q{number}\n");
        for _ in 0..1000 {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            fasta.push(char::from(b"ACGT"[(state >> 28) as usize & 3]));
        }
        fasta.push('\n');
    }
    read_fasta(Program::Blastn, Role::Query, fasta.as_bytes()).unwrap()
}

/// A session of blastn on the alias file `db.nal` of `dir`, which names the volume `db.00` and
/// gives 60 G letters, with 60 queries. BLASTN's mixer opens the database for its total length,
/// and above 3 G letters its first batch takes more queries: here all of them.
fn mixed(dir: &Path) -> Compared {
    build(&dir.join("db.00"), &fasta(&[0], "volume", true), true);
    alias(dir, "db.00");
    let mut session = Compared::open(Program::Blastn, &[], text(&dir.join("db")));
    session.query = random_queries(60);
    session
}

/// Writes the alias file of [`mixed`] for `volumes`.
fn alias(dir: &Path, volumes: &str) {
    next_tick();
    let text = format!("TITLE t\nDBLIST {volumes}\nNSEQ 10000000\nLENGTH 60000000000\n");
    std::fs::write(dir.join("db.nal"), text).unwrap();
}

/// The batches of a `batches` call, which are those of `run_batches`: the queries of each, or its
/// error.
fn batches(session: &mut Compared) -> Vec<Result<std::ops::Range<usize>, Error>> {
    let queries = Queries::new(&session.query);
    let call: Vec<_> = session.session.batches(queries).unwrap().collect();
    let inputs = Inputs::database(&session.query, &session.database);
    let alone: Vec<_> = run_batches_written(&session.search, inputs)
        .unwrap()
        .collect();
    assert_eq!(call, alone);
    call.into_iter()
        .map(|batch| batch.map(|batch| batch.query_indices))
        .collect()
}

#[test]
fn the_total_of_a_failed_opening_sizes_no_later_batch() {
    let test = "the_total_of_a_failed_opening_sizes_no_later_batch";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let temp = TempDir::unique("session-total");
    let dir = ncbi_dir(&temp);
    let mut session = mixed(&dir);
    assert_eq!(batches(&mut session), [Ok(0..60)]);
    // Written again, so that the next call opens the database, which is refused.
    alias(&dir, "db.00");
    let index = dir.join("db.00.nin");
    no_bytes(&index);
    let refused = batches(&mut session);
    assert!(matches!(refused[..], [Err(_)]), "{refused:?}");
    refused_reads::clear(&index);
    for _ in 0..2 {
        assert_eq!(batches(&mut session), [Ok(0..60)]);
    }
}

// The mixer's opening fails while `batches` makes the call; the first batch would give its error.
#[test]
fn a_batches_call_that_is_dropped_leaves_no_error_to_the_next() {
    let test = "a_batches_call_that_is_dropped_leaves_no_error_to_the_next";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let temp = TempDir::unique("session-dropped");
    let dir = ncbi_dir(&temp);
    let mut session = mixed(&dir);
    let dropped = |session: &mut Compared| {
        let before = SEARCH_OPENINGS.load(Relaxed);
        let queries = Queries::new(&session.query);
        drop(session.session.batches(queries).unwrap());
        assert_eq!(SEARCH_OPENINGS.load(Relaxed) - before, 1);
    };
    // A volume that is not there: no file changes after the dropped call, and the next call opens
    // the database as `run_collect` does, whose error it gives as its own.
    alias(&dir, "db.01");
    dropped(&mut session);
    let missing = session.call(true).unwrap_err();
    assert!(missing.to_string().contains("db.01"), "{missing}");
    // A file that is refused to the dropped call alone.
    alias(&dir, "db.00");
    let index = dir.join("db.00.nin");
    no_bytes(&index);
    dropped(&mut session);
    refused_reads::clear(&index);
    assert_eq!(session.call(true).unwrap(), Vec::<String>::new());
    assert_eq!(session.call(false).unwrap(), Vec::<String>::new());
}
