//! A session whose database changes on disk between its calls, and one whose call fails or panics
//! (`api::session`, `utils::files_read`): each call against the one-shot entry made at the same
//! moment, and how often the call opened the database.

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::atomic::Ordering::Relaxed;

use super::*;
use crate::algorithm::common::database::SEARCH_OPENINGS;
use crate::api::{
    read_fasta, run_batches_written, run_collect_written, run_makeblastdb, validate, Program, Role,
};
use crate::blastinput::db_filter::LIST_READS;
use crate::lib_child_support::in_child;
use crate::utils::test_dir::{ncbi_dir, TempDir};

/// Three proteins that find nothing but themselves in one another.
const PROTEINS: [&str; 3] = [
    "CFNKPDIMGHQNASQQWTCNQRLIYDMMFPYWDRQCFYQAWTSMSRYIFVGNPAVKTCVRKVRHFYKVALDRGMIWIRNMTAKSWPLQKG",
    "RCRKHWDWYRQWCAADKKDLNTRPMSGSNSEQSPKYRHDSTIGDIPWWGLKWYEWDEVSWCLAWYFSYGQTGFDFISVFEEVAQYTIRMI",
    "TGVYAHGIDMFGDTSAHAPYAYNKAVIPMWKKINDHTRPLENRRAMVMWPAFHWIELADDRDWNHTEKMGMSMRDSSQLTDGNPYKGIPM",
];

/// One codon for each amino acid, so that the nucleotide records translate to `PROTEINS`.
pub(super) fn codon(residue: char) -> &'static str {
    let codons = "AGCT CTGC DGAC EGAA FTTC GGGC HCAC IATC KAAG LCTG MATG NAAC PCCG QCAG RCGT STCT \
                  TACC VGTG WTGG YTAC";
    let found = codons.split(' ').find(|codon| codon.starts_with(residue));
    &found.unwrap()[1..]
}

/// The FASTA records of `numbers` of `PROTEINS`, titled `s<number> <title>`; as nucleotides where
/// `nucleotide`.
fn fasta(numbers: &[usize], title: &str, nucleotide: bool) -> Vec<u8> {
    let mut text = String::new();
    for &number in numbers {
        let protein = PROTEINS[number];
        let sequence = match nucleotide {
            true => protein.chars().map(codon).collect(),
            false => protein.to_string(),
        };
        text += &format!(">s{number} {title}\n{sequence}\n");
    }
    text.into_bytes()
}

/// Builds the database `path` of the FASTA records `records` in place.
fn build(path: &Path, records: &[u8], nucleotide: bool) {
    let dbtype = if nucleotide { "nucl" } else { "prot" };
    let argv = [
        "-dbtype",
        dbtype,
        "-out",
        text(path),
        "-title",
        "t",
        "-parse_seqids",
        "-taxid",
        "9606",
    ];
    let mut messages = Vec::new();
    run_makeblastdb(&argv, &mut &*records, &mut std::io::sink(), &mut messages)
        .unwrap_or_else(|error| panic!("{error:?}: {}", String::from_utf8_lossy(&messages)));
}

fn text(path: &Path) -> &str {
    path.to_str().unwrap()
}

// The hooks that refuse a file are there on Linux alone.
#[cfg(target_os = "linux")]
#[path = "session_refused_tests.rs"]
mod refused;

/// A session with what its calls are compared with.
struct Compared {
    search: Search,
    database: String,
    query: Vec<FastaRecord>,
    formats: Vec<&'static str>,
    session: Session,
}

impl Compared {
    /// The session of `program` with `argv` over `database`, whose queries are `PROTEINS`, each of
    /// which finds itself alone.
    fn open(program: Program, argv: &[&str], database: &str) -> Self {
        let argv = [argv, &["-evalue", "1e-5"]].concat();
        let search = validate(program, &argv).unwrap();
        let nucleotide = !matches!(
            program,
            Program::Blastp | Program::Psiblast | Program::Tblastn
        );
        let query = fasta(&[0, 1, 2], "query", nucleotide);
        let query = read_fasta(program, Role::Query, &query).unwrap();
        let session = open_session(&search, database, &mut Vec::<u8>::new()).unwrap();
        Self {
            search,
            database: database.to_string(),
            query,
            formats: vec!["6", "0"],
            session,
        }
    }

    /// Makes a call, which ends as `run_collect` now; the subjects of its hits, in order. It opens
    /// the database, and reads the list of its options, as often as `run_collect` where it `opens`
    /// it, else never (counted where the test is alone in its process).
    fn call(&mut self, opens: bool) -> Result<Vec<String>, Error> {
        let before = SEARCH_OPENINGS.load(Relaxed);
        let lists_before = LIST_READS.load(Relaxed);
        let queries = Queries::new(&self.query);
        let call = self.session.run_collect_written(queries, &self.formats);
        let made = SEARCH_OPENINGS.load(Relaxed) - before;
        let lists = LIST_READS.load(Relaxed) - lists_before;
        let inputs = Inputs::database(&self.query, &self.database);
        let alone = run_collect_written(&self.search, inputs, &self.formats);
        let of_alone = SEARCH_OPENINGS.load(Relaxed) - before - made;
        assert_eq!(made, if opens { of_alone } else { 0 }, "openings");
        let lists_alone = LIST_READS.load(Relaxed) - lists_before - lists;
        assert_eq!(lists, if opens { lists_alone } else { 0 }, "list reads");
        match (call, alone) {
            (Ok(call), Ok(alone)) => {
                assert!(lists_alone <= 1, "list reads of a call of its own");
                assert_eq!(call, alone);
                assert_eq!(of_alone, 1);
                let report = String::from_utf8(call.reports[0].bytes.clone()).unwrap();
                let subject = |line: &str| line.split('\t').nth(1).unwrap().to_string();
                Ok(report.lines().map(subject).collect())
            }
            (Err(call), Err(alone)) => {
                assert_eq!(call.error, alone.error);
                assert_eq!(call.diagnostics, alone.diagnostics);
                Err(call.error)
            }
            (call, alone) => panic!("the call: {call:?}\nalone: {alone:?}"),
        }
    }

    /// The names that the session has recorded: files there, places without a file, links.
    fn names(&self) -> [Vec<PathBuf>; 3] {
        self.session.held.0.files_read()
    }
}

/// The files of the directory `dir`.
fn files_of(dir: &Path) -> Vec<PathBuf> {
    let entries = std::fs::read_dir(dir).unwrap();
    let mut files: Vec<_> = entries.map(|entry| entry.unwrap().path()).collect();
    files.sort();
    files
}

/// Waits until the file system's clock gives another time (Windows moves it every 16 ms): what is
/// written then differs from a file of the same size by its times.
fn next_tick() {
    std::thread::sleep(std::time::Duration::from_millis(40));
}

/// Moves the files of `from` to the directory `to`.
fn move_files(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for file in files_of(from) {
        std::fs::rename(&file, to.join(file.file_name().unwrap())).unwrap();
    }
}

#[test]
fn a_rebuilt_database_is_opened_again_once() {
    if !in_child(
        module_path!(),
        "a_rebuilt_database_is_opened_again_once",
        &[],
    ) {
        return;
    }
    for program in [
        Program::Blastp,
        Program::Psiblast,
        Program::Blastn,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        let nucleotide = matches!(
            program,
            Program::Blastn | Program::Tblastn | Program::Tblastx
        );
        let dir = TempDir::unique("session-rebuilt");
        let database = dir.join("db");
        build(
            &database,
            &fasta(&[0, 1, 2], "first", nucleotide),
            nucleotide,
        );
        // An option's warning, and more threads than one, whose workers read files too.
        let argv = ["-max_target_seqs", "3", "-num_threads", "3"];
        let mut session = Compared::open(program, &argv, text(&database));
        let first = session.call(false).unwrap();
        assert!(first.contains(&"s0".to_string()), "{program:?}: {first:?}");
        for _ in 0..2 {
            assert_eq!(session.call(false).unwrap(), first);
        }
        build(&database, &fasta(&[1], "second", nucleotide), nucleotide);
        let second = session.call(true).unwrap();
        assert!(!second.is_empty() && second.iter().all(|subject| subject == "s1"));
        assert_eq!(session.call(false).unwrap(), second);
    }
}

#[test]
fn a_database_moved_away_and_put_back_is_found_again() {
    let test = "a_database_moved_away_and_put_back_is_found_again";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-moved");
    let [place, away] = ["place", "away"].map(|name| dir.join(name));
    let database = place.join("db");
    build(&database, &fasta(&[0, 1, 2], "first", false), false);
    let mut session = Compared::open(Program::Blastp, &[], text(&database));
    let hits = session.call(false).unwrap();
    assert_eq!(hits, ["s0", "s1", "s2"]);
    move_files(&place, &away);
    for _ in 0..2 {
        let error = session.call(true).unwrap_err().to_string();
        assert!(error.contains("No alias or index file found"), "{error}");
    }
    move_files(&away, &place);
    assert_eq!(session.call(true).unwrap(), hits);
    assert_eq!(session.call(false).unwrap(), hits);
    // One file gone.
    let headers = place.join("db.phr");
    std::fs::rename(&headers, dir.join("db.phr")).unwrap();
    session.call(true).unwrap_err();
    std::fs::rename(dir.join("db.phr"), &headers).unwrap();
    assert_eq!(session.call(true).unwrap(), hits);
}

#[test]
fn an_edited_alias_file_and_an_added_volume_are_seen() {
    let test = "an_edited_alias_file_and_an_added_volume_are_seen";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-alias");
    let alias = dir.join("db.pal");
    build(&dir.join("db.00"), &fasta(&[0], "first", false), false);
    std::fs::write(&alias, "TITLE one\nDBLIST db.00\n").unwrap();
    let mut session = Compared::open(Program::Blastp, &[], text(&dir.join("db")));
    assert_eq!(session.call(false).unwrap(), ["s0"]);
    next_tick();
    std::fs::write(&alias, "TITLE two\nDBLIST db.00\n").unwrap();
    assert_eq!(session.call(true).unwrap(), ["s0"]);
    build(&dir.join("db.01"), &fasta(&[2], "second", false), false);
    // The volume's files alone change nothing.
    assert_eq!(session.call(false).unwrap(), ["s0"]);
    std::fs::write(&alias, "TITLE two\nDBLIST db.00 db.01\n").unwrap();
    assert_eq!(session.call(true).unwrap(), ["s0", "s2"]);
    // An alias file of the name of a volume comes before the volume.
    build(&dir.join("other"), &fasta(&[1], "third", false), false);
    std::fs::write(dir.join("db.01.pal"), "TITLE three\nDBLIST other\n").unwrap();
    assert_eq!(session.call(true).unwrap(), ["s0", "s1"]);
    assert_eq!(session.call(false).unwrap(), ["s0", "s1"]);
}

#[test]
fn a_database_that_appears_earlier_on_the_search_path_is_taken() {
    let test = "a_database_that_appears_earlier_on_the_search_path_is_taken";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-path");
    let [first, second, cwd, other] =
        ["first", "second", "cwd", "other"].map(|name| dir.join(name));
    for folder in [&first, &second, &cwd, &other] {
        std::fs::create_dir(folder).unwrap();
    }
    std::env::set_current_dir(&cwd).unwrap();
    let path = std::env::join_paths([&first, &second]).unwrap();
    std::env::set_var("BLASTDB", &path);
    build(&second.join("db"), &fasta(&[2], "second", false), false);
    let mut session = Compared::open(Program::Blastp, &[], "db");
    assert_eq!(session.call(false).unwrap(), ["s2"]);
    build(&first.join("db"), &fasta(&[1], "first", false), false);
    assert_eq!(session.call(true).unwrap(), ["s1"]);
    build(&cwd.join("db"), &fasta(&[0], "cwd", false), false);
    assert_eq!(session.call(true).unwrap(), ["s0"]);
    assert_eq!(session.call(false).unwrap(), ["s0"]);
    // The search path is that of the opening: a call in another working directory, with another
    // `BLASTDB`, reads what `run` reads on the first one, also where it opens the database again.
    let query = session.query.clone();
    let here = |session: &mut Compared| {
        std::env::set_current_dir(&other).unwrap();
        std::env::remove_var("BLASTDB");
        let call = session
            .session
            .run_collect(Queries::new(&query), &["6"])
            .unwrap();
        std::env::set_current_dir(&cwd).unwrap();
        std::env::set_var("BLASTDB", &path);
        let alone = run_collect_written(&session.search, Inputs::database(&query, "db"), &["6"]);
        assert_eq!(call, alone.unwrap());
        call.hsps.len()
    };
    assert_eq!(here(&mut session), 1);
    build(&cwd.join("db"), &fasta(&[0, 1], "cwd again", false), false);
    assert_eq!(here(&mut session), 2);
}

// Each call checks the file of `-logfile` against the files that it reads: those that the session's
// search path finds, not those of the `BLASTDB` that the process has now, whose alias file of the
// same name is here the log.
#[test]
fn a_call_checks_its_log_file_against_the_files_of_the_session() {
    let test = "a_call_checks_its_log_file_against_the_files_of_the_session";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-log");
    let [first, second] = ["first", "second"].map(|name| dir.join(name));
    std::fs::create_dir(&second).unwrap();
    build(&first.join("db"), &fasta(&[0], "first", false), false);
    build(&second.join("other"), &fasta(&[1], "second", false), false);
    std::env::set_var("BLASTDB", &first);
    let log = second.join("db.pal");
    let argv = ["-logfile", text(&log)];
    let mut session = Compared::open(Program::Blastp, &argv, "db");
    assert_eq!(session.call(false).unwrap(), ["s0"]);
    std::fs::write(&log, "TITLE t\nDBLIST other\n").unwrap();
    std::env::set_var("BLASTDB", &second);
    let before = SEARCH_OPENINGS.load(Relaxed);
    let query = session.query.clone();
    let call = session.session.run_collect(Queries::new(&query), &["6"]);
    assert_eq!(call.unwrap().hsps.len(), 1);
    assert_eq!(SEARCH_OPENINGS.load(Relaxed), before);
    let alone = run_collect_written(&session.search, Inputs::database(&query, "db"), &["6"]);
    assert!(
        alone.is_err(),
        "`-logfile` names a file that `run` reads now"
    );
}

// A directory of `BLASTDB` that is a symbolic link, which a new release of the database moves:
// NCBI's search path holds the link's target, so no name of a file holds the link.
#[cfg(unix)]
#[test]
fn a_link_on_the_search_path_that_is_moved_is_followed_again() {
    use std::os::unix::fs::symlink;
    let test = "a_link_on_the_search_path_that_is_moved_is_followed_again";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-link");
    let [old, new, link] = ["old", "new", "current"].map(|name| dir.join(name));
    build(&old.join("db"), &fasta(&[0], "old", false), false);
    build(&new.join("db"), &fasta(&[1], "new", false), false);
    symlink(&old, &link).unwrap();
    std::env::set_var("BLASTDB", &link);
    let mut on_path = Compared::open(Program::Blastp, &[], "db");
    let mut named = Compared::open(Program::Blastp, &[], text(&link.join("db")));
    for session in [&mut on_path, &mut named] {
        assert_eq!(session.call(false).unwrap(), ["s0"]);
    }
    std::fs::remove_file(&link).unwrap();
    symlink(&new, &link).unwrap();
    for session in [&mut on_path, &mut named] {
        assert_eq!(session.call(true).unwrap(), ["s1"]);
        assert_eq!(session.call(false).unwrap(), ["s1"]);
    }
}

#[test]
fn an_edited_id_list_is_read_again() {
    let test = "an_edited_id_list_is_read_again";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-list");
    let database = dir.join("db");
    build(&database, &fasta(&[0, 1, 2], "first", false), false);
    let list = dir.join("ids");
    std::fs::write(&list, "s0\ns1\n").unwrap();
    let mut session = Compared::open(
        Program::Blastp,
        &["-seqidlist", text(&list)],
        text(&database),
    );
    assert_eq!(session.call(false).unwrap(), ["s0", "s1"]);
    // An id that is not in the database: its warning comes with each call.
    std::fs::write(&list, "s2\nno_such_id\n").unwrap();
    assert_eq!(session.call(true).unwrap(), ["s2"]);
    assert_eq!(session.call(false).unwrap(), ["s2"]);
    std::fs::remove_file(&list).unwrap();
    session.call(true).unwrap_err();
    std::fs::write(&list, "s1\n").unwrap();
    assert_eq!(session.call(true).unwrap(), ["s1"]);
}

// The taxonomy database is opened by the first call whose format reads it, not by the session's
// opening, and here it is not there at first.
#[test]
fn a_taxonomy_database_that_appears_or_changes_is_read_again() {
    let test = "a_taxonomy_database_that_appears_or_changes_is_read_again";
    let dir = TempDir::unique("session-taxdb");
    if !in_child(module_path!(), test, &[("BLASTDB", text(&dir))]) {
        return;
    }
    let dir = PathBuf::from(std::env::var_os("BLASTDB").unwrap());
    build(&dir.join("db"), &fasta(&[0], "first", false), false);
    let mut session = Compared::open(Program::Blastp, &[], text(&dir.join("db")));
    session.formats = vec!["6 qaccver ssciname"];
    assert_eq!(session.call(false).unwrap(), ["N/A"]);
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    for name in ["taxdb.bti", "taxdb.btd"] {
        std::fs::write(dir.join(name), std::fs::read(taxdb.join(name)).unwrap()).unwrap();
    }
    assert_eq!(session.call(true).unwrap(), ["Homo sapiens"]);
    assert_eq!(session.call(false).unwrap(), ["Homo sapiens"]);
    let mut names = std::fs::read(dir.join("taxdb.btd")).unwrap();
    let at = names.windows(4).position(|four| four == b"Homo").unwrap();
    names[at..at + 4].copy_from_slice(b"Pan ");
    next_tick();
    let changed = dir.join("changed");
    std::fs::write(&changed, &names).unwrap();
    std::fs::rename(&changed, dir.join("taxdb.btd")).unwrap();
    assert_eq!(session.call(true).unwrap(), ["Pan  sapiens"]);
}

// The header file is read first by a call: one that was replaced after the opening is read as
// `run` reads it, and a later change of it is seen.
#[test]
fn a_file_that_a_call_reads_first_is_recorded_by_that_call() {
    let test = "a_file_that_a_call_reads_first_is_recorded_by_that_call";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let temp = TempDir::unique("session-lazy");
    // The record has the names as the reader makes them, their links followed.
    let dir = ncbi_dir(&temp);
    let database = dir.join("db");
    build(&database, &fasta(&[0, 1, 2], "title A", false), false);
    let headers = dir.join("db.phr");
    let retitle = |from: &[u8], to: &[u8]| {
        let mut bytes = std::fs::read(&headers).unwrap();
        for at in 0..bytes.len() - from.len() {
            if &bytes[at..at + from.len()] == from {
                bytes[at..at + from.len()].copy_from_slice(to);
            }
        }
        next_tick();
        std::fs::write(dir.join("new"), &bytes).unwrap();
        std::fs::rename(dir.join("new"), &headers).unwrap();
    };
    let argv = ["-num_threads", "3"];
    let mut session = Compared::open(Program::Blastp, &argv, text(&database));
    session.formats = vec!["6 qaccver stitle"];
    retitle(b"title A", b"title B");
    let before = SEARCH_OPENINGS.load(Relaxed);
    let query = session.query.clone();
    let call = session
        .session
        .run_collect(Queries::new(&query), &["6 qaccver stitle"])
        .unwrap();
    assert!(call.reports[0].bytes.ends_with(b"title B\n"));
    assert!(SEARCH_OPENINGS.load(Relaxed) - before <= 1);
    assert_eq!(session.call(false).unwrap(), ["title B"; 3]);
    retitle(b"title B", b"title C");
    assert_eq!(session.call(true).unwrap(), ["title C"; 3]);
    // Every file of the database that the process has open is in the record, those that the
    // workers opened too.
    #[cfg(target_os = "linux")]
    {
        let [recorded, ..] = session.names();
        let open: Vec<PathBuf> = std::fs::read_dir("/proc/self/fd")
            .unwrap()
            .filter_map(|entry| std::fs::read_link(entry.ok()?.path()).ok())
            .filter(|file| file.starts_with(&dir))
            .collect();
        assert!(open.len() >= 3, "{open:?}");
        for name in open {
            assert!(recorded.contains(&name), "{name:?} is not in {recorded:?}");
        }
    }
}

// New permissions alone: `run` fails where it cannot open a file.
#[cfg(unix)]
#[test]
fn a_file_that_can_no_longer_be_read_is_the_call_s_error() {
    use std::os::unix::fs::PermissionsExt;
    let test = "a_file_that_can_no_longer_be_read_is_the_call_s_error";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-mode");
    let database = dir.join("db");
    build(&database, &fasta(&[0], "first", false), false);
    let sequences = dir.join("db.psq");
    let mode = |mode: u32| {
        let permissions = std::fs::Permissions::from_mode(mode);
        std::fs::set_permissions(&sequences, permissions).unwrap();
    };
    let mut session = Compared::open(Program::Blastp, &[], text(&database));
    assert_eq!(session.call(false).unwrap(), ["s0"]);
    mode(0o000);
    if std::fs::File::open(&sequences).is_ok() {
        eprintln!("skipped: this user reads every file");
        return;
    }
    session.call(true).unwrap_err();
    mode(0o644);
    assert_eq!(session.call(true).unwrap(), ["s0"]);
}

// `Session::batches` opens a changed database to read the size of its first batch (BLASTN's
// mixer): the files of that opening are recorded as a search's are.
#[test]
fn the_files_that_a_batches_call_opens_are_recorded() {
    let test = "the_files_that_a_batches_call_opens_are_recorded";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    for (program, extension) in [(Program::Blastn, "nal"), (Program::Blastp, "pal")] {
        let nucleotide = program == Program::Blastn;
        let dir = TempDir::unique("session-batches");
        for (volume, record) in [("db.00", 0), ("db.01", 2)] {
            let records = fasta(&[record], "volume", nucleotide);
            build(&dir.join(volume), &records, nucleotide);
        }
        let alias = |volumes: &str| {
            let text = format!("TITLE t\nDBLIST {volumes}\n");
            std::fs::write(dir.join("db").with_extension(extension), text).unwrap();
        };
        alias("db.00");
        let mut session = Compared::open(program, &[], text(&dir.join("db")));
        assert_eq!(session.call(false).unwrap(), ["s0"]);
        alias("db.00 db.01");
        let queries = Queries::new(&session.query);
        let batches: Vec<_> = session.session.batches(queries).unwrap().collect();
        let inputs = Inputs::database(&session.query, &session.database);
        let alone: Vec<_> = run_batches_written(&session.search, inputs)
            .unwrap()
            .collect();
        assert_eq!(batches, alone);
        assert_eq!(session.call(false).unwrap(), ["s0", "s2"]);
        alias("db.01");
        assert_eq!(session.call(true).unwrap(), ["s2"]);
    }
}

#[test]
fn a_call_that_fails_leaves_the_database_open() {
    let test = "a_call_that_fails_leaves_the_database_open";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-error");
    let database = dir.join("db");
    build(&database, &fasta(&[0, 1, 2], "first", false), false);
    let mut session = Compared::open(Program::Blastp, &[], text(&database));
    let hits = session.call(false).unwrap();
    for format in ["99", "6 no_such_column", "17"] {
        session.formats = vec![format];
        let failed = session.call(false);
        assert_eq!(failed.is_err(), format != "6 no_such_column", "{format}");
        session.formats = vec!["6", "0"];
        assert_eq!(session.call(false).unwrap(), hits);
    }
    // An input that blastp does not take, and a report file in a folder that is not there.
    let before = SEARCH_OPENINGS.load(Relaxed);
    let matrix = dir.join("matrix");
    let refused = session.session.run_collect(Queries::pssm(&matrix), &["6"]);
    let query = session.query.clone();
    let nowhere = dir.join("nowhere/report");
    let unwritten =
        session
            .session
            .run_to_file(Queries::new(&query), "6", &nowhere, &mut Vec::<u8>::new());
    assert_eq!(SEARCH_OPENINGS.load(Relaxed), before);
    let inputs = Inputs::pssm_database(&matrix, &session.database);
    let alone = run_collect_written(&session.search, inputs, &["6"]);
    assert_eq!(refused.unwrap_err(), alone.unwrap_err().error);
    assert!(unwritten.is_err());
    // The search itself fails: its report's writer does.
    let mut report = Fails;
    let unwritten = session.session.run(
        Queries::new(&query),
        &mut [("6", &mut report)],
        &mut Vec::<u8>::new(),
    );
    assert!(unwritten.is_err());
    assert_eq!(session.call(false).unwrap(), hits);
}

/// A report writer that fails.
struct Fails;

impl Write for Fails {
    fn write(&mut self, _: &[u8]) -> io::Result<usize> {
        Err(io::Error::other("the report's writer"))
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// A report writer that panics.
struct Panics;

impl Write for Panics {
    fn write(&mut self, _: &[u8]) -> io::Result<usize> {
        panic!("the report's writer");
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn a_call_after_a_panic_opens_the_database_again() {
    let test = "a_call_after_a_panic_opens_the_database_again";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = TempDir::unique("session-panic");
    let database = dir.join("db");
    build(&database, &fasta(&[0, 1, 2], "first", false), false);
    // A list whose warning is a message of the opening.
    let list = dir.join("ids");
    std::fs::write(&list, "s0\nno_such_id\n").unwrap();
    for threads in ["1", "3"] {
        let argv = ["-seqidlist", text(&list), "-num_threads", threads];
        let mut session = Compared::open(Program::Blastp, &argv, text(&database));
        assert_eq!(session.call(false).unwrap(), ["s0"]);
        let query = session.query.clone();
        let panicked = catch_unwind(AssertUnwindSafe(|| {
            let mut report = Panics;
            session.session.run(
                Queries::new(&query),
                &mut [("6", &mut report)],
                &mut Vec::<u8>::new(),
            )
        }));
        assert!(panicked.is_err());
        assert_eq!(session.call(true).unwrap(), ["s0"]);
        assert_eq!(session.call(false).unwrap(), ["s0"]);
    }
}

// What a call asks the file system: one `stat` for each file that the opening or a search read and
// for each place where a name was looked for and no file was; nothing for each sequence or call.
#[test]
fn a_call_asks_once_for_each_file_and_place() {
    let test = "a_call_asks_once_for_each_file_and_place";
    if !in_child(module_path!(), test, &[("BLASTDB", "")]) {
        return;
    }
    let temp = TempDir::unique("session-count");
    // Without a symbolic link on the way, which the record would hold.
    let dir = ncbi_dir(&temp);
    let volumes = 12;
    let volume_names: Vec<_> = (0..volumes).map(|at| format!("db.{at:02}")).collect();
    for (at, name) in volume_names.iter().enumerate() {
        build(&dir.join(name), &fasta(&[at % 3], "volume", false), false);
    }
    let alias = format!("TITLE t\nDBLIST {}\n", volume_names.join(" "));
    std::fs::write(dir.join("db.pal"), alias).unwrap();
    let cwd = TempDir::unique("session-count-cwd");
    std::env::set_current_dir(&*cwd).unwrap();
    let mut session = Compared::open(Program::Blastp, &[], text(&dir.join("db")));
    // The files' extensions with their number, those of the places in the database's folder and in
    // the working directory, and the places that are of no volume.
    let count = |session: &Compared| {
        let [files, places, links] = session.names();
        assert!(links.is_empty(), "{links:?}");
        let mut counts = std::collections::BTreeMap::new();
        for file in files.iter().chain(&places) {
            let name = file.file_name().unwrap().to_str().unwrap();
            let kind = match name.rsplit_once('.') {
                Some((stem, kind)) if volume_names.iter().any(|name| name == stem) => kind,
                _ => name,
            };
            let there = if files.contains(file) { "" } else { "no " };
            let folder = if file.starts_with(&dir) { "" } else { "cwd/" };
            *counts.entry(format!("{there}{folder}{kind}")).or_insert(0) += 1;
        }
        counts
    };
    let opened = count(&session);
    let of_volumes = ["pin", "pdb", "no pal", "no cwd/pin"];
    // The opening looks for the files that a search opens at their first reads only where it makes
    // room for them (`SeqDb::reserve_on_demand_files`: Unix); elsewhere the first call's search
    // records them, before it reads them.
    let at_first_read = ["phr", "psq"].map(|kind| (kind.to_string(), volumes));
    let mut expected: std::collections::BTreeMap<_, _> = of_volumes
        .iter()
        .map(|kind| (kind.to_string(), volumes))
        .collect();
    if cfg!(unix) {
        expected.extend(at_first_read.clone());
    }
    expected.insert("db.pal".to_string(), 1);
    expected.insert("no index.alx".to_string(), 1);
    assert_eq!(opened, expected);
    session.call(false).unwrap();
    expected.extend(at_first_read);
    expected.insert("no cwd/taxdb.bti".to_string(), 1);
    assert_eq!(count(&session), expected);
    session.call(false).unwrap();
    assert_eq!(
        count(&session),
        expected,
        "a later call reads no other file"
    );
}
