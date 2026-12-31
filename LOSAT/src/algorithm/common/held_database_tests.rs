use super::super::database::open_search_database;
use super::*;

const RPT: &[u8] = b"tests/db_search/rpt_d4";
const EDGE: &[u8] = b"tests/db_search/dbmask/edge1";

/// A program's database type with no field of its own.
struct TestDatabase {
    db: SeqDb,
    name: Vec<u8>,
    taxdb: TaxdbRun,
}

impl SearchDatabase for TestDatabase {
    const SEQTYPE: SeqType = SeqType::Nucleotide;

    fn db(&self) -> &SeqDb {
        &self.db
    }

    fn db_mut(&mut self) -> &mut SeqDb {
        &mut self.db
    }

    fn db_name(&self) -> &[u8] {
        &self.name
    }

    fn taxdb_mut(&mut self) -> &mut TaxdbRun {
        &mut self.taxdb
    }

    fn begin_own_fields(&mut self) {}
}

fn opening(name: &[u8]) -> OpenedDatabase {
    open_search_database(name, TestDatabase::SEQTYPE, &ApplicationSettings::default())
}

/// How a search got its database.
#[derive(Debug, PartialEq)]
enum Got {
    Held,
    Handed,
    Opened,
}

/// The database `name` of a search on `held`, and how the search got it.
fn open(held: &mut HeldDatabase<TestDatabase>, name: &[u8]) -> (Got, TestDatabase) {
    let mut got = Got::Held;
    let database = held
        .open(name, 0, &mut std::io::sink(), None, |_, handed| {
            got = match handed {
                Some(_) => Got::Handed,
                None => Got::Opened,
            };
            Ok(TestDatabase {
                db: handed.unwrap_or_else(|| opening(name))?,
                name: name.to_vec(),
                taxdb: TaxdbRun::default(),
            })
        })
        .expect("the database opens");
    assert_eq!(database.db_name(), name);
    (got, database)
}

/// A search of `name` on `held`: how it got its database, and the database's letters.
fn search(held: &mut HeldDatabase<TestDatabase>, name: &[u8]) -> (Got, u64) {
    let (got, database) = open(held, name);
    let letters = database.db().total_length();
    held.search_opened(database, |_| Ok(())).unwrap();
    (got, letters)
}

// No NCBI counterpart: NCBI's application opens the one `-db` of its run.
/// What is held for one `-db` value (the database, an opening made before the search, the total)
/// serves that value only: another one opens its own database.
#[test]
fn another_db_value_opens_its_own_database() {
    let settings = ApplicationSettings::default();
    let (rpt, edge) = (2488_u64, 7360_u64);
    let mut held = HeldDatabase::default();
    assert_eq!(search(&mut held, RPT), (Got::Opened, rpt));
    assert_eq!(search(&mut held, RPT), (Got::Held, rpt));
    assert_eq!(held.total_length(RPT, &settings, false), rpt as i64);
    // The database.
    assert_eq!(search(&mut held, EDGE), (Got::Opened, edge));
    // The total, whose opening the next search of its name takes.
    assert_eq!(held.total_length(EDGE, &settings, false), edge as i64);
    assert_eq!(held.total_length(RPT, &settings, false), rpt as i64);
    assert_eq!(search(&mut held, RPT), (Got::Handed, rpt));
    // An opening made before the search.
    held.hand_opening(EDGE, opening(EDGE));
    assert_eq!(search(&mut held, EDGE), (Got::Handed, edge));
    held.hand_opening(RPT, opening(RPT));
    assert_eq!(search(&mut held, EDGE), (Got::Opened, edge));
}

// No NCBI counterpart: the opening of a library session (`api::open_session`).
/// A search that only opens its database ends before its search and gives the database back, also
/// where the database is another than the one held; the next search reads it.
#[test]
fn a_search_that_only_opens_leaves_its_database_to_the_next() {
    let mut held = HeldDatabase::default();
    search(&mut held, EDGE);
    held.set_only_opens(true);
    let (got, database) = open(&mut held, RPT);
    assert_eq!(got, Got::Opened);
    held.search_opened(database, |_| panic!("the search starts"))
        .unwrap();
    held.set_only_opens(false);
    assert_eq!(search(&mut held, RPT).0, Got::Held);
}

// No NCBI counterpart: NCBI's application ends with the error of its one opening.
/// The error of an opening made for the mixer's size goes to the run's next search, and no total is
/// kept with it; the next call of a session starts without the error
/// (`HeldDatabase::drop_failed_opening`), and with an opening that did not fail.
#[test]
fn a_failed_opening_is_kept_for_its_run_alone() {
    let settings = ApplicationSettings::default();
    let dir = crate::utils::test_dir::TempDir::unique("held-failed");
    let name = dir.join("db").to_str().unwrap().as_bytes().to_vec();
    let total = |held: &mut HeldDatabase<TestDatabase>| held.total_length(&name, &settings, false);
    let mut held = HeldDatabase::default();
    assert_eq!(total(&mut held), 0);
    for extension in ["nhr", "nin", "nsq"] {
        let from = format!("tests/db_search/rpt_d4.{extension}");
        std::fs::copy(from, dir.join("db").with_extension(extension)).unwrap();
    }
    // The same run: the opening that failed is the one its search takes, and the last.
    assert_eq!(total(&mut held), 0);
    let taken = held.open(&name, 0, &mut std::io::sink(), None, |_, handed| {
        Err(handed
            .expect("the mixer's opening")
            .expect_err("it failed")
            .into())
    });
    assert!(taken.is_err());
    assert_eq!(total(&mut held), 2488);
    held.drop_failed_opening();
    assert_eq!(search(&mut held, &name), (Got::Handed, 2488));
    // Another run, whose search never came.
    let mut held = HeldDatabase::<TestDatabase>::default();
    held.hand_opening(&name, opening(b"tests/db_search/no_such_database"));
    assert_eq!(total(&mut held), 0);
    held.drop_failed_opening();
    assert_eq!(total(&mut held), 2488);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2478-2511
/// The list of a run is read for the search that opens the database; the later searches write the
/// messages of that read again and read nothing, until another `-db` value is asked for.
#[test]
fn a_list_is_read_once_for_each_opening() {
    let mut held = HeldDatabase::<TestDatabase>::default();
    let mut reads = 0;
    let mut list = |held: &mut HeldDatabase<TestDatabase>, name: &[u8]| {
        let mut written = Vec::new();
        let list = held
            .list(Some(name), &mut written, None, |writes| {
                reads += 1;
                writes.cerr(b"a dropped token\n")?;
                Ok(Some(DbList::Taxids(crate::seqdb::TaxidList::Positive(
                    [9606].into(),
                ))))
            })
            .unwrap();
        assert_eq!(written, b"a dropped token\n");
        (list.is_some(), reads)
    };
    assert_eq!(list(&mut held, RPT), (true, 1));
    // A search that ended before it opened the database: the next reads the list again.
    assert_eq!(list(&mut held, RPT), (true, 2));
    assert_eq!(search(&mut held, RPT).0, Got::Opened);
    for _ in 0..2 {
        assert_eq!(list(&mut held, RPT), (false, 2));
        assert_eq!(search(&mut held, RPT).0, Got::Held);
    }
    assert_eq!(list(&mut held, EDGE), (true, 3));
    assert_eq!(search(&mut held, EDGE).0, Got::Opened);
}

// No NCBI counterpart: LOSAT's own guard.
/// A search that was told that the held database has its list opens no database without it: neither
/// one of another name, nor its own where the held one is gone.
#[test]
fn a_search_whose_list_is_in_the_held_database_opens_no_other() {
    let read_again = |held: &mut HeldDatabase<TestDatabase>| {
        held.list(Some(RPT), &mut std::io::sink(), None, |_| Ok(None))
            .unwrap()
    };
    let refused = |held: &mut HeldDatabase<TestDatabase>, name: &[u8]| {
        let opened = held.open(name, 0, &mut std::io::sink(), None, |_, _| {
            panic!("the search opens a database without its list")
        });
        opened.err().expect("an error").to_string()
    };
    for (name, gone) in [(EDGE, false), (RPT, true)] {
        let mut held = HeldDatabase::default();
        read_again(&mut held);
        search(&mut held, RPT);
        read_again(&mut held);
        // A search reads the held database and has not given it back.
        let _read = gone.then(|| open(&mut held, RPT));
        assert!(refused(&mut held, name).contains("internal error"));
        // The next search starts anew.
        read_again(&mut held);
        assert_eq!(search(&mut held, RPT).0, Got::Opened);
    }
}
