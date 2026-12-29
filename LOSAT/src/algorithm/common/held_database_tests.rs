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
