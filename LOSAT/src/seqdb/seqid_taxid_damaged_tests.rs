//! Damaged copies of the files that map ids and taxids to OIDs, and of the taxonomy name files.
//!
//! The first three tests build the damage that once drove a reader to allocate or loop far past
//! what the file holds: the volume tables of the LMDB file of version 5 (`tax_files::volumes`),
//! the string ISAM index of version 4 (`StringIsam::load_data`) and the taxonomy SQLite file
//! (`TaxonomySqlite::open_named`). Each case was a process abort (a failed allocation) or a loop
//! that did not end before the fix; now each is an error.
//!
//! The sweeps after them damage, in the form of `damaged_files_tests.rs` (whose generator, cases
//! and temporary directory they share; the reading functions are in `exercise_tests.rs`), the id
//! list files (text and binary), the string (`.?si`, `.?sd`) and numeric (`.?ni`, `.?nd`) ISAM
//! files of version 4, the PIG ISAM (`.ppi`, `.ppd`), the lookup files of two LMDB databases of
//! version 5 (`.?db`, `.?tf`, `.?to`, `.?ot`, `.?os`) and the taxonomy name files (`taxdb.bti`,
//! `taxdb.btd`). After each damage the files are read through the lookups of `-seqidlist`,
//! `-negative_seqidlist`, `-taxids`, `-negative_taxids`, `blastdbcmd -entry` and `-entry_batch`,
//! the search's lookup of the reported Seq-ids and the taxonomy columns: directly and, where a
//! database is needed, through [`SeqDb`]. Any result but a panic or a hang is accepted. Every
//! value read (header fields included) and every error text goes into a digest; each target must
//! have seeded rounds in which every reader opened and the digest differs from the intact copy's
//! (the damage reached a reader that did not refuse it at opening), and the restored files must
//! read as the intact ones did. The loops over OIDs and ordinal ids stop at `MAX_OIDS`. The
//! taxonomy SQLite file is swept by `damaged_files_never_panic` (`tax_sqlite.rs`), and the LMDB
//! pages themselves by `corrupt_files_give_errors_not_panics` (`lmdb_read.rs`).

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};

use super::damaged_files_tests::{cases, cases_of, copy_fixtures, name, Rng, ROUNDS};
use super::exercise_tests::{
    file_gis, read_isams, read_lists, read_lmdb_files, read_pigs, read_taxdb, read_tx, string_keys,
    taxsqlite_dir, IsamQueries, ID_LIST_FILES,
};
use super::isam::{NegativeOids, SiOid, StringIsam};
use super::lmdb_read::Env;
use super::tax_files;
use super::tax_sqlite::TaxonomySqlite;
use super::{SeqDb, SeqType};
use crate::read_trace_tests::Trace;
use crate::utils::test_dir::TempDir;

fn lmdb_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/lmdb")
}

fn ids_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids")
}

/// Sets `md_entries` (offset 32 of the 48-byte `MDB_db` record) of the named database `name`
/// at every match of its node (`flags, key size, key, record`) in `file`, live or stale.
fn set_entries(file: &mut [u8], name: &[u8], entries: u64) -> usize {
    let mut node = vec![2u8, 0];
    node.extend_from_slice(&(name.len() as u16).to_le_bytes());
    node.extend_from_slice(name);
    let mut found = 0;
    let mut at = 0;
    while let Some(i) = file[at..]
        .windows(node.len())
        .position(|w| w == node.as_slice())
    {
        let record = at + i + node.len();
        file[record + 32..record + 40].copy_from_slice(&entries.to_le_bytes());
        found += 1;
        at = record;
    }
    found
}

/// `md_entries` of both volume tables set to a count that the file cannot hold. Before the fix the
/// count of 2^28 ran 84 s up to 4.2 GB, then aborted on an allocation of 8 GiB (under an 8 GB
/// address-space limit); 2^32 - 1 entries would ask for about 128 GiB.
#[test]
fn volume_tables_with_more_entries_than_the_file_holds_are_errors() {
    for name in ["p5.pdb", "mv.pdb"] {
        let mut file = std::fs::read(lmdb_dir().join(name)).unwrap();
        let intact = Env::open(&file).unwrap();
        let volumes = tax_files::volumes(&intact).unwrap();
        assert!(!volumes.is_empty());
        for entries in [1u64 << 28, u64::from(u32::MAX)] {
            assert!(set_entries(&mut file, b"volname", entries) > 0, "{name}");
            assert!(set_entries(&mut file, b"volinfo", entries) > 0, "{name}");
            let env = Env::open(&file).unwrap();
            let error = tax_files::volumes(&env).unwrap_err().to_string();
            assert_eq!(
                error,
                format!("Volinfo error : {entries} volumes"),
                "{name}"
            );
            assert!(!tax_files::is_ncbi_volume_error(&error), "{name}: {error}");
        }
    }
}

/// `num_terms` and `page_size` of a string ISAM index rewritten to numbers that pass the header
/// checks (`(samples - 1) * page < terms <= samples * page`) but that the data file cannot hold.
/// Before the fix the first page read asked for 11.4 GB at once (an abort under an 8 GB
/// address-space limit).
#[test]
fn string_isam_pages_larger_than_the_data_file_are_errors() {
    let dir = TempDir::unique("damaged-ids-isam");
    let index = std::fs::read(ids_dir().join("prot_v4.psi")).unwrap();
    let samples = u32::from_be_bytes(index[16..20].try_into().unwrap());
    assert_eq!(samples, 3, "the fixture's sample count");
    let page: u32 = 715_000_000;
    let terms: u32 = 2 * page + 1;
    let mut damaged = index.clone();
    damaged[12..16].copy_from_slice(&terms.to_be_bytes());
    damaged[20..24].copy_from_slice(&page.to_be_bytes());
    let (idx, dat) = (dir.join("d.psi"), dir.join("d.psd"));
    std::fs::write(&idx, &damaged).unwrap();
    std::fs::copy(ids_dir().join("prot_v4.psd"), &dat).unwrap();
    let isam = StringIsam::open(&idx, &dat).unwrap();
    // The batch functions read a whole page of `page_size` records (`load_data`).
    let mut ids = [
        SiOid::new(b"xp_000011.2".to_vec()),
        SiOid::new(b"0008123a".to_vec()),
    ];
    let error = isam
        .ids_to_oids(0, &mut ids, &mut false)
        .unwrap_err()
        .to_string();
    assert!(error.contains("string ISAM data page"), "{error}");
    let mut negative = NegativeOids::new();
    let mut list = vec![b"xp_000011.2".to_vec()];
    let error = isam
        .negative_scan(0, 10, &mut list, &mut negative)
        .unwrap_err()
        .to_string();
    assert!(error.contains("string ISAM data page"), "{error}");
    // The intact index gives the OID of the same key.
    let intact = StringIsam::open(
        &ids_dir().join("prot_v4.psi"),
        &ids_dir().join("prot_v4.psd"),
    )
    .unwrap();
    let mut ids = [SiOid::new(b"xp_000011.2".to_vec())];
    intact.ids_to_oids(0, &mut ids, &mut false).unwrap();
    assert_eq!(ids[0].oid, Some(11));
}

/// A taxonomy SQLite file whose `sqlite_master` tree is a chain of interior pages, each pointing
/// at the next page from every cell and from its right-most pointer (a tree of 58 * 72^5 leaves
/// on 7 pages), and whose header claims 2^32 - 1 pages.
fn branching_sqlite() -> Vec<u8> {
    let mut b = std::fs::read(taxsqlite_dir().join("p512.sqlite3")).unwrap();
    let ps = 512usize;
    assert_eq!(u16::from_be_bytes([b[16], b[17]]) as usize, ps);
    b[28..32].copy_from_slice(&u32::MAX.to_be_bytes());
    let counter: [u8; 4] = b[24..28].try_into().unwrap();
    b[92..96].copy_from_slice(&counter);
    for pg in 1..=7usize {
        let base = (pg - 1) * ps;
        let h = if pg == 1 { 100 } else { 0 };
        b[base + h..base + ps].fill(0);
        let page = &mut b[base..base + ps];
        if pg == 7 {
            // One row: a page below the root without cells is corrupt by itself. Its columns are
            // NULL, only `rootpage` is 2: a row without a root page is corrupt too.
            let row = [7, 1, 6, 0, 0, 0, 1, 0, 2];
            let content = ps - row.len();
            page[h] = 0x0d;
            page[h + 3..h + 5].copy_from_slice(&1u16.to_be_bytes());
            page[h + 5..h + 7].copy_from_slice(&(content as u16).to_be_bytes());
            page[h + 8..h + 10].copy_from_slice(&(content as u16).to_be_bytes());
            page[content..].copy_from_slice(&row);
            continue;
        }
        page[h] = 0x05;
        let k = (ps - h - 12) / 7;
        let mut content = ps;
        for i in 0..k {
            content -= 5;
            page[content..content + 4].copy_from_slice(&((pg + 1) as u32).to_be_bytes());
            page[content + 4] = 1;
            let ptr = h + 12 + 2 * i;
            page[ptr..ptr + 2].copy_from_slice(&(content as u16).to_be_bytes());
        }
        page[h + 3..h + 5].copy_from_slice(&(k as u16).to_be_bytes());
        page[h + 5..h + 7].copy_from_slice(&(content as u16).to_be_bytes());
        page[h + 8..h + 12].copy_from_slice(&((pg + 1) as u32).to_be_bytes());
    }
    b
}

/// Before the fix the walk of `sqlite_master` did not end: the tree is not cyclic, so the depth
/// limit is never reached, and the page budget (the header's page count plus 64) was 2^32 + 63.
/// SQLite refuses the file (`database disk image is malformed`).
#[test]
fn sqlite_header_page_count_past_the_file_is_an_error() {
    let file = branching_sqlite();
    let error = TaxonomySqlite::open(&file)
        .err()
        .expect("must not open")
        .to_string();
    assert!(
        error.contains("the header gives more pages than the file holds"),
        "{error}"
    );
    // The header's count alone, as SQLite 3.51.1 reads it: 248 pages on a file of 247 pages is
    // malformed; on 247 pages and 100 bytes (248 pages rounded up) the file opens.
    let mut file = std::fs::read(taxsqlite_dir().join("p512.sqlite3")).unwrap();
    assert_eq!(file.len(), 247 * 512);
    let counter: [u8; 4] = file[24..28].try_into().unwrap();
    file[92..96].copy_from_slice(&counter);
    file[28..32].copy_from_slice(&247u32.to_be_bytes());
    assert!(TaxonomySqlite::open(&file).is_ok());
    file[28..32].copy_from_slice(&248u32.to_be_bytes());
    let error = TaxonomySqlite::open(&file)
        .err()
        .expect("248 pages on 247")
        .to_string();
    assert!(error.contains("malformed"), "{error}");
    file.extend_from_slice(&[0; 100]);
    assert!(TaxonomySqlite::open(&file).is_ok());
}

/// Damages each file of `targets` in `dir` in turn (the others intact) and runs `read` on the
/// directory after each damage. Fails listing every case that panicked, every target with no
/// seeded round in which all `opens` readers opened and gave something other than the intact
/// files, and every target whose restored file reads otherwise than the intact one.
pub(super) fn sweep(
    tag: &str,
    dir: &TempDir,
    targets: &[&str],
    opens: usize,
    read: impl Fn(&Path, &mut Trace),
) {
    sweep_with((256, ROUNDS), tag, dir, targets, opens, read);
}

/// Ends the test process, naming the case, when one case of the sweep `tag` takes 5 minutes: a
/// reading that does not end cannot be stopped from outside its thread. The sweep sends each case's
/// name when it starts, and drops the sender when it ends.
fn watch_for_hangs(tag: &str) -> std::sync::mpsc::Sender<String> {
    use std::sync::mpsc::RecvTimeoutError;
    const LIMIT: std::time::Duration = std::time::Duration::from_secs(300);
    let (started, cases) = std::sync::mpsc::channel();
    let tag = tag.to_owned();
    std::thread::spawn(move || {
        let mut running = "the intact files".to_owned();
        loop {
            match cases.recv_timeout(LIMIT) {
                Ok(case) => running = case,
                Err(RecvTimeoutError::Disconnected) => return,
                Err(RecvTimeoutError::Timeout) => {
                    eprintln!("{tag}: {running}: the reading did not end in {LIMIT:?}");
                    std::process::abort();
                }
            }
        }
    });
    started
}

/// [`sweep`] with at most `cuts` cut lengths and `rounds` seeded rounds of each target
/// ([`cases_of`]), for large files.
pub(crate) fn sweep_with(
    (cuts, rounds): (usize, usize),
    tag: &str,
    dir: &TempDir,
    targets: &[&str],
    opens: usize,
    read: impl Fn(&Path, &mut Trace),
) {
    let read_all = || {
        let mut trace = Trace::default();
        read(dir, &mut trace);
        trace.finish()
    };
    let started = watch_for_hangs(tag);
    let intact = read_all();
    assert_eq!(
        intact.0, opens,
        "{tag}: the readers of the intact files must open"
    );
    let mut problems = Vec::new();
    for target in targets {
        let path = dir.join(target);
        let orig = std::fs::read(&path).unwrap();
        let mut rng = Rng::seeded(&format!("{tag}/{target}"));
        let (mut seeded_opened, mut seeded_reached) = (0, 0);
        for case in cases_of(&orig, &mut rng, cuts, rounds) {
            std::fs::write(&path, &case.bytes).unwrap();
            started
                .send(format!("{target}: {}", case.describe()))
                .unwrap();
            match catch_unwind(AssertUnwindSafe(&read_all)) {
                Err(_) => problems.push(format!("{target}: {} panicked", case.describe())),
                Ok((opened, digest)) if case.round.is_some() && opened == opens => {
                    seeded_opened += 1;
                    seeded_reached += usize::from(digest != intact.1);
                }
                Ok(_) => {}
            }
        }
        std::fs::write(&path, &orig).unwrap();
        if seeded_reached == 0 {
            problems.push(format!(
                "{target}: the seeded damage did not reach the readers past their opening \
                 (opened {seeded_opened}, read otherwise {seeded_reached})"
            ));
        }
        if read_all() != intact {
            problems.push(format!("{target}: the restored file reads otherwise"));
        }
    }
    assert!(
        problems.is_empty(),
        "{tag}: {} problems:\n{}",
        problems.len(),
        problems.join("\n")
    );
}

fn sweep_isams(stem: &str, seqtype: SeqType) {
    let dir = TempDir::unique(&format!("damaged-ids-{stem}"));
    copy_fixtures(&dir, &ids_dir(), &[stem]);
    let letter = match seqtype {
        SeqType::Protein => 'p',
        SeqType::Nucleotide => 'n',
    };
    let ext = |ext: &str| format!("{stem}.{letter}{ext}");
    let queries = IsamQueries::new(
        string_keys(&std::fs::read(dir.join(ext("sd"))).unwrap()),
        &file_gis(&std::fs::read(dir.join(ext("nd"))).unwrap()),
        SeqDb::open(&name(&dir, stem), seqtype).unwrap().num_seqs(),
    );
    assert!(
        queries.list.len() >= 6,
        "{stem}: list ids {:?}",
        queries.list
    );
    let targets = [ext("si"), ext("sd"), ext("ni"), ext("nd")];
    let targets: Vec<&str> = targets.iter().map(String::as_str).collect();
    // The string ISAM, its kept index, the numeric ISAM, the database and its two lookups.
    sweep(stem, &dir, &targets, 6, |dir, trace| {
        read_isams(dir, stem, seqtype, &queries, trace)
    });
}

#[test]
fn damaged_isam_files_never_panic() {
    sweep_isams("prot_v4", SeqType::Protein);
    sweep_isams("nucl_v4", SeqType::Nucleotide);
}

#[test]
fn damaged_pig_isam_files_never_panic() {
    let dir = TempDir::unique("damaged-ids-gp");
    let idlist = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    copy_fixtures(&dir, &idlist, &["gp"]);
    // The PIG ISAM, the database and its lookup.
    sweep("gp", &dir, &["gp.ppi", "gp.ppd"], 3, read_pigs);
}

#[test]
fn damaged_lmdb_lookup_files_never_panic() {
    let dir = TempDir::unique("damaged-lmdb-p5");
    copy_fixtures(&dir, &lmdb_dir(), &["p5"]);
    let pdb = std::fs::read(dir.join("p5.pdb")).unwrap();
    let volumes = tax_files::volumes(&Env::open(&pdb).unwrap()).unwrap();
    let num_oids = u32::try_from(tax_files::total_oids(&volumes)).unwrap();
    assert_eq!(num_oids, 7, "the OIDs of p5");
    let targets = ["p5.pdb", "p5.ptf", "p5.pto", "p5.pot", "p5.pos"];
    // The two LMDB environments and the two OID files.
    sweep("p5", &dir, &targets, 4, |dir, trace| {
        read_lmdb_files(dir, num_oids, trace)
    });
}

#[test]
fn damaged_lookup_files_of_a_database_never_panic() {
    let dir = TempDir::unique("damaged-lmdb-tx");
    copy_fixtures(&dir, &lmdb_dir(), &["tx"]);
    let targets = ["tx.pdb", "tx.ptf", "tx.pto", "tx.pot", "tx.pos"];
    // The database and its three lookups.
    sweep("tx", &dir, &targets, 4, read_tx);
}

#[test]
fn damaged_taxdb_files_never_panic() {
    let dir = TempDir::unique("damaged-taxdb");
    copy_fixtures(
        &dir,
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good"),
        &["taxdb"],
    );
    sweep("taxdb", &dir, &["taxdb.bti", "taxdb.btd"], 1, read_taxdb);
}

/// The id list files of every kind (text and binary; GIs, TIs, IPGs, taxids and Seq-ids), each
/// damaged copy read as each kind.
#[test]
fn damaged_id_list_files_never_panic() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let mut problems = Vec::new();
    let digest = |bytes: &[u8]| {
        let mut trace = Trace::default();
        read_lists(bytes, &mut trace);
        trace.finish().1
    };
    for list in ID_LIST_FILES {
        let orig = std::fs::read(dir.join(list)).unwrap();
        let intact = digest(&orig);
        let mut reached = false;
        for case in cases(&orig, &mut Rng::seeded(list)) {
            match catch_unwind(|| digest(&case.bytes)) {
                Ok(read) => reached |= case.round.is_some() && read != intact,
                Err(_) => problems.push(format!("{list}: {} panicked", case.describe())),
            }
        }
        if !reached {
            problems.push(format!("{list}: the seeded damage did not reach a reader"));
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}
