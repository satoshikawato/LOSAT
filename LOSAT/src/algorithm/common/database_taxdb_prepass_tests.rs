//! `taxdb_may_refuse`: the answer of the lookup of every sequence's taxid, with the
//! databases of `tests/fixtures/outfmt16/db` (`sprot_tax`: two sequences, taxid 9606;
//! `sprot_mixtax`: those two with taxid 10090 and a third with taxid 9606) and the taxonomy
//! databases of `tests/seqdb/taxdb`.
use super::*;
use crate::seqdb::alias::SearchPath;
use crate::seqdb::SeqType;
use crate::utils::test_dir::TempDir;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// A database and the empty current directory it was opened from (its search path keeps it for
/// the files looked for later), which is removed with it.
struct Opened {
    db: SeqDb,
    _cwd: TempDir,
}

impl std::ops::Deref for Opened {
    type Target = SeqDb;

    fn deref(&self) -> &SeqDb {
        &self.db
    }
}

/// The database `name` of `tests/fixtures/outfmt16/db` opened with `BLASTDB=taxdb`
/// (`None`: not set), from an empty current directory.
fn database(name: &str, taxdb: Option<&Path>) -> Opened {
    let cwd = TempDir::unique("prepass-cwd");
    let search = SearchPath::new(&cwd, taxdb.map(Path::as_os_str), None);
    let path = root().join("fixtures/outfmt16/db").join(name);
    let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), SeqType::Protein, &search).unwrap();
    Opened { db, _cwd: cwd }
}

fn variant(name: &str) -> PathBuf {
    root().join("seqdb/taxdb").join(name)
}

/// An empty current directory of the test `tag`, of its own for each call, which is removed
/// with what it holds when it is dropped, at the end of the test, passed or failed.
fn empty_cwd(tag: &str) -> TempDir {
    TempDir::unique(&format!("{tag}-cwd"))
}

/// The subject of each sequence of a database with parsed Seq-ids, by ordinal id.
fn parsed_subjects(db: &SeqDb) -> Vec<crate::report::db_subject::ParsedSubject> {
    (0..db.num_seqs())
        .map(|ordinal| {
            let set = db.defline_set(ordinal).unwrap();
            crate::report::db_subject::ParsedSubject::new(set).unwrap()
        })
        .collect()
}

/// The database `name` of `tests/db_search` opened with `BLASTDB=taxdb` (`None`: not set),
/// from the empty current directory `cwd`.
fn db_search(name: &str, taxdb: Option<&Path>, cwd: &Path) -> SeqDb {
    let search = SearchPath::new(cwd, taxdb.map(Path::as_os_str), None);
    let path = root().join("db_search").join(name);
    SeqDb::open_in(path.to_str().unwrap().as_bytes(), SeqType::Protein, &search).unwrap()
}

#[test]
fn a_reported_sequence_whose_seq_align_id_finds_another_record_first() {
    // tests/db_search/ids/make_ids.py (line DBID N1): the second database of an alias holds
    // the record of the first, which NCBI shows for it (`pdup_ab`), or the record with another
    // title, which it shows in its place (`pdup_ac`).
    let cwd = empty_cwd("found_instead");
    for (name, want) in [
        ("ids/pdup_ab", None),
        (
            "ids/pdup_ac",
            Some("lookup gives database sequence 0 first"),
        ),
        (
            "ids/pfound_v5",
            Some("lookup gives database sequence 0 first"),
        ),
    ] {
        let db = db_search(name, None, &cwd);
        let headers = HeaderReader::new(&db, false);
        let ReportedHeader::Parsed(subject) = read_header(&headers, 1, 0, "BLASTP").unwrap() else {
            panic!("{name}: a sequence with parsed Seq-ids");
        };
        match (
            subject.fetched(false, crate::report::db_subject::HitLoad::Loaded),
            want,
        ) {
            (Ok(()), None) => {}
            (Err(error), Some(text)) => assert!(error.contains(text), "{name}: {error}"),
            (got, _) => panic!("{name}: {got:?}"),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1447-1455 (quoted
// at `SeqidLookup::seqid_to_oids`): without `multi`, the lookup returns at the first OID.
/// Line DBID v4late (review 3 of line DBID loadord, H3): in a list of version 4 volumes whose
/// later volume's string ISAM index does not open (mode 000), NCBI's lookup of an id that an
/// earlier volume holds returns there (NCBI BLAST+ 2.17.0: exit status 0, probe
/// `blastdb-ids-20261021/R/v4late`), and so does LOSAT's lookup (`HeaderReader::resolution`,
/// which lists no other holder: NCBI's places hold only what the run loaded, line DBID hr-1):
/// what the lookup gives (the subject, the same record, another one) is the answer. An id that
/// only the later volume can hold, or any id where that volume comes first, opens it: NCBI's
/// stop. What the prefetch reads (review 1 of the item, H1 and H2): what the lookup gives, whose
/// definition line `GetBioseq` may reject (NCBI then stops).
#[cfg(unix)]
#[test]
fn a_later_volume_whose_isam_does_not_open_is_not_read_where_the_lookup_returns_before_it() {
    use crate::report::db_subject::FoundInstead;
    use std::os::unix::fs::PermissionsExt;
    // A directory of its own, made empty: a file of mode 000 left by a run before cannot be
    // copied over.
    let cwd = empty_cwd("v4late");
    let source = root().join("db_search/multidb");
    // `l5a`: a copy of l5e, whose name sorts before l5c's (the volumes of a list are in the order
    // of their names, as NCBI's).
    for (stem, from) in [
        ("l5c", "l5c"),
        ("l5e", "l5e"),
        ("l5a", "l5e"),
        ("l5b", "l5b"),
        ("l6o", "l6o"),
        ("l6u", "l6u"),
    ] {
        for ext in ["phr", "pin", "pog", "psd", "psi", "psq"] {
            let to = cwd.join(format!("{stem}.{ext}"));
            std::fs::copy(source.join(format!("{from}.{ext}")), &to).unwrap();
            if ext == "psi" && !matches!(stem, "l5b" | "l5c") {
                std::fs::set_permissions(&to, std::fs::Permissions::from_mode(0o000)).unwrap();
            }
        }
    }
    if std::fs::File::open(cwd.join("l5e.psi")).is_ok() {
        // A user that reads every file (root): nothing fails to open.
        return;
    }
    let open = |list: &str, taxdb: Option<&str>| {
        let names = list
            .split(' ')
            .map(|stem| cwd.join(stem).to_str().unwrap().to_owned())
            .collect::<Vec<_>>()
            .join(" ");
        let taxdb = taxdb.map(|variant| root().join("seqdb/taxdb").join(variant));
        let search = SearchPath::new(&cwd, taxdb.as_deref().map(Path::as_os_str), None);
        SeqDb::open_in(names.as_bytes(), SeqType::Protein, &search).unwrap()
    };
    let subject_of = |db: &SeqDb, ordinal: u32| {
        let headers = HeaderReader::new(db, false);
        match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
            ReportedHeader::Parsed(subject) => subject,
            _ => panic!("{ordinal}: a sequence with parsed Seq-ids"),
        }
    };
    for (list, ordinal, instead, stops) in [
        // The subject's own record first, then the same record, then another one.
        ("l5c l5e", 0, None, false),
        ("l5c l5e", 1, None, false),
        ("l5c l6o", 1, Some(0), false),
        // `ref|NP_000004.1|`, which l5c does not hold, and l5c's id behind l5a.
        ("l5c l6u", 1, None, true),
        ("l5c l5a", 1, None, true),
    ] {
        let db = open(list, None);
        let subject = subject_of(&db, ordinal);
        if stops {
            assert!(
                subject.prefetch_stops().is_some_and(
                    |message| message.starts_with(b"Error: Could not open input file (")
                ),
                "{list} {ordinal}: {:?}",
                subject.found()
            );
            continue;
        }
        assert!(subject.prefetch_stops().is_none(), "{list} {ordinal}");
        match (subject.found(), instead) {
            (None, None) => {}
            (Some(FoundInstead::Sequence(got)), Some(want)) => {
                assert_eq!(got.ordinal(), want, "{list} {ordinal}")
            }
            (got, _) => panic!("{list} {ordinal}: {got:?}"),
        }
        let fetched = subject.fetched(false, crate::report::db_subject::HitLoad::Loaded);
        match instead {
            None => assert!(fetched.is_ok(), "{list} {ordinal}: {fetched:?}"),
            Some(_) => assert!(
                fetched
                    .unwrap_err()
                    .contains("lookup gives database sequence 0 first"),
                "{list} {ordinal}"
            ),
        }
        assert!(subject.pssm_read().is_ok(), "{list} {ordinal}");
    }
    // l5b, which the lookup of l5e's `ref|NP_000002.1|` gives first, holds it after
    // `ref|NP_000999.1|` in one definition line: NCBI's prefetch reads it and stops.
    let db = open("l5b l5e", None);
    let subject = subject_of(&db, 1);
    assert!(matches!(
        subject.found(),
        Some(FoundInstead::Sequence(other)) if other.ordinal() == 0
    ));
    let thrown = prefetch_reads(&db, 1, &subject, false, false, "BLASTP")
        .unwrap()
        .unwrap_err();
    assert!(
        thrown.contains("oid headers do not contain target gi/seq_id"),
        "{thrown}"
    );
    // The subject's own blob (taxid 9606), whatever the taxonomy database: no other holder is
    // listed, so the prefetch reads what the lookup gives.
    for taxdb in ["good", "bad_magic"] {
        let db = open("l5c l5e", Some(taxdb));
        for ordinal in [0, 1] {
            let blob = prefetch_reads(
                &db,
                ordinal,
                &subject_of(&db, ordinal),
                true,
                false,
                "BLASTP",
            )
            .unwrap()
            .unwrap_or_else(|reason| panic!("{taxdb} {ordinal}: {reason}"));
            assert_eq!(blob, Some(ordinal), "{taxdb} {ordinal}");
        }
    }
}

#[test]
fn the_same_record_with_other_taxids_is_shown_apart_by_the_reports_of_taxids_only() {
    // tests/db_search/ids/make_ids.py (line DBID N1b): `pdup_at` holds `gb|EEE00005.1|`
    // without a taxid then with taxid 9606, `pdup_tu` the other way, `pdup_no` twice with
    // taxid 99990 (the last entry of every variant of tests/seqdb/taxdb, whose lookup writes
    // the offset error of `offset_last_past_end`), `pdupe_at` an empty title without a taxid
    // then with 9606; `taxdb`, the variant on BLASTDB. `without`, `with`: the refusal without
    // the reports of taxids (`fetched(false)`) and with them. Sequence 0, which the lookup of
    // the shared id gives first, is refused for nothing: every load of that id gives its blob,
    // also after sequence 1 (line DBID hr-1, `ScopeWalk`; the static scan of the other holders
    // that refused it is gone), so the refusals are sequence 1's.
    let cwd = empty_cwd("other_taxids");
    let first = |n: u32| format!("lookup gives database sequence {n} first");
    let taxids = |n: u32| {
        format!("database sequence {n} also holds with the same definition lines and letters but other taxids (")
    };
    let title = |n: u32| {
        format!("database sequence {n} also holds with the same definition lines and letters but other taxids, from which")
    };
    let texts = |n: u32| {
        format!(
            "database sequence {n} also holds with the same definition lines and letters: where"
        )
    };
    let both = |text: String| (Some(text.clone()), Some(text));
    for (name, taxdb, ordinal, (without, with)) in [
        ("ids/pdup_at", None, 0, (None, None)),
        ("ids/pdup_at", None, 1, (None, Some(taxids(0)))),
        ("ids/pdup_tu", None, 0, (None, None)),
        ("ids/pdup_tu", None, 1, (None, Some(taxids(0)))),
        ("ids/pdup_at", Some("good"), 1, (None, Some(taxids(0)))),
        // Texts of opening at the run's first lookup, which only the copy with a taxid makes.
        ("ids/pdup_at", Some("bad_magic"), 0, (None, None)),
        ("ids/pdup_at", Some("bad_magic"), 1, both(texts(0))),
        ("ids/pdup_tu", Some("count_larger"), 1, both(texts(0))),
        // The warning of a short taxdb.btd, of a taxid that neither copy holds.
        (
            "ids/pdup_at",
            Some("offset_last_past_end"),
            1,
            (None, Some(taxids(0))),
        ),
        // The same taxids: the texts come at the same lookup, once a run.
        ("ids/pdup_no", None, 1, (None, None)),
        ("ids/pdup_no", Some("good"), 1, (None, None)),
        ("ids/pdup_no", Some("bad_magic"), 1, (None, None)),
        ("ids/pdup_no", Some("count_larger"), 0, (None, None)),
        ("ids/pdup_no", Some("offset_last_past_end"), 1, (None, None)),
        ("ids/pdup_no", Some("offset_last_past_end"), 0, (None, None)),
        // The same record without taxids looks nothing up.
        ("ids/pdup_ab", Some("offset_last_past_end"), 1, (None, None)),
        // An empty title made from the taxids where the taxonomy database is found, which the
        // reports of generated titles refuse (below).
        ("ids/pdupe_at", None, 0, (None, None)),
        ("ids/pdupe_at", Some("good"), 0, (None, None)),
        ("ids/pdupe_at", Some("good"), 1, (None, Some(taxids(0)))),
        // A taxonomy database that names no taxid: NCBI makes no title from them.
        ("ids/pdupe_at", Some("no_btd"), 1, (None, Some(taxids(0)))),
        (
            "ids/pdupe_at",
            Some("empty_fields"),
            1,
            (None, Some(taxids(0))),
        ),
        // One that writes a text at the run's first lookup, which only the copy with a taxid
        // makes.
        ("ids/pdupe_at", Some("bad_magic"), 0, (None, None)),
        // Another title is another record whatever the taxids.
        ("ids/pdup_ac", None, 1, both(first(0))),
    ] {
        let taxdb = taxdb.map(|variant| root().join("seqdb/taxdb").join(variant));
        let db = db_search(name, taxdb.as_deref(), &cwd);
        let headers = HeaderReader::new(&db, false);
        let ReportedHeader::Parsed(subject) = read_header(&headers, ordinal, 0, "BLASTP").unwrap()
        else {
            panic!("{name} {ordinal}: a sequence with parsed Seq-ids");
        };
        for (taxonomy, want) in [(false, &without), (true, &with)] {
            match (
                subject.fetched(taxonomy, crate::report::db_subject::HitLoad::Loaded),
                want,
            ) {
                (Ok(()), None) => {}
                (Err(error), Some(text)) => {
                    assert!(error.contains(text.as_str()), "{name} {ordinal}: {error}")
                }
                (got, _) => panic!("{name} {ordinal} {taxdb:?} {taxonomy}: {got:?}"),
            }
        }
        // Read after the other copy, the subject's load gives what its lookup gives.
        let ReportedHeader::Parsed(other) =
            read_header(&headers, 1 - ordinal, 0, "BLASTP").unwrap()
        else {
            panic!("{name} {}: a sequence with parsed Seq-ids", 1 - ordinal);
        };
        let mut walk = crate::report::db_subject::ScopeWalk::new(
            crate::report::db_subject::LoadsBefore::none(),
            Some(false),
        );
        walk.load(&other);
        // A copy of the record is the subject's own; another record that the lookup gives first
        // is the holder whose record the writers write (review 3 of line DBID hr-2a, M2).
        let load = walk.load(&subject);
        let held = matches!(load, crate::report::db_subject::HitLoad::Shown(shown)
            if shown.holder().is_some_and(|holder| subject.lookup_gives_holder(holder)));
        assert_eq!(
            held,
            name == "ids/pdup_ac",
            "{name} {ordinal} {taxdb:?}: {load:?}"
        );
        if !held {
            assert_eq!(
                load,
                crate::report::db_subject::HitLoad::Loaded,
                "{name} {ordinal} {taxdb:?}"
            );
        }
        // Line DBID N1b L1: outfmt 0 and the tabular word of a replaced id
        // (`ParsedSubject::generated_title_fetched`).
        let shown = name == "ids/pdupe_at"
            && ordinal == 1
            && taxdb.as_deref().is_some_and(|dir| dir.ends_with("good"));
        match subject.generated_title_fetched() {
            Ok(()) => assert!(!shown, "{name} {ordinal} {taxdb:?}"),
            Err(error) => assert!(
                shown && error.contains(&title(1 - ordinal)),
                "{name} {ordinal} {taxdb:?}: {error}"
            ),
        }
    }
}

#[test]
fn a_seq_align_id_of_any_kind_is_left_to_the_lookup() {
    // tests/db_search/ids/make_look_fasta.py (line DBID N2b): `Ok(None)`, NCBI's formatters find
    // the sequence itself; `Ok(Some(n))`, the lookup gives database sequence n first, which NCBI's
    // data loader does not keep for the id: the Bioseq handle is empty and every report writes
    // it (line DBID item pdbblank, which supersedes the refusal of line RG-KB item 12i); else
    // the text of the refusal.
    let cwd = empty_cwd("any_kind");
    let other = |n: u32| format!("lookup gives database sequence {n} first");
    let none = "formatters do not find the sequence".to_string();
    for (name, ordinal, want) in [
        ("ids/plook_v5", 1, Ok(None)),
        ("ids/plook_v5", 2, Ok(None)),
        ("ids/plook_v5", 3, Ok(None)),
        ("ids/plook_v5", 4, Err(none.clone())),
        ("ids/plook_v5", 5, Ok(None)),
        ("ids/plook_v5", 6, Ok(Some(5))),
        ("ids/plook_v5", 8, Ok(Some(7))),
        ("ids/plook_v5", 9, Ok(None)),
        ("ids/plook_v5", 10, Ok(None)),
        ("ids/plook_v5", 11, Ok(Some(4))),
        ("ids/plook_v5", 12, Err(none.clone())),
        ("ids/plook_v5", 13, Ok(None)),
        ("ids/plook_v4", 1, Err(none.clone())),
        ("ids/plook_v4", 2, Err(none.clone())),
        ("ids/plook_v4", 3, Ok(None)),
        ("ids/plook_v4", 4, Err(none.clone())),
        ("ids/plook_v4", 5, Ok(Some(6))),
        ("ids/plook_v4", 9, Ok(None)),
        ("ids/plook_v4", 11, Ok(Some(4))),
        ("ids/plook_v4", 12, Err(none.clone())),
        ("ids/plook_vz", 16, Ok(None)),
        ("ids/pshare_v5", 1, Ok(None)),
        (
            "ids/pshare_v5",
            2,
            Err("whose lookup in the database throws on the id itself".to_string()),
        ),
    ] {
        let db = db_search(name, None, &cwd);
        let headers = HeaderReader::new(&db, false);
        let ReportedHeader::Parsed(subject) = read_header(&headers, ordinal, 0, "BLASTP").unwrap()
        else {
            panic!("{name} {ordinal}: a sequence with parsed Seq-ids");
        };
        assert!(!subject.unfetchable(), "{name} {ordinal}");
        match (
            subject.fetched(false, crate::report::db_subject::HitLoad::Loaded),
            want,
        ) {
            (Ok(()), Ok(None)) => assert!(!subject.empty_handle(), "{name} {ordinal}"),
            (Ok(()), Ok(Some(n))) => assert!(
                subject.scope_finds_none_of_other()
                    && subject.empty_handle_cause().contains(&other(n)),
                "{name} {ordinal}: {}",
                subject.empty_handle_cause()
            ),
            (Err(error), Err(text)) => {
                assert!(error.contains(&text), "{name} {ordinal}: {error}")
            }
            (got, want) => panic!("{name} {ordinal}: {got:?}, want {want:?}"),
        }
    }
    // Another sequence holds the Seq-align id (review 1 of N2b; ids that differ in case alone,
    // review 2): NCBI's places give it where it was loaded before the subject's load (line DBID
    // hr-1, `ScopeWalk`), and the reports refuse the subject with its words; loaded first, the
    // subject is its own. A third sequence of the id of two copies of a record (`pdup_abc`,
    // another title) loads, by its own id, the first copy that the lookup gives: no load of the
    // copies gives it (`None`).
    use crate::report::db_subject::{LoadsBefore, ScopeWalk};
    let mut differ = Vec::new();
    for (name, ordinal, other, holder) in [
        ("ids/pshare_v5", 0, 1, Some(1)),
        ("ids/pshare_v4", 0, 1, Some(1)),
        ("ids/pshare_ab", 0, 1, Some(1)),
        ("ids/pshare_v5", 4, 5, Some(5)),
        ("ids/pshare_v4", 4, 5, Some(5)),
        ("ids/pshare_cd", 0, 2, Some(2)),
        ("ids/pshare_cd", 1, 3, Some(3)),
        ("ids/pdup_abc", 0, 2, None),
        ("ids/pdup_abc", 1, 2, None),
    ] {
        let db = db_search(name, None, &cwd);
        let headers = HeaderReader::new(&db, false);
        let parsed = |ordinal: u32| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
            ReportedHeader::Parsed(subject) => subject,
            _ => panic!("{name} {ordinal}: a sequence with parsed Seq-ids"),
        };
        let (subject, before) = (parsed(ordinal), parsed(other));
        let first = subject.fetched(false, crate::report::db_subject::HitLoad::Loaded);
        if first.is_err() {
            differ.push(format!("{name} {ordinal} read first: {first:?}"));
        }
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        walk.load(&before);
        let load = walk.load(&subject);
        match (load, holder) {
            (crate::report::db_subject::HitLoad::Shown(shown), Some(holder))
                if shown.holder().map(|holder| holder.ordinal()) == Some(holder) =>
            {
                let error = subject.fetched(false, load).unwrap_err();
                let words = format!("which database sequence {holder} also holds");
                if !error.contains(&words) {
                    differ.push(format!("{name} {ordinal} after {other}: {error}"));
                }
            }
            (crate::report::db_subject::HitLoad::Loaded, None) => {}
            _ => differ.push(format!("{name} {ordinal} after {other}: {load:?}")),
        }
    }
    assert!(differ.is_empty(), "{}", differ.join("\n"));
}

#[test]
fn the_prefetch_reads_a_subject_by_its_seq_align_id_as_ncbis_loader_does() {
    // Line DBID P3 (probes of `blastdb-ids-20261021/R/intmaxpf`): where no report reads the
    // Bioseq, `prefetch_reads` without texts (no `taxdb.bti` on this search path).
    let cwd = empty_cwd("prefetch_reads");
    let stops = "and then stops (oid headers do not contain target gi/seq_id)";
    for (name, ordinal, want) in [
        // `pdb|1ABC|A` of pshare_c, whose lookup gives it first, and `lcl|555`, which sequence
        // 1 also holds in a second definition line: read as itself where nothing loaded before
        // gives another (below, the walk where one did).
        ("ids/pshare_cd", 0, Ok(Some(0))),
        ("ids/pshare_v5", 0, Ok(Some(0))),
        ("ids/pshare_v5", 1, Ok(Some(1))),
        // `gnl|BL_ORD_ID|0` stored with a text tag.
        (
            "ids/pshare_v5",
            2,
            Err("whose lookup in the database throws on the id itself"),
        ),
        // An id that the lookup finds nowhere, and one that it finds first on sequence 5,
        // none of whose ids compares equal: nothing is read.
        ("ids/plook_v5", 4, Ok(None)),
        ("ids/plook_v5", 6, Ok(None)),
    ] {
        let db = db_search(name, None, &cwd);
        let headers = HeaderReader::new(&db, false);
        let ReportedHeader::Parsed(subject) = read_header(&headers, ordinal, 0, "BLASTP").unwrap()
        else {
            panic!("{name} {ordinal}: a sequence with parsed Seq-ids");
        };
        match (
            prefetch_reads(&db, ordinal, &subject, false, false, "BLASTP").unwrap(),
            want,
        ) {
            (Ok(got), Ok(want)) => assert_eq!(got, want, "{name} {ordinal}"),
            (Err(reason), Err(text)) => {
                assert!(reason.contains(text), "{name} {ordinal}: {reason}")
            }
            (got, _) => panic!("{name} {ordinal}: {got:?}"),
        }
        // A lookup that fails is the batch's warning (`batch_prefetch`), not a refusal.
        let check = check_prefetched_parsed(
            &db,
            &subject,
            crate::report::db_subject::HitLoad::Loaded,
            (ordinal, PrefetchLookups::unknown(&TaxdbRun::default())),
            false,
            "BLASTP",
        );
        assert_eq!(
            check.is_err(),
            want.is_err() && !subject.prefetch_fails(),
            "{name} {ordinal}"
        );
        assert_eq!(
            subject.prefetch_fails(),
            want == Err("whose lookup in the database throws on the id itself"),
            "{name} {ordinal}"
        );
    }
    // `pdb|1ABC|A` of pshare_c and `pdb|1abc|A` of pshare_d, prefetched together: the bulk load
    // gives one the other's blob, whose definition lines do not hold its id, and NCBI stops
    // there (exit 2; `ScopeWalk::bulk`).
    {
        use crate::report::db_subject::{HitLoad, LoadsBefore, ScopeWalk};
        let db = db_search("ids/pshare_cd", None, &cwd);
        let headers = HeaderReader::new(&db, false);
        let parsed: Vec<_> = [0, 2]
            .map(
                |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                    ReportedHeader::Parsed(subject) => (ordinal, subject),
                    _ => panic!("pshare_cd {ordinal}: a sequence with parsed Seq-ids"),
                },
            )
            .into();
        let loads = ScopeWalk::new(LoadsBefore::none(), Some(false)).bulk(
            parsed
                .iter()
                .map(|(ordinal, subject)| (*ordinal as usize, &**subject)),
        );
        let shown: Vec<_> = parsed
            .iter()
            .filter(|(ordinal, _)| matches!(loads[&(*ordinal as usize)], HitLoad::Shown(_)))
            .collect();
        assert_eq!(shown.len(), 1, "{loads:?}");
        let (ordinal, subject) = shown[0];
        let load = loads[&(*ordinal as usize)];
        let run = TaxdbRun::default();
        let lookups = (*ordinal, PrefetchLookups::unknown(&run));
        let error = check_prefetched_parsed(&db, subject, load, lookups, false, "BLASTP")
            .expect_err(&format!("pshare_cd {ordinal}: {load:?}"));
        assert!(format!("{error:#}").contains(stops), "{error:#}");
        // Where every reporting query's scope finds the id, NCBI's prefetch finds the query and
        // loads no other sequence for it (`HitLoads::load_seen`; line DBID pcnc, session 5).
        let seen = check_prefetched_parsed(&db, subject, load, lookups, true, "BLASTP");
        assert!(seen.is_ok(), "pshare_cd {ordinal}: {seen:?}");
    }
    // `lcl|777` before `gi|777`: the formatters do not find the Bioseq, which the prefetch
    // reads as itself; it fails where it asks for the length (a minus-strand alignment).
    let search = SearchPath::new(&cwd, None, None);
    let path = root().join("db_search/ids/nrefuse_v5");
    let db = SeqDb::open_in(
        path.to_str().unwrap().as_bytes(),
        SeqType::Nucleotide,
        &search,
    )
    .unwrap();
    let headers = HeaderReader::new(&db, false);
    let ReportedHeader::Parsed(subject) = read_header(&headers, 0, 0, "BLASTN").unwrap() else {
        panic!("nrefuse_v5 0: a sequence with parsed Seq-ids");
    };
    assert!(subject.unfetchable());
    assert_eq!(
        prefetch_reads(&db, 0, &subject, true, false, "BLASTN").unwrap(),
        Ok(Some(0))
    );
    let run = TaxdbRun::default();
    let warning = b"Warning: [blastn] Error pre-fetching sequence data\n".to_vec();
    let prefetch = |flipped: bool| {
        let subject = PrefetchSubject {
            ordinal: 0,
            parsed: Some(&*subject),
            flipped,
            load: None,
        };
        batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            [subject],
            "BLASTN",
            &stop_queries(0),
        )
        .unwrap()
        .text()
    };
    assert_eq!(prefetch(false), b"");
    assert_eq!(prefetch(true), warning);
}

#[test]
fn a_batch_whose_prefetch_fails_writes_ncbis_warning_after_its_texts() {
    // tests/db_search/ids/make_ids.py (line DBID pfwarn): `ntag_t5` 0 `gnl|BL_ORD_ID|0`
    // stored with a text tag (its lookup fails), 1 `gb|FFF00092.1|`; `nlook_t4` 1 `bbs|123`,
    // which a version 4 database does not look up (no Bioseq), 0 `gb|AF000070.1|`; every
    // sequence with taxid 99990, whose lookup in `offset_last_past_end` gives the
    // warning of a short taxdb.btd.
    let cwd = TempDir::unique("batch-prefetch");
    let taxdb = root().join("seqdb/taxdb/offset_last_past_end");
    let open = |name: &str, taxdb: Option<&Path>| {
        let search = SearchPath::new(&cwd, taxdb.map(Path::as_os_str), None);
        let path = root().join("db_search/ids").join(name);
        SeqDb::open_in(
            path.to_str().unwrap().as_bytes(),
            SeqType::Nucleotide,
            &search,
        )
        .unwrap()
    };
    let given = crate::seqdb::taxdb::tests::short_btd_fixture("blastn");
    let warning = "Warning: [blastn] Error pre-fetching sequence data\n";
    let text = |posts: crate::report::diag_log::Posts| String::from_utf8(posts.text()).unwrap();
    for taxdb in [None, Some(taxdb.as_path())] {
        let db = open("ntag_t5", taxdb);
        let headers = HeaderReader::new(&db, false);
        let parsed = |ordinal: u32| match read_header(&headers, ordinal, 0, "BLASTN").unwrap() {
            ReportedHeader::Parsed(subject) => subject,
            _ => panic!("ntag_t5 {ordinal}: a sequence with parsed Seq-ids"),
        };
        let (failed, other) = (parsed(0), parsed(1));
        assert!(failed.prefetch_fails() && !other.prefetch_fails());
        let run = TaxdbRun::default();
        let alone = batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            [PrefetchSubject {
                ordinal: 0,
                parsed: Some(&*failed),
                flipped: false,
                load: None,
            }],
            "BLASTN",
            &stop_queries(0),
        );
        assert_eq!(text(alone.unwrap()), warning);
        // With the other subject, whose Seq-id handle (packed 92) NCBI's map puts before the
        // failed lookup's (a text tag, not packed): its load gives the warning before the
        // warning (line NP item O4b2-10; LOSAT's refusal before it).
        let both = batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            [
                PrefetchSubject {
                    ordinal: 0,
                    parsed: Some(&*failed),
                    flipped: false,
                    load: None,
                },
                PrefetchSubject {
                    ordinal: 1,
                    parsed: Some(&*other),
                    flipped: false,
                    load: None,
                },
            ],
            "BLASTN",
            &stop_queries(0),
        );
        match taxdb {
            None => assert_eq!(text(both.unwrap()), warning),
            Some(_) => assert_eq!(text(both.unwrap()), format!("{given}{warning}")),
        }
        // A later batch of the run, whose lookup of the other subject wrote its text before:
        // nothing to place.
        if taxdb.is_some() {
            let run = TaxdbRun::default();
            let first = batch_prefetch(
                &db,
                &run,
                std::iter::empty(),
                [PrefetchSubject {
                    ordinal: 1,
                    parsed: Some(&*other),
                    flipped: false,
                    load: None,
                }],
                "BLASTN",
                &stop_queries(0),
            );
            assert_eq!(text(first.unwrap()), given);
            let later = batch_prefetch(
                &db,
                &run,
                std::iter::empty(),
                [
                    PrefetchSubject {
                        ordinal: 1,
                        parsed: Some(&*other),
                        flipped: false,
                        load: None,
                    },
                    PrefetchSubject {
                        ordinal: 0,
                        parsed: Some(&*failed),
                        flipped: false,
                        load: None,
                    },
                ],
                "BLASTN",
                &stop_queries(0),
            );
            assert_eq!(text(later.unwrap()), warning);
        }
    }
    // A minus-strand Seq-align of a subject without a Bioseq fails after every load: the
    // texts of the batch, then the warning.
    let db = open("nlook_t4", Some(&taxdb));
    let headers = HeaderReader::new(&db, false);
    let parsed = |ordinal: u32| match read_header(&headers, ordinal, 0, "BLASTN").unwrap() {
        ReportedHeader::Parsed(subject) => subject,
        _ => panic!("nlook_t4 {ordinal}: a sequence with parsed Seq-ids"),
    };
    let (control, bbs) = (parsed(0), parsed(1));
    let run = TaxdbRun::default();
    let prefetch = batch_prefetch(
        &db,
        &run,
        std::iter::empty(),
        [
            PrefetchSubject {
                ordinal: 1,
                parsed: Some(&*bbs),
                flipped: true,
                load: None,
            },
            PrefetchSubject {
                ordinal: 0,
                parsed: Some(&*control),
                flipped: false,
                load: None,
            },
        ],
        "BLASTN",
        &stop_queries(0),
    );
    assert_eq!(text(prefetch.unwrap()), format!("{given}{warning}"));
    let run = TaxdbRun::default();
    let plus = batch_prefetch(
        &db,
        &run,
        std::iter::empty(),
        [PrefetchSubject {
            ordinal: 1,
            parsed: Some(&*bbs),
            flipped: false,
            load: None,
        }],
        "BLASTN",
        &stop_queries(0),
    );
    assert_eq!(text(plus.unwrap()), "");
}

#[test]
fn the_loads_before_a_stopping_lookup_follow_ncbis_order_of_seq_id_handles() {
    // Line DBID loadord (tests/db_search/make_multidb.py --loadord-only): `ldp` holds
    // `ref|NP_000002.1|` (packed 2) and `ref|NP_000900.1|`; the unparsed `qp1` is
    // `gnl|BL_ORD_ID|0` beside it in `lda ldp`, `|1` in `ldb ldp` and `|2` in `ldp ldu`.
    let cwd = TempDir::unique("load-order");
    let open = |names: &[&str]| {
        let search = SearchPath::new(&cwd, None, None);
        let list: Vec<String> = names
            .iter()
            .map(|name| {
                root()
                    .join("db_search/multidb")
                    .join(name)
                    .to_str()
                    .unwrap()
                    .to_owned()
            })
            .collect();
        SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap()
    };
    let headers_of =
        |db: &SeqDb| -> Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> {
            let headers = HeaderReader::new(db, false);
            (0..db.num_seqs())
                .map(
                    |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                        ReportedHeader::Parsed(subject) => Some(subject),
                        _ => None,
                    },
                )
                .collect()
        };
    let accession =
        |parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
         number: &str| {
            parsed
                .iter()
                .position(|header| {
                    header.as_ref().is_some_and(|subject| {
                        subject.prefetch_stops().is_some()
                            && String::from_utf8_lossy(&subject.alignment_fasta()).contains(number)
                    })
                })
                .unwrap() as u32
        };
    for (names, want) in [
        (["lda", "ldp"], LoadBeforeStop::No),
        (["ldb", "ldp"], LoadBeforeStop::Yes),
    ] {
        let db = open(&names);
        let parsed = headers_of(&db);
        let stop = accession(&parsed, "NP_000002.1");
        let unparsed = parsed.iter().rposition(Option::is_none).unwrap() as u32;
        let subjects = [
            PrefetchSubject::unflipped(unparsed, None),
            PrefetchSubject::unflipped(stop, parsed[stop as usize].as_deref()),
        ];
        assert_eq!(
            stop_order(&db, &subjects).at_first_stop(),
            [want, LoadBeforeStop::No],
            "{names:?}"
        );
        let before = stop_order(&db, &subjects).at_first_stop();
        // No load before the batch: the run has reported nothing (its first batch, or batches
        // whose subjects have no parsed Seq-ids), and the scope holds none of its ids.
        assert_eq!(
            stop_lookup_unsure(
                &db,
                &TaxdbRun::default()
                    .loads_before(crate::report::db_subject::FormatAnswers::FIRST, None),
                &subjects,
                &before,
                &stop_queries(0),
                parsed[stop as usize].as_ref().unwrap()
            )
            .unwrap(),
            None
        );
    }
    // The same packed number 2 (the handles' addresses decide), one Seq-align id of two
    // sequences, more than 200 ids, and two stops (the smaller number decides).
    let db = open(&["ldp", "ldu"]);
    let parsed = headers_of(&db);
    let stop = accession(&parsed, "NP_000002.1");
    let other = accession(&parsed, "NP_000900.1");
    let tie = PrefetchSubject::unflipped(2, None);
    let stopping = PrefetchSubject::unflipped(stop, parsed[stop as usize].as_deref());
    assert!(matches!(
        stop_order(&db, &[tie, stopping]).at_first_stop()[0],
        LoadBeforeStop::Unknown(why) if why.contains("same packed number")
    ));
    let unstopped = (**parsed[stop as usize].as_ref().unwrap())
        .clone()
        .found_instead(None);
    let copy = PrefetchSubject::unflipped(other, Some(&unstopped));
    assert!(matches!(
        stop_order(&db, &[stopping, copy]).at_first_stop()[1],
        LoadBeforeStop::Unknown(why) if why.contains("the same Seq-align id")
    ));
    // `gnl|BL_ORD_ID|3` and on (packed 3 and more, after the stop): 200 distinct ids in one
    // map, 201 in pieces.
    let unparsed: Vec<PrefetchSubject<'_>> = (3..204)
        .map(|ordinal| PrefetchSubject::unflipped(ordinal, None))
        .collect();
    let mut many = unparsed.clone();
    many.push(stopping);
    assert!(stop_order(&db, &many).at_first_stop()[..201]
        .iter()
        .all(|before| matches!(
            before,
            LoadBeforeStop::Unknown(why) if why.contains("more than 200")
        )));
    let mut few = unparsed[..199].to_vec();
    few.push(stopping);
    assert!(stop_order(&db, &few)
        .at_first_stop()
        .iter()
        .all(|before| *before == LoadBeforeStop::No));
    let later = PrefetchSubject::unflipped(other, parsed[other as usize].as_deref());
    assert_eq!(
        stop_order(&db, &[later, tie, stopping]).at_first_stop(),
        [
            LoadBeforeStop::No,
            stop_order(&db, &[tie, stopping]).at_first_stop()[0],
            LoadBeforeStop::No
        ]
    );
    // NCBI may never look the stopping id up (reviews 1 and 2 of line DBID loadord, as
    // DECISIONS 60 (6) to (8) decided them): `ldg`'s `gi|1|ref|NP_000002.1|` holds it, and its
    // load registers it in NCBI's data loader: refused where the batch loads that sequence
    // before the stop (its gi's packed number 1 is smaller), or where the run loaded it
    // before (`TaxdbRun::note_loaded`: a batch, query or round before; review 2's
    // `B.loaded`), or after calls that nothing recorded (the library's batches); not where no
    // batch loaded it (review 2, M1: `B.never`, `P.first.it2`).
    let unsure = |db: &SeqDb,
                  run: &TaxdbRun,
                  subjects: &[PrefetchSubject<'_>],
                  queries: PrefetchQueries<'_>,
                  parsed: &crate::report::db_subject::ParsedSubject| {
        stop_lookup_unsure(
            db,
            &run.loads_before(crate::report::db_subject::FormatAnswers::FIRST, None),
            subjects,
            &stop_order(db, subjects).at_first_stop(),
            &queries,
            parsed,
        )
        .unwrap()
        .map(|unsure| unsure.why)
    };
    let db = open(&["lda", "ldg", "ldp"]);
    let parsed = headers_of(&db);
    let stop = accession(&parsed, "NP_000002.1");
    let holder = parsed
        .iter()
        .position(|header| {
            header
                .as_ref()
                .is_some_and(|subject| subject.prefetch_stops().is_none())
        })
        .unwrap() as u32;
    let stopping = PrefetchSubject::unflipped(stop, parsed[stop as usize].as_deref());
    let held = PrefetchSubject::unflipped(holder, parsed[holder as usize].as_deref());
    let unparsed = PrefetchSubject::unflipped(0, None);
    assert!(parsed[0].is_none());
    let stop_parsed = parsed[stop as usize].as_ref().unwrap();
    let why = unsure(
        &db,
        &TaxdbRun::default(),
        &[held, stopping],
        stop_queries(0),
        stop_parsed,
    )
    .unwrap();
    assert!(why.contains("a load of the batch's prefetch"), "{why}");
    assert_eq!(
        unsure(
            &db,
            &TaxdbRun::default(),
            &[stopping],
            stop_queries(0),
            stop_parsed
        ),
        None
    );
    // A run that reported the holder before (a batch, query or round before; the record of
    // a run that can stop: `lda` has no accession table).
    let loaded = TaxdbRun::default();
    loaded.note_loaded(0, || [unparsed, held]);
    assert_eq!(loaded.loaded(), [holder]);
    let why = unsure(&db, &loaded, &[stopping], stop_queries(1), stop_parsed).unwrap();
    assert!(why.contains("the run loaded that sequence"), "{why}");
    // A run that reported only sequences without parsed Seq-ids: nothing recorded, NCBI looks
    // the stopping id up (M1).
    let never = TaxdbRun::default();
    never.note_loaded(0, || [unparsed]);
    assert!(never.loaded().is_empty());
    assert_eq!(
        unsure(&db, &never, &[stopping], stop_queries(1), stop_parsed),
        None
    );
    // A call of the library's batches after others, whose reports nothing recorded: its
    // reader lists the other holders from the database (`HeaderReader::unrecorded_holders`).
    let mut after_calls = TaxdbRun::default();
    after_calls.note_calls_before(true);
    let ReportedHeader::Parsed(unrecorded_stop) =
        read_header(&HeaderReader::new(&db, true), stop, 0, "BLASTP").unwrap()
    else {
        panic!("the stopping subject has parsed Seq-ids");
    };
    let stopping_after = PrefetchSubject::unflipped(stop, Some(&unrecorded_stop));
    let why = unsure(
        &db,
        &after_calls,
        &[stopping_after],
        stop_queries(1),
        &unrecorded_stop,
    )
    .unwrap();
    assert!(
        why.contains("whose reports LOSAT has no record of"),
        "{why}"
    );
    // A copy of the stopping sequence with the same Seq-align id is the same lookup: no
    // batch before can have loaded it without stopping there (`ldc`, a copy of `ldp`'s
    // record; kit case `copy.21b` of line DBID mixdb2's review 1, the rows `.copy.6`), so its
    // record registers nothing.
    let db = open(&["ldp", "ldc", "lda"]);
    let parsed = headers_of(&db);
    let stop = accession(&parsed, "NP_000002.1");
    let copy = parsed
        .iter()
        .enumerate()
        .rposition(|(ordinal, header)| {
            ordinal != stop as usize
                && header.as_ref().is_some_and(|subject| {
                    String::from_utf8_lossy(&subject.alignment_fasta()).contains("NP_000002.1")
                })
        })
        .unwrap() as u32;
    let stopping = PrefetchSubject::unflipped(stop, parsed[stop as usize].as_deref());
    let copied = TaxdbRun::default();
    copied.note_loaded(0, || {
        [PrefetchSubject::unflipped(
            copy,
            parsed[copy as usize].as_deref(),
        )]
    });
    assert!(copied.loaded().is_empty());
    assert_eq!(
        unsure(
            &db,
            &copied,
            &[stopping],
            stop_queries(1),
            parsed[stop as usize].as_ref().unwrap()
        ),
        None
    );
    // Review of line RG series D's D-SO-5, L3: the stopping id's holders `ldd`
    // (`gi|9000|ref|NP_000002.1|`) and `ldx` (`gi|9001|ref|NP_000002.1|`) reported by two batches
    // that the call still holds at the stop (`TaxdbRun::loads_at_stop`, as BLASTP, TBLASTN and
    // BLASTN's `LOSAT_X_RPTSTREAM=0` hold them). Each batch is a note of its own, so the later
    // batch's holder registered the id last, the sequence that NCBI's data loader gives for it
    // (the review's probe: NCBI goes on and writes the later holder's letters for the stopping
    // subject); one note of both leaves their order unknown. The run's record stays as it was.
    let db = open(&["ldd", "ldx", "lda", "ldp"]);
    let parsed = headers_of(&db);
    let stop = accession(&parsed, "NP_000002.1");
    let holder = |gi: &str| {
        parsed
            .iter()
            .position(|header| {
                header.as_ref().is_some_and(|subject| {
                    String::from_utf8_lossy(&subject.alignment_fasta()).contains(gi)
                })
            })
            .unwrap() as u32
    };
    let (first, second) = (holder("gi|9000"), holder("gi|9001"));
    let held =
        |ordinal: u32| PrefetchSubject::unflipped(ordinal, parsed[ordinal as usize].as_deref());
    let run = TaxdbRun::default();
    let stop_after = |batches: [usize; 2]| {
        let loads = run.loads_at_stop([(batches[0], held(first)), (batches[1], held(second))]);
        let mut unsure = stop_lookup_unsure(
            &db,
            &loads,
            &[held(stop)],
            &stop_order(&db, &[held(stop)]).at_first_stop(),
            &stop_queries(2),
            parsed[stop as usize].as_ref().unwrap(),
        )
        .unwrap()
        .unwrap();
        if let Some(instead) = unsure.instead.as_mut() {
            instead.sort_unstable();
        }
        (unsure.why, unsure.instead)
    };
    let oid = |ordinal: u32| db.oid(ordinal).get();
    let (why, instead) = stop_after([0, 1]);
    assert!(why.contains(&format!("(OID {})", oid(second))), "{why}");
    assert_eq!(instead, Some(vec![oid(second)]));
    let (why, instead) = stop_after([0, 0]);
    assert!(why.contains("the run loaded that sequence"), "{why}");
    assert_eq!(instead, Some(vec![oid(first), oid(second)]));
    assert!(run.loaded().is_empty());
    // Line DBID hr-1: the run's record is made in every run (the walks of the reports' loads
    // read it, not only a prefetch's stop), each record's subjects made once.
    let run = TaxdbRun::default();
    let mut made = 0;
    run.note_loaded(0, || {
        made += 1;
        std::iter::empty::<PrefetchSubject<'_>>()
    });
    assert_eq!(made, 1);
    assert!(run.loaded().is_empty());
    // Review 4, L3: `ldd` and `ldh` hold one Seq-align id, gi|9000, and the stopping
    // accession: a load of the later one (recorded) by that id loads the first (NCBI's
    // `x_GetOid` takes the lookup's first OID), so the record registers `ldd`, and the
    // sequence that NCBI may give for the stopping id instead is `ldd`, never `ldh` itself.
    let db = open(&["lda", "ldd", "ldh", "ldp"]);
    let parsed = headers_of(&db);
    let stop = accession(&parsed, "NP_000002.1");
    assert_eq!(db.oid(stop).get(), 3);
    let recorded = TaxdbRun::default();
    recorded.note_loaded(0, || [PrefetchSubject::unflipped(2, parsed[2].as_deref())]);
    assert_eq!(recorded.loaded(), [1]);
    let stopping = [PrefetchSubject::unflipped(
        stop,
        parsed[stop as usize].as_deref(),
    )];
    let given = stop_lookup_unsure(
        &db,
        &recorded.loads_before(crate::report::db_subject::FormatAnswers::FIRST, None),
        &stopping,
        &[LoadBeforeStop::No],
        &stop_queries(1),
        parsed[stop as usize].as_ref().unwrap(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(given.instead, Some(vec![1]), "{}", given.why);
    assert!(given.why.contains("(OID 1)"), "{}", given.why);
    // Line RG item X7-2h, lead answer L14: the run's record is one per throw answer of its
    // formats (`TaxdbRun::set_record_keeps_scope`, `db_subject::FormatAnswers`). A note goes
    // into its own answer's record only; the first answer's is the one record of a run of one
    // answer, which the notes and walks above read; an answer's new record starts as a copy of
    // the first's.
    use crate::report::db_subject::FormatAnswers;
    let ldh = || [PrefetchSubject::unflipped(2, parsed[2].as_deref())];
    let holder = parsed[2].as_deref().unwrap();
    let today = recorded
        .loads_before(FormatAnswers::FIRST, None)
        .registrants_of(holder);
    assert!(!today.is_empty());
    let mut keyed = TaxdbRun::default();
    keyed.set_record_keeps_scope([Some(false), Some(false)]);
    keyed.note_loaded_with(1, 0, ldh, (&[], None));
    assert!(keyed.loaded().is_empty());
    assert!(keyed
        .loads_before(FormatAnswers::FIRST, None)
        .registrants_of(holder)
        .is_empty());
    assert_eq!(keyed.loads_before(1, None).registrants_of(holder), today);
    keyed.note_loaded_with(FormatAnswers::FIRST, 0, ldh, (&[], None));
    assert_eq!(keyed.loaded(), [1]);
    keyed.set_record_keeps_scope([Some(false)]);
    assert_eq!(keyed.loaded(), [1]);
    let mut grown = TaxdbRun::default();
    grown.note_loaded(0, ldh);
    grown.set_record_keeps_scope([Some(false), Some(true)]);
    assert_eq!(grown.loads_before(1, None).registrants_of(holder), today);
    assert_eq!(
        grown
            .loads_before(FormatAnswers::FIRST, None)
            .registrants_of(holder),
        today
    );
    // A database opened without the formats of the calls that walk its loads (deltablast's domain
    // database) has one record until a call of several answers: their records start as copies of
    // the first's as it is then, before the call notes any (`TaxdbRun::answer_records`), each its
    // own after.
    let lazy = TaxdbRun::default();
    assert_eq!(lazy.answer_records(1), 1);
    lazy.note_loaded_with(FormatAnswers::FIRST, 0, ldh, (&[], None));
    assert_eq!(lazy.answer_records(2), 2);
    assert_eq!(lazy.loads_before(1, None).registrants_of(holder), today);
    let fresh = TaxdbRun::default();
    assert_eq!(fresh.answer_records(2), 2);
    fresh.note_loaded_with(FormatAnswers::FIRST, 0, ldh, (&[], None));
    assert!(fresh
        .loads_before(1, None)
        .registrants_of(holder)
        .is_empty());
    assert_eq!(fresh.answer_records(1), 2);
    // `ldq`'s `lcl|Query_1`: NCBI's scope finds it where it holds a query with that id
    // (`seqid::relation::QueryIndex`, the owner of what the scope finds), never in the database.
    let db = open(&["lda", "ldq"]);
    let parsed = headers_of(&db);
    let stop = parsed
        .iter()
        .position(|header| {
            header
                .as_ref()
                .is_some_and(|s| s.prefetch_stops().is_some())
        })
        .unwrap() as u32;
    let stopping = PrefetchSubject::unflipped(stop, parsed[stop as usize].as_deref());
    let stop_parsed = parsed[stop as usize].as_ref().unwrap();
    let scope_refuses = |scope: &dyn Fn() -> crate::seqid::relation::QueryIndex| {
        unsure(
            &db,
            &TaxdbRun::default(),
            &[stopping],
            PrefetchQueries::new(0, Some(0), scope),
            stop_parsed,
        )
        .inspect(|why| assert!(why.contains("NCBI's scope holds a query"), "{why}"))
        .is_some()
    };
    use crate::blastinput::query_batch::{index_of_bioseq_ids, index_of_shown_records};
    let records = |fasta: &[u8], parse_deflines: bool| {
        let config = crate::blastinput::fasta_reader::ReaderConfig::query("BLASTP", true, false)
            .with_parse_deflines(parse_deflines);
        let mut source =
            crate::blastinput::fasta_reader::FastaInputSource::from_bytes(fasta, config);
        crate::blastinput::fasta_reader::read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let letters = "A".repeat(150);
    let two = records(
        format!(">qa\n{letters}\n>qb\n{letters}\n").as_bytes(),
        false,
    );
    // The batch of query 0 (its generated id `Query_1`, `FastaRecord::local_id`), of both, or
    // of query 1 alone (the scope of a later batch, outside outfmt 5, which keeps the batches
    // before: `ResetScopeHistory`).
    assert!(scope_refuses(&|| index_of_shown_records(&two[..1])));
    assert!(scope_refuses(&|| index_of_shown_records(&two)));
    assert!(!scope_refuses(&|| index_of_shown_records(&two[1..])));
    // A record that `-query_loc` drops (40 letters, `-query_loc 50-140`) keeps its number and
    // stays in its batch's scope (review 2, H2): the batch's input records, not its searched
    // queries, make the scope.
    let short = records(
        format!(">qa\n{}\n>qb\n{letters}\n", "A".repeat(40)).as_bytes(),
        false,
    );
    let cut = crate::blastinput::seq_range::cut_queries(
        &short,
        &crate::blastinput::seq_range::SequenceRange { from: 50, to: 140 },
    );
    let batch = cut.input.batches(u32::MAX).remove(0);
    assert_eq!((batch.input.clone(), batch.searched.clone()), (0..2, 0..1));
    assert_eq!(cut.records[0].local_id, "Query_2");
    assert!(scope_refuses(&|| index_of_shown_records(
        &short[batch.input.clone()]
    )));
    // With `-parse_deflines` the scope holds the ids of the deflines, and no generated id
    // (review 2, M2: NCBI looks `lcl|Query_1` up and stops).
    let believed = records(
        format!(">lcl|qa\n{letters}\n>lcl|qb\n{letters}\n").as_bytes(),
        true,
    );
    assert!(believed[0].believed().is_some());
    assert!(!scope_refuses(&|| index_of_shown_records(&believed)));
    // The PSSM's query of `-in_pssm` (review 2, H4): its Bioseq's ids, `lcl|Query_1` or
    // `lcl|myprot`.
    let local = |id: &str| {
        crate::seqid::ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(id.as_bytes().to_vec()))
    };
    assert!(scope_refuses(&|| index_of_bioseq_ids(&[local("Query_1")])));
    assert!(!scope_refuses(&|| index_of_bioseq_ids(&[local("myprot")])));
    // Local ids of any case are one handle (`lcl|QUERY_1`); a leading zero is another id.
    assert!(scope_refuses(&|| index_of_bioseq_ids(&[local("QUERY_1")])));
    assert!(!scope_refuses(&|| index_of_bioseq_ids(&[local(
        "Query_01"
    )])));
}

// Review 3 of line DBID loadord, H1 (its kit's `R.*` cases): NCBI's loads end at the first
// lookup that throws, in the order of the Seq-id handles (`LoadSequencesToScope` rethrows the
// `CSeqDBException`); a later stopping id that NCBI's scope or data loader would find without
// a lookup is never reached. A stop before it that NCBI may skip leaves the loads up to the
// stop that NCBI surely makes, and the sequence that the skipped lookup is given instead, of
// an unknown place: refused only where one of them writes a text.
#[test]
fn a_batch_with_two_stopping_lookups_ends_at_the_first_that_ncbi_makes() {
    // `multidb` (make_multidb.py --loadord-only): `lda` (no accession table) beside `ldp`'s
    // `ref|NP_000002.1|` (packed 2) and `ref|NP_000900.1|` (packed 900), `ldq`'s
    // `lcl|Query_1` (not packed), `ldg`'s `gi|1|ref|NP_000002.1|` and the unparsed `ldu`.
    let cwd = TempDir::unique("two-stops");
    let open = |names: &[&str], taxdb: Option<&Path>| {
        let search = SearchPath::new(&cwd, taxdb.map(Path::as_os_str), None);
        let list: Vec<String> = names
            .iter()
            .map(|name| {
                root()
                    .join("db_search/multidb")
                    .join(name)
                    .to_str()
                    .unwrap()
                    .to_owned()
            })
            .collect();
        SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap()
    };
    type Headers = [Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>];
    let headers_of =
        |db: &SeqDb| -> Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> {
            let headers = HeaderReader::new(db, false);
            (0..db.num_seqs())
                .map(
                    |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                        ReportedHeader::Parsed(subject) => Some(subject),
                        _ => None,
                    },
                )
                .collect()
        };
    let find = |parsed: &Headers, text: &str, stops: bool| {
        parsed
            .iter()
            .position(|header| {
                header.as_ref().is_some_and(|subject| {
                    subject.prefetch_stops().is_some() == stops
                        && String::from_utf8_lossy(&subject.alignment_fasta()).contains(text)
                })
            })
            .unwrap() as u32
    };
    let stopped = |result: Result<crate::report::diag_log::Posts>| -> (usize, String) {
        let failure = result
            .unwrap_err()
            .downcast::<ErrorAfterBatchReports>()
            .unwrap();
        let native = failure.error.downcast::<NativeError>().unwrap();
        assert_eq!(native.exit, 2);
        (
            failure.query.expect("the stop names its query"),
            String::from_utf8(native.message).unwrap(),
        )
    };
    let refused = |result: Result<crate::report::diag_log::Posts>| -> String {
        let refusal = result.unwrap_err();
        assert!(!refusal.is::<ErrorAfterBatchReports>(), "{refusal}");
        refusal.to_string()
    };
    let error = "LOSAT database error: DB contains no accession info.\n".to_owned();
    // 1. The first stop in NCBI's order is one that it makes: `ref|NP_000002.1|` before
    // `lcl|Query_1`, which the scope holds (kit `R.q1`), in either order of the batch.
    let db = open(&["lda", "ldp", "ldq"], None);
    let parsed = headers_of(&db);
    let s2 = find(&parsed, "NP_000002.1", true);
    let q1 = find(&parsed, "Query_1", true);
    fn subject(parsed: &Headers, ordinal: u32) -> PrefetchSubject<'_> {
        PrefetchSubject::unflipped(ordinal, parsed[ordinal as usize].as_deref())
    }
    let local = |id: &str| {
        crate::seqid::ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(id.as_bytes().to_vec()))
    };
    let scope = || crate::blastinput::query_batch::index_of_bioseq_ids(&[local("Query_1")]);
    let queries = PrefetchQueries::new(0, Some(0), &scope);
    for subjects in [
        [subject(&parsed, q1), subject(&parsed, s2)],
        [subject(&parsed, s2), subject(&parsed, q1)],
    ] {
        assert_eq!(
            stopped(batch_prefetch(
                &db,
                &TaxdbRun::default(),
                std::iter::empty(),
                subjects,
                "BLASTP",
                &queries
            )),
            (0, error.clone())
        );
    }
    // `lcl|Query_1` alone: no stop that NCBI surely makes, refused (NCBI goes on).
    let why = refused(batch_prefetch(
        &db,
        &TaxdbRun::default(),
        std::iter::empty(),
        [subject(&parsed, q1)],
        "BLASTP",
        &queries,
    ));
    assert!(
        why.contains("may not look up: NCBI's scope holds a query"),
        "{why}"
    );
    // 2. The first stop may be skipped: a batch before loaded `gi|1|ref|NP_000002.1|` (the
    // run's record), whose load registered the accession, so NCBI may look
    // `ref|NP_000900.1|` up next and stop there (kit `R.rev`). With `bad_magic`, the loads
    // write the texts of opening the taxonomy database in a run that has not opened it.
    let bad_magic = root().join("seqdb/taxdb/bad_magic");
    for taxdb in [None, Some(bad_magic.as_path())] {
        let db = open(&["lda", "ldg", "ldp", "ldu"], taxdb);
        let parsed = headers_of(&db);
        let s2 = find(&parsed, "NP_000002.1", true);
        let s900 = find(&parsed, "NP_000900.1", true);
        let holder = find(&parsed, "gi|1", false);
        // `ldu`'s `gnl|BL_ORD_ID|4` (packed 4): between the two stops.
        let between = parsed.iter().rposition(Option::is_none).unwrap() as u32;
        assert_eq!(db.oid(between).get(), 4);
        let both = [subject(&parsed, s900), subject(&parsed, s2)];
        let with_between = [
            subject(&parsed, s2),
            PrefetchSubject::unflipped(between, None),
            subject(&parsed, s900),
        ];
        // The run that loaded the holder and looked its taxonomy up (its batch's prefetch).
        let looked_up = || {
            let run = TaxdbRun::default();
            run.note_loaded(0, || [subject(&parsed, holder)]);
            let opened = prefetch_messages(
                &db,
                &run,
                [(holder, parsed[holder as usize].as_deref())],
                "BLASTP",
            )
            .unwrap();
            assert_eq!(!opened.is_empty(), taxdb.is_some());
            run
        };
        // The holder's load by the skipped id, again: nothing written, NCBI's error.
        assert_eq!(
            stopped(batch_prefetch(
                &db,
                &looked_up(),
                std::iter::empty(),
                both,
                "BLASTP",
                &stop_queries(1)
            )),
            (1, error.clone())
        );
        // A run whose record holds the holder but which has opened nothing (a holder loaded
        // by a call before, the library's): that load, or the load between the stops, writes
        // the texts of opening, which NCBI writes only where it skips the first lookup.
        let fresh = || {
            let run = TaxdbRun::default();
            run.note_loaded(0, || [subject(&parsed, holder)]);
            run
        };
        for (subjects, what) in [
            (
                &both[..],
                "the sequence that NCBI's BLAST database data loader gives for a stopping id",
            ),
            (
                &with_between[..],
                "its Seq-id handle comes after the first stopping one's",
            ),
        ] {
            let result = batch_prefetch(
                &db,
                &fresh(),
                std::iter::empty(),
                subjects.iter().copied(),
                "BLASTP",
                &stop_queries(1),
            );
            match taxdb {
                None => assert_eq!(stopped(result), (1, error.clone())),
                Some(_) => {
                    let why = refused(result);
                    assert!(
                        why.contains("makes the taxonomy database write a text"),
                        "{why}"
                    );
                    assert!(why.contains(what), "{why}");
                }
            }
        }
        // 3. No stop that NCBI surely makes: `ref|NP_000002.1|` alone, refused.
        let why = refused(batch_prefetch(
            &db,
            &looked_up(),
            std::iter::empty(),
            [subject(&parsed, s2)],
            "BLASTP",
            &stop_queries(1),
        ));
        assert!(why.contains("the run loaded that sequence"), "{why}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:756-758 (cited at
// `report::query_warnings::write_posts_to`: a cut `Iteration` makes none of its loads)
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 and
// c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-396 (cited at `load_before_stop` and
// `prefetch_stop`: the loads in the order of the handles, up to the first stopping lookup)
/// Line RG K4h's E2 in the programs that model a stopping batch before they write the BLAST XML
/// reports before it (review 5 of line DBID loadord, M1): the report of query 0, which NCBI's
/// stream cut before its hits, left the texts of opening the taxonomy database, which the first
/// load before the stop that asks the database writes before NCBI's error (NCBI 2.17.0,
/// review 5 `E2.sure`, `E2.skip`); a load after the stop is not made (`E2.after`: the error
/// alone); one of unknown place refuses the batch; a load of the reports or prefetches between
/// takes them first.
#[test]
fn the_texts_that_a_cut_report_left_go_to_the_first_asking_load_before_the_stop() {
    // `multidb` (make_multidb.py --loadord-only, --loadord2-only, --loadord3-only,
    // --loadord4-only; taxid 9606): `ldb`'s unparsed OID 1 (`gnl|BL_ORD_ID|1`, before
    // `ldp`'s stopping `ref|NP_000002.1|`), `lda`'s OID 0 (`|0`, after it), `ldu`'s OID 2
    // (`|2`, the same packed number), `ldd`'s `gi|9000|ref|NP_000002.1|` (a holder of the
    // stopping accession) and `lds`'s stopping `ref|NP_000003.1|`.
    let cwd = TempDir::unique("e2-placed");
    let bad_magic = root().join("seqdb/taxdb/bad_magic");
    let open = |names: &[&str]| {
        let search = SearchPath::new(&cwd, Some(bad_magic.as_os_str()), None);
        let list: Vec<String> = names
            .iter()
            .map(|name| {
                root()
                    .join("db_search/multidb")
                    .join(name)
                    .to_str()
                    .unwrap()
                    .to_owned()
            })
            .collect();
        SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap()
    };
    type Headers = [Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>];
    let headers_of =
        |db: &SeqDb| -> Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> {
            let headers = HeaderReader::new(db, false);
            (0..db.num_seqs())
                .map(
                    |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                        ReportedHeader::Parsed(subject) => Some(subject),
                        _ => None,
                    },
                )
                .collect()
        };
    let find = |parsed: &Headers, text: &str| {
        parsed
            .iter()
            .position(|header| {
                header.as_ref().is_some_and(|subject| {
                    String::from_utf8_lossy(&subject.alignment_fasta()).contains(text)
                })
            })
            .unwrap() as u32
    };
    fn subject(parsed: &Headers, ordinal: u32) -> PrefetchSubject<'_> {
        PrefetchSubject::unflipped(ordinal, parsed[ordinal as usize].as_deref())
    }
    let stopped = |result: Result<crate::report::diag_log::Posts>| -> (usize, String) {
        let failure = result
            .unwrap_err()
            .downcast::<ErrorAfterBatchReports>()
            .unwrap();
        let native = failure.error.downcast::<NativeError>().unwrap();
        assert_eq!(native.exit, 2);
        (
            failure.query.expect("the stop names its query"),
            String::from_utf8(native.message).unwrap(),
        )
    };
    let error = "LOSAT database error: DB contains no accession info.\n".to_owned();
    // The model of the cut report of query 0 in `run`: its reads of `read` (each sequence's
    // first load in the run; the first writes the texts of opening).
    let cut_report = |db: &SeqDb, run: &TaxdbRun, read: &[u32]| {
        let reads = subject_read_texts(
            db,
            run,
            read.iter().map(|&ordinal| (ordinal, ordinal, None)),
            (RowLookups::None, &nothing_found),
            "BLASTP",
        )
        .unwrap();
        assert!(reads.iter().all(|read| read.load.is_some()));
        reads
    };
    // The batch of query `query` after the outfmt 5 reports `before`.
    fn after_reports<'a>(query: usize, before: &'a XmlReportsBefore<'a>) -> PrefetchQueries<'a> {
        PrefetchQueries::new(
            query,
            Some(query),
            &crate::seqid::relation::QueryIndex::default,
        )
        .after_xml_reports(Some(before))
    }
    let none = |_: usize| None;
    let cut = |query: usize| query == 0;
    let uncut = |_: usize| false;
    // 1. Before the stop (`E2.sure`): `|1` loads before `ref|NP_000002.1|` and writes the
    // texts of opening that query 0's report left.
    let db = open(&["ldb", "ldp"]);
    let parsed = headers_of(&db);
    let s2 = find(&parsed, "NP_000002.1");
    assert_eq!(db.oid(1).get(), 1);
    let batch = [PrefetchSubject::unflipped(1, None), subject(&parsed, s2)];
    let run = TaxdbRun::default();
    let reads = vec![cut_report(&db, &run, &[1])];
    let open_text = String::from_utf8(reads[0][0].text.clone()).unwrap();
    assert!(open_text.contains("wrong magic number"), "{open_text}");
    let before = XmlCuts::of(true, &cut)
        .reports_before(&reads, &none)
        .unwrap();
    assert_eq!(
        stopped(batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            batch,
            "BLASTP",
            &after_reports(1, &before)
        )),
        (1, format!("{open_text}{error}"))
    );
    // The report not cut wrote them itself; without outfmt 5 first, the same.
    let made = XmlCuts::of(true, &uncut)
        .reports_before(&reads, &none)
        .unwrap();
    for queries in [
        after_reports(1, &made),
        PrefetchQueries::new(1, Some(1), &crate::seqid::relation::QueryIndex::default),
    ] {
        assert_eq!(
            stopped(batch_prefetch(
                &db,
                &run,
                std::iter::empty(),
                batch,
                "BLASTP",
                &queries
            )),
            (1, error.clone())
        );
    }
    // A batch between whose prefetch loads `|1` (its posts before query 1's report) takes
    // them first: the stop of query 2 writes NCBI's error alone.
    let mut between = crate::report::diag_log::Posts::new();
    between.loads(
        subject_read_texts(
            &db,
            &run,
            [(1, 1, None)],
            (RowLookups::None, &nothing_found),
            "BLASTP",
        )
        .unwrap(),
    );
    let prefetched = |query: usize| (query == 1).then_some(&between);
    let taken = XmlCuts::of(true, &cut)
        .reports_before(&reads, &prefetched)
        .unwrap();
    assert_eq!(
        stopped(batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            batch,
            "BLASTP",
            &after_reports(2, &taken)
        )),
        (2, error.clone())
    );
    // 2. After the stop (`E2.after`): `|0` loads after it, which NCBI never makes; the texts
    // are not written.
    let db = open(&["lda", "ldp"]);
    let parsed = headers_of(&db);
    let s2 = find(&parsed, "NP_000002.1");
    assert_eq!(db.oid(0).get(), 0);
    let run = TaxdbRun::default();
    let reads = vec![cut_report(&db, &run, &[0])];
    let before = XmlCuts::of(true, &cut)
        .reports_before(&reads, &none)
        .unwrap();
    assert_eq!(
        stopped(batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            [PrefetchSubject::unflipped(0, None), subject(&parsed, s2)],
            "BLASTP",
            &after_reports(1, &before)
        )),
        (1, error.clone())
    );
    // 3. Of unknown place: `|2` has the stop's packed number 2, so NCBI's order is that of
    // the handles' addresses; where it loads first it writes the texts: refused.
    let db = open(&["ldp", "ldu"]);
    let parsed = headers_of(&db);
    let s2 = find(&parsed, "NP_000002.1");
    let run = TaxdbRun::default();
    let reads = vec![cut_report(&db, &run, &[2])];
    let before = XmlCuts::of(true, &cut)
        .reports_before(&reads, &none)
        .unwrap();
    let refusal = batch_prefetch(
        &db,
        &run,
        std::iter::empty(),
        [PrefetchSubject::unflipped(2, None), subject(&parsed, s2)],
        "BLASTP",
        &after_reports(1, &before),
    )
    .unwrap_err();
    assert!(!refusal.is::<ErrorAfterBatchReports>(), "{refusal}");
    let why = refusal.to_string();
    assert!(
        why.contains("same packed number")
            && why.contains("for what a BLAST XML report before it did not"),
        "{why}"
    );
    // 4. One skipped stop: the run's record holds the holder `gi|9000|...` (a load before
    // the cut report's, here set by hand: the cut report's own reads load nothing,
    // `XmlCuts`, review 6 H2), so `ref|NP_000002.1|` may be skipped and `ref|NP_000003.1|`
    // is the sure stop; `|1` before both writes the texts that the cut report left, the
    // holder's load by the skipped id writes nothing more.
    let db = open(&["ldb", "ldd", "ldp", "lds"]);
    let parsed = headers_of(&db);
    let s2 = find(&parsed, "ref|NP_000002.1|");
    let s3 = find(&parsed, "NP_000003.1");
    let holder = find(&parsed, "gi|9000");
    assert!(parsed[s2 as usize]
        .as_ref()
        .unwrap()
        .prefetch_stops()
        .is_some());
    let run = TaxdbRun::default();
    let reads = vec![subject_read_texts(
        &db,
        &run,
        [
            (1, 1, None),
            (holder, holder, parsed[holder as usize].as_deref()),
        ],
        (RowLookups::None, &nothing_found),
        "BLASTP",
    )
    .unwrap()];
    run.note_loaded(0, || [subject(&parsed, holder)]);
    let open_text = String::from_utf8(reads[0][0].text.clone()).unwrap();
    let before = XmlCuts::of(true, &cut)
        .reports_before(&reads, &none)
        .unwrap();
    assert_eq!(
        stopped(batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            [
                subject(&parsed, s3),
                PrefetchSubject::unflipped(1, None),
                subject(&parsed, s2),
            ],
            "BLASTP",
            &after_reports(1, &before)
        )),
        (1, format!("{open_text}{error}"))
    );
}

// Review 6 of line DBID loadord (its kit's `n6.ps.H.*` and `n6.*.K.cut.hold.5`): the run's
// record of what NCBI's data loader loaded for the batches before a stopping batch. H1: a
// batch whose prefetch `PRE_FETCH_SEQS_LIMIT` turns off loads what its reports read after
// the cut to `-max_target_seqs` (`BatchLoads::Read`, also where its rows read every
// subject), not psiblast's traceback beyond the cut, which only its prefetch loads
// (`BatchLoads::Prefetched`). H2: an outfmt 5 report that NCBI's XML stream cut before its
// hits loads nothing (`XmlCuts`, the cut that the texts it left ask too), so the holder that
// its model reads leaves the stopping accession sure.
#[test]
fn the_record_before_a_stop_holds_only_what_ncbis_reports_and_prefetches_loaded() {
    use crate::report::tabular::SubjectFetch::Every;
    // `multidb` (make_multidb.py --loadord-only): `ldb`'s unparsed OID 1 (`gnl|BL_ORD_ID|1`),
    // `ldd`'s `gi|9000|ref|NP_000002.1|` (a holder of the stopping accession), `ldp`'s
    // stopping `ref|NP_000002.1|` (no accession table); taxid 9606, BLASTDB=bad_magic.
    let cwd = TempDir::unique("record");
    let bad_magic = root().join("seqdb/taxdb/bad_magic");
    let search = SearchPath::new(&cwd, Some(bad_magic.as_os_str()), None);
    let list: Vec<String> = ["ldb", "ldd", "ldp"]
        .iter()
        .map(|name| {
            root()
                .join("db_search/multidb")
                .join(name)
                .to_str()
                .unwrap()
                .to_owned()
        })
        .collect();
    let db = SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let parsed: Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> = (0..db
        .num_seqs())
        .map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) => Some(subject),
                _ => None,
            },
        )
        .collect();
    let find = |text: &str| {
        parsed
            .iter()
            .position(|header| {
                header.as_ref().is_some_and(|subject| {
                    String::from_utf8_lossy(&subject.alignment_fasta()).contains(text)
                })
            })
            .unwrap() as u32
    };
    let (s2, holder) = (find("ref|NP_000002.1|"), find("gi|9000"));
    let subject =
        |ordinal: u32| PrefetchSubject::unflipped(ordinal, parsed[ordinal as usize].as_deref());
    // Query 0 (batch 0..1): its prefetched set (psiblast's traceback) holds `|1` and the
    // holder; its report shows `shown`.
    struct Query {
        traceback: Vec<u32>,
        shown: Vec<u32>,
    }
    let record = |query: &Query, limit: Option<i32>, cuts: XmlCuts<'_>| -> Vec<u32> {
        LoadedBefore {
            hits: std::slice::from_ref(query),
            spans: &[0..1],
            format: PrefetchFormat::of(6, false),
            limit,
            rows: Every,
            cuts,
        }
        .subjects(
            |hits, span| hits.get(span),
            |_, hits| hits.iter().map(|query| query.traceback.len()).sum(),
            |_, hits, loads| {
                hits.iter()
                    .flat_map(|query| match loads {
                        BatchLoads::Prefetched => query.traceback.clone(),
                        BatchLoads::Read(_) => query.shown.clone(),
                    })
                    .collect::<Vec<u32>>()
            },
        )
        .map(|(_, ordinal)| ordinal)
        .collect()
    };
    let error = "LOSAT database error: DB contains no accession info.\n".to_owned();
    // The stop of query 1's batch (`ref|NP_000002.1|`) after the record `loaded`.
    let stop = |loaded: &[u32], queries: &PrefetchQueries<'_>| {
        batch_prefetch(
            &db,
            &TaxdbRun::default(),
            loaded.iter().map(|&ordinal| (0, subject(ordinal))),
            [subject(s2)],
            "BLASTP",
            queries,
        )
        .unwrap_err()
    };
    let native = |error: anyhow::Error| -> (usize, String) {
        let failure = error.downcast::<ErrorAfterBatchReports>().unwrap();
        let native = failure.error.downcast::<NativeError>().unwrap();
        assert_eq!(native.exit, 2);
        (
            failure.query.expect("the stop names its query"),
            String::from_utf8(native.message).unwrap(),
        )
    };
    let refused = |error: anyhow::Error| {
        assert!(!error.is::<ErrorAfterBatchReports>(), "{error}");
        let why = error.to_string();
        assert!(why.contains("the run loaded that sequence"), "{why}");
    };
    // H1: `-max_target_seqs 1` cuts the report to `|1`; the prefetch off (limit 1 < 2
    // Seq-aligns), its rows read every subject they show: NCBI never loads the holder, looks
    // `ref|NP_000002.1|` up and stops.
    let mts1 = Query {
        traceback: vec![1, holder],
        shown: vec![1],
    };
    assert_eq!(record(&mts1, Some(1), XmlCuts::of(false, &|_| false)), [1]);
    assert_eq!(
        native(stop(
            &record(&mts1, Some(1), XmlCuts::of(false, &|_| false)),
            &stop_queries(1)
        )),
        (1, error.clone())
    );
    // The prefetch on loads the whole traceback, the holder too: NCBI gives the holder for
    // the accession and goes on, which LOSAT refuses.
    assert_eq!(
        record(&mts1, None, XmlCuts::of(false, &|_| false)),
        [1, holder]
    );
    refused(stop(
        &record(&mts1, None, XmlCuts::of(false, &|_| false)),
        &stop_queries(1),
    ));
    // H2: query 0's outfmt 5 report shows both, but NCBI's XML stream cuts its Iteration
    // before its hits: it loads neither, so the stop is sure; the texts of opening that the
    // model of its reads left go to no load before the stop (NCBI writes its error alone).
    let both = Query {
        traceback: vec![1, holder],
        shown: vec![1, holder],
    };
    let cut = |query: usize| query == 0;
    let cuts = XmlCuts::of(true, &cut);
    assert!(record(&both, Some(1), cuts).is_empty());
    let run = TaxdbRun::default();
    let reads = vec![subject_read_texts(
        &db,
        &run,
        [
            (1, 1, None),
            (holder, holder, parsed[holder as usize].as_deref()),
        ],
        (RowLookups::None, &nothing_found),
        "BLASTP",
    )
    .unwrap()];
    assert!(String::from_utf8_lossy(&reads[0][0].text).contains("wrong magic number"));
    let none = |_: usize| None;
    let before = cuts.reports_before(&reads, &none).unwrap();
    let queries = PrefetchQueries::new(1, Some(1), &crate::seqid::relation::QueryIndex::default)
        .after_xml_reports(Some(&before));
    assert_eq!(
        native(stop(&record(&both, Some(1), cuts), &queries)),
        (1, error.clone())
    );
    // The report written (no outfmt 5 first: no cut, no reports before to ask) loads the
    // holder: refused as NCBI goes on.
    let uncut = XmlCuts::of(false, &cut);
    assert!(uncut.reports_before(&reads, &none).is_none());
    assert_eq!(record(&both, Some(1), uncut), [1, holder]);
    refused(stop(&record(&both, Some(1), uncut), &stop_queries(1)));
    // A cut does not touch a batch whose prefetch ran: it loaded both before the report.
    assert_eq!(record(&both, None, cuts), [1, holder]);
}

/// The batch whose stop names the query `query` and whose scope holds no query (a run whose
/// queries have none of the ids of the database).
/// [`load_before_stop`] of a stopping batch whose reported sequences are `subjects`, none of them
/// hidden by a query (the batch's map is theirs, [`batch_map`]).
fn stop_order(db: &SeqDb, subjects: &[PrefetchSubject<'_>]) -> LoadOrder {
    load_before_stop(db, subjects, batch_map(db, subjects))
}

fn stop_queries(query: usize) -> PrefetchQueries<'static> {
    PrefetchQueries::new(
        query,
        Some(query),
        &crate::seqid::relation::QueryIndex::default,
    )
}

#[test]
fn a_lookup_that_fails_on_a_file_stops_the_batchs_prefetch_as_ncbis() {
    // Line DBID mixdb2: `multidb/na` (-parse_seqids) beside `multidb/nnp` (no accession
    // table), whose parsed Seq-ids' lookups fail with NCBI's `DB contains no accession
    // info.`, and `taxfilter/tfu_n` (-input_type blastdb: the table of its ordinal ids; taxids
    // 7955 and 9606), whose loads look the taxonomy up.
    let cwd = TempDir::unique("prefetch-stop");
    let open = |names: &[&str], taxdb: Option<&Path>| {
        let search = SearchPath::new(&cwd, taxdb.map(Path::as_os_str), None);
        let list: Vec<String> = names
            .iter()
            .map(|name| root().join(name).to_str().unwrap().to_owned())
            .collect();
        SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Nucleotide, &search).unwrap()
    };
    let headers_of =
        |db: &SeqDb| -> Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> {
            let headers = HeaderReader::new(db, false);
            (0..db.num_seqs())
                .map(
                    |ordinal| match read_header(&headers, ordinal, 0, "BLASTN").unwrap() {
                        ReportedHeader::Parsed(subject) => Some(subject),
                        _ => None,
                    },
                )
                .collect()
        };
    fn subject(
        ordinal: u32,
        parsed: &Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>,
    ) -> PrefetchSubject<'_> {
        PrefetchSubject {
            ordinal,
            parsed: parsed.as_deref(),
            flipped: false,
            load: None,
        }
    }
    let stopped = |result: Result<()>| -> (usize, String) {
        let failure = result
            .unwrap_err()
            .downcast::<ErrorAfterBatchReports>()
            .unwrap();
        let native = failure.error.downcast::<NativeError>().unwrap();
        assert_eq!(native.exit, 2);
        (
            failure.query.expect("the stop names its query"),
            String::from_utf8(native.message).unwrap(),
        )
    };
    let error = "LOSAT database error: DB contains no accession info.\n".to_owned();
    let names = [
        "db_search/multidb/na",
        "db_search/multidb/nnp",
        "db_search/taxfilter/tfu_n",
    ];
    let bad_magic = root().join("seqdb/taxdb/bad_magic");
    for taxdb in [None, Some(bad_magic.as_path())] {
        let db = open(&names, taxdb);
        let parsed = headers_of(&db);
        let stop = parsed
            .iter()
            .position(|header| {
                header
                    .as_ref()
                    .is_some_and(|s| s.prefetch_stops().is_some())
            })
            .unwrap() as u32;
        // A sequence of tfu_n (the last volume by name): its load looks its taxid up.
        let other = db.num_seqs() - 1;
        assert!(parsed[other as usize].is_none());
        let open = String::from_utf8(
            prefetch_messages(&db, &TaxdbRun::default(), [(other, None)], "BLASTN").unwrap(),
        )
        .unwrap();
        assert_eq!(!open.is_empty(), taxdb.is_some());
        let both = || [subject(stop, &parsed[stop as usize]), subject(other, &None)];
        // The stopping subject alone: NCBI's error, of the batch's first query.
        let run = TaxdbRun::default();
        let alone = [subject(stop, &parsed[stop as usize])];
        assert_eq!(
            stopped(
                batch_prefetch(
                    &db,
                    &run,
                    std::iter::empty(),
                    alone,
                    "BLASTN",
                    &stop_queries(3)
                )
                .map(drop)
            ),
            (3, error.clone())
        );
        // With another subject whose load writes the texts of opening the taxonomy database:
        // its `gnl|BL_ORD_ID|n` (packed) loads before the stopping `lcl|` id (not packed) in
        // NCBI's order, so its texts come before the error.
        let stop_id = parsed[stop as usize].as_ref().unwrap().alignment_id();
        assert_eq!(
            crate::seqid::mask_handle::mask_handle_packed(stop_id),
            0,
            "{stop_id:?}"
        );
        let run = TaxdbRun::default();
        match taxdb {
            None => {
                assert_eq!(
                    stopped(
                        batch_prefetch(
                            &db,
                            &run,
                            std::iter::empty(),
                            both(),
                            "BLASTN",
                            &stop_queries(0)
                        )
                        .map(drop)
                    )
                    .1,
                    error
                );
            }
            Some(_) => {
                // In a run that has looked nothing up: the texts of the load before the stop,
                // then the error.
                let stop = batch_prefetch(
                    &db,
                    &TaxdbRun::default(),
                    std::iter::empty(),
                    both(),
                    "BLASTN",
                    &stop_queries(0),
                )
                .map(drop);
                assert_eq!(stopped(stop), (0, format!("{open}{error}")));
                // A batch after one whose prefetch opened it and looked the other subject up
                // (every format that prefetches, the XML2 and JSON ones too, line DBID taxpf-1):
                // its load writes nothing now, so NCBI's error.
                let run = TaxdbRun::default();
                assert!(!batch_prefetch(
                    &db,
                    &run,
                    std::iter::empty(),
                    [subject(other, &None)],
                    "BLASTN",
                    &stop_queries(0)
                )
                .unwrap()
                .is_empty());
                assert_eq!(
                    stopped(
                        batch_prefetch(
                            &db,
                            &run,
                            std::iter::empty(),
                            both(),
                            "BLASTN",
                            &stop_queries(1)
                        )
                        .map(drop)
                    ),
                    (1, error.clone())
                );
            }
        }
    }
    // Another subject whose lookup throws on its id, which the prefetch catches and which ends
    // its loads: whether the stop comes first is the order's, refused. (A text tag of
    // `ids/ntag_t5` is the second volume beside `multidb/nnp`, which the ordinal-tag rule of
    // line DBID ordsl refuses first: the throw is set on a copy of the stopping subject.)
    let db = open(&names[..2], None);
    let parsed = headers_of(&db);
    let stop = parsed
        .iter()
        .position(|header| {
            header
                .as_ref()
                .is_some_and(|s| s.prefetch_stops().is_some())
        })
        .unwrap();
    let throws = Some(std::sync::Arc::new(
        (**parsed[stop].as_ref().unwrap())
            .clone()
            .found_instead(Some(crate::report::db_subject::FoundInstead::ThrowsOnId(
                crate::ncbi_exception::NcbiException::new(
                    crate::seqdb::isam::OBJECT_ID_GET_ID,
                    "Invalid choice selection",
                ),
            ))),
    ));
    assert!(throws.as_ref().unwrap().prefetch_fails());
    let run = TaxdbRun::default();
    let other = parsed.len() as u32 - 1;
    for refused in [
        batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            [subject(stop as u32, &parsed[stop]), subject(other, &throws)],
            "BLASTN",
            &stop_queries(0),
        )
        .map(drop),
        batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            [subject(other, &throws), subject(stop as u32, &parsed[stop])],
            "BLASTN",
            &stop_queries(0),
        )
        .map(drop),
    ] {
        let refused = refused.unwrap_err();
        assert!(!refused.is::<ErrorAfterBatchReports>());
        assert!(
            refused.to_string().contains("whose lookup throws"),
            "{refused}"
        );
    }
}

#[test]
fn a_weak_match_is_shown_where_ncbi_reads_the_holder_one_by_one_before() {
    use crate::report::db_subject::{HitLoad, LoadsBefore, ParsedSubject, ScopeWalk, ShownBy};
    // tests/db_search/ids/make_ids.py (line DBID N2c): `pweak_v5` and `pweak_v4` 0
    // `sp|P00041.1|NAMEW`, 1 `gb|FFF00040|`, 2 `pir|PIRW1|`, 3 `sp||NAMEX`, 4 `gb|FFF00041.1|`,
    // 5 `sp||NAMEY`, 6 `sp|P00042.1|NAMEY`, 7 `gb|FFF00043|`, 8 `gb|FFF00043.1|`, 9
    // `sp|P00044.1|NAMEZ`, 10 `sp||NAMEZ`. With the prefetch on (the bulk load, no scope's
    // index), NCBI writes each sequence's own report; where a report reads one by one a
    // sequence that the subject's Seq-align id matches weakly before it, in the batch's scope,
    // the scope gives that sequence (line DBID hr-1: the walk answers it among the loaded
    // sequences, in both versions; `ScopeWalk`).
    let cwd = empty_cwd("weak_match");
    // (subject, the sequence that its Seq-align id matches weakly)
    let weak = [(5, 6), (6, 5), (7, 8), (9, 10), (10, 9)];
    for name in ["ids/pweak_v5", "ids/pweak_v4"] {
        let db = db_search(name, None, &cwd);
        let headers = HeaderReader::new(&db, false);
        let subjects: Vec<std::sync::Arc<ParsedSubject>> = (0..db.num_seqs())
            .map(
                |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                    ReportedHeader::Parsed(subject) => subject,
                    _ => panic!("{name} {ordinal}: no parsed Seq-ids"),
                },
            )
            .collect();
        let after = |before: &[u32], subject: u32| {
            let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
            walk.enter(Some(0));
            for &other in before {
                walk.load(&subjects[other as usize]);
            }
            walk.load(&subjects[subject as usize])
        };
        for subject in 0..db.num_seqs() {
            let holder = weak
                .iter()
                .find(|&&(of, _)| of == subject)
                .map(|&(_, holder)| holder);
            // The subject read first, and the prefetch's bulk load of every subject.
            let first = after(&[], subject);
            assert!(
                !matches!(first, HitLoad::Shown(_)),
                "{name} {subject}: {first:?}"
            );
            let bulk = ScopeWalk::new(LoadsBefore::none(), Some(false)).bulk(
                subjects
                    .iter()
                    .enumerate()
                    .map(|(key, subject)| (key, &**subject)),
            );
            assert!(
                !matches!(bulk.get(&(subject as usize)), Some(HitLoad::Shown(_))),
                "{name} {subject}: {:?}",
                bulk.get(&(subject as usize))
            );
            // Every other sequence read one by one before it.
            let others: Vec<u32> = (0..db.num_seqs())
                .filter(|&other| other != subject)
                .collect();
            match (after(&others, subject), holder) {
                (HitLoad::Shown(shown), Some(holder)) => {
                    assert_eq!(
                        shown.holder().map(|holder| holder.ordinal()),
                        Some(holder),
                        "{name} {subject}"
                    );
                    assert_eq!(shown.by(), ShownBy::Weak, "{name} {subject}");
                    let error = subjects[subject as usize]
                        .fetched(false, HitLoad::Shown(shown))
                        .unwrap_err();
                    assert!(
                        error
                            .contains(&format!("match an id of database sequence {holder} weakly")),
                        "{name} {subject}: {error}"
                    );
                }
                (load, None) => assert!(
                    !matches!(load, HitLoad::Shown(_)),
                    "{name} {subject}: {load:?}"
                ),
                (load, Some(holder)) => panic!("{name} {subject}: {load:?}, want {holder}"),
            }
        }
    }
}

#[test]
fn a_stored_ordinal_id_of_another_number_is_not_fetched() {
    // tests/db_search/ids/make_ids.py (line DBID N2a): sequences whose only Seq-id is
    // `gnl|BL_ORD_ID|n`. With n the sequence's number in its volume it reads as a sequence
    // without parsed Seq-ids (in `pord_vx`, sequence 6 is the second of `pord_x`); another n is
    // a parsed Seq-id, n plus the first ordinal id of the volume, by which NCBI's formatters
    // find no sequence or another one.
    let cwd = empty_cwd("stored_ordinal_id");
    // `Ok(true)`: read as a sequence without parsed Seq-ids; `Ok(false)`: a parsed subject
    // that the reports fetch; `Err((id, false))`: refused, with its Seq-align id; `Err((id,
    // true))`: the lookup of its Seq-align id gives another sequence first, which NCBI's data
    // loader does not keep for the id (`pord_v5` 4: sequence 1, `gb|FFF00007.1|`), an empty
    // Bioseq handle that the reports write (line DBID item pdbblank).
    for (name, ordinal, want) in [
        ("ids/pord_v5", 0, Ok(false)),
        ("ids/pord_v5", 2, Ok(true)),
        ("ids/pord_v5", 3, Err(("gnl|BL_ORD_ID|6", false))),
        ("ids/pord_v5", 4, Err(("gnl|BL_ORD_ID|1", true))),
        ("ids/pord_v4", 2, Ok(true)),
        ("ids/pord_v4", 3, Err(("gnl|BL_ORD_ID|6", false))),
        ("ids/pord_vx", 3, Err(("gnl|BL_ORD_ID|6", false))),
        ("ids/pord_vx", 5, Ok(false)),
        ("ids/pord_vx", 6, Ok(true)),
        ("ids/pord_vx", 7, Err(("gnl|BL_ORD_ID|12", false))),
    ] {
        let db = db_search(name, None, &cwd);
        let headers = HeaderReader::new(&db, false);
        match (read_header(&headers, ordinal, 0, "BLASTP").unwrap(), want) {
            (ReportedHeader::Stored(_), Ok(true)) => {}
            (ReportedHeader::Parsed(subject), Ok(false)) => {
                assert!(
                    subject
                        .fetched(false, crate::report::db_subject::HitLoad::Loaded)
                        .is_ok(),
                    "{name} {ordinal}"
                )
            }
            (ReportedHeader::Parsed(subject), Err((id, true))) => {
                assert!(
                    subject
                        .fetched(false, crate::report::db_subject::HitLoad::Loaded)
                        .is_ok()
                        && subject.scope_finds_none_of_other()
                        && subject.alignment_fasta() == id.as_bytes(),
                    "{name} {ordinal}: {}",
                    subject.empty_handle_cause()
                )
            }
            (ReportedHeader::Parsed(subject), Err((id, false))) => {
                let error = subject
                    .fetched(false, crate::report::db_subject::HitLoad::Loaded)
                    .unwrap_err();
                assert!(
                    error.contains(&format!("the Seq-align id {id},")),
                    "{name} {ordinal}: {error}"
                );
            }
            (got, want) => panic!("{name} {ordinal}: {got:?}, want {want:?}"),
        }
    }
    // Line RG-KB item 12i-b: in `pord_vx` the lookup of `gnl|BL_ORD_ID|6` of sequence 3 gives
    // sequence 6, whose header holds only its ordinal id (`bioseq_lines`: its line
    // `gnl|BL_ORD_ID|6`). NCBI's data loader keeps it and its Bioseq holds the id, so the
    // reports write it for sequence 3 (the holder; the subject's own record refuses, above), and
    // its record is read by its line. `gnl|BL_ORD_ID|6` of `pord_v5` alone gives no sequence.
    for (name, holder) in [("ids/pord_vx", Some(6)), ("ids/pord_v5", None)] {
        let db = db_search(name, None, &cwd);
        let headers = HeaderReader::new(&db, false);
        let ReportedHeader::Parsed(subject) = read_header(&headers, 3, 0, "BLASTP").unwrap() else {
            panic!("{name}: sequence 3 has parsed Seq-ids");
        };
        let resolution = headers.resolution(&subject, 3);
        assert_eq!(
            resolution.gives_build,
            if holder.is_some() {
                crate::report::db_subject::GivenBuild::Bioseq
            } else {
                crate::report::db_subject::GivenBuild::Unread
            },
            "{name}"
        );
        assert_eq!(resolution.gives_keys.is_some(), holder.is_some(), "{name}");
        if let Some(holder) = holder {
            assert!(subject.lookup_gives_holder(db.sequence(holder)), "{name}");
            let record = sequence_record(&db, holder, "BLASTP").unwrap();
            assert_eq!(record.alignment_fasta(), b"gnl|BL_ORD_ID|6", "{name}");
            // The walk of a pairwise report reads the same lines for the holder that no report
            // names (`holder_lines`): its description line writes the holder's title.
            let lines = holder_lines(&db, db.sequence(holder)).expect(name);
            let mut id = Vec::new();
            crate::seqid::label::fasta(&lines.deflines[0].ids[0], &mut id);
            assert_eq!(id, b"gnl|BL_ORD_ID|6", "{name}");
        }
    }
    // The first sequence of `nord_v5` holds `gnl|BL_ORD_ID|3`: the database has parsed Seq-ids.
    let search = SearchPath::new(&cwd, None, None);
    for name in ["nord_v5", "nord_v4"] {
        let path = root().join("db_search/ids").join(name);
        let db = SeqDb::open_in(
            path.to_str().unwrap().as_bytes(),
            SeqType::Nucleotide,
            &search,
        )
        .unwrap();
        assert!(db.has_parsed_seqids().unwrap(), "{name}");
        assert!(matches!(
            db.read_header(1).unwrap(),
            crate::seqdb::SequenceHeader::Ordinal(_)
        ));
    }
}

#[test]
fn an_empty_stored_title_is_made_from_the_name_of_its_taxid() {
    use crate::report::defline::SourceTaxname;
    // tests/db_search/ids/make_ids.py (line DBID H3): `pbare_t` and `nbare_t` hold one
    // sequence without parsed Seq-ids, without a title, with taxid 9606, which the good
    // taxonomy database names, `empty_fields` with an empty scientific name, `no_btd` and
    // `bad_magic` not at all, and whose lookup in `btd_empty` reads past the mapped end of
    // the file (NCBI BLAST+ crashes); tests/fixtures/outfmt16/db/other_tax9606 has titles
    // with that taxid.
    let cwd = empty_cwd("stored_taxonomy");
    let homo = || SourceTaxname::Named(std::sync::Arc::from(&b"Homo sapiens"[..]));
    for (name, seq_type, taxdb, want) in [
        (
            "db_search/ids/pbare_t",
            SeqType::Protein,
            Some("good"),
            homo(),
        ),
        (
            "db_search/ids/pbare_t",
            SeqType::Protein,
            Some("no_btd"),
            SourceTaxname::Unnamed,
        ),
        (
            "db_search/ids/pbare_t",
            SeqType::Protein,
            None,
            SourceTaxname::Unnamed,
        ),
        (
            "db_search/ids/nbare_t",
            SeqType::Nucleotide,
            Some("good"),
            homo(),
        ),
        (
            "db_search/ids/nbare_t",
            SeqType::Nucleotide,
            Some("bad_magic"),
            SourceTaxname::Unnamed,
        ),
        (
            "db_search/ids/nbare_t",
            SeqType::Nucleotide,
            Some("empty_fields"),
            SourceTaxname::Unnamed,
        ),
        (
            "db_search/ids/nbare_t",
            SeqType::Nucleotide,
            Some("btd_empty"),
            // The lookup is read from the sequence (below).
            SourceTaxname::NullMapped(crate::report::defline::NullMappedLookup {
                path: Path::new("taxdb.btd").into(),
                message: "".into(),
            }),
        ),
        (
            "fixtures/outfmt16/db/other_tax9606",
            SeqType::Protein,
            Some("good"),
            SourceTaxname::Unnamed,
        ),
    ] {
        let taxdb = taxdb.map(variant);
        let search = SearchPath::new(&cwd, taxdb.as_deref().map(Path::as_os_str), None);
        let path = root().join(name);
        let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), seq_type, &search).unwrap();
        let headers = HeaderReader::new(&db, false);
        let ReportedHeader::Stored(stored) = read_header(&headers, 0, 0, "BLASTP").unwrap() else {
            panic!("{name}: a sequence without parsed Seq-ids");
        };
        // An empty taxdb.btd: the refusal of the sequence's load, a step where NCBI crashes, in
        // its words, which fails the query batch that shows the title (`batch_loads_error`, line
        // DBID rf-1 and its review 1 M1).
        let refused = want.null_mapped().is_some();
        match stored.source.null_mapped() {
            Some(lookup) if refused => assert!(
                lookup.path.ends_with("taxdb.btd") && lookup.message.contains("taxid 9606"),
                "{name} {lookup:?}"
            ),
            _ => assert_eq!(stored.source, want, "{name} {taxdb:?}"),
        }
        let shown = stored.check_shown_source(|| crate::seqdb::Oid::of_unrestricted(0), "BLASTP");
        assert_eq!(shown.is_err(), refused, "{name} {taxdb:?}");
        if let Err(error) = shown {
            assert!(TaxonomyRefusal::fails_its_batch(&error), "{name} {taxdb:?}");
            let words = format!("{error:#}");
            assert!(
                words
                    .contains("taxdb.btd: unsupported database: the taxonomy record of taxid 9606"),
                "{words}"
            );
        }
    }
}

#[test]
fn scientific_names_never_hold() {
    // Names with bytes >= 0x80 (`high_bytes_utf8`: 9606 has one; `high_bytes_latin1`: 10090's
    // common name and kingdom): NCBI's streams write them (outfmt 16 throws at its own
    // level, `report::serial::xml`), so nothing is refused.
    for name in ["sprot_tax", "sprot_mixtax"] {
        for taxonomy in ["good", "high_bytes_utf8", "high_bytes_latin1"] {
            let db = database(name, Some(&variant(taxonomy)));
            assert!(db.taxdb_found());
            assert!(!taxdb_may_refuse(&db), "{name} {taxonomy}");
        }
    }
}

#[test]
fn a_record_past_the_last_page_holds_where_a_written_name_comes_from_past_it() {
    // The record of 10090 (entry 3) ends at the offset of entry 4: 5000 bytes, past the
    // 4096-byte page that ends NCBI's mapping of the small `taxdb.btd`. From 105 its three
    // tabs are inside the mapping (its scientific name too): nothing holds. From 4096 the
    // record lies wholly past the mapping: its names, which XML2 and JSON write, hold (the
    // check does not tell the formats apart: a run whose loads write no name holds too).
    let dir = TempDir::unique("prepass-btd");
    std::fs::copy(variant("good").join("taxdb.btd"), dir.join("taxdb.btd")).unwrap();
    let mut index = std::fs::read(variant("good").join("taxdb.bti")).unwrap();
    let next = 24 + 8 * 4 + 4;
    index[next..next + 4].copy_from_slice(&5000u32.to_be_bytes());
    for (own, holds) in [(105u32, false), (4096, true)] {
        let at = 24 + 8 * 3 + 4;
        index[at..at + 4].copy_from_slice(&own.to_be_bytes());
        std::fs::write(dir.join("taxdb.bti"), &index).unwrap();
        assert_eq!(
            taxdb_may_refuse(&database("sprot_mixtax", Some(&dir))),
            holds,
            "{own}"
        );
        // 9606 (entry 2) is fine: the database with that taxid alone does not hold.
        assert!(!taxdb_may_refuse(&database("sprot_tax", Some(&dir))));
    }
}

#[test]
fn a_missing_or_damaged_taxdb_that_ncbi_survives_does_not_hold() {
    // No `taxdb.bti` on the search path: the formats write no name.
    let db = database("sprot_mixtax", None);
    assert!(!db.taxdb_found());
    assert!(!taxdb_may_refuse(&db));
    // NCBI turns a wrong magic number into a message and N/A (`expected.tsv`).
    let db = database("sprot_mixtax", Some(&variant("bad_magic")));
    assert!(!taxdb_may_refuse(&db));
}

#[test]
fn the_two_sides_agree_and_the_taxonomy_side_alone_clears_a_good_taxdb() {
    use crate::seqdb::taxdb::TaxDbFiles;
    for (taxonomy, expected) in [
        ("good", Some(false)),
        ("high_bytes_latin1", Some(false)),
        ("high_bytes_utf8", Some(false)),
        // The record of 9606 runs past the end of taxdb.btd but not past its mapped page, and
        // 10090's ends before it begins: no lookup fails (`TaxDb::any_lookup_may_fail`; the
        // index's offsets do not increase, which the pass's former stricter copy answered
        // with a hold, review 2 of K4h L1).
        ("offset_next_past_end", Some(false)),
        // An empty taxdb.btd maps no page: a lookup reads past it.
        ("btd_empty", Some(true)),
        ("bad_magic", Some(false)),
        // Not checked: whatever the pass says, the answer is the database side's.
        ("unsorted_adjacent", None),
    ] {
        for name in ["sprot", "sprot_tax", "sprot_mixtax"] {
            let db = database(name, Some(&variant(taxonomy)));
            let taxdb = TaxDbFiles::new(db.search_path().unwrap().clone());
            let side = taxdb_side(&taxdb);
            if let Some(side) = side {
                // The taxonomy side is a superset of the database side.
                assert!(side || !database_side(&db, &taxdb), "{taxonomy} {name}");
                if !side {
                    assert!(!taxdb_may_refuse(&db), "{taxonomy} {name}");
                }
            }
            // Only a record past NCBI's mapping of taxdb.btd may refuse.
            if name == "sprot_mixtax" && expected.is_some() {
                assert_eq!(side, expected, "{taxonomy}");
            }
            // The database side alone and the dispatch give one answer.
            let alone = TaxDbFiles::new(db.search_path().unwrap().clone());
            assert_eq!(
                taxdb_may_refuse(&db),
                database_side(&db, &alone),
                "{taxonomy} {name}"
            );
        }
    }
}

/// Times the taxonomy side on a real NCBI `taxdb` (`LOSAT_TEST_NCBI_TAXDB=<dir with taxdb.bti
/// and taxdb.btd>`): `cargo test --release`-like timing of one pass, and whether any record
/// of it could be refused. Ignored: it needs the 190 MB download of OF5b's fix.
#[test]
#[ignore]
fn real_ncbi_taxdb_walk() {
    use crate::seqdb::taxdb::TaxDbFiles;
    let Some(dir) = std::env::var_os("LOSAT_TEST_NCBI_TAXDB") else {
        return;
    };
    let cwd = crate::utils::test_dir::temp_dir();
    let search = SearchPath::new(&cwd, Some(&dir), None);
    let taxdb = TaxDbFiles::new(search);
    let entries = taxdb.entry_count().unwrap();
    for _ in 0..3 {
        let start = std::time::Instant::now();
        let answer = taxdb_side(&taxdb);
        eprintln!(
            "real taxdb: {entries} entries, taxonomy side {answer:?} in {:?}",
            start.elapsed()
        );
        assert_eq!(answer, Some(false));
    }
}

/// `TaxdbRun::bioseq_texts` of a sequential run (dustmasker's and segmasker's reader read each
/// sequence once, blastdbcmd's FASTA formatter twice) on `tests/db_search/t5b/pmv`
/// (make_t5b.py): the OIDs 4, 6, 7 (99990 then 150) and 9 (the second volume) look 99990 up.
/// The warning of a short taxdb.btd comes at the first of them, once a run (NCBI 2.17.0 posts its
/// own text at each lookup that its volume's cache does not hold: the maskers 3, blastdbcmd 4).
#[test]
fn a_sequential_run_gives_each_text_at_its_first_lookup_once() {
    use crate::seqdb::taxdb::{tests::short_btd_message, MSG_WRONG_MAGIC};
    let cwd = empty_cwd("sequential");
    let reads = |taxdb: Option<&Path>, times: usize| {
        let db = db_search("t5b/pmv", taxdb, &cwd);
        let run = TaxdbRun::sequential();
        let mut texts = Vec::new();
        for oid in 0..db.num_seqs() {
            let set = db.defline_set(oid).unwrap();
            for _ in 0..times {
                for text in run.bioseq_texts(&db, &set, None)? {
                    texts.push((oid, text));
                }
            }
        }
        Ok::<_, SeqDbError>((texts, run.texts.get().map(|texts| texts.short_btd_taxid)))
    };
    let at = |oids: &[u32], text: &str| -> Vec<(u32, String)> {
        oids.iter().map(|&oid| (oid, text.to_string())).collect()
    };
    let offset = variant("offset_last_past_end");
    for times in [1, 2] {
        assert_eq!(
            reads(Some(&offset), times).unwrap(),
            (
                at(&[4], &short_btd_message(&offset, 99990)),
                Some(Some(99990))
            )
        );
    }
    // The texts of opening at the first lookup (OID 2), then nothing to look up.
    for (name, text) in [
        ("bad_magic", MSG_WRONG_MAGIC.to_string()),
        (
            "count_zero",
            "SeqDB: Taxid metadata indicates (0) entries but file has room for (7).".to_string(),
        ),
    ] {
        assert_eq!(
            reads(Some(&variant(name)), 2).unwrap(),
            (at(&[2], &text), Some(None))
        );
    }
    // A good taxonomy database: no text; none on the path: nothing opened.
    assert_eq!(
        reads(Some(&variant("good")), 2).unwrap(),
        (Vec::new(), Some(None))
    );
    assert_eq!(reads(None, 2).unwrap(), (Vec::new(), None));
    // An empty taxdb.btd (NCBI maps it as a null pointer): the first lookup that reads a
    // record, of 9606 (OID 2), faults.
    assert!(matches!(
        reads(Some(&variant("btd_empty")), 1),
        Err(SeqDbError::TaxdbNullMap { .. })
    ));
    // A database without that warning whose record of 99990 (OIDs 4, 6, 7, 9) reaches
    // past NCBI's mapping of taxdb.btd (to the next entry's offset, 5000): NCBI reads memory
    // past the mapping, and its loads write nothing of it, so they go on as NCBI's where it
    // completes; the names of 99990 have no defined result (no tab inside the mapping).
    let built = cwd.join("taxdb_99990_past_page");
    std::fs::create_dir_all(&built).unwrap();
    let mut index = Vec::new();
    for word in [
        0x8739u32, 4, 0, 0, 0, 0, 9606, 0, 99990, 20, 99991, 5000, 99992, 30,
    ] {
        index.extend(word.to_be_bytes());
    }
    let mut data = b"Homo sapiens\th\tp\tE".to_vec();
    data.resize(100, b'x');
    std::fs::write(built.join("taxdb.bti"), index).unwrap();
    std::fs::write(built.join("taxdb.btd"), data).unwrap();
    let db = db_search("t5b/pmv", Some(&built), &cwd);
    let run = TaxdbRun::sequential();
    for oid in 0..4 {
        let set = db.defline_set(oid).unwrap();
        assert_eq!(
            run.bioseq_texts(&db, &set, None).unwrap(),
            Vec::<String>::new()
        );
    }
    assert_eq!(
        run.texts.get().map(|texts| texts.short_btd_taxid),
        Some(None)
    );
    for oid in 4..db.num_seqs() {
        let set = db.defline_set(oid).unwrap();
        assert_eq!(
            run.bioseq_texts(&db, &set, None).unwrap(),
            Vec::<String>::new()
        );
    }
    assert!(matches!(
        run.lookup(&db, 99990, &mut Vec::new()),
        Ok(crate::seqdb::taxdb::TaxLookup::PastMapping(_))
    ));
    assert!(matches!(
        run.lookup(&db, 9606, &mut Vec::new()),
        Ok(crate::seqdb::taxdb::TaxLookup::Named(_))
    ));
}

/// `PrefetchTexts::of`, the one producer of what a run's lookups can write, for the search's
/// prefetch and the readers' first load alike: `tests/db_search/t5b/taxdb/dup_last_btd_empty`
/// (make_t5b.py), an empty taxdb.btd whose index holds its last taxid 99990 twice, so that the
/// lookup of 99990 ends on the entry before the last one and reads a record (NCBI's fault,
/// no warning). Both runs refuse at their first lookup that reads a record, where NCBI
/// 2.17.0 faults (SIGSEGV in all six search programs, probe of line RG T5b review 2).
#[test]
fn the_search_and_the_readers_refuse_a_null_mapping_whose_last_lookup_faults() {
    let cwd = empty_cwd("null_map_last_faults");
    let taxdb = root().join("db_search/t5b/taxdb/dup_last_btd_empty");
    let db = db_search("t5b/pmv", Some(&taxdb), &cwd);
    let want = PrefetchTexts {
        short_btd_taxid: None,
        maps_null: true,
        opening: false,
        open_failed: false,
    };
    let search = TaxdbRun::default();
    // The database stores parsed Seq-ids: each subject with its parsed definition lines.
    let parsed = parsed_subjects(&db);
    let all = (0..db.num_seqs()).map(|ordinal| (ordinal, Some(&parsed[ordinal as usize])));
    let refusal = prefetch_messages(&db, &search, all, "BLASTP").unwrap_err();
    assert!(
        refusal
            .to_string()
            .contains("reaches past the mapped end of the file (0 bytes)"),
        "{refusal}"
    );
    assert_eq!(search.texts.get(), Some(&want));
    let readers = TaxdbRun::sequential();
    let mut first_refused = None;
    for oid in 0..db.num_seqs() {
        let set = db.defline_set(oid).unwrap();
        if let Err(error) = readers.bioseq_texts(&db, &set, None) {
            assert!(matches!(error, SeqDbError::TaxdbNullMap { .. }), "{error}");
            first_refused = Some(oid);
            break;
        }
    }
    // The OIDs 0 and 1 have no taxid; OID 2 is 9606, whose record (68..105) faults.
    assert_eq!(first_refused, Some(2));
    assert_eq!(readers.texts.get(), Some(&want));
}

/// `prefetch_messages`: the open texts at the run's first lookup, the warning of a short
/// taxdb.btd once a run, whatever other lookups come between, nothing without a taxonomy database
/// or a taxid.
#[test]
fn the_prefetch_writes_each_text_once_a_run() {
    let text = |db: &SeqDb, run: &TaxdbRun, ordinals: &[u32]| -> String {
        let subjects = ordinals.iter().map(|&ordinal| (ordinal, None));
        String::from_utf8(prefetch_messages(db, run, subjects, "BLASTP").unwrap()).unwrap()
    };
    let db = database("sprot_mixtax", Some(&variant("bad_magic")));
    let run = TaxdbRun::default();
    assert_eq!(
        text(&db, &run, &[0, 1, 2, 0]),
        "Error: [blastp] Error: Tax database file has wrong magic number.\n"
    );
    assert_eq!(text(&db, &run, &[2, 1]), "");
    // No taxonomy database on the search path, or one that writes nothing.
    for taxdb in [None, Some(variant("good"))] {
        let db = database("sprot_mixtax", taxdb.as_deref());
        assert_eq!(text(&db, &TaxdbRun::default(), &[0, 1, 2]), "");
    }
    // A database without taxids does not open the taxonomy database.
    let db = database("sprot", Some(&variant("bad_magic")));
    assert_eq!(text(&db, &TaxdbRun::default(), &[0, 1]), "");
    let cwd = empty_cwd("prefetch");
    // The last entry's taxid 99990 (x16_taxid_99990; tm_2vol: two volumes, copies of it).
    let short_btd = variant("offset_last_past_end");
    let warning = crate::seqdb::taxdb::tests::short_btd_line(&short_btd, 99990, Some("blastp"));
    for name in ["x16_taxid_99990", "tm_2vol"] {
        let db = db_search(name, Some(&short_btd), &cwd);
        let run = TaxdbRun::default();
        let all: Vec<u32> = (0..db.num_seqs()).collect();
        assert_eq!(text(&db, &run, &all), warning, "{name}");
        assert_eq!(text(&db, &run, &all), "", "{name}");
    }
    // tm_cache150 and tm_cache151 (parsed Seq-ids): 99990 (st1, st3) and 150 or 151 (st2), of
    // which 150 takes 99990's slot of a volume's cache of NCBI's: once, whatever the order.
    for name in ["tm_cache150", "tm_cache151"] {
        let db = db_search(name, Some(&short_btd), &cwd);
        let parsed = parsed_subjects(&db);
        for order in [[0, 1, 2], [2, 1, 0], [1, 0, 2]] {
            let run = TaxdbRun::default();
            for expected in [&warning[..], ""] {
                let subjects = order
                    .iter()
                    .map(|&ordinal| (ordinal, Some(&parsed[ordinal as usize])));
                let text = prefetch_messages(&db, &run, subjects, "BLASTP").unwrap();
                assert_eq!(
                    String::from_utf8(text).unwrap(),
                    expected,
                    "{name} {order:?}"
                );
            }
        }
    }
}

/// `read_reported_taxonomy` (XML2 and JSON) reads the `Hit`s' lookups alone: the warning of a
/// short taxdb.btd comes with the first `Hit` of its last taxid where no load gave it before, once
/// a run (`nz_rep`: a1 99990, b1 150, c1 99990, d1 without a taxid, e1 -5; `nz_repo`: a1 to d1
/// without parsed Seq-ids).
#[test]
fn the_xml2_lookups_give_the_warning_of_a_short_btd_once() {
    let cwd = empty_cwd("xml2_cache");
    let open = |name: &str, taxdb: &Path| {
        let search = SearchPath::new(&cwd, Some(taxdb.as_os_str()), None);
        let path = root().join("db_search").join(name);
        SeqDb::open_in(
            path.to_str().unwrap().as_bytes(),
            SeqType::Nucleotide,
            &search,
        )
        .unwrap()
    };
    let read = |db: &SeqDb, run: &TaxdbRun, stored: bool, ranks: &[usize]| {
        let parsed: Vec<_> = if stored {
            parsed_subjects(db)
                .into_iter()
                .map(|subject| Some(std::sync::Arc::new(subject)))
                .collect()
        } else {
            Vec::new()
        };
        let ordinals: Vec<u32> = (0..db.num_seqs()).collect();
        let reported: std::collections::BTreeSet<usize> = ranks.iter().copied().collect();
        read_reported_taxonomy(db, run, &ordinals, &reported, &parsed, ("BLASTN", true))
            .unwrap()
            .3
            .open
    };
    let short_btd = variant("offset_last_past_end");
    let warning = [crate::seqdb::taxdb::tests::short_btd_message(
        &short_btd, 99990,
    )];
    for (name, stored, ranks, gives) in [
        ("nz_rep", true, &[][..], false),
        ("nz_rep", true, &[0], true),
        ("nz_rep", true, &[1], false),
        ("nz_rep", true, &[3, 2], true),
        ("nz_rep", true, &[3], false),
        ("nz_rep", true, &[4], false),
        ("nz_rep", true, &[0, 1, 2, 3, 4], true),
        ("nz_repo", false, &[0], true),
        ("nz_repo", false, &[1, 3], false),
        ("nz_repo", false, &[3], false),
    ] {
        let db = open(name, &short_btd);
        let run = TaxdbRun::default();
        let want = if gives { &warning[..] } else { &[] };
        assert_eq!(read(&db, &run, stored, ranks), want, "{name} {ranks:?}");
        // A later report of the run: no second warning.
        assert!(
            read(&db, &run, stored, ranks).is_empty(),
            "{name} {ranks:?}"
        );
        let db = open(name, &variant("good"));
        assert!(
            read(&db, &TaxdbRun::default(), stored, ranks).is_empty(),
            "{name} {ranks:?}"
        );
    }
}

/// `pssm_load_texts` on `tm_cache150` (st1 99990, st2 150, st3 99990, parsed Seq-ids, one
/// volume) with `offset_last_past_end`: the first of the PSSM's loads that looks 99990 up gives the
/// run's one warning, whatever loads come between or after a reset of the scope.
#[test]
fn the_pssms_loads_give_the_warning_of_a_short_btd_once() {
    let cwd = empty_cwd("pssm_slot");
    let short_btd = variant("offset_last_past_end");
    let warning = crate::seqdb::taxdb::tests::short_btd_line(&short_btd, 99990, Some("psiblast"));
    let db = db_search("tm_cache150", Some(&short_btd), &cwd);
    let parsed = parsed_subjects(&db);
    for (ordinals, first) in [
        ([0u32, 1, 2], 0),
        ([0, 2, 1], 0),
        ([0, 0, 2], 0),
        ([1, 0, 1], 1),
        ([1, 1, 2], 2),
    ] {
        let run = TaxdbRun::default();
        for (index, &ordinal) in ordinals.iter().enumerate() {
            let subject = &parsed[ordinal as usize];
            let lookups = blob_taxids(&db, ordinal, Some(subject), ordinal, "PSIBLAST").unwrap();
            let text = pssm_load_texts(&db, &run, None, &lookups, "PSIBLAST").unwrap();
            let want = if index == first { &warning[..] } else { "" };
            assert_eq!(
                String::from_utf8(text).unwrap(),
                want,
                "{ordinals:?} {index}"
            );
            run.reset_scope();
        }
    }
}

#[test]
fn a_database_without_taxids_does_not_hold() {
    let db = database("sprot", Some(&variant("high_bytes_utf8")));
    assert!(db.taxdb_found());
    assert!(!taxdb_may_refuse(&db));
}

/// Review 3 of line DBID pfoff-4, M1 and L2: the sequences that NCBI may give for a Seq-align id
/// whose lookup fails on a file, without that lookup, after the calls of the run before this one
/// (`HeaderReader::unrecorded_holders`, read with `unrecorded`), in lists
/// of `tests/db_search/multidb` beside `pU`, whose unparsed volume makes the lookup of a text id
/// fail (NCBI BLAST+ 2.17.0 holds or throws as rows `db.pfo.bp.*.held.*` of
/// `db_search_manifest/blastp.pfo.tsv` show). The data loader gives a sequence it loaded that
/// holds the id's own handle in any of its definition lines (`Lines::Every`); the scope one that
/// holds an id it takes for it, or matches it weakly, in the line its load made the Bioseq of (the
/// line of the sequence's own Seq-align id, `Lines::Loaded`). Holders by their Seq-align ids.
#[test]
fn the_scope_holds_the_line_of_a_load_and_the_loader_every_line() {
    use crate::report::db_subject::{Holders, ParsedSubject};
    let cwd = empty_cwd("unrecorded_holders");
    let open = |names: &str| {
        let search = SearchPath::new(&cwd, None, None);
        let list: Vec<String> = names
            .split(' ')
            .map(|name| {
                let path = root().join("db_search/multidb").join(name);
                path.to_str().unwrap().to_owned()
            })
            .collect();
        SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap()
    };
    let subject = |db: &SeqDb, ordinal: u32| -> Option<std::sync::Arc<ParsedSubject>> {
        match read_header(&HeaderReader::new(db, true), ordinal, 0, "BLASTP").unwrap() {
            ReportedHeader::Parsed(subject) => Some(subject),
            _ => None,
        }
    };
    let id = |subject: &ParsedSubject| String::from_utf8(subject.alignment_fasta()).unwrap();
    let names = |db: &SeqDb, holders: &Holders| match holders {
        Holders::Listed(listed) => listed
            .iter()
            .map(|holder| id(&subject(db, holder.ordinal()).unwrap()))
            .collect::<Vec<_>>(),
        Holders::Unknown(why) => panic!("unknown holders: {why}"),
    };
    // (list, the failing Seq-align id, the loader's holders, the scope's holders)
    let cases: [(&str, &str, &[&str], &[&str]); 7] = [
        // A weak holder (gi|5001|ref|NP_100001.1| for the unversioned id) and one of another type
        // (gi|5004|emb|NP_100001.1| for ref): the scope's only.
        ("vpP zzgpP pU", "ref|NP_100001|", &[], &["gi|5001"]),
        ("epP pP pU", "ref|NP_100001.1|", &[], &["gi|5004"]),
        // A holder of the id's own handle (gi|7022|gnl|TDB|TAG1): both places.
        ("gnpF zgpH pU", "gnl|TDB|TAG1", &["gi|7022"], &["gi|7022"]),
        // zmdpH: gi|7051|ref|XP_900001.1| then gi|7052|ref|NP_100001.1|, loaded by its first
        // line (its Seq-align id gi|7051): the loader's holder of ref|NP_100001.1| by the second
        // line, the scope's of nothing (review 3's families mdP, mdV and mdE).
        ("pP zmdpH pU", "ref|NP_100001.1|", &["gi|7051"], &[]),
        ("vpP zmdpH pU", "ref|NP_100001|", &[], &[]),
        ("enpF zmdpH pU", "emb|NP_100001.1|", &[], &[]),
        // zmgpH: ref|XP_900002.1| then gi|7053|ref|NP_100001.1|, loaded by its second line (the
        // line of its Seq-align id gi|7053): the scope's weak holder by that line.
        ("vpP zmgpH pU", "ref|NP_100001|", &[], &["gi|7053"]),
    ];
    for (list, failing, loader, scope) in cases {
        let db = open(list);
        let failed = (0..db.num_seqs())
            .filter_map(|ordinal| subject(&db, ordinal))
            .find(|subject| id(subject) == failing)
            .unwrap_or_else(|| panic!("{list}: no {failing}"));
        assert!(
            matches!(
                failed.found(),
                Some(crate::report::db_subject::FoundInstead::Failed(_))
            ),
            "{list}: {:?}",
            failed.found()
        );
        let holders = failed.unrecorded();
        assert_eq!(names(&db, &holders.loader), loader, "{list}: loader");
        assert_eq!(names(&db, &holders.scope), scope, "{list}: scope");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// Line DBID pig-rps-range (rows db.dlz.rtpig.two.qxyz.mts1): NCBI's scope finds a query of the
// batch that holds a subject's Seq-align id before it asks the BLAST database's data loader, so an
// id whose lookup would throw is not looked up: no warning, and the reports load nothing one by one.
#[test]
fn a_prefetch_does_not_fail_at_an_id_that_the_batch_scope_finds_as_a_query() {
    let cwd = empty_cwd("prefetch_throws_query");
    let db = db_search("nz_pc", None, &cwd);
    let parsed = parsed_subjects(&db);
    let throws =
        parsed[1]
            .clone()
            .found_instead(Some(crate::report::db_subject::FoundInstead::ThrowsOnId(
                crate::ncbi_exception::NcbiException::new(
                    crate::seqdb::isam::OBJECT_ID_GET_ID,
                    "Invalid choice selection",
                ),
            )));
    assert!(throws.prefetch_fails());
    let own = || crate::seqid::relation::QueryIndex::of_shown([(0, throws.alignment_id())]);
    let other = || crate::seqid::relation::QueryIndex::of_shown([(0, parsed[0].alignment_id())]);
    let posts = |scope: &dyn Fn() -> crate::seqid::relation::QueryIndex| {
        batch_prefetch(
            &db,
            &TaxdbRun::default(),
            std::iter::empty(),
            [PrefetchSubject::unflipped(1, Some(&throws))],
            "RPSTBLASTN",
            &PrefetchQueries::new(0, Some(0), scope),
        )
        .map(|posts| String::from_utf8(posts.text()).unwrap())
        .unwrap()
    };
    assert_eq!(posts(&own), "");
    assert_eq!(
        posts(&other),
        "Warning: [rpstblastn] Error pre-fetching sequence data\n"
    );
    let fails = |scope: &dyn Fn() -> crate::seqid::relation::QueryIndex| {
        BatchPrefetch::prefetch_fails_in(
            [(1, Some(&throws))],
            std::convert::identity,
            &PrefetchQueries::new(0, Some(0), scope),
        )
    };
    assert!(!fails(&own));
    assert!(fails(&other));
}

/// Line NP item O4b2-10 (`tests/db_search/ids/make_ids.py --pfworder-only`, probe `O4b2/p10` of
/// NCBI 2.17.0): a lookup that throws on its id ends the prefetch's loads in NCBI's order of the
/// batch's Seq-id handles. Every sequence has taxid 99990 (the last of `offset_last_past_end`, whose
/// lookup gives the warning of a short taxdb.btd) but the last of `ntagc_t5` and `ptagc_t5` (150).
/// `ntag_t5`: `gb|FFF00092.1|` (packed 92) loads
/// before `gnl|BL_ORD_ID|0` (a text tag, not packed); `ntagx_t5`: `gb|FFF00094.1|` (94) after
/// `gnl|BL_ORD_ID|x002` (packed 2); `ntagc_t5`: `gb|FFF00010.1|` (10) before `gnl|BL_ORD_ID|x050`
/// (50), `gb|FFF00090.1|` (90, taxid 150) after it; `ptagx_t5` and `ptagc_t5` the same with
/// x002 and x051. `pshare_t5`: `lcl|555` and the text tag are both unpacked (one key, ordered by
/// address), `gb|FFF00032.1|` (32) before.
#[test]
fn a_failed_lookup_ends_the_prefetchs_loads_in_ncbis_order_of_seq_id_handles() {
    use LoadBeforeStop::{No, Unknown, Yes};
    let cwd = empty_cwd("pfworder");
    let short_btd = variant("offset_last_past_end");
    let open = |name: &str, kind: SeqType, taxdb: &Path| {
        let search = SearchPath::new(&cwd, Some(taxdb.as_os_str()), None);
        let path = root().join("db_search/ids").join(name);
        SeqDb::open_in(path.to_str().unwrap().as_bytes(), kind, &search).unwrap()
    };
    let parsed = |db: &SeqDb| -> Vec<std::sync::Arc<crate::report::db_subject::ParsedSubject>> {
        let headers = HeaderReader::new(db, false);
        (0..db.num_seqs())
            .map(
                |ordinal| match read_header(&headers, ordinal, 0, "BLASTN").unwrap() {
                    ReportedHeader::Parsed(subject) => subject,
                    _ => panic!("{ordinal}: a sequence with parsed Seq-ids"),
                },
            )
            .collect()
    };
    let given = |program: &str| {
        crate::seqdb::taxdb::tests::short_btd_line(&short_btd, 99990, Some(program))
    };
    let warning =
        |program: &str| format!("Warning: [{program}] Error pre-fetching sequence data\n");
    for (name, kind, program, failed, want, text) in [
        ("ntag_t5", SeqType::Nucleotide, "blastn", 0, vec![Yes], true),
        (
            "ntagx_t5",
            SeqType::Nucleotide,
            "blastn",
            0,
            vec![No],
            false,
        ),
        (
            "ntagc_t5",
            SeqType::Nucleotide,
            "blastn",
            1,
            vec![Yes, No],
            true,
        ),
        ("ptagx_t5", SeqType::Protein, "blastp", 0, vec![No], false),
        (
            "ptagc_t5",
            SeqType::Protein,
            "blastp",
            1,
            vec![Yes, No],
            true,
        ),
    ] {
        let db = open(name, kind, &short_btd);
        let parsed = parsed(&db);
        assert!(parsed[failed as usize].prefetch_fails(), "{name}");
        let loaded: Vec<(u32, Option<&crate::report::db_subject::ParsedSubject>)> = (0..db
            .num_seqs())
            .filter(|&ordinal| ordinal != failed)
            .map(|ordinal| (ordinal, Some(&*parsed[ordinal as usize])))
            .collect();
        let failing = [PrefetchSubject::unflipped(
            failed,
            Some(&*parsed[failed as usize]),
        )];
        assert_eq!(
            loads_before_failure(&db, &loaded, &failing, None),
            want,
            "{name}"
        );
        // The batch in any order: the loads before the failure give the warning of the short
        // taxdb.btd, then NCBI's comes; those after it write nothing.
        let subjects = failing.iter().copied().chain(
            loaded
                .iter()
                .rev()
                .map(|&(ordinal, parsed)| PrefetchSubject::unflipped(ordinal, parsed)),
        );
        let posts = batch_prefetch(
            &db,
            &TaxdbRun::default(),
            std::iter::empty(),
            subjects,
            &program.to_ascii_uppercase(),
            &stop_queries(0),
        )
        .unwrap();
        let expected = if text {
            given(program) + &warning(program)
        } else {
            warning(program)
        };
        assert_eq!(String::from_utf8(posts.text()).unwrap(), expected, "{name}");
    }
    // `pshare_t5`: the load of `lcl|555` may come before the failed lookup or not at all: refused
    // where it writes the texts of opening, not where a load before it (`gb|FFF00032.1|`) wrote
    // them.
    let db = open("pshare_t5", SeqType::Protein, &variant("bad_magic"));
    let parsed = parsed(&db);
    let (local, failed, control) = (0, 2, 3);
    assert!(parsed[failed].prefetch_fails());
    let subject =
        |ordinal: usize| PrefetchSubject::unflipped(ordinal as u32, Some(&*parsed[ordinal]));
    let pair = [
        (local as u32, Some(&*parsed[local])),
        (control as u32, Some(&*parsed[control])),
    ];
    assert!(matches!(
        loads_before_failure(&db, &pair, &[subject(failed)], None)[..],
        [Unknown(why), Yes] if why == ADDRESS_ORDER
    ));
    let batch = |run: &TaxdbRun, subjects: &[usize]| {
        batch_prefetch(
            &db,
            run,
            std::iter::empty(),
            subjects.iter().map(|&ordinal| subject(ordinal)),
            "BLASTP",
            &stop_queries(0),
        )
        .map(|posts| String::from_utf8(posts.text()).unwrap())
    };
    let refused = batch(&TaxdbRun::default(), &[failed, local])
        .unwrap_err()
        .to_string();
    assert!(
        refused.contains("in an order that LOSAT does not reproduce")
            && refused
                .contains("database sequence 0, which the prefetch may load before or not at all")
            && refused.contains("makes the taxonomy database write a text"),
        "{refused}"
    );
    assert_eq!(
        batch(&TaxdbRun::default(), &[failed, local, control]).unwrap(),
        "Error: [blastp] Error: Tax database file has wrong magic number.\n".to_owned()
            + &warning("blastp")
    );
}

/// The databases of `tests/db_search/ids` (`make_ids.py --pfworder-only`) of line NP item O4b2-10,
/// opened with `BLASTDB=offset_last_past_end` from the empty current directory `cwd`, and the subject
/// of each sequence as the reports' reader makes it (a text tag's lookup fails:
/// `ParsedSubject::prefetch_fails`).
fn pfworder_db(
    cwd: &Path,
    name: &str,
    kind: SeqType,
) -> (
    SeqDb,
    Vec<std::sync::Arc<crate::report::db_subject::ParsedSubject>>,
) {
    let taxdb = variant("offset_last_past_end");
    let search = SearchPath::new(cwd, Some(taxdb.as_os_str()), None);
    let path = root().join("db_search/ids").join(name);
    let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), kind, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let parsed = (0..db.num_seqs())
        .map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) => subject,
                _ => panic!("{ordinal}: a sequence with parsed Seq-ids"),
            },
        )
        .collect();
    (db, parsed)
}

/// A copy of `subject` whose lookup throws on its id where the prefetch loads it
/// (`ParsedSubject::prefetch_fails`).
fn throwing(
    subject: &crate::report::db_subject::ParsedSubject,
) -> crate::report::db_subject::ParsedSubject {
    subject
        .clone()
        .found_instead(Some(crate::report::db_subject::FoundInstead::ThrowsOnId(
            crate::ncbi_exception::NcbiException::new(
                crate::seqdb::isam::OBJECT_ID_GET_ID,
                "Invalid choice selection",
            ),
        )))
}

/// Line NP item O4b2-10, review F2 (`ptie_t5`, `ptie150_t5` of `make_ids.py --pfworder-only`,
/// NCBI 2.17.0 SAME in four heap layouts): `gb|FFF00050.1|` (ordinal 1) has the packed number of the
/// failing `gnl|BL_ORD_ID|x050` (ordinal 2), so NCBI loads it before the failure or not at all, by
/// the addresses of their handles; `gb|FFF00010.1|` (0, taxid 99990) before them, `gb|FFF00090.1|`
/// (3, taxid 150) after. The load before gave the warning of a short taxdb.btd, so the load of the
/// failure's key (taxid 99990, or 150) writes nothing either way: no refusal.
#[test]
fn a_load_of_the_failures_key_is_made_or_not() {
    use LoadBeforeStop::{No, Unknown, Yes};
    let cwd = empty_cwd("pfwtie");
    let given = crate::seqdb::taxdb::tests::short_btd_line(
        &variant("offset_last_past_end"),
        99990,
        Some("blastp"),
    );
    for name in ["ptie_t5", "ptie150_t5"] {
        let (db, parsed) = pfworder_db(&cwd, name, SeqType::Protein);
        assert!(parsed[2].prefetch_fails(), "{name}");
        let loaded: Vec<(u32, Option<&crate::report::db_subject::ParsedSubject>)> = [0, 1, 3]
            .into_iter()
            .map(|ordinal| (ordinal, Some(&*parsed[ordinal as usize])))
            .collect();
        let failing = [PrefetchSubject::unflipped(2, Some(&*parsed[2]))];
        assert!(matches!(
            loads_before_failure(&db, &loaded, &failing, None)[..],
            [Yes, Unknown(why), No] if why == ADDRESS_ORDER
        ));
        let posts = batch_prefetch(
            &db,
            &TaxdbRun::default(),
            std::iter::empty(),
            (0..4).map(|ordinal| {
                PrefetchSubject::unflipped(ordinal, Some(&*parsed[ordinal as usize]))
            }),
            "BLASTP",
            &stop_queries(0),
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(posts.text()).unwrap(),
            given.clone() + "Warning: [blastp] Error pre-fetching sequence data\n",
            "{name}"
        );
    }
}

/// The load of `pshare_t5` whose place to the failed lookup LOSAT does not know, where it would
/// give the run's warning of a short taxdb.btd: the warning is LOSAT's own and where it stands
/// decides nothing (`PrefetchTexts::has_texts`), so the prefetch is not refused.
#[test]
fn a_load_of_unknown_place_with_only_the_short_btds_warning_is_not_refused() {
    let cwd = empty_cwd("pfwown");
    let (db, parsed) = pfworder_db(&cwd, "pshare_t5", SeqType::Protein);
    let posts = batch_prefetch(
        &db,
        &TaxdbRun::default(),
        std::iter::empty(),
        [2u32, 0]
            .map(|ordinal| PrefetchSubject::unflipped(ordinal, Some(&*parsed[ordinal as usize]))),
        "BLASTP",
        &stop_queries(0),
    );
    let text = posts.unwrap_or_else(|error| panic!("{error:#}")).text();
    let warnings = text
        .split_inclusive(|&byte| byte == b'\n')
        .filter(|line| crate::seqdb::taxdb::is_short_btd_line(line))
        .count();
    assert_eq!(warnings, 1, "{}", String::from_utf8_lossy(&text));
}

/// Line NP item O4b2-10, review F6: of several lookups of a batch that throw on their ids, the first
/// in NCBI's map ends the loads (`pslot11_t5` with `gb|FFF00005.1|`, ordinal 7, key 5, made to throw
/// beside the text tag of key 50): keys 4 to 1 (ordinals 8 to 11) are loaded before it, keys 11 to 6
/// and `gb|FFF00090.1|` not.
#[test]
fn the_first_of_several_failing_lookups_ends_the_loads() {
    use LoadBeforeStop::{No, Yes};
    let cwd = empty_cwd("pfwmany");
    let (db, parsed) = pfworder_db(&cwd, "pslot11_t5", SeqType::Protein);
    let given = crate::seqdb::taxdb::tests::short_btd_line(
        &variant("offset_last_past_end"),
        99990,
        Some("blastp"),
    );
    let five = throwing(&parsed[7]);
    let failing = [
        PrefetchSubject::unflipped(12, Some(&*parsed[12])),
        PrefetchSubject::unflipped(7, Some(&five)),
    ];
    let ordinals: Vec<u32> = (0..12).filter(|&ordinal| ordinal != 7).collect();
    let loaded: Vec<(u32, Option<&crate::report::db_subject::ParsedSubject>)> = ordinals
        .iter()
        .map(|&ordinal| (ordinal, Some(&*parsed[ordinal as usize])))
        .collect();
    let want: Vec<LoadBeforeStop> = ordinals
        .iter()
        .map(|&ordinal| if ordinal >= 8 { Yes } else { No })
        .collect();
    assert_eq!(loads_before_failure(&db, &loaded, &failing, None), want);
    // In either order of the batch: the first lookup of 99990 gives the warning of the
    // short taxdb.btd.
    for reversed in [false, true] {
        let mut subjects: Vec<PrefetchSubject<'_>> = loaded
            .iter()
            .map(|&(ordinal, parsed)| PrefetchSubject::unflipped(ordinal, parsed))
            .chain(failing)
            .collect();
        if reversed {
            subjects.reverse();
        }
        let posts = batch_prefetch(
            &db,
            &TaxdbRun::default(),
            std::iter::empty(),
            subjects,
            "BLASTP",
            &stop_queries(0),
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(posts.text()).unwrap(),
            given.clone() + "Warning: [blastp] Error pre-fetching sequence data\n"
        );
    }
}

/// Line NP item O4b2-10, review F3 and F6: NCBI's `GetBioseqHandles` counts the distinct Seq-id
/// handles of every Seq-align id of a batch (`CSortedSeq_ids`) before it asks the scope for any, so a
/// subject that a query resolves (which the prefetch's loads skip) counts: 200 ids in one map, 201 in
/// pieces of 100 sorted otherwise (`MANY_IDS`), whose loads' places to a failed lookup LOSAT does not
/// know; nor where a Seq-align id has no handle that LOSAT knows (`UNNAMED_MAP`).
#[test]
fn the_map_of_a_batch_counts_every_seq_align_id_of_it() {
    use LoadBeforeStop::{No, Unknown};
    let cwd = empty_cwd("pfwmap");
    let search = SearchPath::new(&cwd, None, None);
    let list: Vec<String> = ["ldp", "ldu"]
        .iter()
        .map(|name| {
            root()
                .join("db_search/multidb")
                .join(name)
                .to_str()
                .unwrap()
                .to_owned()
        })
        .collect();
    let db = SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let stop = (0..db.num_seqs())
        .find_map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject)
                    if String::from_utf8_lossy(&subject.alignment_fasta())
                        .contains("NP_000002.1") =>
                {
                    Some((ordinal, subject))
                }
                _ => None,
            },
        )
        .expect("ref|NP_000002.1|");
    let throws = throwing(&stop.1);
    assert!(throws.prefetch_fails());
    let failing = PrefetchSubject::unflipped(stop.0, Some(&throws));
    // `gnl|BL_ORD_ID|3` and on: packed 3 and more, after the failing packed 2.
    let unparsed: Vec<PrefetchSubject<'_>> = (3..204)
        .map(|ordinal| PrefetchSubject::unflipped(ordinal, None))
        .collect();
    let batch = |subjects: &[PrefetchSubject<'_>]| {
        let mut all = subjects.to_vec();
        all.push(failing);
        batch_map(&db, &all)
    };
    assert_eq!(batch(&unparsed[..199]), None);
    assert_eq!(batch(&unparsed[..200]), Some(MANY_IDS));
    // One handle twice counts once.
    let mut twice = unparsed[..199].to_vec();
    twice.push(unparsed[0]);
    assert_eq!(batch(&twice), None);
    // The prefetch's loads of 199 of them: after the failure where the map is known; not known
    // where the batch has one more id, which its query resolves.
    let loaded: Vec<(u32, Option<&crate::report::db_subject::ParsedSubject>)> = unparsed[..199]
        .iter()
        .map(|subject| (subject.ordinal, None))
        .collect();
    assert!(
        loads_before_failure(&db, &loaded, &[failing], batch(&unparsed[..199]))
            .iter()
            .all(|before| *before == No)
    );
    for map in [batch(&unparsed[..200]), Some(UNNAMED_MAP)] {
        assert!(loads_before_failure(&db, &loaded, &[failing], map)
            .iter()
            .all(|before| *before == Unknown(map.unwrap())));
    }
    assert_eq!(
        map_unknown(&[(2, Some(vec![1])), (3, None)], 1),
        Some(UNNAMED_MAP)
    );
    assert_eq!(map_unknown(&[(2, Some(vec![1]))], 201), Some(MANY_IDS));
    assert_eq!(map_unknown(&[(2, Some(vec![1]))], 200), None);
}

/// Line DBID pfoff-9 with line NP item O4b2-10 (the merge of both): NCBI's `GetBioseqHandles`
/// counts every Seq-align id of a batch in its map before its scope resolves any, so a stopping
/// subject whose id a query of the batch's scope holds (`ParsedSubject::hidden_by_query`) is left
/// out of the prefetch's lookups and stops and still counts in the one map that orders the batch's
/// other loads and stops ([`prefetched_subjects`]): 199 other ids and it are 200 in one map, 200
/// and it are 201 in pieces (`MANY_IDS`). `pdbchain/pdbdual`'s dual record, whose Bioseq's build
/// throws (`ParsedSubject::bioseq_load_throws`), and a query that holds its Seq-align id.
#[test]
fn a_subject_that_a_query_hides_counts_in_the_map_of_its_batch() {
    let cwd = empty_cwd("pfwhide");
    let search = SearchPath::new(&cwd, None, None);
    let path = root().join("db_search/pdbchain/pdbdual");
    let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let (ordinal, parsed) = (0..db.num_seqs())
        .find_map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) if subject.bioseq_load_throws() => {
                    Some((ordinal, subject))
                }
                _ => None,
            },
        )
        .expect("the dual record");
    let stopping = PrefetchSubject::unflipped(ordinal, Some(&*parsed));
    assert!(stopping.stops());
    // A query read with -parse_deflines holds the dual record's Seq-align id.
    let held = || crate::seqid::relation::QueryIndex::of_shown([(0, parsed.alignment_id())]);
    let scope = held();
    assert!(parsed.hidden_by_query(|keys| scope.surely_finds(keys)));
    let hiding = PrefetchQueries::new(0, Some(0), &held);
    // `gnl|BL_ORD_ID|4` and on (sequences without parsed Seq-ids: their ordinal ids, packed 4 and
    // more; the map does not read them).
    let unparsed: Vec<PrefetchSubject<'_>> = (4..205)
        .map(|ordinal| PrefetchSubject::unflipped(ordinal, None))
        .collect();
    let batch = |others: usize, queries: &PrefetchQueries<'_>| {
        let mut all = unparsed[..others].to_vec();
        all.push(stopping);
        prefetched_subjects(&db, all, queries)
    };
    let (map, reached) = batch(199, &hiding);
    assert_eq!(map, None);
    assert_eq!(reached.len(), 199);
    assert!(!reached.iter().any(PrefetchSubject::stops));
    let (map, reached) = batch(200, &hiding);
    assert_eq!(map, Some(MANY_IDS));
    assert_eq!(reached.len(), 200);
    assert!(!reached.iter().any(PrefetchSubject::stops));
    // The map of the subjects reached alone would not count the hidden one.
    assert_eq!(batch_map(&db, &reached), None);
    // Without the query the stop is reached, in the same map.
    for others in [199, 200] {
        let (map, reached) = batch(others, &stop_queries(0));
        assert_eq!(map, batch_map(&db, &reached));
        assert_eq!(reached.len(), others + 1);
        assert!(reached.iter().any(PrefetchSubject::stops));
    }
}

/// Step 0 of line RG item X7-2a-2: NCBI's scope answers a Seq-align id that it finds as a query of
/// the batch before its BLAST database data loader is asked (`scope_impl.cpp:3288-3297`), so the
/// batch's prefetch neither looks such a subject up nor loads it, whatever its load would do
/// (`PrefetchQueries::finds`, by the batch's queries in the numbering of the found view), and its
/// id still counts in the batch's map ([`prefetched_subjects`]). The dual record of
/// `pdbchain/pdbdual`, whose Bioseq's build throws (it stops a batch that reaches it), noted as
/// found by query 1's scope (`FoundShown::note_generated`), in a scope that does not hide it.
#[test]
fn a_subject_that_the_batch_scope_finds_as_a_query_is_left_out_of_its_prefetch() {
    let cwd = empty_cwd("pfwfound");
    let search = SearchPath::new(&cwd, None, None);
    let path = root().join("db_search/pdbchain/pdbdual");
    let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let (ordinal, parsed) = (0..db.num_seqs())
        .find_map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) if subject.bioseq_load_throws() => {
                    Some((ordinal, subject))
                }
                _ => None,
            },
        )
        .expect("the dual record");
    let stopping = PrefetchSubject::unflipped(ordinal, Some(&*parsed));
    let mut seen = crate::report::query_bioseq::FoundShown::default();
    seen.note_generated((1, ordinal), None, true);
    let none = crate::seqid::relation::QueryIndex::default;
    let plain = PrefetchQueries::new(1, Some(1), &none);
    assert!(!plain.finds(ordinal));
    let empty = none();
    assert!(!parsed.hidden_by_query(|keys| empty.surely_finds(keys)));
    // The batch of the run's queries 1 and 2 finds it; the batch of query 0 does not.
    let finding = plain.finding(seen.numbered_from(0), 1..3);
    assert!(finding.finds(ordinal));
    assert!(!finding.finds(ordinal + 1));
    assert!(finding.hides(ordinal, None, &std::cell::OnceCell::new()));
    let other_batch = PrefetchQueries::new(0, Some(0), &none).finding(seen.numbered_from(0), 0..1);
    assert!(!other_batch.finds(ordinal));
    // In the call's numbering of a call from the run's query 1: its query 0.
    assert!(plain.finding(seen.numbered_from(1), 0..1).finds(ordinal));
    let unparsed: Vec<PrefetchSubject<'_>> = (4..205)
        .map(|ordinal| PrefetchSubject::unflipped(ordinal, None))
        .collect();
    let batch = |others: usize| {
        let mut all = unparsed[..others].to_vec();
        all.push(stopping);
        all
    };
    for others in [199, 200] {
        let (map, reached) = prefetched_subjects(&db, batch(others), &finding);
        assert_eq!(reached.len(), others);
        assert!(!reached.iter().any(|subject| subject.ordinal == ordinal));
        // Its id counts in the map: 200 ids are one map, 201 are in pieces.
        assert_eq!(map, (others == 200).then_some(MANY_IDS));
        assert!(!batch_stops(&db, batch(others), &finding));
        assert!(batch_stops(&db, batch(others), &other_batch));
    }
    // Review 1 of line RG item X7-2a-2, reviewer B2's N4 (updated for line RG item X7-2b): a find
    // by the `-parse_deflines` query's own id (`FoundShown::note` of the dual record's keys, which
    // query 1, `pdb|1AB1|A`, holds) or a weak find where NCBI's exact pair rule holds
    // (`gb|AAQ00001|` for query 2's `gb|AAQ00001.1|`) hides the subject as the generated find does.
    // Weak keys where NCBI's pair rule does not take the query (a name with a release for query 3's
    // without, or a different accession with that name) are not noted, so the prefetch reaches the
    // subject and stops.
    let believed = |text: &str| {
        crate::blastinput::fasta_reader::believed::BelievedIds::new(
            crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
                .unwrap()
                .into_iter()
                .flatten()
                .collect(),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    };
    let holders = [
        believed("gb|AAQ00009.1|"),
        believed("pdb|1AB1|A"),
        believed("gb|AAQ00001.1|"),
        believed("gb||NAMEA_HUMAN"),
        believed("pir||AB12"),
    ];
    let record = |h: usize| {
        holders
            .get(h)
            .map(|believed| crate::report::query_bioseq::QueryRecordRef {
                believed: Some(believed),
                local_id: "",
                title: b"q",
                length: 3,
                letters: &[],
                source: None,
            })
    };
    let mut own = crate::report::query_bioseq::FoundShown::default();
    let keys = parsed.reported_keys();
    assert_eq!(
        own.note(
            1,
            ordinal,
            (keys, parsed.alignment_id()),
            0..5,
            0..5,
            record,
            true
        ),
        Ok(())
    );
    let own_finding = plain.finding(own.numbered_from(0), 1..3);
    assert!(own_finding.finds(ordinal));
    assert!(!batch_stops(&db, batch(200), &own_finding));
    let weak_ok_id = believed("gb|AAQ00001|").ids.into_iter().next().unwrap();
    let weak_ok_keys = crate::seqid::relation::ReportedKeys::of(&weak_ok_id, None);
    let mut weak_ok = crate::report::query_bioseq::FoundShown::default();
    assert_eq!(
        weak_ok.note(
            1,
            ordinal,
            (&weak_ok_keys, &weak_ok_id),
            0..5,
            0..5,
            record,
            true
        ),
        Ok(())
    );
    let weak_ok_finding =
        PrefetchQueries::new(1, Some(1), &none).finding(weak_ok.numbered_from(0), 1..3);
    assert!(weak_ok_finding.finds(ordinal));
    assert!(!batch_stops(&db, batch(200), &weak_ok_finding));
    for weak in ["pir|AB12|", "sp|P0C000|NAMEA_HUMAN"] {
        let reported = believed(weak).ids.into_iter().next().unwrap();
        let keys = crate::seqid::relation::ReportedKeys::of(&reported, None);
        let mut weakly = crate::report::query_bioseq::FoundShown::default();
        assert!(weakly
            .note(1, ordinal, (&keys, &reported), 0..5, 0..5, record, true)
            .is_err());
        let weak_finding =
            PrefetchQueries::new(1, Some(1), &none).finding(weakly.numbered_from(0), 1..3);
        assert!(!weak_finding.finds(ordinal), "{weak}");
        assert!(batch_stops(&db, batch(200), &weak_finding), "{weak}");
    }
}

/// The database `pdbchain/pdbtagdual` (`gnl|BL_ORD_ID|x051`, a packed
/// text tag whose lookup throws on its id, and the dual record, whose Bioseq's build throws, Seq-align id
/// `pdb|1AB1|A`, unpacked): NCBI's prefetch looks the packed handles up first, so the failure ends its loads before
/// the dual record's lookup. The batch's prefetch fails and does not stop (`batch_stops`, the one answer of the
/// batch), whatever the order of its subjects; where LOSAT does not know NCBI's map (more than 200 Seq-align ids),
/// it stops, and is refused. The prefetch counts every subject in its map and reads them all (psiblast's traceback
/// hit lists too, `batch_prefetch`).
#[test]
fn a_failed_lookup_that_surely_comes_first_ends_the_prefetch_before_the_stop() {
    let cwd = empty_cwd("pfwtagdual");
    let search = SearchPath::new(&cwd, None, None);
    let path = root().join("db_search/pdbchain/pdbtagdual");
    let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let parsed: Vec<std::sync::Arc<crate::report::db_subject::ParsedSubject>> = (0..db.num_seqs())
        .map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) => subject,
                _ => panic!("{ordinal}: a sequence with parsed Seq-ids"),
            },
        )
        .collect();
    let find = |test: fn(&crate::report::db_subject::ParsedSubject) -> bool| {
        let ordinal = parsed.iter().position(|subject| test(subject)).unwrap();
        PrefetchSubject::unflipped(ordinal as u32, Some(&*parsed[ordinal]))
    };
    let tag = find(|subject| subject.prefetch_fails());
    let dual = find(|subject| subject.bioseq_load_throws());
    assert!(dual.stops());
    let queries = stop_queries(0);
    assert!(batch_stops(&db, [dual], &queries));
    assert!(!batch_stops(&db, [tag], &queries));
    assert!(!batch_stops(&db, [tag, dual], &queries));
    assert!(!batch_stops(&db, [dual, tag], &queries));
    // `gnl|BL_ORD_ID|5` and on (sequences without parsed Seq-ids, which the map counts).
    let unparsed: Vec<PrefetchSubject<'_>> = (5..205)
        .map(|ordinal| PrefetchSubject::unflipped(ordinal, None))
        .collect();
    let batch = |others: usize| {
        let mut all = vec![dual, tag];
        all.extend_from_slice(&unparsed[..others]);
        all
    };
    assert!(!batch_stops(&db, batch(198), &queries));
    assert!(batch_stops(&db, batch(199), &queries));
    // The prefetch of the whole batch (the dual record, the text tag and the unparsed sequences):
    // the warning of the failure, where NCBI's map of the 200 ids is known; with one more id, the
    // map is not known, and the batch stops and is refused.
    let run = TaxdbRun::default();
    let prefetch = |others: usize| {
        batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            batch(others),
            "BLASTP",
            &queries,
        )
    };
    assert_eq!(
        prefetch(198).unwrap().text(),
        b"Warning: [blastp] Error pre-fetching sequence data\n"
    );
    let refused = format!("{:#}", prefetch(199).unwrap_err());
    assert!(
        refused.contains("another of its subjects has an id whose lookup throws, which the prefetch catches and which ends its loads, and which may come before it"),
        "{refused}"
    );
}

/// Review of line DBID pf9b, M1 (`pdbchain/pdbdualx`: `first`, the dual record, whose Bioseq's build throws, and X,
/// whose Seq-align id `pdb|1AB1|A` the lookup gives the dual record for): a batch before whose load of the dual record
/// threw registered the id's handle with the dual record in NCBI's data loader (`x_GetOid` adds it before the build).
/// `x_GetOid` then gives X's load the dual record from `m_Ids` as its lookup would, whose build throws the same
/// exception: the prefetch's stop at X is sure, not refused as one that NCBI may not look up.
#[test]
fn a_registrant_that_is_the_sequence_the_lookup_gives_stops_the_prefetch_alike() {
    let cwd = empty_cwd("pfwdualx");
    let search = SearchPath::new(&cwd, None, None);
    let path = root().join("db_search/pdbchain/pdbdualx");
    let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let parsed: Vec<std::sync::Arc<crate::report::db_subject::ParsedSubject>> = (0..db.num_seqs())
        .map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) => subject,
                _ => panic!("{ordinal}: a sequence with parsed Seq-ids"),
            },
        )
        .collect();
    let find = |test: fn(&crate::report::db_subject::ParsedSubject) -> bool| {
        let ordinal = parsed.iter().position(|subject| test(subject)).unwrap();
        PrefetchSubject::unflipped(ordinal as u32, Some(&*parsed[ordinal]))
    };
    let dual = find(|subject| subject.bioseq_load_throws() && subject.found().is_none());
    let x = find(|subject| {
        matches!(
            subject.found(),
            Some(crate::report::db_subject::FoundInstead::Sequence(_))
        )
    });
    let x_parsed = x.parsed.unwrap();
    assert!(dual.stops() && x.stops());
    let run = TaxdbRun::default();
    run.note_loaded(0, || [dual]);
    assert_eq!(run.loaded(), [dual.ordinal]);
    assert_eq!(
        run.loads_before(crate::report::db_subject::FormatAnswers::FIRST, None)
            .registrants_of(x_parsed)
            .iter()
            .map(|sequence| sequence.ordinal())
            .collect::<Vec<_>>(),
        [dual.ordinal]
    );
    let unsure = stop_lookup_unsure(
        &db,
        &run.loads_before(crate::report::db_subject::FormatAnswers::FIRST, None),
        &[x],
        &[LoadBeforeStop::No],
        &stop_queries(1),
        x_parsed,
    )
    .unwrap();
    assert_eq!(unsure, None);
    // X itself, which the run never loaded, is not the sequence that the lookup gives.
    assert!(x_parsed.throws_alike_from(db.sequence(dual.ordinal)));
    assert!(!x_parsed.throws_alike_from(db.sequence(x.ordinal)));
}

/// Line NP item O4b2-10, review F4 and F6: NCBI posts its warning of a UTF8String header (803.10) once
/// per process (`ERR_POST_X_ONCE`), at the first load that reads one. A load that the prefetch may
/// make before a failed lookup or not at all is refused where it would be that load, not where a
/// load that NCBI surely makes reads one with a smaller key of a map that LOSAT knows (`ntagc_t5`:
/// `gb|FFF00010.1|` key 10 before the failing text tag, `gb|FFF00090.1|` key 90).
#[test]
fn a_load_that_may_not_be_made_is_refused_where_it_would_post_the_utf8_warning() {
    let cwd = empty_cwd("pfwutf8");
    let (db, parsed) = pfworder_db(&cwd, "ntagc_t5", SeqType::Nucleotide);
    db.note_scope_utf8();
    assert!(db.scope_utf8_loads());
    let utf8 = |ordinal: usize| {
        (*parsed[ordinal])
            .clone()
            .scope_utf8(Some(crate::seqdb::VolumeRecord::of_one_volume(
                ordinal as u32,
            )))
    };
    let (ten, ninety) = (utf8(0), utf8(2));
    let stop = (1, "gnl|BL_ORD_ID|x050".to_owned());
    let loaded = [(0, Some(&ten)), (2, Some(&ninety))];
    let check = |unknown: [Option<&'static str>; 2], map: Option<&'static str>| {
        unknown_utf8_load(&db, &stop, &loaded, &unknown, map, "BLASTN")
            .map_err(|refusal| refusal.to_string())
    };
    // The load of key 10 surely posts it first.
    assert!(check([None, Some(ADDRESS_ORDER)], None).is_ok());
    for (unknown, map, sequence) in [
        ([Some(ADDRESS_ORDER), None], None, 0),
        ([Some(ADDRESS_ORDER), Some(ADDRESS_ORDER)], None, 0),
        ([None, Some(MANY_IDS)], Some(MANY_IDS), 2),
    ] {
        let refusal = check(unknown, map).unwrap_err();
        assert!(
            refusal.contains(&format!(
                "database sequence {sequence}, which the prefetch may load before or not at all"
            )) && refusal.contains("reads by its lookup a header with a UTF8String"),
            "{refusal}"
        );
    }
    // Where the load that NCBI surely makes reads no such header, the other one posts the warning
    // where NCBI makes it; a load that reads none writes none.
    let plain = [(0, Some(&ten)), (2, Some(&*parsed[2]))];
    assert!(unknown_utf8_load(
        &db,
        &stop,
        &plain,
        &[Some(ADDRESS_ORDER), None],
        None,
        "BLASTN"
    )
    .is_err());
    assert!(unknown_utf8_load(
        &db,
        &stop,
        &plain,
        &[None, Some(ADDRESS_ORDER)],
        None,
        "BLASTN"
    )
    .is_ok());
}

/// `asks_first` (line DBID item pdbblank, review 10 S1): which load of unknown place may write a
/// text of the taxonomy database, by what the loads surely before it asked: the texts of opening
/// come at the run's first lookup, whichever volume's it is. The states are those of
/// tests/db_search/kb12i/make_pv9.py, whose rows `db.kb12i.blastp.pv9*` hold n0, o and o2.
#[test]
fn a_load_asks_first_what_no_load_before_it_asked() {
    use crate::report::query_warnings::ReadLoad;
    let run = TaxdbRun::default();
    // A load that looks a positive taxid up or not.
    let load = |looks_up: bool| ReadLoad {
        looks_up,
        scope_utf8: false,
        ..ReadLoad::of_scope_utf8(run.ledger())
    };
    let (nothing, taxid) = (load(false), load(true));
    for (state, load, before, want) in [
        ("a load without a taxid", &nothing, &[][..], false),
        ("nothing before", &taxid, &[], true),
        (
            "n0: the load before asks nothing",
            &taxid,
            &[&nothing],
            true,
        ),
        (
            "n: the database is open",
            &taxid,
            &[&nothing, &taxid],
            false,
        ),
        (
            "a load without a taxid after one with",
            &nothing,
            &[&taxid],
            false,
        ),
    ] {
        assert_eq!(asks_first(load, before), want, "{state}");
    }
}

/// NCBI's `CATCH_ALL` takes the `CEofException` of a record that ends before its read enters
/// the set's elements as a `CIOException` other than `eFlush`: no post, exit status 0 (RG-T5d
/// fix 1, probe le8); the `CSerialException` of a record cut inside is `Error: what()`, 255.
#[test]
fn a_header_record_cut_before_its_elements_ends_the_search_with_exit_status_0() {
    let path = std::path::Path::new("t.phr");
    let native = |record: &[u8]| {
        let error = crate::seqdb::header::decode_full(record, path).unwrap_err();
        let error = database_error(error, "BLASTP");
        let native = error.downcast_ref::<NativeError>().expect("NCBI's error");
        (native.exit, native.message.is_empty())
    };
    assert_eq!(native(&[0x30]), (0, true));
    assert_eq!(native(&[0x3f]), (0, true));
    assert_eq!(native(&[0x30, 0x80]), (255, false));
    assert_eq!(native(&[0x30, 0x80, 0x30, 0x80, 0xbf]), (255, false));
}

/// `map_unknown`: NCBI's map of a batch's Seq-id handles is unknown with more than 200 distinct
/// ids, and with any id whose handle LOSAT does not know, whatever the count (NCBI makes one
/// handle for each of its Seq-aligns; re-review of item O4b2-7, R2-H1).
#[test]
fn the_map_of_a_batch_with_an_unknown_handle_is_unknown() {
    let named = |n: u64| (n, Some(n.to_le_bytes().to_vec()));
    let keys: Vec<_> = (0..200).map(named).collect();
    assert_eq!(map_unknown(&keys, 200), None);
    let keys: Vec<_> = (0..201).map(named).collect();
    assert_eq!(map_unknown(&keys, 201), Some(MANY_IDS));
    let keys = [named(1), (u64::MAX, None)];
    assert_eq!(map_unknown(&keys, 1), Some(UNNAMED_MAP));
}

/// `FormatThrow::outfmt_keeps_scope` (BLAST XML alone, `ReportFormat::Xml`), `first_keeps_scope` and
/// `is_xml2`.
#[test]
fn only_blast_xml_keeps_its_scope_across_the_batches() {
    use crate::report::db_subject::FormatThrow as Throw;
    for (outfmt, keeps_scope, xml2) in [
        ("5", true, false),
        ("5 ", true, false),
        ("0", false, false),
        ("6", false, false),
        ("6 qseqid evalue", false, false),
        ("7", false, false),
        ("8", false, false),
        ("11", false, false),
        ("13", false, true),
        ("14", false, true),
        ("15", false, true),
        ("15 ", false, true),
        ("16", false, true),
        ("17", false, false),
        ("18", false, false),
        ("invalid", false, false),
    ] {
        assert_eq!(Throw::outfmt_keeps_scope(outfmt), keeps_scope, "{outfmt}");
        assert_eq!(Throw::first_keeps_scope(Some(outfmt)), keeps_scope);
        assert_eq!(Throw::is_xml2(outfmt), xml2, "{outfmt}");
    }
    assert!(!Throw::first_keeps_scope(None::<&str>));
}

/// XML2 and JSON written beside a run's first format share the run's taxonomy handle, its texts of
/// opening and its warning of a short taxdb.btd, each given once, and `calls_before`.
#[test]
fn xml2_beside_the_first_format_repeats_no_text_of_the_run() {
    let cwd = empty_cwd("sep_xml2_shared");
    // 1. Opening-texts taxdb (`bad_magic`): primary prefetch opens `lazy` once, so secondary
    //    `read_reported_taxonomy` gets empty `notes.open` (opening texts are not repeated).
    let db_open = db_search("tm_cache151", Some(&variant("bad_magic")), &cwd);
    let parsed_open = parsed_subjects(&db_open);
    let mut run_open = TaxdbRun::default();
    run_open.note_calls_before(true);
    let first_open = batch_prefetch(
        &db_open,
        &run_open,
        std::iter::empty(),
        [PrefetchSubject::unflipped(0, Some(&parsed_open[0]))],
        "BLASTP",
        &stop_queries(0),
    )
    .unwrap();
    assert!(!first_open.text().is_empty());
    let ordinals: Vec<u32> = (0..db_open.num_seqs()).collect();
    let reported: std::collections::BTreeSet<usize> = [0].into_iter().collect();
    let wrapped_open: Vec<_> = parsed_open.iter().map(Some).collect();
    let (_, _, _, notes_open) = read_reported_taxonomy(
        &db_open,
        &run_open,
        &ordinals,
        &reported,
        &wrapped_open,
        ("BLASTP", true),
    )
    .unwrap();
    assert!(notes_open.open.is_empty());
    assert!(run_open.unrecorded_calls());

    // 2. `offset_last_past_end`: the prefetch gives the warning, so `read_reported_taxonomy` does
    //    not.
    let db_nc = db_search("tm_cache151", Some(&variant("offset_last_past_end")), &cwd);
    let parsed_nc = parsed_subjects(&db_nc);
    let run_nc = TaxdbRun::default();
    let first_nc = batch_prefetch(
        &db_nc,
        &run_nc,
        std::iter::empty(),
        [PrefetchSubject::unflipped(0, Some(&parsed_nc[0]))],
        "BLASTP",
        &stop_queries(0),
    )
    .unwrap();
    assert!(!first_nc.text().is_empty());
    let wrapped_nc: Vec<_> = parsed_nc.iter().map(Some).collect();
    let (_, _, _, notes_nc) = read_reported_taxonomy(
        &db_nc,
        &run_nc,
        &[0, 1, 2],
        &[0usize].into_iter().collect(),
        &wrapped_nc,
        ("BLASTP", true),
    )
    .unwrap();
    assert!(notes_nc.open.is_empty());
}

#[test]
fn one_by_one_query_reads_stops_at_throw_and_collapses_joined_copies() {
    use crate::report::db_subject::{
        AfterThrow, FormatThrow, HitLoads, LoadsBefore, ParsedSubject, RunThrow,
    };
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::ParsedSeqId;

    let cwd = empty_cwd("one_by_one_query_reads");
    let throwing_db = db_search("t5/ppig1", None, &cwd);
    let headers = HeaderReader::new(&throwing_db, false);
    let ReportedHeader::Parsed(throwing) = read_header(&headers, 0, 0, "BLASTP").unwrap() else {
        panic!("t5/ppig1 sequence 0 must be a parsed subject");
    };
    let make_gi = |gi: i64| {
        ParsedSubject::new(DeflineSet::from(vec![BlastDefline {
            ids: vec![ParsedSeqId::Gi(gi)],
            ..BlastDefline::default()
        }]))
        .unwrap()
    };
    // Subjects: 0 = gi|1, 1 = gi|1 (adjacent copy of 0), 2 = throwing (t5/ppig1), 3 = gi|3.
    let subjects = [make_gi(1), make_gi(1), (*throwing).clone(), make_gi(3)];
    let parsed = |rank: usize| Some(&subjects[rank]);

    // Query 0 hits [0, 1, 2(throws), 3]; Query 1 hits [3], so run-wide `loads.reached(3)` is
    // true even though Query 0 stopped at rank 2 under `AfterThrow::EndsReport`.
    let loads = HitLoads::of(
        LoadsBefore::default(),
        FormatThrow::Writes(RunThrow::every_row(AfterThrow::EndsReport)),
        [
            (true, vec![Some(0), Some(1), Some(2), Some(3)]),
            (true, vec![Some(3)]),
        ],
        parsed,
        |_, _| 1,
    );
    assert!(loads.reached(3));
    assert!(loads.thrown(2).is_some());

    // XML2/JSON (`joins_copies = true`, `ends_on_throw = true`): collapses adjacent copy 1 and
    // stops at throwing rank 2 without a phantom read of rank 3.
    assert_eq!(
        one_by_one_query_reads([0, 1, 2, 3], parsed, loads.merged(), true, true),
        vec![0, 2]
    );
    // BLAST XML (`joins_copies = true`, `ends_on_throw = false`): collapses adjacent copy 1 and
    // continues to rank 3.
    assert_eq!(
        one_by_one_query_reads([0, 1, 2, 3], parsed, loads.merged(), true, false),
        vec![0, 2, 3]
    );
    // Tabular (`joins_copies = false`, `ends_on_throw = false`): reads every reached entry.
    assert_eq!(
        one_by_one_query_reads([0, 1, 2, 3], parsed, loads.merged(), false, false),
        vec![0, 1, 2, 3]
    );
}

// A program that shows every hit as its own sequence: two sequences with the same definition lines
// and other letters (records 0 and 1) are two `Hit`s, each read; the copies of record 1, one
// `Hit`, are read once, as the copy of the lowest ordinal id, wherever it stands in the hit list.
#[test]
fn copy_reads_read_each_own_record_once_as_its_first_copy() {
    use crate::report::db_subject::{HitLoads, ParsedSubject};
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::ParsedSeqId;

    let subjects = [0, 1, 1, 1].map(|record| {
        let set = DeflineSet::from(vec![BlastDefline {
            ids: vec![ParsedSeqId::Gi(1)],
            ..BlastDefline::default()
        }]);
        ParsedSubject::new(set).unwrap().into_own(record)
    });
    let reads = |ranks: &[usize], copies: CopyReads| {
        let reads = copies.report_reads(ranks.iter().copied(), |rank| subjects.get(rank));
        Vec::from_iter(reads.into_iter().map(|(_, read)| read))
    };
    assert_eq!(reads(&[0, 1], CopyReads::AtHit), [0, 1]);
    assert_eq!(reads(&[3, 1, 2, 0], CopyReads::AtHit), [1, 0]);
    assert_eq!(reads(&[3, 0, 2], CopyReads::AtHit), [3, 0, 2]);
    assert_eq!(reads(&[3, 1, 2, 0], CopyReads::Each), [3, 1, 2, 0]);
    // BLASTN's XML and JSON read a `Hit` at its first subject in the hit list.
    let loads = HitLoads::default();
    let at_first = one_by_one_query_reads(
        [3, 1, 2],
        |rank| subjects.get(rank),
        loads.merged(),
        true,
        false,
    );
    assert_eq!(at_first, [3]);
    // A copy is loaded where another query's hit, or another hit of the query, is named by it.
    let loaded = |queries: &[&[usize]]| {
        let queries = queries.iter().map(|ranks| ranks.iter().copied());
        Vec::from_iter(named_hit_subjects(
            queries,
            |rank| subjects.get(rank),
            CopyReads::AtHit,
        ))
    };
    assert_eq!(loaded(&[&[3, 1, 0], &[2, 1]]), [0, 1]);
    assert_eq!(loaded(&[&[1, 2], &[3]]), [1, 3]);
    assert_eq!(loaded(&[&[1, 0, 2]]), [0, 1, 2]);
    assert!(!is_later_copy(1, Some(&subjects[1])) && is_later_copy(2, Some(&subjects[2])));
    assert!(!is_later_copy(2, None));
    // How the first format reads the copies, by its number and, for a table, its fields; a table's
    // read comes at the first of the hit's rows, the other reports ask for it by the copy read.
    use crate::blastinput::app::ReportFormat;
    use crate::report::archive::options::RequestKind;
    use crate::report::tabular::TabularSpec;
    let report_reads = |outfmt: &str| {
        let choice = crate::blastinput::app::parse_formatting_string(outfmt).unwrap();
        let format = ReportFormat::from_number(choice.number).unwrap();
        let fields = TabularSpec::of_app(format, &choice, RequestKind::Blastx);
        CopyReads::of_format(Some(format), fields.as_ref(), true)
            .report_reads([3, 1, 2, 0], |rank| Some(&subjects[rank]))
    };
    for hits in ["0", "3", "5", "8", "12", "15", "18"] {
        assert_eq!(report_reads(hits), [(1, 1), (0, 0)], "{hits}");
    }
    for table in ["6", "7", "10", "20", "6 nident", "7 sseqid stitle"] {
        assert_eq!(report_reads(table), [(3, 1), (0, 0)], "{table}");
    }
    for table in [
        "6 staxid",
        "7 staxids",
        "10 ssciname",
        "20 sseqid sskingdoms",
    ] {
        let each = [(3, 3), (1, 1), (2, 2), (0, 0)];
        assert_eq!(report_reads(table), each, "{table}");
    }
}

// Three copies of one record, `lcl|Subject_1` without a title, of which the second has a taxid: a table
// that prints the word of the title that is made with the organism's name reads that copy at its own
// row, in the prefetch too. Every other report reads the first copy alone, as the table does where no
// printed id holds the word. Of a protein database the word hangs on the taxid only where the title
// ends in ']'.
#[test]
fn a_copy_whose_printed_id_hangs_on_its_taxid_is_read_at_its_own_row() {
    use crate::blastinput::app::ReportFormat;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::ParsedSubject;
    use crate::report::tabular::TabularSpec;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    let copies = |title: Option<&str>| {
        [None, Some(9606), None].map(|taxid| {
            let local = ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec()));
            let set = DeflineSet::from(vec![BlastDefline {
                title: title.map(|title| title.as_bytes().to_vec()),
                ids: vec![local],
                taxid,
                ..BlastDefline::default()
            }]);
            ParsedSubject::new(set).unwrap().into_own(0)
        })
    };
    let reads = |subjects: &[ParsedSubject; 3], outfmt: &str, protein: bool| {
        let choice = crate::blastinput::app::parse_formatting_string(outfmt).unwrap();
        let format = ReportFormat::from_number(choice.number).unwrap();
        let fields = TabularSpec::of_app(format, &choice, RequestKind::Blastx);
        let copies = CopyReads::of_format(Some(format), fields.as_ref(), protein);
        let parsed = |rank: usize| subjects.get(rank);
        let prefetched = named_hit_subjects([[0, 1, 2]], parsed, copies);
        let reads = copies.report_reads([0, 1, 2], parsed);
        let of_reads = reads.iter().map(|&(_, read)| read);
        assert!(of_reads.eq(prefetched), "{outfmt}");
        reads
    };
    let (each, first) = (vec![(0, 0), (1, 1), (2, 2)], vec![(0, 0)]);
    let untitled = copies(None);
    for table in ["6", "7 sacc", "10 sallseqid evalue", "20 saccver"] {
        assert_eq!(reads(&untitled, table, false), each, "{table}");
        assert_eq!(reads(&untitled, table, true), first, "{table}");
    }
    for other in ["6 evalue", "6 stitle salltitles", "0", "5", "15"] {
        assert_eq!(reads(&untitled, other, false), first, "{other}");
    }
    let bracket = copies(Some("alpha, partial [Homo sapiens]"));
    assert_eq!(reads(&bracket, "6", true), each);
    assert_eq!(reads(&bracket, "6", false), first);
    let titled = copies(Some("alpha"));
    assert_eq!(reads(&titled, "6", false), first);
    assert_eq!(reads(&titled, "6", true), first);
}

// Review 4 of line RG-KB item 9b-2, R4-N2 and KB-9b2-r18-2: the check of a batch's prefetch loads
// among the posts of their titles (`TaxdbRun::title_loads_write_texts`) asks the lookups of the
// run as that batch's prefetch began, not its loads' own.
#[test]
fn a_batchs_check_asks_the_lookups_before_its_own_prefetch() {
    // tc_tax_p: the subjects of tc, each with taxid 9606.
    let cwd = empty_cwd("title-load-record");
    let db = db_search("tchar/tc_tax_p", Some(&variant("bad_magic")), &cwd);
    let run = TaxdbRun::default();
    // A mapping that is not null: no fault, taxids that LOSAT cannot read included.
    assert!(!run.prefetch_texts(&db).maps_null);
    assert!(!run.load_faults(&db, None));
    let writes = |at: SlotsAt| run.title_loads_write_texts(&db, at, [0, 1]);
    assert!(writes(SlotsAt::Now));
    // Batch 1's prefetch begins, then its loads look a taxid up (`TaxdbRun::load`'s record), and
    // batch 2's prefetch begins. A number noted again keeps its first record.
    run.note_prefetch(&db, 1);
    run.lookups.lock().unwrap().looked_up = true;
    run.note_prefetch(&db, 2);
    run.note_prefetch(&db, 1);
    // The texts of opening are written from then on.
    for at in [SlotsAt::Now, SlotsAt::BeforePrefetchOf(2)] {
        assert!(run.looked_up(at) && !writes(at), "{at:?}");
    }
    // Batch 1's own check sees the record as its prefetch began (BLASTP asks every batch's check
    // after the last prefetch); a check of a batch whose prefetch the run did not note, or one that
    // names no batch, sees no lookup.
    for at in [
        SlotsAt::BeforePrefetchOf(1),
        SlotsAt::BeforePrefetchOf(3),
        SlotsAt::AfterPrefetch,
    ] {
        assert!(!run.looked_up(at) && writes(at), "{at:?}");
    }
    // A short taxdb.btd has no text of NCBI's: nothing to place, and nothing is noted.
    let db = db_search(
        "tchar/tc_tax_p",
        Some(&variant("offset_last_past_end")),
        &cwd,
    );
    let run = TaxdbRun::default();
    assert!(!run.title_loads_write_texts(&db, SlotsAt::Now, [0, 1]));
    run.note_prefetch(&db, 1);
    assert!(run.lookups.lock().unwrap().before_prefetch.is_empty());
}

// The merge of dev d43d28c439 (line DBID item pcnc) into line RG-KB item 9b-2: the check of a
// batch's prefetch loads among the posts of their titles (`TaxdbRun::title_loads_write_texts`)
// asks the one rule of a fault where `taxdb.btd` is mapped as a null pointer
// (`TaxdbRun::load_faults`): a lookup faults only where it reads a record, so a load of a taxid
// whose record is empty writes nothing there.
#[test]
fn a_prefetch_load_on_an_empty_btd_faults_only_where_its_lookup_reads_a_record() {
    // tc_tax_p: the subjects of tc, each with taxid 9606.
    let cwd = empty_cwd("title-load-faults");
    // `btd_empty`: the record of 9606 has a positive size in a `taxdb.btd` of no byte (a read).
    let db = db_search("tchar/tc_tax_p", Some(&variant("btd_empty")), &cwd);
    let run = TaxdbRun::default();
    assert!(run.prefetch_texts(&db).maps_null);
    assert!(run.load_faults(&db, Some(&[9606])));
    // Taxids that LOSAT cannot read are taken to fault with a null mapping.
    assert!(run.load_faults(&db, None));
    // After a batch whose load looked a taxid up (the run's record), a later batch's load faults
    // again: the fault keeps no state.
    run.lookups.lock().unwrap().looked_up = true;
    assert!(run.title_loads_write_texts(&db, SlotsAt::Now, [1]));
    // `taxdb.bti` of `offsets_equal`, whose record of 9606 is empty (no read), with a
    // `taxdb.btd` of no byte: after a batch whose load opened the database, a later batch's load
    // of 9606 writes nothing.
    let dir = TempDir::unique("title-load-faults-taxdb");
    std::fs::copy(
        variant("offsets_equal").join("taxdb.bti"),
        dir.join("taxdb.bti"),
    )
    .unwrap();
    std::fs::write(dir.join("taxdb.btd"), b"").unwrap();
    let db = db_search("tchar/tc_tax_p", Some(&dir), &cwd);
    let run = TaxdbRun::default();
    assert!(run.prefetch_texts(&db).maps_null);
    assert!(!run.load_faults(&db, Some(&[9606])));
    run.lookups.lock().unwrap().looked_up = true;
    assert!(!run.title_loads_write_texts(&db, SlotsAt::Now, [1]));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
// `ParsedSubject::hidden_by_query`)
/// Line RG item X7-2a-2, step 0: a subject that the scope of its report's batch finds as a query
/// (`found`) is not read: no lookup, no blob, so no entry and no text, and the texts of opening a
/// damaged taxonomy database (`bad_magic`) wait for the first read that loads a blob. Its row is
/// the found query's, which looks no taxid up, so rows that look up every taxid or each taxid
/// open nothing either (review 1 of line RG item X7-2a-2, B1 and reviewer B's N4).
#[test]
fn a_subject_found_as_a_query_reads_nothing_and_opens_no_taxdb() {
    let cwd = TempDir::unique("x72a2-found");
    let bad_magic = root().join("seqdb/taxdb/bad_magic");
    let search = SearchPath::new(&cwd, Some(bad_magic.as_os_str()), None);
    let list: Vec<String> = ["ldb", "ldp"]
        .iter()
        .map(|name| {
            root()
                .join("db_search/multidb")
                .join(name)
                .to_str()
                .unwrap()
                .to_owned()
        })
        .collect();
    let db = SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap();
    for rows in [RowLookups::None, RowLookups::Every, RowLookups::Taxids] {
        let run = TaxdbRun::default();
        let read = |found: &dyn Fn(u32) -> bool| {
            subject_read_texts(&db, &run, [(1, 1, None)], (rows, found), "BLASTP").unwrap()
        };
        assert!(read(&|_| true).is_empty(), "{rows:?}");
        let reads = read(&nothing_found);
        let text = String::from_utf8_lossy(&reads[0].text).into_owned();
        assert!(text.contains("wrong magic number"), "{rows:?}: {text}");
    }
}

#[test]
fn a_holders_load_writes_the_subjects_texts_where_both_look_a_taxid_up_or_neither() {
    // Line DBID item pcnc: the texts of NCBI's load of a holder in the subject's place
    // (`PrefetchLookups::apart`), each load by the taxids that its volume looks up. `bad_magic`
    // writes a text of opening at the run's first lookup, which moves where only one of the two
    // loads looks a taxid up; the warning of a short taxdb.btd (`offset_last_past_end`, taxid
    // 99990) is LOSAT's and sets no two loads apart.
    let cwd = empty_cwd("holder_texts");
    for (taxdb, opens) in [("bad_magic", true), ("offset_last_past_end", false)] {
        let db = db_search("ids/pdup_ab", Some(&variant(taxdb)), &cwd);
        let texts = LookupTexts::of(&db);
        assert!(texts.open == opens && !texts.unknown, "{taxdb}");
        let run = TaxdbRun::default();
        for lookups in [PrefetchLookups::unknown(&run), PrefetchLookups::now(&run)] {
            let apart = |own: &[i32], other: &[i32]| lookups.apart(&db, texts, own, other);
            assert!(!apart(&[99990], &[99990]), "{taxdb}");
            assert!(!apart(&[99990], &[7]), "{taxdb}");
            assert!(!apart(&[], &[]), "{taxdb}");
            assert_eq!(apart(&[99990], &[]), opens, "{taxdb}");
            assert_eq!(apart(&[], &[7]), opens, "{taxdb}");
        }
    }
}

#[test]
fn the_shared_check_takes_a_holder_of_the_subjects_volume_with_its_taxids() {
    // Line DBID item pcnc (RG-D bp-taxgate's rows `db.o4b2_10.bp.pshare.6qe` and `.6qe.b1`):
    // `pshare_t5` is one volume, every sequence with taxid 99990, whose lookup writes the text of
    // opening `bad_magic` where it is the run's first; `lcl|555` is the id of its first sequence
    // and a line of its second. NCBI's prefetch loads one for the other's Seq-align id, whose
    // lookups in that volume write what the subject's own load writes.
    use crate::report::db_subject::{HitLoad, LoadsBefore, ScopeWalk};
    let cwd = empty_cwd("holder_volume");
    let db = db_search("ids/pshare_t5", Some(&variant("bad_magic")), &cwd);
    let headers = HeaderReader::new(&db, false);
    let parsed: Vec<_> = [0, 1]
        .map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) => (ordinal, subject),
                _ => panic!("pshare_t5 {ordinal}: a sequence with parsed Seq-ids"),
            },
        )
        .into();
    let loads = ScopeWalk::new(LoadsBefore::none(), Some(false)).bulk(
        parsed
            .iter()
            .map(|(ordinal, subject)| (*ordinal as usize, &**subject)),
    );
    let shown: Vec<_> = parsed
        .iter()
        .filter(|(ordinal, _)| matches!(loads[&(*ordinal as usize)], HitLoad::Shown(_)))
        .collect();
    assert_eq!(shown.len(), 1, "{loads:?}");
    let (ordinal, subject) = shown[0];
    let load = loads[&(*ordinal as usize)];
    let HitLoad::Shown(holder) = load else {
        unreachable!()
    };
    let holder = holder.holder().expect("pshare_t5: the holder");
    let held = defline_set_taxids(&db.defline_set(holder.ordinal()).unwrap());
    assert!(!held.is_empty() && !subject.volume_taxids().is_empty());
    // Each looks a taxid up: the check takes it, after any lookups or none.
    let run = TaxdbRun::default();
    for lookups in [PrefetchLookups::unknown(&run), PrefetchLookups::now(&run)] {
        check_prefetched_parsed(&db, subject, load, (*ordinal, lookups), false, "BLASTP")
            .unwrap_or_else(|error| panic!("pshare_t5 {ordinal}: {error:#}"));
    }
}

#[test]
fn the_shared_check_compares_the_holder_with_the_blob_that_losat_loads() {
    // Review 1 of RG-D bp-taxgate, H1: LOSAT's prefetch loads the blob that the subject's lookup
    // gives (`prefetch_load`), which can be a third sequence in another volume. `prd_tu` is
    // `prd_tu2y` (Y `gi|777|gb|YYY00001.1|`, taxid 99990, whose lookup writes the text of opening
    // `bad_magic`) before `prd_ua` (A, without a taxid: `lcl|777` before `gi|777`, whose lookup
    // gives Y).
    use crate::report::db_subject::FoundInstead;
    let last = 99990;
    let cwd = empty_cwd("third_holder");
    let db = db_search("ids/prd_tu", Some(&variant("bad_magic")), &cwd);
    let texts = LookupTexts::of(&db);
    assert!(texts.open);
    let run = TaxdbRun::default();
    let headers = HeaderReader::new(&db, false);
    let found: Vec<_> = (0..db.num_oids())
        .filter_map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").ok()? {
                ReportedHeader::Parsed(subject) => match subject.found() {
                    Some(FoundInstead::Sequence(other)) => {
                        Some((ordinal, other.ordinal(), subject))
                    }
                    _ => None,
                },
                _ => None,
            },
        )
        .collect();
    let (a, y, subject) = found
        .iter()
        .find(|(a, y, _)| db.volume_index(*a).ok() != db.volume_index(*y).ok())
        .unwrap_or_else(|| panic!("prd_tu: a subject whose lookup gives another volume's Y"));
    let (blob, own) = prefetch_load(&db, *a, subject, "BLASTP")
        .unwrap()
        .expect("prd_tu: LOSAT's prefetch loads Y for A");
    assert_eq!(blob, *y);
    assert!(own.contains(&last), "{own:?}");
    // A holder of A's volume that looks up what A's own record does: the same texts as A's own
    // load, not as Y's, which looks a taxid up.
    let held = subject.volume_taxids();
    assert!(held.is_empty(), "{held:?}");
    for lookups in [PrefetchLookups::unknown(&run), PrefetchLookups::now(&run)] {
        assert!(!lookups.apart(&db, texts, &held, &held));
        assert!(lookups.apart(&db, texts, &own, &held));
    }
}

#[test]
fn the_holder_writer_asks_the_shared_checks_question_of_losats_load() {
    // Line DBID item pcnc, review of session 5, F1 (probe `R/ad50/pcnc/rv/probe`, `-db "pa pb
    // pc"` at BATCH_SIZE=1 without a taxonomy database: NCBI BLAST+ 2.17.0 writes the holder's
    // record, rc 0): LOSAT's prefetch loads Y for A (`prd_tu`), in another volume than a holder
    // that NCBI loads in A's place. No text where no taxonomy database is found or where it
    // writes none of NCBI's (`good`, `offset_last_past_end`), for lookups that LOSAT does not know
    // (BLASTP's) and those of a named batch or none (BLASTN's); the text of opening `bad_magic` at
    // the lookup of Y's taxid differs.
    use crate::report::db_subject::FoundInstead;
    let cwd = empty_cwd("holder_writer_load");
    for (taxdb, differs) in [
        (None, false),
        (Some(variant("good")), false),
        (Some(variant("offset_last_past_end")), false),
        (Some(variant("bad_magic")), true),
    ] {
        let db = db_search("ids/prd_tu", taxdb.as_deref(), &cwd);
        let texts = LookupTexts::of(&db);
        let run = TaxdbRun::default();
        let headers = HeaderReader::new(&db, false);
        let (a, y, subject) = (0..db.num_oids())
            .find_map(
                |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").ok()? {
                    ReportedHeader::Parsed(subject) => match subject.found() {
                        Some(FoundInstead::Sequence(other))
                            if db.volume_index(ordinal).ok()
                                != db.volume_index(other.ordinal()).ok() =>
                        {
                            Some((ordinal, other.ordinal(), subject))
                        }
                        _ => None,
                    },
                    _ => None,
                },
            )
            .expect("prd_tu: a subject whose lookup gives another volume's Y");
        if taxdb.is_some() {
            let (blob, _) = prefetch_load(&db, a, &subject, "BLASTP").unwrap().unwrap();
            assert_eq!(blob, y);
        }
        let held = db.defline_set(a).unwrap();
        let after = |batch| PrefetchLookups::after_prefetch(&run).of_batch(batch);
        for lookups in [PrefetchLookups::unknown(&run), after(Some(0)), after(None)] {
            let answer = lookups
                .load_differs(&db, texts, (a, &*subject), &held, "BLASTP")
                .unwrap();
            assert_eq!(answer, differs, "{taxdb:?}");
        }
    }
}

#[test]
fn a_subject_that_losats_prefetch_refuses_is_compared_by_its_own_taxids() {
    // Line DBID item pcnc, review 2, N3: where LOSAT's prefetch refuses the subject
    // (`prefetch_load` None: a copy whose taxonomy texts the reads tell apart), `load_differs`
    // asks the subject's own taxids (`pshare_t5`: every sequence with 99990). With `bad_magic` the
    // text of opening moves where only one of the two loads looks a taxid up.
    use crate::report::db_subject::{CopyApart, FoundInstead};
    let cwd = empty_cwd("refused_load");
    let db = db_search("ids/pshare_t5", Some(&variant("bad_magic")), &cwd);
    let texts = LookupTexts::of(&db);
    let headers = HeaderReader::new(&db, false);
    let ReportedHeader::Parsed(own) = read_header(&headers, 0, 0, "BLASTP").unwrap() else {
        panic!("pshare_t5 0: a sequence with parsed Seq-ids");
    };
    let refused = crate::report::db_subject::ParsedSubject::clone(&own).found_instead(Some(
        FoundInstead::CopyApart(
            crate::seqdb::DbSequence::of_unrestricted(1),
            CopyApart::TaxonomyTexts,
        ),
    ));
    assert_eq!(prefetch_load(&db, 0, &refused, "BLASTP").unwrap(), None);
    let held = db.defline_set(1).unwrap();
    assert_eq!(defline_set_taxids(&held), [99990]);
    let mut bare = held.clone();
    bare.deflines.iter_mut().for_each(|line| line.taxid = None);
    let run = TaxdbRun::default();
    let lookups = PrefetchLookups::unknown(&run);
    for (set, differs) in [(&held, false), (&bare, true)] {
        let answer = lookups.load_differs(&db, texts, (0, &refused), set, "BLASTP");
        assert_eq!(answer.unwrap(), differs);
    }
}

#[cfg(unix)]
#[test]
fn a_copy_in_the_same_volume_is_the_same_with_a_taxdb_that_does_not_open() {
    // The same record in another volume may write other texts of a taxonomy database that LOSAT
    // cannot open (`LookupTexts::unknown`), in the same volume never: its lookups are the same.
    use crate::report::db_subject::CopyApart;
    let cwd = empty_cwd("copy_volume");
    let dir = TempDir::unique("copy_volume_taxdb");
    std::fs::copy(variant("good").join("taxdb.bti"), dir.join("taxdb.bti")).unwrap();
    // A file that is there and does not open.
    std::fs::write(dir.join("taxdb.btd"), b"").unwrap();
    let closed = std::os::unix::fs::PermissionsExt::from_mode(0o000);
    std::fs::set_permissions(dir.join("taxdb.btd"), closed).unwrap();
    if std::fs::File::open(dir.join("taxdb.btd")).is_ok() {
        // A user that reads every file (root): nothing fails to open.
        return;
    }
    // Two volumes of the same records, all with taxid 99990.
    let db = db_search("ids/pdup_no", Some(&dir), &cwd);
    assert!(LookupTexts::of(&db).unknown);
    let subject = &parsed_subjects(&db)[0];
    assert!(!subject.volume_taxids().is_empty());
    let other = (1..db.num_seqs())
        .find(|&other| db.volume_index(other).unwrap() != db.volume_index(0).unwrap())
        .expect("pdup_no: two volumes");
    let headers = HeaderReader::new(&db, false);
    let apart = RecordCopy::Apart(CopyApart::TaxonomyTexts);
    assert_eq!(headers.copy_of(subject, 0, other), apart);
    assert_eq!(headers.copy_of(subject, 0, 0), RecordCopy::Same);
}

#[test]
fn the_holder_writer_takes_a_prefetch_that_loads_nothing_as_no_lookup() {
    // Line DBID item pcnc, review of session 5, F2: where LOSAT's prefetch reads nothing for the
    // subject (`Prefetched::Nothing`), `prefetch_load`'s `(ordinal, [])` is its load, not the
    // subject's own taxids: a holder with a taxid writes the text of opening `bad_magic` that
    // LOSAT's prefetch does not (`pshare_t5`: every sequence with 99990).
    use crate::report::db_subject::FoundInstead;
    let cwd = empty_cwd("holder_writer_nothing");
    let db = db_search("ids/pshare_t5", Some(&variant("bad_magic")), &cwd);
    let texts = LookupTexts::of(&db);
    let headers = HeaderReader::new(&db, false);
    let subject = |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
        ReportedHeader::Parsed(subject) => subject,
        _ => panic!("pshare_t5 {ordinal}: a sequence with parsed Seq-ids"),
    };
    let own = subject(0);
    let held = db.defline_set(1).unwrap();
    assert_eq!(defline_set_taxids(&held), [99990]);
    let run = TaxdbRun::default();
    let lookups = PrefetchLookups::unknown(&run);
    // Its own load looks a taxid up as the holder's does.
    assert!(!lookups
        .load_differs(&db, texts, (0, &*own), &held, "BLASTP")
        .unwrap());
    let nothing = crate::report::db_subject::ParsedSubject::clone(&own)
        .found_instead(Some(FoundInstead::Nothing));
    assert_eq!(
        prefetch_load(&db, 0, &nothing, "BLASTP").unwrap(),
        Some((0, Vec::new()))
    );
    assert!(lookups
        .load_differs(&db, texts, (0, &nothing), &held, "BLASTP")
        .unwrap());
}

#[test]
fn the_holder_writer_writes_a_holder_of_another_volume_than_losats_load_without_a_taxdb() {
    // Line DBID item pcnc, review 2, S1: F1 through `ShownHolders::shown` (rows
    // `db.hr2.bp.f1.*`, `tests/db_search/pcnc`). X (ordinal 2, `pc`) has the Seq-align id
    // gi|9001, whose lookup gives Y (ordinal 0, `pa`): LOSAT's prefetch loads Y's blob. NCBI's
    // places give H (ordinal 1, `pb`, whose line 1 holds gi|9001), in another volume. No
    // taxonomy database is found, so no load writes a text, and NCBI BLAST+ 2.17.0 writes H's
    // record. The writer before review 1 refused it: a load of another sequence than the subject,
    // in another volume than the holder's.
    use crate::report::db_subject::HitLoads;
    let cwd = empty_cwd("holder_writer_f1");
    let search = SearchPath::new(&cwd, None, None);
    let list: Vec<String> = ["pa", "pb", "pc"]
        .iter()
        .map(|name| {
            root()
                .join("db_search/pcnc")
                .join(name)
                .to_str()
                .unwrap()
                .to_owned()
        })
        .collect();
    let db = SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap();
    assert!(!db.taxdb_found());
    let headers = HeaderReader::new(&db, false);
    let ReportedHeader::Parsed(subject) = read_header(&headers, 2, 0, "BLASTP").unwrap() else {
        panic!("pcnc: X with parsed Seq-ids");
    };
    let (blob, _) = prefetch_load(&db, 2, &subject, "BLASTP")
        .unwrap()
        .expect("pcnc: LOSAT's prefetch loads a blob for X");
    assert_ne!(blob, 2);
    assert_ne!(db.volume_index(blob).ok(), db.volume_index(1).ok());
    let loads = HitLoads::writing_holder(0, crate::seqdb::DbSequence::of_unrestricted(1), 1);
    let run = TaxdbRun::default();
    for lookups in [
        PrefetchLookups::unknown(&run),
        PrefetchLookups::after_prefetch(&run),
    ] {
        let holders = ShownHolders::new(
            &db,
            (crate::blastinput::app::Program::Blastp, None),
            "BLASTP",
            lookups,
        );
        let shown = holders
            .shown(
                loads.merged(),
                0,
                (2, &*subject),
                (HolderTables::default(), Default::default()),
                Default::default(),
            )
            .unwrap();
        assert_eq!(shown.map(|bioseq| bioseq.ordinal()), Some(1));
    }
}

#[test]
fn a_holder_whose_lookup_faults_on_an_empty_btd_differs() {
    // Line DBID item pcnc, review 2, N1 (D-22): an empty `taxdb.btd` (`btd_empty`, mapped as a
    // null pointer). NCBI's load of a holder that looks up 9606 (a record of 37 bytes) faults
    // wherever LOSAT's load of the subject does not look it up; holders of taxids outside the
    // index (777, 100000) find nothing, and NCBI answers.
    let cwd = empty_cwd("holder_faults");
    let db = db_search("ids/pdup_ab", Some(&variant("btd_empty")), &cwd);
    let run = TaxdbRun::default();
    let texts = LookupTexts::of(&db);
    assert!(!texts.unknown && run.prefetch_texts(&db).maps_null);
    assert!(!texts.differ(&[777], &[9606]));
    for lookups in [PrefetchLookups::unknown(&run), PrefetchLookups::now(&run)] {
        assert!(lookups.apart(&db, texts, &[777], &[9606]));
        assert!(lookups.apart(&db, texts, &[777], &[100000, 9606]));
        assert!(!lookups.apart(&db, texts, &[777], &[100000]));
        // Review 3, N-c: LOSAT's own load that looks up 9606 faults as well (its refusal names
        // the texts, not the crash of the volume's load).
        assert!(lookups.apart(&db, texts, &[9606], &[777]));
    }
}

#[test]
fn a_holder_whose_lookup_reads_no_record_of_an_empty_btd_is_answered() {
    // Line DBID item pcnc, review 3, N-d: on an empty `taxdb.btd` (mapped as a null pointer) a
    // lookup that reads no record does not fault, so NCBI answers and no check refuses. Here
    // `taxdb.bti` of `offsets_equal` (10090 has the offset of 9606, whose record is empty, and
    // 99990 is the last entry, which begins past the end: no read) with a `taxdb.btd`
    // of no byte; 10090 keeps a record of positive size (a read: a fault).
    let cwd = empty_cwd("empty_record_cwd");
    let dir = TempDir::unique("empty_record_taxdb");
    std::fs::copy(
        variant("offsets_equal").join("taxdb.bti"),
        dir.join("taxdb.bti"),
    )
    .unwrap();
    std::fs::write(dir.join("taxdb.btd"), b"").unwrap();
    let db = db_search("ids/pdup_ab", Some(&dir), &cwd);
    let run = TaxdbRun::default();
    let texts = LookupTexts::of(&db);
    assert!(!texts.unknown && run.prefetch_texts(&db).maps_null);
    // The one rule of a fault (`TaxdbRun::load_faults`), which the record of the lookups does not
    // change.
    assert!(!run.load_faults(&db, Some(&[9606])));
    assert!(!run.load_faults(&db, Some(&[99990])));
    assert!(!run.load_faults(&db, Some(&[777, 9606, 99990])));
    assert!(run.load_faults(&db, Some(&[10090])));
    assert!(run.load_faults(&db, Some(&[9606, 10090])));
    for lookups in [PrefetchLookups::unknown(&run), PrefetchLookups::now(&run)] {
        assert!(!lookups.apart(&db, texts, &[777], &[9606]));
        assert!(!lookups.apart(&db, texts, &[99990], &[99990]));
        assert!(lookups.apart(&db, texts, &[777], &[10090]));
    }
}

#[test]
fn note_prefetch_numbered_by_walk() {
    // RG-D pf-batch D3: the writer notes the lookups as a batch's prefetch begins under the walk's
    // number of the batch (`BatchPrefetch::report_read`'s `ReportRead::batch`: its first query
    // plus the call's base, a BPQBLOCK block or psiblast query after the first), which the checks
    // after the prefetches ask (`PrefetchLookups::of_batch`), not under its first query in the
    // call; a batch that the walk does not number notes nothing.
    let cwd = empty_cwd("note_prefetch_numbered_by_walk");
    let db = db_search("ids/pdup_ab", Some(&variant("bad_magic")), &cwd);
    assert!(LookupTexts::of(&db).open);
    let one = |_: std::ops::Range<usize>| 1;
    let never = |_: std::ops::Range<usize>| false;
    let prefetch = BatchPrefetch::at(None, PrefetchFormat::of(0, true), 1, 0, &[], (one, never));
    let number = prefetch.report_read(0, 3).batch;
    assert_eq!(number, Some(3));
    let scope = crate::seqid::relation::QueryIndex::default;
    let noted = |batch: Option<usize>| -> Vec<usize> {
        let run = TaxdbRun::default();
        batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            std::iter::empty(),
            "BLASTP",
            &PrefetchQueries::new(0, batch, &scope),
        )
        .unwrap();
        let record = run.lookups.lock().unwrap();
        let mut numbers: Vec<usize> = record.before_prefetch.keys().copied().collect();
        numbers.sort_unstable();
        numbers
    };
    assert_eq!(noted(number), [3]);
    assert_eq!(noted(None), Vec::<usize>::new());
}

/// A subject for which a query of the batch's scope takes the id and whose load would write a
/// text (a taxid where the taxonomy database writes texts at its lookups) is left out of the
/// prefetch's loads, as NCBI loads nothing of it (line RG item X7-1r; probe `bp.tax.badmagic` of
/// line RG item X7-1): the X7 fixture `x7r/ptax`, whose `lcl|Query_1` has taxid 9606, under a
/// taxonomy database with a wrong magic number. Without that query, its load writes the text.
#[test]
fn the_prefetch_loads_nothing_of_a_subject_that_a_query_takes() {
    let cwd = empty_cwd("pfwfound");
    let db = db_search("x7r/ptax", Some(&variant("bad_magic")), &cwd);
    let parsed = parsed_subjects(&db);
    let found = parsed
        .iter()
        .position(|subject| {
            subject.alignment_fasta() == b"lcl|Query_1"
                && subject.load_writes_text(true)
                && !subject.load_writes_text(false)
        })
        .expect("lcl|Query_1 with a taxid") as u32;
    let text = |scope: &dyn Fn() -> crate::seqid::relation::QueryIndex| {
        let run = TaxdbRun::default();
        let batch = [PrefetchSubject::unflipped(
            found,
            Some(&parsed[found as usize]),
        )];
        let posts = batch_prefetch(
            &db,
            &run,
            std::iter::empty(),
            batch,
            "BLASTP",
            &PrefetchQueries::new(0, Some(0), scope),
        )
        .unwrap();
        String::from_utf8(posts.text()).unwrap()
    };
    let generated = || crate::blastinput::query_batch::index_of_generated_ids(["Query_1"]);
    assert_eq!(text(&generated), "");
    assert_eq!(
        text(&crate::seqid::relation::QueryIndex::default),
        "Error: [blastp] Error: Tax database file has wrong magic number.\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1356-1394
/// Only a query that the scope surely finds takes a subject from the prefetch's loads
/// (`QueryIndex::surely_finds`; review 1 of line XT item X7-2a-1, B1 and S3): the fixture
/// `x7r/pweak_tax` (NCBI BLAST+ 2.17.0 makeblastdb v5 `-parse_seqids` of `pweak_tax.faa` with
/// `-taxid_map pweak_tax.map`: `gb|FFF00090.1|`, and `sp|P0C000|NAMEA_HUMAN` with taxid 9606,
/// whose load writes the text of a taxonomy database with a wrong magic number). A query with its
/// own id, or two (several alike), take it; one that it matches weakly does not (`sp|P0C000.1|`,
/// an accession with a version for one without), nor one that it does not find at all
/// (`gb||NAMEA_HUMAN`: a name without the release of `sp|`, which NCBI's x_FindMatchByName does
/// not match; decision XT-X7-2a1-11 and the b1row probe of line XT item X7-2a-1).
#[test]
fn only_a_query_found_by_the_id_itself_takes_a_subject_from_the_prefetch() {
    use crate::seqid::relation::QueryIndex;
    let cwd = empty_cwd("pfwweak");
    let db = db_search("x7r/pweak_tax", Some(&variant("bad_magic")), &cwd);
    let parsed = parsed_subjects(&db);
    let named = parsed
        .iter()
        .position(|subject| {
            subject.alignment_fasta() == b"sp|P0C000|NAMEA_HUMAN"
                && subject.load_writes_text(true)
                && !subject.load_writes_text(false)
        })
        .expect("sp|P0C000|NAMEA_HUMAN with a taxid") as u32;
    let text = |queries: &[&str]| {
        let ids: Vec<_> = queries
            .iter()
            .map(|text| {
                crate::seqid::parse::seq_id_from_text(
                    text.as_bytes(),
                    crate::seqid::accguide::parse_flags::ANY_RAW,
                    &mut |_| {},
                )
                .expect("a Seq-id")
            })
            .collect();
        let scope = || QueryIndex::of_shown(ids.iter().enumerate());
        let batch = [PrefetchSubject::unflipped(
            named,
            Some(&parsed[named as usize]),
        )];
        let posts = batch_prefetch(
            &db,
            &TaxdbRun::default(),
            std::iter::empty(),
            batch,
            "BLASTP",
            &PrefetchQueries::new(0, Some(0), &scope),
        )
        .unwrap();
        String::from_utf8(posts.text()).unwrap()
    };
    let written = "Error: [blastp] Error: Tax database file has wrong magic number.\n";
    assert_eq!(text(&["sp|P0C000|NAMEA_HUMAN"]), "");
    assert_eq!(
        text(&["sp|P0C000|NAMEA_HUMAN", "sp|P0C000|NAMEA_HUMAN"]),
        ""
    );
    assert_eq!(text(&["sp|P0C000.1|"]), written);
    assert_eq!(text(&["gb||NAMEA_HUMAN"]), written);
    assert_eq!(text(&[]), written);
}

/// A subject that is its own record (`ParsedSubject::into_own`: the hits of every program but
/// PSIBLAST, DELTABLAST and TBLASTN) is never taken from the prefetch's loads by a query that holds
/// its id: its load reads the record itself and writes its text of the damaged taxonomy database, as
/// where no query has the id (the fixture and the queries of `only_a_query_found_by_the_id_itself_takes_a_subject_from_the_prefetch`;
/// NCBI 2.17.0 blastp with other ids for the query and the hit writes the text, review 2 of PR 2709,
/// N1, 2027-01-01).
#[test]
fn a_subject_that_is_its_own_record_is_not_taken_from_the_prefetch_by_a_query() {
    use crate::seqid::relation::QueryIndex;
    let cwd = empty_cwd("pfwown");
    let db = db_search("x7r/pweak_tax", Some(&variant("bad_magic")), &cwd);
    let parsed = parsed_subjects(&db);
    let named = parsed
        .iter()
        .position(|subject| {
            subject.alignment_fasta() == b"sp|P0C000|NAMEA_HUMAN"
                && subject.load_writes_text(true)
                && !subject.load_writes_text(false)
        })
        .expect("sp|P0C000|NAMEA_HUMAN with a taxid") as u32;
    let own = parsed[named as usize].clone().into_own(named);
    assert_eq!(own.own_record(), Some(named));
    let text = |subject: &crate::report::db_subject::ParsedSubject, queries: &[&str]| {
        let ids: Vec<_> = queries
            .iter()
            .map(|text| {
                crate::seqid::parse::seq_id_from_text(
                    text.as_bytes(),
                    crate::seqid::accguide::parse_flags::ANY_RAW,
                    &mut |_| {},
                )
                .expect("a Seq-id")
            })
            .collect();
        let scope = || QueryIndex::of_shown(ids.iter().enumerate());
        let batch = [PrefetchSubject::unflipped(named, Some(subject))];
        let posts = batch_prefetch(
            &db,
            &TaxdbRun::default(),
            std::iter::empty(),
            batch,
            "BLASTP",
            &PrefetchQueries::new(0, Some(0), &scope),
        )
        .unwrap();
        String::from_utf8(posts.text()).unwrap()
    };
    let written = "Error: [blastp] Error: Tax database file has wrong magic number.\n";
    // The control: the other program's subject is taken by the query of its id.
    assert_eq!(
        text(&parsed[named as usize], &["sp|P0C000|NAMEA_HUMAN"]),
        ""
    );
    assert_eq!(text(&own, &["sp|P0C000|NAMEA_HUMAN"]), written);
    assert_eq!(
        text(&own, &["sp|P0C000|NAMEA_HUMAN", "sp|P0C000|NAMEA_HUMAN"]),
        written
    );
    assert_eq!(text(&own, &[]), written);
}

// Review 1 of line RG item X7-1r, D1: the prefetch keeps a stopping subject whose load would
// write a text and whose own id a query of the batch's scope holds (form B leaves out only the
// loads of the others), so `prefetch_stop` has its stopping subject and refuses it as a stop that
// NCBI's scope may take (`stop_lookup_unsure`), where the branch before this fix panicked
// (`load_before_stop`: "a stopping batch has a stopping subject").
#[test]
fn a_stopping_subject_that_a_query_takes_stays_in_the_prefetch() {
    // `multidb` (make_multidb.py --loadord-only): `ldq`'s `lcl|Query_1` (taxid 9606), whose
    // lookup beside `lda` (no accession table) fails with NCBI's `DB contains no accession
    // info.`; with `bad_magic`, its load would write the taxonomy database's text.
    let cwd = TempDir::unique("x71r-d1");
    let search = SearchPath::new(&cwd, Some(variant("bad_magic").as_os_str()), None);
    let list: Vec<String> = ["lda", "ldq"]
        .iter()
        .map(|name| {
            root()
                .join("db_search/multidb")
                .join(name)
                .to_str()
                .unwrap()
                .to_owned()
        })
        .collect();
    let db = SeqDb::open_in(list.join(" ").as_bytes(), SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let parsed: Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> = (0..db
        .num_seqs())
        .map(
            |ordinal| match read_header(&headers, ordinal, 0, "BLASTP").unwrap() {
                ReportedHeader::Parsed(subject) => Some(subject),
                _ => None,
            },
        )
        .collect();
    let stop = parsed
        .iter()
        .position(|header| {
            header.as_ref().is_some_and(|subject| {
                subject.prefetch_stops().is_some()
                    && subject.alignment_fasta() == b"lcl|Query_1"
                    && subject.load_writes_text(true)
            })
        })
        .expect("ldq's stopping lcl|Query_1 with a taxid") as u32;
    assert!(TaxdbRun::default().loads_write_texts(&db));
    use crate::blastinput::query_batch::{index_of_bioseq_ids, index_of_generated_ids};
    use crate::seqid::relation::QueryIndex;
    let prefetch = |scope: &dyn Fn() -> QueryIndex| {
        batch_prefetch(
            &db,
            &TaxdbRun::default(),
            std::iter::empty(),
            [PrefetchSubject::unflipped(
                stop,
                parsed[stop as usize].as_deref(),
            )],
            "BLASTP",
            &PrefetchQueries::new(0, Some(0), scope),
        )
    };
    let local = |id: &str| {
        crate::seqid::ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(id.as_bytes().to_vec()))
    };
    // A query of the scope holds the id (its generated id, or the id of a query read with
    // `-parse_deflines`): LOSAT's refusal, as where the load writes no text.
    let generated = || index_of_generated_ids(["Query_1"]);
    let shown = || index_of_bioseq_ids(&[local("Query_1")]);
    for scope in [&generated as &dyn Fn() -> QueryIndex, &shown] {
        let refusal = prefetch(scope).unwrap_err();
        assert!(!refusal.is::<ErrorAfterBatchReports>(), "{refusal}");
        let why = refusal.to_string();
        assert!(
            why.contains("may not look up: NCBI's scope holds a query"),
            "{why}"
        );
    }
    // The control: no query holds it, so NCBI's prefetch stops at its lookup with NCBI's error
    // alone (nothing loads before it).
    let failure = prefetch(&QueryIndex::default)
        .unwrap_err()
        .downcast::<ErrorAfterBatchReports>()
        .unwrap();
    assert_eq!(failure.query, Some(0));
    let native = failure.error.downcast::<NativeError>().unwrap();
    assert_eq!(native.exit, 2);
    assert_eq!(
        String::from_utf8(native.message).unwrap(),
        "LOSAT database error: DB contains no accession info.\n"
    );
}

#[test]
fn prefetch_lookups_each_shown_selects_each_shown_batch_and_falls_back_when_none() {
    use crate::report::db_subject::{HitLoad, PrefetchAnswer, ShownBy, ShownInstead, ThrowRefusal};
    use crate::seqdb::DbSequence;

    let run = TaxdbRun::default();
    let after = PrefetchLookups::after_prefetch(&run);
    let shown = |ordinal: u32| {
        HitLoad::Shown(ShownInstead::unlined(
            Some(DbSequence::of_unrestricted(ordinal)),
            ShownBy::Order,
        ))
    };
    let collect = |lookups: PrefetchLookups<'_>, answers: &[PrefetchAnswer]| {
        let mut seen = Vec::new();
        lookups
            .each_shown(answers, |answer, batch_lookups| {
                seen.push((answer, batch_lookups.slots));
                Ok(())
            })
            .unwrap();
        seen
    };

    // No Shown answers (empty, or only non-Shown answers): called once with `of_batch(None)`
    // (slots `None` for `after_prefetch`, `Now` for `now`).
    assert_eq!(collect(after, &[]), vec![(None, None)]);
    let loaded = PrefetchAnswer::for_test(Some(0), HitLoad::Loaded);
    let refused = PrefetchAnswer::for_test(Some(2), HitLoad::Refused(ThrowRefusal::Mixed));
    let non_shown = [loaded, refused];
    assert_eq!(collect(after, &non_shown), vec![(None, None)]);
    assert_eq!(
        collect(PrefetchLookups::now(&run), &non_shown),
        vec![(None, Some(SlotsAt::Now))]
    );

    // Shown answers for batches 1 and 3, mixed with non-Shown answers: called twice, with each
    // Shown batch's slots, skipping non-Shown answers.
    let s1 = shown(10);
    let s3 = shown(30);
    let mixed = [
        loaded,
        PrefetchAnswer::for_test(Some(1), s1),
        refused,
        PrefetchAnswer::for_test(Some(3), s3),
    ];
    assert_eq!(
        collect(after, &mixed),
        vec![
            (Some(s1), Some(SlotsAt::BeforePrefetchOf(1))),
            (Some(s3), Some(SlotsAt::BeforePrefetchOf(3))),
        ]
    );

    // An unnumbered Shown answer passes `of_batch(None)` (slots `None`).
    let unnumbered = [PrefetchAnswer::for_test(None, s1)];
    assert_eq!(collect(after, &unnumbered), vec![(Some(s1), None)]);
}

/// Line LIB-SESSION: `TaxdbRun::begin_search` and `TaxdbRun::restart` of a held database whose
/// taxonomy database has a wrong magic number. The search of a later query batch goes on where the
/// batches before left the texts of opening: its loads do not write them, and what `restart` goes
/// back to (BLASTP's search of the batches before a failed one again) is that state, not a run
/// that has looked nothing up. A search that stands for a run of its own writes them again, as
/// the restart of a run's first search does. Red with a `restart` that starts the handle again
/// whatever the batches before did (the only one until then): the text comes in the later batch.
#[test]
fn a_later_batchs_restart_keeps_the_opening_texts_with_the_batches_before() {
    let cwd = empty_cwd("later_batch_restart");
    let db = db_search("x16_taxid", Some(&variant("bad_magic")), &cwd);
    let texts = |run: &TaxdbRun, query: usize| {
        let posts = batch_prefetch(
            &db,
            run,
            std::iter::empty(),
            [PrefetchSubject::unflipped(0, None)],
            "BLASTP",
            &stop_queries(query),
        )
        .unwrap();
        String::from_utf8(posts.text())
            .unwrap()
            .matches("Tax database file has wrong magic number.")
            .count()
    };
    let mut run = TaxdbRun::default();
    assert_eq!(texts(&run, 0), 1, "the run's first load");
    assert!(run.looked_up(SlotsAt::Now));
    run.restart();
    assert!(!run.looked_up(SlotsAt::Now));
    assert_eq!(texts(&run, 0), 1, "the first search again");
    // Two later batches, each searched again.
    for query in [1, 2] {
        run.begin_search(true);
        for pass in ["the batch", "the batch again"] {
            assert!(run.looked_up(SlotsAt::Now), "{pass} {query}");
            assert_eq!(texts(&run, query), 0, "{pass} {query}");
            run.restart();
        }
    }
    // The search of another format, a run of its own, and that search again.
    run.begin_search(false);
    for pass in ["another format", "another format again"] {
        assert!(!run.looked_up(SlotsAt::Now), "{pass}");
        assert_eq!(texts(&run, 0), 1, "{pass}");
        assert_eq!(texts(&run, 1), 0, "{pass}: once");
        run.restart();
    }
    // A later batch after one that looked nothing up: the first load of the run is its own, and
    // it writes the texts again where it is searched again.
    let mut run = TaxdbRun::default();
    run.begin_search(true);
    for pass in ["the batch", "the batch again"] {
        assert!(!run.looked_up(SlotsAt::Now), "{pass}");
        assert_eq!(texts(&run, 1), 1, "{pass}");
        run.restart();
    }
}

/// A query block's search again (`TaxdbRun::mark`, `TaxdbRun::restore`) gives the warning of a
/// short `taxdb.btd` again where its first pass gave it, not where a block before did.
#[test]
fn a_blocks_search_again_gives_the_short_btds_warning_of_its_own_first_pass() {
    let db = database("sprot", Some(&variant("offset_last_past_end")));
    let run = TaxdbRun::default();
    let warnings = || {
        let mut messages = Vec::new();
        let lazy = run.taxdb(&db).unwrap();
        assert_eq!(lazy.names(99990, &mut messages).unwrap(), None);
        messages.len()
    };
    // The handle opens after the mark, then before it.
    for pass in ["no handle yet", "a handle"] {
        let first = run.mark();
        assert_eq!(warnings(), 1, "{pass}");
        run.restore(first);
    }
    assert_eq!(warnings(), 1, "the first block again");
    let second = run.mark();
    assert_eq!(warnings(), 0);
    run.restore(second);
    assert_eq!(warnings(), 0, "the second block again");
}

/// Line LIB-SESSION: the texts of opening kept for the rows (`TaxdbRun::open_for_rows`) that no
/// row of the batches before wrote stay for a later batch's, and come back where that batch is
/// searched again (`TaxdbRun::restart`), whether or not its rows took them; those that a batch
/// before wrote do not. Red before: a later search dropped them with the run's other records, and
/// `restart` cleared them.
#[test]
fn the_opening_texts_that_no_row_wrote_come_back_at_a_later_batchs_restart() {
    let cwd = empty_cwd("later_batch_rows");
    let db = db_search("x16_taxid", Some(&variant("bad_magic")), &cwd);
    let taken = |run: &TaxdbRun| {
        let posts = run.take_rows_opening("BLASTP");
        String::from_utf8(posts)
            .unwrap()
            .matches("Tax database file has wrong magic number.")
            .count()
    };
    let mut run = TaxdbRun::default();
    run.open_for_rows(&db, "BLASTP").unwrap();
    run.begin_search(true);
    // The handle gives them no more: the rows' texts are the only ones.
    run.open_for_rows(&db, "BLASTP").unwrap();
    run.restart();
    for pass in ["the batch", "the batch again"] {
        assert_eq!(taken(&run), 1, "{pass}");
        assert_eq!(taken(&run), 0, "{pass}: once");
        run.restart();
    }
    // Taken by the batch: the next batch has none, also searched again.
    assert_eq!(taken(&run), 1);
    run.begin_search(true);
    for pass in ["the next batch", "the next batch again"] {
        run.open_for_rows(&db, "BLASTP").unwrap();
        assert_eq!(taken(&run), 0, "{pass}");
        run.restart();
    }
    // A run of its own opens for its rows again.
    run.begin_search(false);
    assert_eq!(taken(&run), 0);
    run.open_for_rows(&db, "BLASTP").unwrap();
    assert_eq!(taken(&run), 1);
}

#[test]
fn an_other_answers_run_keeps_its_own_lookups_texts_of_opening_and_utf8_posts() {
    // `TaxdbRun::as_answer_run` (line WQA's walk F2, piece (d), open point 2): the model of the
    // prefetches of the formats of another throw answer runs in the state of NCBI's run alone of
    // those formats, a process of its own, kept per answer across calls; the call's state is
    // given back as it was.
    let db = database("sprot", Some(&variant("bad_magic")));
    let run = TaxdbRun::default();
    let lazy = run.taxdb(&db).unwrap();
    let opening = || {
        let mut messages = Vec::new();
        assert_eq!(lazy.names(9606, &mut messages).unwrap(), None);
        messages
    };
    let wrong_magic = vec![crate::seqdb::taxdb::MSG_WRONG_MAGIC.to_string()];
    // Before the handle opens, no run has handed the texts: the first lookup, in an answer's run,
    // hands them to that run; the call's run, a process of its own, gets them at its own first.
    assert_eq!(run.as_answer_run(&db, 1, opening), wrong_magic);
    assert_eq!(opening(), wrong_magic);
    assert!(opening().is_empty());
    assert!(run.as_answer_run(&db, 1, opening).is_empty());
    assert_eq!(run.as_answer_run(&db, 2, opening), wrong_magic);
    assert!(opening().is_empty());
    // The lookups of an answer's run are its own: a load meets one of a load before only in the
    // same run.
    let looked_up = || std::mem::replace(&mut run.lookups.lock().unwrap().looked_up, true);
    assert!(!run.as_answer_run(&db, 1, looked_up));
    assert!(run.as_answer_run(&db, 1, looked_up));
    assert!(!run.as_answer_run(&db, 2, looked_up));
    assert!(!looked_up());
    assert!(looked_up());
    // So are the texts of opening that wait for its rows.
    run.rows_open().lock().unwrap().push("call".to_string());
    let waiting = || run.take_rows_opening("blastp").is_empty();
    assert!(run.as_answer_run(&db, 1, waiting));
    assert!(!waiting());
    // NCBI's warning of a UTF8String header, once per process: a load of an answer's run that
    // claims it leaves the call's run to post it at its own read, and the reverse.
    db.note_scope_utf8();
    assert!(run.as_answer_run(&db, 1, || db
        .claim_utf8_post(crate::seqdb::Utf8Load::Prefetch)
        && !db.take_utf8_post()));
    assert!(!db.utf8_posted());
    assert!(run.as_answer_run(&db, 1, || db.utf8_posted()
        && !db.claim_utf8_post(crate::seqdb::Utf8Load::Prefetch)));
    assert!(run.as_answer_run(&db, 2, || {
        db.end_scope_utf8_loads();
        !db.scope_utf8_loads()
    }));
    assert!(db.scope_utf8_loads());
    assert!(db.take_utf8_post() && !db.take_utf8_post());
    assert!(run.as_answer_run(&db, 3, || db.scope_utf8_seen() && db.take_utf8_post()));
    assert!(run.as_answer_run(&db, 2, || !db.utf8_posted() && !db.scope_utf8_loads()));
    assert!(db.utf8_posted());
    // `TaxdbRun::restart`: the answers' runs start again with the run's.
    run.restart();
    assert_eq!(run.as_answer_run(&db, 1, opening), wrong_magic);
    assert!(run.as_answer_run(&db, 1, || db
        .claim_utf8_post(crate::seqdb::Utf8Load::Prefetch)));
    assert!(!run.as_answer_run(&db, 1, looked_up));
    // Another run of the database, with answers' runs of its own, over the same files: each of the
    // four states takes the texts of opening once, and the files open once for all of them.
    let files = db.taxdb().unwrap();
    let opened = files.database().unwrap();
    let second = TaxdbRun::default();
    let second_lazy = second.taxdb(&db).unwrap();
    let second_opening = || second_lazy.open().unwrap();
    for texts in [&wrong_magic[..], &[]] {
        assert_eq!(second.as_answer_run(&db, 1, second_opening), texts);
        assert_eq!(second_opening(), texts);
    }
    assert_eq!(opening(), wrong_magic);
    assert!(run.as_answer_run(&db, 1, opening).is_empty());
    assert!(std::ptr::eq(opened, files.database().unwrap()));
    // The texts of opening kept for the rows are the run's whose lookup made them.
    run.restart();
    let for_rows = || std::mem::take(&mut *run.rows_open().lock().unwrap());
    run.as_answer_run(&db, 1, || run.open_for_rows(&db, "BLASTP").unwrap());
    assert!(for_rows().is_empty());
    run.open_for_rows(&db, "BLASTP").unwrap();
    assert_eq!(run.as_answer_run(&db, 1, for_rows), wrong_magic);
    assert!(run.as_answer_run(&db, 1, for_rows).is_empty());
    assert_eq!(for_rows(), wrong_magic);
}

#[test]
fn the_reads_of_a_run_are_silent_with_a_sound_taxonomy_database_or_none() {
    for (taxdb, silent) in [(None, true), (Some("bad_magic"), false)] {
        let taxdb = taxdb.map(variant);
        let db = database("sprot", taxdb.as_deref());
        let run = TaxdbRun::default();
        assert_eq!(run.reads_are_silent(&db), silent, "{taxdb:?}");
        // A UTF8String header that a reader met can post its warning.
        db.note_scope_utf8();
        assert!(!run.reads_are_silent(&db), "{taxdb:?}");
    }
}

/// Line LIB-SESSION: the runs of the other answers' formats (`TaxdbRun::as_answer_run`) of a held
/// database: a later search that stands for a run of its own (`TaxdbRun::begin_search`,
/// `SeqDb::begin_search`) has looked nothing up and posted no UTF8String warning there either. Red
/// where the answers that posted stay noted, or where `begin_search` keeps their runs.
#[test]
fn an_other_answers_run_starts_again_at_a_held_databases_later_search() {
    let mut db = database("sprot", Some(&variant("bad_magic")));
    let state = db.search_state();
    let mut run = TaxdbRun::default();
    for search in ["the first search", "a later search"] {
        assert!(db.utf8_answers().is_empty(), "{search}");
        db.note_scope_utf8();
        let lazy = run.taxdb(&db).unwrap();
        for texts in [1, 0] {
            let mut messages = Vec::new();
            let claimed = run.as_answer_run(&db, 1, || {
                assert_eq!(lazy.names(9606, &mut messages).unwrap(), None);
                db.claim_utf8_post(crate::seqdb::Utf8Load::Prefetch)
            });
            assert_eq!((messages.len(), claimed), (texts, texts == 1), "{search}");
        }
        assert_eq!(db.utf8_answers(), [1], "{search}");
        db.db.begin_search(&state, false);
        run.begin_search(false);
    }
}
