//! Tests of the alias key `OID_MASK_TYPE` (line RG, series D, D1b-2) over the databases of
//! `LOSAT/tests/db_search/oidmask` (`make_oidmask.sh` there; NCBI BLAST+ 2.17.0's makeblastdb and
//! blastdb_aliastool): which definition lines are left of each sequence, per volume, by the last
//! OID list node above it.

use std::path::PathBuf;

use super::super::{DbUse, SeqDb, SeqDbError, SeqType};

// The bind of a Unix socket under a directory of any length (a `TMPDIR` of any length), on Unix
// only; one copy for this test and the suite `common` (`tests/logfile_self_ref.rs`).
#[path = "../../tests/unix_socket_support/mod.rs"]
mod unix_socket_support;

fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/oidmask")
}

/// `path` (a test's directory with `/` and a name after it) as the database lookups give their
/// paths, every separator NCBI's of the platform (`SeqDB_ConvertOSPath`, `super::fix_delimiters`;
/// `ncbi_platform_path`).
fn os_path(path: &[u8]) -> Vec<u8> {
    crate::utils::test_dir::ncbi_platform_path(std::str::from_utf8(path).unwrap()).into_bytes()
}

/// The last component of a path that the database lookups give (`os_path`).
fn file_name(path: &str) -> &str {
    let separator = crate::utils::test_dir::ncbi_platform_path("/");
    path.rsplit(separator.as_str()).next().unwrap_or(path)
}

fn open(name: &str, seqtype: SeqType) -> Result<SeqDb, SeqDbError> {
    SeqDb::open(fixtures().join(name).to_str().unwrap(), seqtype)
}

/// The OID and the number of definition lines left of each sequence the database includes.
fn lines(db: &SeqDb) -> Vec<(u32, usize)> {
    (0..db.num_seqs())
        .map(|at| (db.oid(at).get(), db.defline_set(at).unwrap().deflines.len()))
        .collect()
}

/// The protein records (`om.faa`): OIDs 1, 2 and 5 have predicted RefSeq ids alone (2 with a
/// GenBank id beside it), OID 3 two lines, the first predicted; `omp.pxm` leaves out 1 and 5.
const ALL_LINES: [(u32, usize); 8] = [
    (0, 1),
    (1, 1),
    (2, 1),
    (3, 2),
    (4, 1),
    (5, 1),
    (6, 1),
    (7, 1),
];
const MASKED_LINES: [(u32, usize); 6] = [(0, 1), (2, 1), (3, 2), (4, 1), (6, 1), (7, 1)];
const MASKED_ERASED: [(u32, usize); 6] = [(0, 1), (2, 0), (3, 1), (4, 1), (6, 1), (7, 1)];

#[test]
fn bit_zero_of_the_type_erases_the_lines_of_predicted_ids() {
    // NCBI's own alias (blastdb_aliastool -oid_masks 1), versions 5 and 4.
    for name in ["ompx", "omp4x"] {
        let db = open(name, SeqType::Protein).unwrap();
        assert_eq!(lines(&db), MASKED_ERASED, "{name}");
        assert!(db.drops_lineless_hits(), "{name}");
        let kept: Vec<bool> = (0..db.num_seqs())
            .map(|at| db.line_read(at).map(|(kept, _)| kept).unwrap())
            .collect();
        assert_eq!(kept, [true, false, true, true, true, true], "{name}");
    }
    // Every OID kept: three are left without a line.
    let db = open("tall", SeqType::Protein).unwrap();
    assert_eq!(
        lines(&db),
        [
            (0, 1),
            (1, 0),
            (2, 0),
            (3, 1),
            (4, 1),
            (5, 0),
            (6, 1),
            (7, 1)
        ]
    );
    // The values NCBI's NStr::StringToUInt reads with bit 0 set, with the scan of the
    // constructor (no NSEQ and LENGTH) too.
    for name in ["t3", "tmax", "tplus", "tscan"] {
        assert_eq!(
            lines(&open(name, SeqType::Protein).unwrap()),
            MASKED_ERASED,
            "{name}"
        );
    }
    // Bit 0 clear, no key, or the key on a node without OIDLIST (not read, even as `abc`).
    for name in ["t0", "t2", "tnone"] {
        let db = open(name, SeqType::Protein).unwrap();
        assert_eq!(lines(&db), MASKED_LINES, "{name}");
        assert!(!db.drops_lineless_hits(), "{name}");
    }
    assert_eq!(lines(&open("tnol", SeqType::Protein).unwrap()), ALL_LINES);
}

#[test]
fn a_type_that_does_not_convert_stops_the_open() {
    for (name, text) in [
        ("tabc", "Cannot convert string 'abc' to Uint8"),
        (
            "tover",
            "Cannot convert string '4294967296' to unsigned int",
        ),
        ("tneg", "Cannot convert string '-1' to Uint8"),
        ("tempty", "Cannot convert string '' to Uint8"),
        ("tfirst", "Cannot convert string 'abc' to Uint8"),
    ] {
        let error = open(name, SeqType::Protein).err().unwrap().to_string();
        assert!(error.contains(text), "{name}: {error}");
    }
}

#[test]
fn the_last_oid_list_node_above_a_volume_decides() {
    // FIRST_OID 2 and LAST_OID 6 (the OIDs before it) with the list and the type on one node
    // (row db.om.bp.j1.6: NCBI reports OIDs 3 and 4).
    assert_eq!(
        lines(&open("j1", SeqType::Protein).unwrap()),
        [(2, 0), (3, 1), (4, 1)]
    );
    // A parent's OIDLIST without the key over ompx: the parent is evaluated last, type 0.
    assert_eq!(lines(&open("j2", SeqType::Protein).unwrap()), MASKED_LINES);
    // Two siblings over one volume: the later one's type, 0 (ompy) here, 1 (ompx) the other way.
    assert_eq!(lines(&open("j5", SeqType::Protein).unwrap()), ALL_LINES);
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-oidmask-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let reversed = dir.join("j5r.pal");
    let fixtures = fixtures();
    let alias = format!(
        "DBLIST {} {}\n",
        fixtures.join("ompy").display(),
        fixtures.join("ompx").display()
    );
    std::fs::write(&reversed, alias).unwrap();
    let db = SeqDb::open(dir.join("j5r").to_str().unwrap(), SeqType::Protein);
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(
        lines(&db.unwrap()),
        [
            (0, 1),
            (1, 0),
            (2, 0),
            (3, 1),
            (4, 1),
            (5, 0),
            (6, 1),
            (7, 1)
        ]
    );
}

#[test]
fn each_volume_has_the_type_of_its_own_list() {
    // omnx: an alias per volume (OIDLIST of its .nxm, OID_MASK_TYPE 1); ntall: one list and type
    // over both volumes.
    let db = open("omnx", SeqType::Nucleotide).unwrap();
    assert_eq!(lines(&db), MASKED_ERASED);
    let db = open("ntall", SeqType::Nucleotide).unwrap();
    assert_eq!(
        lines(&db),
        [
            (0, 1),
            (1, 0),
            (2, 0),
            (3, 1),
            (4, 1),
            (5, 0),
            (6, 1),
            (7, 1)
        ]
    );
    assert_eq!(lines(&open("omn", SeqType::Nucleotide).unwrap()), ALL_LINES);
}

/// `omb` holds the byte 0x80 in the titles of two predicted lines (`make_oidmask.sh`): NCBI
/// writes its error for each such byte at every read of the header, also in a line it then
/// erases (probe b1 of line RG D1b-2), which LOSAT refuses at the read; a sequence without such
/// a line is read.
#[test]
fn a_removed_line_with_bytes_ncbi_reads_as_hash_is_refused() {
    let db = open("ombx", SeqType::Protein).unwrap();
    let error = db.defline_set(0).unwrap_err().to_string();
    assert!(
        error.contains("removes, with bytes NCBI reads as '#'"),
        "{error}"
    );
    assert!(db.line_read(0).is_err());
    assert_eq!(db.defline_set(1).unwrap().deflines.len(), 1);
}

/// The reads of a volume that NCBI's RPS search of several volumes searches bare: the stored
/// header keeps the lines the type erases, and `erases_a_line_of_oid` tells which sequences lose
/// one (OIDs 1 and 5, which the list leaves out, too).
#[test]
fn the_stored_header_keeps_the_lines_the_type_erases() {
    use super::super::SequenceHeader;
    let db = open("ompx", SeqType::Protein).unwrap();
    let count = |header: SequenceHeader| match header {
        SequenceHeader::Parsed(set) => set.deflines.len(),
        SequenceHeader::Ordinal(deflines) => deflines.len(),
    };
    let erased: Vec<bool> = (0..8)
        .map(|oid| db.erases_a_line_of_oid(oid).unwrap())
        .collect();
    assert_eq!(erased, [false, true, true, true, false, true, false, false]);
    assert_eq!(count(db.read_header_of_oid(2).unwrap()), 0);
    assert_eq!(count(db.read_stored_header_of_oid(2).unwrap()), 1);
    assert_eq!(count(db.read_header_of_oid(3).unwrap()), 1);
    assert_eq!(count(db.read_stored_header_of_oid(3).unwrap()), 2);
    let db = open("ompy", SeqType::Protein).unwrap();
    assert!((0..8).all(|oid| !db.erases_a_line_of_oid(oid).unwrap()));
}

fn memb_fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/memb_bit/db")
}

fn open_memb(name: &str, seqtype: SeqType) -> Result<SeqDb, SeqDbError> {
    SeqDb::open(memb_fixtures().join(name).to_str().unwrap(), seqtype)
}

const MB1_LINES: [(u32, usize); 6] = [(0, 1), (1, 2), (2, 0), (3, 0), (4, 0), (5, 0)];
const MEMB_CONFLICT: Option<&[u8]> = Some(b"MEMB_BIT error: conflicting bit found.");

#[test]
fn memb_bit_selects_defline_memberships_and_tracks_filters_header_sets() {
    let db0 = open_memb("mb_0", SeqType::Protein).unwrap();
    assert!(!db0.drops_lineless_hits());
    assert!(!db0.filters_header_sets(db0.location_of(0).unwrap()));
    assert_eq!(
        lines(&db0),
        [(0, 2), (1, 2), (2, 1), (3, 1), (4, 2), (5, 1)]
    );

    let db1 = open_memb("mb_1", SeqType::Protein).unwrap();
    assert!(db1.drops_lineless_hits());
    assert!(db1.filters_header_sets(db1.location_of(0).unwrap()));
    assert_eq!(lines(&db1), MB1_LINES);
    assert_eq!(
        (0..6)
            .map(|oid| db1.erases_a_line_of_oid(oid).unwrap())
            .collect::<Vec<_>>(),
        [true, false, true, true, true, true]
    );

    // OID 1 dl1 carries memberships {1, 2}: only front() (1) is tested, so bit 2 erases it.
    let db2 = open_memb("mb_2", SeqType::Protein).unwrap();
    assert_eq!(
        lines(&db2),
        [(0, 1), (1, 0), (2, 0), (3, 0), (4, 0), (5, 0)]
    );

    // Bits 31 and 32 (INT_MIN = 0x8000_0000) work on OID 4.
    let db31 = open_memb("mb_31", SeqType::Protein).unwrap();
    let db32 = open_memb("mb_32", SeqType::Protein).unwrap();
    assert_eq!(db31.defline_set(4).unwrap().deflines.len(), 1);
    assert_eq!(db32.defline_set(4).unwrap().deflines.len(), 1);
    assert_eq!(
        db32.defline_set(4).unwrap().deflines[0].title.as_deref(),
        Some(b"seq4_dl0 bit32".as_slice())
    );
    assert_eq!(
        db31.defline_set(4).unwrap().deflines[0].title.as_deref(),
        Some(b"seq4_dl1 bit31".as_slice())
    );
}

#[test]
fn memb_bit_conflicts_and_parse_order_match_ncbi() {
    // Parse order in ComputeMasks: SEQIDLIST before MEMB_BIT before TAXIDLIST.
    let err_si = open_memb("ord_si_mb", SeqType::Protein).unwrap_err();
    assert!(
        err_si.to_string().contains("has multiple SEQID lists"),
        "{err_si}"
    );
    let err_tx = open_memb("ord_mb_tx", SeqType::Protein).unwrap_err();
    assert!(
        err_tx
            .to_string()
            .contains("Cannot convert string 'abc' to Uint8"),
        "{err_tx}"
    );

    // Deferred conflict without NeedTotalsScan: open succeeds, build_oid_list fails.
    let db = open_memb("conflict_plain", SeqType::Protein).unwrap();
    let err = db.build_oid_list().unwrap_err();
    assert_eq!(err.ncbi_message().as_deref(), MEMB_CONFLICT);
    let site = super::super::throw_site(b"MEMB_BIT error: conflicting bit found.").unwrap();
    assert_eq!(
        (site.file, site.line, site.function),
        (
            "include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp",
            881,
            None
        )
    );

    // Parent 0 over child 1 conflicts; parent 1 over child 0 succeeds.
    let db_0_1 = open_memb("nest_0_1", SeqType::Protein).unwrap();
    assert_eq!(
        db_0_1
            .build_oid_list()
            .unwrap_err()
            .ncbi_message()
            .as_deref(),
        MEMB_CONFLICT
    );
    let db_1_0 = open_memb("nest_1_0", SeqType::Protein).unwrap();
    assert!(db_1_0.build_oid_list().is_ok());
    assert_eq!(lines(&db_1_0), MB1_LINES);

    // Conflict with NeedTotalsScan (GILIST without NSEQ+LENGTH): fails at open.
    let err_gi = open_memb("conflict_gi", SeqType::Protein).unwrap_err();
    assert_eq!(err_gi.ncbi_message().as_deref(), MEMB_CONFLICT);
}

#[test]
fn memb_bit_past_32_refuses_memberships_and_masklist_builds_oid_list() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-memb33-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let alias = dir.join("mb33.pal");
    std::fs::write(
        &alias,
        format!(
            "DBLIST {}\nMEMB_BIT 33\n",
            memb_fixtures().join("pm5").display()
        ),
    )
    .unwrap();
    let db = SeqDb::open(dir.join("mb33").to_str().unwrap(), SeqType::Protein).unwrap();
    // OID 2 has no memberships: deterministically erased without UB.
    assert_eq!(db.defline_set(2).unwrap().deflines.len(), 0);
    // OID 0 carries memberships: refused explicitly.
    let err = db.defline_set(0).unwrap_err();
    assert!(
        matches!(&err, SeqDbError::Unsupported { message, .. } if message.contains("past the 32 bits")),
        "{err}"
    );
    std::fs::remove_dir_all(&dir).unwrap();

    // MASKLIST + conflicting MEMB_BIT under NSEQ+LENGTH: read_mask_block reports OID-list error.
    let nog_cc = memb_fixtures().join("nogless").join("cc");
    let db_cc = SeqDb::open(nog_cc.to_str().unwrap(), SeqType::Nucleotide).unwrap();
    let range = db_cc.next_block(0, u64::MAX).unwrap();
    let mut block = super::super::MaskBlock::default();
    db_cc.read_mask_block(range, 0, &mut block);
    let err = block.ranges(0).unwrap_err();
    assert_eq!(err.error().ncbi_message().as_deref(), MEMB_CONFLICT);
}

#[test]
fn database_lookup_files_collects_alias_index_group_and_existing_dblist() {
    use super::database_lookup_files;
    // Plain nucleotide and protein names yield group alias + alias + index in lookup order.
    assert_eq!(
        database_lookup_files(
            b"x",
            SeqType::Nucleotide,
            None,
            DbUse::of_program("blastn"),
            None
        ),
        vec![b"index.alx".to_vec(), b"x.nal".to_vec(), b"x.nin".to_vec()]
    );
    assert_eq!(
        database_lookup_files(
            b"p5",
            SeqType::Protein,
            None,
            DbUse::of_program("blastn"),
            None
        ),
        vec![
            b"index.alx".to_vec(),
            b"p5.pal".to_vec(),
            b"p5.pin".to_vec()
        ]
    );
    // Multiple quoted names with spaces: stops at the first missing name (matching NCBI's
    // `resolve_in` short-circuit), and continues to the second name when the first exists.
    assert_eq!(
        database_lookup_files(
            b"\"sub dir/x1\" x2",
            SeqType::Nucleotide,
            None,
            DbUse::of_program("blastn"),
            None
        ),
        vec![
            os_path(b"sub dir/index.alx"),
            os_path(b"sub dir/x1.nal"),
            os_path(b"sub dir/x1.nin"),
        ]
    );
    let qdir = crate::utils::test_dir::TempDir::unique("losat-d19b-quoted");
    let sub = qdir.join("sub dir");
    std::fs::create_dir_all(&sub).unwrap();
    std::fs::write(sub.join("x1.nin"), b"x").unwrap();
    let quoted_arg = format!("\"{}\" x2", sub.join("x1").display());
    let quoted_got = database_lookup_files(
        quoted_arg.as_bytes(),
        SeqType::Nucleotide,
        None,
        DbUse::of_program("blastn"),
        None,
    );
    assert!(quoted_got.iter().any(|p| p == b"x2.nal"), "{quoted_got:?}");
    assert!(quoted_got.iter().any(|p| p == b"x2.nin"), "{quoted_got:?}");
    // Existing alias file expands DBLIST and stops on mutual recursion (before `compute_masks`
    // runs, so filter list paths like `SEQIDLIST` are not recorded on resolution failure).
    let dir = crate::utils::test_dir::TempDir::unique("losat-d19b-alias");
    std::fs::write(
        dir.join("a.nal"),
        b"TITLE a\nDBLIST v1 b\nSEQIDLIST ids.txt\n",
    )
    .unwrap();
    std::fs::write(dir.join("v1.nin"), b"x").unwrap();
    std::fs::write(dir.join("b.nal"), b"TITLE b\nDBLIST a\n").unwrap();
    let base = dir.join("a");
    let got = database_lookup_files(
        base.as_os_str().as_encoded_bytes(),
        SeqType::Nucleotide,
        None,
        DbUse::of_program("blastn"),
        None,
    );
    let has = crate::utils::test_dir::lists_file;
    assert!(has(&got, &dir.join("a.nal")));
    assert!(has(&got, &dir.join("b.nal")));
    assert!(has(&got, &dir.join("v1.nal")));
    assert!(has(&got, &dir.join("v1.nin")));
    assert!(!has(&got, &dir.join("ids.txt")));
    assert!(has(&got, &dir.join("index.alx")));

    // Valid alias records `compute_masks` paths: `SEQIDLIST`, `OIDLIST` primary + first-volume
    // fallback when primary is missing, and (on Unix) preserves backslashes literally just like
    // `compute_masks` (without `fix_delimiters`).
    let mask_dir = crate::utils::test_dir::TempDir::unique("losat-d19b-masks");
    let vol_dir = mask_dir.join("vols");
    std::fs::create_dir_all(&vol_dir).unwrap();
    std::fs::write(vol_dir.join("v1.nin"), b"x").unwrap();
    std::fs::write(
        mask_dir.join("m.nal"),
        b"TITLE m\nDBLIST v1\nOIDLIST mask.msk\nSEQIDLIST ids.txt\n",
    )
    .unwrap();
    let lookup_mask = |alias_name: &str| {
        database_lookup_files(
            mask_dir.join(alias_name).as_os_str().as_encoded_bytes(),
            SeqType::Nucleotide,
            Some(vol_dir.as_os_str().as_encoded_bytes()),
            DbUse::of_program("blastn"),
            None,
        )
    };
    let got_m = lookup_mask("m");
    assert!(has(&got_m, &mask_dir.join("mask.msk")), "{got_m:?}");
    assert!(has(&got_m, &vol_dir.join("mask.msk")), "{got_m:?}");
    assert!(has(&got_m, &mask_dir.join("ids.txt")), "{got_m:?}");
    // When primary OIDLIST already exists, `compute_masks` does not consult the volume fallback.
    std::fs::write(mask_dir.join("mask.msk"), b"x").unwrap();
    let got_m_present = lookup_mask("m");
    assert!(has(&got_m_present, &mask_dir.join("mask.msk")));
    assert!(
        !has(&got_m_present, &vol_dir.join("mask.msk")),
        "{got_m_present:?}"
    );
    #[cfg(unix)]
    {
        std::fs::write(
            mask_dir.join("bs.nal"),
            b"TITLE bs\nDBLIST v1\nOIDLIST sub\\mask.msk\nSEQIDLIST sub\\ids.txt\n",
        )
        .unwrap();
        let got_bs = lookup_mask("bs");
        assert!(has(&got_bs, &mask_dir.join(r"sub\mask.msk")), "{got_bs:?}");
        assert!(has(&got_bs, &vol_dir.join(r"sub\mask.msk")), "{got_bs:?}");
        assert!(has(&got_bs, &mask_dir.join(r"sub\ids.txt")), "{got_bs:?}");
        assert!(!has(&got_bs, &mask_dir.join("sub/mask.msk")), "{got_bs:?}");
        assert!(!has(&got_bs, &mask_dir.join("sub/ids.txt")), "{got_bs:?}");
    }

    // Finding 2 (a): local copy in cwd (`!skip_local`) is checked for DBLIST entries without a
    // directory when the alias sits in a BLASTDB directory.
    let case_b = crate::utils::test_dir::TempDir::unique("losat-d19b-local-copy");
    let b_dbs = case_b.join("dbs");
    std::fs::create_dir_all(&b_dbs).unwrap();
    std::fs::write(b_dbs.join("a.pal"), b"TITLE a\nDBLIST v1\n").unwrap();
    std::fs::write(b_dbs.join("v1.pin"), b"x").unwrap();
    let got_b = database_lookup_files(
        b"a",
        SeqType::Protein,
        Some(b_dbs.as_os_str().as_encoded_bytes()),
        DbUse::of_program("blastn"),
        None,
    );
    assert!(
        got_b.iter().any(|p| p == b"v1.pin"),
        "local copy v1.pin in cwd must be recorded: {got_b:?}"
    );

    // Finding 2 (b): DBLIST entry resolved via BLASTDB search path (and recursive alias inside
    // BLASTDB) records every checked `.pal`/`.pin` along the search path.
    let case_c = crate::utils::test_dir::TempDir::unique("losat-d19b-search-relookup");
    let c_dbs = case_c.join("dbs");
    std::fs::create_dir_all(&c_dbs).unwrap();
    std::fs::write(case_c.join("a.pal"), b"TITLE a\nDBLIST sub\n").unwrap();
    std::fs::write(c_dbs.join("sub.pal"), b"TITLE sub\nDBLIST v1\n").unwrap();
    std::fs::write(c_dbs.join("v1.pin"), b"x").unwrap();
    let got_c = database_lookup_files(
        case_c.join("a").as_os_str().as_encoded_bytes(),
        SeqType::Protein,
        Some(c_dbs.as_os_str().as_encoded_bytes()),
        DbUse::of_program("blastn"),
        None,
    );
    assert!(has(&got_c, &c_dbs.join("sub.pal")), "{got_c:?}");
    assert!(has(&got_c, &c_dbs.join("v1.pal")), "{got_c:?}");
    assert!(has(&got_c, &c_dbs.join("v1.pin")), "{got_c:?}");
}

// Line WQA D26: LOSAT Web's files of a database are those that the command line refuses
// (`SeqDb::read_paths`): besides the lookup candidates and the alias lists, each volume's
// component files (missing ones too) and the `MASKLIST` GI-mask files; the `OIDLIST` path beside
// the first volume only where the one beside the alias file is not a file.
#[test]
fn database_lookup_files_hold_the_volume_and_gi_mask_files() {
    use super::database_lookup_files;
    let dir = crate::utils::test_dir::TempDir::unique("losat-d26-lookup-files");
    let vols = dir.join("vols");
    std::fs::create_dir_all(&vols).unwrap();
    for ext in ["nin", "nhr", "nsq"] {
        std::fs::write(vols.join(format!("v.{ext}")), b"x").unwrap();
    }
    std::fs::write(dir.join("o.msk"), b"x").unwrap();
    std::fs::write(
        dir.join("m.nal"),
        format!(
            "TITLE m\nDBLIST v\nOIDLIST o.msk\nMASKLIST {}\n",
            dir.join("mk").display()
        ),
    )
    .unwrap();
    let m_path = dir.join("m");
    let m_bytes = m_path.as_os_str().as_encoded_bytes();
    let vols_bytes = vols.as_os_str().as_encoded_bytes();
    let got = database_lookup_files(
        m_bytes,
        SeqType::Nucleotide,
        Some(vols_bytes),
        DbUse::TOOL,
        None,
    );
    let has = |path: &std::path::Path| crate::utils::test_dir::lists_file(&got, path);
    for file in [
        dir.join("m.nal"),
        dir.join("o.msk"),
        dir.join("index.alx"),
        vols.join("v.nin"),
        vols.join("v.nsq"),
        vols.join("v.nog"),
        vols.join("v.ndb"),
        dir.join("mk.gni"),
        dir.join("mk.gno"),
    ] {
        assert!(has(&file), "{} in {got:?}", file.display());
    }
    for file in [vols.join("o.msk"), dir.join("mk.gnd"), vols.join("v.pin")] {
        assert!(!has(&file), "{} in {got:?}", file.display());
    }
    // The files whose presence the resolution checks come apart from those of what it found
    // (`windowmasker -out` counts only the former).
    let split = super::database_files(m_bytes, SeqType::Nucleotide, Some(vols_bytes), DbUse::TOOL);
    let within = |files: &[Vec<u8>], path: std::path::PathBuf| {
        crate::utils::test_dir::lists_file(files, &path)
    };
    for file in [dir.join("m.nal"), dir.join("o.msk"), dir.join("index.alx")] {
        assert!(within(&split.looked_up, file.clone()), "{}", file.display());
        assert!(!within(&split.found, file.clone()), "{}", file.display());
    }
    for file in [vols.join("v.nog"), vols.join("v.ndb"), dir.join("mk.gni")] {
        assert!(within(&split.found, file.clone()), "{}", file.display());
        assert!(
            !within(&split.looked_up, file.clone()),
            "{}",
            file.display()
        );
    }
    assert_eq!(split.looked_up.len() + split.found.len(), got.len());
}

// Line WQA D41: the missing file of a half id-index pair (`v.nni` beside `v.nnd`) is one that a
// run that looks up the ids its volumes hold (here `blastdbcheck`) opens only where the volume's sequences hold GIs, which only its headers tell. The check
// leaves it unread (`PendingRead::Headers`) and reads the headers only for a `-logfile` that names
// it: LOSAT Web's start of a run without `-logfile`, or with one that names another file, reads
// no header and does not count the file; one that names it reads the headers (these do not read:
// every kind, so the file is counted).
#[test]
fn the_headers_of_a_half_id_index_pair_are_read_only_for_a_logfile_that_names_it() {
    use super::database_lookup_files;
    let dir = crate::utils::test_dir::TempDir::unique("losat-d41-half-pair");
    for ext in ["nin", "nhr", "nsq", "nnd"] {
        std::fs::write(dir.join(format!("v.{ext}")), b"x").unwrap();
    }
    let base = dir.as_os_str().as_encoded_bytes();
    let name = [base, b"/v"].concat();
    let check = DbUse::of_program("blastdbcheck");
    let split = super::database_files(&name, SeqType::Nucleotide, Some(base), check);
    let nni = os_path(&[base, b"/v.nni"].concat());
    assert!(
        matches!(
            split.pending.as_slice(),
            [crate::seqdb::PendingRead::Headers { file, ext: "ni", .. }] if file.ends_with(b"v.nni")
        ),
        "{:?}",
        split.pending
    );
    let files = |log: Option<&[u8]>| {
        database_lookup_files(&name, SeqType::Nucleotide, Some(base), check, log)
    };
    let other_dir = [base, b"/o/v.nnd"].concat();
    let has = crate::utils::test_dir::lists_file;
    for log in [None, Some(b"v.nsi".as_slice()), Some(other_dir.as_slice())] {
        let got = files(log);
        assert!(!has(&got, &dir.join("v.nni")), "{log:?}: {got:?}");
        assert!(!got.iter().any(|file| file.ends_with(b"v.nnd")), "{got:?}");
    }
    for log in [nni.as_slice(), b"v.nni", b"o/v.nni"] {
        let got = files(Some(log));
        assert!(
            got.iter().any(|file| file.ends_with(b"v.nni")),
            "{log:?}: {got:?}"
        );
    }
    // A pair with both files is counted without the headers, and stays so for every `-logfile`
    // where the headers do not read (every kind held).
    std::fs::write(dir.join("v.nni"), b"x").unwrap();
    let complete = super::database_files(&name, SeqType::Nucleotide, Some(base), check);
    assert!(
        has(&complete.found, &dir.join("v.nni")),
        "{:?}",
        complete.found
    );
    for log in [None, Some(b"v.nni".as_slice()), Some(b"v.nnd".as_slice())] {
        let got = files(log);
        assert!(
            has(&got, &dir.join("v.nni")) && has(&got, &dir.join("v.nnd")),
            "{log:?}: {got:?}"
        );
    }
}

// DECISIONS 163: a file of a complete id-index pair that a `-logfile` names is no input of a
// `blastdbcheck` run where the volume's headers hold no id of its kind (the log of an earlier run completed
// the pair); every other file of the pair, and the pair for a `-logfile` that names another file
// or none (LOSAT Web staging), stays counted. `n4` holds GIs, `nogi4` does not (its ids are
// `ref|NC_..`), both with a string pair; the GI pair of `nogi4` is the one that `n4` has.
#[test]
fn a_complete_id_index_pair_is_no_input_for_a_logfile_that_names_a_kind_the_headers_lack() {
    use super::database_lookup_files;
    let fixtures = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/logfile_id_isam/db");
    let dir = crate::utils::test_dir::TempDir::unique("losat-d41-complete-pair");
    for form in ["n4", "nogi4"] {
        std::fs::create_dir_all(dir.join(form)).unwrap();
        for entry in std::fs::read_dir(fixtures.join(form)).unwrap() {
            let entry = entry.unwrap();
            std::fs::copy(entry.path(), dir.join(form).join(entry.file_name())).unwrap();
        }
    }
    for ext in ["nni", "nnd"] {
        std::fs::copy(
            fixtures.join("n4").join(format!("db.{ext}")),
            dir.join("nogi4").join(format!("db.{ext}")),
        )
        .unwrap();
    }
    let base = dir.as_os_str().as_encoded_bytes();
    let check = DbUse::of_program("blastdbcheck");
    let files = |form: &str, log: Option<&[u8]>| -> Vec<String> {
        let name = [base, b"/", form.as_bytes(), b"/db"].concat();
        let mut got: Vec<String> =
            database_lookup_files(&name, SeqType::Nucleotide, Some(base), check, log)
                .into_iter()
                .map(|file| String::from_utf8(file).unwrap())
                .map(|file| file_name(&file).to_owned())
                .filter(|file| matches!(&file[3..], "nsi" | "nsd" | "nni" | "nnd"))
                .collect();
        got.sort();
        got
    };
    let all = ["db.nnd", "db.nni", "db.nsd", "db.nsi"];
    for form in ["n4", "nogi4"] {
        for log in [
            None,
            Some(b"o/db.nin".as_slice()),
            Some(b"db.nti".as_slice()),
        ] {
            assert_eq!(files(form, log), all, "{form} {log:?}");
        }
    }
    // The headers hold GIs: the GI pair stays whichever of its files `-logfile` names.
    for ext in ["nni", "nnd"] {
        let log = [base, b"/n4/db.", ext.as_bytes()].concat();
        assert_eq!(files("n4", Some(log.as_slice())), all, "n4 {ext}");
    }
    // No GI in the headers: a `-logfile` naming a file of the GI pair does not count it; the
    // string pair (held) stays.
    let nni = [base, b"/nogi4/db.nni"].concat();
    assert_eq!(
        files("nogi4", Some(nni.as_slice())),
        ["db.nnd", "db.nsd", "db.nsi"]
    );
    let nnd = [base, b"/nogi4/./db.nnd"].concat();
    assert_eq!(
        files("nogi4", Some(nnd.as_slice())),
        ["db.nni", "db.nsd", "db.nsi"]
    );
    assert_eq!(files("nogi4", Some(b"db.nsi")), all);
    // Only the file that `-logfile` names leaves: one of the same name elsewhere leaves none
    // (review r1a L2).
    for log in [&b"db.nni"[..], b"x/db.nnd", b"nogi4/db.nni"] {
        assert_eq!(files("nogi4", Some(log)), all, "nogi4 {log:?}");
    }
}

// Line WQA D26 rounds 1 and 2: the files of a database that a run can open follow its program and
// its options (`DbUse`): a search of the sequences opens the volume's index, header and sequence
// files and the LMDB file, and where it looks the ids of its hits up (not `blastn`, `blastp`,
// `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`) the id indexes whose two files the volume has
// (string, GI and trace ids; line WQA D41); the LMDB lookup files of an id list or
// a taxonomy filter only with that option, the IPG index only with an IPG list, the column files
// and GI-mask files only with a mask option, the RPS files only for the RPS searches; a name that
// none of these can open is not a file the run reads. The volumes here are no real volumes: their
// index files do not read, so the LMDB names beside them are counted (`SeqDb::volume_lmdb_file`).
#[test]
fn database_files_follow_what_the_run_asks_for() {
    use super::database_lookup_files;
    let dir = crate::utils::test_dir::TempDir::unique("losat-d26-use");
    for ext in ["nin", "nhr", "nsq", "naa"] {
        std::fs::write(dir.join(format!("v.{ext}")), b"x").unwrap();
    }
    for ext in ["pin", "phr", "psq"] {
        std::fs::write(dir.join(format!("w.{ext}")), b"x").unwrap();
    }
    std::fs::write(
        dir.join("m.nal"),
        format!("TITLE m\nDBLIST v\nMASKLIST {}\n", dir.join("mk").display()),
    )
    .unwrap();
    let files = |name: &[u8], seqtype: SeqType, db_use: DbUse| -> Vec<String> {
        let base = dir.as_os_str().as_encoded_bytes();
        let name = [base, b"/", name].concat();
        database_lookup_files(&name, seqtype, Some(base), db_use, None)
            .iter()
            .map(|file| {
                let file = String::from_utf8_lossy(file).into_owned();
                crate::utils::test_dir::name_in_dir(&file, &dir)
                    .map_or(file.clone(), str::to_string)
            })
            .collect()
    };
    let with = |option: &str| {
        let mut db_use = DbUse::of_program("blastn");
        db_use.note_option(option, None);
        db_use
    };
    let has = |files: &[String], name: &str| files.iter().any(|file| file == name);
    // The plain search.
    let plain = files(b"m", SeqType::Nucleotide, DbUse::of_program("blastn"));
    for name in ["m.nal", "v.nin", "v.nhr", "v.nsq", "v.ndb"] {
        assert!(has(&plain, name), "{name} in {plain:?}");
    }
    for name in [
        "mk.gni", "mk.gno", "v.nog", "v.naa", "v.nba", "v.npi", "v.nos", "v.nto", "v.njs", "v.nhd",
        "v.pin", "v.rps", "m.njs", "m.ndb", "v.nsi", "v.nsd", "v.nni", "v.nnd", "v.nti", "v.ntd",
    ] {
        assert!(!has(&plain, name), "{name} in {plain:?}");
    }
    // The lookups of the ids that a volume holds open complete id-index pairs that it has, without
    // counting absent pairs (e.g. a volume with `.nsi`/`.nsd` and no `.nti`/`.ntd` does not count
    // `.nti`/`.ntd`).
    for (base, exts) in [("x", ["nsi", "nsd"]), ("y", ["nni", "nnd"])] {
        for ext in ["nin", "nhr", "nsq"].into_iter().chain(exts) {
            std::fs::write(dir.join(format!("{base}.{ext}")), b"x").unwrap();
        }
    }
    let strings = files(b"x", SeqType::Nucleotide, DbUse::of_program("blastdbcheck"));
    for name in ["x.nsi", "x.nsd"] {
        assert!(has(&strings, name), "{name} in {strings:?}");
    }
    for name in ["x.nti", "x.ntd", "x.nni", "x.nnd"] {
        assert!(!has(&strings, name), "{name} in {strings:?}");
    }
    let gis = files(b"y", SeqType::Nucleotide, DbUse::of_program("blastdbcheck"));
    assert!(has(&gis, "y.nni") && has(&gis, "y.nnd"), "{gis:?}");
    for name in ["y.nsi", "y.nsd", "y.nti", "y.ntd"] {
        assert!(!has(&gis, name), "{name} in {gis:?}");
    }
    // BLASTN, BLASTX, TBLASTN and TBLASTX, as RPSTBLASTN, write a hit from its own record: no id index.
    for program in ["blastn", "blastx", "tblastn", "tblastx"] {
        for (base, exts) in [("x", ["nsi", "nsd"]), ("y", ["nni", "nnd"])] {
            let own = files(
                base.as_bytes(),
                SeqType::Nucleotide,
                DbUse::of_program(program),
            );
            assert!(has(&own, &format!("{base}.nsq")), "{program} {own:?}");
            for ext in exts {
                let name = format!("{base}.{ext}");
                assert!(!has(&own, &name), "{program} {name} in {own:?}");
            }
        }
    }
    // A mask option (R-D26r3 M1, traced): the masks of a database whose alias files name GI
    // masks are those GI-mask files and the GI of each OID (`.nog`), never its volumes' columns;
    // the masks of any other database are its volumes' columns (the data files only where the
    // column's index file exists), never the `.nog`.
    for option in ["db_soft_mask", "db_hard_mask"] {
        let masked = files(b"m", SeqType::Nucleotide, with(option));
        for name in ["mk.gni", "mk.gno", "v.nog"] {
            assert!(has(&masked, name), "{option}: {name} in {masked:?}");
        }
        for name in ["v.naa", "v.nab", "v.nba", "v.nbb", "v.npi", "v.nos"] {
            assert!(!has(&masked, name), "{option}: {name} in {masked:?}");
        }
        let columns = files(b"v", SeqType::Nucleotide, with(option));
        for name in ["v.naa", "v.nab", "v.nac", "v.nba", "v.nza"] {
            assert!(has(&columns, name), "{option}: {name} in {columns:?}");
        }
        for name in ["v.nbb", "v.nbc", "v.nog", "mk.gni", "v.npi", "v.nos"] {
            assert!(!has(&columns, name), "{option}: {name} in {columns:?}");
        }
    }
    // An imported search strategy may hold any of the options, so it asks for all of them
    // (id-ISAM pairs only where the mate file exists).
    let imported = files(b"m", SeqType::Nucleotide, with("import_search_strategy"));
    for name in ["mk.gni", "v.nog", "v.nos", "v.nto"] {
        assert!(has(&imported, name), "{name} in {imported:?}");
    }
    for name in ["v.naa", "v.nnd", "v.nti"] {
        assert!(!has(&imported, name), "{name} in {imported:?}");
    }
    let imported = files(b"v", SeqType::Nucleotide, with("import_search_strategy"));
    assert!(
        has(&imported, "v.naa") && !has(&imported, "v.nog"),
        "{imported:?}"
    );
    // An id list or a taxonomy filter: the lookup files of its kind, not the masks nor the
    // lookup files of another kind (id-ISAM files only when the mate exists on disk).
    for (option, asked, others) in [
        (
            "gilist",
            &[][..],
            &["v.nni", "v.nnd", "v.nos", "v.nto", "v.npi"][..],
        ),
        (
            "negative_gilist",
            &[],
            &["v.nni", "v.nnd", "v.nos", "v.nto"],
        ),
        ("ipglist", &["v.npi", "v.npd"], &["v.nos", "v.nto"]),
        (
            "seqidlist",
            &["v.nos"],
            &["v.nti", "v.ntd", "v.nto", "v.ntf"],
        ),
        (
            "negative_seqidlist",
            &["v.nos"],
            &["v.nti", "v.ntd", "v.nto"],
        ),
        ("taxids", &["v.not", "v.ntf", "v.nto"], &["v.nos", "v.npi"]),
        ("negative_taxids", &["v.not", "v.ntf", "v.nto"], &["v.nos"]),
        ("taxidlist", &["v.not", "v.ntf", "v.nto"], &["v.nos"]),
        (
            "negative_taxidlist",
            &["v.not", "v.ntf", "v.nto"],
            &["v.nos"],
        ),
    ] {
        let filtered = files(b"m", SeqType::Nucleotide, with(option));
        for name in asked {
            assert!(has(&filtered, name), "{option}: {name} in {filtered:?}");
        }
        for name in others
            .iter()
            .chain(&["mk.gni", "v.nog", "v.naa", "v.nhd", "v.njs"])
        {
            assert!(!has(&filtered, name), "{option}: {name} in {filtered:?}");
        }
    }
    // When a volume has a GI pair, `-gilist` and `-import_search_strategy` count both files.
    let imported_gi = files(b"y", SeqType::Nucleotide, with("import_search_strategy"));
    assert!(
        has(&imported_gi, "y.nni") && has(&imported_gi, "y.nnd"),
        "{imported_gi:?}"
    );
    let gilist_gi = files(b"y", SeqType::Nucleotide, with("gilist"));
    assert!(
        has(&gilist_gi, "y.nni") && has(&gilist_gi, "y.nnd"),
        "{gilist_gi:?}"
    );
    // The RPS files belong to the RPS searches only.
    let prot_core = ["w.pin", "w.phr", "w.psq", "w.pdb"];
    let blastp = files(b"w", SeqType::Protein, DbUse::of_program("blastp"));
    let rps = files(b"w", SeqType::Protein, DbUse::of_program("rpsblast"));
    for name in prot_core {
        assert!(has(&blastp, name) && has(&rps, name), "{name}");
    }
    for name in ["w.rps", "w.loo", "w.aux", "w.freq"] {
        assert!(!has(&blastp, name), "{name} in {blastp:?}");
        assert!(has(&rps, name), "{name} in {rps:?}");
    }
    // blastdbcheck's `-cdd_delta` reads the RPS files and the two files of the CDD delta search
    // (dev's #1660); without it, no RPS file.
    let mut cdd_delta = DbUse::of_program("blastdbcheck");
    cdd_delta.note_option("cdd_delta", None);
    let checked = files(b"w", SeqType::Protein, cdd_delta);
    let unchecked = files(b"w", SeqType::Protein, DbUse::of_program("blastdbcheck"));
    for name in ["w.rps", "w.loo", "w.aux", "w.freq", "w.wcounts", "w.obsr"] {
        assert!(has(&checked, name), "{name} in {checked:?}");
        assert!(!has(&unchecked, name), "{name} in {unchecked:?}");
    }
    assert!(!has(&rps, "w.wcounts") && !has(&rps, "w.obsr"), "{rps:?}");
    // rpsblast and rpstblastn open `.freq` only with composition-based statistics (R-D26r3 L1,
    // traced): `-comp_based_stats 0` leaves it out, an imported strategy keeps it.
    for program in ["rpsblast", "rpstblastn"] {
        let mut no_cbs = DbUse::of_program(program);
        no_cbs.note_option("comp_based_stats", Some(std::ffi::OsStr::new("0")));
        let without = files(b"w", SeqType::Protein, no_cbs);
        assert!(!has(&without, "w.freq"), "{program}: {without:?}");
        for name in ["w.rps", "w.loo", "w.aux"] {
            assert!(has(&without, name), "{program}: {name} in {without:?}");
        }
        let mut cbs = DbUse::of_program(program);
        cbs.note_option("comp_based_stats", Some(std::ffi::OsStr::new("1")));
        assert!(
            has(&files(b"w", SeqType::Protein, cbs), "w.freq"),
            "{program}"
        );
        no_cbs.note_option("import_search_strategy", None);
        assert!(
            has(&files(b"w", SeqType::Protein, no_cbs), "w.freq"),
            "{program}"
        );
    }
    // A tool that reads the sequences in OID order opens the alias files and each volume's
    // index, header, sequence and LMDB files only (dev's WW4c runs dustmasker and segmasker in
    // LOSAT Web); makeblastdb's copy and makembindex's `-db_mask` also open the masks.
    for program in ["dustmasker", "windowmasker", "makembindex"] {
        let reader = files(b"m", SeqType::Nucleotide, DbUse::of_program(program));
        for name in ["m.nal", "v.nin", "v.nhr", "v.nsq", "v.ndb"] {
            assert!(has(&reader, name), "{program}: {name} in {reader:?}");
        }
        for name in [
            "v.nsi", "v.nsd", "v.nog", "v.naa", "mk.gni", "mk.gno", "v.nnd", "v.nti", "v.nos",
            "v.nto", "v.nhd", "v.njs", "m.njs",
        ] {
            assert!(!has(&reader, name), "{program}: {name} in {reader:?}");
        }
    }
    let mut db_mask = DbUse::of_program("makembindex");
    db_mask.note_option("db_mask", None);
    for (label, db_use) in [
        ("makeblastdb", DbUse::of_program("makeblastdb")),
        ("db_mask", db_mask),
    ] {
        let copy = files(b"m", SeqType::Nucleotide, db_use);
        for name in [
            "v.nin", "v.nhr", "v.nsq", "v.naa", "v.nab", "v.nba", "v.nog", "mk.gni", "mk.gno",
        ] {
            assert!(has(&copy, name), "{label}: {name} in {copy:?}");
        }
        for name in [
            "v.nsi", "v.nsd", "v.nnd", "v.nos", "v.nto", "v.nhd", "v.njs", "m.njs",
        ] {
            assert!(!has(&copy, name), "{label}: {name} in {copy:?}");
        }
    }
    let segmasker = files(b"w", SeqType::Protein, DbUse::of_program("segmasker"));
    for name in prot_core {
        assert!(has(&segmasker, name), "{name} in {segmasker:?}");
    }
    for name in ["w.psi", "w.psd", "w.pog", "w.rps"] {
        assert!(!has(&segmasker, name), "{name} in {segmasker:?}");
    }
    // A tool that none of the others is may open all of them, but not the RPS files.
    let tool = files(b"m", SeqType::Nucleotide, DbUse::TOOL);
    for name in [
        "v.nsi", "v.nog", "v.naa", "v.nnd", "v.nos", "v.nhd", "v.njs", "mk.gni", "m.njs",
    ] {
        assert!(has(&tool, name), "{name} in {tool:?}");
    }
}

// A version 5 volume keeps its string ids, its trace ids among them, in its LMDB file (traced):
// a run opens no string index of it, except a tool that opens every file, and the lookups of
// its own ids no trace-id index; a list of trace ids still opens the trace-id index.
#[test]
fn version_5_volumes_look_string_ids_up_in_lmdb() {
    use super::database_lookup_files;
    let dir = crate::utils::test_dir::TempDir::unique("losat-d26-v5-ids");
    let fixture =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in/db");
    for ext in ["nin", "nhr", "nsq", "ndb", "nos", "not", "ntf", "nto"] {
        std::fs::copy(
            fixture.join(format!("s3gb.{ext}")),
            dir.join(format!("s3gb.{ext}")),
        )
        .unwrap();
    }
    for ext in ["nsi", "nsd", "nti", "ntd"] {
        std::fs::write(dir.join(format!("s3gb.{ext}")), b"x").unwrap();
    }
    let files = |db_use: DbUse| -> Vec<String> {
        let base = dir.as_os_str().as_encoded_bytes();
        let name = [base, b"/s3gb"].concat();
        database_lookup_files(&name, SeqType::Nucleotide, Some(base), db_use, None)
            .iter()
            .map(|file| String::from_utf8_lossy(file).into_owned())
            .filter_map(|file| crate::utils::test_dir::name_in_dir(&file, &dir).map(str::to_string))
            .collect()
    };
    let with = |option: &str| {
        let mut db_use = DbUse::of_program("blastn");
        db_use.note_option(option, Some(std::ffi::OsStr::new("list.txt")));
        db_use
    };
    let has = |files: &[String], name: &str| files.iter().any(|file| file == name);
    let plain = files(DbUse::of_program("blastn"));
    assert!(
        has(&plain, "s3gb.nin") && has(&plain, "s3gb.ndb"),
        "{plain:?}"
    );
    for name in ["s3gb.nsi", "s3gb.nsd", "s3gb.nti", "s3gb.ntd"] {
        assert!(!has(&plain, name), "{name} in {plain:?}");
    }
    let seqids = files(with("seqidlist"));
    assert!(has(&seqids, "s3gb.nos"), "{seqids:?}");
    assert!(!has(&seqids, "s3gb.nsi"), "{seqids:?}");
    let mut trace_ids = DbUse::of_program("blastn");
    trace_ids.note_list(crate::seqdb::id_list::IdListKind::Ti);
    // Complete TI pair present: an alias `TILIST` opens `.nti` and `.ntd` on version 5.
    let trace_both = files(trace_ids);
    assert!(
        has(&trace_both, "s3gb.nti") && has(&trace_both, "s3gb.ntd"),
        "{trace_both:?}"
    );
    // Absent TI pair on both sides: neither `.nti` nor `.ntd` is counted.
    std::fs::remove_file(dir.join("s3gb.nti")).unwrap();
    std::fs::remove_file(dir.join("s3gb.ntd")).unwrap();
    let trace_absent = files(trace_ids);
    assert!(
        !has(&trace_absent, "s3gb.nti") && !has(&trace_absent, "s3gb.ntd"),
        "{trace_absent:?}"
    );
    // Half TI pair (`.ntd` present, `.nti` absent): an alias `TILIST` counts `.nti` (its mate
    // exists), not `.ntd` (its mate is absent).
    std::fs::write(dir.join("s3gb.ntd"), b"x").unwrap();
    let trace_half = files(trace_ids);
    assert!(has(&trace_half, "s3gb.nti"), "{trace_half:?}");
    assert!(!has(&trace_half, "s3gb.ntd"), "{trace_half:?}");
    assert!(!has(&trace_half, "s3gb.nsi"), "{trace_half:?}");
    let tool = files(DbUse::TOOL);
    assert!(has(&tool, "s3gb.nsi") && has(&tool, "s3gb.nti"), "{tool:?}");
}

#[test]
fn each_tool_reads_what_its_options_ask_for() {
    // R-D26r3 M1 (line WQA D26): the tools that look a database up by their options open what
    // their options ask for, as traced (fix-d26/i26g/t1-t4), read by `log_inputs::db_use`.
    use super::database_lookup_files;
    let dir = crate::utils::test_dir::TempDir::unique("losat-d26-tools");
    // `v` has a string index and a GI index: the lookups of the ids that its sequences hold
    // (blastdbcheck, blast_formatter) open the id indexes that a volume has.
    for ext in ["nin", "nhr", "nsq", "naa", "nsi", "nsd", "nni", "nnd"] {
        std::fs::write(dir.join(format!("v.{ext}")), b"x").unwrap();
    }
    for ext in ["pin", "phr", "psq"] {
        std::fs::write(dir.join(format!("w.{ext}")), b"x").unwrap();
    }
    std::fs::write(
        dir.join("m.nal"),
        format!("TITLE m\nDBLIST v\nMASKLIST {}\n", dir.join("mk").display()),
    )
    .unwrap();
    let files = |name: &[u8], seqtype: SeqType, db_use: DbUse| -> Vec<String> {
        let base = dir.as_os_str().as_encoded_bytes();
        let name = [base, b"/", name].concat();
        database_lookup_files(&name, seqtype, Some(base), db_use, None)
            .iter()
            .map(|file| {
                let file = String::from_utf8_lossy(file).into_owned();
                crate::utils::test_dir::name_in_dir(&file, &dir)
                    .map_or(file.clone(), str::to_string)
            })
            .collect()
    };
    let run = |program: &str, words: &str, name: &str| -> Vec<String> {
        let words: Vec<&str> = words.split(' ').filter(|word| !word.is_empty()).collect();
        let seqtype = if name == "w" {
            SeqType::Protein
        } else {
            SeqType::Nucleotide
        };
        let (db_use, _) = crate::report::log_inputs::db_use(program, &words);
        files(name.as_bytes(), seqtype, db_use)
    };
    let check = |program: &str, words: &str, name: &str, read: &[&str], unread: &[&str]| {
        let opened = run(program, words, name);
        for file in read {
            assert!(
                opened.iter().any(|f| f == file),
                "{program} {words} on {name}: {file} not in {opened:?}"
            );
        }
        for file in unread {
            assert!(
                !opened.iter().any(|f| f == file),
                "{program} {words} on {name}: {file} in {opened:?}"
            );
        }
    };
    let ids = ["v.nsi", "v.nsd", "v.nni", "v.nnd"];
    let absent_ids = ["v.nti", "v.ntd"];
    let columns = ["v.naa", "v.nab", "v.nba"];
    let gi_masks = ["mk.gni", "mk.gno", "v.nog"];
    let taxids = ["v.ntf", "v.nto", "v.not"];
    let every_kind = [
        &ids[..],
        &absent_ids[..],
        &columns,
        &gi_masks,
        &taxids,
        &["v.npi", "v.nos"],
    ]
    .concat();

    // blastdbcmd: the retrieval reads what its -outfmt writes, the lookups of its ids, and the
    // masks that its -outfmt and -mask_sequence_with ask for.
    let opening = ["m.nal", "v.nin", "v.ndb"];
    check(
        "blastdbcmd",
        "-entry all",
        "m",
        &[&opening[..], &["v.nhr", "v.nsq"]].concat(),
        &every_kind,
    );
    check(
        "blastdbcmd",
        "-db m",
        "m",
        &opening,
        &[&every_kind[..], &["v.nhr", "v.nsq"]].concat(),
    );
    check(
        "blastdbcmd",
        "-entry all -outfmt %l",
        "v",
        &["v.nsq"],
        &["v.nhr"],
    );
    check(
        "blastdbcmd",
        "-entry all -outfmt %l",
        "w",
        &["w.pin"],
        &["w.psq", "w.phr"],
    );
    check(
        "blastdbcmd",
        "-entry all -outfmt %h",
        "v",
        &["v.nsq"],
        &["v.nhr"],
    );
    check(
        "blastdbcmd",
        "-entry all -outfmt %a",
        "v",
        &["v.nhr"],
        &["v.nsq"],
    );
    // `-entry` / `-entry_batch` ask only for the kinds present in the request (and only for pairs
    // whose mate exists on disk).
    check(
        "blastdbcmd",
        "-entry n3",
        "v",
        &["v.nsi", "v.nsd"],
        &[
            "v.nni", "v.nnd", "v.nti", "v.ntd", "v.ntf", "v.nto", "v.not",
        ],
    );
    // A bare number reads the string pair where the database finds it as no GI: a complete pair
    // counts as read until a `-logfile` names one of its files (DECISIONS 166).
    check(
        "blastdbcmd",
        "-entry 1001",
        "v",
        &["v.nni", "v.nnd", "v.nsi", "v.nsd"],
        &["v.nti", "v.ntd", "v.ntf", "v.nto", "v.not"],
    );
    check(
        "blastdbcmd",
        "-entry_batch -",
        "v",
        &["v.nsi", "v.nsd", "v.nni", "v.nnd"],
        &["v.nti", "v.ntd", "v.ntf", "v.nto", "v.not"],
    );
    check("blastdbcmd", "-ipg 7", "v", &["v.npi", "v.npd"], &ids);
    check(
        "blastdbcmd",
        "-taxids 9606",
        "v",
        &["v.ntf", "v.nto"],
        &["v.not", "v.nsi"],
    );
    check(
        "blastdbcmd",
        "-tax_info",
        "v",
        &["v.ntf"],
        &["v.nto", "v.not", "v.nhr", "v.nsq"],
    );
    // -mask_sequence_with checks its id against the algorithms of a column database; it reads
    // the masks where the format writes letters (FASTA, %s), not with %b.
    let mask = "-mask_sequence_with 0";
    check(
        "blastdbcmd",
        &format!("-entry all -outfmt %b {mask}"),
        "m",
        &["v.nhr", "v.nsq"],
        &[&columns[..], &gi_masks].concat(),
    );
    check(
        "blastdbcmd",
        &format!("-entry all -outfmt %b {mask}"),
        "v",
        &columns,
        &["v.nog"],
    );
    check(
        "blastdbcmd",
        &format!("-entry all -outfmt %s {mask}"),
        "m",
        &gi_masks,
        &columns,
    );
    check(
        "blastdbcmd",
        &format!("-entry all {mask}"),
        "v",
        &columns,
        &["v.nog"],
    );
    check(
        "blastdbcmd",
        "-entry all -outfmt %m",
        "m",
        &gi_masks,
        &columns,
    );
    // -info reads the algorithms: the GI-mask files (no .nog), or the columns.
    check(
        "blastdbcmd",
        "-info",
        "m",
        &["mk.gni", "mk.gno"],
        &[&columns[..], &["v.nog", "v.nhr", "v.nsq"]].concat(),
    );
    check("blastdbcmd", "-info", "v", &columns, &["v.nog"]);
    // NCBI's Run reads -info before -metadata and the retrieval.
    check(
        "blastdbcmd",
        "-info -entry all -metadata",
        "v",
        &columns,
        &["v.nhr", "v.nsq", "v.njs"],
    );
    // -metadata lists every file of each volume and the alias files' metadata, not the GI masks.
    check(
        "blastdbcmd",
        "-metadata",
        "m",
        &["m.njs", "v.nhr", "v.nsq", "v.nsi", "v.naa", "v.nog"],
        &["mk.gni", "v.ndb-lock"],
    );

    // blastdb_aliastool: the lookups of its lists' ids, and the lengths of the sequences.
    check(
        "blastdb_aliastool",
        "-gilist g.txt -db v",
        "v",
        &["v.nni", "v.nnd", "v.nsq"],
        &["v.nhr", "v.nsi", "v.ntf", "v.naa"],
    );
    check(
        "blastdb_aliastool",
        "-seqidlist s.txt -db v",
        "v",
        &["v.nsi", "v.nsd", "v.nsq"],
        &["v.nhr", "v.nni", "v.naa"],
    );
    check(
        "blastdb_aliastool",
        "-taxidlist t.txt -db v",
        "v",
        &["v.ntf", "v.nto", "v.nsq"],
        &["v.not", "v.nhr", "v.nni"],
    );
    check(
        "blastdb_aliastool",
        "-dblist v -out a",
        "v",
        &["v.nin"],
        &[&every_kind[..], &["v.nhr", "v.nsq"]].concat(),
    );

    // blastdbcheck: the sequences and the lookups of their ids (-no_isam: none).
    check(
        "blastdbcheck",
        "-db v",
        "v",
        &[&ids[..], &["v.nhr", "v.nsq"]].concat(),
        &[&absent_ids[..], &columns[..], &taxids].concat(),
    );
    check(
        "blastdbcheck",
        "-db v -no_isam",
        "v",
        &["v.nhr", "v.nsq"],
        &[&ids[..], &columns].concat(),
    );

    // blast_formatter: the sequences and their lookups for the formats that show them (every
    // report but 8, 9, 11 and 12, JSON and XML2 only to a file; WQA DECISIONS 186; SAM and the
    // organism report as an archive of any program reads them until the archive's program is
    // read, below), and what the archive's options ask (a taxid list, the filtering algorithm's
    // descriptions).
    let sequences = [&ids[..], &["v.nhr", "v.nsq"]].concat();
    for outfmt in [
        "0",
        "4",
        "5",
        "6",
        "7 qseqid",
        "10",
        "13 -out x",
        "14 -out x",
        "15",
        "16",
        "17",
        "18",
        "20",
    ] {
        check(
            "blast_formatter",
            &format!("-outfmt {outfmt}"),
            "v",
            &sequences,
            &columns,
        );
    }
    for outfmt in ["8", "9", "11", "12", "13", "14 -out -"] {
        check(
            "blast_formatter",
            &format!("-outfmt {outfmt}"),
            "v",
            &["v.nin"],
            &sequences,
        );
    }
    // `-out` before `-outfmt` counts as after it.
    check(
        "blast_formatter",
        "-out x -outfmt 14",
        "v",
        &sequences,
        &columns,
    );
    // A format of another program (`-outfmt 19`, igblastn's AIRR format) ends the run before the
    // database opens (`formats_before_database`).
    check(
        "blast_formatter",
        "-outfmt 19",
        "v",
        &[],
        &[&["v.nin"][..], &sequences[..]].concat(),
    );
    check("blast_formatter", "", "v", &sequences, &columns);
    let archived = |name: &str, taxid_list: bool, filtering: bool| {
        let (mut db_use, _) =
            crate::report::log_inputs::db_use("blast_formatter", &["-outfmt", "8"]);
        db_use.note_archive_options(taxid_list, filtering, None);
        files(name.as_bytes(), SeqType::Nucleotide, db_use)
    };
    // SAM and the organism report read by the archive's program (WQA DECISIONS 187, the native
    // open trace): SAM of an archive that is not blastn's ends the run before the database
    // opens; the organism report reads the letters of nucleotide subjects alone.
    let of_program = |outfmt: &str, name: &'static str, nucleotide: bool| {
        let (mut db_use, _) =
            crate::report::log_inputs::db_use("blast_formatter", &["-outfmt", outfmt]);
        let program = crate::blast_formatter::ProgramType {
            name,
            subject_nucleotide: nucleotide,
            blastn: name == "blastn",
        };
        db_use.note_archive_options(false, false, Some(program));
        files(b"v", SeqType::Nucleotide, db_use)
    };
    let headers = [&ids[..], &["v.nhr"]].concat();
    for (outfmt, name, nucleotide, read) in [
        ("17", "blastn", true, &sequences[..]),
        ("17", "tblastx", true, &[][..]),
        ("17", "blastx", false, &[][..]),
        ("18", "tblastx", true, &sequences[..]),
        ("18", "blastx", false, &headers[..]),
    ] {
        let got = of_program(outfmt, name, nucleotide);
        let mut want: Vec<&str> = read.to_vec();
        if !read.is_empty() {
            want.push("v.nin");
        }
        for file in &want {
            assert!(
                got.iter().any(|f| f == file),
                "{outfmt} {name}: {file} not in {got:?}"
            );
        }
        for file in sequences.iter().chain(&["v.nin"]) {
            if !want.contains(file) {
                assert!(
                    !got.iter().any(|f| f == file),
                    "{outfmt} {name}: {file} in {got:?}"
                );
            }
        }
    }
    let plain = archived("m", false, false);
    let filtered = archived("m", false, true);
    let restricted = archived("v", true, false);
    let columned = archived("v", false, true);
    for file in ["mk.gni", "mk.gno"] {
        assert!(
            !plain.iter().any(|f| f == file) && filtered.iter().any(|f| f == file),
            "{file}"
        );
    }
    assert!(
        !filtered.iter().any(|f| f == "v.nog" || f == "v.naa"),
        "{filtered:?}"
    );
    assert!(columned.iter().any(|f| f == "v.naa"), "{columned:?}");
    // The archive's taxid list reads the taxids of the database and the OIDs of each, not the
    // taxids of each OID (traced).
    for file in ["v.ntf", "v.nto"] {
        assert!(
            restricted.iter().any(|f| f == file),
            "{file} not in {restricted:?}"
        );
    }
    assert!(!restricted.iter().any(|f| f == "v.not"), "{restricted:?}");
}

#[test]
fn v5_compare_seq_id_and_set_ops_match_ncbi_semantics() {
    use super::{compare_seq_id, set_difference_by, set_intersection_by, validate_compare_seqids};

    let cmp = |a: &[u8], b: &[u8]| {
        compare_seq_id(
            a,
            Some(b"test.txt"),
            "an alias file's SEQIDLIST",
            b,
            None,
            "the search's -seqidlist",
        )
    };

    // Versioned vs unversioned: equal under s_CompareSeqId (neither is less than the other).
    assert!(!cmp(b"NP_000103.1", b"NP_000103").unwrap());
    assert!(!cmp(b"NP_000103", b"NP_000103.1").unwrap());
    // Distinct versions order lexicographically.
    assert!(cmp(b"NP_000103.1", b"NP_000103.2").unwrap());
    assert!(!cmp(b"NP_000103.2", b"NP_000103.1").unwrap());
    // Local ids compare case-insensitively under CSeq_id::Compare.
    assert!(!cmp(b"loc7", b"LOC7").unwrap());
    assert!(!cmp(b"LOC7", b"loc7").unwrap());
    // Unparseable FASTA form raises NCBI's CSeqIdException error.
    assert!(cmp(b"sp||", b"NP_000103.1").is_err());

    // Lists without differently spelled equivalent ids pass the strict-weak-ordering guard and
    // sort uniquely by bytewise `<` (matching NCBI's std::sort + set_intersection/set_difference).
    let mut a = vec![
        b"NP_000118.1".to_vec(),
        b"NP_000103".to_vec(),
        b"LOC7".to_vec(),
    ];
    let mut b = vec![
        b"loc7".to_vec(),
        b"NP_000103.1".to_vec(),
        b"P10102.1".to_vec(),
    ];
    a.sort_unstable();
    b.sort_unstable();
    validate_compare_seqids(a.as_slice(), Some(b"test.txt"), "an alias file's SEQIDLIST").unwrap();
    validate_compare_seqids(b.as_slice(), None, "the search's -seqidlist").unwrap();

    let mut less_lr = |x: &[u8], y: &[u8]| cmp(x, y);
    let mut less_rl = |x: &[u8], y: &[u8]| cmp(x, y);
    let inter =
        set_intersection_by(a.as_slice(), b.as_slice(), &mut less_lr, &mut less_rl).unwrap();
    assert_eq!(inter, vec![b"NP_000103".as_slice()]);
    // Single-element case-different local ids compare equal directly.
    let single_lhs = [b"LOC7".to_vec()];
    let single_rhs = [b"loc7".to_vec()];
    assert_eq!(
        set_intersection_by(
            single_lhs.as_slice(),
            single_rhs.as_slice(),
            &mut less_lr,
            &mut less_rl
        )
        .unwrap(),
        vec![b"LOC7".as_slice()]
    );

    let diff = set_difference_by(a.as_slice(), b.as_slice(), &mut less_lr, &mut less_rl).unwrap();
    assert_eq!(diff, vec![b"LOC7".as_slice(), b"NP_000118.1".as_slice()]);

    // Multiset semantics of std::set_difference: duplicate entries are preserved when not deduped.
    let dup_lhs = [b"NP_000103.1".to_vec(), b"NP_000103.1".to_vec()];
    let dup_rhs = [b"NP_000103.1".to_vec()];
    let dup_diff = set_difference_by(
        dup_lhs.as_slice(),
        dup_rhs.as_slice(),
        &mut less_lr,
        &mut less_rl,
    )
    .unwrap();
    assert_eq!(dup_diff, vec![b"NP_000103.1".as_slice()]);
}

#[test]
fn v5_rejects_non_strict_weak_equivalent_seqid_pairs() {
    use super::validate_compare_seqids;

    let check = |ids: &[&[u8]]| {
        let mut owned: Vec<Vec<u8>> = ids.iter().map(|s| s.to_vec()).collect();
        owned.sort_unstable();
        validate_compare_seqids(
            owned.as_slice(),
            Some(b"test.txt"),
            "an alias file's SEQIDLIST",
        )
    };

    // Unversioned + versioned pairs (all three permutations from the review probe), case-variant
    // local/accession pairs, cross-database accession pairs, and chainless/chained PDB pairs must
    // be explicitly refused.
    for pair in [
        &[
            b"NP_000103".as_slice(),
            b"NP_000103.1".as_slice(),
            b"NP_000103.2".as_slice(),
        ][..],
        &[b"NP_000103.2", b"NP_000103", b"NP_000103.1"],
        &[b"NP_000103.1", b"NP_000103.2", b"NP_000103"],
        &[b"LOC7", b"loc7"],
        &[b"NP_000103.1", b"np_000103.1"],
        &[b"gb|AB000001.1|", b"emb|AB000001.1|"],
        &[b"pdb|1ABC|A", b"pdb|1ABC|"],
        &[b"123", b"gi|123"],
        &[b"loc7", b"lcl|loc7"],
    ] {
        let err = check(pair).unwrap_err();
        let text = err.to_error().to_string();
        assert!(
            text.contains("holds two differently spelled Seq-ids"),
            "unexpected error for {pair:?}: {text}"
        );
    }

    // Distinct versions without the unversioned form, unsorted non-equivalent ids, bare GI vs
    // local integer (`123` parses as GI under `fParse_AnyRaw`), single-entry lists, and identical
    // bytewise duplicates (even unparseable ones, where s_CompareSeqId short-circuits id1 == id2)
    // are allowed.
    for ok in [
        &[][..],
        &[b"NP_000103".as_slice()],
        &[b"NP_000118.1", b"NP_000103.1"],
        &[b"NP_000103.2", b"NP_000103.1", b"LOC7"],
        &[b"123", b"lcl|123"],
        &[b"NP_000103.1", b"NP_000103.1"],
        &[b"sp||", b"sp||"],
    ] {
        assert!(check(ok).is_ok(), "unexpected refusal for {ok:?}");
    }

    // One common exception text across all unparseable entries raises NCBI's CSeqIdException
    // (including two distinct NUL-prefixed tokens whose C-string `what()` is identical).
    for unparseable in [
        &[b"sp||".as_slice(), b"NP_000103.1".as_slice()][..],
        &[b"NP_000103", b"NP_000103.1", b"sp||"],
        &[b"\x00aaa", b"\x00bbb", b"NP_000103.1"],
    ] {
        let err = check(unparseable).unwrap_err().to_error();
        assert!(err.ncbi_exception().is_some(), "{unparseable:?}: {err}");
    }

    // Two or more distinct exception texts depend on the C++ library's sort order and are refused
    // identically across all input permutations.
    for multi_exc in [
        &[
            b"sp||".as_slice(),
            b"tr||".as_slice(),
            b"NP_000103.1".as_slice(),
        ][..],
        &[b"tr||", b"sp||", b"NP_000103.1"],
        &[b"NP_000103.1", b"sp||", b"tr||"],
        &[b"NP_000103.1", b"tr||", b"sp||"],
        &[b"\x00aaa", b"PM\x00bbb"],
    ] {
        let err = check(multi_exc).unwrap_err().to_error().to_string();
        assert!(
            err.contains("fail NCBI's Seq-id comparison with different exceptions"),
            "{multi_exc:?}: {err}"
        );
    }

    // A Seq-id that posts a warning alongside an unparseable token is refused (step 1 before
    // step 3) regardless of whether the warning sorts before or after the unparseable token.
    // `AAAAA01P000001` (5+8 with protein flag `P` and division 0) posts accguide warning 11.
    for warn_and_bad in [
        [b"AAAAA01P000001".as_slice(), b"sp||".as_slice()],
        [b"\x00bad".as_slice(), b"AAAAA01P000001".as_slice()],
    ] {
        let err = check(&warn_and_bad).unwrap_err().to_error().to_string();
        assert!(
            err.contains("posts a Seq-id warning"),
            "{warn_and_bad:?}: {err}"
        );
    }

    // End-to-end SeqDb::restrict_seqids checks over the idlist fixtures:
    // 1. Without a search seqid list, an alias SEQIDLIST with equivalent spellings opens normally.
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let open_id =
        |name: &str| SeqDb::open(idlist.join(name).to_str().unwrap(), SeqType::Protein).unwrap();
    let read_list = |name: &str, negative: bool| {
        let bytes = std::fs::read(idlist.join(name)).unwrap();
        let mut warns = Vec::new();
        let file = super::super::seqidlist::read_si_list(&bytes, &mut warns).unwrap();
        super::super::filter::SeqidList { negative, file }
    };
    for alias in ["g_sqamb0", "g_sqamb1", "g_sqamb2"] {
        let db = open_id(alias);
        assert_eq!(lines(&db), [(1, 1)], "{alias}");
        // 2. With -seqidlist or -negative_seqidlist, the ambiguous alias SEQIDLIST is refused.
        for (list_name, negative) in [
            ("u_np103v.txt", false),
            ("u_np103_1.txt", false),
            ("u_np103_2.txt", false),
            ("u_p10102.txt", true),
        ] {
            let mut db = open_id(alias);
            let mut warnings = Vec::new();
            let err = db
                .restrict_seqids(&read_list(list_name, negative), &mut warnings)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("an alias file's SEQIDLIST holds two differently spelled Seq-ids"),
                "{alias} + {list_name} (neg={negative}): {err}"
            );
        }
    }
    // 3. Clean alias SEQIDLIST + ambiguous -seqidlist is refused without naming the alias file
    // path, while ambiguous -negative_seqidlist succeeds (NCBI sorts negative_seqidlist with `<`).
    let mut db = open_id("g_sq");
    let mut warnings = Vec::new();
    let err = db
        .restrict_seqids(&read_list("u_np103_amb.txt", false), &mut warnings)
        .unwrap_err()
        .to_string();
    assert!(
        err.starts_with(
            "unsupported database: the search's -seqidlist holds two differently spelled Seq-ids"
        ),
        "{err}"
    );
    assert!(
        !err.contains("sq_v5.txt"),
        "must not name alias path: {err}"
    );
    let mut db = open_id("g_sq");
    let mut warnings = Vec::new();
    db.restrict_seqids(&read_list("u_np103_amb.txt", true), &mut warnings)
        .unwrap();
    assert_eq!(lines(&db), [(0, 1), (6, 1), (13, 1)]);
}

#[test]
fn v5_alias_seqidlist_and_taxidlist_filter_oids_and_lines() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let open_id = |name: &str, seqtype: SeqType| {
        SeqDb::open(idlist.join(name).to_str().unwrap(), seqtype).unwrap()
    };

    // v5 SEQIDLIST selects the same OIDs and keeps only matching deflines.
    let db_sq = open_id("g_sq", SeqType::Protein);
    assert_eq!(lines(&db_sq), [(0, 1), (1, 1), (6, 1), (13, 1)]);
    assert!(db_sq.drops_lineless_hits());

    // Binary .bsl SEQIDLIST selects the exact same OIDs and lines as text.
    let db_sqb = open_id("g_sqb", SeqType::Protein);
    assert_eq!(lines(&db_sqb), [(0, 1), (1, 1), (6, 1), (13, 1)]);

    // v5 TAXIDLIST selects OIDs with taxid 9606 and keeps only taxid-9606 deflines.
    let db_tx = open_id("g_tx", SeqType::Protein);
    let tx_oids: Vec<u32> = (0..db_tx.num_seqs()).map(|i| db_tx.oid(i).get()).collect();
    assert_eq!(tx_oids, [0, 1, 3, 5, 6, 7, 10, 13]);
    assert_eq!(db_tx.defline_set(0).unwrap().deflines.len(), 1);
    assert!(db_tx.drops_lineless_hits());

    // Combined SEQIDLIST + TAXIDLIST in one node ORs OIDs into Pass 2's f_bits and keeps lines
    // matching either list (OID 0 keeps both its P10102.1 and taxid-9606 lines).
    let db_sq_tx = open_id("g_sq_tx", SeqType::Protein);
    assert_eq!(
        lines(&db_sq_tx),
        [
            (0, 2),
            (1, 1),
            (3, 1),
            (5, 1),
            (6, 1),
            (7, 1),
            (10, 1),
            (13, 1)
        ]
    );

    // Version 5 TAXIDLIST over mismatched lookup/header taxids (lx): selects OIDs 1, 2, 3,
    // erases every line of OIDs 1 and 2, and marks them as dropped hits.
    let db_lx = open_id("lx_tx", SeqType::Protein);
    assert_eq!(lines(&db_lx), [(1, 0), (2, 0), (3, 1)]);
    assert!(!db_lx.line_read(0).map(|(kept, _)| kept).unwrap());
    assert!(!db_lx.line_read(1).map(|(kept, _)| kept).unwrap());
    assert!(db_lx.line_read(2).map(|(kept, _)| kept).unwrap());

    // Nucleotide v5 SEQIDLIST (LMDB acc2oid is case-sensitive, so lowercase ab000207.1 misses)
    // and TAXIDLIST.
    let db_nsq = open_id("n_sq", SeqType::Nucleotide);
    assert_eq!(lines(&db_nsq), [(1, 1)]);
    let db_ntx = open_id("n_tx", SeqType::Nucleotide);
    assert_eq!(lines(&db_ntx), [(0, 1), (2, 1), (3, 1)]);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:394-466
/// `gu_gil` (a GI list over `gu`, which has no GI ISAM, under NSEQ and LENGTH): NCBI's OID list
/// fails without a list, so a search's reads meet the failure; an emptied `-seqidlist` (a GI
/// alone, dropped on a version 5 database) translates no alias list and the build succeeds, so
/// the reads, also those of the multithreaded scan of a list that includes no OID, meet none
/// (NCBI 2.17.0: blastp row `db.il.bp.gul.sgi.6` at 1, 2 and 4 threads, the warnings and exit 0).
#[test]
fn emptied_seqidlist_clears_the_search_reads_failure_of_the_alias_gi_list() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let mut db = SeqDb::open(idlist.join("gu_gil").to_str().unwrap(), SeqType::Protein).unwrap();
    db.fail_search_reads_with_oid_list();
    assert!(db.build_oid_list().is_err());
    // The search's request of OIDs meets the failure: the list stays unbuilt
    // (`SeqDb::set_up_search_oid_list`; line DBID dlz-alias-sl).
    db.set_up_search_oid_list();
    assert!(!db.search_built_oid_list());
    assert!(db.volumes()[0].open_sequence_file().is_err());
    let bytes = std::fs::read(idlist.join("u_gi.txt")).unwrap();
    let mut warns = Vec::new();
    let file = super::super::seqidlist::read_si_list(&bytes, &mut warns).unwrap();
    let list = super::super::filter::SeqidList {
        negative: false,
        file,
    };
    let mut warnings = Vec::new();
    db.restrict_seqids(&list, &mut warnings).unwrap();
    assert_eq!(db.num_seqs(), 0);
    assert!(db.build_oid_list().is_ok());
    assert!(db.volumes()[0].open_sequence_file().is_ok());
    db.set_mt_stop_at_negative(true);
    db.mt_check_scan_without_blocks().unwrap();
}

// Line WQA D26, review r6 L2: the `-logfile` check asks whether the run's write of its alias
// file succeeds (`run_creates`): an existing regular file is opened to write as the run opens it,
// on every system (WASI's `Permissions::readonly` is always false), and is left unchanged. #2036:
// on macOS a file that the file system keeps compressed is not opened, as the open would
// decompress it with a new modification time (probe run 48708324566 on macOS 15).
// Review r7 L1's running executable, which needs a process that this test starts, is checked in
// `tests/logfile_self_ref.rs`
// (`a_running_executable_as_the_alias_file_is_read_as_its_open_to_write_says`).
#[test]
fn run_creates_opens_an_existing_file_to_write_as_the_run_does() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-run-creates-{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (writable, read_only) = (dir.join("rw.nal"), dir.join("ro.nal"));
    for file in [&writable, &read_only] {
        std::fs::write(file, b"DBLIST v\n").unwrap();
    }
    // A file made by the superuser is the superuser's: its writes succeed whatever the mode.
    #[cfg(unix)]
    let root = std::os::unix::fs::MetadataExt::uid(&std::fs::metadata(&writable).unwrap()) == 0;
    #[cfg(not(unix))]
    let root = false;
    let mut permissions = std::fs::metadata(&read_only).unwrap().permissions();
    permissions.set_readonly(true);
    std::fs::set_permissions(&read_only, permissions.clone()).unwrap();
    let before = std::fs::metadata(&read_only).unwrap().modified().unwrap();
    let writable_before = std::fs::metadata(&writable).unwrap().modified().unwrap();
    assert!(super::run_creates(&writable));
    assert!(super::run_creates(&dir.join("new.nal")));
    assert_eq!(super::run_creates(&read_only), root);
    assert_eq!(std::fs::read(&read_only).unwrap(), b"DBLIST v\n");
    assert_eq!(std::fs::read(&writable).unwrap(), b"DBLIST v\n");
    assert_eq!(
        std::fs::metadata(&read_only).unwrap().modified().unwrap(),
        before
    );
    assert_eq!(
        std::fs::metadata(&writable).unwrap().modified().unwrap(),
        writable_before
    );
    #[allow(clippy::permissions_set_readonly_false)]
    permissions.set_readonly(false);
    std::fs::set_permissions(&read_only, permissions).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        // A folder that the process may not write: the run makes no new file in it.
        let closed = dir.join("closed");
        std::fs::create_dir(&closed).unwrap();
        std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o555)).unwrap();
        assert_eq!(super::run_creates(&closed.join("new.nal")), root);
        std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o755)).unwrap();
    }
    // macOS: `fs::copy` of the system's shell keeps its compression and its modification time
    // (`fcopyfile` with `COPYFILE_ALL`). The check asks the system whether the process may write
    // it, writable by its mode and not, and leaves its flags and modification time as they are.
    #[cfg(target_os = "macos")]
    {
        use std::os::macos::fs::MetadataExt;
        use std::os::unix::fs::PermissionsExt;
        let compressed = dir.join("compressed.nal");
        std::fs::copy("/bin/sh", &compressed).unwrap();
        let state = || {
            let meta = std::fs::metadata(&compressed).unwrap();
            (meta.st_flags(), meta.modified().unwrap(), meta.len())
        };
        let before = state();
        assert_ne!(
            before.0 & crate::report::run_files::UF_COMPRESSED,
            0,
            "{}: the copy of /bin/sh is not compressed (flags {:#x})",
            compressed.display(),
            before.0
        );
        assert!(super::run_creates(&compressed));
        assert_eq!(state(), before, "{}", compressed.display());
        std::fs::set_permissions(&compressed, std::fs::Permissions::from_mode(0o555)).unwrap();
        let before = state();
        assert_eq!(super::run_creates(&compressed), root);
        assert_eq!(state(), before, "{}", compressed.display());
    }
    // A pipe is not opened here (the open would wait for a reader): the system is asked.
    #[cfg(unix)]
    {
        let fifo = dir.join("fifo.nal");
        if crate::utils::test_dir::make_fifo(&fifo) {
            assert!(super::run_creates(&fifo));
        }
    }
    // RL4 item access-one-form (review 1, finding 5): the question is the `-logfile` check's one
    // form of whether `File::create` opens (`report::run_files::disk_can_create`), whose opening
    // without emptying tells what the right to write does not: a socket that the process may
    // write by its mode does not open (Linux `ENXIO`, macOS `EOPNOTSUPP`), and its alias file is
    // not written (NCBI 2.17.0 then ends in its error of the alias file, exit 2).
    #[cfg(unix)]
    {
        let socket = dir.join("socket.nal");
        let _listener = unix_socket_support::bind_unix_socket(&socket).unwrap();
        assert!(!super::run_creates(&socket));
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Item O-4 of line RG-F3 (NCBI BLAST+ 2.17.0, probe O4): a `SEQIDLIST` token that NCBI's text
// reader drops (two form feeds) is NCBI's `cerr` line at each build of the OID list, not an
// error; the other ids filter as without it.
#[test]
fn alias_seqidlist_dropped_token_is_a_cerr_line_per_build() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let open = |name: &str| SeqDb::open(idlist.join(name).to_str().unwrap(), SeqType::Protein);
    let line = b"WARNING:  \x0c\x0c is not a valid seqid string.\n".to_vec();
    // The totals scan: the constructor builds the list (one line), and the formatter's reopening
    // of the name builds it again (one line).
    for (alias, without) in [("g4_sqff", "g4_sq"), ("g_sqff", "g_sq")] {
        let db = open(alias).unwrap();
        assert_eq!(lines(&db), lines(&open(without).unwrap()), "{alias}");
        assert_eq!(db.take_cerr(), std::slice::from_ref(&line), "{alias}");
        assert!(db.take_cerr().is_empty(), "{alias}: once per build");
        assert!(db.take_search_cerr().is_empty(), "{alias}: once per build");
        let name = idlist.join(alias);
        db.read_name_records(name.to_str().unwrap().as_bytes(), false)
            .unwrap();
        assert_eq!(db.take_name_cerr(), std::slice::from_ref(&line), "{alias}");
    }
    // `NSEQ` and `LENGTH`: the first use builds it (a reader, or a search's first OIDs); the
    // reopening builds nothing.
    for alias in ["g4_sqffn", "g_sqffn"] {
        let db = open(alias).unwrap();
        assert!(db.take_cerr().is_empty(), "{alias}: not built yet");
        let name = idlist.join(alias);
        db.read_name_records(name.to_str().unwrap().as_bytes(), false)
            .unwrap();
        assert!(db.take_name_cerr().is_empty(), "{alias}");
        db.build_oid_list().unwrap();
        assert_eq!(db.take_cerr(), std::slice::from_ref(&line), "{alias}");
        assert!(db.take_cerr().is_empty(), "{alias}: once per build");
        let search = open(alias).unwrap();
        assert_eq!(
            search.take_search_cerr(),
            std::slice::from_ref(&line),
            "{alias}"
        );
        assert!(search.take_cerr().is_empty(), "{alias}: once per build");
        // Line DBID dlz-alias-sl: the start of a search's scan is its first request of OIDs,
        // which builds the list (`SeqDb::start_search_scan`): a later failure's writer takes the
        // lines (`take_cerr`) once.
        let started = open(alias).unwrap();
        assert!(started.take_cerr().is_empty(), "{alias}: not built yet");
        started.start_search_scan().unwrap();
        assert_eq!(started.take_cerr(), std::slice::from_ref(&line), "{alias}");
        assert!(started.take_cerr().is_empty(), "{alias}: once per build");
    }
}

// Line RG-XT item X7-2h V1: BLASTN's mixer reads the records of the names for its first size on the
// opening that the search takes, and the search reads them again where NCBI makes its formatter
// (`common::database::names_total_length`, `open_names_at_formatter`). The names of a `-db` list
// of several names are opened alone, without the list: the second read of the same value and
// masks keeps the first's records and lines (here without the files of a name, removed between
// the reads). A read of other masks after it is LOSAT's internal error
// (`another_read_of_the_names_is_an_internal_error`).
#[test]
fn the_names_of_a_list_are_opened_once_for_their_records() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let dir = crate::utils::test_dir::TempDir::unique("losat-x72h-names-read");
    let volume =
        ["phr", "pin", "pnd", "pni", "pog", "psd", "psi", "psq"].map(|ext| format!("g4.{ext}"));
    for file in volume
        .into_iter()
        .chain(["g4_sqff.pal".into(), "sq_ff.txt".into()])
    {
        std::fs::copy(idlist.join(&file), dir.join(&file)).unwrap();
    }
    let value = format!(
        "{} {}",
        dir.join("g4_sqff").display(),
        dir.join("g4").display()
    );
    let line = b"WARNING:  \x0c\x0c is not a valid seqid string.\n".to_vec();
    let shown = |db: &SeqDb| {
        db.name_records()
            .iter()
            .map(|record| {
                (
                    record.name.clone(),
                    record.title.clone(),
                    record.num_seqs,
                    record.total_length,
                    record.open_cerr.clone(),
                )
            })
            .collect::<Vec<_>>()
    };
    let db = SeqDb::open(&value, SeqType::Protein).unwrap();
    db.read_name_records(value.as_bytes(), false).unwrap();
    let first = shown(&db);
    assert_eq!(first.len(), 2);
    assert_eq!(first[0].1, b"sq ff v4");
    assert_eq!(db.take_name_cerr(), std::slice::from_ref(&line));
    std::fs::remove_file(dir.join("g4_sqff.pal")).unwrap();
    db.read_name_records(value.as_bytes(), false).unwrap();
    assert_eq!(shown(&db), first, "the records of the first read");
    assert_eq!(
        db.take_name_cerr(),
        std::slice::from_ref(&line),
        "its lines"
    );
}

// Line D35-E1 step 3b: the names' records are read once, where NCBI's formatter opens each name
// (`SeqDb::read_name_records`); a path that asks for them before (`SeqDb::name_records`) or that
// reads them again for other masks fails loudly (LOSAT's internal error, a panic).
#[test]
#[should_panic(expected = "names were asked for before the formatter's opening of each name")]
fn the_names_asked_for_before_their_read_are_an_internal_error() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let db = SeqDb::open(idlist.join("g4").to_str().unwrap(), SeqType::Protein).unwrap();
    let _ = db.name_records();
}

#[test]
#[should_panic(expected = "names were read again for another -db value or masks")]
fn another_read_of_the_names_is_an_internal_error() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let name = idlist.join("g4");
    let name = name.to_str().unwrap();
    let db = SeqDb::open(name, SeqType::Protein).unwrap();
    db.read_name_records(name.as_bytes(), false).unwrap();
    assert_eq!(db.name_records().len(), 1);
    let _ = db.read_name_records(name.as_bytes(), true);
}

/// What `NameRecord`s show, but the masks.
type Shown = Vec<(Vec<u8>, Vec<u8>, Vec<u8>, i64, u64, Vec<Vec<u8>>)>;

/// The records of the names of the `-db` value `value` that `db`, opened as `value`, reads, with
/// the lines of their openings.
fn records(db: SeqDb, value: &str) -> Result<(Shown, Vec<Vec<u8>>), String> {
    db.read_name_records(value.as_bytes(), false)
        .map_err(|error| error.to_string())?;
    let shown = db.name_records().iter().map(|record| {
        (
            record.name.clone(),
            record.title.clone(),
            record.date.clone(),
            i64::from(record.num_seqs),
            record.total_length,
            record.open_cerr.clone(),
        )
    });
    Ok((shown.collect(), db.take_name_cerr()))
}

// The opening of a list of several names has read what the opening of each name alone reads: the
// records come from there, those of the names opened alone, also when their alias files are gone by
// then (`OpenedNames`), and their index files too, but where a name's alias files make it scan its
// totals (an id list): its opening reads the lengths from its index files again, as NCBI's does.
#[test]
fn the_records_of_a_list_are_those_of_its_names_opened_alone() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    // Version 4: a volume, alias files with an id list whose read writes a line, a name given
    // twice, a name in quotes and one in another directory. Version 5: a volume, a database of
    // two volumes with one LMDB file, one of its volumes, and alias files over them; an id list
    // is read through the LMDB file again, so the last list, without one, also does without it.
    for names in [
        &["g4_sqff", "g4", "g4_sqff", "sub dir/gd", "g4_sq"][..],
        &["gm", "g", "gm.01", "g_sqff", "g_tx", "sub dir/g"],
        &["gm", "g", "gm.01", "gm_fr", "sub dir/g"],
        &["\"sub dir/g\""],
    ] {
        let dir = crate::utils::test_dir::TempDir::unique("losat-names-alone");
        let sub = dir.join("sub dir");
        std::fs::create_dir(&sub).unwrap();
        for file in std::fs::read_dir(&idlist).unwrap() {
            let file = file.unwrap();
            for to in [dir.to_path_buf(), sub.clone()] {
                std::fs::copy(file.path(), to.join(file.file_name())).unwrap();
            }
        }
        let quoted = |name: &&str| {
            let name = name.trim_matches('"');
            format!("\"{}\"", dir.join(name).display())
        };
        let names: Vec<String> = names.iter().map(quoted).collect();
        let value = names.join(" ");
        let open = |name: &str| {
            SeqDb::open(name, SeqType::Protein).unwrap_or_else(|error| panic!("{name}: {error}"))
        };
        let (mut shown, mut cerr) = (Vec::new(), Vec::new());
        for name in &names {
            let (mut one, mut lines) = records(open(name), name).unwrap();
            shown.append(&mut one);
            cerr.append(&mut lines);
        }
        assert_eq!(shown.len(), names.len(), "{value}");
        assert_eq!(
            records(open(&value), &value),
            Ok((shown.clone(), cerr.clone()))
        );
        let id_lists = names.iter().any(|name| name.contains("_sq"));
        let scans = names
            .iter()
            .any(|name| ["_sq", "_tx", "_fr"].iter().any(|list| name.contains(list)));
        let db = open(&value);
        for file in std::fs::read_dir(&dir)
            .unwrap()
            .chain(std::fs::read_dir(&sub).unwrap())
        {
            let path = file.unwrap().path();
            let ext = path.extension().and_then(|ext| ext.to_str());
            match ext.filter(|_| path.is_file()) {
                Some("pal") => std::fs::remove_file(&path).unwrap(),
                Some("pin") if !scans => std::fs::remove_file(&path).unwrap(),
                Some("pdb") if !id_lists => std::fs::write(&path, b"").unwrap(),
                _ => {}
            }
        }
        assert_eq!(
            records(db, &value),
            Ok((shown, cerr)),
            "{value}: files gone"
        );
    }
}

// A volume that its LMDB file does not list opens in a list beside one that it lists, and not
// alone: the error of its opening for its record.
#[test]
fn a_name_that_does_not_open_alone_fails_the_records_of_its_list() {
    let idlist = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let dir = crate::utils::test_dir::TempDir::unique("losat-names-alone-lmdb");
    for (from, to) in [
        ("gm.00.pin", "gm.00.pin"),
        ("gm.01.pin", "zz.pin"),
        ("gm.pdb", "gm.pdb"),
    ] {
        std::fs::copy(idlist.join(from), dir.join(to)).unwrap();
    }
    let name = |name: &str| dir.join(name).display().to_string();
    let value = format!("{} {}", name("gm.00"), name("zz"));
    let alone = SeqDb::open(&name("zz"), SeqType::Protein).unwrap_err();
    let text = "Input db vol does not match lmdb vol";
    assert!(alone.to_string().contains(text), "{alone}");
    let db = SeqDb::open(&value, SeqType::Protein).unwrap();
    assert_eq!(records(db, &value), Err(alone.to_string()));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:235-240
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:62-73
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:140-181
/// The LMDB file of a volume is NCBI's `SeqDB_CombinePath` of the volume's directory and the name
/// its index holds, with the host's separator only. NCBI BLAST+ 2.17.0 on Linux (probes c4-c8 of
/// line RL4 item c6-win-lmdbopen, 2026-12-10): a volume in the root directory (`-db /p5`, and
/// makeblastdb `-out /m5`) names `p5.pdb` (`m5.pdb`) of the current directory.
#[test]
fn the_lmdb_name_is_joined_to_the_volume_s_directory_as_ncbi_joins_it() {
    let cases: &[(&[u8], &[u8], &[u8])] = if cfg!(windows) {
        &[
            // makeblastdb `-out /x/db`: the name starts with `/`, which Windows does not root.
            (b"C:\\w\\x\\db", b"/x/db.pdb", b"C:\\w\\x\\/x/db.pdb"),
            (b"C:\\w\\x\\db", b"db.pdb", b"C:\\w\\x\\db.pdb"),
            (b"C:\\w\\x\\db", b"D:\\y\\z.pdb", b"D:\\y\\z.pdb"),
            (b"C:\\w\\x\\db", b"\\y\\z.pdb", b"\\y\\z.pdb"),
            (b"db", b"db.pdb", b"db.pdb"),
        ]
    } else {
        &[
            (b"/x/db", b"db.pdb", b"/x/db.pdb"),
            // A volume in the root directory (probes c6 and c8).
            (b"/p5", b"p5.pdb", b"p5.pdb"),
            (b"db", b"db.pdb", b"db.pdb"),
            // A rooted name (probe c4) and one with a directory part (probe c5).
            (b"/x/db", b"/y/z.pdb", b"/y/z.pdb"),
            (b"/x/db", b"s/z.pdb", b"/x/s/z.pdb"),
        ]
    };
    for &(volume, name, path) in cases {
        assert_eq!(
            super::lmdb_path(volume, name),
            path,
            "{} {}",
            String::from_utf8_lossy(volume),
            String::from_utf8_lossy(name)
        );
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
/// makeprofiledb's removal splits the volumes and alias files of a database found outside the
/// output's folder by folder (`OutputFolder::split`): every spelling of one folder is that folder
/// (`.` inside it, a `..` back into it, and on Unix a symbolic link to it), another folder is
/// not, and a folder that does not exist is none. The output's folder is that of the name as
/// NCBI's look-up spells it (`FixDelimiters`): on Unix the folder `a` of the name `a\db` too, not
/// the folder holding a file named `a\db`.
#[test]
fn the_output_folder_takes_every_spelling_of_the_folder() {
    let dir = crate::utils::test_dir::TempDir::unique("losat-2082-folders");
    let (a, b) = (dir.join("a"), dir.join("b"));
    std::fs::create_dir_all(&a).unwrap();
    std::fs::create_dir_all(&b).unwrap();
    let text = |path: PathBuf| path.into_os_string().into_string().unwrap();
    let removes = |file: PathBuf, out: &str| {
        let ((volumes, alias_files), _) = super::OutputFolder::of(out.as_bytes()).split(
            (vec![text(file.clone()).into()], vec![text(file).into()]),
            SeqType::Protein,
        );
        assert_eq!(volumes.len(), alias_files.len());
        !volumes.is_empty()
    };
    let out = text(a.join("db"));
    for same in [
        a.join("db.00"),
        a.join(".").join("db.pal"),
        b.join("..").join("a").join("x"),
    ] {
        assert!(removes(same.clone(), &out), "{same:?}");
    }
    for other in [
        b.join("db.pal"),
        dir.join("db.pal"),
        dir.join("c").join("db"),
    ] {
        assert!(!removes(other.clone(), &out), "{other:?}");
    }
    #[cfg(unix)]
    {
        let link = dir.join("link");
        std::os::unix::fs::symlink(&a, &link).unwrap();
        assert!(removes(link.join("db.pal"), &out));
        let backslash = format!("{}\\db", text(a.clone()));
        assert!(removes(a.join("db.pal"), &backslash));
        assert!(!removes(dir.join("db.pal"), &backslash));
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
/// The split reads each folder once, however many volumes and alias files lie there, and keeps
/// those outside the output's folder as one entry each, which every spelling of their folder
/// finds (`AbsentFiles::contains`): a volume's entry finds the files that NCBI's removal names for
/// it (its name, the molecule's letter and one of `VOLUME_EXTENSIONS`), no other file; an alias
/// file's entry finds that file. A volume or alias file whose folder does not exist is not kept,
/// and no files at all find nothing.
#[test]
fn the_split_reads_each_folder_once_and_keeps_the_others() {
    let dir = crate::utils::test_dir::TempDir::unique("losat-2082-split");
    let (a, b) = (dir.join("a"), dir.join("b"));
    std::fs::create_dir_all(&a).unwrap();
    std::fs::create_dir_all(&b).unwrap();
    let text = |path: PathBuf| path.into_os_string().into_string().unwrap();
    let bytes = |paths: &[PathBuf]| -> Vec<Vec<u8>> {
        paths
            .iter()
            .map(|path| text(path.clone()).into_bytes())
            .collect()
    };
    let name = text(a.join("db"));
    let mut output = super::OutputFolder::of(name.as_bytes());
    let volumes = [
        a.join("db.00"),
        b.join("db"),
        a.join("db.01"),
        dir.join("c").join("db"),
    ];
    let alias_files = [b.join("x.pal"), a.join("db.pal")];
    let (removed, kept) = output.split((bytes(&volumes), bytes(&alias_files)), SeqType::Protein);
    assert_eq!(
        removed,
        (
            bytes(&[a.join("db.00"), a.join("db.01")]),
            bytes(&[a.join("db.pal")])
        )
    );
    assert_eq!(output.ids.0.len(), 3, "{:?}", output.ids.0);
    assert_eq!(kept.0.len(), 2, "{kept:?}");
    for held in [
        b.join("db.pin"),
        b.join("db.phr"),
        a.join("..").join("b").join("db.psq"),
        b.join("x.pal"),
    ] {
        assert!(kept.contains(&held), "{held:?}");
    }
    for other in [
        b.join("db.nin"),
        b.join("db.00.pin"),
        b.join("db.pxx"),
        b.join("db.p"),
        b.join("dbx.pin"),
        b.join("x.pin"),
        a.join("db.pin"),
        a.join("x.pal"),
        dir.join("c").join("db.pin"),
    ] {
        assert!(!kept.contains(&other), "{other:?}");
    }
    assert!(!super::AbsentFiles::default().contains(&b.join("db.pin")));
}

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// The removal of a database found in the output's folder takes all its listed files and keeps
/// the volumes of the working directory that NCBI's removal takes for those its alias file names
/// (`OldDbFiles::local_copies`), which the run's later look-ups take for absent: a volume's entry
/// finds the files that NCBI's removal names for it, however the folder is spelled. A local copy
/// in the output's folder (where the run writes its own volumes) and one that is a volume
/// removed (the same folder and name, another spelling) are not kept. The volumes that NCBI's
/// removal passes over and the output's own local copies: tests/makeblastdb_kept_volumes.rs, the
/// working directory that `GetCwd` does not read: tests/makeblastdb_long_cwd.rs. Of a database found
/// outside the output's folder the split keeps its own files outside it as well.
#[test]
fn the_removal_keeps_the_working_directory_s_volumes_that_ncbi_takes() {
    let dir = crate::utils::test_dir::TempDir::unique("losat-2199-local");
    let (b, cwd, other) = (dir.join("b"), dir.join("w"), dir.join("o"));
    for folder in [&b, &cwd, &other] {
        std::fs::create_dir_all(folder).unwrap();
    }
    let text = |path: PathBuf| path.into_os_string().into_string().unwrap().into_bytes();
    let listed = |volumes: &[PathBuf], alias_files: &[PathBuf], local: &[PathBuf]| {
        let bytes = |paths: &[PathBuf]| paths.iter().cloned().map(text).collect::<Vec<_>>();
        super::OldDbFiles {
            files: (bytes(volumes), bytes(alias_files)),
            local_copies: bytes(local),
            ..Default::default()
        }
    };
    let name = text(b.join("db"));
    let mut output = super::OutputFolder::of(&name);
    let (removed, kept) = output.removal(
        listed(
            &[b.join("db.00"), b.join("db.01")],
            &[b.join("db.pal")],
            &[cwd.join("db.00"), cwd.join("db.01")],
        ),
        false,
        SeqType::Protein,
    );
    assert_eq!(
        removed,
        (
            vec![text(b.join("db.00")), text(b.join("db.01"))],
            vec![text(b.join("db.pal"))]
        )
    );
    for held in [
        cwd.join("db.00.pin"),
        cwd.join("db.01.phr"),
        b.join("..").join("w").join("db.00.psq"),
    ] {
        assert!(kept.contains(&held), "{held:?}");
    }
    for other_file in [
        b.join("db.00.pin"),
        b.join("db.pal"),
        cwd.join("db.pal"),
        cwd.join("db.02.pin"),
        cwd.join("db.00.nin"),
    ] {
        assert!(!kept.contains(&other_file), "{other_file:?}");
    }

    // The working directory is the output's folder, or the local copy is the volume removed.
    let name = text(cwd.join("db"));
    let mut output = super::OutputFolder::of(&name);
    let (_, kept) = output.removal(
        listed(&[other.join("v")], &[cwd.join("db.pal")], &[cwd.join("v")]),
        false,
        SeqType::Protein,
    );
    assert_eq!(kept, super::AbsentFiles::default());
    let name = text(b.join("db"));
    let mut output = super::OutputFolder::of(&name);
    std::fs::create_dir_all(cwd.join("x")).unwrap();
    let (_, kept) = output.removal(
        listed(
            &[cwd.join("x").join("..").join("u")],
            &[b.join("db.pal")],
            &[cwd.join("u")],
        ),
        false,
        SeqType::Protein,
    );
    assert_eq!(kept, super::AbsentFiles::default());

    // Found outside the output's folder: the split keeps that database's own files outside it.
    let name = text(b.join("db"));
    let mut output = super::OutputFolder::of(&name);
    let (removed, kept) = output.removal(
        listed(
            &[other.join("db.00"), b.join("db.01")],
            &[other.join("db.pal")],
            &[cwd.join("db.00")],
        ),
        true,
        SeqType::Protein,
    );
    assert_eq!(removed, (vec![text(b.join("db.01"))], Vec::new()));
    for held in [
        other.join("db.00.pin"),
        other.join("db.pal"),
        cwd.join("db.00.pin"),
    ] {
        assert!(kept.contains(&held), "{held:?}");
    }
    assert!(!kept.contains(&b.join("db.01.pin")));
}

// PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
/// Of the volumes and alias files that the restart of a name found along `BLASTDB` or the
/// registry's entry (`OldDbFiles::restarted`), the removal takes those in the output's folder,
/// each once, and keeps the others, which the run's later look-ups take for absent: a volume's
/// entry finds the files that NCBI's removal names for it, an alias file's entry that file. With
/// nothing restarted it compares no folder (makeblastdb's removal of a database found in the
/// output's folder reads none).
#[test]
fn the_removal_keeps_what_the_restart_found_outside_the_output_s_folder() {
    let dir = crate::utils::test_dir::TempDir::unique("losat-restart-split");
    let (b, x) = (dir.join("b"), dir.join("x"));
    for folder in [&b, &x] {
        std::fs::create_dir_all(folder).unwrap();
    }
    let text = |path: PathBuf| path.into_os_string().into_string().unwrap().into_bytes();
    let name = text(b.join("db"));
    let mut output = super::OutputFolder::of(&name);
    let (removed, kept) = output.removal(
        super::OldDbFiles {
            files: (vec![text(b.join("db.01"))], vec![text(b.join("db.pal"))]),
            restarted: (
                vec![
                    text(x.join("db.00")),
                    text(b.join("v")),
                    text(b.join("db.01")),
                ],
                vec![text(x.join("a.pal")), text(b.join("c.pal"))],
            ),
            ..Default::default()
        },
        false,
        SeqType::Protein,
    );
    assert_eq!(
        removed,
        (
            vec![text(b.join("db.01")), text(b.join("v"))],
            vec![text(b.join("db.pal")), text(b.join("c.pal"))]
        )
    );
    for held in [
        x.join("db.00.pin"),
        x.join("db.00.psq"),
        b.join("..").join("x").join("db.00.phr"),
        x.join("a.pal"),
    ] {
        assert!(kept.contains(&held), "{held:?}");
    }
    for other in [
        b.join("db.01.pin"),
        b.join("v.pin"),
        b.join("c.pal"),
        x.join("db.01.pin"),
        x.join("db.00.nin"),
        x.join("db.pal"),
    ] {
        assert!(!kept.contains(&other), "{other:?}");
    }

    let mut output = super::OutputFolder::of(&name);
    let (removed, kept) = output.removal(
        super::OldDbFiles {
            files: (vec![text(b.join("db"))], Vec::new()),
            ..Default::default()
        },
        false,
        SeqType::Protein,
    );
    assert_eq!(removed, (vec![text(b.join("db"))], Vec::new()));
    assert_eq!(kept, super::AbsentFiles::default());
    assert!(output.ids.0.is_empty(), "{:?}", output.ids.0);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:829-840
/// The removal's listing (`find_volume_paths`, `LocalCopy::Noted`) reads the working directory
/// once, as dev's did: for a rooted name that is there (makeblastdb's), where the look-up asks
/// whether `GetCwd` reads it; for a relative name (makeprofiledb's), where the look-up makes the
/// search path. That read is the local copy's directory of the volumes that an alias file names,
/// and of a top-level name without a path separator. The count is of
/// `blastinput::ncbi_environment::ncbi_cwd`, the one reader of the working directory on the
/// removal's path, so a direct call to it counts too.
#[test]
fn the_removal_s_listing_reads_the_working_directory_once() {
    let dir = crate::utils::test_dir::TempDir::unique("losat-2224-cwd");
    std::fs::write(dir.join("db.pal"), b"TITLE t\nDBLIST db.00 db.01\n").unwrap();
    // The listing looks for the index files only.
    for file in ["one.pin", "db.00.pin", "db.01.pin"] {
        std::fs::write(dir.join(file), b"").unwrap();
    }
    let rooted = |name: &str| dir.join(name).into_os_string().into_string().unwrap();
    let mut names = vec![(rooted("one"), 1), (rooted("db"), 2)];
    // The same databases by a relative name: up from the working directory to the root, then
    // down to the test's folder.
    if cfg!(unix) {
        let cwd = std::env::current_dir().unwrap();
        let up = "../".repeat(cwd.components().count() - 1);
        let down = dir.strip_prefix("/").unwrap().to_str().unwrap();
        names.push((format!("{up}{down}/one"), 1));
        names.push((format!("{up}{down}/db"), 2));
    }
    for (name, volumes) in names {
        let before = crate::blastinput::ncbi_environment::working_dir_reads();
        let (_, listed) = super::find_volume_paths(
            name.as_bytes(),
            SeqType::Protein,
            &super::SearchPath::current_dir,
            |_| (),
        )
        .expect("the database is there");
        assert_eq!(listed.unwrap().files.0.len(), volumes, "{name}");
        assert_eq!(
            crate::blastinput::ncbi_environment::working_dir_reads() - before,
            1,
            "{name}"
        );
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
/// The look-up tells, as it walks the search path, whether it found a name by its spelling
/// (`Found::by_spelling`): a relative name along the working directory's part of the search path,
/// also one with a `\` on Unix, and a rooted name; then the removal neither builds nor reads the
/// output's folder (`OutputFolder::outside` is `None` here although the test's folders are not the
/// process's). The working directory is walked as NCBI's look-up walks it (`s_SeqDB_TryPaths`:
/// split at the splitter, `SeqDB_MakeOSPath`), so a name found along a working directory `c\d` is
/// found in `c/d`, and one along `a:b` in `a` or in `b`, and is found by spelling too: NCBI's
/// removal removes it, and the Owner's exception #2082 is about `BLASTDB` (F7R-1). A name found in
/// a directory of `BLASTDB` is not, whatever its path's bytes: the same path found along the
/// working directory's second directory is, and found along `BLASTDB` it is not, so the removal
/// reads the folders. (The working directory is the folder's name without symbolic links, as
/// `getcwd` gives it.)
#[cfg(unix)]
#[test]
fn a_name_found_in_the_working_directory_is_placed_by_its_spelling() {
    let temp = crate::utils::test_dir::TempDir::unique("losat-2082-found");
    let dir = std::fs::canonicalize(&temp).unwrap();
    let (cwd, blastdb) = (dir.join("cwd"), dir.join("blastdb"));
    for folder in [cwd.join("b"), blastdb.join("e")] {
        std::fs::create_dir_all(&folder).unwrap();
        std::fs::write(folder.join("db.pin"), b"").unwrap();
    }
    let text = |path: PathBuf| path.into_os_string().into_string().unwrap();
    // `cwd_reads`: whether `GetCwd` reads the working directory, as the caller has read it.
    let find = |search: super::SearchPath, name: &str, cwd_reads: bool| {
        let read = if cwd_reads { b"/".to_vec() } else { Vec::new() };
        super::SearchPath::find_db(
            &|| search.clone(),
            &std::cell::OnceCell::from(read),
            super::fix_delimiters(name.as_bytes()),
            SeqType::Protein,
            super::Found::clone,
        )
        .unwrap()
        .1
    };
    let blastdb_os = blastdb.clone().into_os_string();
    let blastdb_os = Some(blastdb_os.as_os_str());
    let path = || super::SearchPath::new(&cwd, blastdb_os, None);
    let in_cwd = find(path(), "b/db", true);
    assert_eq!(in_cwd.path, text(cwd.join("b").join("db")).into_bytes());
    assert!(in_cwd.by_spelling);
    assert!(super::OutputFolder::outside(b"b/db", &in_cwd).is_none());
    assert_eq!(find(path(), "b\\db", true), in_cwd);
    let rooted = text(blastdb.join("e").join("db"));
    let there = find(path(), &rooted, true);
    assert_eq!(
        there,
        super::Found {
            path: rooted.clone().into_bytes(),
            by_spelling: true
        }
    );
    assert_eq!(find(path(), &rooted, false), there);
    // Without a working directory (`GetCwd` does not read it) a rooted name is found along
    // `BLASTDB`, by its spelling still; a relative one is not.
    let no_cwd = || super::SearchPath::new(std::path::Path::new(""), blastdb_os, None);
    assert_eq!(find(no_cwd(), &rooted, false), there);
    assert!(!find(no_cwd(), "e/db", true).by_spelling);

    let through_blastdb = find(path(), "e/db", true);
    assert_eq!(
        through_blastdb.path,
        text(blastdb.join("e").join("db")).into_bytes()
    );
    assert!(!through_blastdb.by_spelling);
    // A working directory named `c\d` is searched as the folder `c/d`, and one named `a:b` as
    // `a` and then `b`: what these find is removed as NCBI removes it.
    let odd = dir.join("c\\d");
    std::fs::create_dir_all(&odd).unwrap();
    std::fs::create_dir_all(dir.join("c").join("d").join("b")).unwrap();
    std::fs::write(dir.join("c").join("d").join("b").join("db.pin"), b"").unwrap();
    let elsewhere = find(super::SearchPath::new(&odd, None, None), "b/db", true);
    assert_eq!(
        elsewhere.path,
        text(dir.join("c").join("d").join("b").join("db")).into_bytes()
    );
    assert!(elsewhere.by_spelling);
    assert!(super::OutputFolder::outside(b"b/db", &elsewhere).is_none());
    // A working directory that ends in `\` (`c\`) is searched as `c/`, joined without another `/`.
    let trailing = find(
        super::SearchPath::new(&dir.join("c\\"), None, None),
        "d/b/db",
        true,
    );
    assert_eq!(trailing.path, elsewhere.path);
    assert!(trailing.by_spelling);
    let split = dir.join("a:b");
    std::fs::create_dir_all(&split).unwrap();
    std::fs::create_dir_all(dir.join("a")).unwrap();
    std::fs::write(dir.join("a").join("db.pin"), b"").unwrap();
    let first = find(super::SearchPath::new(&split, None, None), "db", true);
    assert_eq!(first.path, text(dir.join("a").join("db")).into_bytes());
    assert!(first.by_spelling);
    assert!(super::OutputFolder::outside(b"db", &first).is_none());
    // The same path, found along the working directory's second directory (`<dir>/n:<dir>/f` is
    // `<dir>/n` and `<dir>/f`) and along `BLASTDB`: the walk tells, not the path's bytes.
    let f = dir.join("f");
    std::fs::create_dir_all(&f).unwrap();
    std::fs::write(f.join("db.pin"), b"").unwrap();
    let n = text(dir.join("n"));
    let two_roads = PathBuf::from(format!("{n}:{}", text(f.clone())));
    let second = find(super::SearchPath::new(&two_roads, None, None), "db", true);
    assert_eq!(second.path, text(f.join("db")).into_bytes());
    assert!(second.by_spelling);
    let f_os = f.clone().into_os_string();
    let via_blastdb = find(
        super::SearchPath::new(std::path::Path::new(&n), Some(f_os.as_os_str()), None),
        "db",
        true,
    );
    assert_eq!(via_blastdb.path, second.path);
    assert!(!via_blastdb.by_spelling);
    assert!(super::OutputFolder::outside(b"db", &via_blastdb).is_some());
    // makeblastdb's rule: the database found along `BLASTDB` is removed whole, as NCBI removes it
    // (a relative name in a working directory that NCBI cannot read, makeblastdb_long_cwd.rs).
    let (_, outside) =
        super::OutputFolder::removing(b"db", &via_blastdb, super::FoundOutside::Removed);
    assert!(!outside);
}

/// The database or volume that a file is one of by its name: the extensions of its molecule, and
/// all of them.
#[test]
fn database_of_file_takes_the_extensions_of_the_molecule() {
    let protein = |file: &str| {
        super::database_of_file(file.as_bytes(), SeqType::Protein)
            .map(|database| String::from_utf8(database.to_vec()).unwrap())
    };
    for (file, database) in [
        ("db.phr", "db"),
        ("dbs/db.00.pin", "dbs/db.00"),
        ("db.pal", "db"),
        ("db.pdb", "db"),
        ("db.pdb-lock", "db"),
        ("db.pto", "db"),
        ("db.pxm", "db"),
    ] {
        assert_eq!(protein(file).as_deref(), Some(database), "{file}");
    }
    for file in [
        "db", "phr", "db.nhr", "db.hr", "db.phr.1", "db.phrx", "db.p", "db.asn", "",
    ] {
        assert_eq!(protein(file), None, "{file}");
    }
    assert_eq!(
        super::database_of_file(b"db.nhr", SeqType::Nucleotide),
        Some(&b"db"[..])
    );
}

/// `combines_to` tells whether `combine_path` makes a path without making it (the local copy of a
/// volume that is the volume beside its alias file, `Resolver::expand`), for every pair of parts
/// of the list (empty, rooted, with and without a final separator) and every path of the list:
/// those that differ at the separator, in the first part or in the second, and the path made.
#[test]
fn combines_to_tells_the_path_that_combine_path_makes() {
    let sep = super::SEPARATOR as char;
    let text = |template: &str| template.replace('/', &sep.to_string()).into_bytes();
    let parts = ["", "/w/run", "/w/run/", "run", "db.00", "/db.00", "/"].map(text);
    let paths = [
        "",
        "/w/run",
        "/w/run/db.00",
        "/w/run//db.00",
        "/w/rundb.00",
        "/w/run/db.01",
        "/x/run/db.00",
        "run/db.00",
        "db.00",
        "/db.00",
        "//db.00",
    ]
    .map(text);
    for one in &parts {
        for two in &parts {
            let made = super::combine_path(one, two);
            for path in paths.iter().chain([&made]) {
                assert_eq!(
                    super::combines_to(one, two, path),
                    made == *path,
                    "{one:?} {two:?} {path:?}"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:809-813
/// Alias files that name each other as `./a` or `../x/a` end each walk over them with the error of
/// mutually recursive alias files, however many they are: the open of a database, the `-logfile`
/// check's list of the files read (each file once, as first spelled) and the removal's listing.
/// Two alias files that name a third are no such ring.
#[test]
fn alias_files_that_name_each_other_by_other_spellings_end_every_walk() {
    use super::super::SearchPath;
    use super::{database_lookup_files, list_volume_paths, LocalCopy};
    const RECURSIVE: &str = "Illegal configuration: DB alias files are mutually recursive.";
    let made = crate::utils::test_dir::TempDir::unique("alias-ring");
    // The directory by its real path: macOS's temporary directory is under a symbolic link, and
    // there the list holds a file twice, by the name given and by the name with the links followed.
    let dir = crate::utils::test_dir::ncbi_dir(&made);
    std::fs::create_dir_all(dir.join("sub")).unwrap();
    std::fs::create_dir_all(dir.join("away")).unwrap();
    let write = |name: &str, dblist: &str| {
        std::fs::write(dir.join(name), format!("DBLIST {dblist}\n")).unwrap();
    };
    write("one.pal", "./one");
    for at in 0..40 {
        write(
            &format!("many{at}.pal"),
            &format!("./many{}", (at + 1) % 40),
        );
    }
    write("down.pal", "sub/up");
    write("sub/up.pal", "../down");
    let base = |name: &str| dir.join(name).into_os_string().into_encoded_bytes();
    let search = || SearchPath::new(&dir.join("away"), None, None);
    let message = |error: SeqDbError| String::from_utf8(error.ncbi_message().unwrap()).unwrap();
    let listed = |name: &str| {
        let away = base("away");
        let listed = list_volume_paths(
            &base(name),
            SeqType::Protein,
            LocalCopy::NotedIn(&away),
            &search,
            |_| (),
        );
        listed.unwrap().1
    };
    for (name, files) in [("one", 1), ("many0", 40), ("down", 2), ("sub/up", 2)] {
        let opened = SeqDb::open_in(&base(name), SeqType::Protein, &search());
        assert_eq!(message(opened.unwrap_err()), RECURSIVE, "{name}");
        assert_eq!(message(listed(name).unwrap_err()), RECURSIVE, "{name}");
        let mut read = database_lookup_files(
            &base(name),
            SeqType::Protein,
            None,
            DbUse::of_program("blastp"),
            None,
        );
        read.retain(|path| path.ends_with(b".pal") && path_of(path).exists());
        assert_eq!(read.len(), files, "{name}: {read:?}");
    }
    write("left.pal", "./third");
    write("right.pal", "sub/../third");
    write("both.pal", "left ./right");
    write("third.pal", "volume");
    std::fs::write(dir.join("volume.pin"), b"").unwrap();
    let names = |files: Vec<Vec<u8>>| -> std::collections::BTreeSet<String> {
        let texts = files.iter().map(|path| std::str::from_utf8(path).unwrap());
        texts.map(|path| file_name(path).to_string()).collect()
    };
    let (volumes, alias_files) = listed("both").unwrap().files;
    assert_eq!(names(volumes), ["volume".to_string()].into());
    assert_eq!(
        names(alias_files),
        ["both.pal", "left.pal", "right.pal", "third.pal"]
            .map(String::from)
            .into()
    );
}

/// The path of the bytes that the database lookups give.
fn path_of(path: &[u8]) -> PathBuf {
    PathBuf::from(std::str::from_utf8(path).unwrap())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:809-813
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:829-840
// PD-LOSAT-NCBI-DEFECTS exception #2598
/// An alias file that names the volume of its own name as `./more` or `../x/more` opens where NCBI
/// opens it, in its folder (also through a link of the folder), as the database of the bare name
/// `more`: each other name of its `DBLIST` counts once, where NCBI counts it at each pass. From
/// another folder, by an absolute name, without the volume, and in a ring of several alias files it
/// is the error, whatever volume of that name the working directory holds.
#[cfg(unix)]
#[test]
fn an_alias_file_that_names_its_own_volume_opens_in_its_folder_only() {
    use super::super::SearchPath;
    use super::{list_volume_paths, LocalCopy};
    let dir = crate::utils::test_dir::TempDir::unique("alias-own");
    let root = std::fs::canonicalize(&*dir).unwrap();
    std::fs::create_dir_all(root.join("x")).unwrap();
    std::fs::create_dir_all(root.join("away")).unwrap();
    std::os::unix::fs::symlink("x", root.join("link")).unwrap();
    let db = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    let volume = |from: &str, to: &str| {
        for ext in ["pin", "phr", "psq"] {
            let to = root.join(format!("{to}.{ext}"));
            std::fs::copy(db.join(format!("{from}.{ext}")), to).unwrap();
        }
    };
    volume("ord.pdb", "x/more");
    volume("prot_v4", "x/other");
    volume("prot_v4", "away/more");
    let write = |name: &str, dblist: &str| {
        std::fs::write(root.join("x").join(name), format!("DBLIST {dblist}\n")).unwrap();
    };
    let base = |name: &str| root.join(name).into_os_string().into_encoded_bytes();
    let read = |cwd: &str| -> Result<_, SeqDbError> {
        let search = SearchPath::new(&root.join(cwd), None, None);
        let opened = SeqDb::open_in(&base("x/more"), SeqType::Protein, &search)?;
        let volumes = super::info_volumes(&base("x/more"), SeqType::Protein, &search)?;
        Ok((opened.printed_num_seqs(), opened.title().to_vec(), volumes))
    };
    let removed = |cwd: &str| {
        let cwd = base(cwd);
        let search = || SearchPath::new(path_of(&cwd).as_path(), None, None);
        let listed = list_volume_paths(
            &base("x/more"),
            SeqType::Protein,
            LocalCopy::NotedIn(&cwd),
            &search,
            |_| (),
        );
        listed.unwrap().1.map(|listed| listed.files)
    };
    let recursive = |error: SeqDbError| {
        assert_eq!(
            String::from_utf8(error.ncbi_message().unwrap()).unwrap(),
            "Illegal configuration: DB alias files are mutually recursive."
        );
    };
    write("more.pal", "more other");
    let (plain, files) = (read("x").unwrap(), removed("x").unwrap());
    assert_eq!(plain.0.to_string(), "14");
    for own in ["./more", ".//more", "././more", "../x/more", "../link/more"] {
        write("more.pal", &format!("{own} other"));
        for cwd in ["x", "link"] {
            assert_eq!(read(cwd).unwrap(), plain, "{own} in {cwd}");
            assert_eq!(removed(cwd).unwrap(), files, "{own} in {cwd}");
        }
        recursive(read("away").unwrap_err());
        recursive(removed("away").unwrap_err());
    }
    for own in ["x/more", "x/./more", "link/more"] {
        write("more.pal", &format!("{} other", root.join(own).display()));
        recursive(read("x").unwrap_err());
        recursive(removed("x").unwrap_err());
    }
    // A session's record holds the entry's own spelling: a link in it turned elsewhere is a change.
    write("more.pal", "../link/more other");
    let record = std::sync::Arc::new(crate::utils::files_read::FilesRead::default());
    let run = crate::utils::files_read::enter(Some(record.clone()));
    assert_eq!(read("x").unwrap(), plain);
    drop(run);
    assert!(!record.changed());
    std::fs::remove_file(root.join("link")).unwrap();
    std::os::unix::fs::symlink("away", root.join("link")).unwrap();
    assert!(record.changed());

    write("more.pal", "b");
    write("b.pal", "./more other");
    recursive(read("x").unwrap_err());
    // Eight alias files that each name all of them.
    let all: Vec<String> = (0..8).map(|at| format!("./all{at}")).collect();
    for at in 0..8 {
        volume("ord.pdb", &format!("x/all{at}"));
        write(&format!("all{at}.pal"), &all.join(" "));
    }
    write("more.pal", "all0");
    recursive(read("x").unwrap_err());
    write("more.pal", "./more other");
    std::fs::remove_file(root.join("x/more.pin")).unwrap();
    recursive(read("x").unwrap_err());
}
