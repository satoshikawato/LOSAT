use super::*;
use crate::seqdb::rps::RPS_MAGIC_NUM_28;

fn scratch(name: &str) -> crate::utils::test_dir::TempDir {
    crate::utils::test_dir::TempDir::new(&format!(
        "losat-cd-data-{name}-{}",
        crate::utils::test_dir::process_id()
    ))
}

/// The file `name` of the test's directory `dir` as NCBI's messages name it
/// (`recorded_volume_path`): the volume's path as the reader recorded it, here as the test made
/// it (no link followed, no `\\?\` prefix, a short name such as `RUNNER~1` kept).
fn shown(dir: &Path, name: &str) -> String {
    dir.join(name).display().to_string()
}

/// The columns `from..to` of the profile `oid`, as a hit of one segment reads them.
fn columns(
    files: &CdProfileFiles,
    oid: usize,
    from: usize,
    to: usize,
) -> Result<CdColumns, RpsOpenError> {
    files.hit(oid, to).columns(from, to)
}

fn words(values: &[u32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

/// A file of the profiles `data` (each a list of `Uint4`): magic, count, offsets, data.
fn file(magic: i32, profiles: &[Vec<u32>], unit: usize) -> Vec<u8> {
    let mut offsets = vec![0u32];
    for profile in profiles {
        offsets.push(offsets.last().unwrap() + (profile.len() / unit) as u32);
    }
    let mut bytes = words(&[magic as u32, profiles.len() as u32]);
    bytes.extend(words(&offsets));
    for profile in profiles {
        bytes.extend(words(profile));
    }
    bytes
}

/// Two profiles of 3 and 2 columns (and the column of zero counts that ends each): the counts of
/// row `r` of profile `p` are 1 in letter `r` and `p + 1` in letter 27.
fn write_files(dir: &Path) -> PathBuf {
    let rows = |p: u32, n: u32| -> Vec<u32> {
        let mut data = Vec::new();
        for r in 0..n {
            let mut row = vec![0u32; CD_ALPHABET];
            row[r as usize] = 1;
            row[27] = p + 1;
            data.extend(row);
        }
        // The column of zero counts that ends the profile.
        data.extend(vec![0u32; CD_ALPHABET]);
        data
    };
    let base = dir.join("cd");
    std::fs::write(
        dir.join("cd.wcounts"),
        file(RPS_MAGIC_NUM_28, &[rows(0, 3), rows(1, 2)], CD_ALPHABET),
    )
    .unwrap();
    // Profile 0: observations 2.5 for the first column, 4 for the two others (3 columns + the
    // last one, which has a run of its own); profile 1: 7 for both.
    std::fs::write(
        dir.join("cd.obsr"),
        file(
            RPS_MAGIC_NUM_28,
            &[vec![2500, 1, 4000, 3], vec![7000, 3]],
            1,
        ),
    )
    .unwrap();
    base
}

#[test]
fn the_columns_of_a_profile_are_its_counts_over_their_sums() {
    let dir = scratch("columns");
    let base = write_files(&dir);
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    let got = columns(&files, 0, 1, 3).unwrap();
    assert_eq!(got.wfreqs.len(), 2);
    // Row 1 of profile 0: one count of letter 1, one of letter 27: each 1/2.
    assert_eq!(got.wfreqs[0][1], 0.5);
    assert_eq!(got.wfreqs[0][27], 0.5);
    assert_eq!(got.wfreqs[1][2], 0.5);
    // The runs: one column of 2.5, then columns of 4.
    assert_eq!(got.iobsr, vec![4.0, 4.0]);
    let got = columns(&files, 0, 0, 2).unwrap();
    assert_eq!(got.iobsr, vec![2.5, 4.0]);
    let got = columns(&files, 1, 0, 2).unwrap();
    assert_eq!(got.wfreqs[1][1], 1.0 / 3.0);
    assert_eq!(got.wfreqs[1][27], 2.0 / 3.0);
    assert_eq!(got.iobsr, vec![7.0, 7.0]);
}

#[test]
fn a_range_past_the_profile_is_refused() {
    let dir = scratch("past");
    let base = write_files(&dir);
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    // The profile has three columns (the fourth row is the column of zero counts).
    assert!(columns(&files, 0, 0, 3).is_ok());
    assert!(matches!(
        columns(&files, 0, 0, 4),
        Err(RpsOpenError::Refused(_))
    ));
    assert!(matches!(
        columns(&files, 2, 0, 1),
        Err(RpsOpenError::Refused(_))
    ));
}

#[test]
fn the_segments_of_a_hit_read_the_columns_of_their_own_reads() {
    let dir = scratch("hit");
    let base = write_files(&dir);
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    let mut data = files.hit(0, 3);
    for (from, to) in [(1, 3), (0, 1), (2, 3), (0, 3)] {
        let hit = data.columns(from, to).unwrap();
        let own = columns(&files, 0, from, to).unwrap();
        assert_eq!(hit.wfreqs, own.wfreqs, "{from}..{to}");
        assert_eq!(hit.iobsr, own.iobsr, "{from}..{to}");
    }
    // A segment past the profile is refused as its own read is, after the others.
    assert!(matches!(data.columns(1, 4), Err(RpsOpenError::Refused(_))));
}

#[test]
fn a_hit_in_a_file_cut_short_is_refused_where_its_segment_is() {
    let dir = scratch("cut");
    let base = write_files(&dir);
    // `.wcounts` without its last two columns: profile 1 keeps its first column only.
    let path = dir.join("cd.wcounts");
    let bytes = std::fs::read(&path).unwrap();
    std::fs::write(&path, &bytes[..bytes.len() - 2 * CD_ALPHABET * 4]).unwrap();
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    let mut data = files.hit(1, 2);
    let first = data.columns(0, 1).unwrap();
    assert_eq!(first.wfreqs, columns(&files, 1, 0, 1).unwrap().wfreqs);
    let Err(RpsOpenError::Refused(text)) = data.columns(1, 2) else {
        panic!("expected LOSAT's refusal");
    };
    assert!(text.contains("is shorter than its profiles"), "{text}");
    assert!(matches!(
        columns(&files, 1, 1, 2),
        Err(RpsOpenError::Refused(_))
    ));
}

/// More values than the file holds are refused before memory for them is taken (a damaged `.obsr`
/// offset asked for 5 GB): the count here is one that no allocation gives.
#[test]
fn values_past_the_file_are_refused_before_memory_is_taken_for_them() {
    let dir = scratch("past");
    let base = write_files(&dir);
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    let (data_start, first, next) = files.obsr.profile_offsets(1, "DELTABLAST").unwrap();
    assert_eq!((first, next), (4, 6));
    let read = |count| files.obsr.read_u32s(data_start, first, count, "DELTABLAST");
    assert_eq!(read(2).ok(), Some(vec![7000, 3]));
    for count in [3, usize::MAX / 4] {
        let Err(RpsOpenError::Refused(text)) = read(count) else {
            panic!("{count} values read");
        };
        assert!(text.contains("is shorter than its profiles"), "{text}");
    }
}

#[test]
fn a_missing_file_is_ncbis_error() {
    let dir = scratch("missing");
    let base = write_files(&dir);
    std::fs::remove_file(dir.join("cd.obsr")).unwrap();
    let Err(RpsOpenError::Ncbi(text)) = CdProfileFiles::open(&base, "DELTABLAST") else {
        panic!("expected NCBI's error");
    };
    assert_eq!(
        String::from_utf8_lossy(&text),
        format!(
            "Cannot memory map RPS-BLAST database file: {}",
            shown(&dir, "cd.obsr")
        )
    );
    std::fs::remove_file(dir.join("cd.wcounts")).unwrap();
    let Err(RpsOpenError::Ncbi(text)) = CdProfileFiles::open(&base, "DELTABLAST") else {
        panic!("expected NCBI's error");
    };
    assert_eq!(
        String::from_utf8_lossy(&text),
        format!(
            "Cannot memory map RPS-BLAST database file: {}",
            shown(&dir, "cd.wcounts")
        )
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:255-262
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3204-3216
/// Line RL4 item rps-files-not-regular (review 1 of docs-refusals-unreadable-rps-files, F2): a
/// `.wcounts` or `.obsr` that is not a regular file is NCBI's error of a file its map refuses: a
/// directory of 0 bytes (an empty one on btrfs), which was refused as an empty file, and a FIFO,
/// whose `open` waited for a writer. Probe of the review (NCBI BLAST+ 2.17.0, deltablast): rc 3,
/// "Cannot memory map RPS-BLAST database file: ..." for both kinds of both files.
#[cfg(unix)]
#[test]
fn a_file_that_is_not_a_regular_file_is_ncbis_error_of_its_map() {
    let dir = scratch("not-regular");
    let base = write_files(&dir);
    for name in ["cd.wcounts", "cd.obsr"] {
        let path = dir.join(name);
        let kept = dir.join(format!("{name}.kept"));
        std::fs::rename(&path, &kept).unwrap();
        let expected = format!(
            "Cannot memory map RPS-BLAST database file: {}",
            shown(&dir, name)
        );
        let error = || match CdProfileFiles::open(&base, "DELTABLAST") {
            Err(RpsOpenError::Ncbi(text)) => String::from_utf8_lossy(&text).into_owned(),
            Err(RpsOpenError::Refused(text)) => format!("refused: {text}"),
            Ok(_) => "opened".to_string(),
        };
        if crate::utils::test_dir::link_a_directory_of_0_bytes(&path) {
            assert_eq!(error(), expected, "{name} of 0 bytes");
            std::fs::remove_file(&path).unwrap();
        }
        if crate::utils::test_dir::make_fifo(&path) {
            assert_eq!(error(), expected, "FIFO {name}");
            std::fs::remove_file(&path).unwrap();
        }
        std::fs::rename(&kept, &path).unwrap();
    }
    assert!(CdProfileFiles::open(&base, "DELTABLAST").is_ok());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:255-262
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
/// Line RL4 item rps-files-not-regular (review 1 of PR #2340, L1): a `.wcounts` or `.obsr` of 0
/// bytes is not opened, as NCBI's `CMemoryFile` does not open it (NCBI then crashes on the null
/// mapping), so one that cannot be opened is LOSAT's refusal of an empty file, as a readable one
/// is, not NCBI's error of a file that does not map.
#[cfg(unix)]
#[test]
fn a_file_of_0_bytes_that_cannot_be_opened_is_an_empty_file() {
    use std::os::unix::fs::PermissionsExt;
    let dir = scratch("empty-unreadable");
    let base = write_files(&dir);
    for (name, extension) in [("cd.wcounts", ".wcounts"), ("cd.obsr", ".obsr")] {
        let path = dir.join(name);
        let kept = dir.join(format!("{name}.kept"));
        std::fs::rename(&path, &kept).unwrap();
        std::fs::write(&path, []).unwrap();
        let expected = format!(
            "refused: a profile database whose {extension} file is empty (NCBI BLAST+ crashes on a null mapping) is not supported by LOSAT's DELTABLAST"
        );
        let error = || match CdProfileFiles::open(&base, "DELTABLAST") {
            Err(RpsOpenError::Ncbi(text)) => String::from_utf8_lossy(&text).into_owned(),
            Err(RpsOpenError::Refused(text)) => format!("refused: {text}"),
            Ok(_) => "opened".to_string(),
        };
        assert_eq!(error(), expected, "{name} of 0 bytes");
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o000)).unwrap();
        assert_eq!(error(), expected, "{name} of 0 bytes, mode 000");
        std::fs::remove_file(&path).unwrap();
        std::fs::rename(&kept, &path).unwrap();
    }
    assert!(CdProfileFiles::open(&base, "DELTABLAST").is_ok());
}

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:255-261
#[test]
fn a_volume_found_in_a_relative_blastdb_keeps_its_relative_name() {
    // NCBI's search path keeps a relative `BLASTDB` relative, and the reader records the volume
    // that it finds there so: NCBI's deltablast with `BLASTDB=tests/db_search/delta` and
    // `-rpsdb prof_rps` names `tests/db_search/delta/prof_rps.wcounts` (the fixture row
    // `db.dl.rpsonly.bdb.0`), not the path from the root that `canonicalize` gave. Unit tests run
    // in the package's directory; `prof_rps` has no `.wcounts`.
    let base = Path::new("tests/db_search/delta/prof_rps");
    assert!(base.with_extension("rps").is_file(), "run from LOSAT/");
    let Err(RpsOpenError::Ncbi(text)) = CdProfileFiles::open(base, "DELTABLAST") else {
        panic!("expected NCBI's error");
    };
    assert_eq!(
        String::from_utf8_lossy(&text),
        "Cannot memory map RPS-BLAST database file: tests/db_search/delta/prof_rps.wcounts"
    );
}

#[test]
fn a_wrong_magic_number_is_ncbis_error() {
    let dir = scratch("magic");
    let base = write_files(&dir);
    std::fs::write(dir.join("cd.wcounts"), file(7, &[vec![0; 28]], CD_ALPHABET)).unwrap();
    let Err(RpsOpenError::Ncbi(text)) = CdProfileFiles::open(&base, "DELTABLAST") else {
        panic!("expected NCBI's error");
    };
    assert_eq!(
        String::from_utf8_lossy(&text),
        format!(
            "RPS BLAST profile file ({}) is either corrupt or constructed for an incompatible architecture",
            shown(&dir, "cd.wcounts")
        )
    );
}

#[test]
fn empty_file_is_refused_and_short_1_to_3_byte_files_zero_pad_magic_like_ncbi() {
    let dir = scratch("short");
    let base = write_files(&dir);
    // 0-byte file: NCBI dereferences a null mapping and crashes; LOSAT refuses.
    std::fs::write(dir.join("cd.obsr"), []).unwrap();
    assert!(matches!(
        CdProfileFiles::open(&base, "DELTABLAST"),
        Err(RpsOpenError::Refused(_))
    ));
    // 1-to-3-byte files: POSIX mmap zero-fills the remainder of the last page, so NCBI's 4-byte
    // magic check is defined. Wrong zero-padded magic -> NCBI corrupt error; valid zero-padded
    // magic (`0x17 0x1e` -> `0x00001e17 = RPS_MAGIC_NUM_28`) -> opens cleanly until a hit reads it.
    std::fs::write(dir.join("cd.obsr"), [0u8; 3]).unwrap();
    assert!(matches!(
        CdProfileFiles::open(&base, "DELTABLAST"),
        Err(RpsOpenError::Ncbi(_))
    ));
    std::fs::write(dir.join("cd.obsr"), [0x17u8]).unwrap();
    assert!(matches!(
        CdProfileFiles::open(&base, "DELTABLAST"),
        Err(RpsOpenError::Ncbi(_))
    ));
    std::fs::write(dir.join("cd.obsr"), [0x17u8, 0x1f, 0x00]).unwrap();
    assert!(matches!(
        CdProfileFiles::open(&base, "DELTABLAST"),
        Err(RpsOpenError::Ncbi(_))
    ));
    for valid_short in [&[0x17u8, 0x1e][..], &[0x17u8, 0x1e, 0x00][..]] {
        std::fs::write(dir.join("cd.obsr"), valid_short).unwrap();
        let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
        assert!(matches!(
            columns(&files, 0, 0, 1),
            Err(RpsOpenError::Refused(_))
        ));
    }
    // A 4-byte file with a wrong magic number gets NCBI's corrupt-magic error at open.
    std::fs::write(dir.join("cd.obsr"), [0u8; 4]).unwrap();
    assert!(matches!(
        CdProfileFiles::open(&base, "DELTABLAST"),
        Err(RpsOpenError::Ncbi(_))
    ));
    // A 4-byte file with a valid magic number opens cleanly (NCBI exits 0 when no domain hits),
    // and is refused only when a hit reads its header/profile offsets.
    std::fs::write(dir.join("cd.obsr"), (RPS_MAGIC_NUM_28 as u32).to_le_bytes()).unwrap();
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    assert!(matches!(
        columns(&files, 0, 0, 1),
        Err(RpsOpenError::Refused(_))
    ));
    // Same for 1-to-3-byte, 4-byte, and 20-byte truncated `.wcounts`.
    let base = write_files(&dir);
    std::fs::write(dir.join("cd.wcounts"), [0x17u8]).unwrap();
    assert!(matches!(
        CdProfileFiles::open(&base, "DELTABLAST"),
        Err(RpsOpenError::Ncbi(_))
    ));
    std::fs::write(dir.join("cd.wcounts"), [0x17u8, 0x1e]).unwrap();
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    assert!(matches!(
        columns(&files, 0, 0, 1),
        Err(RpsOpenError::Refused(_))
    ));
    std::fs::write(
        dir.join("cd.wcounts"),
        (RPS_MAGIC_NUM_28 as u32).to_le_bytes(),
    )
    .unwrap();
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    assert!(matches!(
        columns(&files, 0, 0, 1),
        Err(RpsOpenError::Refused(_))
    ));
    let mut header20 = words(&[RPS_MAGIC_NUM_28 as u32, 10, 0, 1, 2]);
    assert_eq!(header20.len(), 20);
    std::fs::write(dir.join("cd.wcounts"), &header20).unwrap();
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    assert!(matches!(
        columns(&files, 0, 0, 1),
        Err(RpsOpenError::Refused(_))
    ));
    header20.clear();
}

#[test]
fn a_zero_count_column_gives_nan_frequencies() {
    let dir = scratch("zerocount");
    let base = write_files(&dir);
    let mut profile = vec![0u32; CD_ALPHABET * 2];
    // Column 0 is all zeros (sum 0 -> 0.0/0.0 = NaN); column 1 is the trailing zero sentinel.
    std::fs::write(
        dir.join("cd.wcounts"),
        file(RPS_MAGIC_NUM_28, &[profile.clone()], CD_ALPHABET),
    )
    .unwrap();
    profile.clear();
    let files = CdProfileFiles::open(&base, "DELTABLAST").unwrap();
    let got = columns(&files, 0, 0, 1).unwrap();
    assert!(got.wfreqs[0].iter().all(|f| f.is_nan()));
}
