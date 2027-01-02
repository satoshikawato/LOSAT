use std::ffi::{OsStr, OsString};
use std::path::PathBuf;

use super::*;
use crate::blastinput::ncbi_environment::ApplicationStart;
use crate::utils::same_file::same_file_target;

/// [`check_disk_logfile_with`] of a command-line run (`Disk`, no inputs outside its argv).
fn check_disk_logfile<S: AsRef<OsStr>>(
    program: &str,
    words: &[S],
    start: &ApplicationStart,
    log_name: Option<&OsStr>,
) -> Result<(), String> {
    check_disk_logfile_with(
        program,
        words,
        Supplied::default(),
        start,
        &OpenFiles::disk(),
        log_name,
    )
    .map(|_| ())
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:753-780
/// `path` as the value of a registry file names it: the reader takes every value's escapes
/// (`NStr::ParseEscapes`; `ncbi_registry`), so each `\` of a path (Windows) is written `\\`.
fn registry_value(path: &std::path::Path) -> String {
    path.to_str().unwrap().replace('\\', "\\\\")
}

fn fresh_dir(tag: &str) -> PathBuf {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-log-inputs-{tag}-{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The absolute `path` named from the process's folder: `..` up to the folder that both share,
/// then down to `path`.
#[cfg(unix)]
fn named_from_cwd(path: &std::path::Path) -> PathBuf {
    let cwd = std::env::current_dir().unwrap();
    let shared = cwd
        .components()
        .zip(path.components())
        .take_while(|(a, b)| a == b)
        .count();
    let mut named: PathBuf = cwd.components().skip(shared).map(|_| "..").collect();
    named.extend(path.components().skip(shared));
    named
}

#[test]
fn skips_option_values_that_look_like_input_flags() {
    let dir = fresh_dir("opt-value");
    let q = dir.join("q.fa");
    let s = dir.join("s.fa");
    std::fs::write(&q, b">q\nACGT\n").unwrap();
    std::fs::write(&s, b">s\nACGT\n").unwrap();

    let words: Vec<OsString> = vec![
        "-export_search_strategy".into(),
        "-query".into(),
        "-query".into(),
        q.as_os_str().to_os_string(),
        "-subject".into(),
        s.as_os_str().to_os_string(),
        "-logfile".into(),
        q.as_os_str().to_os_string(),
    ];
    let start = ApplicationStart::of_process("tblastx", &words);
    assert!(check_disk_logfile("tblastx", &words, &start, Some(q.as_os_str())).is_err());

    // Passing -logfile as a distinct file passes.
    let log = dir.join("run.log");
    assert!(check_disk_logfile("tblastx", &words, &start, Some(log.as_os_str())).is_ok());

    // Special targets always pass without error.
    for special in [
        None,
        Some(OsStr::new("-")),
        Some(OsStr::new("")),
        Some(OsStr::new("/dev/null")),
    ] {
        assert!(check_disk_logfile("tblastx", &words, &start, special).is_ok());
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn collects_search_and_tool_inputs() {
    let dir = fresh_dir("collect");
    let q = dir.join("q.fa");
    let pssm = dir.join("p.smp");
    let msa = dir.join("m.fa");
    let gi = dir.join("gi.txt");
    let seqid = dir.join("seq.txt");
    let taxid = dir.join("tax.txt");
    let strat = dir.join("strat.asn");
    let search_files = [&q, &pssm, &msa, &gi, &seqid, &taxid, &strat];
    for f in search_files {
        std::fs::write(f, b"x").unwrap();
    }

    // Three command lines that psiblast's reader accepts: `-query`, `-in_pssm` and `-in_msa`
    // exclude each other, as the id lists do (an input of a command line that the reader ends is
    // the run's log).
    for pairs in [
        &[
            ("-query", &q),
            ("-gilist", &gi),
            ("-import_search_strategy", &strat),
        ][..],
        &[("-in_pssm", &pssm), ("-seqidlist", &seqid)],
        &[("-in_msa", &msa), ("-taxidlist", &taxid)],
    ] {
        let words: Vec<OsString> = pairs
            .iter()
            .flat_map(|(option, f)| [OsString::from(option), f.as_os_str().to_os_string()])
            .collect();
        let start = ApplicationStart::of_process("psiblast", &words);
        for (_, f) in pairs {
            assert!(
                check_disk_logfile("psiblast", &words, &start, Some(f.as_os_str())).is_err(),
                "expected refusal for {}",
                f.display()
            );
        }
    }

    // windowmasker -ustat / -in / -ids / -exclude_ids
    let wm_in = dir.join("x.fa");
    let wm_ustat = dir.join("u.counts");
    let wm_ids = dir.join("ids.txt");
    let wm_ex = dir.join("ex.txt");
    let wm_files = [&wm_in, &wm_ustat, &wm_ids, &wm_ex];
    for f in wm_files {
        std::fs::write(f, b"x").unwrap();
    }
    let wm_words: Vec<OsString> = vec![
        "-in".into(),
        wm_in.as_os_str().to_os_string(),
        "-ustat".into(),
        wm_ustat.as_os_str().to_os_string(),
        "-ids".into(),
        wm_ids.as_os_str().to_os_string(),
        "-exclude_ids".into(),
        wm_ex.as_os_str().to_os_string(),
    ];
    let wm_start = ApplicationStart::of_process("windowmasker", &wm_words);
    for f in wm_files {
        assert!(
            check_disk_logfile("windowmasker", &wm_words, &wm_start, Some(f.as_os_str())).is_err(),
            "expected windowmasker refusal for {}",
            f.display()
        );
    }

    // makeblastdb comma-separated -mask_data and space-separated -in
    let mk_a = dir.join("a.fa");
    let mk_b = dir.join("b.fa");
    let mk_m1 = dir.join("m1.asnb");
    let mk_m2 = dir.join("m2.asnb");
    let mk_tm = dir.join("tax.map");
    let mk_files = [&mk_a, &mk_b, &mk_m1, &mk_m2, &mk_tm];
    for f in mk_files {
        std::fs::write(f, b"x").unwrap();
    }
    let mk_in = format!("\"{}\" \"{}\"", mk_a.display(), mk_b.display());
    let mk_mask = format!("{},{}", mk_m1.display(), mk_m2.display());
    let mk_words: Vec<OsString> = vec![
        "-in".into(),
        mk_in.into(),
        "-dbtype".into(),
        "nucl".into(),
        "-mask_data".into(),
        mk_mask.into(),
        "-parse_seqids".into(),
        "-taxid_map".into(),
        mk_tm.as_os_str().to_os_string(),
    ];
    let mk_start = ApplicationStart::of_process("makeblastdb", &mk_words);
    for f in mk_files {
        assert!(
            check_disk_logfile("makeblastdb", &mk_words, &mk_start, Some(f.as_os_str())).is_err(),
            "expected makeblastdb refusal for {}",
            f.display()
        );
    }

    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:891
// NCBI trims the value of `-mask_data` and splits it at the commas: a space beside a comma is part of
// a file's name.
#[test]
fn mask_data_names_keep_the_spaces_beside_a_comma() {
    let dir = fresh_dir("mask-names");
    let path = |name: &str| dir.join(name).display().to_string();
    // Windows drops a space at the end of a file's name.
    let first = if cfg!(unix) { "m1 " } else { "m1" };
    for name in [first, "m2"] {
        std::fs::write(dir.join(name), b"x").unwrap();
    }
    let refused = |mask_data: String, log: &str| {
        let words: Vec<OsString> = ["-in", "a.fa", "-dbtype", "nucl", "-mask_data", &mask_data]
            .map(OsString::from)
            .to_vec();
        let start = ApplicationStart::of_process("makeblastdb", &words);
        let log = dir.join(log);
        check_disk_logfile("makeblastdb", &words, &start, Some(log.as_os_str())).is_err()
    };
    let both = format!("  {},{}  ", path(first), path("m2"));
    assert!(refused(both.clone(), first), "the first name");
    assert!(refused(both, "m2"), "the value is trimmed");
    let spaced = format!("{}, {}", path(first), path("m2"));
    assert!(!refused(spaced, "m2"), "` ..m2` is another file");
    let _ = std::fs::remove_dir_all(&dir);
}

fn blastn_start(words: &[OsString]) -> ApplicationStart {
    ApplicationStart::of_process("blastn", words)
}

#[test]
fn detects_database_component_files() {
    let dir = fresh_dir("db-comp");
    let nin = dir.join("mydb.nin");
    let nhr = dir.join("mydb.nhr");
    let naa = dir.join("mydb.naa");
    let shd = dir.join("mydb.shd");
    let idx00 = dir.join("mydb.00.idx");
    let bogus_nma = dir.join("mydb.nma");
    let other = dir.join("mydb.log");
    std::fs::write(&nin, b"index").unwrap();
    std::fs::write(&nhr, b"header").unwrap();
    std::fs::write(&naa, b"mask").unwrap();
    std::fs::write(&shd, b"shd").unwrap();
    std::fs::write(&idx00, b"idx").unwrap();
    std::fs::write(&bogus_nma, b"not-ncbi").unwrap();
    std::fs::write(&other, b"log").unwrap();
    let db = dir.join("mydb");
    let words: Vec<OsString> = vec!["-db".into(), db.as_os_str().to_os_string()];
    let start = blastn_start(&words);
    assert!(
        check_disk_logfile("blastn", &words, &start, Some(nhr.as_os_str())).is_err(),
        "expected blastn refusal for {}",
        nhr.display()
    );
    // The mask column is opened with a mask option only (line WQA D26 round 1): without one it
    // is the run's log; with one it is refused.
    let masked_words: Vec<OsString> = vec![
        "-db".into(),
        db.as_os_str().to_os_string(),
        "-db_soft_mask".into(),
        "0".into(),
    ];
    let masked_start = blastn_start(&masked_words);
    assert!(check_disk_logfile("blastn", &words, &start, Some(naa.as_os_str())).is_ok());
    assert!(check_disk_logfile(
        "blastn",
        &masked_words,
        &masked_start,
        Some(naa.as_os_str())
    )
    .is_err());
    // The MegaBLAST index files are read with `-use_index true` only (line WQA D26).
    let index_words: Vec<OsString> = vec![
        "-db".into(),
        db.as_os_str().to_os_string(),
        "-use_index".into(),
        "true".into(),
    ];
    let index_start = blastn_start(&index_words);
    for refused in [&shd, &idx00] {
        assert!(
            check_disk_logfile(
                "blastn",
                &index_words,
                &index_start,
                Some(refused.as_os_str())
            )
            .is_err(),
            "expected blastn -use_index true refusal for {}",
            refused.display()
        );
    }
    for allowed in [&other, &bogus_nma, &shd, &idx00] {
        assert!(
            check_disk_logfile("blastn", &words, &start, Some(allowed.as_os_str())).is_ok(),
            "expected blastn to allow {}",
            allowed.display()
        );
    }
    // Non-blastn nucleotide search (tblastx) does not read MegaBLAST index files.
    let tbx_start = ApplicationStart::of_process("tblastx", &words);
    assert!(check_disk_logfile("tblastx", &words, &tbx_start, Some(nhr.as_os_str())).is_err());
    assert!(check_disk_logfile("tblastx", &words, &tbx_start, Some(shd.as_os_str())).is_ok());
    assert!(check_disk_logfile("tblastx", &words, &tbx_start, Some(idx00.as_os_str())).is_ok());

    // Protein volume: PIG ISAM (.ppi/.ppd, with an IPG list), mask column (.paa, with a mask
    // option), RPS (.rps, for the RPS searches), and bogus .pma allowed.
    let pin = dir.join("protdb.pin");
    let ppi = dir.join("protdb.ppi");
    let paa = dir.join("protdb.paa");
    let rps = dir.join("protdb.rps");
    let bogus_pma = dir.join("protdb.pma");
    for f in [&pin, &ppi, &paa, &rps, &bogus_pma] {
        std::fs::write(f, b"x").unwrap();
    }
    let prot_words: Vec<OsString> =
        vec!["-db".into(), dir.join("protdb").as_os_str().to_os_string()];
    let bp_start = ApplicationStart::of_process("blastp", &prot_words);
    for (option, refused, program) in [
        ("-ipglist", &ppi, "blastp"),
        ("-db_hard_mask", &paa, "blastp"),
        ("-db", &rps, "rpsblast"),
    ] {
        let mut words = prot_words.clone();
        if option != "-db" {
            words.extend([option.into(), "x".into()]);
        }
        let start = ApplicationStart::of_process(program, &words);
        assert!(
            check_disk_logfile(program, &words, &start, Some(refused.as_os_str())).is_err(),
            "expected {program} {option} refusal for {}",
            refused.display()
        );
        // The same name, not asked for, is the run's log.
        let start = ApplicationStart::of_process("blastp", &prot_words);
        assert!(
            check_disk_logfile("blastp", &prot_words, &start, Some(refused.as_os_str())).is_ok(),
            "expected plain blastp to allow {}",
            refused.display()
        );
    }
    assert!(check_disk_logfile(
        "blastp",
        &prot_words,
        &bp_start,
        Some(bogus_pma.as_os_str())
    )
    .is_ok());

    // Alias pointing via DBLIST to a differently named volume, with GILIST, OIDLIST, and MASKLIST:
    // alias file, target volume components, list files, GI-mask files (an index of one data
    // volume), and with `-use_index true` the old-style `<alias>.00.idx` (when `-index_name` is
    // absent) must all be refused.
    let real_nin = dir.join("real_db.nin");
    let real_nhr = dir.join("real_db.nhr");
    let gi_file = dir.join("alias_gis.txt");
    let oid_file = dir.join("alias_oids.msk");
    let mask_gni = dir.join("mymask.gni");
    let mask_gnd = dir.join("mymask.gnd");
    let alias_idx = dir.join("myalias.00.idx");
    let alias_nal = dir.join("myalias.nal");
    for f in [
        &real_nin, &real_nhr, &gi_file, &oid_file, &mask_gnd, &alias_idx,
    ] {
        std::fs::write(f, b"x").unwrap();
    }
    std::fs::write(&mask_gni, gi_mask_index_header(1)).unwrap();
    std::fs::write(
        &alias_nal,
        format!(
            "TITLE my alias\nDBLIST real_db\nGILIST alias_gis.txt\nOIDLIST alias_oids.msk\nMASKLIST {}\n",
            dir.join("mymask").display()
        ),
    )
    .unwrap();
    let alias_db = dir.join("myalias");
    let alias_words: Vec<OsString> = vec![
        "-db".into(),
        alias_db.as_os_str().to_os_string(),
        "-use_index".into(),
        "true".into(),
    ];
    let alias_start = blastn_start(&alias_words);
    // The GI-mask files are opened with a mask option only (line WQA D26 round 1).
    for allowed in [&mask_gni, &mask_gnd] {
        assert!(
            check_disk_logfile(
                "blastn",
                &alias_words,
                &alias_start,
                Some(allowed.as_os_str())
            )
            .is_ok(),
            "expected alias blastn to allow {} without a mask option",
            allowed.display()
        );
    }
    let mut mask_words = alias_words.clone();
    mask_words.extend(["-db_soft_mask".into(), "0".into()]);
    let mask_start = blastn_start(&mask_words);
    for refused in [&mask_gni, &mask_gnd] {
        assert!(
            check_disk_logfile(
                "blastn",
                &mask_words,
                &mask_start,
                Some(refused.as_os_str())
            )
            .is_err(),
            "expected alias blastn -db_soft_mask refusal for {}",
            refused.display()
        );
    }
    for refused in [&real_nhr, &alias_nal, &gi_file, &oid_file, &alias_idx] {
        assert!(
            check_disk_logfile(
                "blastn",
                &alias_words,
                &alias_start,
                Some(refused.as_os_str())
            )
            .is_err(),
            "expected alias blastn refusal for {}",
            refused.display()
        );
    }
    assert!(check_disk_logfile(
        "blastn",
        &alias_words,
        &alias_start,
        Some(other.as_os_str())
    )
    .is_ok());

    // Registry [BLAST] BLASTDB resolves bare database names and aliases.
    let conf = dir.join("blastdb.ini");
    std::fs::write(
        &conf,
        format!("[BLAST]\nBLASTDB={}\n", registry_value(&dir)),
    )
    .unwrap();
    let reg_words: Vec<OsString> = vec![
        "-conffile".into(),
        conf.as_os_str().to_os_string(),
        "-db".into(),
        "myalias".into(),
    ];
    let reg_start = blastn_start(&reg_words);
    assert!(
        check_disk_logfile("blastn", &reg_words, &reg_start, Some(real_nhr.as_os_str())).is_err()
    );
    assert!(check_disk_logfile(
        "blastn",
        &reg_words,
        &reg_start,
        Some(alias_nal.as_os_str())
    )
    .is_err());

    // A database that does not resolve: only the files its resolution checks are refused (line
    // WQA D26: `-logfile` would create them and the run then read them), not its volume files.
    let missing_nhr = dir.join("no_such_db.nhr");
    std::fs::write(&missing_nhr, b"stale").unwrap();
    let missing_words: Vec<OsString> = vec![
        "-db".into(),
        dir.join("no_such_db").as_os_str().to_os_string(),
    ];
    let missing_start = blastn_start(&missing_words);
    assert!(check_disk_logfile(
        "blastn",
        &missing_words,
        &missing_start,
        Some(missing_nhr.as_os_str())
    )
    .is_ok());
    for probed in ["no_such_db.nal", "no_such_db.nin", "index.alx"] {
        assert!(
            check_disk_logfile(
                "blastn",
                &missing_words,
                &missing_start,
                Some(dir.join(probed).as_os_str())
            )
            .is_err(),
            "expected refusal of the probed {probed}"
        );
    }

    let _ = std::fs::remove_dir_all(&dir);
}

/// The first 8 bytes of a version-1 GI-mask index naming `num_vols` data volumes.
fn gi_mask_index_header(num_vols: i32) -> Vec<u8> {
    [1i32.to_be_bytes(), num_vols.to_be_bytes()].concat()
}

fn refused(program: &str, words: &[OsString], log: &std::path::Path) -> bool {
    let start = ApplicationStart::of_process(program, words);
    check_disk_logfile(program, words, &start, Some(log.as_os_str())).is_err()
}

fn db_words(db: &std::path::Path, extra: &[&str]) -> Vec<OsString> {
    let mut words: Vec<OsString> = vec!["-db".into(), db.as_os_str().to_os_string()];
    words.extend(extra.iter().map(OsString::from));
    words
}

fn write_volume_files(dir: &std::path::Path, stem: &str, exts: &[&str]) {
    for ext in exts {
        std::fs::write(dir.join(format!("{stem}.{ext}")), b"x").unwrap();
    }
}

fn assert_blastn_refused(words: &[OsString], dir: &std::path::Path, names: &[&str]) {
    for name in names {
        assert!(refused("blastn", words, &dir.join(name)), "{name}");
    }
}

fn assert_blastn_allowed(words: &[OsString], dir: &std::path::Path, names: &[&str]) {
    for name in names {
        assert!(!refused("blastn", words, &dir.join(name)), "{name}");
    }
}

// Line WQA D26 item 1: the `OIDLIST` path beside the first volume is read only where the path
// beside the alias file is not a file (`compute_masks`), so it is refused only then.
#[test]
fn oidlist_fallback_is_refused_only_where_the_run_reads_it() {
    let dir = fresh_dir("d26-oidlist");
    let alias_dir = dir.join("al");
    let vol_dir = dir.join("vols");
    std::fs::create_dir_all(&alias_dir).unwrap();
    std::fs::create_dir_all(&vol_dir).unwrap();
    write_volume_files(&vol_dir, "v1", &["nin", "nhr", "nsq"]);
    std::fs::write(
        alias_dir.join("m.nal"),
        b"TITLE m\nDBLIST v1\nOIDLIST o.msk\n",
    )
    .unwrap();
    let conf = dir.join("blastdb.ini");
    std::fs::write(
        &conf,
        format!("[BLAST]\nBLASTDB={}\n", registry_value(&vol_dir)),
    )
    .unwrap();
    let words = db_words(&alias_dir.join("m"), &["-conffile", conf.to_str().unwrap()]);
    let primary = alias_dir.join("o.msk");
    let fallback = vol_dir.join("o.msk");
    // The primary path is missing: the run reads the fallback, and `-logfile` naming the primary
    // would create it and make the run read it instead.
    assert!(refused("blastn", &words, &primary), "missing primary");
    assert!(refused("blastn", &words, &fallback), "fallback");
    // The primary path is a file: the run never looks beside the volume.
    std::fs::write(&primary, b"x").unwrap();
    assert!(refused("blastn", &words, &primary), "existing primary");
    assert!(
        !refused("blastn", &words, &fallback),
        "the fallback beside the volume is not read when the primary exists"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 item 2: the lookup candidates that the resolution checks before the one found
// (the group alias file, the alias file beside a volume found by its index file) are refused
// as LOSAT Web refuses them, since `-logfile` would create them and the run then read them.
#[test]
fn lookup_candidates_of_a_resolved_database_are_refused() {
    let dir = fresh_dir("d26-lookup");
    write_volume_files(&dir, "x", &["nin", "nhr", "nsq"]);
    let words = db_words(&dir.join("x"), &[]);
    assert_blastn_refused(&words, &dir, &["index.alx", "x.nal", "x.nsq"]);
    // The mask columns are opened with a mask option only (round 1); a database without a
    // MASKLIST keeps its masks in its columns and opens no GI of each OID (`MaskUse::files`).
    assert!(!refused("blastn", &words, &dir.join("x.naa")));
    let masked = db_words(&dir.join("x"), &["-db_hard_mask", "0"]);
    assert!(refused("blastn", &masked, &dir.join("x.naa")));
    assert!(!refused("blastn", &masked, &dir.join("x.nog")));
    assert!(!refused("blastn", &words, &dir.join("x.log")));
    let _ = std::fs::remove_dir_all(&dir);
}

// The loader finds the database of each name of an old-style index (PD-LOSAT-NCBI-DEFECTS #2679):
// its alias files are read.
#[test]
fn the_alias_files_of_an_old_style_index_are_refused() {
    let dir = fresh_dir("old-index-alias");
    write_volume_files(&dir, "db", &["nin", "nhr", "nsq"]);
    std::fs::write(dir.join("one.nal"), "TITLE one\nDBLIST db\n").unwrap();
    let one = dir.join("one").display().to_string();
    let words = db_words(
        &dir.join("db"),
        &["-use_index", "true", "-index_name", &one],
    );
    assert_blastn_refused(&words, &dir, &["one.nal", "one.00.idx"]);
    let unused = db_words(&dir.join("db"), &["-index_name", &one]);
    assert!(!refused("blastn", &unused, &dir.join("one.nal")));
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 item 3: `-index_name base,,first,last` reads the volumes of the whole range.
#[test]
fn old_style_index_range_is_refused_whole() {
    let dir = fresh_dir("d26-index-range");
    write_volume_files(&dir, "db", &["nin", "nhr", "nsq"]);
    let db = dir.join("db");
    let range = format!("{},,0,150", db.display());
    let words = db_words(&db, &["-use_index", "true", "-index_name", &range]);
    assert_blastn_refused(
        &words,
        &dir,
        &["db.00.idx", "db.99.idx", "db.120.idx", "db.150.idx"],
    );
    assert!(!refused("blastn", &words, &dir.join("db.151.idx")));
    // With `-index_name` the loader looks for no new-style index of the `-db` volumes.
    assert!(!refused("blastn", &words, &dir.join("db.shd")));
    // A first volume past the last reads no volume; a range NCBI's loop never finishes stops the
    // loader before it reads one.
    for (range, name) in [(",,5,2", "db.03.idx"), (",,0,-1", "db.00.idx")] {
        let index = format!("{}{range}", db.display());
        let words = db_words(&db, &["-use_index", "true", "-index_name", &index]);
        assert!(!refused("blastn", &words, &dir.join(name)), "{range}");
    }
    // Without `-use_index true`, with another task, or with a template, no index is read.
    for extra in [
        &["-index_name", &range][..],
        &["-use_index", "false", "-index_name", &range],
        &[
            "-use_index",
            "true",
            "-task",
            "blastn",
            "-index_name",
            &range,
        ],
        &[
            "-use_index",
            "true",
            "-index_name",
            &range,
            "-template_type",
            "coding",
            "-template_length",
            "16",
        ],
    ] {
        let words = db_words(&db, extra);
        assert!(
            !refused("blastn", &words, &dir.join("db.120.idx")),
            "{extra:?}"
        );
        assert!(
            !refused("blastn", &words, &dir.join("db.00.idx")),
            "{extra:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// PR #1761 review GXR#2: the index of `-index_name` is the one that the engine and the import
// read (`MbIndexRequest::of`), its value as given: `-` names the old-style volumes `-.NN.idx`, and
// an empty value names none; neither falls back to the `-db` value's index.
#[test]
fn index_name_dash_and_empty_are_read_as_the_engine_reads_them() {
    let dir = fresh_dir("d26-index-name-dash");
    write_volume_files(&dir, "db", &["nin", "nhr", "nsq"]);
    let db = dir.join("db");
    let dash = db_words(&db, &["-use_index", "true", "-index_name", "-"]);
    assert!(refused("blastn", &dash, std::path::Path::new("-.00.idx")));
    assert!(refused("blastn", &dash, std::path::Path::new("-.99.idx")));
    assert_blastn_allowed(&dash, &dir, &["db.shd", "db.00.idx"]);
    let empty = db_words(&db, &["-use_index", "true", "-index_name", ""]);
    assert_blastn_allowed(&empty, &dir, &["db.shd", "db.00.idx"]);
    // The database itself is read either way.
    assert_blastn_refused(&empty, &dir, &["db.nin", "db.nsq"]);
    let _ = std::fs::remove_dir_all(&dir);
}

// PR #1761 review GXR#2: one template rule for both kinds of run. A strategy's discontiguous
// template (`MBTemplateType`, `MBTemplateLength`) makes the run read no index, as the command
// line's `-template_type`/`-template_length` does without a strategy; the import drops the
// command line's template, so with a strategy only the strategy's counts.
#[test]
fn a_strategy_template_reads_no_index_and_the_command_line_template_is_dropped() {
    let dir = fresh_dir("d26-strategy-template");
    write_volume_files(&dir, "x", &["nin", "nhr", "nsq"]);
    let manifest = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let forced = std::fs::read_to_string(
        manifest.join("tests/fixtures/strategy/import/ss/blastn.useidx_force.ss"),
    )
    .unwrap()
    .replace(
        "\"tests/db_search/arch_snucl\"",
        &format!("\"{}\"", dir.join("x").display()),
    );
    let last = "        name \"HitlistSize\",\n        value integer 500\n      }";
    assert!(forced.contains(last));
    let templated = forced.replace(
        last,
        &format!(
            "{last},\n      {{\n        name \"MBTemplateType\",\n        value integer 0\n      }},\n      \
             {{\n        name \"MBTemplateLength\",\n        value integer 18\n      }}"
        ),
    );
    let forced_path = dir.join("forced.ss");
    let templated_path = dir.join("templated.ss");
    std::fs::write(&forced_path, &forced).unwrap();
    std::fs::write(&templated_path, &templated).unwrap();
    let import = |path: &std::path::Path, extra: &[&str]| -> Vec<OsString> {
        let mut words: Vec<OsString> = vec!["-import_search_strategy".into(), path.into()];
        words.extend(extra.iter().map(OsString::from));
        words
    };
    let templated_words = import(&templated_path, &[]);
    assert_blastn_allowed(&templated_words, &dir, &["x.shd", "x.00.idx"]);
    assert_blastn_refused(&templated_words, &dir, &["x.nin", "x.nsq"]);
    // The command line's index and template: the strategy's template still reads no index of
    // `-index_name`; the command line's template does not stop the strategy's forced index.
    let named = import(&templated_path, &["-use_index", "true", "-index_name", "n"]);
    assert!(!refused("blastn", &named, std::path::Path::new("n.00.idx")));
    let cli_template = import(
        &forced_path,
        &["-template_type", "coding", "-template_length", "16"],
    );
    assert_blastn_refused(&cli_template, &dir, &["x.shd", "x.00.idx"]);
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 item 4: the new-style index volumes of a database volume are read only where its
// super header loads, up to the first one not found; the old-style names of the `-db` value stay.
#[test]
fn new_style_index_volumes_are_refused_only_where_the_run_reads_them() {
    use crate::dbindex::format::SuperHeader;
    let dir = fresh_dir("d26-new-style");
    for volume in ["v1", "v2"] {
        for ext in ["nin", "nhr", "nsq"] {
            std::fs::write(dir.join(format!("{volume}.{ext}")), b"x").unwrap();
        }
    }
    std::fs::write(dir.join("al.nal"), b"TITLE al\nDBLIST v1 v2\n").unwrap();
    let shd = dir.join("v1.shd");
    assert_eq!(
        SuperHeader {
            num_seq: 1,
            num_vol: 3
        }
        .save(
            shd.as_os_str().as_encoded_bytes(),
            crate::ncbi_app::files::LineEnds::HOST
        ),
        crate::report::ostream::StreamEnd::Written
    );
    std::fs::write(dir.join("v1.00.idx"), b"x").unwrap();
    let words = db_words(&dir.join("al"), &["-use_index", "true"]);
    assert_blastn_refused(
        &words,
        &dir,
        &[
            "v1.shd",
            "v1.00.idx",
            "v1.01.idx",
            "v2.shd",
            "al.00.idx",
            "al.99.idx",
        ],
    );
    // The loader stops at the first index volume not found (v1.01.idx), and a volume without a
    // super header (v2) has no index volume that it reads.
    assert_blastn_allowed(
        &words,
        &dir,
        &["v1.02.idx", "v1.03.idx", "v2.00.idx", "v2.99.idx"],
    );
    // `-filtering_db` is no index database.
    let filtering: Vec<OsString> = vec![
        "-subject".into(),
        dir.join("s.fa").into_os_string(),
        "-filtering_db".into(),
        dir.join("v1").into_os_string(),
        "-use_index".into(),
        "true".into(),
    ];
    assert!(refused("blastn", &filtering, &dir.join("v1.nsq")));
    assert!(!refused("blastn", &filtering, &dir.join("v1.shd")));
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 item 5: the GI-mask data files are read only after an index that reads, up to the
// first one not found; the GI-mask files are opened only with a mask option (round 1).
#[test]
fn gi_mask_data_files_are_refused_only_where_the_run_reads_them() {
    let dir = fresh_dir("d26-gi-mask");
    write_volume_files(&dir, "v", &["nin", "nhr", "nsq"]);
    let mask = dir.join("mk");
    std::fs::write(
        dir.join("m.nal"),
        format!("TITLE m\nDBLIST v\nMASKLIST {}\n", mask.display()),
    )
    .unwrap();
    let plain = db_words(&dir.join("m"), &[]);
    assert_blastn_allowed(&plain, &dir, &["mk.gni", "mk.gno", "mk.gnd"]);
    let words = db_words(&dir.join("m"), &["-db_soft_mask", "0"]);
    // No index: its name and the offset file's are refused, no data file.
    assert_blastn_refused(&words, &dir, &["mk.gni", "mk.gno"]);
    assert!(!refused("blastn", &words, &dir.join("mk.gnd")));
    // An index of one data volume reads `mk.gnd`.
    let gni = dir.join("mk.gni");
    std::fs::write(&gni, gi_mask_index_header(1)).unwrap();
    assert!(refused("blastn", &words, &dir.join("mk.gnd")));
    assert!(!refused("blastn", &words, &dir.join("mk.00.gnd")));
    // An index of three: `mk.00.gnd`, then the first missing one, `mk.01.gnd`.
    std::fs::write(&gni, gi_mask_index_header(3)).unwrap();
    std::fs::write(dir.join("mk.00.gnd"), b"x").unwrap();
    assert_blastn_refused(&words, &dir, &["mk.00.gnd", "mk.01.gnd"]);
    assert_blastn_allowed(&words, &dir, &["mk.02.gnd", "mk.gnd"]);
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 (merge of WW4c, which runs dustmasker and segmasker in LOSAT Web): a tool refuses
// the files of its database that it reads. dustmasker, segmasker, windowmasker and makembindex
// read the sequences in OID order (the alias, index, header, sequence and LMDB files);
// makeblastdb's copy of a database and makembindex's `-db_mask` also read its masks; the string
// index, the GI index, the id-lookup files and the masks that such a run never opens are its log.
// blastdbcmd refuses what its mode reads: `-entry all` the sequences, `-info` the alias files,
// the index files and the GI masks' descriptions.
#[test]
fn tools_refuse_the_database_files_that_they_read() {
    let dir = fresh_dir("d26-tools");
    write_volume_files(
        &dir,
        "v",
        &[
            "nin", "nhr", "nsq", "nsi", "nsd", "nog", "naa", "nni", "nhd",
        ],
    );
    for ext in ["pin", "phr", "psq", "psi", "psd", "pog"] {
        std::fs::write(dir.join(format!("w.{ext}")), b"x").unwrap();
    }
    std::fs::write(
        dir.join("m.nal"),
        format!("TITLE m\nDBLIST v\nMASKLIST {}\n", dir.join("mk").display()),
    )
    .unwrap();
    std::fs::write(dir.join("mk.gni"), gi_mask_index_header(1)).unwrap();
    let nucl = dir.join("m");
    let prot = dir.join("w");
    let words = |db: &std::path::Path, before: &[&str], after: &[&str]| -> Vec<OsString> {
        let mut words: Vec<OsString> = before.iter().map(OsString::from).collect();
        words.push(db.as_os_str().to_os_string());
        words.extend(after.iter().map(OsString::from));
        words
    };
    let assert_refused = |program: &str, argv: &[OsString], names: &[&str]| {
        for name in names {
            assert!(
                refused(program, argv, &dir.join(name)),
                "{program} {name} {argv:?}"
            );
        }
    };
    let assert_allowed = |program: &str, argv: &[OsString], names: &[&str]| {
        for name in names {
            assert!(
                !refused(program, argv, &dir.join(name)),
                "{program} {name} {argv:?}"
            );
        }
    };
    let sequences = ["m.nal", "v.nin", "v.nhr", "v.nsq", "v.ndb"];
    let masks = ["v.naa", "v.nab", "v.nba", "v.nog", "mk.gni", "mk.gnd"];
    let unread = ["v.nsi", "v.nsd", "v.nni", "v.nhd", "v.njs", "m.njs"];
    let non_sequences: Vec<&str> = masks.iter().chain(&unread).copied().collect();
    let seq_and_masks: Vec<&str> = sequences.iter().chain(&masks).copied().collect();
    let prot_core = ["w.pin", "w.phr", "w.psq", "w.pdb"];
    let prot_unread = ["w.psi", "w.psd", "w.pog"];
    let readers = [
        ("dustmasker", words(&nucl, &["-in"], &["-infmt", "blastdb"])),
        (
            "windowmasker",
            words(&nucl, &["-mk_counts", "-in"], &["-infmt", "blastdb"]),
        ),
        (
            "windowmasker",
            words(
                &nucl,
                &["-ustat", "u.counts", "-in"],
                &["-infmt", "blastdb"],
            ),
        ),
        (
            "makembindex",
            words(&nucl, &["-input"], &["-iformat", "blastdb"]),
        ),
    ];
    for (program, argv) in &readers {
        assert_refused(program, argv, &sequences);
        assert_allowed(program, argv, &non_sequences);
    }
    let copies = [
        (
            "makeblastdb",
            words(
                &nucl,
                &["-in"],
                &["-input_type", "blastdb", "-dbtype", "nucl", "-out", "x"],
            ),
        ),
        (
            "makembindex",
            words(
                &nucl,
                &["-input"],
                &["-iformat", "blastdb", "-db_mask", "1"],
            ),
        ),
    ];
    for (program, argv) in &copies {
        assert_refused(program, argv, &seq_and_masks);
        assert_allowed(program, argv, &unread);
    }
    let segmasker = words(&prot, &["-in"], &["-infmt", "blastdb"]);
    assert_refused("segmasker", &segmasker, &prot_core);
    assert_allowed("segmasker", &segmasker, &prot_unread);
    let blastdbcmd = words(&nucl, &["-db"], &["-entry", "all"]);
    assert_refused("blastdbcmd", &blastdbcmd, &sequences);
    assert_allowed("blastdbcmd", &blastdbcmd, &non_sequences);
    let info = words(&nucl, &["-db"], &["-info"]);
    assert_refused("blastdbcmd", &info, &["m.nal", "v.nin", "mk.gni"]);
    assert_allowed("blastdbcmd", &info, &["v.nhr", "v.nsq", "v.naa", "v.nog"]);
    // The discovery options answer before a database is opened (with `-db`, a usage error).
    let dir_name = dir.to_str().unwrap();
    for discovery in [
        &["-show_blastdb_search_path"][..],
        &["-list", dir_name],
        &["-list", dir_name, "-recursive"],
        &["-list", dir_name, "-list_outfmt", "%f"],
    ] {
        let argv = words(&nucl, &["-db"], discovery);
        assert_allowed("blastdbcmd", &argv, &sequences);
    }
    // blastdb_aliastool opens `-dblist` as `-dbtype` says (`-dblist` and `-dblist_file` require
    // `-dbtype` and `-title`), and `-seqid_db` as `-seqid_dbtype` says, a protein then a
    // nucleotide one without it.
    let aliastool = |db_option: &str, db: &std::path::Path, after: &[&str]| -> Vec<OsString> {
        let mut argv: Vec<OsString> = vec![db_option.into(), db.as_os_str().to_os_string()];
        argv.extend(after.iter().map(OsString::from));
        argv
    };
    let out = ["-out", "made", "-title", "t"];
    let prot_out = [&out[..], &["-dbtype", "prot"]].concat();
    let as_prot = aliastool("-dblist", &nucl, &prot_out);
    assert_allowed("blastdb_aliastool", &as_prot, &["m.nal", "v.nin"]);
    assert_refused(
        "blastdb_aliastool",
        &aliastool("-dblist", &prot, &prot_out),
        &["w.pin"],
    );
    let typed = aliastool("-dblist", &nucl, &[&out[..], &["-dbtype", "nucl"]].concat());
    assert_refused("blastdb_aliastool", &typed, &["m.nal", "v.nin"]);
    // `-dblist_file` names them one a line (the white space around a name and the blank lines do
    // not count): the run opens them as a `-dblist`, once the alias file that names them, each one
    // in quotes, is made. Standard input names none here.
    let list = dir.join("list.txt");
    let listed = |list: &std::path::Path, dbtype: &[&str]| {
        aliastool("-dblist_file", list, &[&out[..], dbtype].concat())
    };
    std::fs::write(&list, format!("\n \t{}\r\n\n", nucl.display())).unwrap();
    let nucl_list = listed(&list, &["-dbtype", "nucl"]);
    assert_refused(
        "blastdb_aliastool",
        &nucl_list,
        &["list.txt", "m.nal", "v.nin"],
    );
    for name in sequences.iter().chain(&non_sequences) {
        let log = dir.join(name);
        assert_eq!(
            refused("blastdb_aliastool", &nucl_list, &log),
            refused("blastdb_aliastool", &typed, &log),
            "-dblist_file as -dblist: {name}"
        );
    }
    assert_allowed(
        "blastdb_aliastool",
        &listed(&list, &["-dbtype", "prot"]),
        &["m.nal", "v.nin"],
    );
    let stdin = listed(std::path::Path::new("-"), &["-dbtype", "nucl"]);
    assert_allowed("blastdb_aliastool", &stdin, &["m.nal", "v.nin"]);
    // Review r5 M1: the run writes and opens the alias file whatever its list names. A list that
    // it reads once (the standard input, a pipe) names databases that are not checked, and a
    // folder names none (on Linux it opens and reads nothing); a list file that does not open
    // stops the run before it writes the alias file.
    let made_here = dir.join("made");
    let made_out = [
        "-out",
        made_here.to_str().unwrap(),
        "-dbtype",
        "nucl",
        "-title",
        "t",
    ];
    let piped = |list: &std::path::Path| aliastool("-dblist_file", list, &made_out);
    let from_stdin = piped(std::path::Path::new("-"));
    assert_refused("blastdb_aliastool", &from_stdin, &["made.nal"]);
    assert_allowed("blastdb_aliastool", &from_stdin, &["v.nin"]);
    let unopened = piped(&dir.join("none.txt"));
    assert_allowed("blastdb_aliastool", &unopened, &["made.nal"]);
    #[cfg(unix)]
    assert_refused("blastdb_aliastool", &piped(&dir), &["made.nal"]);
    #[cfg(unix)]
    {
        let fifo = dir.join("list.fifo");
        if crate::utils::test_dir::make_fifo(&fifo) {
            let from_fifo = piped(&fifo);
            assert_refused("blastdb_aliastool", &from_fifo, &["made.nal"]);
            assert_allowed("blastdb_aliastool", &from_fifo, &["v.nin"]);
        }
    }
    // Review r5 L1: `-seqidlist` and `-taxidlist` restrict `-db` alone; with `-dblist` or
    // `-dblist_file` the run reads neither the list nor the lookups of its ids.
    let ids = dir.join("ids.txt");
    std::fs::write(&ids, "x\n").unwrap();
    for option in ["-seqidlist", "-taxidlist"] {
        let id_list = [option, ids.to_str().unwrap()];
        let listed_ids = aliastool("-dblist_file", &list, &[&made_out[..], &id_list].concat());
        let named_ids = aliastool("-dblist", &nucl, &[&made_out[..], &id_list].concat());
        for argv in [&listed_ids, &named_ids] {
            assert_allowed(
                "blastdb_aliastool",
                argv,
                &["ids.txt", "v.nsi", "v.nsd", "v.nsq"],
            );
            assert_refused("blastdb_aliastool", argv, &["v.nin"]);
        }
        assert_refused("blastdb_aliastool", &listed_ids, &["made.nal"]);
        // `-dblist` is opened first, and `m` does not open here: the run stops before it writes
        // the alias file.
        assert_allowed("blastdb_aliastool", &named_ids, &["made.nal"]);
        let restricted = aliastool("-db", &nucl, &[&made_out[..], &id_list].concat());
        assert_refused("blastdb_aliastool", &restricted, &["ids.txt"]);
    }
    // Review r5 M2: the other modes of the run make an alias file too. (a) `-db` with a list: the
    // new alias file names `-db` and the list, the text GI list converted first.
    let gis = dir.join("g.txt");
    std::fs::write(&gis, "1001\n").unwrap();
    let limited = aliastool(
        "-db",
        &dir.join("v"),
        &[&made_out[..], &["-gilist", gis.to_str().unwrap()]].concat(),
    );
    assert_refused(
        "blastdb_aliastool",
        &limited,
        &["made.nal", "made.n.gil", "v.nin", "g.txt"],
    );
    // Review r6 M1: the run reads that converted list back when it opens the new alias file,
    // whatever the databases of its list, also those of a list that it reads once (not checked).
    let gi_list = ["-gilist", gis.to_str().unwrap()];
    let fifo = cfg!(target_os = "linux").then(|| dir.join("list.fifo"));
    for list in [std::path::PathBuf::from("-")].into_iter().chain(fifo) {
        let converted = aliastool("-dblist_file", &list, &[&made_out[..], &gi_list].concat());
        assert_refused(
            "blastdb_aliastool",
            &converted,
            &["made.n.gil", "made.nal", "g.txt"],
        );
        assert_allowed("blastdb_aliastool", &converted, &["v.nin"]);
    }
    // Review r8 M1 (WQA DECISIONS 111): every other spelling of the list that the run reads back
    // is refused too: through a symbolic link, an `-out` through `.`, a hard link.
    let made_gil = dir.join("made.n.gil");
    let dotted = dir.join(".").join("made");
    let dotted_out = [
        "-out",
        dotted.to_str().unwrap(),
        "-dbtype",
        "nucl",
        "-title",
        "t",
    ];
    let dotted_gis = [&dotted_out[..], &gi_list].concat();
    let dotted_limited = aliastool("-db", &dir.join("v"), &dotted_gis);
    assert!(refused("blastdb_aliastool", &dotted_limited, &made_gil));
    #[cfg(unix)]
    {
        let symlink = dir.join("lg");
        std::os::unix::fs::symlink(&made_gil, &symlink).unwrap();
        assert!(refused("blastdb_aliastool", &limited, &symlink));
        std::fs::write(&made_gil, b"").unwrap();
        let hard_link = dir.join("hl");
        std::fs::hard_link(&made_gil, &hard_link).unwrap();
        assert!(refused("blastdb_aliastool", &limited, &hard_link));
        for path in [&symlink, &hard_link, &made_gil] {
            std::fs::remove_file(path).unwrap();
        }
    }
    // Review r7 M1, r8 M1 (WQA DECISIONS 111): the run writes the converted list first, whatever
    // it does after, and reads it back only when it opens the new alias file, from the file's
    // folder. A run that only writes it is not refused (its `-logfile` gets NCBI's bytes, the
    // run's line posted before the list's stream closes): with databases or a list file that do
    // not open, without a list, and with an `-out` in a folder, whose list the run reads back
    // from that folder (another file).
    let bad = dir.join("bad.txt");
    std::fs::write(&bad, "nosuch\n").unwrap();
    let (nosuch, none) = (dir.join("nosuch"), dir.join("none.txt"));
    let made_gis = [&made_out[..], &gi_list].concat();
    // An `-out` in a folder, named from the run's folder (`..` up to the folder that both share,
    // then down): the run writes `<out>.n.gil` there and reads back the name in the alias file
    // from the file's folder. That folder is deeper than the run's, so the name read back is
    // another file on every layout (its `..` do not stop at the root).
    #[cfg(unix)]
    let in_sub = {
        let depth = std::env::current_dir().unwrap().components().count();
        // Not `sub`, which a later row makes.
        let sub = (0..depth).fold(dir.join("deep"), |sub, _| sub.join("d"));
        std::fs::create_dir_all(&sub).unwrap();
        let sub_made = named_from_cwd(&sub.join("made"));
        let sub_out = [
            "-out",
            sub_made.to_str().unwrap(),
            "-dbtype",
            "nucl",
            "-title",
            "t",
        ];
        let stdin = std::path::Path::new("-");
        let in_sub = aliastool("-dblist_file", stdin, &[&sub_out[..], &gi_list].concat());
        Some((in_sub, sub.join("made.n.gil")))
    };
    #[cfg(not(unix))]
    let in_sub = None;
    let written: Vec<(Vec<OsString>, PathBuf)> = [
        aliastool("-dblist", &nosuch, &made_gis),
        aliastool("-dblist_file", &none, &made_gis),
        aliastool("-dblist_file", &bad, &made_gis),
        aliastool("-db", &nosuch, &made_gis),
        made_gis.iter().map(OsString::from).collect(),
    ]
    .into_iter()
    .map(|argv| (argv, made_gil.clone()))
    .chain(in_sub)
    .collect();
    let refused_rows: Vec<_> = written
        .iter()
        .filter(|(argv, gil)| refused("blastdb_aliastool", argv, gil))
        .collect();
    assert!(
        refused_rows.is_empty(),
        "converted GI list that the run does not read refused: {refused_rows:?}"
    );
    // (b) `-num_volumes`: the volumes `<out>.NN` are looked up, up to the first missing one, then
    // read as one database; the alias file is written after.
    write_volume_files(&dir, "x.00", &["nin", "nhr", "nsq"]);
    let x_out = dir.join("x");
    let volumes = |count: &str| -> Vec<OsString> {
        let x = x_out.to_str().unwrap();
        let words = [
            "-num_volumes",
            count,
            "-out",
            x,
            "-dbtype",
            "nucl",
            "-title",
            "t",
        ];
        words.iter().map(OsString::from).collect()
    };
    assert_refused("blastdb_aliastool", &volumes("1"), &["x.00.nin"]);
    assert_allowed("blastdb_aliastool", &volumes("1"), &["x.nal"]);
    // A volume that opens (a protein one here) is read as a database: its index file only, as in
    // NCBI 2.17.0's run (no header or sequence file is opened for the counts).
    for ext in ["pin", "phr", "psq"] {
        let from = idlist_fixtures().join(format!("g4.{ext}"));
        std::fs::copy(from, dir.join(format!("y.00.{ext}"))).unwrap();
    }
    let y_out = dir.join("y");
    let y = y_out.to_str().unwrap();
    let protein_volume: Vec<OsString> = [
        "-num_volumes",
        "1",
        "-out",
        y,
        "-dbtype",
        "prot",
        "-title",
        "t",
    ]
    .iter()
    .map(OsString::from)
    .collect();
    assert_refused("blastdb_aliastool", &protein_volume, &["y.00.pin"]);
    assert_allowed(
        "blastdb_aliastool",
        &protein_volume,
        &["y.00.phr", "y.00.psq", "y.pal"],
    );
    assert_refused(
        "blastdb_aliastool",
        &volumes("2"),
        &["x.00.nin", "x.01.nin"],
    );
    assert_allowed("blastdb_aliastool", &volumes("2"), &["x.00.nsq", "x.nal"]);
    // (c) `-oid_masks`: the input database is opened, then the new alias file that names it.
    let masked = aliastool(
        "-db",
        &dir.join("v"),
        &[&made_out[..], &["-oid_masks", "0"]].concat(),
    );
    assert_refused("blastdb_aliastool", &masked, &["made.nal", "v.nin"]);
    // Review r6 L1: `-db` without a list stops the run before it reads `-db` or writes an alias
    // file (`-dblist`, `-dblist_file` and `-num_volumes` exclude `-db`).
    write_volume_files(&dir, "u", &["nin", "nhr", "nsq"]);
    let unlisted = aliastool("-db", &dir.join("u"), &made_out);
    assert_allowed("blastdb_aliastool", &unlisted, &["u.nin", "made.nal"]);
    // Review r5 L3: the GI list that the new alias file of `-dblist` names, converted from text.
    let g4_list = aliastool(
        "-dblist",
        &idlist_fixtures().join("g4"),
        &[
            "-out",
            made_here.to_str().unwrap(),
            "-title",
            "t",
            "-dbtype",
            "prot",
            "-gilist",
            gis.to_str().unwrap(),
        ],
    );
    assert_refused("blastdb_aliastool", &g4_list, &["made.p.gil", "made.pal"]);
    // Review r5 L4: an alias file that the run cannot write is read as it is on the disk.
    let old = dir.join("made3.nal");
    std::fs::write(&old, "TITLE old\nDBLIST u\n").unwrap();
    let mut permissions = std::fs::metadata(&old).unwrap().permissions();
    permissions.set_readonly(true);
    std::fs::set_permissions(&old, permissions.clone()).unwrap();
    // As root the write succeeds.
    if std::fs::OpenOptions::new().write(true).open(&old).is_err() {
        let made3 = dir.join("made3");
        let kept = aliastool(
            "-dblist_file",
            &list,
            &[
                "-out",
                made3.to_str().unwrap(),
                "-dbtype",
                "nucl",
                "-title",
                "t",
            ],
        );
        assert_refused("blastdb_aliastool", &kept, &["made3.nal", "u.nin"]);
        assert_allowed("blastdb_aliastool", &kept, &["v.nin"]);
    }
    #[allow(clippy::permissions_set_readonly_false)]
    permissions.set_readonly(false);
    std::fs::set_permissions(&old, permissions).unwrap();
    write_volume_files(&dir, "s p", &["pin", "phr", "psq"]);
    let spaced = dir.join("s p");
    std::fs::write(&list, format!("{}\n{}\n", prot.display(), spaced.display())).unwrap();
    assert_refused(
        "blastdb_aliastool",
        &listed(&list, &["-dbtype", "prot"]),
        &["w.pin", "s p.pin"],
    );
    // The new alias file names its databases from its own folder, where the run finds `v2` (none
    // in the current folder), and the log file cannot be the alias file that the run writes.
    let sub = dir.join("sub");
    std::fs::create_dir(&sub).unwrap();
    write_volume_files(&sub, "v2", &["nin", "nhr", "nsq"]);
    std::fs::write(&list, "v2\n").unwrap();
    let made = sub.join("made");
    let sub_out = [
        "-out",
        made.to_str().unwrap(),
        "-title",
        "t",
        "-dbtype",
        "nucl",
    ];
    let sub_list = aliastool("-dblist_file", &list, &sub_out);
    assert_refused(
        "blastdb_aliastool",
        &sub_list,
        &["sub/v2.nin", "sub/made.nal"],
    );
    // `-dblist` is opened first, so it names a database that opens (protein).
    let cv0 = idlist_fixtures().join("cv0");
    let sub_dblist = aliastool(
        "-dblist",
        &cv0,
        &[&sub_out[..4], &["-dbtype", "prot"]].concat(),
    );
    assert_refused("blastdb_aliastool", &sub_dblist, &["sub/made.pal"]);
    let cv0_index = idlist_fixtures().join("cv0.pin");
    assert!(refused("blastdb_aliastool", &sub_dblist, &cv0_index));
    let seqid = |db: &std::path::Path, dbtype: &[&str]| {
        aliastool(
            "-seqid_db",
            db,
            &[&["-seqid_file_in", "ids.txt"][..], dbtype].concat(),
        )
    };
    assert_refused("blastdb_aliastool", &seqid(&nucl, &[]), &["m.nal", "v.nin"]);
    assert_refused("blastdb_aliastool", &seqid(&prot, &[]), &["w.pin"]);
    let nucl_seqid = seqid(&nucl, &["-seqid_dbtype", "nucl"]);
    assert_refused("blastdb_aliastool", &nucl_seqid, &["m.nal", "v.nin"]);
    let prot_seqid = seqid(&nucl, &["-seqid_dbtype", "prot"]);
    assert_allowed("blastdb_aliastool", &prot_seqid, &["m.nal", "v.nin"]);
    // LOSAT Web's tool runs read the same files (`FileReceiver::read_files`); dustmasker opens
    // `-out` before its database, which then counts the files that the resolution looks up only.
    let has =
        |files: &[Vec<u8>], name: &str| crate::utils::test_dir::lists_file(files, &dir.join(name));
    let (dust_log, dust_out) = crate::dustmasker::read_files(&readers[0].1);
    let (wm_log, _) = crate::windowmasker::read_files(&readers[1].1);
    for name in sequences {
        assert!(has(&dust_log, name), "dustmasker {name} in {dust_log:?}");
        assert!(has(&wm_log, name), "windowmasker {name} in {wm_log:?}");
    }
    for name in &non_sequences {
        assert!(!has(&dust_log, name), "dustmasker {name} in {dust_log:?}");
        assert!(!has(&wm_log, name), "windowmasker {name} in {wm_log:?}");
    }
    for name in ["m.nal", "v.nin"] {
        assert!(has(&dust_out, name), "dustmasker {name} in {dust_out:?}");
    }
    for name in non_sequences
        .iter()
        .copied()
        .chain(["v.nhr", "v.nsq", "v.ndb"])
    {
        assert!(!has(&dust_out, name), "dustmasker {name} in {dust_out:?}");
    }
    let (seg_log, seg_out) = crate::segmasker::read_files(&segmasker);
    for name in prot_core {
        assert!(has(&seg_log, name), "segmasker {name} in {seg_log:?}");
    }
    for name in prot_unread {
        assert!(!has(&seg_log, name), "segmasker {name} in {seg_log:?}");
    }
    assert!(
        seg_out.is_empty(),
        "segmasker opens -in before -out: {seg_out:?}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The databases of `tests/db_search/idlist` (version 4 and 5 protein volumes with GIs, trace ids
/// and taxids, and alias files with each kind of id list).
fn idlist_fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist")
}

// Line WQA D26 review r2 (H1, M1), part 2, with line WQA D41's rule (an id index is opened only
// where the other file of its pair is there): every search writes each hit from its own record and
// opens no id index for it; blastdbcheck looks the ids of the sequences up in the id indexes whose
// two files the volumes have (makeblastdb writes both for each kind of id that a volume holds), so
// its `-logfile` refuses those of a database that holds such ids, and not a trace-id index of a
// volume that has neither of its files (n4); the id lists of an alias file add the files that look
// their ids up, also for a tool that reads the sequences in order. A version 4 volume has no LMDB
// file.
#[test]
fn searches_and_alias_lists_refuse_the_id_indexes() {
    let dir = idlist_fixtures();
    let db = |name: &str| dir.join(name);
    let search = db_words(&db("g4"), &["-query", "q.fa"]);
    for name in ["g4.pni", "g4.pnd", "g4.psi", "g4.psd"] {
        for program in ["psiblast", "deltablast", "blastp"] {
            assert!(!refused(program, &search, &db(name)), "{program} {name}");
        }
    }
    let nucleotide = db_words(&db("n4"), &["-query", "q.fa"]);
    let checked = db_words(&db("n4"), &["-dbtype", "nucl"]);
    for (name, read) in [
        ("n4.nni", true),
        ("n4.nnd", true),
        ("n4.nsi", true),
        ("n4.nsd", true),
        ("n4.nti", false),
        ("n4.ntd", false),
    ] {
        assert!(
            !refused("tblastn", &nucleotide, &db(name)),
            "tblastn {name}"
        );
        assert_eq!(
            refused("blastdbcheck", &checked, &db(name)),
            read,
            "blastdbcheck {name}"
        );
    }
    for name in ["g4.pti", "g4.ptd", "g4.ppi", "g4.pdb", "g4.pog", "g4.ptf"] {
        for program in ["psiblast", "blastp"] {
            assert!(!refused(program, &search, &db(name)), "{program} {name}");
        }
    }
    let v5 = db_words(&db("g"), &["-query", "q.fa"]);
    for name in ["g.pdb", "g.pni", "g.pnd"] {
        for program in ["psiblast", "blastp"] {
            let read = refused(program, &v5, &db(name));
            assert_eq!(read, name == "g.pdb", "{program} v5 {name}");
        }
    }
    for name in ["g.ptf", "g.pto", "g.pot", "g.pos"] {
        assert!(!refused("blastp", &v5, &db(name)), "blastp v5 {name}");
    }
    let taxids = db_words(&db("g"), &["-query", "q.fa", "-taxids", "9606"]);
    for name in ["g.ptf", "g.pto", "g.pot"] {
        assert!(
            refused("blastp", &taxids, &db(name)),
            "blastp -taxids {name}"
        );
    }
    let segmasker = |name: &str| -> Vec<OsString> {
        vec![
            "-in".into(),
            db(name).into_os_string(),
            "-infmt".into(),
            "blastdb".into(),
        ]
    };
    for (alias, read, unread) in [
        ("g4", &[][..], &["g4.pni", "g4.psi", "g4.pti", "g4.pdb"][..]),
        ("g4_gi", &["g4.pni", "g4.pnd"], &["g4.psi", "g4.pti"]),
        ("g4_sq", &["g4.psi", "g4.psd", "g4.pni"], &["g4.ptf"]),
        ("gt_ti", &["gt.pti", "gt.ptd"], &["gt.psi", "gt.pni"]),
        ("g", &["g.pdb"], &["g.pni", "g.ptf", "g.pos"]),
        (
            "g_tx",
            &["g.pdb", "g.ptf", "g.pto", "g.pot"],
            &["g.pos", "g.pni"],
        ),
        ("g_sq", &["g.pdb", "g.pos"], &["g.ptf"]),
    ] {
        let words = segmasker(alias);
        for name in read {
            assert!(refused("segmasker", &words, &db(name)), "{alias}: {name}");
        }
        for name in unread {
            assert!(!refused("segmasker", &words, &db(name)), "{alias}: {name}");
        }
        // LOSAT Web's segmasker run reads the same files.
        let (for_log, _) = crate::segmasker::read_files(&words);
        let has = |name: &str| {
            let want = db(name);
            for_log
                .iter()
                .any(|file| same_file_target(&crate::utils::os_bytes::path_of_bytes(file), &want))
        };
        for name in read {
            assert!(has(name), "Web {alias}: {name} in {for_log:?}");
        }
        for name in unread {
            assert!(!has(name), "Web {alias}: {name} in {for_log:?}");
        }
    }
}

// Line WQA D41: `blastdbcmd -entry_batch` opens the id indexes of the kinds of the ids in its file
// (both files of each pair are there in g4), and the header and sequence files of a volume where
// it can find them. The check reads the file only for a `-logfile` that names one of those files,
// and then refuses exactly what its ids open: a string id the string index, a GI the GI index, a
// bare number both (the string index first on version 4); the standard input every kind.
#[test]
fn blastdbcmd_entry_batch_refuses_the_indexes_of_its_ids() {
    let dir = fresh_dir("d41-entry-batch");
    let g4 = idlist_fixtures().join("g4");
    let db = |ext: &str| idlist_fixtures().join(format!("g4.{ext}"));
    for (ids, read, unread) in [
        (
            "n3\n",
            &["psi", "psd", "phr", "psq"][..],
            &["pni", "pnd"][..],
        ),
        ("gi|1001\n", &["pni", "pnd", "phr"], &["psi", "psd"]),
        ("1001\n", &["pni", "psi"], &[]),
    ] {
        let batch = dir.join("ids.txt");
        std::fs::write(&batch, ids).unwrap();
        let words = db_words(&g4, &["-entry_batch", batch.to_str().unwrap()]);
        for ext in read {
            assert!(refused("blastdbcmd", &words, &db(ext)), "{ids:?}: {ext}");
        }
        for ext in unread {
            assert!(!refused("blastdbcmd", &words, &db(ext)), "{ids:?}: {ext}");
        }
    }
    let stdin = db_words(&g4, &["-entry_batch", "-"]);
    for ext in ["psi", "pni", "phr"] {
        assert!(refused("blastdbcmd", &stdin, &db(ext)), "-: {ext}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D41 review r1a H1 (DECISIONS 166): `blastdbcmd` looks a bare number of `-entry` (and
// of `-entry_batch` with `-get_dups`) up as a GI of the database and, where that finds no OID, in
// the string indexes of its version 4 volumes (blastdbcmd.cpp:190-196). A `-logfile` that names a
// file of the string pair, of a complete pair or the missing file of a half pair, is refused
// exactly where a number misses; the GI index is read in every case. g4 holds the GIs 101-105,
// 108, 110, 111, 113 and 115-118.
#[test]
fn blastdbcmd_bare_numbers_refuse_the_string_index_where_a_gi_misses() {
    let dir = fresh_dir("d41-gi-miss");
    let g4 = idlist_fixtures().join("g4");
    let db = |ext: &str| idlist_fixtures().join(format!("g4.{ext}"));
    for (entry, misses) in [
        ("101", false),
        ("101,113", false),
        ("99999", true),
        ("101,99999", true),
        ("106", true),
    ] {
        let words = db_words(&g4, &["-entry", entry]);
        for ext in ["psi", "psd"] {
            assert_eq!(
                refused("blastdbcmd", &words, &db(ext)),
                misses,
                "-entry {entry}: {ext}"
            );
        }
        assert!(refused("blastdbcmd", &words, &db("pni")), "-entry {entry}");
    }
    let batch = dir.join("ids.txt");
    let batch_words = db_words(&g4, &["-entry_batch", batch.to_str().unwrap(), "-get_dups"]);
    for (ids, misses) in [("101\n", false), ("101\n99999\n", true)] {
        std::fs::write(&batch, ids).unwrap();
        assert_eq!(
            refused("blastdbcmd", &batch_words, &db("psi")),
            misses,
            "{ids:?}"
        );
    }
    // A half string pair (no `.psi`): the log would complete it where a number misses.
    for ext in ["pin", "phr", "psq", "pni", "pnd", "psd", "pog"] {
        std::fs::copy(db(ext), dir.join(format!("h.{ext}"))).unwrap();
    }
    for (entry, misses) in [("101", false), ("99999", true)] {
        let words = db_words(&dir.join("h"), &["-entry", entry]);
        assert_eq!(
            refused("blastdbcmd", &words, &dir.join("h.psi")),
            misses,
            "half pair, -entry {entry}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 review r2 (M3): a version 5 volume opens the LMDB file that its index file names,
// which is the database's for a volume of a database that makeblastdb split (`-max_file_sz`):
// `-db big.00` opens `big.ndb`, not `big.00.ndb`.
#[test]
fn a_version_5_volume_refuses_the_lmdb_file_that_its_index_names() {
    let dir = fresh_dir("d26-v5-lmdb");
    let fixtures = idlist_fixtures();
    for ext in ["pin", "phr", "psq"] {
        std::fs::copy(
            fixtures.join(format!("g.{ext}")),
            dir.join(format!("big.00.{ext}")),
        )
        .unwrap();
    }
    for ext in ["pdb", "pos", "pot", "ptf", "pto"] {
        std::fs::copy(
            fixtures.join(format!("g.{ext}")),
            dir.join(format!("g.{ext}")),
        )
        .unwrap();
    }
    let volume = dir.join("big.00");
    let search = db_words(&volume, &["-query", "q.fa"]);
    assert!(refused("blastp", &search, &dir.join("g.pdb")));
    assert!(!refused("blastp", &search, &dir.join("big.00.pdb")));
    assert!(!refused("blastp", &search, &dir.join("g.ptf")));
    let taxids = db_words(&volume, &["-query", "q.fa", "-taxids", "9606"]);
    for name in ["g.pdb", "g.ptf", "g.pto", "g.pot"] {
        assert!(refused("blastp", &taxids, &dir.join(name)), "{name}");
    }
    let copy: Vec<OsString> = vec![
        "-in".into(),
        volume.clone().into_os_string(),
        "-input_type".into(),
        "blastdb".into(),
        "-dbtype".into(),
        "prot".into(),
        "-out".into(),
        dir.join("copy").into_os_string(),
    ];
    assert!(refused("makeblastdb", &copy, &dir.join("g.pdb")));
    assert!(!refused("makeblastdb", &copy, &dir.join("big.00.pdb")));
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 review r2 (M2, L1): blastdbcheck's `-cdd_delta` (a flag) reads the RPS files and the
// two files of the CDD delta search; BLASTN's `-filtering_db` is read with the search's own use,
// without the options that filter or mask `-db`.
#[test]
fn cdd_delta_and_filtering_db_refuse_what_they_read() {
    let dir = fresh_dir("d26-cdd-fdb");
    write_volume_files(&dir, "w", &["pin", "phr", "psq"]);
    for base in ["v", "f"] {
        write_volume_files(&dir, base, &["nin", "nhr", "nsq", "naa"]);
    }
    write_volume_files(&dir, "v", &["nni", "nnd"]);
    // The repeat search (`-filtering_db`) reads sequences only, never id ISAMs.
    write_volume_files(&dir, "f", &["nni", "nnd", "nsi", "nsd"]);
    let check = |extra: &[&str]| -> Vec<OsString> {
        let mut args = vec!["-dbtype", "prot"];
        args.extend_from_slice(extra);
        db_words(&dir.join("w"), &args)
    };
    for name in ["w.rps", "w.loo", "w.aux", "w.freq", "w.wcounts", "w.obsr"] {
        assert!(
            refused("blastdbcheck", &check(&["-cdd_delta"]), &dir.join(name)),
            "{name}"
        );
        assert!(
            !refused("blastdbcheck", &check(&[]), &dir.join(name)),
            "{name}"
        );
    }
    let masked = db_words(
        &dir.join("v"),
        &[
            "-query",
            "q.fa",
            "-filtering_db",
            dir.join("f").to_str().unwrap(),
            "-db_soft_mask",
            "11",
            "-gilist",
            "gis.txt",
        ],
    );
    for name in ["v.naa", "v.nni", "f.nin", "f.nhr", "f.nsq"] {
        assert!(refused("blastn", &masked, &dir.join(name)), "{name}");
    }
    for name in ["f.naa", "f.nab", "f.nog", "f.nni", "f.nsi", "f.nsd"] {
        assert!(!refused("blastn", &masked, &dir.join(name)), "{name}");
    }
    // LOSAT Web's search reads the same files of `-filtering_db`.
    let arguments: Vec<&str> = masked.iter().map(|word| word.to_str().unwrap()).collect();
    let read = crate::web_adapter::search_database_read_files(
        crate::api::Program::Blastn,
        &arguments,
        &crate::blastinput::ncbi_environment::FileSystem,
        crate::web_adapter::SearchDatabases {
            dbs: &[dir.join("v").to_str().unwrap()],
            filtering_dbs: &[dir.join("f").to_str().unwrap()],
            strategy: None,
        },
    );
    let has = |name: &str| crate::utils::test_dir::lists_file(&read, &dir.join(name));
    for name in ["v.naa", "f.nin", "f.nhr", "f.nsq"] {
        assert!(has(name), "Web {name} in {read:?}");
    }
    for name in ["f.naa", "f.nog", "f.nni", "f.nsi"] {
        assert!(!has(name), "Web {name} in {read:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// WQA DECISIONS 163: a program that looks the ids of the sequences up (blastdbcheck) reads a
// complete pair of id index files only where the volume's headers hold an id of its kind: `p4` and
// `n4` hold GIs, `bx_html_ver` (`gb|ABC00001.1|` ids) has `p4`'s GI pair beside it. The searches
// write a hit from its own record and read no pair.
#[test]
fn a_complete_gi_pair_is_refused_only_where_the_headers_hold_gis() {
    let dir = fresh_dir("d163-gi-pair");
    let tests = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let ids = "fixtures/logfile_id_isam/db";
    for (form, source, pair, kind, held) in [
        ("p4", format!("{ids}/p4/db"), "p4", 'p', true),
        ("nogi", "db_search/bx_html_ver".into(), "p4", 'p', false),
        ("n4", format!("{ids}/n4/db"), "n4", 'n', true),
    ] {
        let to = dir.join(form);
        std::fs::create_dir_all(&to).unwrap();
        for part in ["hr", "in", "sq"] {
            let from = tests.join(format!("{source}.{kind}{part}"));
            std::fs::copy(from, to.join(format!("db.{kind}{part}"))).unwrap();
        }
        let words = db_words(&to.join("db"), &["-query", "q.fa"]);
        for name in [format!("db.{kind}ni"), format!("db.{kind}nd")] {
            std::fs::copy(tests.join(ids).join(pair).join(&name), to.join(&name)).unwrap();
        }
        let (programs, dbtype) = match kind {
            'p' => (&["blastp", "blastx", "psiblast", "deltablast"][..], "prot"),
            _ => (&["blastn", "tblastn", "tblastx"][..], "nucl"),
        };
        let checked = db_words(&to.join("db"), &["-dbtype", dbtype]);
        for name in [format!("db.{kind}ni"), format!("db.{kind}nd")] {
            for program in programs {
                let read = refused(program, &words, &to.join(&name));
                assert!(!read, "{program} {form} {name}");
            }
            assert_eq!(
                refused("blastdbcheck", &checked, &to.join(&name)),
                held,
                "blastdbcheck {form} {name}"
            );
        }
        // A half pair of the trace-id index: no search of this form looks an id up.
        if form == "n4" {
            std::fs::copy(tests.join(ids).join("ti/h.nnd"), to.join("db.ntd")).unwrap();
            let index = to.join("db.nti");
            for program in programs {
                assert!(!refused(program, &words, &index), "{program} {form} db.nti");
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 review r2 (M4): the database that a search strategy names, and those of the
// objects of blast_formatter's archive, are read by the run: the run's own import of the strategy
// and reading of the archive give their names.
#[test]
fn strategy_and_archive_databases_are_refused() {
    let dir = fresh_dir("d26-strategy-archive");
    for base in ["s", "o", "bn"] {
        write_volume_files(&dir, base, &["nin", "nhr", "nsq", "nni", "nnd"]);
    }
    write_volume_files(&dir, "bx", &["pin", "phr", "psq", "pni", "pnd"]);
    let manifest = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let strategy =
        std::fs::read_to_string(manifest.join("tests/fixtures/strategy/import/ss/blastn.db.ss"))
            .unwrap()
            .replace(
                "\"tests/db_search/arch_snucl\"",
                &format!("\"{}\"", dir.join("s").display()),
            );
    let strategy_path = dir.join("s.ss");
    std::fs::write(&strategy_path, strategy).unwrap();
    let imported: Vec<OsString> = vec![
        "-import_search_strategy".into(),
        strategy_path.clone().into_os_string(),
    ];
    // `s.nni`: the strategy may hold an id list.
    for name in ["s.nin", "s.nsq", "s.nni"] {
        assert!(refused("blastn", &imported, &dir.join(name)), "{name}");
    }
    assert!(!refused("blastn", &imported, &dir.join("o.nsq")));
    // The command line's `-db` overrides the strategy's database.
    let mut overridden = imported.clone();
    overridden.extend(["-db".into(), dir.join("o").into_os_string()]);
    assert!(refused("blastn", &overridden, &dir.join("o.nsq")));
    assert!(!refused("blastn", &overridden, &dir.join("s.nsq")));
    // A strategy that does not import opens no database.
    std::fs::write(dir.join("bad.ss"), b"not a strategy").unwrap();
    let bad: Vec<OsString> = vec![
        "-import_search_strategy".into(),
        dir.join("bad.ss").into_os_string(),
    ];
    assert!(!refused("blastn", &bad, &dir.join("s.nsq")));
    let archive =
        std::fs::read_to_string(manifest.join("tests/fixtures/archive_read/blastn_multi.asn"))
            .unwrap()
            .replace("\"db/bn\"", &format!("\"{}\"", dir.join("bn").display()));
    let archive_path = dir.join("a.asn");
    std::fs::write(&archive_path, archive).unwrap();
    let formatter = |outfmt: &str| -> Vec<OsString> {
        vec![
            "-archive".into(),
            archive_path.clone().into_os_string(),
            "-outfmt".into(),
            outfmt.into(),
        ]
    };
    // LOSAT Web's blast_formatter run reads the same files, which its check of a `-logfile` naming
    // a file compares with that name (`blast_formatter::read_files`; the name of `web.log` is none
    // of the database's files).
    let with_web_log = |argv: &[OsString]| -> Vec<OsString> {
        let mut words = argv.to_vec();
        words.extend(["-logfile".into(), dir.join("web.log").into_os_string()]);
        words
    };
    let web_reads = |argv: &[OsString], name: &str| {
        let (for_log, _) = crate::blast_formatter::read_files(&with_web_log(argv));
        crate::utils::test_dir::lists_file(&for_log, &dir.join(name))
    };
    // The pairwise report shows the subjects and looks the ids of its alignments up in the id
    // indexes that the volume has.
    let pairwise = formatter("0");
    for name in ["bn.nin", "bn.nsq", "bn.nhr", "bn.nni"] {
        assert!(
            refused("blast_formatter", &pairwise, &dir.join(name)),
            "{name}"
        );
    }
    for name in ["bn.pin", "bn.nsi", "bn.nti"] {
        assert!(
            !refused("blast_formatter", &pairwise, &dir.join(name)),
            "{name}"
        );
    }
    for name in ["a.asn", "bn.nin", "bn.nsq", "bn.nni"] {
        assert!(web_reads(&pairwise, name), "Web {name}");
    }
    // So does every other report that shows the subjects (WQA DECISIONS 186, the native open
    // trace of a blastn archive): XML, the tabular ones, JSON and XML2 to a file, SAM and the
    // organism report.
    let with_out = |mut words: Vec<OsString>, out: &str| {
        words.extend(["-out".into(), dir.join(out).into_os_string()]);
        words
    };
    for outfmt in [
        "5", "6", "7", "10", "13", "14", "15", "16", "17", "18", "20",
    ] {
        let shown = with_out(formatter(outfmt), "report");
        for name in ["bn.nin", "bn.nsq", "bn.nhr", "bn.nni"] {
            assert!(
                refused("blast_formatter", &shown, &dir.join(name)),
                "{outfmt} {name}"
            );
            assert!(web_reads(&shown, name), "Web {outfmt} {name}");
        }
    }
    // JSON and XML2 on the standard output end with NCBI's error after the database opens.
    for outfmt in ["13", "14"] {
        let stdout = formatter(outfmt);
        let mut dash = formatter(outfmt);
        dash.extend(["-out".into(), "-".into()]);
        for words in [&stdout, &dash] {
            assert!(refused("blast_formatter", words, &dir.join("bn.nin")));
            assert!(web_reads(words, "bn.nin"));
            for name in ["bn.nsq", "bn.nhr", "bn.nni"] {
                assert!(
                    !refused("blast_formatter", words, &dir.join(name)),
                    "{outfmt} {name}"
                );
                assert!(!web_reads(words, name), "Web {outfmt} {name}");
            }
        }
    }
    // The Seq-align report opens the database without its sequences.
    let seqalign = formatter("8");
    assert!(refused("blast_formatter", &seqalign, &dir.join("bn.nin")));
    for name in ["bn.nsq", "bn.nhr", "bn.nni"] {
        assert!(
            !refused("blast_formatter", &seqalign, &dir.join(name)),
            "{name}"
        );
        assert!(!web_reads(&seqalign, name), "Web {name}");
    }
    assert!(web_reads(&seqalign, "bn.nin"));
    // SAM and the organism report read what the archive's program lets them (WQA DECISIONS 187,
    // the native open trace of each program's archive): SAM of a blastx archive ends the run
    // before it opens the database (`sam_check`), and the organism report of a protein search
    // reads the subjects' definition lines without their letters; a blastn archive's read both.
    let blastx = std::fs::read_to_string(
        manifest.join("tests/fixtures/archive_read/blastx_strand_plus.asn"),
    )
    .unwrap()
    .replace("\"db/bx\"", &format!("\"{}\"", dir.join("bx").display()));
    let blastx_path = dir.join("bx.asn");
    std::fs::write(&blastx_path, blastx).unwrap();
    let of_blastx = |outfmt: &str| -> Vec<OsString> {
        vec![
            "-archive".into(),
            blastx_path.clone().into_os_string(),
            "-outfmt".into(),
            outfmt.into(),
        ]
    };
    let web_index = |argv: &[OsString]| {
        let (for_log, _) = crate::blast_formatter::read_files(&with_web_log(argv));
        for_log.iter().any(|file| file.ends_with(b"taxdb.bti"))
    };
    for (outfmt, read, unread) in [
        ("0", &["bx.pin", "bx.phr", "bx.psq", "bx.pni"][..], &[][..]),
        ("17", &[], &["bx.pin", "bx.phr", "bx.psq", "bx.pni"]),
        ("18", &["bx.pin", "bx.phr", "bx.pni"], &["bx.psq"]),
    ] {
        let words = of_blastx(outfmt);
        for name in read {
            assert!(
                refused("blast_formatter", &words, &dir.join(name)),
                "bx {outfmt} {name}"
            );
            assert!(web_reads(&words, name), "Web bx {outfmt} {name}");
        }
        for name in unread {
            assert!(
                !refused("blast_formatter", &words, &dir.join(name)),
                "bx {outfmt} {name}"
            );
            assert!(!web_reads(&words, name), "Web bx {outfmt} {name}");
        }
        assert!(web_reads(&words, "bx.asn"), "Web bx {outfmt}");
        assert_eq!(
            web_index(&words),
            outfmt != "17",
            "Web bx {outfmt} taxdb.bti"
        );
    }
    assert!(web_index(&formatter("17")), "Web bn 17 taxdb.bti");
    // A format that the formatter refuses ends the run before it opens the database.
    for outfmt in ["19", "21"] {
        let refused_format = formatter(outfmt);
        assert!(
            !refused("blast_formatter", &refused_format, &dir.join("bn.nin")),
            "{outfmt}"
        );
        assert!(!web_reads(&refused_format, "bn.nin"), "Web {outfmt}");
        assert!(web_reads(&refused_format, "a.asn"), "Web {outfmt}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The bytes that the calling thread has read (`rchar` of `/proc/thread-self/io`).
#[cfg(target_os = "linux")]
fn thread_read_bytes() -> u64 {
    std::fs::read_to_string("/proc/thread-self/io")
        .expect("/proc/thread-self/io")
        .lines()
        .find_map(|line| line.strip_prefix("rchar:"))
        .and_then(|value| value.trim().parse().ok())
        .expect("rchar of /proc/thread-self/io")
}

// Line WQA ARCH3: LOSAT Web's check of blast_formatter's `-logfile` (`blast_formatter::read_files`,
// called by the check of the words and by the run) reads the archive only where `-logfile` names
// a file, the one case where its list is compared with a name (`run_files::received_log_target`),
// and then once, so that a run without such a `-logfile` reads its archive once, in the run, as
// NCBI 2.17.0's does (dev read it in each call, and once for each `-archive` word).
#[cfg(target_os = "linux")]
#[test]
fn blast_formatter_reads_the_archive_for_a_log_file_alone() {
    let archive = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/archive_read/blastn_multi.asn");
    let size = std::fs::metadata(&archive).unwrap().len();
    let read_files = |words: &[OsString]| {
        let before = thread_read_bytes();
        let files = crate::blast_formatter::read_files(words);
        (thread_read_bytes() - before, files)
    };
    let words = |extra: &[&OsStr]| -> Vec<OsString> {
        let mut words: Vec<OsString> = vec!["-archive".into(), archive.clone().into_os_string()];
        words.extend(extra.iter().map(|word| word.to_os_string()));
        words
    };
    for log in [None, Some("-"), Some(""), Some("/dev/null")] {
        let extra: Vec<&OsStr> = log.map_or_else(Vec::new, |name| {
            vec![OsStr::new("-logfile"), OsStr::new(name)]
        });
        let (bytes, (for_log, for_out)) = read_files(&words(&extra));
        assert!(bytes < size, "{log:?}: {bytes} bytes of {size}");
        assert!(
            for_log.is_empty() && for_out.is_empty(),
            "{log:?}: {for_log:?}"
        );
    }
    let dir = fresh_dir("arch3-one-read");
    let log = dir.join("run.log");
    let twice = words(&[
        OsStr::new("-archive"),
        archive.as_os_str(),
        OsStr::new("-logfile"),
        log.as_os_str(),
    ]);
    let (bytes, (for_log, _)) = read_files(&twice);
    assert!((size..2 * size).contains(&bytes), "{bytes} bytes of {size}");
    assert!(crate::utils::test_dir::lists_file(&for_log, &archive));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn version_request_does_not_collect_argv_inputs() {
    let dir = fresh_dir("version-run");
    let query = dir.join("ver_q.fa");
    std::fs::write(&query, b">vq\nACGT\n").unwrap();
    let words: Vec<OsString> = vec![
        "-version".into(),
        "-query".into(),
        query.as_os_str().to_os_string(),
        "-logfile".into(),
        query.as_os_str().to_os_string(),
    ];
    let start = blastn_start(&words);
    assert!(check_disk_logfile("blastn", &words, &start, Some(query.as_os_str())).is_ok());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn missing_parent_directory_is_not_refused() {
    let dir = fresh_dir("missing-parent");
    let missing_dir_file = dir.join("no_such_dir").join("q.fa");
    let words: Vec<OsString> = vec!["-query".into(), missing_dir_file.as_os_str().to_os_string()];
    let start = blastn_start(&words);
    // open_log_file will not create a file in a missing parent dir; it falls back to stderr.
    assert!(
        check_disk_logfile("blastn", &words, &start, Some(missing_dir_file.as_os_str())).is_ok()
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn deltablast_rpsdb_components_including_wcounts_and_obsr_are_refused() {
    let dir = fresh_dir("deltablast-rpsdb");
    let pin = dir.join("cdd_sub.pin");
    let rps = dir.join("cdd_sub.rps");
    let wcounts = dir.join("cdd_sub.wcounts");
    let obsr = dir.join("cdd_sub.obsr");
    let other = dir.join("cdd_sub.log");
    for f in [&pin, &rps, &wcounts, &obsr, &other] {
        std::fs::write(f, b"x").unwrap();
    }
    let words: Vec<OsString> = vec![
        "-rpsdb".into(),
        dir.join("cdd_sub").as_os_str().to_os_string(),
    ];
    let start = ApplicationStart::of_process("deltablast", &words);
    for refused in [&pin, &rps, &wcounts, &obsr] {
        assert!(
            check_disk_logfile("deltablast", &words, &start, Some(refused.as_os_str())).is_err(),
            "expected deltablast refusal for {}",
            refused.display()
        );
    }
    assert!(check_disk_logfile("deltablast", &words, &start, Some(other.as_os_str())).is_ok());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn deltablast_db_and_rpsdb_uses_are_kept_apart() {
    let dir = fresh_dir("deltablast-db-rpsdb");
    for base in ["prot_db", "cdd_sub"] {
        write_volume_files(
            &dir,
            base,
            &["pin", "phr", "psq", "rps", "wcounts", "obsr", "ptf", "pto"],
        );
    }
    // Neither the hits nor the domains are looked up by their ids, where the id indexes are there.
    write_volume_files(&dir, "prot_db", &["pni", "pnd"]);
    write_volume_files(&dir, "cdd_sub", &["pni", "pnd"]);
    let words: Vec<OsString> = vec![
        "-db".into(),
        dir.join("prot_db").into_os_string(),
        "-rpsdb".into(),
        dir.join("cdd_sub").into_os_string(),
        "-taxids".into(),
        "9606".into(),
    ];
    for name in [
        "prot_db.pin",
        "prot_db.ptf",
        "prot_db.pto",
        "cdd_sub.pin",
        "cdd_sub.rps",
        "cdd_sub.wcounts",
        "cdd_sub.obsr",
    ] {
        assert!(refused("deltablast", &words, &dir.join(name)), "{name}");
    }
    for name in [
        "prot_db.pni",
        "prot_db.rps",
        "prot_db.wcounts",
        "prot_db.obsr",
        "cdd_sub.pni",
        "cdd_sub.ptf",
        "cdd_sub.pto",
    ] {
        assert!(!refused("deltablast", &words, &dir.join(name)), "{name}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D26 + RG-F F2f (S4/L8/S10): a strategy with ForceMbIndex names its own index database,
// which stays open even when `-db` overrides the searched database or when tblastx runs the
// strategy; the overridden `-db`'s own index is not opened.
#[test]
fn strategy_forced_index_with_db_override_refuses_index_db_and_not_overridden_db_index() {
    let dir = fresh_dir("d26-strategy-s4");
    for base in ["x", "o"] {
        write_volume_files(&dir, base, &["nin", "nhr", "nsq"]);
    }
    let manifest = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let strategy = std::fs::read_to_string(
        manifest.join("tests/fixtures/strategy/import/ss/blastn.useidx_force.ss"),
    )
    .unwrap()
    .replace(
        "\"tests/db_search/arch_snucl\"",
        &format!("\"{}\"", dir.join("x").display()),
    );
    let strategy_path = dir.join("idx.ss");
    std::fs::write(&strategy_path, strategy).unwrap();
    let overridden: Vec<OsString> = vec![
        "-import_search_strategy".into(),
        strategy_path.clone().into_os_string(),
        "-db".into(),
        dir.join("o").into_os_string(),
    ];
    for name in ["o.nin", "o.nsq", "x.nin", "x.shd", "x.00.idx"] {
        assert!(refused("blastn", &overridden, &dir.join(name)), "{name}");
    }
    for name in ["o.shd", "o.00.idx"] {
        assert!(!refused("blastn", &overridden, &dir.join(name)), "{name}");
    }
    let cross: Vec<OsString> = vec![
        "-import_search_strategy".into(),
        strategy_path.into_os_string(),
    ];
    for name in ["x.nin", "x.shd", "x.00.idx"] {
        assert!(refused("tblastx", &cross, &dir.join(name)), "{name}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn makeblastdb_and_makeprofiledb_output_alias_and_group_alias_are_refused() {
    let dir = fresh_dir("output-db-alias");
    let fasta = dir.join("n.fa");
    let list = dir.join("l.lst");
    std::fs::write(&fasta, b">s1\nACGTACGTACGT\n").unwrap();
    std::fs::write(&list, b"a.smp\n").unwrap();
    let mk_words: Vec<OsString> = vec![
        "-in".into(),
        fasta.into_os_string(),
        "-dbtype".into(),
        "nucl".into(),
        "-out".into(),
        dir.join("mk").into_os_string(),
    ];
    assert!(refused("makeblastdb", &mk_words, &dir.join("mk.nal")));
    assert!(refused("makeblastdb", &mk_words, &dir.join("index.alx")));
    assert!(!refused("makeblastdb", &mk_words, &dir.join("mk.pal")));
    assert!(!refused("makeblastdb", &mk_words, &dir.join("other.log")));
    let mp_words: Vec<OsString> = vec![
        "-in".into(),
        list.into_os_string(),
        "-out".into(),
        dir.join("mp").into_os_string(),
        "-dbtype".into(),
        "rps".into(),
    ];
    assert!(refused("makeprofiledb", &mp_words, &dir.join("mp.pal")));
    assert!(!refused("makeprofiledb", &mp_words, &dir.join("mp.nal")));
    assert!(!refused("makeprofiledb", &mp_words, &dir.join("other.log")));
    // `DeleteBlastDb` of both tools looks for the group alias file of the directory first
    // (NCBI 2.17.0, strace of makeprofiledb: `index.alx` before `mp.pal`): a log made at
    // `index.alx` is found as a group alias file.
    assert!(refused("makeprofiledb", &mp_words, &dir.join("index.alx")));
    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1328-1404,1511-1545
// makeprofiledb opens the profiles of its `-in` list in order, up to the first that ends the run
// (line WQA D54): a `-logfile` that names one of them is refused, one that names a later file, or
// a profile of a run that stops before the first, is the run's log.
#[test]
fn makeprofiledb_reads_the_profiles_of_its_list_up_to_its_first_stop() {
    let dir = fresh_dir("d54-profiles");
    let fixtures =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in");
    for name in ["a.smp", "b.smp", "c.smp"] {
        std::fs::copy(fixtures.join("pc.smp"), dir.join(name)).unwrap();
    }
    std::fs::copy(fixtures.join("z_l2p31.smp"), dir.join("columns.smp")).unwrap();
    std::fs::copy(fixtures.join("c1.smp"), dir.join("delta.smp")).unwrap();
    std::fs::write(dir.join("text.smp"), b"no profile\n").unwrap();
    let list = dir.join("l.lst");
    let line = |list: &std::path::Path, extra: &[&str]| -> Vec<OsString> {
        let mut words: Vec<OsString> = vec!["-in".into(), list.into()];
        words.extend(["-out".into(), dir.join("mp").into_os_string()]);
        words.extend(extra.iter().map(OsString::from));
        words
    };
    let missing_map = dir.join("missing.map");
    let rps: &[&str] = &["-dbtype", "rps"];
    // The names of the list, the options, and the files that the run opens and does not open.
    #[rustfmt::skip]
    let rows: [(&[&str], &[&str], &[&str], &[&str]); 12] = [
        (&["a.smp", "b.smp"], rps, &["a.smp", "b.smp"], &["c.smp"]),
        (&["a.smp", "text.smp", "c.smp"], rps, &["a.smp", "text.smp"], &["c.smp"]),
        // A name that is not there: the log is made there, and read.
        (&["a.smp", "new.smp", "c.smp"], rps, &["a.smp", "new.smp"], &["c.smp"]),
        // A profile that fails `x_CheckInputScoremat`, and one that is not binary.
        (&["columns.smp", "c.smp"], rps, &["columns.smp"], &["c.smp"]),
        (&["a.smp", "c.smp"], &["-binary"], &["a.smp"], &["c.smp"]),
        // The first pass of `-dbtype delta` comes before the count of the volumes, and ends at a
        // profile without the fields of `x_CheckDelta`.
        (&["a.smp", "c.smp"], &["-dbtype", "delta", "-max_smp_vol", "0"], &["a.smp"], &["c.smp"]),
        (&["delta.smp", "c.smp"], &["-dbtype", "delta"], &["delta.smp", "c.smp"], &[]),
        // As many volumes as profiles and one more: the first takes none.
        (&["a.smp"], &["-dbtype", "rps", "-max_smp_vol", "1"], &[], &["a.smp"]),
        (&["a.smp"], &["-dbtype", "rps", "-max_smp_vol", "0"], &[], &["a.smp"]),
        (&["a.smp"], &["-dbtype", "cobalt"], &[], &["a.smp"]),
        (&["a.smp"], &["-dbtype", "rps", "-dryrun"], &[], &["a.smp"]),
        (&["a.smp"], &["-taxid_map", missing_map.to_str().unwrap()], &[], &["a.smp"]),
    ];
    for (names, extra, read, unread) in rows {
        let paths: Vec<String> = names
            .iter()
            .map(|name| dir.join(name).to_str().unwrap().to_string())
            .collect();
        std::fs::write(&list, paths.join(" \t")).unwrap();
        let words = line(&list, extra);
        assert!(refused("makeprofiledb", &words, &list), "{names:?}");
        for (files, refuses) in [(read, true), (unread, false)] {
            for file in files {
                assert_eq!(
                    refused("makeprofiledb", &words, &dir.join(file)),
                    refuses,
                    "{file} of {names:?} {extra:?}"
                );
            }
        }
    }
    // The names of a list on the standard input are the run's alone.
    let words = line(std::path::Path::new("-"), rps);
    assert!(!refused("makeprofiledb", &words, &dir.join("a.smp")));
    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI 2.17.0 `makeprofiledb -in l.lst -dbtype rps -out 'my db'` (strace): `DeleteBlastDb`
// resolves the name split at the space, looks for `my.pal` and `my.pin` in the current directory
// and stops there (rc 0). A volume that a nested alias file names is looked for in the current
// directory as well (`x.pin` for `inner.pal` with `DBLIST in/x`).
#[test]
fn makeprofiledb_output_name_is_resolved_like_a_database_name() {
    let dir = fresh_dir("output-db-split");
    let cwd = std::env::current_dir().unwrap();
    let list = dir.join("l.lst");
    std::fs::write(&list, b"a.smp\n").unwrap();
    let words = |out: &std::path::Path| -> Vec<OsString> {
        vec![
            "-in".into(),
            list.clone().into_os_string(),
            "-out".into(),
            out.as_os_str().to_os_string(),
            "-dbtype".into(),
            "rps".into(),
        ]
    };
    let spaced = words(std::path::Path::new("my db"));
    for name in ["my.pal", "my.pin", "index.alx"] {
        assert!(refused("makeprofiledb", &spaced, &cwd.join(name)), "{name}");
    }
    for name in ["my db.pal", "my db.pin", "db.pal"] {
        assert!(
            !refused("makeprofiledb", &spaced, &cwd.join(name)),
            "{name}"
        );
    }
    std::fs::write(dir.join("mp.pal"), "TITLE t\nDBLIST inner\n").unwrap();
    std::fs::write(dir.join("inner.pal"), "TITLE i\nDBLIST in/x\n").unwrap();
    let nested = words(&dir.join("mp"));
    for name in ["mp.pal", "inner.pal"] {
        assert!(refused("makeprofiledb", &nested, &dir.join(name)), "{name}");
    }
    assert!(refused("makeprofiledb", &nested, &cwd.join("x.pin")));
    let _ = std::fs::remove_dir_all(&dir);
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
// makeprofiledb's removal looks for a relative `-out` along the whole search path, as NCBI 2.17.0
// does, and keeps a database of the name that it finds beyond the working directory (in the
// folder of the registry's `[BLAST] BLASTDB` here, where NCBI removes its volume files): the run
// still reads the files of that database to find it, so a `-logfile` at one of them is refused, as
// are the working directory's files of the name and a name from the root.
#[test]
fn makeprofiledb_relative_output_is_looked_for_in_the_registry_folder() {
    let dir = fresh_dir("output-db-profile-registry");
    let cwd = std::env::current_dir().unwrap();
    assert!(!cwd.join("d41oa-kept.pin").exists());
    let list = dir.join("l.lst");
    std::fs::write(&list, b"a.smp\n").unwrap();
    write_volume_files(&dir, "d41oa-kept", &["pin", "phr", "psq"]);
    let conf = dir.join("blastdb.ini");
    std::fs::write(
        &conf,
        format!("[BLAST]\nBLASTDB={}\n", registry_value(&dir)),
    )
    .unwrap();
    let words = |out: &std::path::Path| -> Vec<OsString> {
        vec![
            "-conffile".into(),
            conf.clone().into_os_string(),
            "-in".into(),
            list.clone().into_os_string(),
            "-out".into(),
            out.as_os_str().to_os_string(),
            "-dbtype".into(),
            "rps".into(),
        ]
    };
    let relative = words(std::path::Path::new("d41oa-kept"));
    for name in ["d41oa-kept.pin", "d41oa-kept.pal"] {
        assert!(
            refused("makeprofiledb", &relative, &dir.join(name)),
            "{name}"
        );
    }
    assert!(refused(
        "makeprofiledb",
        &relative,
        &cwd.join("d41oa-kept.pal")
    ));
    let rooted = words(&dir.join("d41oa-kept"));
    assert!(refused(
        "makeprofiledb",
        &rooted,
        &dir.join("d41oa-kept.pin")
    ));
    let _ = std::fs::remove_dir_all(&dir);
}

// Directory walks (NCBI 2.17.0):
// `blastdbcmd -list` opens the databases that its walk finds for the `-list_outfmt` letters that
// read them, `-remove_redundant_dbs` reads the alias files, `blastdbcheck -dir` checks each
// database; a new `-logfile` that the walk would list is listed (NCBI creates it first). No walk
// where NCBI's reader refuses the arguments' dependencies.
#[test]
fn the_walk_of_a_directory_refuses_the_files_that_it_reads() {
    let dir = fresh_dir("d40-walk");
    let t = dir.join("T");
    std::fs::create_dir_all(t.join("sub")).unwrap();
    write_volume_files(&t, "p1", &["pin", "phr", "psq"]);
    std::fs::write(t.join("pa.pal"), "TITLE pa\nDBLIST p1\n").unwrap();
    write_volume_files(&t.join("sub"), "s1", &["pin", "phr", "psq"]);
    let t_name = t.to_str().unwrap();
    let argv = |words: &[&str]| -> Vec<OsString> {
        let words = words
            .iter()
            .map(|&word| if word == "T" { t_name } else { word });
        words.map(OsString::from).collect()
    };
    let check = |program: &str, words: &[&str], name: &str, expected: bool| {
        let path = t.join(name);
        assert_eq!(
            refused(program, &argv(words), &path),
            expected,
            "{program} {words:?} -logfile T/{name}"
        );
    };
    for name in ["p1.pin", "pa.pal", "p1.psq", "sub/s1.pin", "new.pal"] {
        // The default `%f %p` opens no database.
        check("blastdbcmd", &["-list", "T"], name, false);
        check(
            "blastdbcmd",
            &["-list", "T", "-list_outfmt", "%x %t"],
            name,
            false,
        );
        // `-db` and `-show_blastdb_search_path` with `-list` are usage errors: nothing is read.
        for words in [
            &["-list", "T", "-list_outfmt", "%t", "-db", "x"][..],
            &[
                "-list",
                "T",
                "-list_outfmt",
                "%t",
                "-show_blastdb_search_path",
            ],
            &["-dir", "T", "-db", "x"],
        ] {
            let program = if words[0] == "-dir" {
                "blastdbcheck"
            } else {
                "blastdbcmd"
            };
            check(program, words, name, false);
        }
    }
    for fmt in ["%t", "%f %n", "%f %t %x", "%U", "%t %"] {
        let words = ["-list", "T", "-list_outfmt", fmt];
        for name in ["p1.pin", "pa.pal", "new.pal", "new.pin"] {
            check("blastdbcmd", &words, name, true);
        }
        // The opening reads no sequences, and sub/ is walked only with `-recursive`.
        for name in ["p1.psq", "p1.phr", "sub/s1.pin", "sub/new.pal", "p1.pog"] {
            check("blastdbcmd", &words, name, false);
        }
    }
    let recursive = ["-list", "T", "-list_outfmt", "%t", "-recursive"];
    check("blastdbcmd", &recursive, "sub/s1.pin", true);
    check("blastdbcmd", &recursive, "sub/new.pal", true);
    // `-remove_redundant_dbs` reads each alias file found, a new one too, whatever the format.
    let redundant = [
        "-list",
        "T",
        "-remove_redundant_dbs",
        "-list_outfmt",
        "none",
    ];
    check("blastdbcmd", &redundant, "pa.pal", true);
    check("blastdbcmd", &redundant, "new.pal", true);
    check("blastdbcmd", &redundant, "p1.pin", false);
    // blastdbcheck checks each database found as it checks its `-db`.
    for name in ["p1.pin", "p1.phr", "p1.psq", "pa.pal", "new.pin"] {
        check("blastdbcheck", &["-dir", "T"], name, true);
    }
    check("blastdbcheck", &["-dir", "T"], "sub/s1.pin", false);
    check(
        "blastdbcheck",
        &["-dir", "T", "-recursive"],
        "sub/s1.pin",
        true,
    );
    check(
        "blastdbcheck",
        &["-dir", "T", "-dbtype", "nucl"],
        "p1.pin",
        false,
    );
    // An alias file that is a dangling link to the new -logfile is the log once NCBI has made
    // it, which `-remove_redundant_dbs` reads whatever the format.
    #[cfg(unix)]
    {
        let l = dir.join("L");
        std::fs::create_dir_all(&l).unwrap();
        write_volume_files(&l, "p1", &["pin", "phr", "psq"]);
        std::os::unix::fs::symlink("log", l.join("x.pal")).unwrap();
        let words: Vec<OsString> = ["-list", l.to_str().unwrap(), "-remove_redundant_dbs"]
            .iter()
            .map(OsString::from)
            .collect();
        assert!(refused("blastdbcmd", &words, &l.join("log")));
        assert!(!refused("blastdbcmd", &words, &l.join("other.log")));
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// blastdbcmd without `-db` opens its default `nr`,
// unless a given argument excludes `-db` (the options of the lists; probe c r1-r3, r9).
#[test]
fn blastdbcmd_without_db_reads_its_default_database() {
    let databases = |words: &[&str]| {
        let words: Vec<OsString> = words.iter().map(OsString::from).collect();
        let start = ApplicationStart::of_process("blastdbcmd", &words);
        collect_run_inputs(
            "blastdbcmd",
            &words,
            Supplied::default(),
            &start,
            &OpenFiles::disk(),
        )
        .databases
    };
    for words in [
        &["-entry", "all"][..],
        &["-info"],
        &["-metadata"],
        &["-tax_info"],
        &[],
    ] {
        assert_eq!(databases(words), [OsString::from("nr")], "{words:?}");
    }
    assert_eq!(databases(&["-db", "x", "-info"]), [OsString::from("x")]);
    for words in [
        &["-recursive"][..],
        &["-remove_redundant_dbs"],
        &["-list_outfmt", "%f %t"],
        &["-list", "d"],
        &["-show_blastdb_search_path"],
        // The reader ends the run before it opens `nr`.
        &["-entry", "all", "-dbtype", "bogus"],
        &["-entry", "all", "-bogus_option"],
        &["-h"],
        &["-help"],
    ] {
        assert!(databases(words).is_empty(), "{words:?}");
    }
}

// A command line that the program's reader does not
// accept (an argument error, `-h`, `-help`) ends the run before it reads an input, so the check
// counts none (NCBI appends its error, or nothing, to the file), for every program.
#[test]
fn a_command_line_that_the_reader_ends_reads_no_input() {
    let dir = fresh_dir("d40-reader");
    let t = dir.join("T");
    std::fs::create_dir_all(&t).unwrap();
    write_volume_files(&t, "p1", &["pin", "phr", "psq"]);
    let q = dir.join("q.fa");
    std::fs::write(&q, ">q\nMKV\n").unwrap();
    let (t_name, q_name) = (t.to_str().unwrap(), q.to_str().unwrap());
    let argv = |words: &[&str]| -> Vec<OsString> {
        let named = words.iter().map(|&word| match word {
            "T" => t_name,
            "Q" => q_name,
            _ => word,
        });
        named.map(OsString::from).collect()
    };
    let pin = t.join("p1.pin");
    let rows: [(&str, &[&str], &std::path::Path); 4] = [
        ("blastdbcmd", &["-list", "T", "-list_outfmt", "%t"], &pin),
        ("blastdbcheck", &["-dir", "T"], &pin),
        ("blastp", &["-query", "Q"], &q),
        ("makeblastdb", &["-in", "Q", "-dbtype", "prot"], &q),
    ];
    for (program, words, path) in rows {
        assert!(refused(program, &argv(words), path), "{program} {words:?}");
        for ends in [
            &["-dbtype", "bogus"][..],
            &["-bogus_option"],
            &["-h"],
            &["-help"],
        ] {
            let mut line = argv(words);
            line.extend(ends.iter().map(OsString::from));
            assert!(!refused(program, &line, path), "{program} {line:?}");
            let mut line = argv(ends);
            line.extend(argv(words));
            assert!(!refused(program, &line, path), "{program} {line:?}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Configuration loads that end the run (NCBI 2.17.0):
// a configuration load that ends the run (a `-conffile` that is not a file, exit status 255; one
// that throws, exit status 2) ends it after NCBI opened the -logfile and before the argument
// reader, so the run reads none of its inputs; a `-conffile` that loads leaves them.
#[test]
fn a_configuration_load_that_ends_the_run_reads_no_input() {
    let dir = fresh_dir("d40-conf");
    let q = dir.join("q.fa");
    std::fs::write(&q, ">q\nMKV\n").unwrap();
    let pal = dir.join("X.pal");
    std::fs::write(&pal, b"keep\n").unwrap();
    std::fs::create_dir_all(dir.join("D")).unwrap();
    std::fs::write(dir.join("ok.ini"), b"[BLAST]\n").unwrap();
    std::fs::write(dir.join("c.ini"), b"[x\n").unwrap();
    let name = |file: &str| dir.join(file).into_os_string();
    let rows: [(&str, &[&str], &std::path::Path); 4] = [
        ("blastp", &["-query", "q.fa", "-subject", "q.fa"], &q),
        ("dustmasker", &["-in", "q.fa"], &q),
        ("makeblastdb", &["-in", "q.fa", "-dbtype", "prot"], &q),
        ("blastdbcmd", &["-db", "X", "-entry", "all"], &pal),
    ];
    for (program, words, path) in rows {
        let line = |conffile: Option<&str>| {
            let mut line: Vec<OsString> = words
                .iter()
                .map(|&word| match word {
                    "q.fa" | "X" => name(word),
                    _ => OsString::from(word),
                })
                .collect();
            if let Some(conffile) = conffile {
                line.extend([OsString::from("-conffile"), name(conffile)]);
            }
            line
        };
        assert!(refused(program, &line(None), path), "{program}");
        assert!(refused(program, &line(Some("ok.ini")), path), "{program}");
        for conffile in ["missing.ini", "D", "c.ini"] {
            assert!(
                !refused(program, &line(Some(conffile)), path),
                "{program} -conffile {conffile}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// `-dryrun` ends the run after the reader (NCBI 2.17.0)
// where the program keeps NCBI's default `DryRun` (exit status 0, the file as it was), so the
// check counts no input there; makeprofiledb's and rpsbproc's `DryRun` run their `Init`, which
// opens their inputs (`ncbi_environment::dry_run_reads_inputs`).
#[test]
fn a_dry_run_reads_no_input_where_dry_run_runs_nothing() {
    let dir = fresh_dir("d40-dryrun");
    let t = dir.join("T");
    std::fs::create_dir_all(&t).unwrap();
    write_volume_files(&t, "p1", &["pin", "phr", "psq"]);
    let q = dir.join("q.fa");
    std::fs::write(&q, ">q\nMKV\n").unwrap();
    let (t_name, q_name) = (t.to_str().unwrap(), q.to_str().unwrap());
    let p1 = t.join("p1");
    let argv = |words: &[&str]| -> Vec<OsString> {
        let named = words.iter().map(|&word| match word {
            "T" => t_name,
            "Q" => q_name,
            "P1" => p1.to_str().unwrap(),
            _ => word,
        });
        named.map(OsString::from).collect()
    };
    let pin = t.join("p1.pin");
    let rows: [(&str, &[&str], &std::path::Path, bool); 6] = [
        (
            "blastdbcmd",
            &["-list", "T", "-list_outfmt", "%t"],
            &pin,
            false,
        ),
        ("blastdbcmd", &["-db", "P1", "-entry", "all"], &pin, false),
        ("blastdbcheck", &["-dir", "T"], &pin, false),
        ("blastp", &["-query", "Q"], &q, false),
        ("makeblastdb", &["-in", "Q", "-dbtype", "prot"], &q, false),
        ("makeprofiledb", &["-in", "Q"], &q, true),
    ];
    for (program, words, path, dry_run_reads) in rows {
        assert!(refused(program, &argv(words), path), "{program} {words:?}");
        let mut line = argv(words);
        line.push("-dryrun".into());
        assert_eq!(
            refused(program, &line, path),
            dry_run_reads,
            "{program} {line:?}"
        );
        let mut line = argv(&["-dryrun"]);
        line.extend(argv(words));
        assert_eq!(
            refused(program, &line, path),
            dry_run_reads,
            "{program} {line:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// deltablast's default `-rpsdb` (`cdd_delta`) comes from the reader's arguments as blastdbcmd's
// `nr` (`Args::defaults`): counted without `-rpsdb`, not where `-rpsdb` names another database.
#[test]
fn deltablast_without_rpsdb_reads_its_default_cdd_delta() {
    let rps_databases = |words: &[&str]| -> Vec<OsString> {
        let words: Vec<OsString> = words.iter().map(OsString::from).collect();
        let start = ApplicationStart::of_process("deltablast", &words);
        collect_run_inputs(
            "deltablast",
            &words,
            Supplied::default(),
            &start,
            &OpenFiles::disk(),
        )
        .named_databases
        .into_iter()
        .filter(|db| db.db_use == DbUse::CDD_DELTA_SEARCH)
        .map(|db| db.name)
        .collect()
    };
    assert_eq!(rps_databases(&["-db", "x"]), [OsString::from("cdd_delta")]);
    assert_eq!(
        rps_databases(&["-db", "x", "-rpsdb", "r"]),
        [OsString::from("r")]
    );
}

// blastdb_aliastool reads its -gi_file_in (NCBI 2.17.0)
// only where its reader opens -gi_file_out (`fPreOpen`), so a -logfile that names the input is
// refused where the output opens and is the run's log where it does not (a missing folder, a
// directory, the empty name: the reader's argument error); the check makes no file.
#[test]
fn a_gi_file_out_that_cannot_be_made_reads_no_gi_file_in() {
    let dir = fresh_dir("d40-gi-out");
    let gi = dir.join("g.txt");
    std::fs::write(&gi, b"1\n2\n3\n").unwrap();
    std::fs::create_dir_all(dir.join("d")).unwrap();
    for (out, refused) in [
        (dir.join("o.bgl").into_os_string(), true),
        (dir.join("nodir").join("o.bgl").into_os_string(), false),
        (dir.join("d").into_os_string(), false),
        (OsString::new(), false),
    ] {
        let words: Vec<OsString> = vec![
            "-gi_file_in".into(),
            gi.clone().into_os_string(),
            "-gi_file_out".into(),
            out.clone(),
            "-logfile".into(),
            gi.clone().into_os_string(),
        ];
        let start = ApplicationStart::of_process("blastdb_aliastool", &words);
        assert_eq!(
            check_disk_logfile("blastdb_aliastool", &words, &start, Some(gi.as_os_str())).is_err(),
            refused,
            "{out:?}"
        );
    }
    assert!(!dir.join("o.bgl").exists(), "the check made -gi_file_out");
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D35 (WQA DECISIONS 62, 186), as the native open trace shows it: blast_formatter's
// reports of a database object look the database's subjects up in the taxonomy name database,
// its formats 8, 9, 11 and 12 do not, and its report of a `-subject` object looks every taxid up for
// the plural names and in the organism report (`-outfmt 18`, `organism.rs`); LOSAT Web's list (`tool_database_files`) reads the same use as the command
// line (`db_use`). `taxdb.bti` is listed where the run looks for it, found or not.
#[test]
fn blast_formatter_looks_for_the_taxonomy_names_where_its_report_prints_them() {
    let db = [(b"protdb/tfp".to_vec(), SeqType::Protein)];
    let has_index = |files: &[Vec<u8>]| files.iter().any(|file| file.ends_with(b"taxdb.bti"));
    for (fmt, database, every_taxid) in [
        ("0", true, false),
        ("4", true, false),
        ("5", true, false),
        ("6", true, false),
        ("7", true, false),
        ("10", true, false),
        ("6 std sscinames", true, true),
        // JSON and XML2 on the standard output: NCBI's error after the database opens.
        ("13", false, false),
        ("14", false, false),
        ("15", true, false),
        ("16", true, false),
        ("17", true, false),
        ("18", true, true),
        ("20", true, false),
        ("8", false, false),
        ("9", false, false),
        ("11", false, false),
        ("12", false, false),
    ] {
        let words = ["-archive", "a.asn", "-outfmt", fmt];
        let (run_use, lookups) = db_use("blast_formatter", &words);
        let names = run_use.database_taxonomy() == TaxonomyRead::Names;
        assert_eq!(names, database, "{fmt}");
        assert_eq!(
            lookups
                .noted(run_use, TaxonomyRead::None)
                .taxonomy_names(TaxonomyRead::None)
                != TaxonomyRead::None,
            every_taxid,
            "{fmt}"
        );
        let with_db = tool_database_files("blast_formatter", &words, &db, run_use, lookups);
        assert_eq!(
            has_index(&with_db),
            database || every_taxid,
            "{fmt}, a database"
        );
        let without = tool_database_files("blast_formatter", &words, &[], run_use, lookups);
        assert_eq!(has_index(&without), every_taxid, "{fmt}, no database");
    }
    // The default format is the pairwise report.
    assert_eq!(
        db_use("blast_formatter", &["-archive", "a.asn"])
            .0
            .database_taxonomy(),
        TaxonomyRead::Names
    );
    // JSON and XML2 to a file read the subjects.
    for fmt in ["13", "14"] {
        let words = ["-archive", "a.asn", "-outfmt", fmt, "-out", "x"];
        assert_eq!(
            db_use("blast_formatter", &words).0.database_taxonomy(),
            TaxonomyRead::Names,
            "{fmt}"
        );
    }
}

// Line WQA D35: deltablast's domain database (`-rpsdb`) is not a database whose subjects are
// looked up in the taxonomy name database (the native open trace of `-subject ... -outfmt 6`
// touches no taxonomy file), but with `-show_domain_hits` (the next test); its `-db` is, and its
// reports that look every taxid up are.
#[test]
fn deltablast_s_domain_database_looks_for_no_taxonomy_names() {
    assert_eq!(
        DbUse::CDD_DELTA_SEARCH.database_taxonomy(),
        TaxonomyRead::None
    );
    assert_eq!(
        DbUse::of_program("deltablast").database_taxonomy(),
        TaxonomyRead::Names
    );
    let subject = ["-subject", "s.faa", "-rpsdb", "cdd"];
    // The organism report reads the names; the plural names of subjects without a taxid the
    // index alone (WQA DECISIONS 190).
    for (fmt, read) in [
        ("6", TaxonomyRead::None),
        ("18", TaxonomyRead::Names),
        ("6 std sscinames", TaxonomyRead::Index),
    ] {
        let words = [&subject[..], &["-outfmt", fmt]].concat();
        let (run_use, lookups) = db_use("deltablast", &words);
        let run_use = lookups.noted(run_use, TaxonomyRead::None);
        assert_eq!(run_use.taxonomy_names(TaxonomyRead::None), read, "{fmt}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259,360-380
// Line WQA D35, item E2: `-show_domain_hits` puts the domain database in the scope of the run,
// whose loader looks names up where the run's reports, prefetch or PSSMs load a subject: by the
// rule of `-db`'s database, the engine's too (`DeltaRun::open_side`).
#[test]
fn the_domain_database_of_shown_domain_hits_looks_names_up_where_the_run_does() {
    for (fmt, options, looks_up) in [
        ("0", &[][..], true),
        ("6", &[], true),
        ("8", &[], false),
        ("9", &[], false),
        ("11", &[], false),
        ("12", &[], false),
        ("8", &["-num_iterations", "1"], false),
        ("8", &["-num_iterations", "2"], true),
        ("11", &["-num_iterations", "2"], true),
        ("12", &["-save_pssm_after_last_round"], true),
    ] {
        let words = [&["-db", "d", "-rpsdb", "c", "-outfmt", fmt][..], options].concat();
        let domain = |words: &[&str]| {
            DbUse::CDD_DELTA_SEARCH
                .opened_by(db_use("deltablast", words).0)
                .database_taxonomy()
        };
        assert_eq!(domain(&words), TaxonomyRead::None, "{words:?}");
        let shown = [&words[..], &["-show_domain_hits"]].concat();
        let read = if looks_up {
            TaxonomyRead::Names
        } else {
            TaxonomyRead::None
        };
        assert_eq!(domain(&shown), read, "{shown:?}");
    }
}

// Line WQA D35, item E2: BLASTN's repeat search of `-filtering_db` looks no name up (NCBI
// 2.17.0's open trace of `-subject ... -filtering_db ... -outfmt 6` touches no taxonomy file), so
// a `-subject` run with it reads of the taxonomy name database what its report reads.
#[test]
fn the_filtering_database_looks_for_no_taxonomy_names() {
    let database = DbUse::REPEATS.database_taxonomy();
    assert_eq!(database, TaxonomyRead::None);
    for (fmt, read) in [
        ("6", TaxonomyRead::None),
        ("6 std sscinames", TaxonomyRead::Index),
        ("18", TaxonomyRead::Names),
    ] {
        let words = ["-subject", "s", "-filtering_db", "r", "-outfmt", fmt];
        let (run_use, lookups) = db_use("blastn", &words);
        let run_use = lookups.noted(run_use, database);
        assert_eq!(run_use.taxonomy_names(database), read, "{fmt}");
    }
}

// Line WQA D35, item E2: the options of a `-db` search give the refusal the engines' rule
// (`TaxNameReads::of_format`, whose table is `common::database`'s test; NCBI 2.17.0's traces
// `bp-8`, `bp-11`, `psi-11-it1`, `psi-11-it0`, `psi-11-it2`, `psi-11-it1-save`, `psi-11-phi`,
// `psi-8-phi`, `dl-11-it1` and `dl-11-it2`).
#[test]
fn a_search_looks_for_the_taxonomy_names_where_it_loads_its_subjects() {
    for program in [
        "blastn",
        "blastp",
        "blastx",
        "tblastn",
        "tblastx",
        "psiblast",
        "deltablast",
        "rpsblast",
        "rpstblastn",
    ] {
        for (fmt, looks_up) in [("0", true), ("6", true), ("8", false), ("11", false)] {
            let (run_use, _) = db_use(program, &["-db", "d", "-outfmt", fmt]);
            let read = run_use.database_taxonomy();
            assert_eq!(read == TaxonomyRead::Names, looks_up, "{program} {fmt}");
            assert_eq!(read == TaxonomyRead::None, !looks_up, "{program} {fmt}");
        }
    }
    for (program, fmt, options, looks_up) in [
        ("psiblast", "11", &["-num_iterations", "1"][..], false),
        ("psiblast", "11", &["-num_iterations", "0"], true),
        ("psiblast", "11", &["-num_iterations", "2"], true),
        ("psiblast", "11", &["-save_pssm_after_last_round"], true),
        ("psiblast", "11", &["-phi_pattern", "p"], true),
        ("psiblast", "8", &["-phi_pattern", "p"], false),
        ("deltablast", "11", &["-num_iterations", "1"], false),
        ("deltablast", "11", &["-num_iterations", "2"], true),
    ] {
        let words = [&["-db", "d", "-outfmt", fmt][..], options].concat();
        let read = db_use(program, &words).0.database_taxonomy();
        assert_eq!(read == TaxonomyRead::Names, looks_up, "{program} {words:?}");
    }
}

// Line WQA D35 (P4-CAUSE fix 1): a report's `-outfmt` is read for its taxonomy lookups only
// where it decides, a run whose databases do not look for the taxonomy names; one whose databases
// do reads them already, and its use is left as the options made it.
#[test]
fn report_lookups_are_noted_only_where_no_database_looks_for_the_names() {
    use TaxonomyRead::{Index, Names};
    for (program, input) in [
        ("blastp", "-subject"),
        ("blastn", "-subject"),
        ("deltablast", "-subject"),
        ("blast_formatter", "-archive"),
    ] {
        for (fmt, read) in [("6 std sscinames", Index), ("18", Names)] {
            let words = [input, "s", "-outfmt", fmt];
            let (run_use, lookups) = db_use(program, &words);
            let none = TaxonomyRead::None;
            assert_eq!(run_use.taxonomy_names(none), none, "{program} {fmt}");
            let alone = lookups.noted(run_use, none);
            assert_eq!(alone.taxonomy_names(none), read, "{program} {fmt}");
            // Databases that read the index alone: the report still decides the names.
            let filtered = lookups.noted(run_use, Index);
            assert_eq!(filtered.taxonomy_names(Index), read, "{program} {fmt}");
            // A database that reads the names leaves nothing to the report.
            assert_eq!(lookups.noted(run_use, Names), run_use, "{program} {fmt}");
            assert_eq!(run_use.taxonomy_names(Names), Names, "{program} {fmt}");
        }
    }
    // A report that looks no taxid up leaves the use as it is, a run without `-outfmt` too.
    for words in [
        &["-subject", "s", "-outfmt", "6"][..],
        &["-subject", "s"][..],
    ] {
        let (run_use, lookups) = db_use("blastp", words);
        assert_eq!(
            lookups.noted(run_use, TaxonomyRead::None),
            run_use,
            "{words:?}"
        );
    }
}

// Line WQA D35 (WQA DECISIONS 187, R-D35r1a M1): blastdbcmd looks the taxonomy's names up where its
// mode prints them (`-tax_info`; the FASTA and Bioseq formatters and `%L %B %K %S %C %N` of its
// retrieval), not for `-info`, `-metadata`, a format without them nor a run without a mode (NCBI's
// "Must specify query type"). Its own `-taxids` and `-taxidlist` are widened with
// `taxonomy4blast.sqlite3` whatever its `-outfmt` (`x_InitBlastDB_TaxIdList`), unless
// `-no_taxid_expansion`.
#[test]
fn blastdbcmd_looks_for_the_taxonomy_files_where_its_mode_reads_them() {
    for (words, names, tree) in [
        (&["-db", "d", "-info"][..], false, false),
        (&["-db", "d", "-metadata"], false, false),
        (&["-db", "d", "-tax_info"], true, false),
        (&["-db", "d"], false, false),
        (&["-db", "d", "-entry", "all"], true, false),
        (&["-db", "d", "-entry", "all", "-outfmt", "%f"], true, false),
        (&["-db", "d", "-entry", "all", "-outfmt", "%b"], true, false),
        (
            &["-db", "d", "-entry", "all", "-outfmt", "%a"],
            false,
            false,
        ),
        (
            &["-db", "d", "-entry", "all", "-outfmt", "%a %T %X"],
            false,
            false,
        ),
        (
            &["-db", "d", "-entry", "all", "-outfmt", "%a %S"],
            true,
            false,
        ),
        (&["-db", "d", "-entry", "all", "-outfmt", "%L"], true, false),
        (&["-db", "d", "-entry", "all", "-outfmt", "%N"], true, false),
        (
            &["-db", "d", "-taxids", "9606", "-outfmt", "%a"],
            false,
            true,
        ),
        (&["-db", "d", "-taxids", "9606"], true, true),
        (
            &["-db", "d", "-taxidlist", "t.txt", "-outfmt", "%T"],
            false,
            true,
        ),
        (
            &["-db", "d", "-taxids", "9606", "-no_taxid_expansion"],
            true,
            false,
        ),
        (
            &[
                "-db",
                "d",
                "-taxids",
                "9606",
                "-outfmt",
                "%a",
                "-no_taxid_expansion",
            ],
            false,
            false,
        ),
    ] {
        let (run_use, _) = db_use("blastdbcmd", words);
        assert_eq!(
            run_use.database_taxonomy() == TaxonomyRead::Names,
            names,
            "{words:?}"
        );
        assert_eq!(run_use.reads_taxonomy_tree(), tree, "{words:?}");
        assert_eq!(
            run_use.reads_taxonomy_files(TaxonomyRead::None),
            tree,
            "{words:?}"
        );
    }
    // A directory walk opens no database's taxonomy names.
    let (list, _) = db_use("blastdbcmd", &["-list", ".", "-list_outfmt", "%f %t"]);
    assert_eq!(list.walked().database_taxonomy(), TaxonomyRead::None);
}

// Line WQA D35 (I-D35e4): `blastdbcmd -entry_batch` looks up the taxonomy names of the sequences
// that its ids find (blastdbcmd.cpp:375-485; `taxdb.bti` opens at the first lookup,
// seqdbtax.cpp:217-220), so a `-logfile` named like `taxdb.bti` is refused where a volume can
// yield one id of the batch, and not where none can (an ordinal id of a version 5 volume, no id).
// `gnl|BL_ORD_ID|0` is no ordinal id: its tag `0` stays text (`CObject_id::SetStrOrId`,
// Object_id.cpp:187-198), a version 4 lookup stops at it (`CObject_id::GetId()`) and a version 5
// one skips it, so it yields nothing on either (NCBI 2.17.0 traces, I-D35f). The reading of the
// database waits for the batch (`EntryReach::Batch`), which the check reads only for a `-logfile`
// that names a taxonomy file.
#[test]
fn blastdbcmd_entry_batch_looks_names_up_where_a_volume_yields_one_of_its_ids() {
    let dir = fresh_dir("d35-entry-batch-taxonomy");
    let batch = dir.join("ids.txt");
    let batch_words = |db: &str| {
        db_words(
            &idlist_fixtures().join(db),
            &["-entry_batch", batch.to_str().unwrap()],
        )
    };
    for (db, ids, refuses) in [
        ("g", "gnl|BL_ORD_ID|1\n", false),
        ("g", "gnl|BL_ORD_ID|0\n", false),
        ("g", "", false),
        ("g", "gnl|BL_ORD_ID|1\nP20106\n", true),
        ("g4", "gnl|BL_ORD_ID|1\n", true),
        ("g4", "gnl|BL_ORD_ID|0\n", false),
    ] {
        std::fs::write(&batch, ids).unwrap();
        assert_eq!(
            refused(
                "blastdbcmd",
                &batch_words(db),
                std::path::Path::new("taxdb.bti")
            ),
            refuses,
            "{db} {ids:?}"
        );
    }
    let g = idlist_fixtures().join("g");
    let words = batch_words("g");
    let (run_use, _) = db_use("blastdbcmd", &words[..]);
    let search_path = SearchPath::from_environment(None);
    let read = SeqDb::read_paths(
        g.as_os_str().as_encoded_bytes(),
        SeqType::Protein,
        &search_path,
        run_use,
    );
    assert_eq!(read.reach, EntryReach::Batch);
    let mut inputs = RunInputs::new(run_use);
    inputs.databases.push(g.into_os_string());
    let log = |path: PathBuf| [LogTarget::new(path)];
    let unread = |_: usize| -> bool { panic!("the batch was read") };
    assert!(!names_taxonomy_file(
        &log(dir.join("run.log")),
        &search_path,
        &inputs,
        &mut [true],
        &[0],
        unread,
    ));
    let taxdb = std::env::current_dir().unwrap().join("taxdb.bti");
    let mut reads = 0;
    for reaches in [false, true] {
        let named = names_taxonomy_file(
            &log(taxdb.clone()),
            &search_path,
            &inputs,
            &mut [true],
            &[0],
            |at| {
                assert_eq!(at, 0);
                reads += 1;
                reaches
            },
        );
        assert_eq!(named, reaches);
    }
    assert_eq!(reads, 2);
    let _ = std::fs::remove_dir_all(&dir);
}

// Row D35-ORD0 (I-D35f): on a version 4 volume (g4) the lookup of `gnl|BL_ORD_ID|0` stops the run
// (`CObject_id::GetId()`, rc 1): an `-entry_batch` without `-get_dups` looks every id up before it
// writes a sequence, so it writes none (blastdbcmd.cpp:399-407); `-entry` and `-get_dups` write the
// sequences of the ids before it first. The ids after it are never looked up. A version 5 volume
// (g) skips it. So `taxdb.bti`, which the names of a written sequence open, is an input only where
// an id before the stop finds a sequence, or on version 5; and the volume's header and sequence
// files are not opened where the run writes none.
#[test]
fn blastdbcmd_stops_at_ordinal_id_zero_on_a_version4_volume() {
    let dir = fresh_dir("d35-ord0");
    let batch = dir.join("ids.txt");
    let taxdb = std::path::Path::new("taxdb.bti");
    let ord0 = "gnl|BL_ORD_ID|0";
    let batch_words = |db: &str, get_dups: bool| {
        let mut words = db_words(
            &idlist_fixtures().join(db),
            &["-entry_batch", batch.to_str().unwrap()],
        );
        if get_dups {
            words.push("-get_dups".into());
        }
        words
    };
    for (db, ids, get_dups, refuses) in [
        ("g4", format!("{ord0}\nP20106\n"), false, false),
        ("g4", format!("P20106\n{ord0}\n"), false, false),
        ("g4", format!("P20106\n{ord0}\n"), true, true),
        ("g4", format!("{ord0}\nP20106\n"), true, false),
        ("g4", "P20106\n".to_string(), false, true),
        ("g", format!("{ord0}\nP20106\n"), false, true),
        ("g", format!("P20106\n{ord0}\n"), true, true),
        // Review r1 M-1 of PR #2317: with `-get_dups` a line whose format names a mask algorithm
        // that g4 lacks is skipped before its lookup (blastdbcmd.cpp:456-460), so its id stops
        // nothing and P20106 is written; without it every id is looked up first (:399-407).
        ("g4", format!("{ord0} 7\nP20106\n"), true, true),
        ("g4", format!("{ord0} 7\nP20106\n"), false, false),
        ("g4", format!("{ord0} 1-5\nP20106\n"), true, false),
    ] {
        std::fs::write(&batch, &ids).unwrap();
        assert_eq!(
            refused("blastdbcmd", &batch_words(db, get_dups), taxdb),
            refuses,
            "{db} {ids:?} -get_dups {get_dups}"
        );
    }
    for (db, entry, refuses) in [
        ("g4", format!("{ord0},P20106"), false),
        ("g4", format!("P20106,{ord0}"), true),
        ("g", format!("{ord0},P20106"), true),
    ] {
        let words = db_words(&idlist_fixtures().join(db), &["-entry", &entry]);
        assert_eq!(
            refused("blastdbcmd", &words, taxdb),
            refuses,
            "{db} -entry {entry}"
        );
    }
    // The index is read, and the string index where an id before the stop is looked up in it.
    let g4 = |ext: &str| idlist_fixtures().join(format!("g4.{ext}"));
    std::fs::write(&batch, format!("P20106\n{ord0}\n")).unwrap();
    let words = batch_words("g4", false);
    for (ext, refuses) in [("phr", false), ("psq", false), ("pin", true), ("psi", true)] {
        assert_eq!(
            refused("blastdbcmd", &words, &g4(ext)),
            refuses,
            "P20106 first: g4.{ext}"
        );
    }
    std::fs::write(&batch, format!("{ord0}\nP20106\n")).unwrap();
    let words = batch_words("g4", false);
    for (ext, refuses) in [
        ("phr", false),
        ("psq", false),
        ("pin", true),
        ("psi", false),
    ] {
        assert_eq!(
            refused("blastdbcmd", &words, &g4(ext)),
            refuses,
            "{ord0} first: g4.{ext}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D35 (WQA DECISIONS 187, R-D35r1a M2): a search whose JSON or XML2 report goes to the
// standard output ends at NCBI's XInclude error before it runs (`UseXInclude`), so it looks no
// taxonomy name up; its own taxonomy filter is made before (`taxonomy4blast.sqlite3`).
#[test]
fn a_search_that_ends_at_the_xinclude_error_looks_no_taxonomy_name_up() {
    for program in [
        "blastn", "blastp", "blastx", "tblastn", "tblastx", "psiblast",
    ] {
        for (fmt, out, names) in [
            ("13", None, false),
            ("14", None, false),
            ("13", Some("-"), false),
            ("14", Some("-"), false),
            ("13", Some("x"), true),
            ("14", Some("x"), true),
            ("6", None, true),
            ("15", None, true),
        ] {
            let mut words = vec!["-db", "d", "-taxids", "9606", "-outfmt", fmt];
            words.extend(out.map(|out| ["-out", out]).into_iter().flatten());
            let (run_use, lookups) = db_use(program, &words);
            let database = run_use.database_taxonomy();
            let run_use = lookups.noted(run_use, database);
            assert_eq!(
                run_use.taxonomy_names(database) == TaxonomyRead::Names,
                names,
                "{program} {words:?}"
            );
            assert!(run_use.reads_taxonomy_tree(), "{program} {words:?}");
            assert!(
                run_use.reads_taxonomy_files(TaxonomyRead::None),
                "{program} {words:?}"
            );
        }
    }
}

// Line WQA D35 item E1: a search at `-outfmt` 13 or 14 without a file `-out` ends
// at NCBI's XInclude error before it reads its subjects (LOSAT's engines read their headers and
// OID 0's length where NCBI makes its formatter), so `-logfile` may name their header, sequence
// and id index files; the index file that its opening reads stays refused.
#[test]
fn a_search_that_ends_at_the_xinclude_error_refuses_its_opening_alone() {
    let dir = fresh_dir("d35e1-xinclude-reads");
    write_volume_files(
        &dir,
        "n",
        &["nin", "nhr", "nsq", "nsi", "nsd", "nni", "nnd"],
    );
    let rps = ["rps", "loo", "aux", "freq"];
    write_volume_files(
        &dir,
        "p",
        &[
            "pin", "phr", "psq", "psi", "psd", "pni", "pnd", rps[0], rps[1], rps[2], rps[3],
        ],
    );
    for (program, db) in [
        ("blastn", "n"),
        ("tblastn", "n"),
        ("tblastx", "n"),
        ("blastp", "p"),
        ("blastx", "p"),
        ("psiblast", "p"),
        ("rpsblast", "p"),
        ("rpstblastn", "p"),
        ("deltablast", "p"),
    ] {
        for (extra, ends) in [
            (&["-outfmt", "13"][..], true),
            (&["-outfmt", "14", "-out", "-"], true),
            (&["-outfmt", "14", "-out", "x"], false),
            (&["-outfmt", "6"], false),
        ] {
            let words = db_words(&dir.join(db), extra);
            let what = format!("{program} {extra:?}");
            assert!(
                refused(program, &words, &dir.join(format!("{db}.{db}in"))),
                "{what}"
            );
            for ext in ["hr", "sq"] {
                let name = dir.join(format!("{db}.{db}{ext}"));
                assert_eq!(refused(program, &words, &name), !ends, "{what} {ext}");
            }
            if ends {
                for ext in ["si", "sd", "ni", "nd"] {
                    let name = dir.join(format!("{db}.{db}{ext}"));
                    assert!(!refused(program, &words, &name), "{what} {ext}");
                }
            }
            // The RPS files: opened after the XInclude check, `.freq` only looked at before it.
            let rps_search = matches!(program, "rpsblast" | "rpstblastn");
            for ext in rps {
                let name = dir.join(format!("{db}.{ext}"));
                assert_eq!(
                    refused(program, &words, &name),
                    rps_search && !ends,
                    "{what} {ext}"
                );
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D35 item E1: a search that ends at the XInclude error opens no database
// that its search opens inside it (BLASTN's `-filtering_db`, deltablast's `-rpsdb`), so `-logfile`
// may name their files; the domain database that `-show_domain_hits` opens before the formatter
// keeps its opening refused, without its RPS files and the reads of its subjects. Its opening
// looks up the OIDs of a positive taxid list (`.ptf`, `.pto`) and the taxids of each OID (`.pot`)
// for a negative list alone.
#[test]
fn a_search_that_ends_at_the_xinclude_error_refuses_no_database_of_its_search() {
    let dir = fresh_dir("d35e1-xinclude-search-dbs");
    for base in ["v", "f"] {
        write_volume_files(&dir, base, &["nin", "nhr", "nsq"]);
    }
    write_volume_files(&dir, "p", &["pin", "phr", "psq"]);
    let rps = [
        "pin", "phr", "psq", "rps", "loo", "aux", "freq", "wcounts", "obsr",
    ];
    write_volume_files(&dir, "r", &rps);
    let path = |name: &str| dir.join(name);
    let filtering = path("f");
    let filtering = filtering.to_str().unwrap();
    let rpsdb = path("r");
    let rpsdb = rpsdb.to_str().unwrap();
    for (extra, ends) in [
        (&["-outfmt", "13"][..], true),
        (&["-outfmt", "14", "-out", "-"], true),
        (&["-outfmt", "13", "-out", "x"], false),
        (&["-outfmt", "6"], false),
    ] {
        let what = format!("{extra:?}");
        let mut words = db_words(&path("v"), &["-query", "q.fa", "-filtering_db", filtering]);
        words.extend(extra.iter().map(OsString::from));
        let mut subject: Vec<OsString> = ["-query", "q.fa", "-subject", "s.fa", "-filtering_db"]
            .iter()
            .map(OsString::from)
            .collect();
        subject.push(filtering.into());
        subject.extend(extra.iter().map(OsString::from));
        assert!(refused("blastn", &words, &path("v.nin")), "{what}");
        for name in ["f.nin", "f.nhr", "f.nsq"] {
            assert_eq!(
                refused("blastn", &words, &path(name)),
                !ends,
                "{what} {name}"
            );
            assert_eq!(
                refused("blastn", &subject, &path(name)),
                !ends,
                "{what} -subject {name}"
            );
        }

        let mut words = db_words(&path("p"), &["-query", "q.fa", "-rpsdb", rpsdb]);
        words.extend(extra.iter().map(OsString::from));
        assert!(refused("deltablast", &words, &path("p.pin")), "{what}");
        for ext in rps {
            let name = path(&format!("r.{ext}"));
            assert_eq!(refused("deltablast", &words, &name), !ends, "{what} {ext}");
        }
        words.push("-show_domain_hits".into());
        assert!(
            refused("deltablast", &words, &path("r.pin")),
            "{what} shown"
        );
        for ext in &rps[1..] {
            let name = path(&format!("r.{ext}"));
            assert_eq!(
                refused("deltablast", &words, &name),
                !ends,
                "{what} shown {ext}"
            );
        }

        let g = idlist_fixtures().join("g");
        for (list, negative) in [("-taxids", false), ("-negative_taxids", true)] {
            let mut words = db_words(&g, &["-query", "q.fa", list, "9606"]);
            words.extend(extra.iter().map(OsString::from));
            let what = format!("{what} {list}");
            for ext in ["ptf", "pto"] {
                let name = idlist_fixtures().join(format!("g.{ext}"));
                assert!(refused("blastp", &words, &name), "{what} {ext}");
            }
            let name = idlist_fixtures().join("g.pot");
            assert_eq!(
                refused("blastp", &words, &name),
                !ends || negative,
                "{what}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// Line WQA D35 (WQA DECISIONS 187, R-D35r1a L1): a search widens its own taxonomy filter with
// `taxonomy4blast.sqlite3` where NCBI's database arguments make the filter: under `-db`
// (`CBlastDatabaseArgs::ExtractAlgorithmOptions`), which an imported strategy reads only when the
// command line gives `-db` or `-subject`; not `blastdb_aliastool -taxidlist`.
#[test]
fn a_search_widens_its_own_taxids_under_db_alone() {
    for (program, words, tree) in [
        ("blastp", &["-db", "d", "-taxids", "9606"][..], true),
        (
            "blastp",
            &["-db", "d", "-negative_taxidlist", "t.txt"],
            true,
        ),
        (
            "blastn",
            &["-db", "d", "-taxidlist", "t.txt", "-outfmt", "6"],
            true,
        ),
        (
            "blastp",
            &["-db", "d", "-taxids", "9606", "-no_taxid_expansion"],
            false,
        ),
        ("blastp", &["-db", "d"], false),
        (
            "blastp",
            &["-import_search_strategy", "s.asn", "-taxids", "9606"],
            false,
        ),
        (
            "blastp",
            &[
                "-import_search_strategy",
                "s.asn",
                "-db",
                "d",
                "-taxids",
                "9606",
            ],
            true,
        ),
        (
            "blastdb_aliastool",
            &["-db", "d", "-taxidlist", "t.txt", "-out", "x"],
            false,
        ),
    ] {
        let (run_use, _) = db_use(program, words);
        assert_eq!(run_use.reads_taxonomy_tree(), tree, "{program} {words:?}");
    }
}

// Row D35-ARGSTOP: a search that stops at an error of its options before it reads (S1: `blastn
// -window_masker_taxid` with a taxid list reads the excluded `-no_taxid_expansion`,
// blast_args.cpp:2492-2504, before the list, the database and the query; S3: an `-outfmt` out of
// range, blast_args.cpp:3624-3627, before every option handler) reads none of the files that its
// options name: a `-logfile` naming one is the run's log (where NCBI's error goes:
// tests/logfile_self_ref.rs). With an import, the strategy file and the queries are read before
// the stop.
#[test]
fn a_search_that_stops_at_its_options_reads_nothing_they_name() {
    let dir = fresh_dir("d35-argstop");
    let tf = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/taxfilter");
    let q = tf.join("q.fna");
    let search = |extra: &[&str]| {
        let mut words = db_words(&tf.join("tfn"), &["-query", q.to_str().unwrap()]);
        words.extend(extra.iter().map(OsString::from));
        words
    };
    let names = [
        PathBuf::from("taxonomy4blast.sqlite3"),
        PathBuf::from("taxdb.bti"),
        tf.join("tfn.00.nin"),
        tf.join("tfn.nal"),
        q.clone(),
    ];
    let stop = search(&["-taxids", "9606", "-window_masker_taxid", "562"]);
    let control = search(&["-taxids", "9606"]);
    for name in &names {
        assert!(!refused("blastn", &stop, name), "S1 {name:?}");
        assert!(refused("blastn", &control, name), "S1 control {name:?}");
    }
    let list = dir.join("nosuch.txt");
    let list_stop = search(&[
        "-taxidlist",
        list.to_str().unwrap(),
        "-window_masker_taxid",
        "562",
    ]);
    assert!(!refused("blastn", &list_stop, &list), "S1 -taxidlist");
    // The excluded flag is not read where no taxid list is: the run reads on.
    let no_list = search(&["-window_masker_taxid", "562"]);
    assert!(
        refused("blastn", &no_list, &q),
        "-window_masker_taxid alone"
    );
    // An import reads its strategy file and its queries before the database arguments.
    let strategy = dir.join("s.asn");
    std::fs::write(&strategy, b"").unwrap();
    let import = [
        &["-import_search_strategy", strategy.to_str().unwrap()][..],
        &["-taxids", "9606", "-window_masker_taxid", "562"],
    ]
    .concat();
    let import = search(&import);
    assert!(refused("blastn", &import, &strategy), "S1 import: s.asn");
    assert!(refused("blastn", &import, &q), "S1 import: the query");
    for name in &names[..4] {
        assert!(!refused("blastn", &import, name), "S1 import {name:?}");
    }
    // S3.
    let fmt = |outfmt: &str| search(&["-outfmt", outfmt]);
    for name in &names {
        assert!(!refused("blastn", &fmt("99"), name), "S3 {name:?}");
    }
    assert!(refused("blastn", &fmt("6"), &q), "S3 control");
    let _ = std::fs::remove_dir_all(&dir);
}

// Review r1 M-2 of PR #2317: with `-import_search_strategy` the formatting handler runs after the
// query and `-out` and before the database arguments (`SetOptionsForSavedStrategy`,
// blast_args.cpp:3814-3822; LOSAT's `import::handlers_before_database`): an `-outfmt` that it
// refuses (out of range, not a number; SAM where the running program is not blastn) stops each of
// the five searches that import there, the strategy file and the query read and no database.
// With `-export_search_strategy` NCBI skips the early read (the `||` of blast_args.cpp:3624-3627),
// so the error comes from the last handler, after the database arguments: no stop is modelled.
#[test]
fn an_import_stops_at_its_formatting_handler_before_the_database() {
    let manifest = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let tf = manifest.join("tests/db_search/taxfilter");
    for (program, db, query, file) in [
        ("blastn", "tfn", "q.fna", "tfn.nal"),
        ("tblastx", "tfn", "q.fna", "tfn.nal"),
        ("tblastn", "tfn", "Q.faa", "tfn.nal"),
        ("blastp", "tfp", "Q.faa", "tfp.pin"),
        ("blastx", "tfp", "q.fna", "tfp.pin"),
    ] {
        let strategy = manifest.join(format!("tests/fixtures/strategy/import/ss/{program}.db.ss"));
        let q = tf.join(query);
        let words = |outfmt: &str| -> Vec<OsString> {
            let mut words = db_words(
                &tf.join(db),
                &["-query", q.to_str().unwrap(), "-outfmt", outfmt],
            );
            words.extend([
                "-import_search_strategy".into(),
                strategy.clone().into_os_string(),
            ]);
            words
        };
        let file = tf.join(file);
        for (outfmt, stops) in [("99", true), ("abc", true), ("6", false)] {
            let words = words(outfmt);
            let what = format!("{program} -import_search_strategy -outfmt {outfmt}");
            assert_eq!(refused(program, &words, &file), !stops, "{what}");
            assert!(refused(program, &words, &strategy), "{what}: the strategy");
            assert!(refused(program, &words, &q), "{what}: the query");
        }
        assert_eq!(
            refused(program, &words("17"), &file),
            program == "blastn",
            "{program} -import_search_strategy -outfmt 17"
        );
    }
    let q = tf.join("q.fna");
    let export = db_words(
        &tf.join("tfn"),
        &[
            "-query",
            q.to_str().unwrap(),
            "-outfmt",
            "99",
            "-export_search_strategy",
            "s.asn",
        ],
    );
    assert!(refused("blastn", &export, &tf.join("tfn.nal")), "export");
}

// Review r1 L-3 of PR #2317: the early read of `-outfmt` (`ArchiveFormatRequested`,
// blast_args.cpp:3624-3627) comes before every option handler of each of the nine searches, so an
// `-outfmt` out of range stops each before it reads its query.
#[test]
fn every_search_stops_at_an_outfmt_that_its_early_read_refuses() {
    let dir = fresh_dir("d35-argstop-nine");
    write_volume_files(&dir, "n", &["nin", "nhr", "nsq"]);
    write_volume_files(
        &dir,
        "p",
        &["pin", "phr", "psq", "rps", "loo", "aux", "freq"],
    );
    let query = dir.join("q.fa");
    std::fs::write(&query, b">q\nACGT\n").unwrap();
    for (program, db) in [
        ("blastn", "n"),
        ("tblastn", "n"),
        ("tblastx", "n"),
        ("blastp", "p"),
        ("blastx", "p"),
        ("psiblast", "p"),
        ("deltablast", "p"),
        ("rpsblast", "p"),
        ("rpstblastn", "p"),
    ] {
        for (outfmt, stops) in [("99", true), ("6", false)] {
            let words = db_words(
                &dir.join(db),
                &["-query", query.to_str().unwrap(), "-outfmt", outfmt],
            );
            assert_eq!(
                refused(program, &words, &query),
                !stops,
                "{program} -outfmt {outfmt}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// PD-LOSAT-NCBI-DEFECTS #2047: a super header whose number of index volumes NCBI's text-mode read
// leaves partly unset (on Windows a Ctrl-Z, 26 index volumes) is refused before the loader looks
// for any index volume: only the super header is read; elsewhere its index volumes are.
#[test]
fn a_super_header_cut_by_the_text_read_names_no_index_volume_that_is_read() {
    let dir = fresh_dir("2047-shd-text");
    let words: Vec<u8> = [0u32, 1, 1, 26]
        .iter()
        .flat_map(|word| word.to_le_bytes())
        .collect();
    std::fs::write(dir.join("v.shd"), words).unwrap();
    std::fs::write(dir.join("v.00.idx"), b"x").unwrap();
    let volumes = [crate::utils::os_bytes::path_bytes(&dir.join("v")).into_owned()];
    let search_path = SearchPath::new(&dir, None, None);
    let shd = [LogTarget::new(dir.join("v.shd"))];
    let idx = [LogTarget::new(dir.join("v.00.idx"))];
    for text_mode in [
        files::LineEnds::Unix,
        files::LineEnds::Darwin,
        files::LineEnds::Windows,
    ] {
        assert!(matches_new_style_index(
            &shd,
            &volumes,
            &search_path,
            text_mode
        ));
        assert_eq!(
            matches_new_style_index(&idx, &volumes, &search_path, text_mode),
            text_mode != files::LineEnds::Windows,
            "{text_mode:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
