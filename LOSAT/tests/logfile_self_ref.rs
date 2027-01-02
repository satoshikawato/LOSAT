//! CLI integration tests for `-logfile` self-reference refusal (line WQA D23, Owner decision
//! `Q-D23=A` / WQA DECISIONS 49).
//!
//! Verifies that across search programs and tools, specifying `-logfile` pointing to an input
//! file read by the run (query, subject, `.ncbirc`, `-conffile`, `<program>.ini`, `-in`,
//! `-ustat`, `-in_pssm`, `-in_msa`, `-seqidlist`, `-gilist`, `-taxidlist`,
//! `-import_search_strategy`, `-mask_data`, `-entry_batch`, `-db` component, blastdbcmd's default
//! `-db`, a database that `blastdbcmd -list` or `blastdbcheck -dir` opens, or via relative path
//! / symlink / hard link / leading space / trailing slash) is refused with exit code 1 before
//! creating or modifying the file, leaving existing inputs' bytes and mtime unchanged, while
//! non-self-referencing `-logfile` runs work as before.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::SystemTime;

use crate::ncbi_windows_paths::{canonical, ncbi_paths_on_windows};

mod temp_support;
mod unix_socket_support;
use temp_support::{empty_home, SYSTEM_WIDE_REGISTRY};

const BIN: &str = env!("CARGO_BIN_EXE_losat");

const NUCL_FASTA: &[u8] = b">seq1\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG\n";
const PROT_FASTA: &[u8] = b">prot1\nMKTLLLTLVVVTIVCLDLGYTLKGSQATQVVGGVTGVTGVTGVTGVTGVTGVTGVTGVTG\n";

fn fresh_dir(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("losat-d23-self-log-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn run_in(dir: &Path, args: &[&str], extra_env: &[(&str, &str)]) -> Output {
    let mut cmd = Command::new(BIN);
    in_dir(&mut cmd, dir).args(args);
    for (k, v) in extra_env {
        cmd.env(k, v);
    }
    cmd.output().expect("failed to execute losat")
}

/// `command` (a run of LOSAT, or a program that starts it) with `dir` as its working folder and
/// its home ([`empty_home`]), and with no NCBI or BLAST variable of the test's environment.
fn in_dir<'a>(command: &'a mut Command, dir: &Path) -> &'a mut Command {
    command
        .current_dir(dir)
        .env_remove("NCBI_CONFIG_PATH")
        .env_remove("NCBI_DONT_USE_NCBIRC")
        .env_remove("NCBI_DONT_USE_LOCAL_CONFIG")
        .env_remove("BLAST_USAGE_REPORT")
        .env_remove("BLASTDB");
    empty_home(command, dir)
}

fn snapshot(path: &Path) -> (Vec<u8>, SystemTime) {
    let bytes = fs::read(path).unwrap();
    let mtime = fs::metadata(path).unwrap().modified().unwrap();
    (bytes, mtime)
}

/// The run `named`, whose log has a name to test, ended well and wrote what `other` wrote.
fn assert_same_run(named: &Output, other: &Output, label: &str) {
    let stderr = String::from_utf8_lossy(&named.stderr);
    assert_eq!(named.status.code(), Some(0), "{label}: {stderr}");
    assert_eq!(other.status.code(), Some(0), "{label}: the other log");
    assert_eq!(named.stdout, other.stdout, "{label}");
}

fn assert_refused_and_unchanged(
    out: &Output,
    watched: &[(&Path, &(Vec<u8>, SystemTime))],
    label: &str,
) {
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(
        out.status.code(),
        Some(1),
        "{label}: expected rc 1, got {:?}, stderr={stderr}",
        out.status.code()
    );
    assert!(
        stderr.contains("Error: a -logfile file") && stderr.contains("is not supported by LOSAT's"),
        "{label}: unexpected stderr: {stderr}"
    );
    for (path, (old_bytes, old_mtime)) in watched {
        let (new_bytes, new_mtime) = snapshot(path);
        assert_eq!(
            &new_bytes,
            old_bytes,
            "{label}: bytes of {} were modified",
            path.display()
        );
        assert_eq!(
            &new_mtime,
            old_mtime,
            "{label}: mtime of {} changed",
            path.display()
        );
    }
}

#[test]
fn search_programs_refuse_self_referencing_logfile() {
    let dir = fresh_dir("searches");
    fs::create_dir_all(dir.join("sub")).unwrap();
    let nucl_q = dir.join("nq.fa");
    let nucl_s = dir.join("ns.fa");
    let prot_q = dir.join("pq.fa");
    let prot_s = dir.join("ps.fa");
    let ncbirc = dir.join(SYSTEM_WIDE_REGISTRY);
    let conf = dir.join("custom.ini");
    let list = dir.join("ids.list");
    let pssm = dir.join("check.pssm");
    let msa = dir.join("align.msa");
    let strat = dir.join("strat.asn");

    fs::write(&nucl_q, NUCL_FASTA).unwrap();
    fs::write(&nucl_s, NUCL_FASTA).unwrap();
    fs::write(&prot_q, PROT_FASTA).unwrap();
    fs::write(&prot_s, PROT_FASTA).unwrap();
    fs::write(&ncbirc, b"\xef").unwrap();
    fs::write(&conf, b"[BLAST]\nBLASTDB=.\n").unwrap();
    fs::write(&list, b"12345\n").unwrap();
    fs::write(&pssm, b"placeholder pssm\n").unwrap();
    fs::write(&msa, PROT_FASTA).unwrap();
    fs::write(&strat, b"Blast4-request ::= {}\n").unwrap();

    let nq_snap = snapshot(&nucl_q);
    let ns_snap = snapshot(&nucl_s);
    let pq_snap = snapshot(&prot_q);
    let ps_snap = snapshot(&prot_s);
    let rc_snap = snapshot(&ncbirc);
    let conf_snap = snapshot(&conf);
    let list_snap = snapshot(&list);
    let pssm_snap = snapshot(&pssm);
    let msa_snap = snapshot(&msa);
    let strat_snap = snapshot(&strat);

    // Every search program with -query == -logfile (and -subject == -logfile where supported).
    let query_subject_cases: &[(
        &str,
        &str,
        &str,
        &Path,
        &(Vec<u8>, SystemTime),
        &Path,
        &(Vec<u8>, SystemTime),
    )] = &[
        (
            "blastn", "nq.fa", "ns.fa", &nucl_q, &nq_snap, &nucl_s, &ns_snap,
        ),
        (
            "blastp", "pq.fa", "ps.fa", &prot_q, &pq_snap, &prot_s, &ps_snap,
        ),
        (
            "blastx", "nq.fa", "ps.fa", &nucl_q, &nq_snap, &prot_s, &ps_snap,
        ),
        (
            "tblastn", "pq.fa", "ns.fa", &prot_q, &pq_snap, &nucl_s, &ns_snap,
        ),
        (
            "tblastx", "nq.fa", "ns.fa", &nucl_q, &nq_snap, &nucl_s, &ns_snap,
        ),
        (
            "psiblast", "pq.fa", "ps.fa", &prot_q, &pq_snap, &prot_s, &ps_snap,
        ),
    ];

    for &(prog, q, s, q_path, q_snap, s_path, s_snap) in query_subject_cases {
        let out_q = run_in(
            &dir,
            &[prog, "-query", q, "-subject", s, "-logfile", q],
            &[],
        );
        assert_refused_and_unchanged(
            &out_q,
            &[(q_path, q_snap), (s_path, s_snap)],
            &format!("{prog} -logfile query"),
        );

        let out_s = run_in(
            &dir,
            &[prog, "-query", q, "-subject", s, "-logfile", s],
            &[],
        );
        assert_refused_and_unchanged(
            &out_s,
            &[(q_path, q_snap), (s_path, s_snap)],
            &format!("{prog} -logfile subject"),
        );

        let out_rc = run_in(
            &dir,
            &[
                prog,
                "-query",
                q,
                "-subject",
                s,
                "-logfile",
                SYSTEM_WIDE_REGISTRY,
            ],
            &[],
        );
        assert_refused_and_unchanged(
            &out_rc,
            &[(&ncbirc, &rc_snap)],
            &format!("{prog} -logfile ncbirc"),
        );
    }

    // rpsblast and rpstblastn (-query == -logfile, -import_search_strategy == -logfile).
    for &(prog, q, q_path, q_snap) in &[
        ("rpsblast", "pq.fa", &prot_q, &pq_snap),
        ("rpstblastn", "nq.fa", &nucl_q, &nq_snap),
    ] {
        let out = run_in(
            &dir,
            &[prog, "-query", q, "-db", "no_db", "-logfile", q],
            &[],
        );
        assert_refused_and_unchanged(&out, &[(q_path, q_snap)], &format!("{prog} -logfile query"));

        let out_st = run_in(
            &dir,
            &[
                prog,
                "-import_search_strategy",
                "strat.asn",
                "-logfile",
                "strat.asn",
            ],
            &[],
        );
        assert_refused_and_unchanged(
            &out_st,
            &[(&strat, &strat_snap)],
            &format!("{prog} -logfile strat"),
        );
    }

    // Extra search inputs: -conffile, -gilist, -seqidlist, -taxidlist, -in_pssm, -in_msa,
    // -import_search_strategy, plus value-skipping (`-export_search_strategy -query -query nq.fa`).
    let out_conf = run_in(
        &dir,
        &[
            "blastn",
            "-query",
            "nq.fa",
            "-subject",
            "ns.fa",
            "-conffile",
            "custom.ini",
            "-logfile",
            "custom.ini",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out_conf, &[(&conf, &conf_snap)], "blastn -conffile self");

    for flag in ["-gilist", "-seqidlist", "-taxidlist"] {
        let out = run_in(
            &dir,
            &[
                "blastn", "-query", "nq.fa", "-db", "no_db", flag, "ids.list", "-logfile",
                "ids.list",
            ],
            &[],
        );
        assert_refused_and_unchanged(&out, &[(&list, &list_snap)], &format!("blastn {flag} self"));
    }

    let out_pssm = run_in(
        &dir,
        &[
            "psiblast",
            "-in_pssm",
            "check.pssm",
            "-subject",
            "ps.fa",
            "-logfile",
            "check.pssm",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out_pssm, &[(&pssm, &pssm_snap)], "psiblast -in_pssm self");

    let out_msa = run_in(
        &dir,
        &[
            "psiblast",
            "-in_msa",
            "align.msa",
            "-subject",
            "ps.fa",
            "-logfile",
            "align.msa",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out_msa, &[(&msa, &msa_snap)], "psiblast -in_msa self");

    let out_strat = run_in(
        &dir,
        &[
            "blastn",
            "-import_search_strategy",
            "strat.asn",
            "-logfile",
            "strat.asn",
        ],
        &[],
    );
    assert_refused_and_unchanged(
        &out_strat,
        &[(&strat, &strat_snap)],
        "blastn -import_search_strategy self",
    );

    // Option value equal to "-query" must be skipped so real "-query nq.fa" is still detected.
    let out_skip = run_in(
        &dir,
        &[
            "tblastx",
            "-export_search_strategy",
            "-query",
            "-query",
            "nq.fa",
            "-subject",
            "ns.fa",
            "-logfile",
            "nq.fa",
        ],
        &[],
    );
    assert_refused_and_unchanged(
        &out_skip,
        &[(&nucl_q, &nq_snap)],
        "tblastx value=-query self",
    );

    // Path spellings: relative ./, sub/../, leading space, trailing slash, =form, absolute path.
    let abs_q = nucl_q.to_string_lossy().into_owned();
    let eq_q = "-logfile=nq.fa";
    for (label, log_args) in [
        ("dot-slash", vec!["-logfile", "./nq.fa"]),
        ("dot-dot", vec!["-logfile", "sub/../nq.fa"]),
        ("leading-space", vec!["-logfile", " nq.fa"]),
        ("trailing-slash", vec!["-logfile", "nq.fa/"]),
        ("equals-form", vec![eq_q]),
        ("absolute", vec!["-logfile", abs_q.as_str()]),
    ] {
        let mut argv = vec!["tblastx", "-query", "nq.fa", "-subject", "ns.fa"];
        argv.extend(log_args);
        let out = run_in(&dir, &argv, &[]);
        assert_refused_and_unchanged(&out, &[(&nucl_q, &nq_snap)], label);
    }

    // Missing input file equal to -logfile must be refused and NOT created.
    let missing = dir.join("not_here.fa");
    let out_missing = run_in(
        &dir,
        &[
            "blastn",
            "-query",
            "not_here.fa",
            "-subject",
            "ns.fa",
            "-logfile",
            "not_here.fa",
        ],
        &[],
    );
    assert_eq!(out_missing.status.code(), Some(1));
    assert!(
        !missing.exists(),
        "missing input file must not be created by -logfile"
    );

    // Non-self-referencing -logfile works normally (and still does not touch inputs).
    let ok_log = dir.join("normal.log");
    let out_ok = run_in(
        &dir,
        &[
            "blastn",
            "-query",
            "nq.fa",
            "-subject",
            "ns.fa",
            "-outfmt",
            "6",
            "-logfile",
            "normal.log",
        ],
        &[("NCBI_DONT_USE_NCBIRC", "1")],
    );
    assert_eq!(
        out_ok.status.code(),
        Some(0),
        "normal -logfile failed: {}",
        String::from_utf8_lossy(&out_ok.stderr)
    );
    assert!(ok_log.exists(), "normal -logfile should be created");

    // `-version` does not read command-line input files (`-query`), so `-logfile nq.fa` is not
    // refused by argv input collection (still succeeds with rc 0).
    let version_q = dir.join("ver_q.fa");
    fs::write(&version_q, NUCL_FASTA).unwrap();
    let out_ver = run_in(
        &dir,
        &[
            "blastn", "-version", "-query", "ver_q.fa", "-logfile", "ver_q.fa",
        ],
        &[("NCBI_DONT_USE_NCBIRC", "1")],
    );
    assert_eq!(
        out_ver.status.code(),
        Some(0),
        "blastn -version -query ver_q.fa -logfile ver_q.fa failed: {}",
        String::from_utf8_lossy(&out_ver.stderr)
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn tools_refuse_self_referencing_logfile() {
    let dir = fresh_dir("tools");
    let fa = dir.join("in.fa");
    let counts = dir.join("u.counts");
    let batch = dir.join("batch.txt");
    let taxmap = dir.join("tax.map");
    let mask = dir.join("mask.asnb");
    let asn = dir.join("in.asn");

    fs::write(&fa, NUCL_FASTA).unwrap();
    fs::write(&counts, b"not counts\n").unwrap();
    fs::write(&batch, b"seq1\n").unwrap();
    fs::write(&taxmap, b"seq1 9606\n").unwrap();
    fs::write(&mask, b"mask\n").unwrap();
    fs::write(&asn, b"Blast4-archive ::= {}\n").unwrap();

    let fa_snap = snapshot(&fa);
    let counts_snap = snapshot(&counts);
    let batch_snap = snapshot(&batch);
    let taxmap_snap = snapshot(&taxmap);
    let mask_snap = snapshot(&mask);
    let asn_snap = snapshot(&asn);

    // makeblastdb: -in, -taxid_map, -mask_data, and leading-space raw vs normalized.
    for (label, argv, (path, snap)) in [
        (
            "makeblastdb -in",
            vec![
                "makeblastdb",
                "-in",
                "in.fa",
                "-dbtype",
                "nucl",
                "-out",
                "db",
                "-logfile",
                "in.fa",
            ],
            (&fa, &fa_snap),
        ),
        (
            "makeblastdb leading-space -logfile",
            vec![
                "makeblastdb",
                "-in",
                "in.fa",
                "-dbtype",
                "nucl",
                "-out",
                "db",
                "-logfile",
                " in.fa",
            ],
            (&fa, &fa_snap),
        ),
        (
            "makeblastdb -taxid_map",
            vec![
                "makeblastdb",
                "-in",
                "in.fa",
                "-dbtype",
                "nucl",
                "-parse_seqids",
                "-taxid_map",
                "tax.map",
                "-out",
                "db",
                "-logfile",
                "tax.map",
            ],
            (&taxmap, &taxmap_snap),
        ),
        (
            "makeblastdb -mask_data",
            vec![
                "makeblastdb",
                "-in",
                "in.fa",
                "-dbtype",
                "nucl",
                "-mask_data",
                "mask.asnb",
                "-out",
                "db",
                "-logfile",
                "mask.asnb",
            ],
            (&mask, &mask_snap),
        ),
    ] {
        let out = run_in(&dir, &argv, &[]);
        assert_refused_and_unchanged(&out, &[(path.as_path(), snap)], label);
    }

    // Build a real small DB so we can test blastdbcmd -db component and -entry_batch.
    let build = run_in(
        &dir,
        &[
            "makeblastdb",
            "-in",
            "in.fa",
            "-dbtype",
            "nucl",
            "-out",
            "mydb",
            "-logfile",
            "mk.log",
        ],
        &[],
    );
    assert_eq!(build.status.code(), Some(0));
    let nhr = dir.join("mydb.nhr");
    let nhr_snap = snapshot(&nhr);

    let out_db_comp = run_in(
        &dir,
        &[
            "blastn", "-query", "in.fa", "-db", "mydb", "-logfile", "mydb.nhr",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out_db_comp, &[(&nhr, &nhr_snap)], "blastn -db component");

    // Masked nucleotide DB: `-db_soft_mask 11 -logfile masked_db.naa` must refuse before modifying
    // the mask column index `.naa`, while a distinct logfile succeeds.
    let dust_asnb = run_in(
        &dir,
        &[
            "dustmasker",
            "-in",
            "in.fa",
            "-outfmt",
            "maskinfo_asn1_bin",
            "-out",
            "dust.asnb",
        ],
        &[],
    );
    assert_eq!(dust_asnb.status.code(), Some(0));
    let build_masked = run_in(
        &dir,
        &[
            "makeblastdb",
            "-in",
            "in.fa",
            "-dbtype",
            "nucl",
            "-mask_data",
            "dust.asnb",
            "-out",
            "masked_db",
            "-logfile",
            "mk_masked.log",
        ],
        &[],
    );
    assert_eq!(build_masked.status.code(), Some(0));
    let naa = dir.join("masked_db.naa");
    let naa_snap = snapshot(&naa);
    let out_db_mask = run_in(
        &dir,
        &[
            "blastn",
            "-query",
            "in.fa",
            "-db",
            "masked_db",
            "-db_soft_mask",
            "11",
            "-logfile",
            "masked_db.naa",
        ],
        &[],
    );
    assert_refused_and_unchanged(
        &out_db_mask,
        &[(&naa, &naa_snap)],
        "blastn -db_soft_mask .naa",
    );
    let out_db_mask_ok = run_in(
        &dir,
        &[
            "blastn",
            "-query",
            "in.fa",
            "-db",
            "masked_db",
            "-db_soft_mask",
            "11",
            "-outfmt",
            "6",
            "-logfile",
            "masked_ok.log",
        ],
        &[],
    );
    assert_eq!(
        out_db_mask_ok.status.code(),
        Some(0),
        "blastn -db_soft_mask with distinct logfile failed: {}",
        String::from_utf8_lossy(&out_db_mask_ok.stderr)
    );

    // Alias pointing to `mydb` via DBLIST: both target volume (`mydb.nhr`) and alias file itself
    // (`myalias.nal`) must be refused, including when resolved through `BLASTDB`.
    let alias_nal = dir.join("myalias.nal");
    fs::write(&alias_nal, b"TITLE my alias\nDBLIST mydb\n").unwrap();
    let alias_snap = snapshot(&alias_nal);

    let out_alias_vol = run_in(
        &dir,
        &[
            "blastn", "-query", "in.fa", "-db", "myalias", "-logfile", "mydb.nhr",
        ],
        &[],
    );
    assert_refused_and_unchanged(
        &out_alias_vol,
        &[(&nhr, &nhr_snap), (&alias_nal, &alias_snap)],
        "blastn -db alias -> volume component",
    );

    let out_alias_self = run_in(
        &dir,
        &[
            "blastn",
            "-query",
            "in.fa",
            "-db",
            "myalias",
            "-logfile",
            "myalias.nal",
        ],
        &[],
    );
    assert_refused_and_unchanged(
        &out_alias_self,
        &[(&alias_nal, &alias_snap)],
        "blastn -db alias self",
    );

    let caller_dir = dir.join("caller");
    fs::create_dir_all(&caller_dir).unwrap();
    let out_blastdb_env = run_in(
        &caller_dir,
        &[
            "blastn",
            "-query",
            &fa.to_string_lossy(),
            "-db",
            "myalias",
            "-logfile",
            &nhr.to_string_lossy(),
        ],
        &[("BLASTDB", &dir.to_string_lossy())],
    );
    assert_refused_and_unchanged(
        &out_blastdb_env,
        &[(&nhr, &nhr_snap)],
        "blastn -db alias via BLASTDB",
    );

    let out_bdc_batch = run_in(
        &dir,
        &[
            "blastdbcmd",
            "-db",
            "mydb",
            "-entry_batch",
            "batch.txt",
            "-logfile",
            "batch.txt",
        ],
        &[],
    );
    assert_refused_and_unchanged(
        &out_bdc_batch,
        &[(&batch, &batch_snap)],
        "blastdbcmd -entry_batch",
    );

    // `blastdbcmd -info` opens the volume's index file (and a version 5 volume's LMDB file), not
    // its headers (traced, as NCBI): the headers are the run's log
    // (`database_files_that_the_run_cannot_open_are_the_log`).
    let nin = dir.join("mydb.nin");
    let nin_snap = snapshot(&nin);
    let out_bdc_db = run_in(
        &dir,
        &["blastdbcmd", "-db", "mydb", "-info", "-logfile", "mydb.nin"],
        &[],
    );
    assert_refused_and_unchanged(
        &out_bdc_db,
        &[(&nin, &nin_snap)],
        "blastdbcmd -db component",
    );

    // windowmasker: -in and -ustat.
    let out_wm_in = run_in(
        &dir,
        &[
            "windowmasker",
            "-mk_counts",
            "-in",
            "in.fa",
            "-out",
            "out.counts",
            "-logfile",
            "in.fa",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out_wm_in, &[(&fa, &fa_snap)], "windowmasker -in");

    let out_wm_ustat = run_in(
        &dir,
        &[
            "windowmasker",
            "-ustat",
            "u.counts",
            "-in",
            "in.fa",
            "-logfile",
            "u.counts",
        ],
        &[],
    );
    assert_refused_and_unchanged(
        &out_wm_ustat,
        &[(&counts, &counts_snap)],
        "windowmasker -ustat",
    );

    // dustmasker, segmasker, convert2blastmask, makembindex, rpsbproc.
    for (label, argv, watched) in [
        (
            "dustmasker -in",
            vec!["dustmasker", "-in", "in.fa", "-logfile", "in.fa"],
            (&fa, &fa_snap),
        ),
        (
            "segmasker -in",
            vec!["segmasker", "-in", "in.fa", "-logfile", "in.fa"],
            (&fa, &fa_snap),
        ),
        (
            "convert2blastmask -in",
            vec![
                "convert2blastmask",
                "-in",
                "in.fa",
                "-masking_algorithm",
                "dust",
                "-masking_options",
                "default",
                "-logfile",
                "in.fa",
            ],
            (&fa, &fa_snap),
        ),
        (
            "makembindex -input",
            vec![
                "makembindex",
                "-iformat",
                "fasta",
                "-input",
                "in.fa",
                "-logfile",
                "in.fa",
            ],
            (&fa, &fa_snap),
        ),
        (
            "rpsbproc -i",
            vec!["rpsbproc", "-i", "in.asn", "-logfile", "in.asn"],
            (&asn, &asn_snap),
        ),
    ] {
        let out = run_in(&dir, &argv, &[]);
        assert_refused_and_unchanged(&out, &[(watched.0.as_path(), watched.1)], label);
    }

    // Normal non-self-referencing -logfile for dustmasker works normally.
    let out_dust_ok = run_in(
        &dir,
        &["dustmasker", "-in", "in.fa", "-logfile", "dust.log"],
        &[],
    );
    assert_eq!(out_dust_ok.status.code(), Some(0));
    assert!(dir.join("dust.log").exists());

    let _ = fs::remove_dir_all(&dir);
}

// Line WQA D26 round 1: a name that the run cannot open is the run's log, as NCBI writes it. The
// mask column of a masked database is read with `-db_soft_mask` only, the id-lookup files with an
// id list or a taxonomy option, an id index only where the volume has both files of its pair (line
// WQA D41: the lookups of the ids that the database holds; no search looks an id of a hit up,
// `rpstblastn` those of the profiles that it leaves out), the RPS files by `rpsblast` and
// `rpstblastn`: a plain `blastn` or `blastp` search of a database made without `-parse_seqids` may
// name them as its `-logfile` (the refusals with the option are the tests above).
#[test]
fn database_files_that_the_run_cannot_open_are_the_log() {
    let dir = fresh_dir("d26-unopened");
    fs::write(dir.join("in.fa"), NUCL_FASTA).unwrap();
    fs::write(dir.join("prot.fa"), PROT_FASTA).unwrap();
    let ok = |args: &[&str], label: &str| {
        let out = run_in(&dir, args, &[]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(0), "{label}: {stderr}");
        assert!(!stderr.contains("-logfile file"), "{label}: {stderr}");
    };
    ok(
        &[
            "makeblastdb",
            "-in",
            "in.fa",
            "-dbtype",
            "nucl",
            "-out",
            "nd",
            "-logfile",
            "nd.mk",
        ],
        "makeblastdb nucl",
    );
    ok(
        &[
            "makeblastdb",
            "-in",
            "prot.fa",
            "-dbtype",
            "prot",
            "-out",
            "pd",
            "-logfile",
            "pd.mk",
        ],
        "makeblastdb prot",
    );
    // Databases with GI indexes (`-parse_seqids` of GI ids writes `.nni`/`.nnd`, `.pni`/`.pnd`).
    fs::write(
        dir.join("gi.fa"),
        b">gi|1234|gb|AB000001.1| seq1\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG\n",
    )
    .unwrap();
    fs::write(
        dir.join("gp.fa"),
        b">gi|5678|gb|AAA00001.1| prot1\nMKTLLLTLVVVTIVCLDLGYTLKGSQATQVVGGVTGVTGVTGVTGVTGVTGVTGVTGVTG\n",
    )
    .unwrap();
    for (input, dbtype, db) in [("gi.fa", "nucl", "gd"), ("gp.fa", "prot", "gp")] {
        let log = format!("{db}.mk");
        ok(
            &[
                "makeblastdb",
                "-in",
                input,
                "-dbtype",
                dbtype,
                "-parse_seqids",
                "-out",
                db,
                "-logfile",
                log.as_str(),
            ],
            &format!("makeblastdb {dbtype} -parse_seqids"),
        );
    }
    for name in ["gd.nni", "gd.nnd", "gp.pni", "gp.pnd"] {
        assert!(dir.join(name).is_file(), "makeblastdb wrote {name}");
    }
    // Not opened by this search: the mask column, the GI of each OID and the GI index, also of a
    // database that has one (`gd`: a hit is written from its own record), the IPG index, the LMDB
    // lookup files without id/taxid options, the metadata.
    for (db, name) in [
        ("nd", "nd.naa"),
        ("nd", "nd.nog"),
        ("nd", "nd.nnd"),
        ("nd", "nd.npd"),
        ("nd", "nd.nos"),
        ("nd", "nd.nto"),
        ("gd", "gd.nnd"),
    ] {
        ok(
            &[
                "blastn", "-query", "in.fa", "-db", db, "-outfmt", "6", "-logfile", name,
            ],
            name,
        );
    }
    // The searches write each hit with its own record and look no id up, so the GI index of a
    // database that has one is the run's log too: the report is the one without `-logfile`, and the
    // index's bytes stay, with the run's message behind them in tblastx as in a log of its own (the
    // messages of a tblastn run go to standard error, with `-logfile` too).
    ok(
        &[
            "psiblast", "-query", "prot.fa", "-db", "gp", "-outfmt", "6", "-logfile", "gp.pnd",
        ],
        "gp.pnd",
    );
    fs::write(dir.join("gd.faa"), b">p1\nMRTXLASXLASXLASXLASX\n").unwrap();
    for (program, query) in [("tblastn", "gd.faa"), ("tblastx", "in.fa")] {
        let run = |log: Option<&str>| {
            let mut args = vec![program, "-query", query, "-db", "gd", "-outfmt", "6"];
            args.extend(["-evalue", "1000", "-seg", "no", "-window_size", "0"]);
            // For the message "Examining 5 or more matches is recommended".
            args.extend(["-max_target_seqs", "1"]);
            args.extend(log.iter().flat_map(|log| ["-logfile", *log]));
            let out = run_in(&dir, &args, &[]);
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(0), "{program} {log:?}: {stderr}");
            let logged = program == "tblastx" && log.is_some();
            assert_eq!(out.stderr.is_empty(), logged, "{program} {log:?}: {stderr}");
            out.stdout
        };
        let plain = run(None);
        let rows = String::from_utf8_lossy(&plain);
        assert!(rows.contains("AB000001.1"), "{program}: {rows}");
        let own_log = format!("{program}.log");
        assert!(run(Some(&own_log)) == plain, "{program} -logfile {own_log}");
        let message = fs::read(dir.join(&own_log)).unwrap();
        assert_eq!(message.is_empty(), program == "tblastn", "{program}");
        let before = fs::read(dir.join("gd.nnd")).unwrap();
        assert!(run(Some("gd.nnd")) == plain, "{program} -logfile gd.nnd");
        let after = fs::read(dir.join("gd.nnd")).unwrap();
        assert!(after == [before, message].concat(), "{program}: gd.nnd");
    }
    // The RPS files belong to the RPS searches; the IPG index needs `-ipglist`; pd has no GI index.
    for name in ["pd.rps", "pd.loo", "pd.aux", "pd.freq", "pd.ppd", "pd.pnd"] {
        ok(
            &[
                "blastp", "-query", "prot.fa", "-db", "pd", "-outfmt", "6", "-logfile", name,
            ],
            name,
        );
    }
    // The files that the same searches do open stay refused, and for `blastdbcheck` the GI index of
    // a database that has one (line WQA D41: the lookups of the ids that the database holds open the id indexes
    // whose two files the volume has; for a `-logfile` that names a file of a pair, by what the
    // headers hold, DECISIONS 163).
    for (args, name) in [
        (
            [
                "blastn", "-query", "in.fa", "-db", "nd", "-logfile", "nd.nsq",
            ],
            "nd.nsq",
        ),
        (
            [
                "blastp", "-query", "prot.fa", "-db", "pd", "-logfile", "pd.phr",
            ],
            "pd.phr",
        ),
        (
            [
                "blastdbcheck",
                "-db",
                "gd",
                "-dbtype",
                "nucl",
                "-logfile",
                "gd.nnd",
            ],
            "gd.nnd",
        ),
    ] {
        let target = dir.join(name);
        let before = target.exists().then(|| fs::read(&target).unwrap());
        let out = run_in(&dir, &args, &[]);
        assert_eq!(out.status.code(), Some(1), "{name}");
        assert_eq!(
            target.exists().then(|| fs::read(&target).unwrap()),
            before,
            "{name}"
        );
    }
    // `blastdbcmd -info` opens no headers (traced, as NCBI); last, for the log lands in nd.nhr.
    ok(
        &["blastdbcmd", "-db", "nd", "-info", "-logfile", "nd.nhr"],
        "blastdbcmd -info nd.nhr",
    );
    let _ = fs::remove_dir_all(&dir);
}

// Line WQA D35 (WQA DECISIONS 62): the taxonomy files that a run looks for along its search path
// (the working directory first, then `BLASTDB`) are files it reads, as the native open trace shows
// them: `taxdb.bti` up to the first found, for every search that loads the subjects of a database
// (the next test has those that load none) and for a `-subject` search whose report looks every
// taxid up, and the `taxdb.btd` beside it where the run looks names up (a database's subjects, the
// organism report; not the plural names of `-subject`'s subjects, which carry no taxid: WQA
// DECISIONS 190); `taxonomy4blast.sqlite3`
// likewise for a taxonomy filter that is widened. A `-logfile` of such a
// name would be found by the run in place of the user's file (the names of outfmt 18 lost), so it
// is refused, before the file is made; a name that the run does not look at is the run's log.
#[test]
fn taxonomy_files_that_the_run_looks_for_are_refused() {
    let dir = fresh_dir("d35-taxonomy");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let folder = dir.join("protdb");
    fs::create_dir_all(&folder).unwrap();
    for entry in fs::read_dir(tests.join("db_search/taxfilter")).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_string();
        if name.starts_with("tfp.") || name == "taxonomy4blast.sqlite3" {
            fs::copy(&path, folder.join(&name)).unwrap();
        }
    }
    for name in ["taxdb.bti", "taxdb.btd"] {
        fs::copy(tests.join("seqdb/taxdb/good").join(name), folder.join(name)).unwrap();
    }
    fs::copy(tests.join("db_search/taxfilter/q.faa"), dir.join("q.faa")).unwrap();
    let blastdb = [("BLASTDB", "protdb")];
    let search = |extra: &[&str], log: &str| -> Vec<String> {
        let mut args: Vec<String> = ["blastp", "-query", "q.faa", "-num_threads", "1"]
            .iter()
            .map(|word| word.to_string())
            .collect();
        args.extend(extra.iter().map(|word| word.to_string()));
        args.extend(["-logfile".to_string(), log.to_string()]);
        args
    };
    let refused = |args: &[String], made: &str, label: &str| {
        let words: Vec<&str> = args.iter().map(String::as_str).collect();
        let out = run_in(&dir, &words, &blastdb);
        assert_refused_and_unchanged(&out, &[], label);
        assert!(!dir.join(made).exists(), "{label}: {made} was made");
    };
    let runs = |args: &[String], made: &str, label: &str| -> Vec<u8> {
        let words: Vec<&str> = args.iter().map(String::as_str).collect();
        let out = run_in(&dir, &words, &blastdb);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(0), "{label}: {stderr}");
        let _ = fs::remove_file(dir.join(made));
        out.stdout
    };
    let db = ["-db", "protdb/tfp"];
    // A search of a database whose report loads the subjects looks for `taxdb.bti` in the working
    // directory first.
    for fmt in ["0", "6", "7", "6 qseqid evalue", "18", "6 std sscinames"] {
        let args = search(&[&db[..], &["-outfmt", fmt]].concat(), "taxdb.bti");
        refused(&args, "taxdb.bti", &format!("-db outfmt {fmt}: taxdb.bti"));
    }
    // The data file beside the index found in `BLASTDB`, and the user's own files there.
    for name in ["protdb/taxdb.btd", "protdb/taxdb.bti"] {
        let before = snapshot(&dir.join(name));
        let args = search(&[&db[..], &["-outfmt", "6"]].concat(), name);
        let words: Vec<&str> = args.iter().map(String::as_str).collect();
        let out = run_in(&dir, &words, &blastdb);
        assert_refused_and_unchanged(&out, &[(&dir.join(name), &before)], name);
    }
    // `taxdb.btd` in the working directory is not looked at (the index is found in `BLASTDB`).
    runs(
        &search(&[&db[..], &["-outfmt", "6"]].concat(), "taxdb.btd"),
        "taxdb.btd",
        "-db taxdb.btd",
    );
    // A widened taxonomy filter looks for `taxonomy4blast.sqlite3` the same way.
    let taxids = [&db[..], &["-outfmt", "6", "-taxids", "9606"]].concat();
    refused(
        &search(&taxids, "taxonomy4blast.sqlite3"),
        "taxonomy4blast.sqlite3",
        "-taxids: taxonomy4blast.sqlite3",
    );
    let kept = [&taxids[..], &["-no_taxid_expansion"]].concat();
    runs(
        &search(&kept, "taxonomy4blast.sqlite3"),
        "taxonomy4blast.sqlite3",
        "-no_taxid_expansion: taxonomy4blast.sqlite3",
    );
    runs(
        &search(
            &[&db[..], &["-outfmt", "6"]].concat(),
            "taxonomy4blast.sqlite3",
        ),
        "taxonomy4blast.sqlite3",
        "no taxonomy filter: taxonomy4blast.sqlite3",
    );
    // A `-subject` search looks for `taxdb.bti` only for a report that looks every taxid up; the
    // others run with that log and write the bytes they write with another.
    let subject = ["-subject", "q.faa"];
    for fmt in ["18", "6 std sscinames"] {
        let args = search(&[&subject[..], &["-outfmt", fmt]].concat(), "taxdb.bti");
        refused(
            &args,
            "taxdb.bti",
            &format!("-subject outfmt {fmt}: taxdb.bti"),
        );
    }
    for fmt in ["6", "0", "6 std ssciname staxids"] {
        let format = [&subject[..], &["-outfmt", fmt]].concat();
        let with_bti = runs(&search(&format, "taxdb.bti"), "taxdb.bti", fmt);
        let with_log = runs(&search(&format, "run.log"), "run.log", fmt);
        assert_eq!(with_bti, with_log, "-subject outfmt {fmt}");
    }
    // The data file beside the index found: the organism report opens it for the names; the
    // plural names look for the index alone, so there it is the run's log (last: the run writes
    // it over the user's file).
    let btd = "protdb/taxdb.btd";
    let before = snapshot(&dir.join(btd));
    let organism = search(&[&subject[..], &["-outfmt", "18"]].concat(), btd);
    let words: Vec<&str> = organism.iter().map(String::as_str).collect();
    let out = run_in(&dir, &words, &blastdb);
    assert_refused_and_unchanged(
        &out,
        &[(&dir.join(btd), &before)],
        "-subject outfmt 18: btd",
    );
    let plural = [&subject[..], &["-outfmt", "6 std sscinames"]].concat();
    let with_log = runs(&search(&plural, "run.log"), "run.log", "sscinames");
    let with_btd = runs(&search(&plural, btd), btd, "-subject sscinames: btd");
    assert_eq!(
        with_btd, with_log,
        "-subject outfmt 6 std sscinames, -logfile {btd}"
    );
    let _ = fs::remove_dir_all(&dir);
}

// Line WQA D35, item E2: a `-db` search at `-outfmt` 8, 9, 11 and 12 loads no subject, so it looks
// for no taxonomy name database and a log of its name is the run's log, unless the batches'
// prefetch (`PRE_FETCH_SEQS_LIMIT` of `INT_MAX`; not before blastp's archive) or psiblast's PSSM
// loads the subjects. NCBI BLAST+ 2.17.0's open traces: `bp-8`, `bp-9`, `bp-11`, `bp-12`,
// `psi-11-it1` (no look-up); `bp-8-max`, `psi-11-it2` (a look-up); `bp-11-max` (none).
#[test]
fn a_log_named_as_the_taxonomy_names_is_written_where_the_search_loads_no_subject() {
    let dir = fresh_dir("d35e2-no-subject");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let folder = dir.join("protdb");
    fs::create_dir_all(&folder).unwrap();
    for entry in fs::read_dir(tests.join("db_search/taxfilter")).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_string();
        if name.starts_with("tfp.") {
            fs::copy(&path, folder.join(&name)).unwrap();
        }
    }
    for name in ["taxdb.bti", "taxdb.btd"] {
        fs::copy(tests.join("seqdb/taxdb/good").join(name), folder.join(name)).unwrap();
    }
    fs::copy(tests.join("db_search/taxfilter/q.faa"), dir.join("q.faa")).unwrap();
    const PREFETCHED: Option<&str> = Some("2147483647");
    for (program, fmt, extra, limit, looks_up) in [
        ("blastp", "8", &[] as &[&str], None, false),
        ("blastp", "9", &[], None, false),
        ("blastp", "11", &[], None, false),
        ("blastp", "12", &[], None, false),
        ("psiblast", "11", &[], None, false),
        ("blastp", "11", &[], PREFETCHED, false),
        ("blastp", "8", &[], PREFETCHED, true),
        ("psiblast", "11", &["-num_iterations", "2"], None, true),
    ] {
        let label = format!("{program} -outfmt {fmt} {extra:?} {limit:?}");
        let mut env = vec![("BLASTDB", "protdb")];
        env.extend(limit.map(|limit| ("PRE_FETCH_SEQS_LIMIT", limit)));
        let run = |log: &str| {
            let search = [program, "-query", "q.faa", "-db", "protdb/tfp"];
            let words = [&search[..], &["-outfmt", fmt], extra, &["-logfile", log]].concat();
            run_in(&dir, &words, &env)
        };
        let named = run("taxdb.bti");
        if looks_up {
            assert_refused_and_unchanged(&named, &[], &label);
            assert!(!dir.join("taxdb.bti").exists(), "{label}: made");
            continue;
        }
        assert_same_run(&named, &run("run.log"), &label);
        fs::remove_file(dir.join("taxdb.bti")).unwrap();
    }
    let _ = fs::remove_dir_all(&dir);
}

// Line WQA D35, item E2: BLASTN's repeat search of `-filtering_db` looks no name up, so a
// `-subject` search with it runs with a log named `taxdb.bti` (NCBI BLAST+ 2.17.0's open trace of
// `-subject ... -filtering_db ... -outfmt 6` touches no taxonomy file).
#[test]
fn a_log_named_as_the_taxonomy_names_is_written_by_a_repeat_filtered_subject_search() {
    let dir = fresh_dir("d35e2-filtering-db");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let repeats = tests.join("x16_ntaxid");
    fs::copy(tests.join("x16_ntaxid_qwarn.fna"), dir.join("q.fna")).unwrap();
    let run = |log: &str| {
        let mut words = vec!["blastn", "-query", "q.fna", "-subject", "q.fna"];
        words.extend(["-filtering_db", repeats.to_str().unwrap(), "-outfmt", "6"]);
        words.extend(["-logfile", log]);
        run_in(&dir, &words, &[])
    };
    assert_same_run(&run("taxdb.bti"), &run("run.log"), "-filtering_db");
    let _ = fs::remove_dir_all(&dir);
}

// Line WQA D35 on D26's databases (WQA DECISIONS 62, 63): the taxonomy name database is looked
// for where reading a database looks its subjects up, as the native open trace shows it: the
// database of an imported strategy (a strategy of `-subject` records only with a report that
// looks every taxid up), blast_formatter's database objects in the reports that it writes (not in
// the formats 8, 9, 11 and 12) and its `-subject` objects with the plural names, deltablast's
// `-db` but not its domain database (`-rpsdb`) without `-show_domain_hits`.
#[test]
fn taxonomy_name_database_follows_the_databases_whose_subjects_are_reported() {
    let dir = fresh_dir("d35-taxonomy-reported");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let folder = dir.join("protdb");
    fs::create_dir_all(&folder).unwrap();
    let copy_from = |from: &Path, keep: &dyn Fn(&str) -> bool| {
        for entry in fs::read_dir(from).unwrap() {
            let path = entry.unwrap().path();
            let name = path.file_name().unwrap().to_str().unwrap().to_string();
            if keep(&name) {
                fs::copy(&path, folder.join(&name)).unwrap();
            }
        }
    };
    copy_from(&tests.join("db_search/taxfilter"), &|name| {
        name.starts_with("tfp.")
    });
    copy_from(&tests.join("db_search/delta"), &|name| {
        name.starts_with("dbs.") || name.starts_with("deltatest.")
    });
    for name in ["taxdb.bti", "taxdb.btd"] {
        fs::copy(tests.join("seqdb/taxdb/good").join(name), folder.join(name)).unwrap();
    }
    fs::copy(tests.join("db_search/taxfilter/q.faa"), dir.join("q.faa")).unwrap();
    for name in ["q_serpin.faa", "subj_serpin.faa"] {
        fs::copy(tests.join("db_search/delta").join(name), dir.join(name)).unwrap();
    }
    let blastdb = [("BLASTDB", "protdb")];
    let run = |args: &[&str]| run_in(&dir, args, &blastdb);
    let made = |args: &[&str], label: &str| {
        let out = run(args);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(0), "{label}: {stderr}");
    };
    let blastp_db = ["blastp", "-query", "q.faa", "-db", "protdb/tfp"];
    let blastp_subject = ["blastp", "-query", "q.faa", "-subject", "q.faa"];
    made(
        &[&blastp_db[..], &["-outfmt", "11", "-out", "db.asn"]].concat(),
        "db archive",
    );
    made(
        &[&blastp_subject[..], &["-outfmt", "11", "-out", "sub.asn"]].concat(),
        "subject archive",
    );
    made(
        &[&blastp_db[..], &["-export_search_strategy", "db.str"]].concat(),
        "db strategy",
    );
    made(
        &[&blastp_subject[..], &["-export_search_strategy", "sub.str"]].concat(),
        "subject strategy",
    );
    let with_log = |args: &[&str], log: &str| -> Vec<String> {
        args.iter()
            .copied()
            .chain(["-logfile", log])
            .map(str::to_string)
            .collect()
    };
    let refused = |args: &[&str], label: &str| {
        let words = with_log(args, "taxdb.bti");
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        assert_refused_and_unchanged(&run(&words), &[], label);
        assert!(
            !dir.join("taxdb.bti").exists(),
            "{label}: taxdb.bti was made"
        );
    };
    // The run is the same with the log `taxdb.bti` as with another name.
    let runs = |args: &[&str], label: &str| {
        let mut outs = Vec::new();
        for log in ["taxdb.bti", "run.log"] {
            let words = with_log(args, log);
            let words: Vec<&str> = words.iter().map(String::as_str).collect();
            let out = run(&words);
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert_eq!(
                out.status.code(),
                Some(0),
                "{label} -logfile {log}: {stderr}"
            );
            let _ = fs::remove_file(dir.join(log));
            outs.push(out.stdout);
        }
        assert_eq!(outs[0], outs[1], "{label}");
    };
    // Every report of a database object but 8, 9, 11 and 12 (WQA DECISIONS 186).
    for (archive, fmt, refuses) in [
        ("db.asn", "0", true),
        ("db.asn", "5", true),
        ("db.asn", "6", true),
        ("db.asn", "7", true),
        ("db.asn", "6 std sscinames", true),
        ("db.asn", "13", true),
        ("db.asn", "14", true),
        ("db.asn", "15", true),
        ("db.asn", "16", true),
        ("db.asn", "18", true),
        ("db.asn", "8", false),
        ("db.asn", "11", false),
        ("db.asn", "12", false),
        ("sub.asn", "6 std sscinames", true),
        // The organism report looks every taxid up (R-D35r1a H1).
        ("sub.asn", "18", true),
        ("sub.asn", "0", false),
        ("sub.asn", "6", false),
        ("sub.asn", "11", false),
    ] {
        let mut args = vec!["blast_formatter", "-archive", archive, "-outfmt", fmt];
        // JSON and XML2 (13, 14) write their reports beside the `-out` file.
        if matches!(fmt, "13" | "14") {
            args.extend(["-out", "multi"]);
        }
        let label = format!("blast_formatter {archive} outfmt {fmt}");
        if refuses {
            refused(&args, &label);
        } else {
            runs(&args, &label);
        }
    }
    // SAM and the organism report read what the archive's program lets them (WQA DECISIONS 187,
    // the native open trace): SAM of a blastp archive ends the run before it opens the database,
    // and the organism report of a protein search reads the subjects' definition lines without
    // their letters. A log naming a file that the run does not read is the run's log: the run
    // ends or writes alike with it and with another name (each file is restored after).
    let logged_run = |args: &[&str], log: &str| {
        let path = dir.join(log);
        let before = fs::read(&path).ok();
        let words = with_log(args, log);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        let out = run(&words);
        let logged = fs::read(&path).unwrap_or_default();
        match &before {
            Some(bytes) => fs::write(&path, bytes).unwrap(),
            None => {
                let _ = fs::remove_file(&path);
            }
        }
        let added = logged[before.map_or(0, |bytes| bytes.len())..].to_vec();
        (out.status.code(), out.stdout, out.stderr, added)
    };
    for (fmt, log, code) in [
        ("17", "taxdb.bti", 1),
        ("17", "protdb/tfp.pin", 1),
        ("17", "protdb/tfp.phr", 1),
        ("18", "protdb/tfp.psq", 0),
    ] {
        let args = ["blast_formatter", "-archive", "db.asn", "-outfmt", fmt];
        let label = format!("blast_formatter db.asn outfmt {fmt} -logfile {log}");
        let named = logged_run(&args, log);
        let stderr = String::from_utf8_lossy(&named.2).into_owned();
        assert_eq!(named.0, Some(code), "{label}: {stderr}");
        assert!(!stderr.contains("also an input file"), "{label}: {stderr}");
        assert_eq!(named, logged_run(&args, "run.log"), "{label}");
    }
    for (strategy, fmt, refuses) in [
        ("db.str", "6", true),
        ("sub.str", "18", true),
        ("sub.str", "6", false),
    ] {
        let args = [
            "blastp",
            "-import_search_strategy",
            strategy,
            "-outfmt",
            fmt,
        ];
        let label = format!("-import_search_strategy {strategy} outfmt {fmt}");
        if refuses {
            refused(&args, &label);
        } else {
            runs(&args, &label);
        }
    }
    let delta = [
        "deltablast",
        "-query",
        "q_serpin.faa",
        "-rpsdb",
        "protdb/deltatest",
    ];
    refused(
        &[&delta[..], &["-db", "protdb/dbs", "-outfmt", "6"]].concat(),
        "deltablast -db",
    );
    // `-show_domain_hits`: the domain database is in the run's scope, and looks names up where
    // `-db`'s does (item E2).
    let shown = [&delta[..], &["-db", "protdb/dbs", "-show_domain_hits"]].concat();
    for (more, refuses) in [
        (&["-outfmt", "6"][..], true),
        (&["-outfmt", "8", "-num_iterations", "2"], true),
        (&["-outfmt", "8"], false),
        (&["-outfmt", "9"], false),
        (&["-outfmt", "11"], false),
        (&["-outfmt", "12"], false),
    ] {
        let args = [&shown[..], more].concat();
        let label = format!("deltablast -db -show_domain_hits {more:?}");
        if refuses {
            refused(&args, &label);
        } else {
            runs(&args, &label);
        }
    }
    let delta_subject = [&delta[..], &["-subject", "subj_serpin.faa"]].concat();
    refused(
        &[&delta_subject[..], &["-outfmt", "18"]].concat(),
        "deltablast -subject outfmt 18",
    );
    runs(
        &[&delta_subject[..], &["-outfmt", "6"]].concat(),
        "deltablast -subject outfmt 6",
    );
    // blastdbcmd looks the names up where its mode prints them (R-D35r1a M1).
    let blastdbcmd = ["blastdbcmd", "-db", "protdb/tfp"];
    for (more, refuses) in [
        (&["-tax_info"][..], true),
        (&["-entry", "all"], true),
        (&["-entry", "all", "-outfmt", "%a %S"], true),
        (&["-entry", "all", "-outfmt", "%a %C"], true),
        (&["-info"], false),
        (&["-entry", "all", "-outfmt", "%a %T"], false),
    ] {
        let args = [&blastdbcmd[..], more].concat();
        let label = format!("blastdbcmd {more:?}");
        if refuses {
            refused(&args, &label);
        } else {
            runs(&args, &label);
        }
    }
    // The run ends alike with the log `taxdb.bti` and with another name: its exit status, its
    // output and its log, the log's own name aside (blastdbcheck's log names its file).
    let ends_alike = |args: &[&str], label: &str| -> Option<i32> {
        let mut ends = Vec::new();
        for log in ["taxdb.bti", "run.log"] {
            let words = with_log(args, log);
            let words: Vec<&str> = words.iter().map(String::as_str).collect();
            let out = run(&words);
            let unnamed = |bytes: &[u8]| String::from_utf8_lossy(bytes).replace(log, "<log>");
            let logged = unnamed(&fs::read(dir.join(log)).unwrap_or_default());
            let _ = fs::remove_file(dir.join(log));
            ends.push((out.status.code(), unnamed(&out.stdout), logged));
        }
        assert_eq!(ends[0], ends[1], "{label}");
        ends[0].0
    };
    // A retrieval by ids alone that no volume can yield reads no sequence and looks no name up
    // (R-D35r2b N1, WQA DECISIONS 198): an ordinal id of a version 5 volume (`1`: the tag `0`
    // stays text, no ordinal id), a PIG of a database without the IPG index.
    for entry in ["gnl|BL_ORD_ID|1", "gnl|PIG|3"] {
        let label = format!("blastdbcmd -entry {entry}");
        let status = ends_alike(&[&blastdbcmd[..], &["-entry", entry]].concat(), &label);
        assert_ne!(status, Some(0), "{label}");
    }
    // So does an `-entry_batch` of such ids, which the check reads for a `-logfile` named like a
    // taxonomy file (line WQA D35, I-D35e4): NCBI skips an id that finds no OID before it looks a
    // name up (blastdbcmd.cpp:409-436). One id that a volume can yield makes the run look names
    // up.
    let batch = [&blastdbcmd[..], &["-entry_batch", "ids.txt"]].concat();
    fs::write(dir.join("ids.txt"), "gnl|BL_ORD_ID|1\n").unwrap();
    let label = "blastdbcmd -entry_batch gnl|BL_ORD_ID|1";
    assert_ne!(ends_alike(&batch, label), Some(0), "{label}");
    fs::write(dir.join("ids.txt"), "gnl|BL_ORD_ID|1\nP69905\n").unwrap();
    refused(&batch, "blastdbcmd -entry_batch gnl|BL_ORD_ID|1 P69905");
    // blastdbcheck checks each database that its walk of a directory finds as it checks its `-db`,
    // the lookup of taxid 9606 among the checks (R-D35r2b H1, WQA DECISIONS 198); a directory
    // without a database is walked and nothing looked up.
    refused(&["blastdbcheck", "-dir", "protdb"], "blastdbcheck -dir");
    refused(&["blastdbcheck", "-db", "protdb/tfp"], "blastdbcheck -db");
    fs::create_dir_all(dir.join("empty")).unwrap();
    ends_alike(
        &["blastdbcheck", "-dir", "empty"],
        "blastdbcheck -dir empty",
    );
    // A search whose JSON or XML2 report goes to the standard output ends at NCBI's XInclude
    // error before it looks a name up (R-D35r1a M2): it ends alike with the log `taxdb.bti`.
    for fmt in ["13", "14"] {
        let label = format!("blastp outfmt {fmt}");
        let status = ends_alike(&[&blastp_db[..], &["-outfmt", fmt]].concat(), &label);
        assert_ne!(status, Some(0), "{label}");
    }
    refused(
        &[&blastp_db[..], &["-outfmt", "13", "-out", "j"]].concat(),
        "blastp outfmt 13 -out j",
    );
    let _ = fs::remove_dir_all(&dir);
}

// Line WQA D35 (WQA DECISIONS 62, the native open trace): a run looks for
// `taxonomy4blast.sqlite3` only to widen the taxonomy filter of its own options. The taxids of an
// imported strategy, of an archive and of an alias file's `TAXIDLIST` are kept as they are, so
// `-logfile taxonomy4blast.sqlite3` runs there and writes the bytes it writes with another name;
// `blastdbcmd` looks the file up for its `-taxids` only.
#[test]
fn taxonomy_tree_is_looked_for_only_for_the_run_s_own_taxonomy_filter() {
    let dir = fresh_dir("d35-taxonomy-tree");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let taxfilter = tests.join("db_search/taxfilter");
    let folder = dir.join("protdb");
    fs::create_dir_all(&folder).unwrap();
    for entry in fs::read_dir(&taxfilter).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_string();
        if name.starts_with("tfp.") || name == "taxonomy4blast.sqlite3" {
            fs::copy(&path, folder.join(&name)).unwrap();
        }
    }
    for name in ["taxdb.bti", "taxdb.btd"] {
        fs::copy(tests.join("seqdb/taxdb/good").join(name), folder.join(name)).unwrap();
    }
    fs::copy(taxfilter.join("q.faa"), dir.join("q.faa")).unwrap();
    fs::write(folder.join("tl.txt"), b"9606\n").unwrap();
    fs::write(
        folder.join("tfpx.pal"),
        b"TITLE tfpx\nDBLIST tfp\nTAXIDLIST tl.txt\n",
    )
    .unwrap();
    let blastdb = [("BLASTDB", "protdb")];
    let run = |args: &[&str]| run_in(&dir, args, &blastdb);
    let taxids = [
        "blastp",
        "-query",
        "q.faa",
        "-db",
        "protdb/tfp",
        "-taxids",
        "9606",
    ];
    for (args, label) in [
        (
            [&taxids[..], &["-outfmt", "11", "-out", "tx.asn"]].concat(),
            "archive",
        ),
        (
            [&taxids[..], &["-export_search_strategy", "tx.str"]].concat(),
            "strategy",
        ),
    ] {
        let out = run(&args);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(0), "{label}: {stderr}");
    }
    let with_log = |args: &[&str], log: &str| -> Vec<String> {
        args.iter()
            .copied()
            .chain(["-logfile", log])
            .map(str::to_string)
            .collect()
    };
    let tree = "taxonomy4blast.sqlite3";
    let refused = |args: &[&str], label: &str| {
        let words = with_log(args, tree);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        assert_refused_and_unchanged(&run(&words), &[], label);
        assert!(!dir.join(tree).exists(), "{label}: {tree} was made");
    };
    let runs = |args: &[&str], label: &str| {
        let mut outs = Vec::new();
        for log in [tree, "run.log"] {
            let words = with_log(args, log);
            let words: Vec<&str> = words.iter().map(String::as_str).collect();
            let out = run(&words);
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert_eq!(
                out.status.code(),
                Some(0),
                "{label} -logfile {log}: {stderr}"
            );
            let _ = fs::remove_file(dir.join(log));
            outs.push(out.stdout);
        }
        assert!(!outs[0].is_empty(), "{label}: no output");
        assert_eq!(outs[0], outs[1], "{label}");
    };
    refused(&[&taxids[..], &["-outfmt", "6"]].concat(), "-taxids");
    refused(
        &["blastdbcmd", "-db", "protdb/tfp", "-taxids", "9606"],
        "blastdbcmd -taxids",
    );
    // Whatever its format prints (R-D35r1a M1).
    refused(
        &[
            "blastdbcmd",
            "-db",
            "protdb/tfp",
            "-taxids",
            "9606",
            "-outfmt",
            "%a",
        ],
        "blastdbcmd -taxids -outfmt %a",
    );
    // An imported strategy reads the command line's taxonomy filter under its `-db` alone
    // (R-D35r1a L1).
    let import = ["blastp", "-import_search_strategy", "tx.str"];
    refused(
        &[
            &import[..],
            &["-db", "protdb/tfp", "-taxids", "9606", "-outfmt", "6"],
        ]
        .concat(),
        "strategy, -db -taxids",
    );
    runs(
        &[&import[..], &["-taxids", "9606", "-outfmt", "6"]].concat(),
        "strategy, -taxids without -db",
    );
    runs(
        &[
            "blastp",
            "-import_search_strategy",
            "tx.str",
            "-outfmt",
            "6",
        ],
        "strategy with taxids",
    );
    runs(
        &["blast_formatter", "-archive", "tx.asn", "-outfmt", "6"],
        "archive with taxids",
    );
    runs(
        &[
            "blastp",
            "-query",
            "q.faa",
            "-db",
            "protdb/tfpx",
            "-outfmt",
            "6",
        ],
        "alias TAXIDLIST",
    );
    runs(
        &["blastdbcmd", "-db", "protdb/tfp", "-entry", "all"],
        "blastdbcmd -entry all",
    );
    let _ = fs::remove_dir_all(&dir);
}

// Line WQA D26 item 7 (D19b review follow-up): the entries that `windowmasker -mk_counts
// -fa_list true` reads from its list file are inputs of the run, as the list file is.
#[test]
fn windowmasker_fa_list_entries_are_refused() {
    let dir = fresh_dir("wm-fa-list");
    let list = dir.join("list.txt");
    let entry = dir.join("m.fa");
    fs::write(&list, b"m.fa\n").unwrap();
    fn argv(log: Option<&str>) -> Vec<&str> {
        let mut argv = vec![
            "windowmasker",
            "-mk_counts",
            "-fa_list",
            "true",
            "-in",
            "list.txt",
            "-out",
            "c.out",
        ];
        if let Some(log) = log {
            argv.extend(["-logfile", log]);
        }
        argv
    }
    let list_snap = snapshot(&list);

    let run_log = |log: Option<&str>| run_in(&dir, &argv(log), &[]);

    // A missing entry: refused before `-logfile` creates it.
    let out = run_log(Some("m.fa"));
    assert_refused_and_unchanged(
        &out,
        &[(&list, &list_snap)],
        "windowmasker -fa_list missing entry",
    );
    assert!(!entry.exists(), "m.fa created");
    assert!(!dir.join("c.out").exists(), "c.out created");

    // An existing entry: refused, its bytes and mtime unchanged.
    fs::write(&entry, NUCL_FASTA).unwrap();
    let entry_snap = snapshot(&entry);
    let watched = [(entry.as_path(), &entry_snap), (list.as_path(), &list_snap)];
    let out = run_log(Some("m.fa"));
    assert_refused_and_unchanged(&out, &watched, "windowmasker -fa_list entry");

    // The list file itself: refused.
    let out = run_log(Some("list.txt"));
    assert_refused_and_unchanged(&out, &watched, "windowmasker -fa_list list file");

    // Without `-logfile` the run counts the entry.
    let out = run_log(None);
    assert_eq!(
        out.status.code(),
        Some(0),
        "windowmasker -fa_list without -logfile: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(snapshot(&entry), entry_snap, "m.fa changed");
    assert!(dir.join("c.out").exists(), "c.out not written");

    // `-`, also as the default of `-in`, is the file of that name: the counts do not read the
    // standard input.
    let dash = dir.join("-");
    fs::write(&dash, NUCL_FASTA).unwrap();
    let before = snapshot(&dash);
    for more in [vec![], vec!["-in", "m.fa,-"], vec!["-fa_list", "true"]] {
        let words = [
            "windowmasker",
            "-mk_counts",
            "-out",
            "d.out",
            "-logfile",
            "./-",
        ];
        let out = run_in(&dir, &[&words[..], &more].concat(), &[]);
        assert_refused_and_unchanged(&out, &[(&dash, &before)], &format!("-mk_counts {more:?}"));
    }

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn symlinks_and_hardlinks_to_inputs_are_refused() {
    use std::os::unix::fs::symlink;

    let dir = fresh_dir("symlinks");
    fs::create_dir_all(dir.join("real")).unwrap();
    let q = dir.join("real").join("q.fa");
    let s = dir.join("s.fa");
    fs::write(&q, NUCL_FASTA).unwrap();
    fs::write(&s, NUCL_FASTA).unwrap();
    let q_snap = snapshot(&q);

    symlink(&q, dir.join("q_sym.fa")).unwrap();
    symlink(dir.join("real"), dir.join("dir_sym")).unwrap();
    fs::hard_link(&q, dir.join("q_hard.fa")).unwrap();

    for (label, log_name) in [
        ("symlink to query", "q_sym.fa"),
        ("symlinked dir to query", "dir_sym/q.fa"),
        ("hard link to query", "q_hard.fa"),
    ] {
        let out = run_in(
            &dir,
            &[
                "tblastx",
                "-query",
                "real/q.fa",
                "-subject",
                "s.fa",
                "-logfile",
                log_name,
            ],
            &[],
        );
        assert_refused_and_unchanged(&out, &[(&q, &q_snap)], label);
    }

    // Reversed: query is a symlink, logfile is the real file.
    let out_rev = run_in(
        &dir,
        &[
            "tblastx",
            "-query",
            "q_sym.fa",
            "-subject",
            "s.fa",
            "-logfile",
            "real/q.fa",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out_rev, &[(&q, &q_snap)], "query symlink vs real logfile");

    // Existing directory as -logfile falls back to stderr (not refused).
    let out_dir = run_in(
        &dir,
        &[
            "blastn",
            "-query",
            "real/q.fa",
            "-subject",
            "s.fa",
            "-outfmt",
            "6",
            "-logfile",
            "real",
        ],
        &[],
    );
    assert_eq!(out_dir.status.code(), Some(0));

    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1199-1201
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:490-491
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:1388
// These three tools open the file of `-logfile` by its name as written, besides the application's
// opening of the name that its path rules make of it: `link/../x` and ` x` are two files, and NCBI
// 2.17.0's makeprofiledb and blastdbcheck empty the first. Every other program opens the second
// alone.
#[cfg(unix)]
#[test]
fn a_logfile_whose_name_as_written_is_an_input_is_refused_where_the_tool_opens_it() {
    let dir = fresh_dir("raw-name");
    let cwd = dir.join("cwd");
    let data = dir.join("data");
    fs::create_dir_all(&cwd).unwrap();
    fs::create_dir_all(data.join("x")).unwrap();
    std::os::unix::fs::symlink("../data/x", cwd.join("link")).unwrap();
    let profile =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in/pc.smp");
    fs::copy(&profile, cwd.join("a.smp")).unwrap();
    fs::copy(&profile, data.join("b.smp")).unwrap();
    fs::write(cwd.join("l.lst"), b"a.smp ../data/b.smp\n").unwrap();
    fs::write(cwd.join(" s.lst"), b"a.smp\n").unwrap();
    fs::write(data.join("p.fa"), PROT_FASTA).unwrap();
    let build = "makeblastdb -in ../data/p.fa -dbtype prot -out ../data/db -logfile mk.log";
    let build = run_in(&cwd, &build.split(' ').collect::<Vec<_>>(), &[]);
    assert_eq!(build.status.code(), Some(0));

    // The command line before `-logfile`, the log, the input that it is, and the file that the
    // application's path rules make of it.
    #[rustfmt::skip]
    let rows: [(&[&str], &str, PathBuf, &str); 5] = [
        (&["makeblastdb", "-in", "../data/p.fa", "-dbtype", "prot", "-out", "o"],
         "link/../p.fa", data.join("p.fa"), "p.fa"),
        (&["makeprofiledb", "-in", "l.lst", "-out", "o"],
         "link/../b.smp", data.join("b.smp"), "b.smp"),
        (&["makeprofiledb", "-in", " s.lst", "-out", "o"], " s.lst", cwd.join(" s.lst"), "s.lst"),
        (&["blastdbcheck", "-db", "../data/db", "-dbtype", "prot"],
         "link/../db.psq", data.join("db.psq"), "db.psq"),
        (&["blastdbcheck", "-dir", "../data", "-dbtype", "prot"],
         "link/../db.pin", data.join("db.pin"), "db.pin"),
    ];
    for (words, log, input, normalized) in rows {
        let label = format!("{words:?} -logfile {log:?}");
        let before = snapshot(&input);
        let out = run_in(&cwd, &[words, &["-logfile", log]].concat(), &[]);
        assert_refused_and_unchanged(&out, &[(&input, &before)], &label);
        assert!(!cwd.join(normalized).exists(), "{label}: {normalized} made");
    }

    // A log that the name as written makes in the walked folder, a volume's index file by its name.
    let words = "blastdbcheck -dir ../data -dbtype prot -logfile link/../new.pin";
    let out = run_in(&cwd, &words.split(' ').collect::<Vec<_>>(), &[]);
    assert_refused_and_unchanged(&out, &[], words);
    assert!(!data.join("new.pin").exists(), "{words}: new.pin made");
    assert!(!cwd.join("new.pin").exists(), "{words}: cwd/new.pin made");

    let input = cwd.join(" n.fa");
    fs::write(&input, NUCL_FASTA).unwrap();
    let before = snapshot(&input);
    let out = run_in(
        &cwd,
        &["dustmasker", "-in", " n.fa", "-logfile", " n.fa"],
        &[],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(0), "dustmasker: {stderr}");
    assert_eq!(snapshot(&input), before, "dustmasker changed its input");
    assert!(cwd.join("n.fa").exists(), "dustmasker made no log");
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:844-866
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:2975-2989
// The three tools open the value that the argument reader gives `-logfile`, which the application's
// scan for the word `-logfile` can miss: the reader also takes `-logfile-file`, and `-title -logfile`
// is a title. NCBI 2.17.0 writes into each of these inputs (makeblastdb with exit status 0).
#[test]
fn a_logfile_that_only_the_argument_reader_finds_is_refused_where_it_is_an_input() {
    let dir = fresh_dir("reader-name");
    let profile =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in/pc.smp");
    fs::copy(&profile, dir.join("b.smp")).unwrap();
    fs::write(dir.join("l.lst"), b"b.smp\n").unwrap();
    fs::write(dir.join("p.fa"), PROT_FASTA).unwrap();
    let run = |words: &str| run_in(&dir, &words.split(' ').collect::<Vec<_>>(), &[]);
    let built = run("makeblastdb -in p.fa -dbtype prot -out db -logfile-file mk.log");
    assert_eq!(built.status.code(), Some(0));
    assert!(dir.join("mk.log").exists(), "makeblastdb made no log");

    #[rustfmt::skip]
    let rows = [
        ("makeprofiledb -in l.lst -out o -title -logfile -logfile b.smp", "b.smp"),
        ("makeprofiledb -in l.lst -out o -logfile-file b.smp", "b.smp"),
        ("makeblastdb -in p.fa -dbtype prot -out o -logfile-file p.fa", "p.fa"),
        ("blastdbcheck -db db -dbtype prot -logfile-file db.psq", "db.psq"),
    ];
    for (words, input) in rows {
        let input = dir.join(input);
        let before = snapshot(&input);
        assert_refused_and_unchanged(&run(words), &[(&input, &before)], words);
    }

    // A search opens the application's file alone, and here the application finds none.
    let words = "blastp -query p.fa -subject p.fa -logfile-file p.fa";
    let before = snapshot(&dir.join("p.fa"));
    let out = run(words);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(0), "{words}: {stderr}");
    assert_eq!(snapshot(&dir.join("p.fa")), before, "{words}");
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1199-1201
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:490-491
// A working directory below a folder that the user may not search: its absolute path, which the
// application puts before the name, opens nothing, and the name as written opens the input. (As
// root the folder is not closed; the runs are refused by either name.)
#[cfg(unix)]
#[test]
fn a_logfile_that_is_an_input_is_refused_below_a_folder_that_the_user_may_not_search() {
    let dir = fresh_dir("closed-above");
    let cwd = dir.join("top/cwd");
    fs::create_dir_all(&cwd).unwrap();
    let profile =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in/pc.smp");
    fs::copy(&profile, cwd.join("b.smp")).unwrap();
    fs::write(cwd.join("l.lst"), b"b.smp\n").unwrap();
    fs::write(cwd.join("p.fa"), PROT_FASTA).unwrap();

    // blastdbcheck has no row: it looks for its database by the working directory's path, finds none
    // there and reads no file of it.
    #[rustfmt::skip]
    let rows = [
        ("makeblastdb -in p.fa -dbtype prot -out o -logfile p.fa", "p.fa"),
        ("makeprofiledb -in l.lst -out o -logfile b.smp", "b.smp"),
    ];
    for (words, input) in rows {
        let input = cwd.join(input);
        let before = snapshot(&input);
        let script = r#"cd top/cwd && chmod 0 ../../top && exec "$@""#;
        let mut run = Command::new("sh");
        in_dir(&mut run, &dir).args(["-c", script, "sh", BIN]);
        let out = run.args(words.split(' ')).output().unwrap();
        let mut open = Command::new("chmod");
        assert!(open
            .arg("755")
            .arg(dir.join("top"))
            .status()
            .unwrap()
            .success());
        assert_refused_and_unchanged(&out, &[(&input, &before)], words);
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1019-1034
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
// The names of `-in` end at a space and at a double quote, not at a tab, and no name joins a quoted
// part with the text beside it: `a"b c"` is the files `a` and `b c`.
#[test]
fn a_logfile_that_is_one_of_the_split_input_names_is_refused() {
    let dir = fresh_dir("split-names");
    let fasta = |name: &str| format!(">from_{name}\n{}", "MKTLLLTLVVVTIVCLDLGYTLKGSQ\n");
    // `-in`, the files that the build reads, and a file beside them that is no input.
    let mut rows = vec![
        ("a b", vec!["a", "b"], "a b"),
        ("\"a b\" c", vec!["a b", "c"], "a"),
        ("a\"b c\"", vec!["a", "b c"], "ab c"),
        ("\"b c\"a", vec!["b c", "a"], "b ca"),
    ];
    // Windows allows no tab in a file's name.
    if cfg!(unix) {
        rows.push(("a\tb", vec!["a\tb"], "a"));
    }
    for (input, read, beside) in rows {
        for name in read.iter().chain([&beside]) {
            fs::write(dir.join(name), fasta(name)).unwrap();
        }
        let before: Vec<_> = read.iter().map(|name| snapshot(&dir.join(name))).collect();
        let run = |log: &str| {
            let words = ["makeblastdb", "-in", input, "-dbtype", "prot", "-out", "o"];
            run_in(&dir, &[&words[..], &["-logfile", log]].concat(), &[])
        };
        for (name, before) in read.iter().zip(&before) {
            let label = format!("-in {input:?} -logfile {name:?}");
            assert_refused_and_unchanged(&run(name), &[(&dir.join(name), before)], &label);
        }
        let label = format!("-in {input:?} -logfile {beside:?}");
        let out = run(beside);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(0), "{label}: {stderr}");
        let log = String::from_utf8_lossy(&fs::read(dir.join(beside)).unwrap()).into_owned();
        let added = log.matches("added 1 sequences").count();
        assert_eq!(added, read.len(), "{label}: {log}");
        for (name, before) in read.iter().zip(&before) {
            assert_eq!(&snapshot(&dir.join(name)), before, "{label}: {name:?}");
            fs::remove_file(dir.join(name)).unwrap();
        }
        fs::remove_file(dir.join(beside)).unwrap();
    }
    // `-` is the standard input as the first name only, and then no other name is read.
    for name in ["a", "-"] {
        fs::write(dir.join(name), fasta("file")).unwrap();
    }
    let dash = (dir.join("-"), snapshot(&dir.join("-")));
    let words = |input, log| {
        let words = ["makeblastdb", "-in", input, "-dbtype", "prot", "-out", "o"];
        [&words[..], &["-title", "t", "-logfile", log]].concat()
    };
    let out = run_in(&dir, &words("a -", "./-"), &[]);
    assert_refused_and_unchanged(&out, &[(&dash.0, &dash.1)], "-in 'a -' -logfile ./-");
    let mut command = Command::new(BIN);
    let out = in_dir(&mut command, &dir)
        .args(words("- a", "a"))
        .stdin(fs::File::open(&dash.0).unwrap())
        .output()
        .expect("failed to execute losat");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(0), "-in '- a' -logfile a: {stderr}");
    let log = String::from_utf8_lossy(&fs::read(dir.join("a")).unwrap()).into_owned();
    assert_eq!(log.matches("added 1 sequences").count(), 1, "{log}");
    // Where the name is a database's, `-` is not the standard input: the look-up finds `./-.pin`
    // or `./-.nin`, also for the default of `-in`.
    for (dbtype, index) in [("prot", "-.pin"), ("nucl", "-.nin")] {
        let build = [
            "makeblastdb",
            "-in",
            "./-",
            "-dbtype",
            dbtype,
            "-out",
            "./-",
        ];
        let letters = if dbtype == "prot" {
            "MKTLLLTLVV"
        } else {
            "ACGTTGCATA"
        };
        fs::write(dir.join("-"), format!(">s\n{}\n", letters.repeat(6))).unwrap();
        assert_eq!(run_in(&dir, &build, &[]).status.code(), Some(0));
        let (path, log) = (dir.join(index), format!("./{index}"));
        let before = snapshot(&path);
        let mut lines = vec![
            format!("makeblastdb -in - -input_type blastdb -dbtype {dbtype} -out o -title t"),
            format!("makeblastdb -input_type blastdb -dbtype {dbtype} -out o -title t"),
            format!("blastdb_aliastool -seqid_file_in a -seqid_db - -seqid_dbtype {dbtype}"),
        ];
        lines.extend(if dbtype == "prot" {
            vec!["segmasker -infmt blastdb".to_string()]
        } else {
            vec![
                "dustmasker -infmt blastdb".to_string(),
                "windowmasker -mk_counts -infmt blastdb".to_string(),
                "blastn -query a -subject a -filtering_db -".to_string(),
            ]
        });
        for line in &lines {
            let words: Vec<_> = line.split(' ').chain(["-logfile", &log]).collect();
            assert_refused_and_unchanged(&run_in(&dir, &words, &[]), &[(&path, &before)], line);
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:844-871
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1199-1201
// makeblastdb's messages go where the application's `-logfile` says (the standard error where the
// application finds none), its log to the file of the reader's. The messages below are NCBI
// 2.17.0's for the same command lines.
#[test]
fn makeblastdb_sends_its_messages_to_the_logfile_of_the_application() {
    let dir = fresh_dir("messages");
    let input = dir.join("w.fa");
    fs::write(&input, b">p1\nMKTLL1LLTL\n").unwrap();
    let before = snapshot(&input);
    const WARNINGS: &str = "Warning: [makeblastdb] \n\
        Input file w.fa does NOT appear to be FASTA (processing anyway).\n\
        Advise validating database with 'blastdbcheck -dbtype [prot|nucl] -db ${DBNAME}'\n\n\
        FASTA-Reader: Ignoring invalid residues at position(s): On line 2: 6\n";
    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    let is_log = |text: &str| text.contains("New DB name:") && text.contains("added 1 sequences");

    // The words after `makeblastdb -in w.fa -dbtype prot`, the file that gets the log and the one
    // that gets the messages (`None`: the standard output, the standard error).
    #[rustfmt::skip]
    let rows: [(&[&str], Option<&str>, Option<&str>); 6] = [
        (&["-out", "o", "-logfile-file", " w.fa"], Some(" w.fa"), None),
        (&["-out", "o", "-logfile-file", "n.log"], Some("n.log"), None),
        (&["-out", "o", "-title", "-logfile", "-logfile", "n.log"], Some("n.log"), Some("-logfile")),
        (&["-title", "-logfile", "-out", "o"], None, Some("-out")),
        (&["-out", "o", "-logfile", "n.log"], Some("n.log"), Some("n.log")),
        (&["-out", "o", "-logfile", "-"], None, None),
    ];
    for (words, log, messages) in rows {
        let label = format!("{words:?}");
        let words = [&["makeblastdb", "-in", "w.fa", "-dbtype", "prot"], words].concat();
        let out = run_in(&dir, &words, &[]);
        assert_eq!(out.status.code(), Some(0), "{label}: {}", text(&out.stderr));
        assert_eq!(snapshot(&input), before, "{label}: w.fa changed");
        let file = |name: &str| text(&fs::read(dir.join(name)).unwrap());
        let logged = log.map_or_else(|| text(&out.stdout), file);
        assert!(is_log(&logged), "{label}: {logged}");
        assert_eq!(
            logged.contains(WARNINGS),
            log.is_some() && log == messages,
            "{label}"
        );
        if log.is_some() {
            assert_eq!(text(&out.stdout), "", "{label}");
        }
        match messages {
            None => assert_eq!(text(&out.stderr), WARNINGS, "{label}"),
            Some(name) => {
                assert_eq!(text(&out.stderr), "", "{label}");
                if messages != log {
                    assert_eq!(file(name), WARNINGS, "{label}");
                }
            }
        }
        for name in [log, messages].into_iter().flatten() {
            let _ = fs::remove_file(dir.join(name));
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1146-1201
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:95-99,615-621
// makeblastdb opens its log after the checks of the database's name and title, so a run that ends
// at them makes no log file, and its error for an empty name has no name part. The messages are
// NCBI 2.17.0's for the same command lines (up to the search path).
#[test]
fn makeblastdb_opens_its_log_after_the_database_names() {
    let dir = fresh_dir("log-opening");
    fs::write(dir.join("w.fa"), b">p1\nMKTLL1LLTL\n").unwrap();
    #[rustfmt::skip]
    let rows: [(&[&str], i32, &str); 4] = [
        (&["-in", "w.fa", "-out", "o", "-logfile-file", ""], 1,
         "Command line argument error: Argument \"logfile\". File is not accessible\n"),
        (&["-in", "none", "-input_type", "blastdb", "-out", "o", "-logfile-file", "n.log"], 2,
         "BLAST Database error: No alias or index file found for protein database [none] in search path ["),
        (&["-in", "w.fa", "-out", "a b", "-logfile-file", "n.log"], 1,
         "BLAST options error: Please provide a database name using -out\n"),
        (&["-in", "w.fa", "-out", "o", "-title", "-", "-logfile-file", "n.log"], 1,
         "BLAST options error: Please provide a title using -title\n"),
    ];
    for (words, status, message) in rows {
        let out = run_in(
            &dir,
            &[&["makeblastdb", "-dbtype", "prot"], words].concat(),
            &[],
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(status), "{words:?}: {stderr}");
        let message = temp_support::expected_losat_bytes(message.as_bytes().to_vec());
        if message.ends_with(b"\n") {
            assert_eq!(out.stderr, message, "{words:?}: {stderr}");
        } else {
            assert!(out.stderr.starts_with(&message), "{words:?}: {stderr}");
        }
        assert!(out.stdout.is_empty(), "{words:?}");
        let files: Vec<_> = fs::read_dir(&dir)
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .collect();
        assert_eq!(files, ["w.fa"], "{words:?}");
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Copies NCBI's strategy exports of `tests/fixtures/strategy/import/ss/` and the databases that
/// they name (`tests/db_search/<name>.*`) into `dir`, at the paths that the strategies name.
fn strategy_inputs(dir: &Path, strategies: &[&str], databases: &[&str]) {
    let engine = Path::new(env!("CARGO_MANIFEST_DIR"));
    let db_dir = dir.join("tests/db_search");
    fs::create_dir_all(&db_dir).unwrap();
    for entry in fs::read_dir(engine.join("tests/db_search")).unwrap() {
        let entry = entry.unwrap();
        let file = entry.file_name();
        let file_text = file.to_string_lossy();
        if databases
            .iter()
            .any(|name| file_text.starts_with(&format!("{name}.")))
            && entry.path().is_file()
        {
            fs::copy(entry.path(), db_dir.join(&file)).unwrap();
        }
    }
    for strategy in strategies {
        fs::copy(
            engine
                .join("tests/fixtures/strategy/import/ss")
                .join(strategy),
            dir.join(strategy),
        )
        .unwrap();
    }
}

/// Line RG-F item F2f: a `-logfile` naming a file that an imported strategy makes the run read
/// (its database, opened as the type of its program's subjects; the repeat filter's database; the
/// window masker's counts of its taxid; its MegaBLAST index, new-style and old-style) is refused
/// as the command line's inputs are, before the file is opened (NCBI's application opens it before
/// its run reads the strategy). A strategy whose database the command line overrides, a strategy
/// read from the standard input (read once, by the import) and a file that is not a strategy (the
/// import's own error, unchanged) add nothing.
#[test]
fn a_logfile_naming_what_an_imported_strategy_reads_is_refused() {
    let dir = fresh_dir("strategy");
    strategy_inputs(
        &dir,
        &[
            "blastp.db.ss",
            "tblastx.db.ss",
            "bn_rpt.ss",
            "blastn.useidx_force.ss",
            "s3a.blastn_WindowMaskerTaxId_0.ss",
        ],
        &[
            "arch_sprot",
            "arch_tbx_snucl",
            "arch_snucl",
            "rpt_d4",
            "wm_s60k",
        ],
    );
    // Hand-edited strategies: a forced index of another name than the database, and a window
    // masker taxid whose counts file exists in the run's folder (`[WINDOW_MASKER]` unset: `.`).
    let edit = |from: &str, to: &str, old: &str, new: &str| {
        let text = fs::read_to_string(dir.join(from)).unwrap();
        assert!(text.contains(old), "{from}: {old}");
        fs::write(dir.join(to), text.replace(old, new)).unwrap();
    };
    edit(
        "blastn.useidx_force.ss",
        "mbidx.ss",
        "value string \"tests/db_search/arch_snucl\"",
        "value string \"tests/db_search/rpt_d4\"",
    );
    edit(
        "s3a.blastn_WindowMaskerTaxId_0.ss",
        "wm9606.ss",
        "name \"WindowMaskerTaxId\",\n        value integer 0",
        "name \"WindowMaskerTaxId\",\n        value integer 9606",
    );
    fs::create_dir_all(dir.join("9606")).unwrap();
    fs::write(dir.join("9606/wmasker.obinary"), b"counts\n").unwrap();
    fs::write(dir.join("ps.fa"), PROT_FASTA).unwrap();
    fs::write(dir.join("junk.ss"), b"not a strategy\n").unwrap();

    let refused: &[(&str, &str, &str, &str)] = &[
        (
            "db",
            "blastp",
            "blastp.db.ss",
            "tests/db_search/arch_sprot.pin",
        ),
        (
            "db sequences",
            "blastp",
            "blastp.db.ss",
            "tests/db_search/arch_sprot.psq",
        ),
        // blastx running a TBLASTX strategy searches its nucleotide database.
        (
            "nucleotide db of blastx",
            "blastx",
            "tblastx.db.ss",
            "tests/db_search/arch_tbx_snucl.nin",
        ),
        (
            "nucleotide db of blastn",
            "blastn",
            "tblastx.db.ss",
            "tests/db_search/arch_tbx_snucl.nsq",
        ),
        (
            "repeat filter db",
            "blastn",
            "bn_rpt.ss",
            "tests/db_search/rpt_d4.nhr",
        ),
        (
            "new-style index",
            "blastn",
            "mbidx.ss",
            "tests/db_search/rpt_d4.nin",
        ),
        (
            "old-style index",
            "blastn",
            "mbidx.ss",
            "tests/db_search/rpt_d4.00.idx",
        ),
        (
            "window masker taxid",
            "blastn",
            "wm9606.ss",
            "9606/wmasker.obinary",
        ),
    ];
    for &(label, program, strategy, log_name) in refused {
        let watched = dir.join(log_name);
        let before = watched.exists().then(|| snapshot(&watched));
        let out = run_in(
            &dir,
            &[
                program,
                "-import_search_strategy",
                strategy,
                "-logfile",
                log_name,
            ],
            &[],
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains(&format!(
                "Error: a -logfile file '{log_name}' that is also an input file"
            )),
            "{label}: {stderr}"
        );
        match &before {
            Some(snap) => assert_refused_and_unchanged(&out, &[(&watched, snap)], label),
            None => {
                assert_refused_and_unchanged(&out, &[], label);
                assert!(!watched.exists(), "{label}: {log_name} was made");
            }
        }
    }

    // The command line's `-subject` overrides the strategy's database: not refused, and the
    // search runs.
    let out = run_in(
        &dir,
        &[
            "blastp",
            "-import_search_strategy",
            "blastp.db.ss",
            "-subject",
            "ps.fa",
            "-outfmt",
            "6",
            "-logfile",
            "tests/db_search/arch_sprot.pin",
        ],
        &[],
    );
    assert_eq!(
        out.status.code(),
        Some(0),
        "override: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    // A strategy read from the standard input is read once, by the import: the check does not
    // read it, and the run equals the one that names the file.
    let named = run_in(
        &dir,
        &[
            "blastp",
            "-import_search_strategy",
            "blastp.db.ss",
            "-outfmt",
            "6",
            "-logfile",
            "named.log",
        ],
        &[],
    );
    assert_eq!(
        named.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&named.stderr)
    );
    assert!(!named.stdout.is_empty());
    let mut cmd = Command::new(BIN);
    cmd.current_dir(&dir)
        .args([
            "blastp",
            "-import_search_strategy",
            "-",
            "-outfmt",
            "6",
            "-logfile",
            "stdin.log",
        ])
        .env_remove("BLASTDB")
        .env_remove("BLAST_USAGE_REPORT");
    empty_home(&mut cmd, &dir);
    cmd.stdin(fs::File::open(dir.join("blastp.db.ss")).unwrap());
    let piped = cmd.output().unwrap();
    assert_eq!(
        piped.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&piped.stderr)
    );
    assert_eq!(piped.stdout, named.stdout);
    assert_eq!(
        fs::read(dir.join("stdin.log")).unwrap(),
        fs::read(dir.join("named.log")).unwrap()
    );

    // A file that is not a strategy: the import's error, byte for byte as with another
    // `-logfile`, which gets it.
    let pin = dir.join("tests/db_search/arch_sprot.pin");
    let pin_before = fs::read(&pin).unwrap();
    let junk = |log_name: &str| {
        run_in(
            &dir,
            &[
                "blastp",
                "-import_search_strategy",
                "junk.ss",
                "-logfile",
                log_name,
            ],
            &[],
        )
    };
    let other = junk("junk.log");
    let at_db = junk("tests/db_search/arch_sprot.pin");
    assert_eq!(at_db.status.code(), other.status.code());
    assert_ne!(other.status.code(), Some(0));
    assert_eq!(at_db.stderr, other.stderr);
    assert_eq!(at_db.stdout, other.stdout);
    let appended = fs::read(&pin).unwrap()[pin_before.len()..].to_vec();
    assert_eq!(appended, fs::read(dir.join("junk.log")).unwrap());

    let _ = fs::remove_dir_all(&dir);
}

/// Line RG-F item F2f, fix round 1: a run that imports a strategy reads of its command line only
/// what the import keeps (`import::kept_input`, NCBI's `SetOptionsForSavedStrategy`): not the list
/// files without `-db` or `-subject`, BLASTN's `-filtering_db`, `-window_masker_db` and
/// `-window_masker_taxid`, `-index_name` without `-use_index true` (`MbIndexRequest::of`), nor
/// TBLASTN's `-in_pssm`.
/// NCBI BLAST+ 2.17.0 posts that they cannot be overridden and runs (exit 0, probe of
/// 2026-11-27); a `-logfile` naming their files is no input of the run, so LOSAT runs as it does
/// with a log of its own, and the named file gets what that log gets. Review 2 S3: the command
/// line's `-db` is searched by the strategy's program, so blastn running a TBLASTX strategy reads
/// no MegaBLAST index file of it (NCBI 2.17.0: exit 0, 18 rows, and no index file opened, probe of
/// 2026-11-28).
#[test]
fn a_logfile_naming_what_a_strategy_run_ignores_is_not_refused() {
    let dir = fresh_dir("strategy-ignored");
    strategy_inputs(
        &dir,
        &[
            "blastp.db.ss",
            "bn_rpt.ss",
            "blastn.db.ss",
            "tblastn.db.ss",
            "tblastx.db.ss",
        ],
        &[
            "arch_sprot",
            "arch_snucl",
            "rpt_d4",
            "wm_s60k",
            "arch_tbn_snucl",
            "arch_tbx_snucl",
        ],
    );
    fs::write(dir.join("L.txt"), b"x\n").unwrap();
    fs::write(dir.join("P.pssm"), b"not a pssm\n").unwrap();
    fs::create_dir_all(dir.join("9606")).unwrap();
    fs::write(dir.join("9606/wmasker.obinary"), b"counts\n").unwrap();
    let ignored: &[(&str, &str, &str, &[&str], &str)] = &[
        (
            "seqidlist",
            "blastp",
            "blastp.db.ss",
            &["-seqidlist", "L.txt"],
            "L.txt",
        ),
        (
            "window_masker_db",
            "blastn",
            "bn_rpt.ss",
            &["-window_masker_db", "wm.obinary"],
            "wm.obinary",
        ),
        (
            "filtering_db",
            "blastn",
            "bn_rpt.ss",
            &["-filtering_db", "tests/db_search/arch_snucl"],
            "tests/db_search/arch_snucl.nin",
        ),
        (
            "window_masker_taxid",
            "blastn",
            "bn_rpt.ss",
            &["-window_masker_taxid", "9606"],
            "9606/wmasker.obinary",
        ),
        (
            "index_name",
            "blastn",
            "blastn.db.ss",
            &["-index_name", "idx"],
            "idx.00.idx",
        ),
        (
            "in_pssm",
            "tblastn",
            "tblastn.db.ss",
            &["-in_pssm", "P.pssm"],
            "P.pssm",
        ),
        (
            "mb_index_of_db",
            "blastn",
            "tblastx.db.ss",
            &["-db", "tests/db_search/arch_tbx_snucl"],
            "tests/db_search/arch_tbx_snucl.00.idx",
        ),
    ];
    for &(label, program, strategy, more, log_name) in ignored {
        let run = |log: &str| {
            let mut args = vec![program, "-import_search_strategy", strategy];
            args.extend_from_slice(more);
            args.extend(["-outfmt", "6", "-logfile", log]);
            run_in(&dir, &args, &[])
        };
        let own_log = format!("{label}.log");
        let control = run(&own_log);
        assert_eq!(
            control.status.code(),
            Some(0),
            "{label}: {}",
            String::from_utf8_lossy(&control.stderr)
        );
        assert!(!control.stdout.is_empty(), "{label}: rows");
        let named = dir.join(log_name);
        let before = fs::read(&named).unwrap_or_default();
        let out = run(log_name);
        assert_eq!(
            out.status.code(),
            Some(0),
            "{label}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(out.stdout, control.stdout, "{label}: stdout");
        assert_eq!(out.stderr, control.stderr, "{label}: stderr");
        let log = fs::read(dir.join(&own_log)).unwrap();
        assert_eq!(
            fs::read(&named).unwrap(),
            [before, log].concat(),
            "{label}: {log_name}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Line RG-F item F2f: the library API's inputs that its argv cannot name count as the command
/// line's do: the database of `Inputs::database` (the command line's `-db`) and what the strategy
/// of `Inputs::strategy` (`-import_search_strategy`) makes the run read (its import's names). A
/// `-logfile` naming a file of either database is refused before it is opened, and the file is
/// unchanged; a log of its own runs.
#[test]
fn the_library_apis_inputs_count_as_files_the_run_reads() {
    use losat::api::{read_inputs, run, validate, Error, Inputs, Program};
    let dir = fresh_dir("api_inputs");
    strategy_inputs(&dir, &["blastp.db.ss"], &["arch_sprot"]);
    let db = dir.join("tests/db_search/arch_sprot");
    let db_name = db.to_str().unwrap();
    // The strategy's database, named by the copy's whole path (the test's working directory is
    // the process's).
    let text = fs::read_to_string(dir.join("blastp.db.ss")).unwrap();
    assert!(text.contains("\"tests/db_search/arch_sprot\""));
    let text = text.replace("\"tests/db_search/arch_sprot\"", &format!("\"{db_name}\""));
    let run_with = |log: &Path, strategy: bool| -> Result<(), Error> {
        let search = validate(Program::Blastp, &["-logfile", log.to_str().unwrap()]).unwrap();
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        if strategy {
            let strategy = search.read_strategy(text.as_bytes())?;
            run(
                &search,
                Inputs::strategy(&strategy),
                &mut [("6", &mut report)],
                &mut diagnostics,
            )
        } else {
            let (queries, _) = read_inputs(&search, PROT_FASTA, b"").unwrap();
            run(
                &search,
                Inputs::database(&queries, db_name),
                &mut [("6", &mut report)],
                &mut diagnostics,
            )
        }
    };
    for file in ["arch_sprot.pin", "arch_sprot.psq"] {
        let log = dir.join("tests/db_search").join(file);
        let before = snapshot(&log);
        for strategy in [false, true] {
            let error = run_with(&log, strategy).unwrap_err();
            assert!(
                format!("{error:?}").contains("that is also an input file read by this run"),
                "{file} strategy {strategy}: {error:?}"
            );
            assert_eq!(snapshot(&log), before, "{file} strategy {strategy}");
        }
    }
    for strategy in [false, true] {
        let log = dir.join(format!("api_{strategy}.log"));
        run_with(&log, strategy).unwrap();
        assert!(log.is_file(), "strategy {strategy}");
    }
    // A PSSM or alignment query is a file that the run reads, as the command line's `-in_pssm`
    // and `-in_msa` (the call's words, `Search::words`); the query and subject records are in
    // memory, whatever names they are shown with (`Inputs::named`), so a `-logfile` of those names
    // is no input of the run (line WQA D40 review r6, M1-r6).
    let records = dir.join("records.fa");
    fs::write(&records, PROT_FASTA).unwrap();
    let records_name = records.to_str().unwrap();
    let pssm_run = |log: &Path, msa: bool| -> Result<(), Error> {
        let search = validate(Program::Psiblast, &["-logfile", log.to_str().unwrap()]).unwrap();
        let (_, subjects) = read_inputs(&search, PROT_FASTA, PROT_FASTA).unwrap();
        let inputs = match msa {
            true => Inputs::msa(log, &subjects),
            false => Inputs::pssm(log, &subjects),
        };
        let mut report = Vec::new();
        run(&search, inputs, &mut [("6", &mut report)], &mut Vec::new())
    };
    for msa in [false, true] {
        let before = snapshot(&records);
        let error = pssm_run(&records, msa).unwrap_err();
        assert!(
            format!("{error:?}").contains("that is also an input file read by this run"),
            "msa {msa}: {error:?}"
        );
        assert_eq!(snapshot(&records), before, "msa {msa}");
    }
    let search = validate(Program::Blastp, &["-logfile", records_name]).unwrap();
    let (queries, subjects) = read_inputs(&search, PROT_FASTA, PROT_FASTA).unwrap();
    for (query_name, subject_name) in [(records_name, "s"), ("q", records_name)] {
        let mut report = Vec::new();
        run(
            &search,
            Inputs::new(&queries, &subjects).named(query_name, subject_name),
            &mut [("6", &mut report)],
            &mut Vec::new(),
        )
        .unwrap_or_else(|error| panic!("{query_name} {subject_name}: {error:?}"));
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI blast_formatter 2.17.0 (rv3/p-fifo, 2026-11-29): `-archive` read from a pipe with
// `-logfile` formats the archive (exit 0, its report); the `-logfile` check reads only a regular
// archive file, so the run reads the pipe once.
#[cfg(unix)]
#[test]
fn a_blast_formatter_archive_from_a_pipe_is_read_by_the_run_with_a_logfile() {
    use std::io::Write;
    use std::process::Stdio;
    let dir = fresh_dir("d26-archive-pipe");
    // Not `NUCL_FASTA`, whose repeat DUST masks: the search finds its self hit, so the report has a
    // line to compare.
    fs::write(
        dir.join("in.fa"),
        b">seq1\nATGGCAATCGTACCGGATTCAGGCTTAACGTTGCAAGTCCGATTGGCATCGAATGCCTAGGTACCATGAATTCGCGTAGGCTA\n",
    )
    .unwrap();
    let ok = |args: &[&str]| {
        let out = run_in(&dir, args, &[]);
        assert_eq!(
            out.status.code(),
            Some(0),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        out.stdout
    };
    ok(&[
        "makeblastdb",
        "-in",
        "in.fa",
        "-dbtype",
        "nucl",
        "-out",
        "nd",
    ]);
    ok(&[
        "blastn", "-query", "in.fa", "-db", "nd", "-outfmt", "11", "-out", "a.asn",
    ]);
    let report = ok(&["blast_formatter", "-archive", "a.asn", "-outfmt", "6"]);
    assert!(!report.is_empty());
    let archive = fs::read(dir.join("a.asn")).unwrap();
    let mut cmd = Command::new(BIN);
    cmd.current_dir(&dir)
        .args([
            "blast_formatter",
            "-archive",
            "/dev/stdin",
            "-outfmt",
            "6",
            "-logfile",
            "run.log",
        ])
        .env_remove("NCBI_CONFIG_PATH")
        .env_remove("BLAST_USAGE_REPORT")
        .env_remove("BLASTDB");
    empty_home(&mut cmd, &dir);
    cmd.stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = cmd.spawn().unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || {
        // The run may stop reading early; a closed pipe is its answer, not the test's.
        let _ = stdin.write_all(&archive);
    });
    let out = child.wait_with_output().unwrap();
    writer.join().unwrap();
    assert_eq!(
        out.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(out.stdout, report);
    assert!(
        !fs::read_to_string(dir.join("run.log"))
            .unwrap_or_default()
            .contains("Invalid input format"),
        "run.log"
    );
    let _ = fs::remove_dir_all(&dir);
}

/// The file that blastdb_aliastool leaves where `-logfile` names the GI list `list` that it
/// converts a text list to and does not read back, `log` being the run's log (its first line the
/// conversion's): the list goes to its stream four or eight bytes a write, and the stream's file
/// buffer writes 8192 bytes at a time once 8191 are held; the run posts its line while the stream
/// still holds the rest, then the stream closes and writes the rest at its place, over the start
/// of the line, and the run's later lines go to the end of the file. NCBI BLAST+ 2.17.0 does this
/// (WQA D26 review r8 M1, L1; probes fix-d26/r8 and r9 of line WQA, with 1 and 2047 GIs).
fn list_over_log(list: &[u8], log: &[u8]) -> Vec<u8> {
    const BUFSIZ: usize = 8192;
    let (flushed, held) = list.split_at(list.len() - list.len() % BUFSIZ);
    let line_end = log
        .iter()
        .position(|&byte| byte == b'\n')
        .map_or(log.len(), |at| at + 1);
    let (line, rest) = log.split_at(line_end);
    let mut over = line.to_vec();
    if over.len() < held.len() {
        over.resize(held.len(), 0);
    }
    over[..held.len()].copy_from_slice(held);
    [flushed, &over, rest].concat()
}

#[test]
fn a_logfile_naming_the_converted_gi_list_gets_ncbis_bytes() {
    // WQA D26 review r8 M1, L1 (WQA DECISIONS 111): a run that writes the GI list that it converts
    // and does not read it back (its databases or list file do not open, it has none, or it reads
    // the list back from the folder of an `-out` in a folder: `sub/sub/made.n.gil`) is not refused;
    // the `-logfile` that names the list gets NCBI's bytes. Each row runs twice in the same folder:
    // with `other.log`, which gives the list and the log, then with `-logfile` naming the list.
    let base = fresh_dir("d26-converted-inputs");
    fs::write(
        base.join("db.fa"),
        b">gi|1001|gb|AB000001.1| t\nACGTACGTACGTAAACCCGGGTTTACGTACGTAC\n",
    )
    .unwrap();
    let made = run_in(
        &base,
        &[
            "makeblastdb",
            "-in",
            "db.fa",
            "-dbtype",
            "nucl",
            "-parse_seqids",
            "-out",
            "v",
        ],
        &[],
    );
    assert_eq!(made.status.code(), Some(0), "{made:?}");
    fs::write(base.join("g.txt"), b"1001\n").unwrap();
    let many: String = (1..=2047).map(|gi| format!("{gi}\n")).collect();
    fs::write(base.join("g2047.txt"), many).unwrap();
    fs::write(base.join("bad.txt"), b"nosuch\n").unwrap();
    fs::write(base.join("empty.txt"), b"").unwrap();
    let inputs: Vec<PathBuf> = fs::read_dir(&base)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect();
    let alias = ["-dbtype", "nucl", "-title", "t", "-out", "made"];
    let rows: Vec<(&str, Vec<&str>, &str)> = vec![
        (
            "r1",
            [&["-dblist", "nosuch", "-gilist", "g.txt"][..], &alias].concat(),
            "made.n.gil",
        ),
        (
            "r2",
            [&["-dblist_file", "bad.txt", "-gilist", "g.txt"][..], &alias].concat(),
            "made.n.gil",
        ),
        (
            "r3",
            [&["-db", "nosuch", "-gilist", "g.txt"][..], &alias].concat(),
            "made.n.gil",
        ),
        (
            "r4",
            [
                &["-dblist_file", "none.txt", "-gilist", "g.txt"][..],
                &alias,
            ]
            .concat(),
            "made.n.gil",
        ),
        (
            "r5",
            [
                &["-dblist_file", "empty.txt", "-gilist", "g.txt"][..],
                &alias,
            ]
            .concat(),
            "made.n.gil",
        ),
        (
            "r6",
            [&["-gilist", "g.txt"][..], &alias].concat(),
            "made.n.gil",
        ),
        (
            "r7",
            vec![
                "-dblist", "v", "-gilist", "g.txt", "-dbtype", "nucl", "-title", "t", "-out",
                "sub/made",
            ],
            "sub/made.n.gil",
        ),
        (
            "n5p",
            vec!["-gilist", "g.txt", "-out", "made"],
            "made.p.gil",
        ),
        (
            "n7",
            vec!["-gi_file_in", "g.txt", "-gi_file_out", "o.gil"],
            "o.gil",
        ),
        ("n8", vec!["-gi_file_in", "g.txt"], "g.txt.bgl"),
        (
            "b1",
            vec!["-gi_file_in", "g2047.txt", "-gi_file_out", "o.gil"],
            "o.gil",
        ),
        (
            "b2",
            [&["-dblist", "nosuch", "-gilist", "g2047.txt"][..], &alias].concat(),
            "made.n.gil",
        ),
    ];
    let mut files = Vec::new();
    for (row, words, list) in &rows {
        let dir =
            std::env::temp_dir().join(format!("losat-d26-converted-{row}-{}", std::process::id()));
        let fresh = || {
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(dir.join("sub")).unwrap();
            for input in &inputs {
                fs::copy(input, dir.join(input.file_name().unwrap())).unwrap();
            }
        };
        let run = |log: &str| {
            let args = [
                &["blastdb_aliastool"][..],
                &words[..],
                &["-logfile", log][..],
            ]
            .concat();
            run_in(&dir, &args, &[])
        };
        fresh();
        let apart = run("other.log");
        let (written, log) = (
            fs::read(dir.join(list)).unwrap(),
            fs::read(dir.join("other.log")).unwrap(),
        );
        fresh();
        let over = run(list);
        let label = format!("{row} {words:?}");
        let stderr = String::from_utf8_lossy(&over.stderr);
        assert_eq!(over.status.code(), apart.status.code(), "{label}: {stderr}");
        assert!(!stderr.contains("-logfile file"), "{label}: {stderr}");
        let file = fs::read(dir.join(list)).unwrap();
        assert_eq!(file, list_over_log(&written, &log), "{label}");
        files.push((*row, file));
        let _ = fs::remove_dir_all(&dir);
    }
    // NCBI 2.17.0 (probe cases n5p, n7 of fix-d26/r8): the 12 bytes of the list over
    // "Converted 1 ", the rest of the line after them.
    let list = [0xFF, 0xFF, 0xFF, 0xFF, 0, 0, 0, 1, 0, 0, 0x03, 0xE9];
    let ncbi = |rest: &[u8]| [&list[..], rest].concat();
    for (row, file) in &files {
        match *row {
            "n5p" => assert_eq!(
                file,
                &ncbi(b"GIs from g.txt to binary format in made.p.gil\n")
            ),
            "n7" | "n8" => assert_eq!(file, &ncbi(b"GIs into binary GI file\n"), "{row}"),
            "b1" => assert_eq!(
                file.len(),
                8192 + "Converted 2047 GIs into binary GI file\n".len()
            ),
            _ => {}
        }
    }
    let _ = fs::remove_dir_all(&base);
}

#[test]
fn id_isam_half_pair_and_output_db_logfile_rules() {
    let dir = fresh_dir("id_isam_half_pair");
    // Build a version 4 nucleotide DB with no GIs (`gnl|x|n0..n2`) and one with GIs (`gi|1001|...`).
    let nogi_fa = dir.join("nogi.fa");
    fs::write(
        &nogi_fa,
        b">gnl|x|n0 seq0\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n\
          >gnl|x|n1 seq1\nTGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA\n",
    )
    .unwrap();
    let gi_fa = dir.join("gi.fa");
    fs::write(
        &gi_fa,
        b">gi|1001|gb|AA1001.1| seq0\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n\
          >gi|1002|gb|AA1002.1| seq1\nTGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA\n",
    )
    .unwrap();
    let query = dir.join("q.fa");
    fs::write(
        &query,
        b">q\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    )
    .unwrap();

    for (fa, out) in [("nogi.fa", "h4"), ("gi.fa", "gi4")] {
        let mk = run_in(
            &dir,
            &[
                "makeblastdb",
                "-in",
                fa,
                "-dbtype",
                "nucl",
                "-parse_seqids",
                "-blastdb_version",
                "4",
                "-out",
                out,
            ],
            &[],
        );
        assert_eq!(mk.status.code(), Some(0), "makeblastdb {out}");
    }
    // Remove `h4.nsd` so `h4` has a string-ISAM half pair (index present, data absent).
    fs::remove_file(dir.join("h4.nsd")).unwrap();

    let assert_refused = |args: &[&str], label: &str| {
        let out = run_in(&dir, args, &[]);
        assert_eq!(out.status.code(), Some(1), "{label}: expected refusal");
        assert!(
            String::from_utf8_lossy(&out.stderr)
                .contains("that is also an input file read by this run"),
            "{label}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    };
    // The half-pair refusals (string, GI, TI; search, `-entry`, `blastdbcheck`) and the runs that
    // are let through (absent pairs, a kind the run does not look up) are the byte rows of
    // `id_isam_logfile_rows_equal_ncbi_or_are_refused`.
    // `blastdbcmd -db h4 -entry gnl|x|n0` cannot resolve any OID from `h4` (its string index has no
    // `h4.nsd`, so it is not opened; NCBI BLAST+ 2.17.0 opens only `h4.nin` there, the probe row
    // `n4-onlysi-gnl` of line WQA D41), so neither `h4.nsi` nor `h4.nhr`/`h4.nsq` is refused: the
    // run ends as NCBI's, exit status 1 with the two lines of an entry not found appended to the
    // log (the lines of NCBI's log in fixture row `n4-str-I0-entry`, for this id) and nothing on
    // the standard streams.
    for file in ["h4.nsi", "h4.nhr", "h4.nsq"] {
        let copy = fresh_dir(&format!("half4_entry_{file}"));
        for entry in fs::read_dir(&dir).unwrap() {
            let entry = entry.unwrap();
            if entry.file_type().unwrap().is_file() {
                fs::copy(entry.path(), copy.join(entry.file_name())).unwrap();
            }
        }
        let mut log = fs::read(copy.join(file)).unwrap();
        let out = run_in(
            &copy,
            &[
                "blastdbcmd",
                "-db",
                "h4",
                "-entry",
                "gnl|x|n0",
                "-logfile",
                file,
            ],
            &[],
        );
        assert_eq!(
            (
                out.status.code(),
                out.stdout.as_slice(),
                out.stderr.as_slice()
            ),
            (Some(1), &b""[..], &b""[..]),
            "half4-entry {file}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        log.extend_from_slice(
            b"Error: [blastdbcmd] Entry not found: gnl|x|n0\n\
              Error: [blastdbcmd] Entry or entries not found in BLAST database\n",
        );
        assert!(
            fs::read(copy.join(file)).unwrap() == log,
            "half4-entry {file}: the log is the file's bytes and the two lines"
        );
        let _ = fs::remove_dir_all(&copy);
    }

    // Repeat filtering (`-filtering_db h4` with `h4.nsd` absent) runs (exit status 0, no
    // `-logfile`): a regression test of an intermediate head of line WQA D41 that stopped here
    // (exit status only). That the repeat search opens no id index of the filter database is the
    // test `titles_are_read_without_the_seqid_lookup` of
    // `blastn/blast_engine/database_tests.rs`, and its bytes against NCBI's with a half pair named
    // by `-logfile` are the row `n5-filt-halfpair-nsd` of
    // `id_isam_logfile_rows_equal_ncbi_or_are_refused`.
    let repeat = run_in(
        &dir,
        &[
            "blastn",
            "-db",
            "gi4",
            "-query",
            "q.fa",
            "-filtering_db",
            "h4",
            "-outfmt",
            "6",
        ],
        &[],
    );
    assert_eq!(
        repeat.status.code(),
        Some(0),
        "filtering_db h4: {}",
        String::from_utf8_lossy(&repeat.stderr)
    );

    // The exception of the repeat search: an id list of the filter database's alias files (`GILIST`
    // of `fa` over `g2` here) is mapped to the database's sequences through the GI index when the
    // database is opened, so `-logfile g2.nni` is refused with `fa` as the filter database (and
    // leaves `g2.nni` as it was), and runs with `g2` itself, whose repeat search looks up no id
    // (NCBI BLAST+ 2.17.0 opens no `.nni` there).
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:457-462
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2501-2550
    let mk = run_in(
        &dir,
        &[
            "makeblastdb",
            "-in",
            "gi.fa",
            "-dbtype",
            "nucl",
            "-parse_seqids",
            "-blastdb_version",
            "4",
            "-out",
            "g2",
        ],
        &[],
    );
    assert_eq!(mk.status.code(), Some(0), "makeblastdb g2");
    fs::write(dir.join("g.txt"), b"1001\n").unwrap();
    let gil = run_in(
        &dir,
        &[
            "blastdb_aliastool",
            "-gi_file_in",
            "g.txt",
            "-gi_file_out",
            "g.gil",
        ],
        &[],
    );
    assert_eq!(gil.status.code(), Some(0), "blastdb_aliastool g.gil");
    fs::write(dir.join("fa.nal"), "TITLE fa\nDBLIST g2\nGILIST g.gil\n").unwrap();
    let nni = fs::read(dir.join("g2.nni")).unwrap();
    let filtered = |filter: &'static str| {
        [
            "blastn",
            "-db",
            "gi4",
            "-query",
            "q.fa",
            "-filtering_db",
            filter,
            "-outfmt",
            "6",
            "-logfile",
            "g2.nni",
        ]
    };
    assert_refused(&filtered("fa"), "filtering_db fa (GILIST), -logfile g2.nni");
    assert!(
        fs::read(dir.join("g2.nni")).unwrap() == nni,
        "filtering_db fa: g2.nni changed"
    );
    let plain = run_in(&dir, &filtered("g2"), &[]);
    assert_eq!(
        plain.status.code(),
        Some(0),
        "filtering_db g2, -logfile g2.nni: {}",
        String::from_utf8_lossy(&plain.stderr)
    );

    // `makeblastdb` refuses `-logfile <out>.nal` and `-logfile index.alx`.
    for log in ["mk.nal", "index.alx"] {
        assert_refused(
            &[
                "makeblastdb",
                "-in",
                "nogi.fa",
                "-dbtype",
                "nucl",
                "-out",
                "mk",
                "-logfile",
                log,
            ],
            log,
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

/// `tests/fixtures/logfile_id_isam`: rows of NCBI BLAST+ 2.17.0 runs frozen with the databases of
/// `db/` (README.md of the directory).
fn id_isam_fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/logfile_id_isam")
}

/// Builds the run directory of a row of `cases.tsv`: the files of `db/<form>/`, then the row's edits
/// (`rm:<file>`, `add:<file>=<path under db/>`, `filt:<form>` = the database files of `db/<form>/` in
/// `f/`, `frm:<file>` = delete `f/<file>`).
fn prepare_id_isam_row(fix: &Path, form: &str, edits: &str, run: &Path) {
    for entry in fs::read_dir(fix.join("db").join(form)).unwrap() {
        let entry = entry.unwrap();
        fs::copy(entry.path(), run.join(entry.file_name())).unwrap();
    }
    if edits == "-" {
        return;
    }
    for edit in edits.split(';') {
        let (op, arg) = edit.split_once(':').unwrap();
        match op {
            "rm" => fs::remove_file(run.join(arg)).unwrap(),
            "add" => {
                let (dst, src) = arg.split_once('=').unwrap();
                fs::copy(fix.join("db").join(src), run.join(dst)).unwrap();
            }
            "filt" => {
                fs::create_dir_all(run.join("f")).unwrap();
                for entry in fs::read_dir(fix.join("db").join(arg)).unwrap() {
                    let entry = entry.unwrap();
                    if entry.file_name().to_string_lossy().starts_with("db.") {
                        fs::copy(entry.path(), run.join("f").join(entry.file_name())).unwrap();
                    }
                }
            }
            "frm" => fs::remove_file(run.join("f").join(arg)).unwrap(),
            _ => panic!("unknown edit {edit}"),
        }
    }
}

/// Every file under `dir` (relative path, bytes), to see that a refused run changed nothing.
fn id_isam_tree(dir: &Path) -> Vec<(String, Vec<u8>)> {
    fn walk(base: &Path, at: &Path, out: &mut Vec<(String, Vec<u8>)>) {
        for entry in fs::read_dir(at).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                walk(base, &path, out);
            } else {
                let rel = path.strip_prefix(base).unwrap().display().to_string();
                out.push((rel, fs::read(&path).unwrap()));
            }
        }
    }
    let mut out = Vec::new();
    walk(dir, dir, &mut out);
    out.sort();
    out
}

/// D41 (WQA DECISIONS 78) against NCBI BLAST+ 2.17.0's frozen bytes. The log takes the name of an
/// id-ISAM file; NCBI opens the log first, so a run that looks that kind of id up reads its own log
/// as the index (the probe of I-D41a/b: SIGSEGV, or a wrong answer). `class same` rows (the pair is
/// absent on both sides or the run never looks that kind up, `-filtering_db`'s repeat search, the
/// log elsewhere, blastn's `db.pin`/`db.pal`): the row's runs (run 1 makes the log, run 2
/// appends) give NCBI's exit status, standard output, standard error and log bytes. `class refuse`
/// rows (a half pair of the kind the run looks up, or a file of a complete pair that the run reads
/// as the index, such as the string index after a bare number misses the GI index, DECISIONS 166):
/// LOSAT exits 1 with the self-reference refusal and changes nothing in the run directory, in each
/// run. `class own` rows (a half pair of a kind that NCBI's `blastn` or `psiblast` looks its hits up
/// in, which ends it with SIGSEGV; LOSAT's writes a hit from its own record and opens no index):
/// LOSAT gives what NCBI gives for the same search with the log elsewhere (`n4-ti-I0-search`;
/// psiblast's rows are those of blastp's `p4-ti-P-search`).
#[test]
fn id_isam_logfile_rows_equal_ncbi_or_are_refused() {
    let fix = id_isam_fixture();
    let cases = fs::read_to_string(fix.join("cases.tsv")).unwrap();
    let mut same = 0;
    let mut refused = 0;
    let mut own = 0;
    for line in cases.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let (id, class, form, edits, argv) = (f[0], f[1], f[2], f[3], f[4]);
        let runs: usize = f[5].parse().unwrap();
        let dir = fresh_dir(&format!("id-isam-{id}"));
        let run = canonical(&dir);
        prepare_id_isam_row(&fix, form, edits, &run);
        let words: Vec<&str> = argv.split(' ').collect();
        let log = words[words.iter().position(|w| *w == "-logfile").unwrap() + 1];
        let ncbi = fix.join("ncbi").join(id);
        let ncbi_rcs: Vec<i32> = fs::read_to_string(ncbi.join("rc"))
            .unwrap()
            .split_whitespace()
            .map(|n| n.parse().unwrap())
            .collect();
        let mask = |bytes: &[u8]| -> Vec<u8> {
            let text = run.display().to_string();
            let mut out = Vec::new();
            let mut at = 0;
            while at < bytes.len() {
                if bytes[at..].starts_with(text.as_bytes()) {
                    out.extend_from_slice(b"<RUN>");
                    at += text.len();
                } else {
                    out.push(bytes[at]);
                    at += 1;
                }
            }
            out
        };
        // NCBI's frozen bytes with the paths in the run's folder written as on the platform
        // (`ncbi_windows_paths::ncbi_paths_on_windows`: `<RUN>\db` on Windows).
        let want_on_platform = |want: Vec<u8>| -> String {
            let text = String::from_utf8_lossy(&want);
            if cfg!(windows) {
                ncbi_paths_on_windows(&text, &["<RUN>"])
            } else {
                text.into_owned()
            }
        };
        for n in 1..=runs {
            let before = id_isam_tree(&run);
            let out = run_in(&run, &words, &[]);
            let label = format!("{id} run {n}");
            match class {
                "same" => {
                    assert_eq!(
                        out.status.code(),
                        Some(ncbi_rcs[n - 1]),
                        "{label}: exit status; stderr={}",
                        String::from_utf8_lossy(&out.stderr)
                    );
                    for (what, got) in [("out", &out.stdout), ("err", &out.stderr)] {
                        let want = fs::read(ncbi.join(format!("{what}{n}"))).unwrap();
                        assert_eq!(
                            String::from_utf8_lossy(&mask(got)),
                            want_on_platform(want),
                            "{label}: standard {what}"
                        );
                    }
                    let made = run.join(log);
                    match fs::read(ncbi.join(format!("log{n}"))) {
                        Ok(want) => assert_eq!(
                            String::from_utf8_lossy(&mask(&fs::read(&made).unwrap())),
                            want_on_platform(want),
                            "{label}: the log {log}"
                        ),
                        Err(_) => assert!(!made.exists(), "{label}: {log} was made"),
                    }
                    same += 1;
                }
                "refuse" => {
                    let err = String::from_utf8_lossy(&out.stderr);
                    assert_eq!(out.status.code(), Some(1), "{label}: {err}");
                    assert!(
                        err.contains(&format!(
                            "a -logfile file '{log}' that is also an input file read by this run"
                        )),
                        "{label}: {err}"
                    );
                    assert!(out.stdout.is_empty(), "{label}: standard output");
                    assert!(
                        id_isam_tree(&run) == before,
                        "{label}: the run directory changed"
                    );
                    refused += 1;
                }
                "own" => {
                    let err = String::from_utf8_lossy(&out.stderr);
                    assert_eq!(out.status.code(), Some(0), "{label}: {err}");
                    assert!(err.is_empty(), "{label}: {err}");
                    let elsewhere = match words[0] {
                        "psiblast" => "p4-ti-P-search",
                        _ => "n4-ti-I0-search",
                    };
                    let elsewhere = fix.join("ncbi").join(elsewhere).join("out1");
                    assert_eq!(
                        String::from_utf8_lossy(&mask(&out.stdout)),
                        want_on_platform(fs::read(elsewhere).unwrap()),
                        "{label}: standard output"
                    );
                    own += 1;
                }
                other => panic!("{id}: unknown class {other}"),
            }
        }
        let _ = fs::remove_dir_all(&dir);
    }
    // The count keeps a row dropped from the loop (or a changed header) from passing unseen.
    assert_eq!((same, refused, own), (38, 16, 6), "runs made");
}

// `blastdbcmd -list` with a `-list_outfmt` letter that opens the databases it lists,
// `blastdbcheck -dir` and blastdbcmd's default `-db` (`nr`) read the files of the databases they
// find: a `-logfile` that names one is refused before the log is opened. The default `%f %p`
// opens none: the file is then the run's log. A new `-logfile` that the walk takes as a database
// (NCBI 2.17.0 makes the log before the walk) is refused where a letter opens it, and is not
// made; with `%f %p` the run lists it.
#[test]
fn a_logfile_that_a_directory_walk_or_the_default_database_reads_is_refused() {
    let dir = fresh_dir("d40-walk");
    fs::create_dir_all(dir.join("T")).unwrap();
    fs::write(dir.join("prot.fa"), PROT_FASTA).unwrap();
    let build = run_in(
        &dir,
        &[
            "makeblastdb",
            "-in",
            "prot.fa",
            "-dbtype",
            "prot",
            "-out",
            "T/p1",
            "-logfile",
            "mk.log",
        ],
        &[],
    );
    assert_eq!(
        build.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&build.stderr)
    );
    fs::write(dir.join("nr.pal"), b"TITLE nr\nDBLIST T/p1\n").unwrap();
    let pin = dir.join("T").join("p1.pin");
    let pin_snap = snapshot(&pin);
    let pal = dir.join("nr.pal");
    let pal_snap = snapshot(&pal);
    let rows: [(&[&str], &Path, &(Vec<u8>, SystemTime), &str); 3] = [
        (
            &[
                "blastdbcmd",
                "-list",
                "T",
                "-list_outfmt",
                "%t",
                "-logfile",
                "T/p1.pin",
            ],
            &pin,
            &pin_snap,
            "blastdbcmd -list T -list_outfmt %t",
        ),
        (
            &["blastdbcheck", "-dir", "T", "-logfile", "T/p1.pin"],
            &pin,
            &pin_snap,
            "blastdbcheck -dir T",
        ),
        (
            &["blastdbcmd", "-entry", "all", "-logfile", "nr.pal"],
            &pal,
            &pal_snap,
            "blastdbcmd -entry all (default -db nr)",
        ),
    ];
    for (args, path, snap, label) in rows {
        let out = run_in(&dir, args, &[]);
        assert_refused_and_unchanged(&out, &[(path, snap)], label);
    }
    let out = run_in(
        &dir,
        &["blastdbcmd", "-list", "T", "-logfile", "T/p1.pin"],
        &[],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(0), "blastdbcmd -list T: {stderr}");
    assert!(
        !stderr.contains("-logfile file"),
        "blastdbcmd -list T: {stderr}"
    );
    let new = dir.join("T").join("new.pal");
    let label = "blastdbcmd -list T -list_outfmt %t -logfile T/new.pal";
    let out = run_in(
        &dir,
        &[
            "blastdbcmd",
            "-list",
            "T",
            "-list_outfmt",
            "%t",
            "-logfile",
            "T/new.pal",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out, &[], label);
    assert!(!new.exists(), "{label}: T/new.pal was made");
    let label = "blastdbcmd -list T -logfile T/new.pal";
    let out = run_in(
        &dir,
        &["blastdbcmd", "-list", "T", "-logfile", "T/new.pal"],
        &[],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(0), "{label}: {stderr}");
    let stdout = String::from_utf8_lossy(&out.stdout);
    // NCBI reference (598d8ae6): c++/include/corelib/ncbifile.hpp:3043-3049
    // NCBI's walk of `T` (`FindFilesInDir`) names each database `T` joined to it with the
    // separator of the platform (`AddTrailingPathSeparator`): `T\new` on Windows.
    let sep = std::path::MAIN_SEPARATOR;
    for name in ["new", "p1"] {
        let line = format!("T{sep}{name} Protein");
        assert!(stdout.lines().any(|got| got == line), "{label}: {stdout}");
    }
    assert!(new.exists(), "{label}: T/new.pal was not made");
    let _ = fs::remove_dir_all(&dir);
}

// Where the program's reader ends the run (NCBI 2.17.0; an argument
// error, `-h`), the run reads no input, so a -logfile that names one is not refused: the argument
// error goes to the file, as NCBI's does, and `-h` writes the usage and leaves the file as it was.
#[test]
fn a_logfile_of_a_command_line_that_the_reader_ends_is_the_run_s_log() {
    let dir = fresh_dir("d40-reader");
    fs::create_dir_all(dir.join("T")).unwrap();
    fs::write(dir.join("prot.fa"), PROT_FASTA).unwrap();
    let build = run_in(
        &dir,
        &[
            "makeblastdb",
            "-in",
            "prot.fa",
            "-dbtype",
            "prot",
            "-out",
            "T/p1",
        ],
        &[],
    );
    assert_eq!(
        build.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&build.stderr)
    );
    let pin = dir.join("T").join("p1.pin");
    let rows: [&[&str]; 2] = [
        &[
            "blastdbcmd",
            "-list",
            "T",
            "-list_outfmt",
            "%t",
            "-dbtype",
            "bogus",
            "-logfile",
            "T/p1.pin",
        ],
        &[
            "blastdbcheck",
            "-dir",
            "T",
            "-dbtype",
            "bogus",
            "-logfile",
            "T/p1.pin",
        ],
    ];
    for args in rows {
        let before = fs::read(&pin).unwrap();
        let out = run_in(&dir, args, &[]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{args:?}: {stderr}");
        assert!(!stderr.contains("-logfile file"), "{args:?}: {stderr}");
        let after = fs::read(&pin).unwrap();
        assert!(after.starts_with(&before), "{args:?}");
        let appended = String::from_utf8_lossy(&after[before.len()..]);
        assert!(appended.contains("\"dbtype\""), "{args:?}: {appended}");
    }
    fs::write(dir.join("q.fa"), PROT_FASTA).unwrap();
    fs::write(dir.join("nr.pal"), b"TITLE nr\nDBLIST T/p1\n").unwrap();
    let rows: [(&[&str], &str); 2] = [
        (
            &["blastp", "-h", "-query", "q.fa", "-logfile", "q.fa"],
            "q.fa",
        ),
        (&["blastdbcmd", "-h", "-logfile", "nr.pal"], "nr.pal"),
    ];
    for (args, name) in rows {
        let path = dir.join(name);
        let snap = snapshot(&path);
        let out = run_in(&dir, args, &[]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(0), "{args:?}: {stderr}");
        assert!(
            String::from_utf8_lossy(&out.stdout).starts_with("USAGE"),
            "{args:?}"
        );
        assert_eq!(snapshot(&path), snap, "{args:?}");
    }
    let _ = fs::remove_dir_all(&dir);
}

// `-dryrun` of a program that keeps NCBI's (NCBI 2.17.0)
// default `DryRun` reads no input after the reader, so a -logfile that names one is the run's log:
// exit status 0, no output, the file as it was.
#[test]
fn a_logfile_of_a_dry_run_that_reads_nothing_is_the_run_s_log() {
    let dir = fresh_dir("d40-dryrun");
    fs::create_dir_all(dir.join("T")).unwrap();
    fs::write(dir.join("q.fa"), PROT_FASTA).unwrap();
    let build = run_in(
        &dir,
        &[
            "makeblastdb",
            "-in",
            "q.fa",
            "-dbtype",
            "prot",
            "-out",
            "T/p1",
        ],
        &[],
    );
    assert_eq!(
        build.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&build.stderr)
    );
    let rows: [(&[&str], &str); 2] = [
        (
            &[
                "blastp", "-query", "q.fa", "-db", "T/p1", "-dryrun", "-logfile", "q.fa",
            ],
            "q.fa",
        ),
        (
            &[
                "blastdbcmd",
                "-list",
                "T",
                "-list_outfmt",
                "%t",
                "-dryrun",
                "-logfile",
                "T/p1.pin",
            ],
            "T/p1.pin",
        ),
    ];
    for (args, name) in rows {
        let path = dir.join(name);
        let snap = snapshot(&path);
        let out = run_in(&dir, args, &[]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(0), "{args:?}: {stderr}");
        assert!(
            out.stdout.is_empty() && out.stderr.is_empty(),
            "{args:?}: {stderr}"
        );
        assert_eq!(snapshot(&path), snap, "{args:?}");
    }
    let _ = fs::remove_dir_all(&dir);
}

// A -gi_file_out that the reader (NCBI 2.17.0)
// cannot open (`fPreOpen`: a missing folder, a directory, the empty name) is an argument error,
// which ends the run before it reads -gi_file_in, so a -logfile that names that file is the run's
// log: exit status 1, the usage on the standard error (NCBI's G08 with its error in the log), and
// the error's two lines appended to the file.
#[test]
fn a_logfile_of_a_gi_file_out_that_cannot_be_made_is_the_run_s_log() {
    let dir = fresh_dir("d40-gi-out");
    fs::create_dir_all(dir.join("d")).unwrap();
    // NCBI's bytes in LOSAT's words (`losat::wording`: LOSAT's version, the error lines without
    // NCBI's exception class and code), for the standard error and the log alike.
    let losat_words = |ncbi: &[u8]| {
        String::from_utf8(losat::wording::losat_output_bytes(ncbi).into_owned()).unwrap()
    };
    let g08 = losat_words(
        &fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/blastdb_aliastool/ncbi/G08.err"),
        )
        .unwrap(),
    );
    let help = "Use '-help' to print detailed descriptions of command line arguments\n";
    let (usage, rest) = g08.split_at(g08.find(help).unwrap() + help.len());
    let rule = &rest[..rest.find('\n').unwrap() + 1];
    let stderr_want = format!(
        "{usage}Error in command-line arguments. See error logs for more details.\n{rule}\n"
    );
    let rows: [(&[&str], &str); 4] = [
        (
            &["-gi_file_in", "g.txt", "-gi_file_out", "nodir/o.bgl"],
            ":  `nodir/o.bgl'",
        ),
        (
            &["-gi_file_out", "nodir/o.bgl", "-gi_file_in", "g.txt"],
            ":  `nodir/o.bgl'",
        ),
        (&["-gi_file_in", "g.txt", "-gi_file_out", "d"], ":  `d'"),
        (&["-gi_file_in", "g.txt", "-gi_file_out", ""], ""),
    ];
    for (line, quoted) in rows {
        fs::write(dir.join("g.txt"), b"1\n2\n3\n").unwrap();
        let mut args = vec!["blastdb_aliastool"];
        args.extend_from_slice(line);
        args.extend(["-logfile", "g.txt"]);
        let out = run_in(&dir, &args, &[]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{line:?}: {stderr}");
        assert!(out.stdout.is_empty(), "{line:?}");
        assert_eq!(stderr, stderr_want, "{line:?}");
        let message = format!("Argument \"gi_file_out\". File is not accessible{quoted}");
        let ncbi_log =
            format!("1\n2\n3\nError: {message}\nError:  (CArgException::eNoFile) {message}\n");
        assert_eq!(
            String::from_utf8_lossy(&fs::read(dir.join("g.txt")).unwrap()),
            losat_words(ncbi_log.as_bytes()),
            "{line:?}"
        );
        assert!(!dir.join("nodir").exists(), "{line:?}");
    }
    let _ = fs::remove_dir_all(&dir);
}

// Configuration load ending the run (NCBI 2.17.0): a
// `-conffile` that names no file ends the run after NCBI opened the -logfile and before the
// argument reader, so a -logfile that names one of the run's inputs is the run's log: NCBI's
// `Critical` line appended to it, nothing on the standard output and error, exit status 255,
// nothing else made.
#[test]
fn a_logfile_of_a_run_that_its_configuration_load_ends_is_the_run_s_log() {
    let dir = fresh_dir("d40-conf");
    fs::create_dir_all(dir.join("d")).unwrap();
    let rows: [(&[&str], &str); 5] = [
        (
            &[
                "blastp",
                "-query",
                "q.fa",
                "-subject",
                "q.fa",
                "-conffile",
                "missing.ini",
                "-logfile",
                "q.fa",
            ],
            "q.fa",
        ),
        (
            &[
                "blastp",
                "-query",
                "q.fa",
                "-subject",
                "q.fa",
                "-conffile",
                "d",
                "-logfile",
                "q.fa",
            ],
            "q.fa",
        ),
        (
            &[
                "dustmasker",
                "-in",
                "q.fa",
                "-conffile",
                "missing.ini",
                "-logfile",
                "q.fa",
            ],
            "q.fa",
        ),
        (
            &[
                "makeblastdb",
                "-in",
                "q.fa",
                "-dbtype",
                "prot",
                "-conffile",
                "missing.ini",
                "-logfile",
                "q.fa",
            ],
            "q.fa",
        ),
        (
            &[
                "blastdbcmd",
                "-db",
                "X",
                "-entry",
                "all",
                "-conffile",
                "missing.ini",
                "-logfile",
                "X.pal",
            ],
            "X.pal",
        ),
    ];
    for (args, log) in rows {
        fs::write(dir.join("q.fa"), b">q\nMKVLAAGIVALLLAAGCSS\n").unwrap();
        fs::write(dir.join("X.pal"), b"keep\n").unwrap();
        let before = fs::read(dir.join(log)).unwrap();
        let out = run_in(&dir, args, &[]);
        assert_eq!(
            (
                out.status.code(),
                String::from_utf8_lossy(&out.stdout),
                String::from_utf8_lossy(&out.stderr)
            ),
            (Some(255), "".into(), "".into()),
            "{args:?}"
        );
        let conffile = args[args.iter().position(|&word| word == "-conffile").unwrap() + 1];
        let mut want = before;
        want.extend_from_slice(
            format!("Critical: (106.23) Registry file \"{conffile}\" not found, aborting.\n")
                .as_bytes(),
        );
        assert_eq!(
            String::from_utf8_lossy(&fs::read(dir.join(log)).unwrap()),
            String::from_utf8_lossy(&want),
            "{args:?}"
        );
        let mut names: Vec<_> = fs::read_dir(&dir)
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .collect();
        names.sort();
        assert_eq!(names, ["X.pal", "d", "q.fa"], "{args:?}");
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The names in `dir`, sorted.
fn dir_names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

// Row D35-ARGSTOP (NCBI 2.17.0): a search that stops at an error of its options before it reads
// the files that they name (S1: `blastn -window_masker_taxid` with a taxid list reads the excluded
// `-no_taxid_expansion`; S3: an `-outfmt` out of range) reads none of them, so a -logfile that
// names one is the run's log: made where it is not there, opened to append where it is (the query
// here; WQA DECISIONS 269 (4)); NCBI's exit status, nothing on the standard output, nothing else
// made. NCBI's error goes where the program's run messages go
// (`ncbi_environment::run_messages_follow_log`; NCBI BLAST+ 2.17.0, line RG `E/SURVEY_E1.md` and
// line WQA-LOG's probe of these command lines, 2026-12-24): BLASTN writes it on the standard error
// (the frozen bytes of the case `winmask_blastn` with these arguments) and leaves the log as it
// was; TBLASTX writes it into the log, after what the file held (the frozen bytes of the
// `strategy` case `tblastx.sub.f99.out`), and nothing on the standard error.
#[test]
fn a_logfile_of_a_search_that_stops_at_its_options_is_the_run_s_log() {
    let dir = fresh_dir("d35-argstop");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let tfn = tests.join("db_search/taxfilter/tfn");
    let frozen = |case: &str| {
        temp_support::expected_losat_bytes(
            fs::read(tests.join(format!("fixtures/{case}.err"))).unwrap(),
        )
    };
    let query = tests.join("db_search/taxfilter/q.fna");
    let window_masker: &[&str] = &["-taxids", "9606", "-window_masker_taxid", "562"];
    let nothing: &[u8] = b"";
    for (program, case, options, outfmt, rc, into_log) in [
        (
            "blastn",
            "winmask_blastn/taxlist_taxids",
            window_masker,
            "6",
            1,
            false,
        ),
        (
            "blastn",
            "winmask_blastn/taxlist_bad_outfmt_first",
            window_masker,
            "99",
            255,
            false,
        ),
        (
            "tblastx",
            "strategy/tblastx.sub.f99.out",
            &[][..],
            "99",
            255,
            true,
        ),
    ] {
        let error = frozen(case);
        let (in_log, on_stderr) = if into_log {
            (&error[..], nothing)
        } else {
            (nothing, &error[..])
        };
        for (log, there) in [
            ("taxonomy4blast.sqlite3", false),
            ("taxdb.bti", false),
            ("q.fna", true),
        ] {
            fs::copy(&query, dir.join("q.fna")).unwrap();
            let before = if there {
                fs::read(dir.join(log)).unwrap()
            } else {
                Vec::new()
            };
            let mut args = vec![program, "-query", "q.fna", "-db", tfn.to_str().unwrap()];
            args.extend_from_slice(options);
            args.extend_from_slice(&["-outfmt", outfmt, "-logfile", log]);
            let out = run_in(&dir, &args, &[]);
            let label = format!("{case} -logfile {log}");
            assert_eq!(
                (
                    out.status.code(),
                    String::from_utf8_lossy(&out.stdout),
                    String::from_utf8_lossy(&out.stderr)
                ),
                (Some(rc), "".into(), String::from_utf8_lossy(on_stderr)),
                "{label}"
            );
            let mut expected = before;
            expected.extend_from_slice(in_log);
            assert_eq!(
                String::from_utf8_lossy(&fs::read(dir.join(log)).unwrap()),
                String::from_utf8_lossy(&expected),
                "{label}"
            );
            let mut names = vec![log.to_string(), "q.fna".to_string()];
            names.sort();
            names.dedup();
            assert_eq!(dir_names(&dir), names, "{label}");
            if !there {
                fs::remove_file(dir.join(log)).unwrap();
            }
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

// Row D35-ORD0 (NCBI 2.17.0, I-D35f): `blastdbcmd` on a version 4 volume stops at the lookup of
// `gnl|BL_ORD_ID|0` (`CObject_id::GetId()`, rc 1) before it writes a sequence where the id comes
// first or the batch is looked up whole (`-entry_batch` without `-get_dups`), and opens no
// `taxdb.bti`: a -logfile of that name is the run's log, with NCBI's error in LOSAT's words. The
// batch file, which the run reads, is still refused.
#[test]
fn a_logfile_of_blastdbcmd_stopped_at_ordinal_id_zero_is_the_run_s_log() {
    let dir = fresh_dir("d35-ord0");
    let g4 = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist/g4");
    let g4 = g4.to_str().unwrap();
    let ord0 = "gnl|BL_ORD_ID|0";
    let want = "Error: [blastdbcmd] Invalid choice selection: NCBI-General::Object-id.str \
                (expected id)\n";
    let rows: [(String, &[&str]); 4] = [
        (format!("{ord0}\nP20106\n"), &["-entry_batch", "ids.txt"]),
        (format!("P20106\n{ord0}\n"), &["-entry_batch", "ids.txt"]),
        (
            format!("{ord0}\nP20106\n"),
            &["-entry_batch", "ids.txt", "-get_dups"],
        ),
        (String::new(), &["-entry", "gnl|BL_ORD_ID|0,P20106"]),
    ];
    for (ids, options) in rows {
        fs::write(dir.join("ids.txt"), &ids).unwrap();
        let args = [
            &["blastdbcmd", "-db", g4][..],
            options,
            &["-logfile", "taxdb.bti"],
        ]
        .concat();
        let out = run_in(&dir, &args, &[]);
        assert_eq!(
            (
                out.status.code(),
                String::from_utf8_lossy(&out.stdout),
                String::from_utf8_lossy(&out.stderr)
            ),
            (Some(1), "".into(), "".into()),
            "{args:?}"
        );
        assert_eq!(
            String::from_utf8_lossy(&fs::read(dir.join("taxdb.bti")).unwrap()),
            want,
            "{args:?}"
        );
        assert_eq!(dir_names(&dir), ["ids.txt", "taxdb.bti"], "{args:?}");
        fs::remove_file(dir.join("taxdb.bti")).unwrap();
    }
    fs::write(dir.join("ids.txt"), format!("{ord0}\nP20106\n")).unwrap();
    let batch = dir.join("ids.txt");
    let before = snapshot(&batch);
    let out = run_in(
        &dir,
        &[
            "blastdbcmd",
            "-db",
            g4,
            "-entry_batch",
            "ids.txt",
            "-logfile",
            "ids.txt",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out, &[(&batch, &before)], "-logfile ids.txt");
    // Review r1 M-1 of PR #2317: with `-get_dups` a line whose format names a mask algorithm that
    // g4 lacks is skipped before its id is looked up ("Invalid filtering algorithm ID: 7", then
    // "Skipped gnl|BL_ORD_ID|0"; blastdbcmd.cpp:456-460), so the run goes on and writes P10102.1,
    // whose names open `taxdb.bti`: that -logfile is refused.
    fs::write(dir.join("ids.txt"), format!("{ord0} 7\nP10102.1\n")).unwrap();
    let out = run_in(
        &dir,
        &[
            "blastdbcmd",
            "-db",
            g4,
            "-entry_batch",
            "ids.txt",
            "-get_dups",
            "-logfile",
            "taxdb.bti",
        ],
        &[],
    );
    assert_refused_and_unchanged(&out, &[], "-get_dups, a skipped line: -logfile taxdb.bti");
    assert_eq!(dir_names(&dir), ["ids.txt"], "-get_dups, a skipped line");
    let _ = fs::remove_dir_all(&dir);
}

/// A small program of the system that, run with these arguments and given these bytes on its
/// standard input, writes `running` on its standard output and then waits until its standard input
/// closes. A copy of it is the running executable of
/// [`a_running_executable_as_the_alias_file_is_read_as_its_open_to_write_says`]: a small one, as
/// the `-logfile` check reads that file as the alias file where its open to write fails. It is the
/// system's shell, not `/bin/cat`: Ubuntu 26.04's `/bin/cat` is the uutils coreutils 0.10
/// multi-call program, which takes its tool from the name of its executable file and ends with
/// status 1 ("Security violation: Requested utility `made` does not match executable name") when
/// run as a copy named `made.nal`, whatever `argv[0]` says; a shell runs the same under any name.
#[cfg(not(windows))]
fn small_waiting_program() -> (PathBuf, &'static [&'static str], &'static [u8]) {
    (
        PathBuf::from("/bin/sh"),
        &["-c", "echo running; read line"],
        b"",
    )
}

/// [`small_waiting_program`] on Windows: `find /v ""` writes every line of its standard input
/// that does not hold the empty string, so every line, as it reads it.
#[cfg(windows)]
fn small_waiting_program() -> (PathBuf, &'static [&'static str], &'static [u8]) {
    let root = std::env::var_os("SystemRoot").expect("SystemRoot names the Windows folder");
    (
        Path::new(&root).join("System32").join("find.exe"),
        &["/v", ""],
        b"running\r\n",
    )
}

/// A copy of `program` at `image` that runs and that the test's process may write by its mode:
/// the program's bytes in a new file of the test's own, with `rwxr-xr-x` on Unix. Not `fs::copy`,
/// which on macOS keeps the file system's compression of the system's program and its
/// modification time (`fcopyfile` with `COPYFILE_ALL`; macOS 15's `/bin/sh` is
/// `restricted,compressed`): an open to write decompresses such a file and gives it a new
/// modification time, so this test's own opens would change the file that it compares. The
/// `-logfile` check opened such a copy before #2036 and the refused run changed it (Platform
/// checks 48611872526 and, for `/bin/cat`, 48512510158; probe 48708324566); it now asks the
/// system instead (`run_creates`, src/seqdb/alias.rs), checked by the crate's unit test
/// `run_creates_opens_an_existing_file_to_write_as_the_run_does`.
fn copy_program(program: &Path, image: &Path) {
    let bytes = fs::read(program).unwrap_or_else(|error| panic!("{}: {error}", program.display()));
    fs::write(image, bytes).unwrap_or_else(|error| panic!("{}: {error}", image.display()));
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(image, fs::Permissions::from_mode(0o755))
            .unwrap_or_else(|error| panic!("{}: {error}", image.display()));
    }
}

// Line WQA D26 review r7 L1, moved here by #2036 from the crate's unit test of `run_creates`
// (src/seqdb/alias_tests.rs): a check that starts a process stays out of the crate's sources,
// which check_pure_rust_runtime_boundary.py reads as the program's. The `-logfile` check reads the
// alias file that blastdb_aliastool writes as the run writes it where the run's write opens the
// file (`run_creates`), and as it is on the disk where it does not: a file that the process may
// write by its mode, which the system may not let it open to write, is a running executable
// (Linux: `ETXTBSY`, where access(2) says yes; Windows: a sharing violation; macOS opens it). The
// open with no write leaves it unchanged. The running executable is a copy of a small program of
// the system named as the alias file ([`small_waiting_program`]): never the test executable
// itself, as macOS lets the open succeed, and on Apple silicon every later process of the image
// that was opened then died by `SIGKILL` (Platform checks 48460095397: the 1,267 unit tests that
// started after the old check, which opened the test executable); and not a copy of the test
// executable (hundreds of MB), which Linux and Windows read here as the alias file.
#[test]
fn a_running_executable_as_the_alias_file_is_read_as_its_open_to_write_says() {
    const RUNS: &[u8] = b"running";
    let dir = fresh_dir("alias-image");
    for ext in ["nin", "nhr", "nsq"] {
        fs::write(dir.join(format!("rcdb.{ext}")), b"x").unwrap();
    }
    fs::write(dir.join("list.txt"), b"rcdb\n").unwrap();
    let (program, args, ask) = small_waiting_program();
    let image = dir.join("made.nal");
    copy_program(&program, &image);
    let before = fs::metadata(&image).unwrap();
    let unchanged = || {
        let after = fs::metadata(&image).unwrap();
        (after.len(), after.modified().unwrap()) == (before.len(), before.modified().unwrap())
    };
    // `-dblist_file` names databases that the run opens only through the alias file that it
    // writes: `rcdb.nin` is read, so refused, where the check reads the file as the run writes it.
    let refused = || {
        let words = [
            "blastdb_aliastool",
            "-dblist_file",
            "list.txt",
            "-out",
            "made",
            "-dbtype",
            "nucl",
            "-title",
            "t",
            "-logfile",
            "rcdb.nin",
        ];
        let out = run_in(&dir, &words, &[]);
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let said = format!(
            "{}: the run ended with {:?}, standard error {stderr:?}",
            image.display(),
            out.status.code()
        );
        (
            out.status.code() == Some(1) && stderr.contains("Error: a -logfile file"),
            said,
        )
    };
    // Not running, the copy opens to write: the run is refused, and the check's open left the file
    // unchanged.
    if let Err(error) = fs::OpenOptions::new().write(true).open(&image) {
        panic!(
            "{}: the copy does not open to write: {error}",
            image.display()
        );
    }
    let (refused_control, said) = refused();
    assert!(refused_control, "{said}");
    assert!(unchanged(), "{}", image.display());
    let mut running = Command::new(&image)
        .args(args)
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .unwrap_or_else(|error| panic!("{}: {error}", image.display()));
    let mut stdin = running.stdin.take().unwrap();
    std::io::Write::write_all(&mut stdin, ask).unwrap_or_else(|error| {
        panic!(
            "{} ({}) did not take its input ({error}); it {:?}",
            image.display(),
            program.display(),
            running.try_wait()
        )
    });
    // The copy runs, and waits, before the checks. A thread reads its answer, so that a copy that
    // stays alive without answering ends the test at the bound (and is killed) and not at the
    // job's limit.
    let mut stdout = running.stdout.take().unwrap();
    let (sender, receiver) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let mut said = Vec::new();
        while !said.windows(RUNS.len()).any(|window| window == RUNS) {
            let mut byte = [0];
            match std::io::Read::read(&mut stdout, &mut byte) {
                Ok(1) => said.push(byte[0]),
                _ => break,
            }
        }
        let _ = sender.send(said);
    });
    match receiver.recv_timeout(std::time::Duration::from_secs(60)) {
        Ok(said) if said.windows(RUNS.len()).any(|window| window == RUNS) => {}
        Ok(said) => panic!(
            "{} ({}) ended before it waited: {:?}, it {:?}",
            image.display(),
            program.display(),
            String::from_utf8_lossy(&said),
            running.try_wait()
        ),
        Err(_) => {
            let _ = running.kill();
            let _ = running.wait();
            panic!(
                "{} ({}) did not answer within 60 s",
                image.display(),
                program.display()
            );
        }
    }
    let opens = fs::OpenOptions::new().write(true).open(&image).is_ok();
    let (refused_running, said) = refused();
    assert_eq!(refused_running, opens, "{said}");
    // Where the run is not refused, it goes on as NCBI's does: its write of the alias file fails
    // (writedb.cpp:374), and it removes the file, which names no database that it can open
    // (writedb.cpp:396-400) where the system lets a running file be removed (Linux does).
    if refused_running {
        assert!(unchanged(), "{}", image.display());
    }
    drop(stdin);
    let _ = running.wait();
    let _ = fs::remove_dir_all(&dir);
}

// RL4 item access-one-form (review S54 of #2036, finding I2): the `-logfile` check asks whether
// the run's write of a new alias file opens with the IDs and the capabilities that the open has
// (`utils::open_access::open_permits`, src/utils/open_access.rs), not with the real IDs and no
// capabilities, which `access` uses for a user other than root (access(2)), where Linux has
// `faccessat2` (5.8 and later; before, the check asks as `access` does). A user namespace that
// keeps its capabilities (`unshare --user --map-current-user --keep-caps`) runs the test's user
// with `CAP_DAC_OVERRIDE` over its own files, so that its open makes a file in a folder of mode
// 0555, where `access` says that it does not (probe of 2026-12-22). The test is skipped on Linux
// before 5.8 and where the system makes no such namespace: no `unshare` (or one older than
// util-linux 2.38), or a profile that refuses unprivileged user namespaces or their capabilities
// (AppArmor on Ubuntu may).
#[cfg(target_os = "linux")]
#[test]
fn a_new_alias_file_is_read_as_the_open_with_the_run_s_capabilities_says() {
    use std::os::unix::fs::PermissionsExt;
    const KEEPS_CAPS: &[&str] = &["--user", "--map-current-user", "--keep-caps"];
    let dir = fresh_dir("alias-caps");
    for ext in ["nin", "nhr", "nsq"] {
        fs::write(dir.join(format!("rcdb.{ext}")), b"x").unwrap();
    }
    fs::write(dir.join("list.txt"), b"rcdb\n").unwrap();
    let sub = dir.join("sub");
    fs::create_dir_all(&sub).unwrap();
    fs::set_permissions(&sub, fs::Permissions::from_mode(0o555)).unwrap();
    let remove = || {
        let _ = fs::set_permissions(&sub, fs::Permissions::from_mode(0o755));
        let _ = fs::remove_dir_all(&dir);
    };
    // Linux's version (`major.minor...`): `faccessat2` came in 5.8.
    let has_faccessat2 = fs::read_to_string("/proc/sys/kernel/osrelease").is_ok_and(|release| {
        let mut parts = release.split(|c: char| !c.is_ascii_digit());
        let mut number = || parts.next().and_then(|part| part.parse::<u32>().ok());
        (number(), number()) >= (Some(5), Some(8))
    });
    if !has_faccessat2 {
        eprintln!("Linux older than 5.8 (no faccessat2): skipped");
        remove();
        return;
    }
    let keeps_caps = Command::new("unshare")
        .args(KEEPS_CAPS)
        .arg("touch")
        .arg(sub.join("x"))
        .stderr(std::process::Stdio::null())
        .status()
        .is_ok_and(|status| status.success());
    if !keeps_caps {
        eprintln!("unshare makes no user namespace that keeps its capabilities here: skipped");
        remove();
        return;
    }
    // `-dblist_file` names databases that the run opens only through the alias file that it
    // writes: `rcdb.nin` is read, so refused, where the check takes the write to succeed.
    let words = [
        "blastdb_aliastool",
        "-dblist_file",
        "list.txt",
        "-out",
        "sub/made",
        "-dbtype",
        "nucl",
        "-title",
        "t",
        "-logfile",
        "rcdb.nin",
    ];
    let refused = |out: Output| {
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        (
            out.status.code() == Some(1) && stderr.contains("Error: a -logfile file"),
            format!(
                "the run ended with {:?}, standard error {stderr:?}",
                out.status.code()
            ),
        )
    };
    // The test's own process: the run is refused where its open makes a file in the folder (root).
    let opens = fs::File::create(sub.join("open")).is_ok();
    let _ = fs::remove_file(sub.join("open"));
    let (refused_here, said) = refused(run_in(&dir, &words, &[]));
    assert_eq!(refused_here, opens, "outside the namespace: {said}");
    // In the namespace, the open makes the file (as `touch` did): the run is refused.
    let mut command = Command::new("unshare");
    in_dir(&mut command, &dir)
        .args(KEEPS_CAPS)
        .arg(BIN)
        .args(words);
    let (refused_there, said) = refused(command.output().expect("failed to execute unshare"));
    assert!(refused_there, "in the namespace: {said}");
    remove();
}

// RL4 item access-one-form (review 1, finding 5): the `-logfile` check asks whether the run's
// write of its alias file opens in the one form that it asks of the other output files
// (`report::run_files::disk_can_create`), which opens a file that is there without emptying it:
// an alias file that is a socket does not open (`ENXIO`), though its mode lets the process write
// it. NCBI BLAST+ 2.17.0 then reads no database of the list, which it opens only through that
// file: its `ofstream` fails unchecked (writedb.cpp:374), its reader finds no database `made`,
// and the run ends in its error of the alias file (writedb.cpp:396-401: exit 2, the log appended
// to `rcdb.nin`; probe of 2026-12-22). The check's earlier question of the right to write took
// the file as written and refused the log file (exit 1).
#[cfg(unix)]
#[test]
fn an_alias_file_that_is_a_socket_is_not_written_and_its_list_is_not_read() {
    let dir = fresh_dir("alias-socket");
    for ext in ["nin", "nhr", "nsq"] {
        fs::write(dir.join(format!("rcdb.{ext}")), b"x").unwrap();
    }
    fs::write(dir.join("list.txt"), b"rcdb\n").unwrap();
    let _socket = unix_socket_support::bind_unix_socket(&dir.join("made.nal")).unwrap();
    let out = run_in(
        &dir,
        &[
            "blastdb_aliastool",
            "-dblist_file",
            "list.txt",
            "-out",
            "made",
            "-dbtype",
            "nucl",
            "-title",
            "t",
            "-logfile",
            "rcdb.nin",
        ],
        &[],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(2), "standard error {stderr:?}");
    let log = String::from_utf8_lossy(&fs::read(dir.join("rcdb.nin")).unwrap()).into_owned();
    assert!(
        log.contains("BLASTDB alias file creation failed"),
        "the log appended to rcdb.nin: {log:?}"
    );
    let _ = fs::remove_dir_all(&dir);
}
