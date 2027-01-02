//! Tests of `delta_hooks` (series PR, item PS13a, fix round 1).

use crate::algorithm::pssm_search::in_pssm::query_ungapped_block;
use crate::config::ScoringMatrix;

/// `DeltaSide::cdd_pssm` refuses a query whose letters give a Karlin-Altschul block with the domain
/// search's matrix and none with `-matrix`, the case where NCBI's engine would read a null block.
/// With the matrices LOSAT knows (NCBI's), whether a query has the block depends on its set of
/// letters only: each letter gives a block under every matrix or under none, and every letter's
/// mean score against the standard composition is negative under every matrix, so a mix of letters
/// gives a block wherever one of its letters does. So the refusal is not reached; this test (every
/// letter, and every pair of letters) keeps it so if a matrix is added.
#[test]
fn every_letter_set_gives_a_karlin_block_under_every_matrix_or_none() {
    let matrices: Vec<ScoringMatrix> = ScoringMatrix::ALL
        .into_iter()
        .filter(|&matrix| matrix != ScoringMatrix::Identity)
        .collect();
    for first in 1u8..28 {
        for second in first..28 {
            let mut query = vec![first; 20];
            query.extend(std::iter::repeat_n(second, 20));
            let blocks: Vec<bool> = matrices
                .iter()
                .map(|&matrix| query_ungapped_block(matrix, &query).is_some())
                .collect();
            assert!(
                blocks.iter().all(|&block| block == blocks[0]),
                "letters {first} and {second}: {blocks:?} under {matrices:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:303-307
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
/// deltablast's `-searchsp` sets the process's OLD_FSC, which the domain search reads too (its
/// options are a new RPS-BLAST options handle, which takes neither `-searchsp`'s value nor
/// deltablast's other options): the run's `DeltaRun` carries the run's `old_fsc` (row
/// `db.dl.fsc.6`), and the domain search's arguments keep no search space.
#[test]
fn the_domain_search_reads_the_runs_old_fsc() {
    let parse = |extra: &[&str]| {
        let mut argv = vec![
            "losat",
            "deltablast",
            "-query",
            "q.faa",
            "-subject",
            "s.faa",
        ];
        argv.extend_from_slice(extra);
        match crate::cli::try_parse_from(argv) {
            Ok(crate::cli::Cli {
                command: crate::cli::Commands::Deltablast(args),
            }) => args,
            Ok(other) => panic!("not deltablast: {other:?}"),
            Err(error) => panic!("{error}"),
        }
    };
    let environment = crate::blastinput::app::old_fsc_environment();
    for (extra, searchsp) in [(&[][..], false), (&["-searchsp", "1000000"][..], true)] {
        let resolved = parse(extra).into_blastp_args().unwrap().resolve().unwrap();
        assert_eq!(resolved.old_fsc, searchsp || environment, "{extra:?}");
        let delta = resolved.delta.as_deref().expect("deltablast's run");
        assert_eq!(delta.old_fsc, resolved.old_fsc, "{extra:?}");
        assert_eq!(delta.options.domain.searchsp, None, "{extra:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259,360-380
/// Line WQA D35, item E2: the domain database, whose search is a call without formats, looks for
/// `taxdb.bti` where `-show_domain_hits` puts it in the run's scope and the run itself looks names
/// up (the rule that `-logfile`'s refusal asks, `DbUse::opened_by`); a run that finds the file
/// where the refusal says that it looks for none would read its own log.
#[test]
fn the_domain_database_looks_names_up_with_shown_domain_hits_where_the_run_does() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink, ReportOutputs};
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let rpsdb = tests.join("db_search/delta/deltatest");
    let settings = crate::blastinput::ncbi_environment::ApplicationSettings {
        blastdb: Some(
            tests
                .join("seqdb/taxdb/good")
                .to_str()
                .unwrap()
                .as_bytes()
                .to_vec(),
        ),
        ..Default::default()
    };
    for (outfmt, extra, found) in [
        ("0", &["-show_domain_hits"][..], true),
        ("6", &["-show_domain_hits"], true),
        ("8", &["-show_domain_hits"], false),
        ("9", &["-show_domain_hits"], false),
        ("11", &["-show_domain_hits"], false),
        ("12", &["-show_domain_hits"], false),
        ("8", &["-show_domain_hits", "-num_iterations", "2"], true),
        ("0", &[], false),
        ("8", &["-num_iterations", "2"], false),
    ] {
        let mut argv = vec!["losat", "deltablast", "-query", "q.faa", "-db", "d"];
        argv.extend(["-rpsdb", rpsdb.to_str().unwrap(), "-outfmt", outfmt]);
        argv.extend_from_slice(extra);
        let label = format!("-outfmt {outfmt} {extra:?}");
        let args = match crate::cli::try_parse_from(argv) {
            Ok(crate::cli::Cli {
                command: crate::cli::Commands::Deltablast(args),
            }) => args.into_blastp_args().unwrap(),
            Ok(other) => panic!("not deltablast: {other:?}"),
            Err(error) => panic!("{error}"),
        };
        let resolved = args.resolve().unwrap();
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let outputs = ReportOutputs {
            formats: vec![FormatOutput {
                outfmt: outfmt.as_bytes(),
                sink: OutputSink::Writer(&mut report),
                refusal: FormatRefusal::FailsCall,
            }],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
            other_outfmts: &[],
            html_posts: None,
        };
        let looks_up = super::super::looks_tax_names_up(&args, &resolved, &outputs);
        let delta = resolved.delta.as_deref().expect("deltablast's run");
        delta.set_settings(settings.clone(), looks_up);
        delta
            .open_domain_side(&mut std::io::sink(), None, None)
            .unwrap();
        let side = delta.opened_side().expect("the domain database");
        assert_eq!(side.database().seqdb().taxdb_found(), found, "{label}");
    }
}

/// cdd_pssm_input.cpp:461-466 and blast_setup_cxx.cpp:893-896 (cited at `bioseq_query`): the query
/// of deltablast's PSSM's Bioseq has the letters of the domain search's query block, so each O
/// (and o) is X, and so is the lower case that `-lcase_masking` masks; the record's title and id
/// stay, its reader's messages do not.
#[test]
fn the_pssm_bioseq_query_has_the_query_blocks_letters() {
    use crate::algorithm::blastp::encoding;
    let mut record = crate::blastinput::fasta_reader::FastaRecord::new("Query_1", b"q", b"MKOlao");
    record.warnings = b"a reader message\n".to_vec();
    let block = encoding::encode_protein_sequence(record.seq());
    let bioseq = super::bioseq_query(&record, &block.aa_seq[1..=block.aa_len]);
    assert_eq!(bioseq.seq(), b"MKXLAX");
    assert_eq!(
        (bioseq.local_id.as_str(), bioseq.title()),
        ("Query_1", &b"q"[..])
    );
    assert!(bioseq.warnings.is_empty());
    let masked = encoding::encode_protein_query_frame_lcase(record.seq(), None, false, false);
    let bioseq = super::bioseq_query(&record, &masked.aa_seq[1..=record.seq().len()]);
    assert_eq!(bioseq.seq(), b"MKXXXX", "-lcase_masking");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:417-423
/// `fill_oids` (`CHit::FillData`'s `SeqidToOid`) of the kept hits, in their order, in the domain
/// databases `tests/db_search/dlz/dpig` (version 4) and `dpig5` (version 5), whose profiles'
/// Seq-align ids are `gnl|PIG|abc`, `gnl|PIG|xyz` and `gnl|PIG|loc`: the lookup of a `PIG` or
/// `BL_ORD_ID` id with a string tag throws `CObject_id::GetId`'s exception, which ends the run as
/// NCBI's `CATCH_ALL` does (exit status 255; rows `db.dlz.pig.*`); an id that finds another profile
/// is LOSAT's refusal; the first hit whose lookup fails decides, and no hit looks nothing up.
#[test]
fn fill_oids_throws_ncbis_exception_of_the_id_in_the_hits_order() {
    use crate::algorithm::rps_search::cdd_input::Hit;
    use crate::cli::NativeError;
    use crate::seqid::model::{Dbtag, ObjectId, ParsedSeqId};
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let hit = |id: ParsedSeqId, oid: u32| Hit {
        id,
        oid,
        e_value: 1e-5,
        segments: Vec::new(),
    };
    let pig = |tag: &str| general("PIG", ObjectId::Str(tag.as_bytes().to_vec()));
    let ordinal = |oid: i32| general("BL_ORD_ID", ObjectId::Id(oid));
    let get_id = NativeError::exception(&crate::ncbi_exception::NcbiException::new(
        crate::seqdb::isam::OBJECT_ID_GET_ID,
        "CObject_id::GetId(): Invalid choice selection: NCBI-General::Object-id.str",
    ));
    let refusal = "a domain database in which the Seq-align id of a profile finds another profile \
                   or none is not supported by LOSAT's DELTABLAST";
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/dlz");
    for name in ["dpig", "dpig5"] {
        let seqdb = crate::seqdb::SeqDb::open(
            dir.join(name).to_str().unwrap(),
            crate::seqdb::SeqType::Protein,
        )
        .unwrap();
        let fill = |hits: Vec<Hit>| super::fill_oids(&seqdb, &hits);
        let thrown = |hits: Vec<Hit>| {
            let error = fill(hits).unwrap_err();
            let native = NativeError::caught(&error)
                .unwrap_or_else(|| panic!("{name}: {error:#}"))
                .into_owned();
            (native.exit, native.message)
        };
        let ncbi = (255, get_id.message.clone());
        assert_eq!(thrown(vec![hit(pig("abc"), 0)]), ncbi, "{name}");
        let bl_ord_id = general("BL_ORD_ID", ObjectId::Str(b"abc".to_vec()));
        assert_eq!(thrown(vec![hit(bl_ord_id, 0)]), ncbi, "{name}");
        // A hit whose id finds its own profile, then one whose lookup throws.
        assert_eq!(
            thrown(vec![hit(ordinal(0), 0), hit(pig("xyz"), 1)]),
            ncbi,
            "{name}"
        );
        // The first failing hit decides: a refusal before a throw, a throw before a refusal.
        let error = fill(vec![hit(ordinal(2), 0), hit(pig("xyz"), 1)]).unwrap_err();
        assert!(NativeError::caught(&error).is_none(), "{name}: {error:#}");
        assert_eq!(error.to_string(), refusal, "{name}");
        assert_eq!(
            thrown(vec![hit(pig("loc"), 2), hit(ordinal(2), 0)]),
            ncbi,
            "{name}"
        );
        // Ids that find their own profiles, one of them for two adjacent hits (one lookup) and a
        // third hit after another profile's (looked up again); no hit at all.
        fill(vec![
            hit(ordinal(1), 1),
            hit(ordinal(1), 1),
            hit(ordinal(0), 0),
            hit(ordinal(1), 1),
        ])
        .unwrap();
        fill(Vec::new()).unwrap();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqinfosrc_aux.cpp:51-69
// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:417-423
/// `domain_profile` maps the ordinal id that names a domain search's hit list
/// (`rps_search::volumes::report_ordinal_ids`) back to its OID, whose header gives the Seq-align id
/// and whose lookup and columns the PSSM input reads, over aliases of `tests/db_search/dlz/dmx2`
/// (`lcl|one`, `gnl|PIG|abc`, `lcl|two`) and `dtie` (`gnl|PIG|abc`, `lcl|tin`, `gnl|PIG|xyz`) whose
/// ranges leave profiles out (rows `db.dlz.dlr.*`): an included profile's ordinal id is its rank,
/// a left-out one's is past the included ones (`SeqDb::outside_ordinal`); read as an OID, either
/// names another profile. The left-out `gnl|PIG|abc`'s lookup then throws NCBI's exception (exit
/// status 255), and an included profile's id finds its own OID.
#[test]
fn domain_profile_maps_the_lists_ordinal_ids_to_their_oids() {
    use crate::algorithm::rps_search::cdd_input::Hit;
    use crate::cli::NativeError;
    use crate::seqdb::{SeqDb, SeqType};
    use crate::seqid::model::{Dbtag, ObjectId, ParsedSeqId};
    fn profile(seqdb: &SeqDb, ordinal: u32) -> (u32, ParsedSeqId) {
        super::domain_profile(seqdb, ordinal).unwrap()
    }
    let local = |tag: &str| ParsedSeqId::Local(ObjectId::Str(tag.as_bytes().to_vec()));
    let pig = |tag: &str| {
        ParsedSeqId::General(Dbtag {
            db: b"PIG".to_vec(),
            tag: ObjectId::Str(tag.as_bytes().to_vec()),
        })
    };
    let hit = |id: ParsedSeqId, oid: u32| Hit {
        id,
        oid,
        e_value: 1e-5,
        segments: Vec::new(),
    };
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/dlz");
    let open =
        |name: &str| SeqDb::open(dir.join(name).to_str().unwrap(), SeqType::Protein).unwrap();
    // dmx2_f3 (FIRST_OID 3): OID 2 is the one included profile (ordinal id 0); OID 1 is named 1 + 1.
    let seqdb = open("dmx2_f3");
    assert_eq!(seqdb.outside_ordinal(1), Some(2));
    assert_eq!(profile(&seqdb, 0), (2, local("two")));
    assert_eq!(profile(&seqdb, 2), (1, pig("abc")));
    let error = super::fill_oids(&seqdb, &[hit(pig("abc"), 1)]).unwrap_err();
    assert_eq!(
        NativeError::caught(&error).map(|native| native.exit),
        Some(255),
        "{error:#}"
    );
    super::fill_oids(&seqdb, &[hit(local("two"), 2)]).unwrap();
    // dtie_r (FIRST_OID 2, LAST_OID 2): OID 1 is included, the one OID of NCBI's list, whose bits
    // the range clears outside it (seqdboidlist.cpp: the volume's filter is ANDed with the
    // range); OIDs 0 and 2 are named past it, 1 + 0 and 1 + 2.
    let seqdb = open("dtie_r");
    assert_eq!(
        (seqdb.outside_ordinal(0), seqdb.outside_ordinal(2)),
        (Some(1), Some(3))
    );
    assert_eq!(profile(&seqdb, 0), (1, local("tin")));
    assert_eq!(profile(&seqdb, 1), (0, pig("abc")));
    assert_eq!(profile(&seqdb, 3), (2, pig("xyz")));
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-176 (`CATCH_ALL`)
/// `domain_search_error` of a domain search on `tests/db_search/dlz/dpigsl` (an alias file whose
/// `NSEQ` and `LENGTH` cover its id list, which throws `CObject_id::GetId`'s exception at a read of
/// a profile's header): the batch's error (`ErrorAfterBatchReports`) gives NCBI's exception itself
/// (exit status 255, not LOSAT's error that names it twice), after the lines of the list's build
/// where the failed read built it, none for a failure before (rows of line DBID dlz-alias-sl);
/// another error is given as it is.
#[test]
fn a_failed_domain_search_ends_with_its_own_exception_after_the_lists_lines() {
    use crate::blastinput::app::ErrorAfterBatchReports;
    use crate::cli::NativeError;
    let get_id = || {
        NativeError::exception(&crate::ncbi_exception::NcbiException::new(
            crate::seqdb::isam::OBJECT_ID_GET_ID,
            "CObject_id::GetId(): Invalid choice selection: NCBI-General::Object-id.str",
        ))
    };
    let batch_error = || anyhow::Error::from(ErrorAfterBatchReports::of_batch(0, get_id().into()));
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/dlz");
    let seqdb = crate::seqdb::SeqDb::open(
        dir.join("dpigsl").to_str().unwrap(),
        crate::seqdb::SeqType::Protein,
    )
    .unwrap();
    let lines = seqdb.oid_list_cerr().concat();
    assert!(!lines.is_empty());
    // A failure before the list's first use: the exception alone.
    let mut diagnostics = Vec::new();
    let error = super::domain_search_error(batch_error(), &seqdb, &mut diagnostics, None).unwrap();
    assert!(!error.is::<ErrorAfterBatchReports>());
    let native = NativeError::caught(&error)
        .expect("NCBI's exception")
        .into_owned();
    assert_eq!((native.exit, native.message), (255, get_id().message));
    assert!(diagnostics.is_empty());
    // The failed read of a header built the list: its lines, then the exception.
    assert!(matches!(
        seqdb.read_header(0),
        Err(crate::seqdb::SeqDbError::Ncbi(_))
    ));
    let error = super::domain_search_error(batch_error(), &seqdb, &mut diagnostics, None).unwrap();
    assert_eq!(
        NativeError::caught(&error).map(|native| native.exit),
        Some(255)
    );
    assert_eq!(diagnostics, lines);
    // Another error, as it is, and nothing written.
    let mut diagnostics = Vec::new();
    let error =
        super::domain_search_error(anyhow::anyhow!("other"), &seqdb, &mut diagnostics, None)
            .unwrap();
    assert_eq!(error.to_string(), "other");
    assert!(diagnostics.is_empty());
}

const DBS: &str = "tests/db_search/delta/dbs";
const SUBJECTS: &str = "tests/db_search/delta/subj_serpin.faa";
const DOMAINS: &str = "tests/db_search/delta/deltatest";
/// `DOMAINS` under a list, whose lines its first read writes, not its open (an alias with `NSEQ`).
const LISTED: &str = "tests/db_search/idlist/dt_sqffn";
/// `DOMAINS` with titles that are UTF8Strings, whose warning comes once a process.
const UTF8: &str = "tests/db_search/delta/deltatest_utf8";
const SERPIN: &str = "tests/db_search/delta/q_serpin.faa";

/// What the searches of a run of the library share: the slots of `api::held::HeldDatabases`.
struct RunOf {
    db: super::super::HeldBlastp,
    domain: super::DomainRun,
}

impl RunOf {
    /// A run whose application start has the default settings.
    fn new() -> Self {
        Self {
            db: Default::default(),
            domain: super::DomainRun::default().with_settings(&Default::default()),
        }
    }
}

/// What a search gave: its error, its report and its posts.
#[derive(Debug, PartialEq)]
struct Searched {
    result: Result<(), String>,
    report: String,
    posts: String,
}

/// The posts of a search, which its observer cuts.
#[derive(Clone, Default)]
struct Posts(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl std::io::Write for Posts {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// `api::run_batches`' observer of a later query batch: what it posts before its queries is dropped.
struct LaterBatch(Posts);

impl crate::api::local_blast::FormatObserver for LaterBatch {
    fn hsp_begin(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
    fn hsp_end(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
    fn queries_begin(&mut self) {
        self.0 .0.lock().unwrap().clear();
    }
}

/// The arguments of deltablast's words `argv`, with the query `SERPIN`, for the query `ordinal` of
/// a run whose domain search has the state `domain`.
fn deltablast(
    argv: &[&str],
    domain: &super::DomainRun,
    ordinal: usize,
) -> crate::algorithm::blastp::args::BlastpArgs {
    let words = ["losat", "deltablast", "-query", SERPIN];
    match crate::cli::try_parse_from(words.iter().chain(argv).copied()) {
        Ok(crate::cli::Cli {
            command: crate::cli::Commands::Deltablast(mut args),
        }) => {
            args.domain_run = domain.clone();
            args.first_query_ordinal = ordinal;
            args.into_blastp_args().unwrap()
        }
        Ok(other) => panic!("not deltablast: {other:?}"),
        Err(error) => panic!("{error}"),
    }
}

/// The records of the FASTA file `path`.
fn records(path: &std::path::Path) -> Vec<crate::blastinput::fasta_reader::FastaRecord> {
    let bytes = std::fs::read(path).unwrap();
    crate::api::read_fasta(
        crate::api::Program::Psiblast,
        crate::api::Role::Query,
        &bytes,
    )
    .unwrap()
}

/// A search of the library in the run `run`, of the words `argv` and the format `outfmt`, for the
/// records `query`, the first of them the run's query `ordinal` (above 0: a later query batch).
fn search(
    run: &mut RunOf,
    argv: &[&str],
    outfmt: &str,
    query: &[crate::blastinput::fasta_reader::FastaRecord],
    ordinal: usize,
) -> Searched {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink, ReportOutputs};
    let words = [argv, &["-outfmt", outfmt]].concat();
    let args = deltablast(&words, &run.domain, ordinal);
    let posts = Posts::default();
    let (mut report, mut stream) = (Vec::new(), posts.clone());
    let mut later = LaterBatch(posts.clone());
    let mut outputs = ReportOutputs {
        formats: vec![FormatOutput {
            outfmt: outfmt.as_bytes(),
            sink: OutputSink::Writer(&mut report),
            refusal: FormatRefusal::FailsCall,
        }],
        diagnostics: &mut stream,
        later_warnings: None,
        hits: None,
        observer: match ordinal {
            0 => None,
            _ => Some(&mut later),
        },
        other_outfmts: &[],
        html_posts: None,
    };
    let end = crate::api::QueryEnd::Input;
    let subject = args.subject.as_deref().map(records);
    let result = match subject {
        Some(subject) => super::super::run_local(args, query, &end, &subject, "", "", &mut outputs),
        None => super::super::run_local_database(
            args,
            query,
            &end,
            Default::default(),
            &mut run.db,
            &mut outputs,
        ),
    };
    drop(outputs);
    let posts = posts.0.lock().unwrap().clone();
    Searched {
        result: result.map_err(|error| format!("{error:#}")),
        report: String::from_utf8(report).unwrap(),
        posts: String::from_utf8(posts).unwrap(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
/// The searches of a run (the formats of a library call that need searches of their own) open
/// `-rpsdb` once, of `-db` and of `-subject`, and each gives what it gives alone.
#[test]
fn the_searches_of_a_run_open_the_domain_database_once() {
    use std::sync::atomic::Ordering::Relaxed;
    let test = "the_searches_of_a_run_open_the_domain_database_once";
    if !crate::lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    let openings = || crate::algorithm::common::database::SEARCH_OPENINGS.load(Relaxed);
    let query = records(SERPIN.as_ref());
    for rpsdb in [DOMAINS, LISTED, UTF8] {
        for (subjects, databases) in [(["-db", DBS], 2), (["-subject", SUBJECTS], 1)] {
            let argv = [&subjects[..], &["-rpsdb", rpsdb]].concat();
            let mut run = RunOf::new();
            let mut opened = 0;
            for outfmt in ["6", "0", "6"] {
                let label = format!("{argv:?} -outfmt {outfmt}");
                let before = openings();
                let alone = search(&mut RunOf::new(), &argv, outfmt, &query, 0);
                assert_eq!(openings() - before, databases, "{label}: alone");
                assert_eq!(alone.result, Ok(()), "{label}");
                assert!(!alone.report.is_empty(), "{label}");
                let before = openings();
                let shared = search(&mut run, &argv, outfmt, &query, 0);
                opened += openings() - before;
                assert_eq!(shared, alone, "{label}");
            }
            assert_eq!(opened, databases, "{argv:?}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
/// A later query batch of `run_batches`, a search of its own, goes on with the domain database of
/// the batch before it and opens no database, also for the report of `-show_domain_hits`. In these
/// cases the two batches write the rows and the posts of one search of both queries
/// (`BATCH_SIZE=1`): the lines of an alias file's list, which the later batch posts where the first
/// left them (`ScopeLines`), and the warning of a UTF8String title. Another run opens the report
/// again.
#[test]
fn a_later_query_batch_goes_on_with_the_domain_database() {
    use std::sync::atomic::Ordering::Relaxed;
    let test = "a_later_query_batch_goes_on_with_the_domain_database";
    if !crate::lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let serpin = records(SERPIN.as_ref()).remove(0);
    let other = records("tests/db_search/t5/hd_q1.faa".as_ref()).remove(0);
    let openings = || crate::algorithm::common::database::SEARCH_OPENINGS.load(Relaxed);
    let (database, subject) = (["-db", DBS], ["-subject", SUBJECTS]);
    // A record of `-db` with a UTF8String title, whose id no other sequence holds: LOSAT refuses a
    // later batch's subject with another holder (`HeaderReader::unrecorded_holders`). Its warning
    // and the domain database's are one of the run, whichever batch reads a header first.
    let titled = ["-db", "tests/db_search/t5/pdo_none"];
    let warned = [&titled[..], &["-rpsdb", DOMAINS]].concat();
    let warned = search(
        &mut RunOf::new(),
        &warned,
        "6",
        std::slice::from_ref(&other),
        0,
    );
    assert!(warned.posts.contains("UTF8String"), "{warned:?}");
    for (subjects, rpsdb, queries) in [
        (&database[..], LISTED, [&serpin, &serpin]),
        (&database[..], LISTED, [&other, &serpin]),
        (&subject[..], LISTED, [&serpin, &serpin]),
        (&subject[..], UTF8, [&serpin, &serpin]),
        (&titled[..], UTF8, [&other, &serpin]),
        (&titled[..], UTF8, [&serpin, &other]),
    ] {
        for shown in [&[][..], &["-show_domain_hits"]] {
            // NCBI's arguments exclude the two.
            if subjects[0] == "-subject" && !shown.is_empty() {
                continue;
            }
            let argv = [subjects, &["-rpsdb", rpsdb], shown].concat();
            let queries = queries.map(Clone::clone);
            let whole = search(&mut RunOf::new(), &argv, "6", &queries, 0);
            assert_eq!(whole.result, Ok(()), "{argv:?}");
            assert!(!whole.posts.is_empty(), "{argv:?}");
            let mut run = RunOf::new();
            let first = search(&mut run, &argv, "6", &queries[..1], 0);
            let before = openings();
            let later = search(&mut run, &argv, "6", &queries[1..], 1);
            assert_eq!(openings(), before, "{argv:?}: the later batch");
            assert_eq!(
                (&first.result, &later.result),
                (&Ok(()), &Ok(())),
                "{argv:?}"
            );
            assert_eq!(first.report + &later.report, whole.report, "{argv:?}");
            assert_eq!(first.posts + &later.posts, whole.posts, "{argv:?}");
            run.domain.begin_run();
            search(&mut run, &argv, "6", &queries[1..], 1);
            assert_eq!(openings() - before, shown.len(), "{argv:?}: another run");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
/// A later query batch of `run_batches` knows what the batches before it showed for the ids that
/// NCBI's scope asked for (`database::LoaderAnswers`), as the command line's run does
/// (`db.dlz.xb.ba.f6.reject`): the domain hit `pdb|2XYZ|B` of the first batch answers `-db`'s
/// `pdb|2xyz|B` of the second in NCBI's run, which LOSAT refuses. Another run shows nothing yet.
#[test]
fn a_later_query_batch_knows_the_ids_shown_before_it() {
    let test = "a_later_query_batch_knows_the_ids_shown_before_it";
    if !crate::lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let dlz = "tests/db_search/dlz";
    let (db, rpsdb) = (format!("{dlz}/pc"), format!("{dlz}/dm2"));
    let argv = ["-db", &db, "-rpsdb", &rpsdb, "-show_domain_hits"];
    let outfmt = "6 qseqid sseqid sallseqid slen stitle salltitles staxid sseq nident";
    let queries = records(format!("{dlz}/qba.faa").as_ref());
    let whole = search(&mut RunOf::new(), &argv, outfmt, &queries, 0);
    let refusal = whole.result.as_ref().unwrap_err();
    assert!(
        refusal.contains("LOSAT shows the domain database's sequence 1"),
        "{refusal}"
    );
    let mut run = RunOf::new();
    let first = search(&mut run, &argv, outfmt, &queries[..1], 0);
    assert_eq!(first.result, Ok(()));
    let later = search(&mut run, &argv, outfmt, &queries[1..], 1);
    assert_eq!(later.result, whole.result);
    assert_eq!(first.report + &later.report, whole.report);
    let alone = search(&mut RunOf::new(), &argv, outfmt, &queries[1..], 0);
    assert_eq!(alone.result, Ok(()));
    search(&mut run, &argv, outfmt, &queries[..1], 0);
    assert_eq!(
        search(&mut run, &argv, outfmt, &queries[1..], 0),
        alone,
        "a run of its own on the held database"
    );
}

/// A query batch of another run on the held domain database (a session's call after another,
/// whose first batch opened none) posts what the run's first opening posts, and so does one after
/// a batch that panicked.
#[test]
fn a_batch_of_another_run_posts_the_opening_again() {
    let query = records(SERPIN.as_ref());
    for rpsdb in [LISTED, UTF8] {
        let argv = ["-subject", SUBJECTS, "-rpsdb", rpsdb];
        let alone = search(&mut RunOf::new(), &argv, "6", &query, 1);
        assert!(!alone.posts.is_empty(), "{rpsdb}");
        let mut run = RunOf::new();
        search(&mut run, &argv, "6", &query, 0);
        let same_run = search(&mut run, &argv, "6", &query, 1);
        assert_ne!(same_run.posts, alone.posts, "{rpsdb}");
        run.domain.begin_run();
        let shared = search(&mut run, &argv, "6", &query, 1);
        assert_eq!(shared, alone, "{rpsdb}");
        let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _resolved = deltablast(&argv, &run.domain, 1).resolve().unwrap();
            std::panic::resume_unwind(Box::new(()));
        }));
        assert!(panicked.is_err());
        let after = search(&mut run, &argv, "6", &query, 1);
        assert_eq!(after, alone, "{rpsdb}: after a panic");
    }
}

/// Puts a new file of `bytes` in the place of `path`, with other times than the old one's (Windows
/// moves its clock every 16 ms).
fn replace(path: &std::path::Path, bytes: &[u8]) {
    std::thread::sleep(std::time::Duration::from_millis(40));
    let new = path.with_extension("new");
    std::fs::write(&new, bytes).unwrap();
    std::fs::rename(&new, path).unwrap();
}

/// A profile file of `-rpsdb` that changes between two searches is read as it is then: `.freq` is
/// checked again (`rps_search::volumes::RpsVolumeSetup::open`), `.wcounts` and `.obsr` are each
/// search's own. A search that fails gives the database back. A changed alias file is one that a
/// session's next call finds changed (`api::start::HeldStart::begin_call`).
#[test]
fn a_changed_file_of_the_domain_database_is_read_again() {
    use crate::utils::files_read::{self, FilesRead};
    let dir = crate::utils::test_dir::TempDir::unique("delta-changed-files");
    for entry in std::fs::read_dir("tests/db_search/delta").unwrap() {
        let path = entry.unwrap().path();
        if path.file_stem().is_some_and(|stem| stem == "deltatest") {
            std::fs::copy(&path, dir.join(path.file_name().unwrap())).unwrap();
        }
    }
    let alias = dir.join("al.pal");
    std::fs::write(&alias, "TITLE al\nDBLIST deltatest\n").unwrap();
    let rpsdb = dir.join("al");
    let argv = ["-db", DBS, "-rpsdb", rpsdb.to_str().unwrap()];
    let query = records(SERPIN.as_ref());
    let files: std::sync::Arc<FilesRead> = Default::default();
    let _files = files_read::enter(Some(files.clone()));
    let mut run = RunOf::new();
    let sound = search(&mut run, &argv, "6", &query, 0);
    assert_eq!(sound.result, Ok(()));
    for extension in ["freq", "wcounts", "obsr"] {
        let path = dir.join("deltatest").with_extension(extension);
        let bytes = std::fs::read(&path).unwrap();
        let mut damaged = bytes.clone();
        damaged[..4].fill(0xff);
        replace(&path, &damaged);
        let alone = search(&mut RunOf::new(), &argv, "6", &query, 0);
        assert!(alone.result.is_err(), "{extension}: the magic number");
        assert_eq!(
            search(&mut run, &argv, "6", &query, 0),
            alone,
            "{extension}"
        );
        assert!(
            run.domain.held().database.holds_database(),
            "{extension}: given back"
        );
        replace(&path, &bytes);
        assert_eq!(
            search(&mut run, &argv, "6", &query, 0),
            sound,
            "{extension}: sound again"
        );
    }
    files.forget();
    search(&mut RunOf::new(), &argv, "6", &query, 0);
    assert!(!files.changed());
    replace(&alias, b"TITLE another\nDBLIST deltatest\n");
    assert!(files.changed(), "the alias file");
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259
/// A search of records opens `-rpsdb` with the settings of its run's start (`DomainRun`), and its
/// reports are the command line's. Without settings it fails, and so does the opening of
/// `-show_domain_hits`, which only a search of `-db` has.
#[test]
fn a_subject_search_takes_the_settings_of_its_run() {
    let dir = crate::utils::test_dir::TempDir::unique("delta-subject-settings");
    let query = records(SERPIN.as_ref());
    let no_settings = "LOSAT internal error: deltablast has no application settings";
    let argv = ["-subject", SUBJECTS, "-rpsdb", DOMAINS];
    let mut without = RunOf::new();
    without.domain = Default::default();
    let failed = search(&mut without, &argv, "0", &query, 0);
    assert_eq!(failed.result, Err(no_settings.to_string()));
    let shown = ["-db", DBS, "-rpsdb", DOMAINS, "-show_domain_hits"];
    let resolved = deltablast(&shown, &without.domain, 0).resolve().unwrap();
    let delta = resolved.delta.as_deref().expect("deltablast's run");
    let mut posts = std::io::sink();
    let mut posts = crate::report::archive::RunDiagnostics::new(&mut posts, None);
    let failed = delta.open_shown_database(None, &mut posts).unwrap_err();
    assert_eq!(failed.to_string(), no_settings);
    for outfmt in ["0", "6"] {
        let out = dir.join("report");
        let words = ["-outfmt", outfmt, "-out", out.to_str().unwrap()];
        let args = deltablast(&[&argv[..], &words].concat(), &Default::default(), 0);
        crate::algorithm::blastp::run(args, Default::default()).unwrap();
        let found = search(&mut RunOf::new(), &argv, outfmt, &query, 0);
        assert_eq!(found.result, Ok(()), "-outfmt {outfmt}");
        let report = std::fs::read_to_string(&out).unwrap();
        assert_eq!(found.report, report, "-outfmt {outfmt}");
    }
}
