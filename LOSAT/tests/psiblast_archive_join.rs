//! `LOSAT_X_PSIARCH` (`BlastpApp::search_cuts` and `BlastpArgs::archive_joins`,
//! `src/algorithm/blastp/args.rs`) through the library API (`run_collect`) and the grouping that
//! the Web adapter reads (`web_adapter::search_groups`). With the switch on (the default),
//! psiblast's archive (outfmt 11) after a format that cuts a copy of the hit lists after the
//! round's PSSM joins that format's search, which keeps the lists before the cut for it
//! (`report_prep::UncutLists`), where the options' rule holds (any number of rounds, no
//! `-phi_pattern`, not `-subject` with a PSSM query, not one round that saves its PSSM; after a
//! pairwise first format too, with the formatting options whose handler warnings differ by format,
//! as the archive saves those of `-outfmt 11` alone); with `LOSAT_X_PSIARCH=0`, and where the
//! rule does not hold, the archive has a search of its own. After the first round the joined
//! archive stops where its own run may differ from the shared search, and runs alone from there
//! (`api::alone`, `blast_engine::archive_reads`; `ROUNDS`).
//!
//! The properties under test: the grouping follows the rule (so the joined search runs where it
//! holds, `LOSAT_X_REACH` records its side), and every part of the call's outcome (the reports,
//! the hit records, the rounds, the statistics, the diagnostics) is the same under both settings,
//! at one, two and three rounds, with `-line_length` after formats 0 and 6,
//! `-sorthits` after format 2 and `-sorthsps` after format 4, where the cut drops subjects
//! (`-max_target_seqs 2`: the archive holds more alignments than the table), and with a query
//! whose reader posts the first format writes. The switch is read at each call,
//! so each setting runs in a child process of this test binary (`child_outcomes`, as
//! `run_local_blastp_blocks.rs` runs its settings): the suite's process never changes its
//! environment.

use std::path::Path;
use std::process::Command;

use losat::api::{
    read_fasta, read_inputs, run, run_collect, run_collect_written, validate, Inputs, Outcome,
    Program, Role, Search,
};
use losat::web_adapter::{search_groups, try_parse_cli, Commands};

mod reach_support;
mod temp_support;
use reach_support::Reach;
use temp_support::{unique_dir, TempPath};

const SWITCH: &str = "LOSAT_X_PSIARCH";
const CHILD: &str = "PSIARCH_JOIN_CHILD";
/// The call that `child_reach` makes (`REACH_CALLS`).
const REACH_CALL: &str = "PSIARCH_REACH_CALL";
/// The entry point of a reach call of `ROUNDS` (`run` or `run_collect`): one per child, so that the
/// sides of each are its own.
const REACH_ENTRY: &str = "PSIARCH_REACH_ENTRY";
/// The label of the environment that `child_rounds` runs in (`ROUNDS_ENVS`): it runs the cases
/// of `ROUNDS` that list it.
const ROUNDS_ENV: &str = "PSIARCH_ROUNDS_ENV";
const QUERY: &str = "tests/fasta/psiblast/ps5_pk.faa";
const DATABASE: &str = "tests/db_search/paja";
/// The options of the cases besides the rounds, and the formats searched with each.
const CASE_OPTIONS: [(&[&str], &[&[&str]]); 4] = [
    (
        &[],
        &[
            &["6", "11"],
            &["0", "11"],
            &["0", "6", "7", "11"],
            &["7", "11", "0"],
        ],
    ),
    (&["-line_length", "80"], &[&["0", "11"], &["6", "11"]]),
    (&["-sorthits", "1"], &[&["2", "11"]]),
    (&["-sorthsps", "1"], &[&["4", "6", "11"]]),
];
const ITERATIONS: [&str; 3] = ["1", "2", "3"];
/// The options whose grouping each child writes, with `CUT_LISTS` (`groups<o>-<n>`).
const CUT_OPTIONS: [&[&str]; 3] = [&[], &["-num_iterations", "3"], &["-line_length", "80"]];
const CUT_LISTS: [&[i32]; 4] = [&[6, 11], &[11, 6], &[6, 11, 18], &[0, 11]];
/// The calls of `child_reach`: outfmt 6 and the archive at one round and at three, where the rule
/// holds at both. With the sides (`LOSAT_X_REACH`) of the switch's decision that each takes: the
/// joined search, and whether the archive's own search runs besides it. A database without parsed
/// Seq-ids, whose PSSM reads each subject from its own blob (`archive_reads`, (a)): one search at
/// three rounds too.
const REACH_CALLS: [(&str, &str, (bool, bool)); 2] = [
    ("joined", "1", (true, false)),
    ("rounds", "3", (true, false)),
];

/// How a call of `ROUNDS` ends.
#[derive(Clone, Copy, PartialEq)]
enum End {
    /// Without an error.
    Whole,
    /// With the archive's error, which holds this text ([`SUBJECT_ROUND_2`] of `-subject`'s second
    /// round, [`SHORT_BTD_ERROR`]), where the archive's own search runs
    /// with `LOSAT_X_PSIARCH=0`: after the formats searched before it are whole (the formats
    /// searched after it are `unwritten`).
    ArchiveFails(&'static str),
    /// With an error of the shared search, which holds this text. The archive ended before it (its
    /// own error, or a boundary where its own run may differ); with `LOSAT_X_PSIARCH=0` the call
    /// ends before the archive's own search, which writes nothing.
    SearchFails(&'static str),
}

/// The archive's error at the second round of a `-subject` search.
const SUBJECT_ROUND_2: &str = "Empty reference for";

/// The archive's error over a `taxdb.btd` that is shorter than its `taxdb.bti` says.
const SHORT_BTD_ERROR: &str = "saves a message of it in the BLAST archive";

/// The cases of the rounds after the first (`child_rounds`): where the archive's own run may or
/// may not differ from the shared search, and where it fails on its own.
struct Rounds {
    name: &'static str,
    /// The database (`Some`) or the subject file (`None`, with `subject`).
    database: Option<&'static str>,
    subject: Option<&'static str>,
    /// The query files, read one after the other, and the text after them.
    query: &'static [&'static str],
    last_query: &'static str,
    /// The PHI-BLAST pattern file (`Inputs::phi_pattern`).
    pattern: Option<&'static str>,
    /// The alignment file searched against the database or the subject file in place of the query
    /// files (`Inputs::msa_database`, `Inputs::msa`).
    msa: Option<&'static str>,
    options: &'static [&'static str],
    formats: &'static [&'static str],
    end: End,
    /// The positions of the formats that the call's error comes before, so that nothing of them is
    /// written (with `LOSAT_X_PSIARCH=0` too, whose archive's own search fails before theirs).
    unwritten: &'static [usize],
    /// The environments of `ROUNDS_ENVS` that run it.
    envs: &'static [&'static str],
    /// The sides of the switch's decision (`LOSAT_X_REACH`) in its first environment: the joined
    /// search, and whether the archive's own search runs besides it (the check of `archive_reads`
    /// says "may differ").
    reach: (bool, bool),
    /// Each format is compared with a call of that format alone, not with `LOSAT_X_PSIARCH=0`:
    /// there the archive shares the search of the organism report (outfmt 18) before it at every
    /// round, which writes it of the report's reads, and a format after the archive (outfmt 6 or 0)
    /// has a search of its own whose call alone may search another PSSM than the archive's.
    own_shares: bool,
    /// The options of the PSSM files (`-out_pssm`, `-out_ascii_pssm`), each given a file in the
    /// case's own folder (`pssm_folder`): the files of each call are those of a call of its first
    /// format alone (`pssm_files`).
    pssm_files: &'static [&'static str],
}

impl Rounds {
    /// Whether `LOSAT_X_PSIARCH=0` refuses the call: its formats would take two searches, each of
    /// which would write the PSSM files (the archive after the organism report is one search).
    fn refused_apart(&self) -> bool {
        !self.pssm_files.is_empty() && self.formats[0] != "18"
    }
}

/// What most cases of `ROUNDS` share: outfmt 6 and the archive at two rounds in one search.
const SHARED: Rounds = Rounds {
    name: "",
    database: None,
    subject: None,
    query: &[],
    last_query: "",
    pattern: None,
    msa: None,
    options: &["-num_iterations", "2"],
    formats: &["6", "11"],
    end: End::Whole,
    unwritten: &[],
    envs: &["plain"],
    reach: (true, false),
    own_shares: false,
    pssm_files: &[],
};

/// The database and the query whose PSSM the archive's own run makes of other reads (`f1_*`): the
/// sequence at OID 6 falls beyond the cut of `-max_target_seqs 1`, and the PSSM reads it by its own
/// id with the prefetch of outfmt 6 (NCBI's default; its archive does not prefetch) and as a weak
/// match of OID 7's without it.
const WEAK: Rounds = Rounds {
    database: Some("tests/db_search/ids/pweak_r_v5"),
    query: &["tests/db_search/ids/pweak_r_q3.faa"],
    options: &["-num_iterations", "2", "-max_target_seqs", "1"],
    envs: &["pf0", "pf1000"],
    reach: (true, true),
    ..SHARED
};

/// The archive over a taxonomy database whose `taxdb.btd` is too short, whose last taxid the search
/// looks up.
const SHORT_BTD: Rounds = Rounds {
    database: Some("tests/db_search/ids/prd_ax"),
    query: &["tests/db_search/ids/prd_q.faa"],
    envs: &["taxdb_offset_error_pfmax"],
    end: End::ArchiveFails(SHORT_BTD_ERROR),
    unwritten: &[1],
    ..SHARED
};

/// The organism report and the archive at two rounds, where the taxonomy database's message comes
/// from the reads of the first format.
const ORGANISMS_COUNT_LARGER: Rounds = Rounds {
    name: "organisms_count_larger",
    database: Some("tests/db_search/ids/prd_ax"),
    query: &["tests/db_search/ids/prd_q.faa"],
    formats: &["18", "11"],
    envs: &["taxdb_count_larger"],
    reach: (true, true),
    own_shares: true,
    ..SHARED
};

/// A query whose search fails (no residue but X), after a post of its reader (the digit).
const X_ONLY: &str = ">x_only\nXXXXXXXXXX1XXXXXXXXXX\n";

/// A database of `-parse_seqids` with taxids, and its query.
const TAXIDS: Rounds = Rounds {
    database: Some("tests/db_search/taxfilter/tfp"),
    query: &["tests/db_search/taxfilter/q.faa"],
    ..SHARED
};

/// A database list that holds `gb|DUP00001.1|` twice (`pdo_none` at OID 0, its title a
/// UTF8String; `pds` at OID 1), and two queries: the first hits OID 1, the second OID 0. At one
/// round a run of the archive alone posts the warning of the UTF8String once, at the second query,
/// where its Seq-align reads OID 0 (as NCBI BLAST+ 2.17.0's `-outfmt 11` does), while NCBI's
/// prefetch of outfmt 6 reads OID 0's header for that id at the first query already and posts it
/// there, as LOSAT's psiblast does too. The joined search must not let that read of the first
/// format (muted for the archive) take the post from the archive: the archive keeps its own once
/// (`SeqDb::take_archive_utf8_post`), and these cases turn red where the first format's read takes
/// it and the archive loses its own.
const UTF8_LATER: Rounds = Rounds {
    database: Some("tests/db_search/t5/pdo_none tests/db_search/t5/pds"),
    query: &[
        "tests/db_search/t5/hd_q0.faa",
        "tests/db_search/t5/hd_q1.faa",
    ],
    options: &["-evalue", "1e-5", "-num_iterations", "1"],
    formats: &["6 qseqid evalue bitscore", "11"],
    ..SHARED
};

/// A list of two databases whose sequences 4 and 16 both hold the Seq-align id `sp|P00000|NM0_X`,
/// and its query, at two rounds (`tests/db_search/psiblast_held_reads/sp`): a pairwise report searched
/// first, then the organism report and the archive in one search, which stops the archive at
/// round 1's boundary, and the archive alone again.
const HELD_ID: Rounds = Rounds {
    database: Some("tests/db_search/psiblast_held_reads/sp/aH2"),
    query: &["tests/db_search/psiblast_held_reads/sp/d5_qS.faa"],
    options: &[
        "-num_iterations",
        "2",
        "-evalue",
        "1",
        "-inclusion_ethresh",
        "0.1",
        "-max_target_seqs",
        "1",
    ],
    envs: &["pf1000"],
    reach: (true, true),
    own_shares: true,
    ..SHARED
};

/// `HELD_ID` with a list of three databases whose sequences 12 and 26 both hold `prf||NM1_X`, three
/// queries and rounds until convergence (`tests/db_search/psiblast_held_reads/prf`).
const HELD_PRF: Rounds = Rounds {
    database: Some("tests/db_search/psiblast_held_reads/prf/aH2"),
    query: &["tests/db_search/psiblast_held_reads/prf/d5_qS.faa"],
    options: &[
        "-num_iterations",
        "0",
        "-evalue",
        "1",
        "-inclusion_ethresh",
        "1e-5",
    ],
    envs: &["plain"],
    ..HELD_ID
};

/// Two databases, the second of which holds an id of the first's (`gb|SSS00001.1|`), and three
/// queries (`tests/db_search/psiblast_line_apart`): the prefetch of the first format reads the
/// first query's subject, over the inclusion threshold, that holds the id which the second query's
/// next PSSM reads; the archive's own run prefetches nothing and reads that id's own sequence.
const APART: Rounds = Rounds {
    database: Some("tests/db_search/psiblast_line_apart/w0 tests/db_search/psiblast_line_apart/w1"),
    query: &["tests/db_search/psiblast_line_apart/w_q.faa"],
    options: &["-num_iterations", "2", "-inclusion_ethresh", "1e-60"],
    reach: (true, true),
    own_shares: true,
    ..SHARED
};

/// `APART` with ids shared both ways and three rounds.
const APART_IT3: Rounds = Rounds {
    database: Some("tests/db_search/psiblast_line_apart/x0 tests/db_search/psiblast_line_apart/x1"),
    query: &["tests/db_search/psiblast_line_apart/x_q.faa"],
    options: &["-num_iterations", "3", "-inclusion_ethresh", "1e-60"],
    ..APART
};

/// `APART` with a query whose title holds the byte 0xE9, which the ASN.1 file of each round's PSSM
/// posts (`Bad char [0xE9]`).
const APART_POSTS: Rounds = Rounds {
    database: Some("tests/db_search/psiblast_line_apart/v0 tests/db_search/psiblast_line_apart/v1"),
    query: &["tests/db_search/psiblast_line_apart/v_q.faa"],
    pssm_files: &["-out_pssm"],
    ..APART
};

/// A query found as a subject's Bioseq (`-parse_deflines`, `lcl|kcs1`), whose letters end before
/// the Seq-align's subject range: the PSSM's read of them fails with a message, in the archive's
/// own run too.
const FOUND_QUERY: Rounds = Rounds {
    database: Some("tests/db_search/psiblast_line_apart/kcm"),
    query: &["tests/db_search/x7d/qs1.faa"],
    options: &[
        "-evalue",
        "1e-10",
        "-parse_deflines",
        "-num_iterations",
        "2",
    ],
    own_shares: true,
    pssm_files: &["-out_pssm"],
    ..SHARED
};

/// The cases of the rounds after the first: the archive's own run differs from the shared search
/// at round 1's boundary (`f1_*`, `WEAK`); `-subject` searches, whose archive fails in round 2 (no
/// read to check) or is whole where round 1 finds nothing; a search that fails after the archive
/// ended (`*_then_search_fails`); posts after the last round that are not the archive's
/// (`*epilog_posts`); the forms of databases that stay one search (parsed ids without and with
/// taxids, the taxonomy database present or absent, a seqid list); the inputs that run the archive
/// again though it may not differ (another holder of an id, a load that posts); a post once per
/// run that the first format's reads must not take from the archive (`UTF8_LATER`); and
/// PHI-BLAST, which the rule leaves to the archive's own search.
static ROUNDS: [Rounds; 77] = [
    Rounds {
        name: "f1_6_11",
        ..WEAK
    },
    Rounds {
        name: "f1_7_11",
        formats: &["7", "11"],
        ..WEAK
    },
    Rounds {
        name: "f1_6_11_it3",
        options: &["-num_iterations", "3", "-max_target_seqs", "1"],
        ..WEAK
    },
    // Two archives after the format that cuts: each stops at the boundary and runs alone.
    Rounds {
        name: "two_archives",
        formats: &["6", "11", "11"],
        ..WEAK
    },
    // The messages that outfmt 7's end posts after the archive stopped at a boundary: not the
    // archive's, which runs alone from there.
    Rounds {
        name: "diverged_epilog_posts",
        formats: &["7 std sscinames", "11"],
        ..WEAK
    },
    Rounds {
        name: "subject3",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &["tests/fasta/psiblast/tk.faa"],
        options: &["-num_iterations", "3"],
        formats: &["0", "6", "7", "11"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        envs: &["pf0", "pf1000"],
        ..SHARED
    },
    // The archive's own run ends at the first query's round 2: what the shared search posts after
    // that (the warnings of the later queries' rounds) is not among its messages.
    // Two archives that fail alone: the formats before them are whole.
    Rounds {
        name: "subject3_two_archives",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &["tests/fasta/psiblast/tk.faa"],
        options: &["-num_iterations", "3"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        formats: &["6", "11", "11"],
        ..SHARED
    },
    Rounds {
        name: "subject3_later_posts",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &[
            "tests/fasta/psiblast/tk.faa",
            "tests/fasta/psiblast/ps15b4_q3nh.faa",
            "tests/fasta/psiblast/q4c_tk_pol.faa",
        ],
        options: &["-num_iterations", "3"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        ..SHARED
    },
    // The archive ends at the first query's round 2, then the search fails at the second query:
    // the archive holds its own error, and neither the search's nor the posts before it.
    Rounds {
        name: "subject3_then_search_fails",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &["tests/fasta/psiblast/tk.faa"],
        last_query: X_ONLY,
        options: &["-num_iterations", "3"],
        end: End::SearchFails("Could not calculate ungapped Karlin-Altschul parameters"),
        ..SHARED
    },
    // A format that cuts the lists before the PSSM (XML) between outfmt 6 and the archive: its own
    // search runs before the archive's own search, so it is whole when the archive's error ends the
    // call, as with `LOSAT_X_PSIARCH=0`.
    Rounds {
        name: "subject3_xml_between",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &["tests/fasta/psiblast/tk.faa"],
        options: &["-num_iterations", "3"],
        formats: &["6", "5", "11"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        ..SHARED
    },
    // XML after the archive: the archive's own search runs before XML's, so the archive's error
    // ends the call before XML's search writes anything.
    Rounds {
        name: "subject3_xml_after",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &["tests/fasta/psiblast/tk.faa"],
        options: &["-num_iterations", "3"],
        formats: &["6", "11", "5"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        unwritten: &[2],
        ..SHARED
    },
    // The archive stops at round 1's boundary with XML between: it runs alone from there after
    // XML's search, where the archive's own search runs.
    Rounds {
        name: "f1_xml_between",
        formats: &["6", "5", "11"],
        ..WEAK
    },
    // The archive stops at the first query's boundary, then the search fails at the second query:
    // the archive holds the first bytes of its own run and no error archive.
    Rounds {
        name: "f1_then_search_fails",
        last_query: X_ONLY,
        end: End::SearchFails("Could not calculate ungapped Karlin-Altschul parameters"),
        reach: (true, false),
        ..WEAK
    },
    // A first query that finds nothing (its archive is whole after round 1), then `WEAK`'s: the
    // archive's own run starts again after the first query's whole archive and the second
    // query's first round.
    Rounds {
        name: "f1_after_no_hits",
        query: &[
            "tests/fasta/psiblast/rnd.faa",
            "tests/db_search/ids/pweak_r_q3.faa",
        ],
        options: &[
            "-num_iterations",
            "2",
            "-max_target_seqs",
            "1",
            "-evalue",
            "1e-5",
        ],
        ..WEAK
    },
    // Two subjects at two rounds (the case of the row `db.ps15b.subj.tk.it2.11`): the archive fails
    // alone at round 2, after the other formats are whole.
    Rounds {
        name: "subject2",
        subject: Some("tests/fasta/psiblast/ps5_subj_two.faa"),
        query: &["tests/fasta/psiblast/tk.faa"],
        formats: &["0", "6", "7", "11"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        ..SHARED
    },
    // A `-subject` search whose first round finds nothing: no round 2, so the archive is whole.
    // Outfmt 7, whose comment lines are written without hits (outfmt 6 writes nothing here).
    Rounds {
        name: "subject_no_hits",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &["tests/fasta/psiblast/rnd.faa"],
        options: &["-num_iterations", "2", "-evalue", "1e-50"],
        formats: &["7", "11"],
        ..SHARED
    },
    // `-parse_seqids` without taxids.
    Rounds {
        name: "parsed_ids",
        database: Some("tests/db_search/hr2/aH2"),
        query: &["tests/db_search/hr2/d5_qS.faa"],
        options: &["-evalue", "10", "-num_iterations", "2"],
        ..SHARED
    },
    // `-parse_seqids` with taxids, the taxonomy database absent and present.
    Rounds {
        name: "taxids_taxdb_absent",
        ..TAXIDS
    },
    // Outfmt 7's end posts the warning of its formatter (no taxonomy database) after the last
    // round: a post of outfmt 7, not of the archive, whether the archive is whole or failed.
    Rounds {
        name: "epilog_posts",
        formats: &["7 std sscinames", "11"],
        ..TAXIDS
    },
    // One round: the archive joins the search of outfmt 7 too.
    Rounds {
        name: "one_round_epilog_posts",
        options: &["-num_iterations", "1"],
        formats: &["7 std sscinames", "11"],
        ..TAXIDS
    },
    Rounds {
        name: "subject3_epilog_posts",
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: &["tests/fasta/psiblast/tk.faa"],
        options: &["-num_iterations", "3"],
        formats: &["7 std sscinames", "11"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        ..SHARED
    },
    Rounds {
        name: "taxids_taxdb_good",
        envs: &["taxdb"],
        ..TAXIDS
    },
    Rounds {
        name: "seqidlist",
        options: &[
            "-num_iterations",
            "2",
            "-seqidlist",
            "tests/db_search/seqidlist/sl_ff.txt",
        ],
        ..TAXIDS
    },
    // A database list whose volumes hold the same id (another holder: the lookup gives another
    // sequence first).
    Rounds {
        name: "two_databases",
        database: Some("tests/db_search/hr2/aH2 tests/db_search/multidb/pP"),
        query: &["tests/db_search/hr2/d5_qS.faa"],
        options: &["-evalue", "10", "-num_iterations", "2"],
        reach: (true, true),
        ..SHARED
    },
    // A `taxdb.btd` shorter than its `taxdb.bti` says: NCBI saves a message of it in the archive at
    // each lookup of the last taxid, so LOSAT ends with an error before the archive of the round
    // that holds one (line RG-ID item S1): round 2's where the PSSM reads one by one (round 1's is
    // written), the first where the archive's own run prefetches, at rounds, at one round and after
    // the organism report.
    Rounds {
        name: "short_btd_lookup",
        envs: &["taxdb_offset_error_pf0"],
        unwritten: &[],
        reach: (true, true),
        ..SHORT_BTD
    },
    Rounds {
        name: "short_btd_prefetch",
        ..SHORT_BTD
    },
    Rounds {
        name: "short_btd_prefetch_one_round",
        options: &["-num_iterations", "1"],
        ..SHORT_BTD
    },
    Rounds {
        name: "short_btd_prefetch_organisms",
        formats: &["18", "11"],
        ..SHORT_BTD
    },
    // The texts of the prefetch's loads where a run of the archive alone prefetches too
    // (`PRE_FETCH_SEQS_LIMIT` `INT_MAX`): its first round's messages hold them. At rounds, at one
    // round, and after the organism report, whose search the archive shares at any setting (so
    // its archive is compared with that of a call of outfmt 11 alone).
    Rounds {
        name: "prefetch_posts",
        database: Some("tests/db_search/ids/prd_ax"),
        query: &["tests/db_search/ids/prd_q.faa"],
        envs: &["taxdb_count_larger_pfmax"],
        reach: (true, true),
        ..SHARED
    },
    Rounds {
        name: "prefetch_posts_one_round",
        database: Some("tests/db_search/ids/prd_ax"),
        query: &["tests/db_search/ids/prd_q.faa"],
        options: &["-num_iterations", "1"],
        envs: &["taxdb_count_larger_pfmax"],
        ..SHARED
    },
    Rounds {
        name: "prefetch_posts_organisms",
        database: Some("tests/db_search/ids/prd_ax"),
        query: &["tests/db_search/ids/prd_q.faa"],
        formats: &["18", "11"],
        envs: &["taxdb_count_larger_pfmax"],
        reach: (true, true),
        ..SHARED
    },
    // The archive after the organism report (outfmt 18), whose search it shares at any setting: at
    // rounds it stops where its own run may differ, as after a format that cuts a copy of the
    // lists after the PSSM (`=0` writes it of the report's reads). Round 2's
    // PSSM reads OID 6 with the report's prefetch (`WEAK`), and the report's reads of the taxonomy
    // database take its message from the archive (`organisms_count_larger`).
    Rounds {
        name: "organisms_weak",
        formats: &["18", "11"],
        envs: &["pf1000", "plain"],
        own_shares: true,
        ..WEAK
    },
    Rounds {
        name: "organisms_weak_6_between",
        formats: &["18", "6", "11"],
        envs: &["pf1000"],
        own_shares: true,
        ..WEAK
    },
    Rounds {
        name: "organisms_weak_after_7",
        formats: &["7", "18", "11"],
        envs: &["pf1000"],
        own_shares: true,
        ..WEAK
    },
    ORGANISMS_COUNT_LARGER,
    // Where the archive's own run reads as the report's search does, it goes on in that search.
    Rounds {
        name: "organisms_taxids",
        formats: &["18", "11"],
        ..TAXIDS
    },
    // Each format after the archive as its call alone: the organism report rides the archive's
    // search, and outfmt 6 has a search of its own; their runs prefetch (pf1000, plain) where the
    // archive's does not (`WEAK`), so their round 2 may search another PSSM than the archive's
    // (psiblast [11,18], line PSIR).
    Rounds {
        name: "organisms_after_archive",
        formats: &["11", "18"],
        envs: &["pf0", "pf1000", "plain"],
        reach: (false, false),
        own_shares: true,
        ..WEAK
    },
    Rounds {
        name: "table_after_archive",
        formats: &["11", "6"],
        envs: &["pf0", "pf1000", "plain"],
        reach: (false, false),
        own_shares: true,
        ..WEAK
    },
    // The pairwise report after the archive, in a search of its own: its call alone reads the PSSM
    // of round 1 without a refusal (`HELD_ID` at pf0), and so does it in the call.
    Rounds {
        name: "pairwise_after_archive",
        formats: &["11", "0"],
        envs: &["pf0"],
        reach: (false, false),
        own_shares: true,
        ..HELD_ID
    },
    // Unchanged: the organism report before the archive at one round (no PSSM after it).
    Rounds {
        name: "organisms_one_round",
        formats: &["18", "11"],
        options: &["-num_iterations", "1", "-max_target_seqs", "1"],
        reach: (false, false),
        ..WEAK
    },
    // Where the rule refuses the archive a search that another format's reads decide (PHI-BLAST;
    // `-subject` with `-in_msa`), the archive after the organism report stops before
    // round 1 of the report's search and runs alone: the report's reads of the taxonomy database
    // take its message from the archive, and the archive's error at round 2 does not cut the
    // report.
    Rounds {
        name: "organisms_phi",
        pattern: Some("tests/fixtures/phi/cx12c.pat"),
        reach: (false, true),
        ..ORGANISMS_COUNT_LARGER
    },
    Rounds {
        name: "organisms_phi_after_7",
        formats: &["7", "18", "11"],
        pattern: Some("tests/fixtures/phi/cx12c.pat"),
        reach: (false, true),
        ..ORGANISMS_COUNT_LARGER
    },
    Rounds {
        name: "organisms_subject_msa",
        subject: Some("tests/fasta/PajaWSV.faa"),
        msa: Some("tests/fixtures/msa/ps6_b_db_0.aln"),
        formats: &["18", "11"],
        end: End::ArchiveFails(SUBJECT_ROUND_2),
        reach: (false, true),
        own_shares: true,
        ..SHARED
    },
    // A PSSM file at rounds: the report and the archive are one search, which writes the call's
    // PSSM file (that of a call of the report alone); the archive's run alone writes none, here
    // where its own PSSMs differ from the report's (`WEAK`), so the file is written once.
    Rounds {
        name: "organisms_weak_out_pssm",
        formats: &["18", "11"],
        envs: &["pf1000"],
        reach: (true, true),
        own_shares: true,
        pssm_files: &["-out_pssm"],
        ..WEAK
    },
    Rounds {
        name: "organisms_weak_ascii_pssm_last",
        options: &[
            "-num_iterations",
            "2",
            "-max_target_seqs",
            "1",
            "-save_pssm_after_last_round",
        ],
        formats: &["18", "11"],
        envs: &["pf1000"],
        reach: (true, true),
        own_shares: true,
        pssm_files: &["-out_ascii_pssm"],
        ..WEAK
    },
    // The boundary after the last round alone, where the PSSM is saved: one round of an alignment
    // query (`WEAK`'s twice, `-in_msa`), whose check says "may differ" there and nowhere before,
    // so the archive runs alone again; without the saved PSSM that boundary is no matter.
    Rounds {
        name: "files_weak_msa_last_boundary",
        msa: Some("tests/fixtures/msa/pweak_r_q3.aln"),
        options: &["-max_target_seqs", "1", "-save_pssm_after_last_round"],
        envs: &["pf1000"],
        own_shares: true,
        pssm_files: &["-out_pssm", "-out_ascii_pssm"],
        ..WEAK
    },
    Rounds {
        name: "files_weak_msa_unsaved",
        msa: Some("tests/fixtures/msa/pweak_r_q3.aln"),
        options: &["-max_target_seqs", "1"],
        envs: &["pf1000"],
        reach: (true, false),
        own_shares: true,
        pssm_files: &["-out_pssm"],
        ..WEAK
    },
    // The PSSM files of a table or a pairwise report and the archive in one search: written once,
    // where the check says "same" at every boundary and where the archive runs alone again.
    Rounds {
        name: "files_6_11",
        options: &["-num_iterations", "2"],
        formats: &["6", "11"],
        envs: &["plain"],
        reach: (true, false),
        own_shares: true,
        pssm_files: &["-out_pssm"],
        ..TAXIDS
    },
    Rounds {
        name: "files_0_11_it3",
        options: &["-num_iterations", "3"],
        formats: &["0", "11"],
        envs: &["plain"],
        reach: (true, false),
        own_shares: true,
        pssm_files: &["-out_ascii_pssm"],
        ..TAXIDS
    },
    Rounds {
        name: "files_18_11_last",
        options: &["-num_iterations", "2", "-save_pssm_after_last_round"],
        formats: &["18", "11"],
        envs: &["taxdb"],
        reach: (true, false),
        own_shares: true,
        pssm_files: &["-out_pssm", "-out_ascii_pssm"],
        ..TAXIDS
    },
    Rounds {
        name: "files_6_11_11_it3_each",
        options: &["-num_iterations", "3", "-save_each_pssm"],
        formats: &["6", "11", "11"],
        envs: &["plain"],
        reach: (true, false),
        own_shares: true,
        pssm_files: &["-out_pssm", "-out_ascii_pssm"],
        ..TAXIDS
    },
    Rounds {
        name: "files_6_11_it3_last",
        options: &["-num_iterations", "3", "-save_pssm_after_last_round"],
        formats: &["6", "11"],
        envs: &["plain"],
        reach: (true, false),
        own_shares: true,
        pssm_files: &["-out_pssm", "-out_ascii_pssm"],
        ..TAXIDS
    },
    Rounds {
        name: "files_weak_6_11",
        options: &["-num_iterations", "2", "-max_target_seqs", "1"],
        formats: &["6", "11"],
        envs: &["pf1000"],
        reach: (true, true),
        own_shares: true,
        pssm_files: &["-out_ascii_pssm"],
        ..WEAK
    },
    Rounds {
        name: "files_weak_0_11_it3_each",
        options: &[
            "-num_iterations",
            "3",
            "-max_target_seqs",
            "1",
            "-save_each_pssm",
        ],
        formats: &["0", "11"],
        envs: &["pf1000"],
        reach: (true, true),
        own_shares: true,
        pssm_files: &["-out_pssm"],
        ..WEAK
    },
    Rounds {
        name: "files_weak_6_11_11_it3_last",
        options: &[
            "-num_iterations",
            "3",
            "-max_target_seqs",
            "1",
            "-save_pssm_after_last_round",
        ],
        formats: &["6", "11", "11"],
        envs: &["pf1000"],
        reach: (true, true),
        own_shares: true,
        pssm_files: &["-out_pssm", "-out_ascii_pssm"],
        ..WEAK
    },
    Rounds {
        name: "files_weak_6_11_each_last",
        options: &[
            "-num_iterations",
            "2",
            "-max_target_seqs",
            "1",
            "-save_each_pssm",
            "-save_pssm_after_last_round",
        ],
        formats: &["6", "11"],
        envs: &["pf1000"],
        reach: (true, true),
        own_shares: true,
        pssm_files: &["-out_pssm", "-out_ascii_pssm"],
        ..WEAK
    },
    Rounds {
        name: "files_weak_18_11_it3_each",
        options: &[
            "-num_iterations",
            "3",
            "-max_target_seqs",
            "1",
            "-save_each_pssm",
        ],
        formats: &["18", "11"],
        envs: &["pf1000"],
        reach: (true, true),
        own_shares: true,
        pssm_files: &["-out_pssm", "-out_ascii_pssm"],
        ..WEAK
    },
    // The archive's own run makes a next PSSM of other reads than the first format's, so its later
    // rounds would be apart (`APART`): it stops at that boundary, before the first format's PSSM
    // messages and files, whose posts are not its own, and runs alone. Where it went on it took
    // them, and a later stop then cut it at the wrong byte.
    Rounds {
        name: "apart_6_11",
        formats: &["6", "11"],
        ..APART
    },
    Rounds {
        name: "files_apart_6_11",
        formats: &["6", "11"],
        pssm_files: &["-out_ascii_pssm"],
        ..APART
    },
    Rounds {
        name: "files_apart_18_11",
        formats: &["18", "11"],
        pssm_files: &["-out_ascii_pssm"],
        ..APART
    },
    Rounds {
        name: "apart_it3_6_11",
        formats: &["6", "11"],
        ..APART_IT3
    },
    Rounds {
        name: "apart_it3_18_11",
        formats: &["18", "11"],
        ..APART_IT3
    },
    Rounds {
        name: "files_apart_posts_18_11_it3",
        options: &["-num_iterations", "3", "-inclusion_ethresh", "1e-60"],
        formats: &["18", "11"],
        ..APART_POSTS
    },
    Rounds {
        name: "files_apart_posts_18_11_last",
        options: &[
            "-num_iterations",
            "2",
            "-inclusion_ethresh",
            "1e-60",
            "-save_pssm_after_last_round",
        ],
        formats: &["18", "11"],
        ..APART_POSTS
    },
    // One round that saves its PSSM, made of the organism report's reads: the archive runs alone
    // (`ArchiveShare::Alone`).
    Rounds {
        name: "files_one_round_18_11_last",
        options: &[
            "-num_iterations",
            "1",
            "-inclusion_ethresh",
            "1e-60",
            "-save_pssm_after_last_round",
        ],
        formats: &["18", "11"],
        pssm_files: &["-out_ascii_pssm"],
        reach: (false, true),
        ..APART
    },
    Rounds {
        name: "files_found_query_6_11",
        formats: &["6", "11"],
        ..FOUND_QUERY
    },
    Rounds {
        name: "files_found_query_0_11",
        formats: &["0", "11"],
        ..FOUND_QUERY
    },
    Rounds {
        name: "files_found_query_18_11",
        formats: &["18", "11"],
        ..FOUND_QUERY
    },
    // The archive's run alone again after the shared search has none of the call's other
    // formats: with them, its PSSM reads would walk the subjects out of their order and refuse
    // the read of an id that another subject holds, which the archive alone makes. Each format is
    // that of a call of it alone, through `run` and `run_collect`.
    Rounds {
        name: "held_id_0_18_11",
        formats: &["0", "18", "11"],
        ..HELD_ID
    },
    Rounds {
        name: "held_id_1_18_11",
        formats: &["1", "18", "11"],
        ..HELD_ID
    },
    Rounds {
        name: "held_prf_0_18_11",
        formats: &["0", "18", "11"],
        ..HELD_PRF
    },
    Rounds {
        name: "held_prf_1_18_11",
        formats: &["1", "18", "11"],
        ..HELD_PRF
    },
    // The once-per-run post of a header's UTF8String (`UTF8_LATER`) stays where the archive's
    // own run makes it: after outfmt 6 and 7 at one round, and at two rounds, where the first
    // query's PSSM reads OID 0 by that id (and the archive runs again alone).
    Rounds {
        name: "utf8_post_later",
        ..UTF8_LATER
    },
    Rounds {
        name: "utf8_post_later_7",
        formats: &["7 qseqid evalue bitscore", "11"],
        ..UTF8_LATER
    },
    Rounds {
        name: "utf8_post_later_rounds",
        options: &["-evalue", "1e-5", "-num_iterations", "2"],
        reach: (true, true),
        ..UTF8_LATER
    },
    // The same post where the search then fails: the second query's Seq-aligns read OID 0 after
    // the first query's prefetch posted the warning, then a header that NCBI's read fails on
    // (`pz_dmg`). The archive of the joined call is the error archive of a call of it alone, with
    // the warning where its own read posts it (NCBI 2.17.0's `-outfmt 11` alone: 803.10 once,
    // exit status 255); with `LOSAT_X_PSIARCH=0` the call ends before the archive's own search.
    Rounds {
        name: "utf8_post_later_then_search_fails",
        database: Some(
            "tests/db_search/t5/pdo_none tests/db_search/t5/pds tests/db_search/t5/pz_dmg",
        ),
        end: End::SearchFails("unexpected tag: GeneralString (27)"),
        ..UTF8_LATER
    },
    // PHI-BLAST: the rule refuses, so the archive has its own search.
    Rounds {
        name: "phi",
        pattern: Some("tests/fixtures/phi/gkvg.pat"),
        options: &["-num_iterations", "2", "-max_target_seqs", "1"],
        reach: (false, true),
        ..TAXIDS
    },
];

/// The environments `child_rounds` runs in: the reader's prefetch limit that the frozen rows of
/// `WEAK` set (`db.id.wkb.ps.r.i2.m1.pf0.6` and `.pf1000.6`; with it unset LOSAT refuses that
/// input, as it cannot order NCBI's loads): one-by-one reads, and the prefetch of every report; and
/// the environments of the taxonomy database's cases.
const ROUNDS_ENVS: [(&str, &[(&str, &str)]); 8] = [
    ("pf0", &[("PRE_FETCH_SEQS_LIMIT", "0")]),
    ("pf1000", &[("PRE_FETCH_SEQS_LIMIT", "1000")]),
    ("plain", &[]),
    ("taxdb", &[("BLASTDB", "tests/seqdb/taxdb/good")]),
    (
        "taxdb_offset_error_pf0",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "0"),
            ("BLASTDB", "tests/seqdb/taxdb/offset_last_past_end"),
        ],
    ),
    (
        "taxdb_offset_error_pfmax",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "2147483647"),
            ("BLASTDB", "tests/seqdb/taxdb/offset_last_past_end"),
        ],
    ),
    (
        "taxdb_count_larger",
        &[("BLASTDB", "tests/seqdb/taxdb/count_larger")],
    ),
    (
        "taxdb_count_larger_pfmax",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "2147483647"),
            ("BLASTDB", "tests/seqdb/taxdb/count_larger"),
        ],
    ),
];

/// The query of `QUERY` with a hyphen and a digit in its sequence: posts of the reader that the
/// first format of a search writes once and the archive keeps of its queries.
fn query_with_posts() -> Vec<u8> {
    let text = std::fs::read(QUERY).unwrap();
    let line = text.iter().position(|&b| b == b'\n').unwrap() + 1;
    let mut posted = text[..line].to_vec();
    posted.extend_from_slice(b"M-1");
    posted.extend_from_slice(&text[line..]);
    posted
}

/// One case of the test: its name, the query, the rounds, the other options and the formats.
struct Case {
    context: String,
    query: Vec<u8>,
    iterations: &'static str,
    options: &'static [&'static str],
    formats: &'static [&'static str],
}

fn cases() -> Vec<Case> {
    let mut cases = Vec::new();
    for (query, name) in [
        (std::fs::read(QUERY).unwrap(), "plain"),
        (query_with_posts(), "with posts"),
    ] {
        for iterations in ITERATIONS {
            for (options, format_lists) in CASE_OPTIONS {
                for &formats in format_lists {
                    cases.push(Case {
                        context: format!(
                            "{name}, -num_iterations {iterations} {options:?}, {formats:?}"
                        ),
                        query: query.clone(),
                        iterations,
                        options,
                        formats,
                    });
                }
            }
        }
    }
    cases
}

fn outcome(query: &[u8], iterations: &str, options: &[&str], formats: &[&str]) -> Outcome {
    let mut argv = vec![
        "-num_iterations",
        iterations,
        "-inclusion_ethresh",
        "5",
        "-max_target_seqs",
        "2",
    ];
    argv.extend_from_slice(options);
    let search = validate(Program::Psiblast, &argv).unwrap();
    let (records, _) = read_inputs(&search, query, b"").unwrap();
    let inputs = Inputs::database(&records, DATABASE).named(QUERY, "ignored");
    run_collect(&search, inputs, formats).unwrap()
}

/// psiblast's arguments of a search of `QUERY` in `DATABASE` with `options`, as the Web adapter
/// parses its argv.
fn command(options: &[&str]) -> Commands {
    let argv = ["losat", "psiblast", "-query", QUERY, "-db", DATABASE]
        .into_iter()
        .chain(options.iter().copied());
    try_parse_cli(argv, None).expect("psiblast's argv").command
}

/// The files that the child process of one setting wrote (`child_outcomes`, `child_reach`).
struct Child {
    dir: TempPath,
}

impl Child {
    /// Runs the test `test` (`child_outcomes` or `child_reach`) in a child process of this test
    /// binary, with no `LOSAT_` variable of this process but `LOSAT_X_PSIARCH` set to `switch`
    /// (`None`: unset) and the variables `vars`.
    fn run(label: &str, test: &str, switch: Option<&str>, vars: &[(&str, &str)]) -> Child {
        let dir = unique_dir(&format!("psiarch_join_{label}"));
        let mut command = Command::new(std::env::current_exe().expect("test binary"));
        for (name, _) in std::env::vars_os() {
            let text = name.to_string_lossy();
            // The variables that change what the reader prefetches or how it batches
            // (`tests/library_api.rs` skips on them too): each case sets what it needs.
            if text.starts_with("LOSAT_")
                || text.starts_with("NCBI")
                || matches!(&*text, "PRE_FETCH_SEQS_LIMIT" | "BATCH_SIZE" | "BLASTDB")
                || name == CHILD
                || name == REACH_CALL
                || name == REACH_ENTRY
                || name == ROUNDS_ENV
            {
                command.env_remove(name);
            }
        }
        if let Some(value) = switch {
            command.env(SWITCH, value);
        }
        command.envs(vars.iter().copied());
        let output = command
            .args([
                child_test_name(test).as_str(),
                "--exact",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(CHILD, dir.path())
            .output()
            .expect("run the child");
        assert!(
            output.status.success(),
            "child {label} failed: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            dir.join("done").exists(),
            "child {label} did not search: {}",
            String::from_utf8_lossy(&output.stdout)
        );
        Child { dir }
    }

    fn file(&self, name: &str) -> Vec<u8> {
        std::fs::read(self.dir.join(name)).unwrap_or_else(|error| panic!("{name}: {error}"))
    }

    fn text(&self, name: &str) -> String {
        String::from_utf8_lossy(&self.file(name)).into_owned()
    }

    /// The names and bytes of the files in the folder `name`, in the order of their names.
    fn files(&self, name: &str) -> Vec<(String, Vec<u8>)> {
        let folder = self.dir.join(name);
        let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(&folder)
            .unwrap_or_else(|error| panic!("{name}: {error}"))
            .map(|entry| {
                let path = entry.expect(name).path();
                let file = path.file_name().unwrap().to_string_lossy().into_owned();
                (file, std::fs::read(&path).expect(name))
            })
            .collect();
        files.sort();
        files
    }
}

fn child_test_name(test: &str) -> String {
    match module_path!().split_once("::") {
        Some((_, path)) => format!("{path}::{test}"),
        None => test.to_string(),
    }
}

/// The calls of one child process (`CHILD` holds the directory to write to): the grouping of each
/// of `CUT_LISTS` with each of `CUT_OPTIONS` (`groups<o>-<n>`), and of each case (`case<n>-`) the
/// reports (`report<i>`), the diagnostics and the rest of the outcome (`rest`, its `Debug` text);
/// without `CHILD` it does nothing.
#[test]
fn child_outcomes() {
    let Some(dir) = std::env::var_os(CHILD) else {
        return;
    };
    let dir = Path::new(&dir);
    let write = |name: &str, bytes: &[u8]| std::fs::write(dir.join(name), bytes).expect(name);
    for (option_index, options) in CUT_OPTIONS.into_iter().enumerate() {
        let command = command(options);
        for (index, numbers) in CUT_LISTS.into_iter().enumerate() {
            write(
                &format!("groups{option_index}-{index}"),
                format!("{:?}", search_groups(&command, numbers, None)).as_bytes(),
            );
        }
    }
    for (index, case) in cases().into_iter().enumerate() {
        let outcome = outcome(&case.query, case.iterations, case.options, case.formats);
        assert_eq!(outcome.reports.len(), case.formats.len());
        for (report_index, report) in outcome.reports.iter().enumerate() {
            write(&format!("case{index}-report{report_index}"), &report.bytes);
        }
        write(&format!("case{index}-diagnostics"), &outcome.diagnostics);
        let rest = format!(
            "{:?}\n{:?}\n{:?}\n",
            outcome.hsps, outcome.rounds, outcome.query_stats
        );
        write(&format!("case{index}-rest"), rest.as_bytes());
    }
    write("done", b"");
}

/// The folder of the PSSM files that the calls of `case` write (`Rounds::pssm_files`), in the
/// folder `dir` of the child process.
fn pssm_folder(dir: &Path, case: &Rounds) -> std::path::PathBuf {
    dir.join(format!("{}-pssm", case.name))
}

/// Calls `call` with the search and the inputs of `case`, whose PSSM files go into its folder in
/// `dir` (`pssm_folder`).
fn with_inputs<R>(case: &Rounds, dir: &Path, call: impl FnOnce(&Search, Inputs<'_>) -> R) -> R {
    let folder = pssm_folder(dir, case);
    let files: Vec<String> = case
        .pssm_files
        .iter()
        .map(|option| {
            let name = folder.join(option.trim_start_matches('-'));
            name.to_str().expect("a UTF-8 folder").to_string()
        })
        .collect();
    let mut options = case.options.to_vec();
    for (option, file) in case.pssm_files.iter().zip(&files) {
        options.extend([*option, file.as_str()]);
    }
    if !files.is_empty() {
        std::fs::create_dir_all(&folder).expect("the PSSM files' folder");
    }
    let search = validate(Program::Psiblast, &options).unwrap();
    let subject = case
        .subject
        .map(|path| std::fs::read(path).unwrap())
        .unwrap_or_default();
    let query: Vec<u8> = case
        .query
        .iter()
        .flat_map(|path| std::fs::read(path).unwrap())
        .chain(case.last_query.bytes())
        .collect();
    let (records, subjects) = match case.msa {
        Some(_) => (
            Vec::new(),
            read_fasta(Program::Psiblast, Role::Subject, &subject).unwrap(),
        ),
        None => read_inputs(&search, &query, &subject).unwrap(),
    };
    let pattern = case.pattern.map(|path| std::fs::read(path).unwrap());
    let inputs = match (case.database, case.msa) {
        (Some(database), None) => {
            Inputs::database(&records, database).named(case.query[0], "ignored")
        }
        (Some(database), Some(msa)) => {
            Inputs::msa_database(Path::new(msa), database).named("ignored", "ignored")
        }
        (None, Some(msa)) => {
            Inputs::msa(Path::new(msa), &subjects).named("ignored", case.subject.unwrap())
        }
        (None, None) => {
            Inputs::new(&records, &subjects).named(case.query[0], case.subject.unwrap())
        }
    };
    let inputs = match &pattern {
        Some(pattern) => inputs.phi_pattern(pattern),
        None => inputs,
    };
    call(&search, inputs)
}

/// The reports of `formats` of a call of `run` (with `Vec` writers, which keep the bytes of a call
/// that fails), its diagnostics and its result.
fn reports_of(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
) -> (Vec<Vec<u8>>, Vec<u8>, Result<(), losat::api::Error>) {
    let mut writers: Vec<Vec<u8>> = formats.iter().map(|_| Vec::new()).collect();
    let mut diagnostics = Vec::new();
    let result = {
        let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = formats
            .iter()
            .copied()
            .zip(writers.iter_mut())
            .map(|(outfmt, writer)| (outfmt, writer as &mut (dyn std::io::Write + Send)))
            .collect();
        run(search, inputs, &mut reports, &mut diagnostics)
    };
    (writers, diagnostics, result)
}

/// The calls of `case` (`run`, `run_collect`, and each format alone), their bytes into `dir`: the
/// reports (`<name>-report<i>`; of a call that fails, what the writers hold), the diagnostics, the
/// error text (`<name>-error`, empty without one), of a call that succeeds the rest of the outcome
/// (`<name>-rest`), the archive of a call of outfmt 11 alone (`<name>-alone`), and the folder of
/// each call's PSSM files (`<name>-pssm-<call>`: `run`, `collect`, `alone`, `alone<i>`).
fn rounds_call(dir: &Path, case: &Rounds) {
    let write = |name: &str, bytes: &[u8]| {
        std::fs::write(dir.join(format!("{}-{name}", case.name)), bytes).expect(name)
    };
    // The PSSM files of the call just made, into a folder of their own.
    let keep_pssm_files = |call: &str| {
        if case.pssm_files.is_empty() {
            return;
        }
        let folder = pssm_folder(dir, case);
        let kept = dir.join(format!("{}-pssm-{call}", case.name));
        std::fs::rename(&folder, kept).expect("the call's PSSM files");
        std::fs::create_dir(&folder).expect("the PSSM files' folder");
    };
    with_inputs(case, dir, |search, inputs| {
        let reports_of = |formats: &[&str]| reports_of(search, inputs, formats);
        if case.refused_apart() && std::env::var_os(SWITCH).is_some() {
            let (_, _, result) = reports_of(case.formats);
            let error = result.expect_err(case.name).to_string();
            assert!(error.contains("two searches"), "{}: {error}", case.name);
            return;
        }
        let (writers, diagnostics, result) = reports_of(case.formats);
        keep_pssm_files("run");
        match (&result, case.end) {
            (Err(error), End::ArchiveFails(_) | End::SearchFails(_)) => {
                write("error", error.to_string().as_bytes())
            }
            (Ok(()), End::Whole) => write("error", b""),
            _ => panic!("{}: {result:?}", case.name),
        }
        for (index, bytes) in writers.iter().enumerate() {
            write(&format!("report{index}"), bytes);
        }
        write("diagnostics", &diagnostics);
        let collected = run_collect(search, inputs, case.formats);
        keep_pssm_files("collect");
        // The archive of a call of outfmt 11 alone.
        let (archive, _, _) = reports_of(&["11"]);
        write("alone", &archive[0]);
        keep_pssm_files("alone");
        if case.own_shares {
            // Each format of a call of it alone.
            for (index, outfmt) in case.formats.iter().enumerate() {
                let (alone, diagnostics, _) = reports_of(&[outfmt]);
                write(&format!("alone{index}"), &alone[0]);
                write(&format!("alone{index}-diagnostics"), &diagnostics);
                keep_pssm_files(&format!("alone{index}"));
            }
        }
        if case.end != End::Whole {
            // `run_collect` gives a call that fails as its error, without the reports.
            let Err(error) = collected else {
                panic!("{}: run_collect fails where run does", case.name)
            };
            write("collect-error", error.to_string().as_bytes());
        } else {
            // `run_collect` gathers the same call with its own rerun, and the records of the
            // search.
            let outcome = collected.unwrap_or_else(|error| panic!("{}: {error}", case.name));
            assert_eq!(outcome.reports.len(), case.formats.len());
            for (index, report) in outcome.reports.iter().enumerate() {
                write(&format!("collect-report{index}"), &report.bytes);
            }
            write("collect-diagnostics", &outcome.diagnostics);
            let rest = format!(
                "{:?}\n{:?}\n{:?}\n",
                outcome.hsps, outcome.rounds, outcome.query_stats
            );
            write("rest", rest.as_bytes());
        }
    });
}

/// The calls of `ROUNDS` in one child process (`CHILD` holds the directory to write to); without
/// `CHILD` it does nothing.
#[test]
fn child_rounds() {
    let Some(dir) = std::env::var_os(CHILD) else {
        return;
    };
    let label = std::env::var(ROUNDS_ENV).expect("the label of the environment");
    for case in ROUNDS
        .iter()
        .filter(|case| case.envs.contains(&label.as_str()))
    {
        rounds_call(Path::new(&dir), case);
    }
    std::fs::write(Path::new(&dir).join("done"), b"").expect("done");
}

/// The call of `REACH_CALL` (one of `REACH_CALLS`: outfmt 6 and the archive at its rounds; or a
/// case of `ROUNDS` through the entry point `REACH_ENTRY` alone), then the sides that the
/// conditional switches took, into `LOSAT_X_REACH`'s directory (`losat::write_reach_report`, as
/// the command line writes them at its end); without `CHILD` and `REACH_CALL` it does nothing.
#[test]
fn child_reach() {
    let (Some(dir), Some(call)) = (std::env::var_os(CHILD), std::env::var_os(REACH_CALL)) else {
        return;
    };
    if let Some(case) = ROUNDS.iter().find(|case| *case.name == *call) {
        let entry = std::env::var(REACH_ENTRY).expect("the entry point");
        // The call's end is checked by `the_archive_of_rounds_writes_the_bytes_of_its_own_run`.
        with_inputs(case, Path::new(&dir), |search, inputs| {
            match entry.as_str() {
                "run" => drop(reports_of(search, inputs, case.formats)),
                "run_collect" => drop(run_collect(search, inputs, case.formats)),
                _ => panic!("{REACH_ENTRY}={entry}"),
            }
        });
        losat::write_reach_report();
        std::fs::write(Path::new(&dir).join("done"), b"").expect("done");
        return;
    }
    let (_, iterations, _) = REACH_CALLS
        .into_iter()
        .find(|(name, ..)| *name == call)
        .expect("a call of REACH_CALLS");
    let query = std::fs::read(QUERY).unwrap();
    let outcome = outcome(&query, iterations, &[], &["6", "11"]);
    assert_eq!(outcome.reports.len(), 2);
    losat::write_reach_report();
    std::fs::write(Path::new(&dir).join("done"), b"").expect("done");
}

#[test]
fn the_archive_joining_a_search_changes_no_output() {
    let joined = Child::run("joined", "child_outcomes", None, &[]);
    let own = Child::run("own", "child_outcomes", Some("0"), &[]);
    // The default joins the archive to the search of the format before it where the options'
    // rule holds; `=0` does not.
    let groups =
        |child: &Child, options: usize, list: usize| child.text(&format!("groups{options}-{list}"));
    let one_search = format!("{:?}", vec![vec![0usize, 1]]);
    let apart = format!("{:?}", vec![vec![0usize], vec![1]]);
    let with_organisms = format!("{:?}", vec![vec![0usize], vec![1, 2]]);
    for options in 0..CUT_OPTIONS.len() {
        assert_eq!(
            groups(&own, options, 0),
            apart,
            "=0 {:?}",
            CUT_OPTIONS[options]
        );
        assert_eq!(
            groups(&own, options, 3),
            apart,
            "=0 {:?}",
            CUT_OPTIONS[options]
        );
        // The archive first, or with the organism report: its own search either way.
        for child in [&joined, &own] {
            assert_eq!(groups(child, options, 1), apart);
            assert_eq!(groups(child, options, 2), with_organisms);
        }
    }
    // One round: joined after format 6 and after format 0.
    assert_eq!(groups(&joined, 0, 0), one_search);
    assert_eq!(groups(&joined, 0, 3), one_search);
    // Rounds after the first: the archive joins too, and stops where its own run may differ
    // (Q-PSIARCH-ROUNDS=A, `api::alone`).
    assert_eq!(groups(&joined, 1, 0), one_search);
    assert_eq!(groups(&joined, 1, 3), one_search);
    // `-line_length`: joined after format 6 and after format 0, whose handler lines are not the
    // archive's (it saves those of `-outfmt 11` alone).
    assert_eq!(groups(&joined, 2, 0), one_search);
    assert_eq!(groups(&joined, 2, 3), one_search);
    for (index, case) in cases().into_iter().enumerate() {
        let context = &case.context;
        for (report_index, outfmt) in case.formats.iter().enumerate() {
            let name = format!("case{index}-report{report_index}");
            assert!(
                joined.file(&name) == own.file(&name),
                "{context}: -outfmt {outfmt}"
            );
        }
        let name = format!("case{index}-diagnostics");
        assert_eq!(
            joined.text(&name),
            own.text(&name),
            "{context}: diagnostics"
        );
        let name = format!("case{index}-rest");
        assert!(
            joined.file(&name) == own.file(&name),
            "{context}: hit records, rounds and statistics"
        );
        // The cut drops subjects: the archive (its lists before the cut) holds more alignments
        // than the table of outfmt 6 (its rows after the cut), so a joined archive written from
        // the cut lists would differ from its own search's.
        if case.formats == ["6", "11"] {
            let table = joined.file(&format!("case{index}-report0"));
            let archive = String::from_utf8_lossy(&joined.file(&format!("case{index}-report1")))
                .matches("denseg")
                .count();
            let rows = table
                .split(|&b| b == b'\n')
                .filter(|row| !row.is_empty())
                .count();
            assert!(
                archive > rows,
                "{context}: {archive} alignments, {rows} rows"
            );
        }
    }
}

// The sides of the switch's decision (`LOSAT_X_REACH`): a call whose options keep the rule takes
// the joined search, and the archive's own search too where the check of the PSSM's reads at a
// round's boundary says "may differ" (`ArchiveReads::boundary`); `=0` records nothing.
// The databases of which the check says "same" (without parsed Seq-ids, `-parse_seqids` with and
// without taxids, the taxonomy database present and absent, a list of seqids) are searched once,
// and so are the `-subject` searches, whose archive fails alone or is whole after one round;
// `WEAK` and the cases of another holder and of a load that posts take the archive's own search
// besides, an archive that a short `taxdb.btd` ends does not; PHI-BLAST takes its own search only.
// Their reports are those of `=0` (`the_archive_joining_a_search_changes_no_output`, whose cases
// make these calls, and `the_archive_of_rounds_writes_the_bytes_of_its_own_run`).
#[test]
fn the_join_runs_where_the_rule_holds() {
    let mut calls: Vec<(String, (bool, bool), &str, Vec<(&str, &str)>, &str)> = Vec::new();
    for (call, _, sides) in REACH_CALLS {
        calls.push((call.to_string(), sides, "", Vec::new(), ""));
    }
    for case in &ROUNDS {
        let label = case.envs[0];
        let vars = ROUNDS_ENVS
            .iter()
            .find(|(name, _)| *name == label)
            .unwrap()
            .1;
        // Each entry point records its own sides: `run`'s and `run_collect`'s reruns.
        for entry in ["run", "run_collect"] {
            calls.push((
                case.name.to_string(),
                case.reach,
                label,
                vars.to_vec(),
                entry,
            ));
        }
    }
    for (call, sides, label, vars, entry) in &calls {
        for switch in [None, Some("0")] {
            let reach = Reach::new(&format!("psiarch-{call}{entry}"));
            let mut env = vars.clone();
            env.extend([
                reach.var(),
                (REACH_CALL, call.as_str()),
                (ROUNDS_ENV, label),
                (REACH_ENTRY, entry),
            ]);
            Child::run(&format!("reach_{call}{entry}"), "child_reach", switch, &env);
            assert_eq!(
                reach.sides(SWITCH),
                if switch.is_some() {
                    (false, false)
                } else {
                    *sides
                },
                "{call} ({entry}), LOSAT_X_PSIARCH={switch:?}"
            );
        }
    }
}

// The archive of a search of rounds shares the search of the format before it and writes the bytes
// of its own run (Q-PSIARCH-ROUNDS=A): every report, the diagnostics, the hit records, the rounds
// and the statistics are those of `LOSAT_X_PSIARCH=0` (which writes each of these calls too),
// where the archive's own run differs from the shared search (`WEAK`), where it may (the other
// cases that run it again) and where it fails on its own (the `-subject` searches: the call's
// error is the archive's, where `=0` runs the archive's own search, after the formats searched
// before it are whole, and the archive ends with the error archive of its own run).
#[test]
fn the_archive_of_rounds_writes_the_bytes_of_its_own_run() {
    for (label, vars) in ROUNDS_ENVS {
        let vars: Vec<(&str, &str)> = vars.iter().copied().chain([(ROUNDS_ENV, label)]).collect();
        let joined = Child::run(&format!("rounds_{label}"), "child_rounds", None, &vars);
        let own = Child::run(
            &format!("rounds_{label}_own"),
            "child_rounds",
            Some("0"),
            &vars,
        );
        for case in ROUNDS.iter().filter(|case| case.envs.contains(&label)) {
            let context = format!("{}, {label}", case.name);
            for (index, outfmt) in case.formats.iter().enumerate() {
                let name = format!("{}-report{index}", case.name);
                let joined_bytes = joined.file(&name);
                let own_bytes = match (case.end, *outfmt) {
                    _ if case.own_shares => joined.file(&format!("{}-alone{index}", case.name)),
                    (End::SearchFails(_), "11") => {
                        assert!(
                            own.file(&name).is_empty(),
                            "{context}: the archive's own search"
                        );
                        let alone = own.file(&format!("{}-alone", case.name));
                        if case.name == "f1_then_search_fails" {
                            // Stopped at a boundary: the own run's first bytes, as many as written.
                            assert!(joined_bytes.len() < alone.len(), "{context}: whole");
                            alone[..joined_bytes.len()].to_vec()
                        } else {
                            alone
                        }
                    }
                    _ => own.file(&name),
                };
                assert!(
                    joined_bytes == own_bytes,
                    "{context}: -outfmt {outfmt}: {} bytes joined, {} own, first difference at {:?}",
                    joined_bytes.len(),
                    own_bytes.len(),
                    joined_bytes.iter().zip(&own_bytes).position(|(a, b)| a != b)
                );
                assert_eq!(
                    joined.file(&name).is_empty(),
                    case.unwritten.contains(&index),
                    "{context}: -outfmt {outfmt} empty"
                );
            }
            // Every archive of a call that ends whole or with the archive's error is that of a
            // call of outfmt 11 alone, also where `=0` shares the search
            // (`prefetch_posts_organisms`) and where several archives share one search (each
            // has the rounds' messages and its own error archive).
            let archives =
                case.formats.iter().enumerate().filter(|&(_, outfmt)| {
                    *outfmt == "11" && !matches!(case.end, End::SearchFails(_))
                });
            let settings: &[_] = match case.own_shares {
                true => &[(&joined, "joined")],
                false => &[(&joined, "joined"), (&own, "own")],
            };
            for (index, _) in archives {
                for &(child, setting) in settings {
                    assert!(
                        child.file(&format!("{}-alone", case.name))
                            == child.file(&format!("{}-report{index}", case.name)),
                        "{context}: {setting}: the archive {index} and that of a call of it alone"
                    );
                }
            }
            // The call's PSSM files, through `run` and `run_collect`, are those of a call of its
            // first format alone at both settings: its search writes them once, and the archive's
            // run alone writes none (where its own run writes other files, as here).
            if !case.pssm_files.is_empty() {
                assert!(case.own_shares, "{context}: each format alone");
                let files =
                    |child: &Child, call: &str| child.files(&format!("{}-pssm-{call}", case.name));
                let settings = [(&joined, "joined"), (&own, "own")];
                let written = if case.refused_apart() { 1 } else { 2 };
                for (child, setting) in settings.into_iter().take(written) {
                    let first = files(child, "alone0");
                    assert!(!first.is_empty(), "{context}: {setting}: no PSSM file");
                    for call in ["run", "collect"] {
                        assert!(
                            files(child, call) == first,
                            "{context}: {setting}: the PSSM files of {call}"
                        );
                    }
                }
                // Where the archive runs alone again, its own PSSM files are of its own reads, so a
                // run of it that wrote them after the search would change the call's files.
                let archive = files(&joined, "alone");
                assert!(!archive.is_empty(), "{context}: the archive's PSSM files");
                assert_eq!(
                    archive != files(&joined, "alone0"),
                    case.reach.1,
                    "{context}: the archive's own run writes other PSSM files"
                );
            }
            if case.refused_apart() {
                // `=0` writes nothing to compare with: `run`'s posts are the first format's.
                let first = joined.text(&format!("{}-alone0-diagnostics", case.name));
                for part in ["diagnostics", "collect-diagnostics"] {
                    let name = format!("{}-{part}", case.name);
                    assert_eq!(joined.text(&name), first, "{context}: {part}");
                }
                for index in 0..case.formats.len() {
                    assert!(
                        joined.file(&format!("{}-collect-report{index}", case.name))
                            == joined.file(&format!("{}-report{index}", case.name)),
                        "{context}: {index}: run and collected"
                    );
                }
                continue;
            }
            for part in ["diagnostics", "error"] {
                let name = format!("{}-{part}", case.name);
                assert_eq!(joined.text(&name), own.text(&name), "{context}: {part}");
            }
            if case.end == End::Whole {
                for (index, outfmt) in case.formats.iter().enumerate() {
                    let name = format!("{}-collect-report{index}", case.name);
                    assert!(
                        case.own_shares || joined.file(&name) == own.file(&name),
                        "{context}: -outfmt {outfmt} collected"
                    );
                    // `run` and `run_collect` write the same bytes.
                    assert!(
                        joined.file(&name) == joined.file(&format!("{}-report{index}", case.name)),
                        "{context}: -outfmt {outfmt} run and collected"
                    );
                }
                let name = format!("{}-collect-diagnostics", case.name);
                assert_eq!(joined.text(&name), own.text(&name), "{context}: collected");
            }
            let text = match case.end {
                End::Whole => {
                    let name = format!("{}-rest", case.name);
                    assert!(
                        joined.file(&name) == own.file(&name),
                        "{context}: hit records, rounds and statistics"
                    );
                    continue;
                }
                // The archive's own error, after the other formats' bytes (in today's order).
                End::ArchiveFails(text) | End::SearchFails(text) => text,
            };
            for part in ["error", "collect-error"] {
                let error = joined.text(&format!("{}-{part}", case.name));
                assert!(error.contains(text), "{context}: {part}: {error}");
            }
        }
    }
}

/// A writer that takes its first `left` bytes and fails from there.
struct Failing {
    left: usize,
}

impl std::io::Write for Failing {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self.left == 0 {
            return Err(std::io::Error::other("the writer is full"));
        }
        let taken = buf.len().min(self.left);
        self.left -= taken;
        Ok(taken)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

// The archive that failed alone ends the call with its own error, also where its error archive
// cannot be written: as the archive's own run, whose error a failed write after it does not
// replace.
#[test]
fn a_failed_write_of_the_error_archive_keeps_the_archives_error() {
    let case = ROUNDS.iter().find(|case| case.name == "subject3").unwrap();
    let search = validate(Program::Psiblast, case.options).unwrap();
    let query = std::fs::read(case.query[0]).unwrap();
    let subject = std::fs::read(case.subject.unwrap()).unwrap();
    let (records, subjects) = read_inputs(&search, &query, &subject).unwrap();
    let inputs = Inputs::new(&records, &subjects);
    let error_of = |archive: &mut (dyn std::io::Write + Send)| {
        let mut table = Vec::new();
        let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> =
            vec![("6", &mut table), ("11", archive)];
        run(&search, inputs, &mut reports, &mut std::io::sink())
            .expect_err("the archive fails at round 2")
            .to_string()
    };
    let mut whole = Vec::new();
    let error = error_of(&mut whole);
    assert!(error.contains("Empty reference for"), "{error}");
    let head = b"Blast4-archive ::= {";
    let last = whole.windows(head.len()).rposition(|bytes| bytes == head);
    let left = last.filter(|&at| at > 0).expect("an error archive");
    assert_eq!(error_of(&mut Failing { left }), error);
}

// Two archives of one search end each as its own run: `11 <spec>` has no error archive (NCBI's
// `PrintErrorArchive`), whichever comes first, and the one whose writer fails stops alone. The
// call's error is the first in the order of `LOSAT_X_PSIARCH=0`, whose archives' own search stops
// at the writer's failure in round 1, before either archive's error of round 2.
#[test]
fn each_archive_of_a_search_ends_as_its_own_run() {
    let case = ROUNDS.iter().find(|case| case.name == "subject3").unwrap();
    let search = validate(Program::Psiblast, case.options).unwrap();
    let query = std::fs::read(case.query[0]).unwrap();
    let subject = std::fs::read(case.subject.unwrap()).unwrap();
    let (records, subjects) = read_inputs(&search, &query, &subject).unwrap();
    let inputs = Inputs::new(&records, &subjects);
    let run_all = |reports: &mut [(&str, &mut (dyn std::io::Write + Send))]| {
        run(&search, inputs, reports, &mut std::io::sink())
            .expect_err("the archives fail")
            .to_string()
    };
    let alone = |outfmt: &str| {
        let mut bytes = Vec::new();
        run_all(&mut [(outfmt, &mut bytes)]);
        bytes
    };
    let (plain, spec) = (alone("11"), alone("11 qseqid"));
    assert!(plain.len() > spec.len() && plain.starts_with(&spec));
    for [first, second] in [["11", "11 qseqid"], ["11 qseqid", "11"], ["11", "11"]] {
        let own = |outfmt: &str| if outfmt == "11" { &plain } else { &spec };
        let (mut table, mut one, mut two) = (Vec::new(), Vec::new(), Vec::new());
        run_all(&mut [("6", &mut table), (first, &mut one), (second, &mut two)]);
        assert!(&one == own(first), "[6, {first}, {second}]: archive 1");
        assert!(&two == own(second), "[6, {first}, {second}]: archive 2");
        let (mut table, mut one) = (Vec::new(), Vec::new());
        let mut full = Failing { left: 100 };
        let error = run_all(&mut [("6", &mut table), (first, &mut one), (second, &mut full)]);
        assert!(
            &one == own(first),
            "[6, {first}, {second}]: the second's writer fails"
        );
        assert!(
            error.contains("the writer is full"),
            "[6, {first}, {second}]: the second's writer fails: {error}"
        );
        let (mut table, mut two) = (Vec::new(), Vec::new());
        let mut full = Failing { left: 0 };
        let error = run_all(&mut [("6", &mut table), (first, &mut full), (second, &mut two)]);
        assert!(
            error.contains("the writer is full"),
            "[6, {first}, {second}]: the first's writer fails: {error}"
        );
    }
}

// A PSSM file that cannot be written ends the call before its later searches: the archive that left
// the shared search at a round's boundary keeps the first bytes of its own run, though the error of
// an ASCII PSSM file comes after the other reports, which are whole. The same call
// with a file that can be written has the whole archive (`files_apart_6_11`).
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_cannot_be_written_ends_the_call_before_the_archives_run_alone() {
    let mut options = APART.options.to_vec();
    options.extend(["-out_ascii_pssm", "/dev/full"]);
    let search = validate(Program::Psiblast, &options).unwrap();
    let query = std::fs::read(APART.query[0]).unwrap();
    let (records, _) = read_inputs(&search, &query, b"").unwrap();
    let inputs = Inputs::database(&records, APART.database.unwrap());
    let call = |formats: &[&str]| {
        let (reports, _, result) = reports_of(&search, inputs, formats);
        let error = result.expect_err("the file cannot be written").to_string();
        assert!(
            error.contains("BLAST failed to write output"),
            "{formats:?}: {error}"
        );
        let collected = run_collect_written(&search, inputs, formats).expect_err("as `run`");
        assert_eq!(collected.error.to_string(), error);
        let written: Vec<Vec<u8>> = collected.reports.into_iter().map(|r| r.bytes).collect();
        assert!(written == reports, "{formats:?}: `run_collect_written`");
        reports
    };
    let (table, archive) = (call(&["6"]).remove(0), call(&["11"]).remove(0));
    let joined = call(&["6", "11"]);
    assert!(!table.is_empty() && joined[0] == table, "the table");
    let cut = &joined[1];
    assert!(!cut.is_empty() && cut.len() < archive.len(), "stopped");
    assert!(archive.starts_with(cut), "the archive's first bytes");
}

// The diagnostics of a call are what the command line's run of its first format writes to standard
// error, also where the archive that shares the search posts the byte of the query's title that
// its stream replaces (`Error: (803.7)`), at one round and at several, in either order
// (`docs/decisions/OWNER_DECISIONS.d/2285.md`, the row of `ReportOutputs::call_posts`).
#[test]
fn the_archives_own_posts_are_not_in_the_diagnostics_of_the_first_format() {
    let case = ROUNDS.iter().find(|case| case.name == "f1_6_11").unwrap();
    let query = std::fs::read(case.query[0]).unwrap();
    let residues = query.iter().position(|&byte| byte == b'\n').unwrap();
    let query = [&b">q1 bad \xE9 title"[..], &query[residues..]].concat();
    for rounds in ["1", "2"] {
        let options = ["-num_iterations", rounds];
        let search = validate(Program::Psiblast, &options).unwrap();
        let (records, _) = read_inputs(&search, &query, b"").unwrap();
        let inputs = Inputs::database(&records, case.database.unwrap());
        let posts = |formats: &[&str]| {
            let collected = run_collect(&search, inputs, formats).expect("searched");
            let (reports, posts, result) = reports_of(&search, inputs, formats);
            result.expect("searched");
            assert!(reports.iter().all(|report| !report.is_empty()));
            assert_eq!(posts, collected.diagnostics, "{formats:?}: `run_collect`");
            String::from_utf8_lossy(&posts).into_owned()
        };
        let (table, archive) = (posts(&["6"]), posts(&["11"]));
        assert!(archive.contains("Bad char [0xE9]"), "{rounds}: {archive}");
        assert!(!table.contains("Bad char [0xE9]"), "{rounds}: {table}");
        assert_eq!(posts(&["6", "11"]), table, "{rounds}");
        assert_eq!(posts(&["11", "6"]), archive, "{rounds}");
    }
}
