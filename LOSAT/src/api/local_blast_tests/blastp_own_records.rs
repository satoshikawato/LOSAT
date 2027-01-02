//! blastp and rpsblast write every hit with the ids, title, tax ids, length, letters and masks of the
//! sequence that it is aligned to, whatever other sequence or query has its Seq-id
//! (`ResolvedBlastpArgs::shows_own_records`; `PD-LOSAT-NCBI-DEFECTS`), and psiblast and deltablast,
//! which share their engine, still what NCBI BLAST+ 2.17.0 writes.
//!
//! The expected values are read from the inputs, which each test makes, or they are the report of the
//! same search with ids that do not meet, those ids apart. NCBI BLAST+ 2.17.0 ran both searches of each
//! input on 2027-01-01.

use std::path::PathBuf;

use super::support::temp_path;
use crate::cli::Commands;
use crate::lib_child_support;
use crate::utils::random_tests::Random;

/// The id that two sequences of a search share, and the one in its place where none meet.
const SHARED: &str = "KPA00001";
const OTHER: &str = "KPA00002";
const RESIDUES: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

/// `length` residues, the same for each `seed`.
fn protein(seed: u64, length: usize) -> String {
    let residues = Random::lcg(seed).picks(RESIDUES, length);
    residues.into_iter().map(char::from).collect()
}

/// `letters` with another residue at the middle of each `step`.
fn mutated(letters: &str, step: usize) -> String {
    let next = |letter: u8| {
        let at = RESIDUES.iter().position(|&residue| residue == letter);
        RESIDUES[(at.expect("a residue") + 1) % RESIDUES.len()]
    };
    (letters.bytes().enumerate())
        .map(|(index, letter)| match index % step == step / 2 {
            true => char::from(next(letter)),
            false => char::from(letter),
        })
        .collect()
}

/// `letters` with those of `masked` (from 0) in lower case.
fn lower(letters: &str, masked: std::ops::Range<usize>) -> String {
    let mut letters = letters.to_owned();
    letters[masked].make_ascii_lowercase();
    letters
}

/// The 200 residues of most searches' query.
fn query_letters() -> String {
    protein(1, 200)
}

/// A sequence of 240 residues, the first 200 those of the query but for 20.
fn longer_letters() -> String {
    mutated(&query_letters(), 10) + &protein(2, 40)
}

/// A folder of a test's inputs, removed when dropped.
struct Folder(PathBuf);

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

type Tool = fn(
    &[&str],
    &mut dyn std::io::Read,
    &mut dyn std::io::Write,
    &mut dyn std::io::Write,
) -> Result<(), crate::api::Error>;

fn run_tool(tool: Tool, words: &[&str]) {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    tool(words, &mut std::io::empty(), &mut out, &mut err)
        .unwrap_or_else(|error| panic!("{words:?}: {error}"));
}

impl Folder {
    fn new() -> Self {
        let folder = temp_path("own_records");
        std::fs::create_dir_all(&folder).expect("the folder");
        Self(folder)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).display().to_string()
    }

    /// A FASTA file of `records` (definition line, letters).
    fn fasta(&self, name: &str, records: &[(&str, &str)]) -> String {
        let path = self.path(&format!("{name}.faa"));
        let text: String = (records.iter())
            .map(|(line, letters)| format!(">{line}\n{letters}\n"))
            .collect();
        std::fs::write(&path, text).expect("the FASTA file");
        path
    }

    /// The database `name` of `records`, made with `options`.
    fn database(&self, name: &str, records: &[(&str, &str)], options: &[&str]) -> String {
        let (fasta, database) = (self.fasta(name, records), self.path(name));
        let mut words = vec!["-in", &fasta, "-dbtype", "prot", "-title", name];
        words.extend(["-out", &database]);
        words.extend(options);
        run_tool(crate::api::run_makeblastdb, &words);
        database
    }

    /// The database `name` of the record `record`, whose lower-case letters are its masks of the
    /// filtering algorithm 40.
    fn masked_database(&self, name: &str, record: (&str, &str)) -> String {
        let (fasta, masks) = (self.fasta(name, &[record]), self.path("masks.asnb"));
        run_tool(
            crate::api::run_convert2blastmask,
            &[
                "-in",
                &fasta,
                "-parse_seqids",
                "-masking_algorithm",
                "repeat",
                "-masking_options",
                "lower",
                "-outfmt",
                "maskinfo_asn1_bin",
                "-out",
                &masks,
            ],
        );
        self.database(name, &[record], &["-parse_seqids", "-mask_data", &masks])
    }

    /// The rpsblast database `name` of one profile, psiblast's PSSM of the sequence `record` and three
    /// relatives of it.
    fn profiles(&self, name: &str, record: (&str, &str)) -> String {
        let relatives = [7, 9, 11].map(|step| (format!("rel{step}"), mutated(record.1, step)));
        let relatives = relatives
            .each_ref()
            .map(|(id, letters)| (&id[..], &letters[..]));
        let family = self.database(&format!("{name}_family"), &relatives, &[]);
        let query = self.fasta(&format!("{name}_query"), &[record]);
        let (profile, list) = (self.path(&format!("{name}.smp")), self.path("profiles"));
        let words = [
            "psiblast",
            "-query",
            &query,
            "-db",
            &family,
            "-parse_deflines",
        ];
        let rounds = ["-num_iterations", "2", "-save_pssm_after_last_round"];
        report(
            &[&words[..], &rounds, &["-out_pssm", &profile]].concat(),
            "6",
        );
        std::fs::write(&list, format!("{profile}\n")).expect("the list of profiles");
        let database = self.path(name);
        run_tool(
            crate::api::run_makeprofiledb,
            &[
                "-in", &list, "-out", &database, "-title", name, "-dbtype", "rps",
            ],
        );
        database
    }
}

/// The report `outfmt` of the command line `words`, or its error.
fn try_report(words: &[&str], outfmt: &str) -> Result<String, String> {
    let out = temp_path("own_records.out");
    let mut argv = vec!["losat"];
    argv.extend(words);
    argv.extend([
        "-outfmt",
        outfmt,
        "-out",
        out.to_str().expect("a UTF-8 path"),
    ]);
    let settings = crate::blastinput::ncbi_environment::ApplicationSettings::default();
    let command = crate::cli::try_parse_from(argv).expect("argv").command;
    let result = match command {
        Commands::Blastp(args) => crate::algorithm::blastp::run(args, settings),
        Commands::Psiblast(args) => crate::algorithm::psiblast::run(args, settings),
        Commands::Deltablast(args) => crate::algorithm::deltablast::run(args, settings),
        Commands::Rpsblast(args) => crate::algorithm::rpsblast::run(args, settings),
        _ => unreachable!("the four programs of blastp's engine"),
    };
    let report = std::fs::read(&out).unwrap_or_default();
    let _ = std::fs::remove_file(&out);
    match result {
        Ok(()) => Ok(String::from_utf8(report).expect("a UTF-8 report")),
        Err(error) => Err(format!("{error:#}")),
    }
}

fn report(words: &[&str], outfmt: &str) -> String {
    try_report(words, outfmt).unwrap_or_else(|error| panic!("{words:?} -outfmt {outfmt}: {error}"))
}

const FIELDS: &str = "6 sseqid stitle slen sstart send nident sseq";

/// The row of [`FIELDS`] of a hit on the residues `range` (from 0) of the sequence `line` (Seq-id and
/// title) with `letters`, aligned without a gap to `query`, the query's letters from the hit's start.
fn row(line: (&str, &str), letters: &str, range: std::ops::Range<usize>, query: &str) -> String {
    let shown = &letters[range.clone()];
    let same = shown.bytes().zip(query.bytes()).filter(|(a, b)| a == b);
    format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{shown}\n",
        line.0,
        line.1,
        letters.len(),
        range.start + 1,
        range.end,
        same.count()
    )
}

/// Every report but the tables, which the tests read by their fields.
const REPORTS: [&str; 13] = [
    "0", "1", "2", "3", "4", "5", "7", "8", "10", "11", "15", "16", "18",
];

/// Each report of [`REPORTS`] of the search that `words` makes in a folder is that of the same search
/// with ids that do not meet (`words` gets `OTHER` in place of `SHARED`), that id and the databases'
/// date apart. Both searches have the same paths, which the reports break at a column.
fn assert_as_with_another_id(words: impl Fn(&Folder, &str) -> Vec<String>) {
    let folder = Folder::new();
    let [met, apart] = [SHARED, OTHER].map(|id| {
        std::fs::remove_dir_all(&folder.0).expect("the last search's files");
        std::fs::create_dir(&folder.0).expect("the folder");
        let words = words(&folder, id);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        REPORTS.map(|outfmt| {
            report(&words, outfmt)
                .lines()
                .filter(|line| !line.contains("Posted date"))
                .collect::<Vec<_>>()
                .join("\n")
                .replace(OTHER, SHARED)
        })
    });
    for ((met, apart), outfmt) in met.iter().zip(&apart).zip(REPORTS) {
        let differ = met.lines().zip(apart.lines()).find(|(a, b)| a != b);
        assert!(met == apart, "outfmt {outfmt}: {differ:?}\n{met}");
    }
}

fn words(program: &str, options: &[&str]) -> Vec<String> {
    let options = [&[program][..], options].concat();
    options.into_iter().map(str::to_owned).collect()
}

/// The table [`FIELDS`] of the search that `words` makes with the shared id.
fn table_of(search: impl Fn(&Folder, &str) -> Vec<String>) -> String {
    let folder = Folder::new();
    let words = search(&folder, SHARED);
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    report(&words, FIELDS)
}

/// The two sequences of [`two_hits`] with the id `id` in each: rows of the query's 200 residues.
fn two_rows(query: &str) -> String {
    let id = format!("gb|{SHARED}.1|");
    let (a, b) = (query_letters(), longer_letters());
    row((&id, "record a"), &a, 0..200, query) + &row((&id, "record b"), &b, 0..200, query)
}

/// A search of `"a b"` (or `"b a"`), two databases whose two sequences have one Seq-id and other
/// letters, titles and lengths.
fn two_hits(program: &str, folder: &Folder, id: &str, turned: bool) -> Vec<String> {
    let lines = [
        format!("gb|{SHARED}.1| record a"),
        format!("gb|{id}.1| record b"),
    ];
    let (a, b) = (query_letters(), longer_letters());
    let query = folder.fasta("q", &[("qry the query", &a)]);
    let [a, b] =
        [("a", &lines[0], &a), ("b", &lines[1], &b)].map(|(name, line, letters)| match program {
            "rpsblast" => folder.profiles(name, (line, letters)),
            _ => folder.database(name, &[(line, letters)], &["-parse_seqids"]),
        });
    let database = if turned {
        format!("{b} {a}")
    } else {
        format!("{a} {b}")
    };
    // Without the chance hits of a profile's last residues.
    words(
        program,
        &["-query", &query, "-db", &database, "-evalue", "1e-5"],
    )
}

// NCBI BLAST+ 2.17.0 writes both hits with the record that its lookup of the Seq-id gives.
#[test]
fn two_sequences_of_one_seq_id_are_two_hits() {
    for turned in [false, true] {
        let search = |folder: &Folder, id: &str| two_hits("blastp", folder, id, turned);
        assert_eq!(table_of(search), two_rows(&query_letters()), "{turned}");
        assert_as_with_another_id(search);
    }
}

#[test]
fn two_profiles_of_one_seq_id_are_two_hits() {
    let search = |folder: &Folder, id: &str| two_hits("rpsblast", folder, id, false);
    assert_eq!(table_of(search), two_rows(&query_letters()));
    assert_as_with_another_id(search);
}

/// The databases `names` of one record, `gb|KPA00001.1| record c` with the query's letters, each of
/// its tax id, as a `-db` value, and the query.
fn copies(folder: &Folder, names: &[(&str, &str)]) -> (String, String) {
    let letters = query_letters();
    let line = format!("gb|{SHARED}.1| record c");
    let databases: Vec<String> = (names.iter())
        .map(|(name, taxid)| {
            let options = ["-parse_seqids", "-taxid", taxid];
            folder.database(name, &[(&line, &letters)], &options)
        })
        .collect();
    let query = folder.fasta("q", &[("qry the query", &letters)]);
    (query, databases.join(" "))
}

// Copies of one record that follow each other are one hit, with the tax id of the copy of the lowest
// ordinal id: that of the database whose name comes first, whatever the order in `-db`. A table has a row
// for each copy, with its own tax id.
#[test]
fn copies_of_a_record_that_follow_each_other_are_one_hit() {
    let folder = Folder::new();
    let (query, database) = copies(&folder, &[("d2", "99990"), ("d1", "9606")]);
    let words = ["blastp", "-query", &query, "-db", &database];
    let xml = report(&words, "16");
    assert_eq!(xml.matches("<Hit>").count(), 1, "{xml}");
    assert_eq!(xml.matches("<Hsp>").count(), 2, "{xml}");
    assert_eq!(xml.matches("<taxid>9606</taxid>").count(), 1, "{xml}");
    assert_eq!(xml.matches("<taxid>").count(), 1, "{xml}");
    assert_eq!(
        report(&words, "6 sseqid staxid"),
        "gb|KPA00001.1|\t99990\ngb|KPA00001.1|\t9606\n"
    );
    assert_eq!(
        report(&words, "0").matches("\nLength=200\n").count(),
        2,
        "the query and one hit"
    );
}

// The hit of two copies without a title, whose made title names the organism: its line in the list of hits
// has the names of its heading, those of the copy of the lowest ordinal id (Homo sapiens), though the other
// copy is hit first (the first row of the table).
#[test]
fn the_list_names_a_hit_of_copies_as_its_heading_does() {
    let test = "the_list_names_a_hit_of_copies_as_its_heading_does";
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    let vars = [("BLASTDB", taxdb.to_str().expect("a UTF-8 path"))];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let folder = Folder::new();
    let letters = query_letters();
    let line = format!("gb|{SHARED}.1|");
    let databases = [("d1", "9606"), ("d2", "99990")].map(|(name, taxid)| {
        let options = ["-parse_seqids", "-taxid", taxid];
        folder.database(name, &[(&line, &letters)], &options)
    });
    let query = folder.fasta("q", &[("qry the query", &letters)]);
    let words = ["blastp", "-query", &query, "-db", &databases.join(" ")];
    assert_eq!(report(&words, "6 staxid"), "99990\n9606\n");
    let pairwise = report(&words, "0");
    let named: Vec<&str> = (pairwise.lines())
        .filter(|line| line.contains(SHARED))
        .map(|line| line.trim_start_matches('>'))
        .map(|line| line.split_inclusive(']').next().expect("a name"))
        .collect();
    let name = "KPA00001.1 unnamed protein product [Homo sapiens]";
    assert_eq!(named, [name; 2], "{pairwise}");
}

/// The search of three databases: a copy of a record (tax id 9606), a sequence without a title and a
/// tax id, and the record again (tax id 99990), whose id is `id`. The hits come in this order turned.
fn copies_around(folder: &Folder, id: &str) -> Vec<String> {
    let letters = query_letters();
    let (first, last) = (
        format!("gb|{SHARED}.1| record c"),
        format!("gb|{id}.1| record c"),
    );
    let database = |name, line, taxid: &[&str]| {
        let options = [&["-parse_seqids"][..], taxid].concat();
        folder.database(name, &[(line, &letters)], &options)
    };
    let databases = [
        database("c1", &first, &["-taxid", "9606"]),
        database("c2", "gb|KPA00003.1|", &[]),
        database("c3", &last, &["-taxid", "99990"]),
    ];
    let query = folder.fasta("q", &[("qry the query", &letters)]);
    words("blastp", &["-query", &query, "-db", &databases.join(" ")])
}

// -outfmt 18 writes nothing of the sequence without a tax id, and both copies around it, each under its
// own organism (`report::db_subject::joined_in_tax_report`).
#[test]
fn copies_around_a_hit_without_an_organism_stay_in_the_organism_report() {
    let test = "copies_around_a_hit_without_an_organism_stay_in_the_organism_report";
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    let vars = [("BLASTDB", taxdb.to_str().expect("a UTF-8 path"))];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let [met, apart] = [SHARED, OTHER].map(|id| {
        let folder = Folder::new();
        let words = copies_around(&folder, id);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        report(&words, "18").replace(OTHER, SHARED)
    });
    assert_eq!(met, apart);
    let hits = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|line| line.contains('[') || line.starts_with(" KPA"))
            .map(|line| {
                line.split_whitespace()
                    .take(4)
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect()
    };
    assert_eq!(
        hits(&met)[..4],
        [
            "Last entry sp. (last",
            "KPA00001 record c 421",
            "Homo sapiens (human) [primates]",
            "KPA00001 record c 421",
        ],
        "{met}"
    );
}

/// The letters of the query of [`querys_id`].
fn longer_query() -> String {
    query_letters() + &protein(3, 50)
}

/// A search under `-parse_deflines` whose query, `gb|KPA00001.1|` with 50 residues more than
/// [`query_letters`], has the Seq-id `subject` of the one sequence of `options` (`-db` or `-subject`), or
/// `id` in place of its own accession.
fn querys_id(program: &str, option: &str, subject: &str, folder: &Folder, id: &str) -> Vec<String> {
    let query = folder.fasta("q", &[(&format!("gb|{id}.1| the query"), &longer_query())]);
    let line = format!("{subject} record o");
    let own = longer_letters();
    let record = [(&line[..], &own[..])];
    let subject = match (program, option) {
        ("rpsblast", _) => folder.profiles("o", record[0]),
        (_, "-db") => folder.database("o", &record, &["-parse_seqids"]),
        _ => folder.fasta("o", &record),
    };
    words(
        program,
        &[
            "-query",
            &query,
            option,
            &subject,
            "-parse_deflines",
            "-evalue",
            "1e-5",
        ],
    )
}

// NCBI BLAST+ 2.17.0 writes the query's title, length and letters for the hit: its scope holds the query
// under the hit's Seq-id, or under one that it matches (`gb|KPA00001|`).
#[test]
fn a_subject_with_the_querys_seq_id_is_shown_as_itself() {
    for subject in ["gb|KPA00001.1|", "gb|KPA00001|"] {
        for option in ["-db", "-subject"] {
            let search =
                |folder: &Folder, id: &str| querys_id("blastp", option, subject, folder, id);
            // A `-subject` record has no stored title.
            let title = if option == "-db" { "record o" } else { "N/A" };
            let own = row((subject, title), &longer_letters(), 0..203, &longer_query());
            assert_eq!(table_of(search), own, "{option} {subject}");
            assert_as_with_another_id(search);
            let folder = Folder::new();
            let words = search(&folder, SHARED);
            let words: Vec<&str> = words.iter().map(String::as_str).collect();
            let xml = report(&words, "5");
            for line in ["<Hit_def>record o</Hit_def>", "<Hit_len>240</Hit_len>"] {
                assert!(xml.contains(line), "{option} {subject}: {xml}");
            }
        }
    }
}

#[test]
fn a_profile_with_the_querys_seq_id_is_shown_as_itself() {
    for subject in ["gb|KPA00001.1|", "gb|KPA00001|"] {
        let search = |folder: &Folder, id: &str| querys_id("rpsblast", "-db", subject, folder, id);
        let own = row(
            (subject, "record o"),
            &longer_letters(),
            0..204,
            &longer_query(),
        );
        assert_eq!(table_of(search), own, "{subject}");
        assert_as_with_another_id(search);
    }
}

// The lookup of a Seq-id throws in NCBI BLAST+ 2.17.0 where one database of the list has no accession
// table (it ends with exit status 2), and for `gnl|PIG|` with a tag that is no number. LOSAT looks no hit up.
#[test]
fn a_hit_whose_lookup_throws_is_shown_as_itself() {
    let folder = Folder::new();
    let (letters, other) = (query_letters(), longer_letters());
    let query = folder.fasta("q", &[("qry the query", &letters)]);
    let parsed = [("gb|KPA00001.1| record a", &letters[..])];
    let database = [
        folder.database("a", &parsed, &["-parse_seqids"]),
        folder.database("n", &[("plain record n", &other)], &[]),
    ]
    .join(" ");
    let words = ["blastp", "-query", &query, "-db", &database];
    let a = row(("gb|KPA00001.1|", "record a"), &letters, 0..200, &letters);
    let n = row(("plain", "plain record n"), &other, 0..200, &letters);
    assert_eq!(report(&words, FIELDS), a + &n);
    let pairwise = report(&words, "0");
    for title in ["KPA00001.1 record a", "plain record n"] {
        assert_eq!(pairwise.matches(title).count(), 2, "{title}: {pairwise}");
    }

    let [met, apart] = ["PIG", "PIH"].map(|name| {
        let line = format!("gnl|{name}|abc record p");
        let database = folder.database(name, &[(&line, &other)], &["-parse_seqids"]);
        let words = ["blastp", "-query", &query, "-db", &database];
        let own = row(
            (&format!("gnl|{name}|abc"), "record p"),
            &other,
            0..200,
            &letters,
        );
        assert_eq!(report(&words, FIELDS), own, "{name}");
        ["0", "1", "3", "15", "16"].map(|outfmt| {
            let text = report(&words, outfmt).replace(&database, "PIG");
            let lines = text.lines().filter(|line| !line.contains("Posted date"));
            lines.collect::<Vec<_>>().join("\n").replace("PIH", "PIG")
        })
    });
    assert_eq!(met, apart);
}

// Some thousand sequences without a title and of one length: each is a hit of its own with its own id.
#[test]
fn thousands_of_hits_without_a_title_are_each_themselves() {
    const COUNT: usize = 3000;
    let folder = Folder::new();
    let letters = protein(4, 60);
    let ids: Vec<String> = (0..COUNT).map(|n| format!("gb|KQA{n:05}.1|")).collect();
    let records: Vec<(&str, &str)> = ids.iter().map(|id| (&id[..], &letters[..])).collect();
    let database = folder.database("u", &records, &["-parse_seqids"]);
    // The query has the id of one of them.
    let query = folder.fasta("q", &[("gb|KQA01000.1| the query", &letters)]);
    let words = [
        "blastp",
        "-query",
        &query,
        "-db",
        &database,
        "-parse_deflines",
    ];
    let words = [&words[..], &["-max_target_seqs", "3000"]].concat();
    let table = report(&words, "6 sseqid stitle nident");
    let mut shown: Vec<&str> = table.lines().collect();
    shown.sort_unstable();
    let own: Vec<String> = ids.iter().map(|id| format!("{id}\tN/A\t60")).collect();
    assert!(shown == own, "{} rows", shown.len());
}

// Under `-subject_loc` each hit has the coordinates of its record, and the letters that lie there, whose
// Seq-id a shorter form of the query's too: NCBI BLAST+ 2.17.0 leaves that one at the interval's.
#[test]
fn a_hit_under_subject_loc_has_its_records_coordinates() {
    for subject in ["gb|KPA00001.1|", "gb|KPA00001|"] {
        let search = |folder: &Folder, id: &str| {
            let mut words = querys_id("blastp", "-subject", subject, folder, id);
            words.extend(["-subject_loc".to_owned(), "13-180".to_owned()]);
            words
        };
        let query = query_letters();
        let own = row((subject, "N/A"), &longer_letters(), 12..180, &query[12..]);
        assert_eq!(table_of(search), own, "{subject}");
        assert_as_with_another_id(search);
    }
}

/// A search under `-parse_deflines` of the query `query`, 250 residues, in two `-subject` records:
/// `gb|KPA00001.1|` of [`longer_letters`] and `last`, an accession without a version, of
/// [`query_letters`].
fn two_subjects(program: &str, folder: &Folder, query: &str, last: &str) -> Vec<String> {
    let query = folder.fasta(
        "q",
        &[(&format!("gb|{query}.1| the query"), &longer_query())],
    );
    let last = format!("gb|{last}| record w");
    let (a, w) = (longer_letters(), query_letters());
    let subjects = folder.fasta("s", &[("gb|KPA00001.1| record a", &a), (&last, &w)]);
    words(
        program,
        &["-query", &query, "-subject", &subjects, "-parse_deflines"],
    )
}

// The archive lists every `-subject` record as itself, two of matching ids and the query's too: NCBI
// BLAST+ 2.17.0 lists the query's record for each.
#[test]
fn the_archive_lists_every_subject_record_as_itself() {
    let [met, apart] = [["KPA00001", "KPA00001"], ["KPA00002", "KPA00004"]].map(|[query, last]| {
        let folder = Folder::new();
        let words = two_subjects("blastp", &folder, query, last);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        // Its lines break at a column, inside a path too.
        let archive: String = report(&words, "11").lines().collect();
        archive
            .replace(&folder.path(""), "")
            .replace("KPA00002", SHARED)
            .replace("KPA00004", SHARED)
    });
    assert_eq!(met, apart);
    for shown in [
        "title \"record a\"",
        "title \"record w\"",
        "length 240",
        "length 200",
    ] {
        assert_eq!(met.matches(shown).count(), 1, "{shown}: {met}");
    }
}

/// The subject letters of each hit of an outfmt 0 report, as it writes them.
fn pairwise_rows(report: &str, label: &str) -> Vec<String> {
    (report.split("\n>").skip(1))
        .map(|hit| {
            hit.lines()
                .filter(|line| line.starts_with(label))
                .map(|line| line.split_whitespace().nth(2).expect("a row's letters"))
                .collect()
        })
        .collect()
}

/// The subject letters of each row of an outfmt 2 report of one query and `count` hits.
fn anchored_rows(report: &str, count: usize) -> Vec<String> {
    let mut rows = vec![String::new(); count];
    let shown = report
        .lines()
        .filter(|line| line.starts_with(SHARED) || line.starts_with("gb|"));
    let shown = shown.filter_map(|line| {
        let fields: Vec<&str> = line.split_whitespace().collect();
        // Not the description lines, which end in a score and an E-value.
        (fields.len() == 4 && fields[1].parse::<usize>().is_ok()).then_some(fields[2])
    });
    for (index, letters) in shown.enumerate() {
        rows[index % count].push_str(letters);
    }
    rows
}

// NCBI BLAST+ 2.17.0 keeps the masks of `-db_soft_mask` and `-db_hard_mask` by the Seq-id: both hits show
// those of the sequence that comes last.
#[test]
fn each_hit_shows_the_database_masks_of_its_own_sequence() {
    let folder = Folder::new();
    let letters = query_letters();
    let other = mutated(&letters, 20);
    let query = folder.fasta("q", &[("qry the query", &letters)]);
    let own = [lower(&letters, 20..45), lower(&other, 100..130)];
    let database = [
        folder.masked_database("a", ("gb|KPA00001.1| record a", &own[0])),
        folder.masked_database("b", ("gb|KPA00001.1| record b", &own[1])),
    ]
    .join(" ");
    for option in ["-db_soft_mask", "-db_hard_mask"] {
        let words = ["blastp", "-query", &query, "-db", &database, option, "40"];
        let mut shown = pairwise_rows(&report(&words, "0"), "Sbjct");
        shown.sort_unstable_by_key(|row| !row.eq_ignore_ascii_case(&letters));
        assert_eq!(shown, own, "{option} -outfmt 0");
        let mut shown = anchored_rows(&report(&words, "2"), 2);
        shown.sort_unstable_by_key(|row| !row.eq_ignore_ascii_case(&letters));
        assert_eq!(shown, own, "{option} -outfmt 2");
    }
}

// Copies of one record that are one hit: each alignment shows the masks that its own database has, in
// outfmt 2 and 4 each of their rows.
#[test]
fn the_alignments_of_joined_copies_show_their_own_database_masks() {
    let folder = Folder::new();
    let letters = query_letters();
    let query = folder.fasta("q", &[("qry the query", &letters)]);
    for masks in [[20..45, 20..45], [20..45, 100..130]] {
        let own = masks.map(|masked| lower(&letters, masked));
        let database = [("a", &own[0]), ("b", &own[1])]
            .map(|(name, letters)| {
                folder.masked_database(name, ("gb|KPA00001.1| record c", letters))
            })
            .join(" ");
        let words = [
            "blastp",
            "-query",
            &query,
            "-db",
            &database,
            "-db_soft_mask",
            "40",
        ];
        let report = report(&words, "0");
        let mut shown = pairwise_rows(&report, "Sbjct");
        assert_eq!(shown.len(), 1, "one hit: {report}");
        let two = shown[0].split_off(200);
        shown.push(two);
        shown.sort_unstable_by_key(|row| *row != own[0]);
        assert_eq!(shown, own, "{report}");
        for outfmt in ["2", "4"] {
            let report = self::report(&words, outfmt);
            let mut shown = anchored_rows(&report, 2);
            shown.sort_unstable_by_key(|row| *row != own[0]);
            assert_eq!(shown, own, "-outfmt {outfmt}: {report}");
        }
    }
}

/// A search under `-lcase_masking` whose query has its masks past its alignment, at positions that the
/// alignment has in the subject, whose Seq-id is `subject`.
fn masks_past_the_alignment(program: &str, option: &str, folder: &Folder, id: &str) -> Vec<String> {
    let common = protein(5, 150);
    let letters = lower(&(common.clone() + &protein(6, 80)), 150..185);
    let query = folder.fasta("q", &[(&format!("gb|{id}.1| the query"), &letters)]);
    let subject = protein(7, 80) + &common;
    let record = ("gb|KPA00001.1| the subject", &subject[..]);
    let subject = match (program, option) {
        ("rpsblast", _) => folder.profiles("s", record),
        (_, "-db") => folder.database("s", &[record], &["-parse_seqids"]),
        _ => folder.fasta("s", &[record]),
    };
    let options = ["-parse_deflines", "-lcase_masking", "-evalue", "1e-5"];
    words(
        program,
        &[&["-query", &query, option, &subject][..], &options].concat(),
    )
}

// The query's residues 151 to 185 are masked, its alignment is 1 to 150 with 81 to 230 of the subject:
// NCBI BLAST+ 2.17.0 reads 151 to 185 in the subject's row and writes the query's 71 to 105 in lower case.
#[test]
fn a_querys_masks_lie_on_its_own_row() {
    for (program, option) in [
        ("blastp", "-db"),
        ("blastp", "-subject"),
        ("rpsblast", "-db"),
    ] {
        let search =
            |folder: &Folder, id: &str| masks_past_the_alignment(program, option, folder, id);
        let folder = Folder::new();
        let words = search(&folder, SHARED);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        let rows = pairwise_rows(&report(&words, "0"), "Query");
        assert_eq!(rows, [protein(5, 150)], "{program} {option}");
        assert_as_with_another_id(search);
    }
}

/// The alias file `range.pal` over the profile databases `names`, whose range has the ordinal ids from
/// `first` to `last`, or all without one: the value of `-db`.
fn alias(folder: &Folder, names: &str, range: Option<(u32, u32)>) -> String {
    let range = range.map_or(String::new(), |(first, last)| {
        format!("FIRST_OID {first}\nLAST_OID {last}\n")
    });
    let text = format!("TITLE range\nDBLIST {names}\n{range}");
    std::fs::write(folder.path("range.pal"), text).expect("the alias file");
    folder.path("range")
}

// RPS-BLAST's search reads every profile of a volume, also one that the alias file's range leaves out. NCBI
// BLAST+ 2.17.0 looks such a hit up by its Seq-id among the profiles of the range: it finds none (`Unknown`,
// or an exception), another profile, or a copy of the record. rpsblast writes the profile itself: the report
// of the alias file without the range, as NCBI's of 2027-01-01 for a range over one volume and three, and
// for a copy.
#[test]
fn a_profile_that_an_alias_range_leaves_out_is_shown_as_itself() {
    let (a, b) = (query_letters(), longer_letters());
    let (shared, other) = (format!("gb|{SHARED}.1|"), format!("gb|{OTHER}.1|"));
    let row_a = row((&shared, "record a"), &a, 0..200, &a);
    for (left_out, id, title, letters) in [
        ("found nothing", &other, "record b", &b),
        ("another profile", &shared, "record b", &b),
        ("a copy", &shared, "record a", &a),
    ] {
        let folder = Folder::new();
        folder.profiles("a", (&format!("{shared} record a"), &a));
        folder.profiles("b", (&format!("{id} {title}"), letters));
        let query = folder.fasta("q", &[("qry the query", &a)]);
        let reports = |range: Option<(u32, u32)>| {
            let database = alias(&folder, "a b", range);
            let words = [
                "rpsblast", "-query", &query, "-db", &database, "-evalue", "1e-5",
            ];
            let table = report(&words, FIELDS);
            let shown = REPORTS.map(|outfmt| {
                let report = report(&words, outfmt);
                let lines = report.lines().filter(|line| !line.contains("Posted date"));
                lines.collect::<Vec<_>>().join("\n")
            });
            (table, shown)
        };
        let (table, shown) = reports(Some((1, 1)));
        let own = row((id, title), letters, 0..200, &a);
        assert_eq!(table, format!("{row_a}{own}"), "{left_out}");
        let (all, whole) = reports(None);
        assert_eq!(table, all, "{left_out}");
        for ((shown, whole), outfmt) in shown.iter().zip(&whole).zip(REPORTS) {
            assert!(shown == whole, "{left_out} -outfmt {outfmt}\n{shown}");
        }
    }
}

// deltablast's domain search too: a domain that the alias file's range leaves out is itself, as in the
// search of every domain (NCBI BLAST+ 2.17.0 looks it up in the range and finds none).
#[test]
fn deltablast_shows_a_domain_that_an_alias_range_leaves_out() {
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    let folder = Folder::new();
    let query = tests.join("q_serpin.faa").display().to_string();
    let database = tests.join("dbs").display().to_string();
    let volume = tests.join("deltatest").display().to_string();
    let search = |range: Option<(u32, u32)>| {
        let domains = alias(&folder, &volume, range);
        let words = ["deltablast", "-query", &query, "-db", &database, "-rpsdb"];
        let words = [&words[..], &[&domains[..], "-show_domain_hits"]].concat();
        try_report(&words, "6 sseqid")
    };
    let all = search(None).expect("the search of every domain");
    assert!(all.contains("gnl|CDD|29117\n"), "{all}");
    assert_eq!(search(Some((1, 1))), Ok(all));
}

// psiblast and deltablast too: for a hit whose Seq-id another sequence of the search or the query
// has, NCBI BLAST+ 2.17.0 writes the one that its lookup gives. Each hit is itself, in every format.
#[test]
fn psiblast_and_deltablast_write_every_hit_as_itself() {
    let domains = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    let domains = domains.join("deltatest").display().to_string();
    for (program, turned) in [
        ("psiblast", false),
        ("psiblast", true),
        ("deltablast", false),
    ] {
        let search = |folder: &Folder, id: &str| {
            let mut words = two_hits(program, folder, id, turned);
            if program == "deltablast" {
                words.extend(["-rpsdb".to_owned(), domains.clone()]);
            }
            words
        };
        assert_as_with_another_id(search);
    }
    // The query's id, in `-db` and in `-subject`, and with an interval of the subjects.
    for option in ["-db", "-subject"] {
        assert_as_with_another_id(|folder: &Folder, id: &str| {
            querys_id("psiblast", option, "gb|KPA00001.1|", folder, id)
        });
    }
    assert_as_with_another_id(|folder: &Folder, id: &str| {
        let mut words = querys_id("psiblast", "-subject", "gb|KPA00001.1|", folder, id);
        words.extend(["-subject_loc".to_owned(), "13-180".to_owned()]);
        words
    });
}

// deltablast's domain section shows a domain of the query's id with its own title, length and letters,
// and its hit list a sequence of that id too. NCBI BLAST+ 2.17.0 writes the query for both.
#[test]
fn deltablasts_domain_section_writes_a_domain_of_the_querys_id_as_itself() {
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    let domains = tests.join("deltatest").display().to_string();
    let serpin = std::fs::read_to_string(tests.join("q_serpin.faa")).expect("the query");
    let serpin: String = serpin.lines().skip(1).collect();
    let folder = Folder::new();
    let query = folder.fasta("q", &[("gnl|CDD|197513 the query", &serpin)]);
    let own = mutated(&serpin, 10);
    let database = folder.database(
        "ds",
        &[("gnl|CDD|197513 record d", &own)],
        &["-parse_seqids"],
    );
    let words = ["deltablast", "-query", &query, "-db", &database, "-rpsdb"];
    let words = [
        &words[..],
        &[&domains[..], "-show_domain_hits", "-parse_deflines"],
    ]
    .concat();
    assert_eq!(
        report(&words, "6 sseqid slen sstart send nident length"),
        "gnl|CDD|29117\t364\t2\t364\t291\t363\n\
         gnl|CDD|200983\t369\t3\t366\t214\t365\n\
         gnl|CDD|197513\t359\t1\t356\t177\t362\n\
         gnl|CDD|197513\t364\t1\t364\t328\t364\n"
    );
    // The domain and the database's sequence, each in its hit list and over its alignment.
    let pairwise = report(&words, "0");
    assert_eq!(pairwise.matches("\n>CDD:197513 ").count(), 2);
    assert!(!pairwise.contains("\n>CDD:197513 the query"), "{pairwise}");
    assert_eq!(pairwise.matches("\n>CDD:197513 record d\n").count(), 1);
}

/// The `-db` rows of deltablast are the same with and without the domain database in the scope
/// (`-show_domain_hits`), and hold `row`, whatever sequence of that database has the hit's id:
/// `pdbdualdom`'s of 220 letters, whose load throws, `pdbdualdoms`' of 200, `pdbdualdomn`'s, which
/// the lookup gives and the load does not keep, and `pdbdualdomok`'s, which loads.
fn assert_the_domain_database_changes_no_hit(names: &[&str], row: &str, length: &str) {
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let path = |name: &str| tests.join(name).display().to_string();
    let query = path("q_norm0.faa");
    let database = names.iter().map(|name| path(name)).collect::<Vec<_>>();
    let database = database.join(" ");
    for domains in ["pdbdualdom", "pdbdualdoms", "pdbdualdomn", "pdbdualdomok"] {
        let domains = path(domains);
        let words = [
            "deltablast",
            "-query",
            &query,
            "-db",
            &database,
            "-rpsdb",
            &domains,
        ];
        let shown = [&words[..], &["-show_domain_hits"]].concat();
        for (fields, line) in [
            ("6 sseqid slen stitle nident", row),
            // A row that reads the length alone, which NCBI asks the domain database for first.
            ("6 qseqid slen", length),
        ] {
            let own = report(&words, fields);
            assert!(own.contains(line), "{names:?} {domains} {fields}: {own}");
            let both = report(&shown, fields);
            if domains.ends_with("doms") && fields.contains("stitle") {
                // The domain section shows the other sequence of the id.
                assert!(both.contains("pdb|1AB1|A\t200\tdom dual\t"), "{both}");
            }
            assert!(
                both.ends_with(&own),
                "{names:?} {domains} {fields}: {both}\nwithout the domain section: {own}"
            );
        }
    }
}

fn assert_the_domain_databases_change_no_hit() {
    assert_the_domain_database_changes_no_hit(
        &["pdbdual"],
        "pdb|1AB1|A\t220\tdual\t",
        "qn0\t220\n",
    );
    assert_the_domain_database_changes_no_hit(
        &["pdbtagdual"],
        "pdb|1AB1|A\t220\tdual\t",
        "qn0\t220\n",
    );
    assert_the_domain_database_changes_no_hit(
        &["pdbv5ids", "pdbv5noids"],
        "pdb|1AB1|A\t220\tv5 dual letters\t",
        "qn0\t220\n",
    );
}

#[test]
fn a_domain_database_with_a_hits_id_changes_nothing_of_the_hit() {
    assert_the_domain_databases_change_no_hit();
}

#[test]
fn a_domain_database_with_a_hits_id_changes_nothing_of_the_hit_without_a_prefetch() {
    let test = "a_domain_database_with_a_hits_id_changes_nothing_of_the_hit_without_a_prefetch";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "0")];
    if lib_child_support::in_child(module_path!(), test, &vars) {
        assert_the_domain_databases_change_no_hit();
    }
}
