//! Library calls of several formats whose runs alone load the database's sequences differently, in
//! the programs whose shared search walks the loads once for the call (BLASTN, BLASTX, TBLASTN and
//! TBLASTX; line DBID hlb-mix5-scope): each format writes what its run alone writes. The subject is
//! a database sequence whose Seq-align id another database of the search also holds, so that the
//! loads decide whose record (id, title, length, letters) the reports write.

use super::support::{
    assert_formats_as_alone, assert_owned_formats_as_alone, read_records, search_refusing,
    TempFasta,
};
use crate::lib_child_support::in_child;

/// The letters of the records of `multidb/xnN` (query `1`) and `multidb/vnN` (query `2`), in the
/// order of `queries`, as nucleotide queries. Each finds both sequences of `"xnN vnN"` (BLASTN,
/// TBLASTX) and of the protein sets that these are the back-translations of, `"xpP vpP"` (BLASTX).
fn split_queries(queries: &str) -> TempFasta {
    let letters: Vec<Vec<u8>> = queries
        .chars()
        .map(|query| {
            let name = if query == '1' { "xnN" } else { "vnN" };
            let path = format!("tests/db_search/multidb/{name}.fa");
            read_records(path.as_ref())[0].seq().to_vec()
        })
        .collect();
    let ids = ["nqa", "nqb"];
    let records: Vec<(&str, &[u8])> = ids
        .into_iter()
        .zip(letters.iter().map(Vec::as_slice))
        .collect();
    TempFasta::new("split_queries.fna", &records)
}

/// The databases of the split record for `program`, a program of nucleotide queries.
fn split_database(program: &str) -> &'static str {
    match program {
        "blastx" => "tests/db_search/multidb/xpP tests/db_search/multidb/vpP",
        _ => "tests/db_search/multidb/xnN tests/db_search/multidb/vnN",
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:715-753
// NCBI prefetches a query batch's sequences for every format but the Seq-annots (outfmt 8, 9 and
// 12) and the archive (outfmt 11), which read no subject record.
/// The call `argv` whose first format is outfmt 8 or 11 writes the later table or outfmt 5 by the
/// loads of that format's own run (`FormatBatches::loads_index`; it wrote them by the loads of a
/// run without the prefetch before), and in its one search, which refuses nothing.
fn assert_later_format_reads_its_own_loads(argv: &[&str]) {
    assert_later_formats_read_their_own_loads(argv, &[["8", "6"], ["11", "6"], ["8", "5"]]);
}

/// [`assert_later_format_reads_its_own_loads`] for the calls `lists`.
fn assert_later_formats_read_their_own_loads(argv: &[&str], lists: &[[&str; 2]]) {
    for formats in lists {
        let formats = formats.map(|outfmt| (outfmt, false));
        assert_formats_as_alone(argv, &formats);
        assert_owned_formats_as_alone(argv, &formats);
    }
}

/// [`assert_later_format_reads_its_own_loads`] on the split record, at default settings.
fn assert_split_later_format_reads_its_own_loads(program: &str) {
    for queries in ["12", "21"] {
        let file = split_queries(queries);
        let query = file.0.display().to_string();
        let database = split_database(program);
        assert_later_format_reads_its_own_loads(&[
            "losat", program, "-query", &query, "-db", database, "-evalue", "1e-5",
        ]);
    }
}

#[test]
fn a_blastn_format_after_one_without_reads_reads_its_own_loads() {
    assert_split_later_format_reads_its_own_loads("blastn");
    // A weak id of one database (`PD-LOSAT-NCBI-DEFECTS #2285`, "What stays", item 5). Outfmt 5
    // alone refuses its two subjects, which follow each other in the hits and whose ids match (as
    // row `db.id.blastn.joined.5.reject`).
    let weak = [
        "losat",
        "blastn",
        "-query",
        "tests/db_search/ids/nweak_q1.fna",
        "-db",
        "tests/db_search/ids/nweak_v5",
        "-evalue",
        "1e-20",
    ];
    assert_later_formats_read_their_own_loads(&weak, &[["8", "6"], ["11", "6"]]);
}

#[test]
fn a_tblastx_format_after_one_without_reads_reads_its_own_loads() {
    assert_split_later_format_reads_its_own_loads("tblastx");
}

#[test]
fn a_blastx_format_after_one_without_reads_reads_its_own_loads() {
    assert_split_later_format_reads_its_own_loads("blastx");
    // Another set of the split record (`PD-LOSAT-NCBI-DEFECTS #2285`, "What stays", item 5).
    assert_later_format_reads_its_own_loads(&[
        "losat",
        "blastx",
        "-query",
        "tests/db_search/hr2/nq_12x.fna",
        "-db",
        "tests/db_search/hr2/spP tests/db_search/multidb/pP",
    ]);
}

#[test]
fn a_tblastn_format_after_one_without_reads_reads_its_own_loads() {
    for query in ["pq_12", "pq_21"] {
        assert_later_format_reads_its_own_loads(&[
            "losat",
            "tblastn",
            "-query",
            &format!("tests/db_search/multidb/{query}.faa"),
            "-db",
            split_database("tblastn"),
            "-evalue",
            "1e-5",
        ]);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// Outfmt 5, whose formatter keeps one scope for the run, beside a table, whose formatter empties
/// its scope after each query batch, on the split record with batches of one query and the prefetch
/// off (the caller's child process): the two scopes may give a subject different records, so the
/// shared search refuses the call (`FormatThrow::over_batches`; it wrote the run's scope's record
/// in the table before) and the library writes each format's run alone. The same rule in TBLASTN:
/// `tblastn::tblastn_outfmt_5_beside_a_table_writes_each_formats_own_scope`.
fn assert_split_outfmt_5_beside_a_table_as_alone(program: &str) {
    for queries in ["12", "21", "11"] {
        let file = split_queries(queries);
        let query = file.0.display().to_string();
        let database = split_database(program);
        let argv = ["losat", program, "-query", &query, "-db", database];
        for formats in [["5", "6"], ["6", "5"], ["5", "7"]] {
            let formats = formats.map(|outfmt| (outfmt, false));
            assert_owned_formats_as_alone(&argv, &formats);
            assert!(
                search_refusing(&argv, &formats).0.is_err(),
                "{program} {queries} {formats:?}"
            );
        }
    }
}

/// The variables of [`assert_split_outfmt_5_beside_a_table_as_alone`].
const BATCHES_WITHOUT_PREFETCH: [(&str, &str); 2] =
    [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];

#[test]
fn blastn_outfmt_5_beside_a_table_writes_each_formats_own_scope() {
    let test = "blastn_outfmt_5_beside_a_table_writes_each_formats_own_scope";
    if in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        assert_split_outfmt_5_beside_a_table_as_alone("blastn");
    }
}

#[test]
fn tblastx_outfmt_5_beside_a_table_writes_each_formats_own_scope() {
    let test = "tblastx_outfmt_5_beside_a_table_writes_each_formats_own_scope";
    if in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        assert_split_outfmt_5_beside_a_table_as_alone("tblastx");
    }
}

#[test]
fn blastx_outfmt_5_beside_a_table_writes_each_formats_own_scope() {
    let test = "blastx_outfmt_5_beside_a_table_writes_each_formats_own_scope";
    if in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        assert_split_outfmt_5_beside_a_table_as_alone("blastx");
    }
}

/// The database names `names` of `tests/db_search/multidb`.
fn multidb(names: &[&str]) -> String {
    let paths: Vec<String> = names
        .iter()
        .map(|name| format!("tests/db_search/multidb/{name}"))
        .collect();
    paths.join(" ")
}

/// The calls whose first format, outfmt 8, reads no sequence, and whose later table stops at its
/// own prefetch of a sequence whose lookup NCBI ends with an error: the call's one search ends
/// there (`common::database::later_stop_refusal`), the library writes outfmt 8 by its run alone,
/// and the table ends with the error of its own.
#[test]
fn a_later_table_ends_at_the_stop_of_its_own_prefetch() {
    let nucleotide = multidb(&["na", "nnp"]);
    let protein = multidb(&["pa", "put"]);
    for (program, database, query) in [
        ("blastn", &nucleotide, "mix2_q.fna"),
        ("tblastx", &nucleotide, "mix2_q.fna"),
        ("tblastn", &nucleotide, "mix2_qt.faa"),
        ("blastx", &protein, "mix2_qcx.fna"),
    ] {
        let query = multidb(&[query]);
        let argv = [
            "losat", program, "-query", &query, "-db", database, "-evalue", "1e-10",
        ];
        assert_owned_formats_as_alone(&argv, &[("8", false), ("6", true)]);
    }
}

/// At `PRE_FETCH_SEQS_LIMIT=2147483647` NCBI's prefetch runs for outfmt 8 too, not for the
/// archive: its stop ends outfmt 8 alone (`FormatBatches::later_prefetch`).
#[test]
fn outfmt_8_after_an_archive_ends_at_its_prefetch_without_a_limit() {
    let test = "outfmt_8_after_an_archive_ends_at_its_prefetch_without_a_limit";
    if !in_child(
        module_path!(),
        test,
        &[("PRE_FETCH_SEQS_LIMIT", "2147483647")],
    ) {
        return;
    }
    let nucleotide = multidb(&["na", "nnp"]);
    let protein = multidb(&["pa", "put"]);
    for (program, database, query) in [
        ("blastn", &nucleotide, "mix2_q.fna"),
        ("tblastx", &nucleotide, "mix2_q.fna"),
        ("tblastn", &nucleotide, "mix2_qt.faa"),
        ("blastx", &protein, "mix2_qcx.fna"),
    ] {
        let query = multidb(&[query]);
        let argv = [
            "losat", program, "-query", &query, "-db", database, "-evalue", "1e-10",
        ];
        assert_owned_formats_as_alone(&argv, &[("11", false), ("8", true)]);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
/// Outfmt 0 looks the sequence of a description line up a second time, by the id that it shows:
/// where that finds another sequence, LOSAT refuses the format alone (rows `db.hr1.bp.disp.0` and
/// `db.hr1.bp.disp.pf.0` of BLASTP), and so beside another format, which is written where the
/// formats fail alone (LOSAT Web); a library call fails with outfmt 0's error.
#[test]
fn a_description_line_whose_title_another_sequence_gives_is_refused_as_alone() {
    let protein = read_records("tests/db_search/multidb/pq_U.faa".as_ref());
    let nucleotide: String = protein[0]
        .seq()
        .iter()
        .map(|residue| codon(*residue))
        .collect();
    let file = TempFasta::new("display_query.fna", &[("qpU", nucleotide.as_bytes())]);
    let query = file.0.display().to_string();
    let database = multidb(&["zhApP", "zhBpP"]);
    let argv = ["losat", "blastx", "-query", &query, "-db", &database];
    for formats in [["8", "0"], ["11", "0"], ["8", "1"], ["6", "0"], ["0", "6"]] {
        let formats = formats.map(|outfmt| (outfmt, ["0", "1"].contains(&outfmt)));
        assert_owned_formats_as_alone(&argv, &formats);
    }
}

/// Makes the protein database `path` of the records `records` (`-parse_seqids`), whose sequences
/// have the taxid `taxid`.
fn make_protein_database(path: &std::path::Path, taxid: &str, records: &[(&str, &[u8])]) {
    let input = TempFasta::new("made_database.fa", records);
    let (input, path) = (input.0.display().to_string(), path.display().to_string());
    crate::api::run_makeblastdb(
        &[
            "-in",
            &input,
            "-dbtype",
            "prot",
            "-parse_seqids",
            "-taxid",
            taxid,
            "-out",
            &path,
        ],
        &mut std::io::empty(),
        &mut Vec::new(),
        &mut Vec::new(),
    )
    .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
}

/// BLASTX over three query batches, whose first query's generated id is the Seq-align id of the
/// sequence X that the second one reports: outfmt 5's scope still finds that query, so its run
/// refuses X, and the scope of the table's batch loads X. The table's taxid is then
/// - the one of an earlier database's record that also holds X's id
///   (`common::database::refuse_found_apart`);
/// - for the third query's sequence, the one of X, whose second line holds that sequence's id and
///   which the data loader keeps from the second batch (the run's record of loads,
///   `blastx::database::ReportedSubjects::note_loaded`; as row `db.hr2.bx.L1e.b1.6y`).
///
/// It holds what the call writes, not those two rules: here both formats also run alone after the
/// shared search, so the call writes the same without either.
#[test]
fn a_blastx_table_loads_by_an_id_that_an_earlier_batch_generated() {
    let test = "a_blastx_table_loads_by_an_id_that_an_earlier_batch_generated";
    if !in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        return;
    }
    let holder = read_records("tests/db_search/hr2/zlxpP.fa".as_ref());
    let reports = read_records("tests/db_search/hr2/nq_XBx.fna".as_ref());
    let queries = TempFasta::new(
        "generated_id.fna",
        &[
            ("none", b"ACGTTGCAACGTTAGC".repeat(6).as_slice()),
            ("qpX", reports[0].seq()),
            ("qpB", reports[1].seq()),
        ],
    );
    let queries = queries.0.display().to_string();
    let folder = super::support::temp_path("generated_id_db");
    std::fs::create_dir_all(&folder).unwrap();
    let [earlier, own, two_lines] = ["earlier", "own", "two_lines"].map(|name| folder.join(name));
    let unlike = b"MKWCHNPDEYFWMHCKPNDWYEHMCFKNPWDHYECMWNKPFHD".repeat(2);
    let lines = "lcl|hx first line\u{1}lcl|Query_1 second line";
    make_protein_database(&earlier, "9606", &[(lines, &unlike)]);
    make_protein_database(&own, "10090", &[("lcl|Query_1 own", holder[0].seq())]);
    let lines = "lcl|Query_1 first line\u{1}ref|NP_100001.1| second line";
    make_protein_database(&two_lines, "10090", &[(lines, holder[0].seq())]);
    let [earlier, own, two_lines] =
        [earlier, own, two_lines].map(|path| path.display().to_string());
    for (database, subject, taxid) in [
        (format!("{earlier} {own}"), "Query_1", "9606"),
        (
            format!("{} {two_lines}", multidb(&["pP"])),
            "ref|NP_100001.1|",
            "10090",
        ),
    ] {
        let argv = [
            "losat", "blastx", "-query", &queries, "-db", &database, "-evalue", "1e-10",
        ];
        let table = ("6 qseqid sseqid staxid evalue", false);
        let (result, sinks, _) = search_refusing(&argv, &[table]);
        assert_eq!(result, Ok(()));
        let rows = String::from_utf8(sinks[0].clone()).unwrap();
        let mut fields = rows.lines().map(|row| row.split('\t').collect::<Vec<_>>());
        let row = fields.find(|fields| fields[1] == subject);
        assert_eq!(row.map(|fields| fields[2]), Some(taxid), "{rows}");
        for formats in [[("5", true), table], [table, ("5", true)]] {
            assert_owned_formats_as_alone(&argv, &formats);
        }
    }
    let _ = std::fs::remove_dir_all(&folder);
}

/// A codon of the amino acid `residue`.
fn codon(residue: u8) -> &'static str {
    match residue {
        b'A' => "GCT",
        b'R' => "CGT",
        b'N' => "AAC",
        b'D' => "GAC",
        b'C' => "TGC",
        b'Q' => "CAG",
        b'E' => "GAA",
        b'G' => "GGT",
        b'H' => "CAC",
        b'I' => "ATC",
        b'L' => "CTG",
        b'K' => "AAA",
        b'M' => "ATG",
        b'F' => "TTC",
        b'P' => "CCG",
        b'S' => "TCT",
        b'T' => "ACC",
        b'W' => "TGG",
        b'Y' => "TAC",
        b'V' => "GTT",
        _ => panic!("no codon for {residue}"),
    }
}

/// The scope of outfmt 5's run still holds the query of an earlier batch, whose id hides a
/// sequence there; the scope of the table's batch does not, so the table loads that sequence
/// (`common::database::refuse_found_apart`): it stops at a lookup that NCBI ends with an error
/// (`ldqn`'s sequence has the id of the first query), or writes the record of another sequence.
#[test]
fn a_table_beside_outfmt_5_loads_what_an_earlier_query_hides() {
    let test = "a_table_beside_outfmt_5_loads_what_an_earlier_query_hides";
    if !in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        return;
    }
    let letters = |name: &str| {
        let path = multidb(&[name]) + ".fa";
        read_records(path.as_ref())[0].seq().to_vec()
    };
    let (own, other) = (letters("vnN"), letters("xnN"));
    let file = TempFasta::new(
        "own_record.fna",
        &[
            ("ref|NM_100001| vtitle 1 unversioned", own.as_slice()),
            ("qx", other.as_slice()),
        ],
    );
    let query = file.0.display().to_string();
    let database = multidb(&["xnN", "vnN"]);
    // BLASTX: the letters of the proteins of the same two ids.
    let codons = |name: &str| -> String { letters(name).iter().map(|&aa| codon(aa)).collect() };
    let (own, other) = (codons("vpP"), codons("xpP"));
    let translated = TempFasta::new(
        "own_record_x.fna",
        &[
            ("ref|NP_100001| vtitle 1 unversioned", own.as_bytes()),
            ("qx", other.as_bytes()),
        ],
    );
    let translated = translated.0.display().to_string();
    let proteins = multidb(&["xpP", "vpP"]);
    for (program, query, database) in [
        ("blastn", &query, &database),
        ("tblastx", &query, &database),
        ("blastx", &translated, &proteins),
    ] {
        let argv = [
            "losat",
            program,
            "-query",
            query,
            "-db",
            database,
            "-parse_deflines",
            "-evalue",
            "1e-5",
        ];
        for formats in [["5", "6"], ["6", "5"]] {
            // BLASTX's run alone refuses the first query's own sequence in both.
            let formats = formats.map(|outfmt| (outfmt, program == "blastx"));
            assert_owned_formats_as_alone(&argv, &formats);
        }
    }
}

/// [`a_table_beside_outfmt_5_loads_what_an_earlier_query_hides`] where the table's prefetch stops.
#[test]
fn a_table_beside_outfmt_5_stops_at_what_an_earlier_query_hides() {
    let test = "a_table_beside_outfmt_5_stops_at_what_an_earlier_query_hides";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = multidb(&["ldan", "ldqn"]);
    let query = multidb(&["mix2_q.fna"]);
    let argv = [
        "losat", "blastn", "-query", &query, "-db", &database, "-evalue", "1e-10",
    ];
    let (xml, table, seq_annot) = (("5", false), ("6", true), ("8", false));
    assert_owned_formats_as_alone(&argv, &[xml, table]);
    assert_owned_formats_as_alone(&argv, &[table, xml]);
    assert_owned_formats_as_alone(&argv, &[seq_annot, xml, table]);
    // A table of fields that read nothing of a sequence: its prefetch stops alike.
    let query_fields = ("6 qseqid evalue", true);
    assert_owned_formats_as_alone(&argv, &[xml, query_fields]);
    assert_owned_formats_as_alone(&argv, &[query_fields, xml]);
    // BLASTX: the first query has the id that the prefetch of the second one's batch cannot load. Its
    // run alone refuses that query's own sequence, but where no letters are read.
    let argv = [
        "losat",
        "blastx",
        "-query",
        "tests/db_search/t5/thr_nqyr.fna",
        "-db",
        "tests/db_search/t5/ppig1",
        "-evalue",
        "1e-5",
        "-parse_deflines",
    ];
    let (xml, query_fields) = (("5", true), ("6 qseqid evalue", false));
    assert_owned_formats_as_alone(&argv, &[xml, table]);
    assert_owned_formats_as_alone(&argv, &[table, xml]);
    assert_owned_formats_as_alone(&argv, &[seq_annot, xml, table]);
    assert_owned_formats_as_alone(&argv, &[xml, query_fields]);
}

/// A BLASTX call whose first format, the archive, reads no sequence, with a table that LOSAT
/// refuses for a sequence with a query's id (row `db.pd.blastx.clash`; its `.6i` writes the fields
/// without the letters) and a table that stops at its prefetch of another sequence: the check of
/// the ids comes first and then the stop (`blastx::native::reported_batch`), and each format
/// writes or ends as its run alone, in every order.
#[test]
fn a_blastx_table_refused_for_a_query_leaves_the_stop_of_another_as_alone() {
    let named = read_records("tests/db_search/pd_clash_q.fna".as_ref());
    let stopping = read_records("tests/db_search/multidb/mix2_qcx.fna".as_ref());
    let records: Vec<(&str, &[u8])> = ["XP_000001.1 a", "qa", "qb"]
        .into_iter()
        .zip(named.iter().chain(&stopping).map(|record| record.seq()))
        .collect();
    let file = TempFasta::new("named_and_stopping.fna", &records);
    let query = file.0.display().to_string();
    let database = format!("tests/db_search/ids/prot_v5 {}", multidb(&["pa", "put"]));
    let argv = [
        "losat",
        "blastx",
        "-query",
        &query,
        "-db",
        &database,
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    let archive = ("11", false);
    let (refused, stops) = (("6", true), ("6 qseqid sseqid stitle slen evalue", true));
    for formats in [
        [archive, refused, stops],
        [archive, stops, refused],
        [refused, archive, stops],
        [stops, refused, archive],
    ] {
        assert_owned_formats_as_alone(&argv, &formats);
    }
    // Two errors: the check's for the query's id, the prefetch's for the other sequence.
    let error = |(outfmt, _): (&str, bool)| {
        search_refusing(&argv, &[(outfmt, false)])
            .0
            .expect_err("the format alone")
    };
    assert_ne!(error(refused), error(stops));
}

/// [`a_table_beside_outfmt_5_stops_at_what_an_earlier_query_hides`] for outfmt 8, which NCBI
/// prefetches for at `PRE_FETCH_SEQS_LIMIT=2147483647` alone.
#[test]
fn outfmt_8_beside_outfmt_5_stops_at_its_prefetch_without_a_limit() {
    let test = "outfmt_8_beside_outfmt_5_stops_at_its_prefetch_without_a_limit";
    let environment = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "2147483647")];
    if !in_child(module_path!(), test, &environment) {
        return;
    }
    let database = multidb(&["ldan", "ldqn"]);
    let query = multidb(&["mix2_q.fna"]);
    let argv = [
        "losat", "blastn", "-query", &query, "-db", &database, "-evalue", "1e-10",
    ];
    assert_owned_formats_as_alone(&argv, &[("5", false), ("8", true)]);
}

/// [`a_table_beside_outfmt_5_loads_what_an_earlier_query_hides`] for a sequence whose lookup finds
/// nothing: LOSAT refuses the table's run alone at the batch whose query does not hide it, and so
/// the table of the call.
#[test]
fn a_table_beside_outfmt_5_is_refused_at_a_hidden_sequence_that_no_lookup_finds() {
    let test = "a_table_beside_outfmt_5_is_refused_at_a_hidden_sequence_that_no_lookup_finds";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let records = read_records("tests/db_search/ids/nlook.fna".as_ref());
    // The lookup of a version 4 database finds no `nat` id; that of `lcl|300` gives the sequence of
    // `bbs|300` first, whose Bioseq NCBI's scope does not get for it (an empty handle: rows
    // `db.id.blastn.look.bbs.v4.6.reject` and `db.id.blastn.look.key.lcl.6.reject`).
    for (database, record, own) in [
        ("nlook_v4", 2, "nat|NA000002.1| named annotation track id"),
        ("nlook_v5", 5, "lcl|300 local integer id after bbs|300"),
    ] {
        let letters = records[record].seq().to_vec();
        let file = TempFasta::new(
            &format!("no_lookup_{database}.fna"),
            &[(own, letters.as_slice()), ("qx", letters.as_slice())],
        );
        let query = file.0.display().to_string();
        let database = format!("tests/db_search/ids/{database}");
        for program in ["blastn", "tblastx"] {
            let argv = [
                "losat",
                program,
                "-query",
                &query,
                "-db",
                &database,
                "-parse_deflines",
                "-evalue",
                "1e-20",
            ];
            assert_owned_formats_as_alone(&argv, &[("5", false), ("6", true)]);
            assert_owned_formats_as_alone(&argv, &[("6", true), ("5", false)]);
        }
    }
}

/// A table of fields that read nothing of a sequence before one that reads it, in batches of one
/// query with the prefetch off: the run's record holds what either reads (`LoadsFormat::of_all`).
#[test]
fn a_blastx_table_after_one_of_query_fields_reads_its_own_loads() {
    let test = "a_blastx_table_after_one_of_query_fields_reads_its_own_loads";
    if !in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        return;
    }
    let argv = [
        "losat",
        "blastx",
        "-query",
        "tests/db_search/hr2/nq_12x.fna",
        "-db",
        "tests/db_search/hr2/spP tests/db_search/multidb/pP",
    ];
    let fields = "6 qseqid evalue";
    for formats in [&[fields, "6"][..], &["8", fields, "6"], &["6", fields]] {
        let formats: Vec<_> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
        assert_owned_formats_as_alone(&argv, &formats);
    }
}
