//! Library calls of several formats whose runs alone load the database's sequences differently, in
//! the programs whose shared search walks the loads once for the call (BLASTN, BLASTX, TBLASTN and
//! TBLASTX; line DBID hlb-mix5-scope): each format writes what its run alone writes. The subject is
//! a database sequence whose Seq-align id another database of the search also holds, so that the
//! loads decide whose record (id, title, length, letters) the reports write.

use super::support::{
    assert_formats_as_alone, assert_owned_formats_as_alone, assert_rows_show_their_records,
    database_own_records, fasta_own_records, read_records, search_refusing, shows_own_records,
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
    // Two subjects of one database that follow each other in the hits and whose ids match.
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
    assert_later_format_reads_its_own_loads(&weak);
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
/// `tblastn::tblastn_outfmt_5_beside_a_table_writes_each_formats_own_scope`. BLASTN, BLASTP, BLASTX
/// and TBLASTX show each hit's own record in every format, whatever the scope: their shared search
/// writes both.
fn assert_split_outfmt_5_beside_a_table_as_alone(program: &str) {
    for queries in ["12", "21", "11"] {
        let file = split_queries(queries);
        let query = file.0.display().to_string();
        let database = split_database(program);
        let argv = ["losat", program, "-query", &query, "-db", database];
        for formats in [["5", "6"], ["6", "5"], ["5", "7"]] {
            let formats = formats.map(|outfmt| (outfmt, false));
            assert_owned_formats_as_alone(&argv, &formats);
            if shows_own_records(program) {
                assert_formats_as_alone(&argv, &formats);
            } else {
                assert!(
                    search_refusing(&argv, &formats).0.is_err(),
                    "{program} {queries} {formats:?}"
                );
            }
        }
        if shows_own_records(program) {
            let (files, reported) = match program {
                "blastx" => (
                    ["xpP", "vpP"],
                    ["gi|5201|ref|NP_100001.1|", "ref|NP_100001|"],
                ),
                _ => (
                    ["xnN", "vnN"],
                    ["gi|5201|ref|NM_100001.1|", "ref|NM_100001|"],
                ),
            };
            let files = files.map(|name| format!("tests/db_search/multidb/{name}.fa"));
            assert_rows_show_their_records(
                &[&argv[..], &["-evalue", "1e-10"]].concat(),
                &fasta_own_records(&files.each_ref().map(String::as_str)),
                &reported,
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
/// and the table ends with the error of its own. The tables of BLASTN, BLASTP, BLASTX and TBLASTX
/// look no sequence up and are written ([`assert_mix2_rows`]).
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
        let own = shows_own_records(program);
        assert_owned_formats_as_alone(&argv, &[("8", false), ("6", !own)]);
        if own {
            assert_mix2_rows(&argv);
        }
    }
}

/// The rows of BLASTN's or TBLASTX's search `argv` of `mix2_q.fna` in `multidb`'s `na` and `nnp` (a database
/// without an accession table, which ends NCBI's lookup of `na`'s ids), or of BLASTX's of
/// `mix2_qcx.fna` in `pa` and `put`, are the hits' own records.
pub(super) fn assert_mix2_rows(argv: &[&str]) {
    if argv[1] == "blastx" {
        let mut own = database_own_records("tests/db_search/multidb/pa");
        // `put`, made without -parse_seqids: the first record of `ids/ids_q.faa`.
        own.extend(fasta_own_records(&["tests/db_search/ids/ids_q.faa"]));
        assert_rows_show_their_records(argv, &own, &["sp|P69905.2|", "qp1"]);
        return;
    }
    let own = fasta_own_records(&[
        "tests/db_search/multidb/na.fa",
        "tests/db_search/multidb/nnp.fa",
    ]);
    let reported = ["ENST00000320868.9", "ENSTTEST0001.1", "FBtr0083245"];
    assert_rows_show_their_records(argv, &own, &reported);
}

/// At `PRE_FETCH_SEQS_LIMIT=2147483647` NCBI's prefetch runs for outfmt 8 too, not for the
/// archive: its stop ends outfmt 8 alone (`FormatBatches::later_prefetch`), but in BLASTN, BLASTP,
/// BLASTX and TBLASTX, which look no sequence up.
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
        let own = shows_own_records(program);
        assert_owned_formats_as_alone(&argv, &[("11", false), ("8", !own)]);
        if own {
            assert_mix2_rows(&argv);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
/// NCBI's outfmt 0 looks the sequence of a description line up a second time, by the id that it
/// shows, where that finds another sequence (rows `db.hr1.bp.disp.0` and `db.hr1.bp.disp.pf.0` of
/// BLASTP). BLASTX's description lines and headings show the hit's own title, in every format and
/// call.
#[test]
fn a_description_line_shows_the_hits_own_title_where_its_id_gives_another_sequence() {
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
        assert_owned_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
    }
    let own = [
        ("zhApP", "gi|5301|ref|NP_100001.1| atitle holder A"),
        ("zhBpP", "gi|5302|ref|NP_100001.1| btitle holder B"),
    ]
    .map(|(name, defline)| {
        let database = format!("tests/db_search/multidb/{name}");
        let letters = super::support::database_fields(&database, "%s");
        super::support::OwnRecord::new(defline, letters.trim_end().as_bytes())
    });
    let reported = ["gi|5301|ref|NP_100001.1|", "gi|5302|ref|NP_100001.1|"];
    assert_rows_show_their_records(&argv, &own, &reported);
    for title in [
        "\nNP_100001.1 atitle holder A ",
        "\nNP_100001.1 btitle holder B ",
    ] {
        super::support::assert_pairwise_title(&argv, title);
    }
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

/// A database sequence with the Seq-id of the query of an earlier batch, which NCBI's scope of
/// outfmt 5's run still holds and that of the table's batch does not, is the sequence itself in both
/// formats, in BLASTN and TBLASTX.
#[test]
fn a_sequence_with_an_earlier_querys_id_is_itself_beside_outfmt_5() {
    let test = "a_sequence_with_an_earlier_querys_id_is_itself_beside_outfmt_5";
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
            "1e-5",
        ];
        for formats in [["5", "6"], ["6", "5"]] {
            let formats = formats.map(|outfmt| (outfmt, false));
            assert_owned_formats_as_alone(&argv, &formats);
        }
        let own = fasta_own_records(&[
            "tests/db_search/multidb/xnN.fa",
            "tests/db_search/multidb/vnN.fa",
        ]);
        let reported = ["gi|5201|ref|NM_100001.1|", "ref|NM_100001|"];
        assert_rows_show_their_records(&argv, &own, &reported);
    }
}

/// A database sequence whose id has the form of a generated query id (`lcl|Query_1`), searched with
/// two queries in batches of one, is itself in BLASTN's outfmt 5 and in the formats beside it.
#[test]
fn a_sequence_with_a_generated_query_id_is_itself_beside_outfmt_5() {
    let test = "a_sequence_with_a_generated_query_id_is_itself_beside_outfmt_5";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = multidb(&["ldan", "ldqn"]);
    let query = multidb(&["mix2_q.fna"]);
    let argv = [
        "losat", "blastn", "-query", &query, "-db", &database, "-evalue", "1e-10",
    ];
    // The last table's fields read nothing of a sequence.
    let (xml, table, query_fields) = (("5", false), ("6", false), ("6 qseqid evalue", false));
    assert_owned_formats_as_alone(&argv, &[xml, table]);
    assert_owned_formats_as_alone(&argv, &[table, xml]);
    assert_owned_formats_as_alone(&argv, &[("8", false), xml, table]);
    assert_owned_formats_as_alone(&argv, &[query_fields, xml]);
    let own = fasta_own_records(&[
        "tests/db_search/multidb/ldan.fa",
        "tests/db_search/multidb/ldqn.fa",
    ]);
    assert_rows_show_their_records(&argv, &own, &["loadord", "lcl|Query_1"]);
}

/// [`a_sequence_with_an_earlier_querys_id_is_itself_beside_outfmt_5`] for a sequence whose id NCBI's
/// lookup does not find: BLASTN and TBLASTX look none up and write the sequence's own record in both
/// formats and in every batch.
#[test]
fn a_sequence_that_no_lookup_finds_is_itself_beside_outfmt_5() {
    let test = "a_sequence_that_no_lookup_finds_is_itself_beside_outfmt_5";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let records = read_records("tests/db_search/ids/nlook.fna".as_ref());
    // The lookup of a version 4 database finds no `nat` id; that of `lcl|300` gives the sequence of
    // `bbs|300` first, whose Bioseq NCBI's scope does not get for it (an empty handle: rows
    // `db.id.blastn.look.bbs.v4.6` and `db.id.blastn.look.key.lcl.6`).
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
            assert_owned_formats_as_alone(&argv, &[("5", false), ("6", false)]);
            assert_owned_formats_as_alone(&argv, &[("6", false), ("5", false)]);
            let sequences = fasta_own_records(&["tests/db_search/ids/nlook.fna"]);
            let ids = own.split(' ').next().expect("the record's Seq-id");
            assert_rows_show_their_records(&argv, &sequences, &[ids]);
        }
    }
}

/// A table of fields that read nothing of a sequence before one that reads it, in batches of one
/// query with the prefetch off.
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-857
/// The tables of a call each show the taxonomy names of their own field list, whatever the table
/// before them asks: in TBLASTN and TBLASTX the names of a call were those of its first table, so a
/// later one wrote `N/A` for each name.
#[test]
fn each_table_of_a_call_shows_the_names_of_its_own_fields() {
    let test = "each_table_of_a_call_shows_the_names_of_its_own_fields";
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    let taxdb = taxdb.display().to_string();
    if !in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    let formats = ["6 qseqid nident", "6 qseqid sscinames", "18", "7 scomname"];
    let formats = formats.map(|outfmt| (outfmt, false));
    for (program, database, query) in [
        ("blastp", "pdup_t", "pdup_q.faa"),
        ("blastx", "pdup_t", "ndup_q.fna"),
        ("blastn", "ndup_t", "ndup_q.fna"),
        ("tblastn", "ndup_t", "pdup_q.faa"),
        ("tblastx", "ndup_t", "ndup_q.fna"),
    ] {
        let directory = "tests/db_search/ids";
        let (database, query) = (
            format!("{directory}/{database}"),
            format!("{directory}/{query}"),
        );
        let argv = ["losat", program, "-db", &database, "-query", &query];
        assert_formats_as_alone(&argv, &formats);
        let (_, sinks, _) = search_refusing(&argv, &formats);
        let names = String::from_utf8_lossy(&sinks[1]).into_owned();
        assert!(
            !names.is_empty() && !names.contains("N/A"),
            "{program}: {names}"
        );
    }
}
