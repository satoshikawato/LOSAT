use super::*;

#[test]
fn v1_output_format_reads_the_frozen_numbers() {
    use crate::report::OutputFormat;
    let parse = super::v1_blastp::v1_output_format;
    assert_eq!(parse("0").unwrap(), (OutputFormat::Pairwise, None));
    assert_eq!(parse("6").unwrap(), (OutputFormat::Tabular, None));
    assert_eq!(
        parse("7").unwrap(),
        (OutputFormat::TabularWithComments, None)
    );
    // With custom fields
    let (fmt, fields) = parse("6 qaccver saccver").unwrap();
    assert_eq!(fmt, OutputFormat::Tabular);
    assert_eq!(fields, Some("qaccver saccver".to_string()));
    // Invalid format; ABI v1 reads `06` as no format.
    assert!(parse("99").is_err());
    assert!(parse("06").is_err());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
#[test]
fn tblastx_web_args_reject_unimplemented_outfmt() {
    let parse = |values: &[&str]| parse_tblastx_args(values);

    assert_eq!(parse(&["-outfmt", "6"]).expect("outfmt 6").outfmt, "6");
    assert_eq!(parse(&["-outfmt=6"]).expect("outfmt=6").outfmt, "6");
    assert!(parse(&["-outfmt", "0"]).is_err());
    assert!(parse(&["-outfmt=7"]).is_err());
    assert!(parse(&["-outfmt", "6 qseqid sseqid"]).is_err());
}

// Plan TD-1 (a fail-fast fix): a genetic code without a table is refused as the arguments are read;
// the search panicked on it, which ended the engine of the page.
#[test]
fn tblastx_web_args_refuse_an_unknown_genetic_code() {
    for flag in ["-query_gencode", "-db_gencode"] {
        for id in ["0", "7", "8", "99", "255"] {
            let joined = format!("{flag}={id}");
            for words in [&[flag, id][..], &[joined.as_str()]] {
                let error = parse_tblastx_args(words).unwrap_err();
                assert_eq!(
                    error,
                    format!("{flag} parse error: unsupported genetic code {id}")
                );
            }
        }
        // The last one given counts, as before.
        assert!(parse_tblastx_args(&[flag, "99", flag, "4"]).is_ok());
        assert!(parse_tblastx_args(&[flag, "4", flag, "99"]).is_err());
        let joined = format!("{flag}=11");
        for words in [&[flag, "11"][..], &[joined.as_str()]] {
            let args = parse_tblastx_args(words).expect("genetic code 11");
            let (code, other) = match flag {
                "-query_gencode" => (args.query_gencode, args.db_gencode),
                _ => (args.db_gencode, args.query_gencode),
            };
            assert_eq!((code, other), (11, 1));
        }
        let error = parse_tblastx_args(&[flag, "x"]).unwrap_err();
        assert!(error.contains("parse error: invalid digit"), "{error}");
    }
}

// Plan TD-1: ABI v1 is frozen, so its BLASTP checks the options before the output
// format and refuses a tabular field that it does not write, as before S08+ (the CLI
// and ABI v2 follow NCBI: -outfmt first, an unknown token ignored).
#[test]
fn blastp_web_pair_keeps_v1_error_order_and_fields() {
    let args = |outfmt: &str, extra: &[&str]| {
        let mut words = vec!["-outfmt", outfmt];
        words.extend_from_slice(extra);
        parse_blastp_args(&words).expect("blastp web args")
    };
    let fasta = ">q\nMKVLAAGIVGLLLAQPAMAAEIPVDPALAV\n";
    let error = |outfmt: &str, extra: &[&str]| {
        engine_error(v1_blastp::run_web_pair(args(outfmt, extra), fasta, fasta).unwrap_err())
    };
    assert_eq!(
        error("6 nosuch", &[]),
        "unsupported blastp tabular field 'nosuch'"
    );
    assert_eq!(
        error("9", &[]),
        "Unsupported output format: 9. Supported: 0, 6, 7"
    );
    assert_eq!(
        error("9", &["-num_threads", "0"]),
        "num_threads must be greater than zero"
    );
    assert!(!error("9", &["-ungapped"]).contains("output format"));
    assert!(error("6 nosuch", &["-matrix", "FOO"]).contains("FOO"));
    assert!(v1_blastp::run_web_pair(args("6 qseqid sseqid std", &[]), fasta, fasta).is_ok());
}

// Line RG item X-evalue-nan: ABI v1's BLASTP and TBLASTX read `-evalue` with NCBI's CArg_Double
// (`web_v1_argv::ncbi_double`), as the CLI and v1's BLASTN and TBLASTN: a signed infinity,
// NaN with its sign and `n-char-sequence` and `1e999`, not a bare `inf` or `nan`, which NCBI's
// reader refuses (v1 read them with Rust's `str::parse`). BLASTP then refuses an infinite value with
// its composition-based redo (decision D12) and searches it without; TBLASTX searches any.
#[test]
fn blastp_and_tblastx_web_pairs_read_evalue_as_ncbi() {
    let blastp = |extra: &[&str]| {
        let mut words = vec!["-outfmt", "6"];
        words.extend_from_slice(extra);
        parse_blastp_args(&words)
    };
    let tblastx = |extra: &[&str]| {
        let mut words = vec!["-outfmt", "6"];
        words.extend_from_slice(extra);
        parse_tblastx_args(&words)
    };
    for value in ["inf", "nan", "NaN", "infinity", " 1"] {
        let joined = format!("-evalue={value}");
        for words in [&["-evalue", value][..], &[joined.as_str()]] {
            let error = blastp(words).unwrap_err();
            assert!(error.contains("parse error: expected a number"), "{error}");
            let error = tblastx(words).unwrap_err();
            assert!(error.contains("parse error: expected a number"), "{error}");
        }
    }
    for (value, bits) in [
        ("+inf", f64::INFINITY.to_bits()),
        ("1e999", f64::INFINITY.to_bits()),
        ("1e-5", 1e-5f64.to_bits()),
    ] {
        assert_eq!(
            blastp(&["-evalue", value])
                .unwrap()
                .evalue
                .map(f64::to_bits),
            Some(bits)
        );
        assert_eq!(tblastx(&["-evalue", value]).unwrap().evalue.to_bits(), bits);
    }
    for value in ["-nan", "+nan(1)"] {
        assert!(blastp(&["-evalue", value])
            .unwrap()
            .evalue
            .unwrap()
            .is_nan());
        assert!(tblastx(&[&format!("-evalue={value}")])
            .unwrap()
            .evalue
            .is_nan());
    }
    let protein = ">q\nMKVLAAGIVGLLLAQPAMAAEIPVDPALAV\n";
    let error = engine_error(
        v1_blastp::run_web_pair(blastp(&["-evalue", "+inf"]).unwrap(), protein, protein)
            .unwrap_err(),
    );
    assert!(error.contains("an infinite -evalue (inf)"), "{error}");
    for extra in [
        &["-evalue", "+inf", "-comp_based_stats", "0"][..],
        &["-evalue", "-nan"],
    ] {
        assert!(v1_blastp::run_web_pair(blastp(extra).unwrap(), protein, protein).is_ok());
    }
    let nucleotide = ">q\nATGAAAGTTCTGGCAGCAGGTATTGTTGGTCTGCTGCTGGCACAGCCGGCAATGGCA\n";
    for value in ["+inf", "-nan"] {
        let args = tblastx(&["-evalue", value]).unwrap();
        assert!(v1_tblastx::run_web_pair(args, nucleotide, nucleotide).is_ok());
    }
}

// Plan TD-1: ABI v1 is frozen, so its BLASTN keeps outfmt 6 and 7 and rejects
// outfmt 0, which the engine implements since LOSAT Web session S07, with the error
// that it gave before.
#[test]
fn blastn_web_pair_keeps_rejecting_outfmt_0() {
    let args = |outfmt: &str| parse_blastn_args(&["-outfmt", outfmt]).expect("blastn web args");
    let fasta = ">q\nACGTACGTACGTACGTACGTACGTACGTACGT\n";
    let error = v1_blastn::run_web_pair(args("0"), fasta, fasta).unwrap_err();
    assert_eq!(engine_error(error), "unsupported BLASTN output format: 0");
    assert!(v1_blastn::run_web_pair(args("6"), fasta, fasta).is_ok());
    // Plan TD-1: LOSAT's limits come after NCBI's checks and before the records; an
    // empty query gives the empty report of NCBI and of v1 before S07+.
    let with = |extra: &[&str]| {
        let mut words = vec!["-outfmt", "6"];
        words.extend_from_slice(extra);
        parse_blastn_args(&words).expect("blastn web args")
    };
    let empty_record = ">s0\n>s1\nACGTACGTACGTACGTACGTACGTACGTACGT\n";
    assert!(v1_blastn::run_web_pair(with(&[]), "", empty_record).is_ok());
    // An empty query gives the empty report whatever the subject's deflines or LOSAT's
    // limits (as before S07+ and in NCBI); the serial build still checks threads first.
    let tab_defline = ">s0\tx\nACGTACGTACGTACGTACGTACGTACGTACGT\n";
    assert!(v1_blastn::run_web_pair(with(&[]), "", tab_defline).is_ok());
    assert!(v1_blastn::run_web_pair(with(&["-evalue", "1e400"]), "", fasta).is_ok());
    #[cfg(not(feature = "parallel"))]
    assert!(v1_blastn::run_web_pair(with(&["-num_threads", "2"]), "", fasta).is_err());
    // A subject without residues gets its warning and is not searched, as in the CLI.
    assert!(v1_blastn::run_web_pair(with(&[]), fasta, empty_record).is_ok());
    // NCBI's CArg_Double reads a signed infinity and NaN, not a bare `inf`, and NCBI
    // searches with them (E2g).
    let error = parse_blastn_args(&["-outfmt", "6", "-evalue", "inf"]).unwrap_err();
    assert!(error.contains("expected a number"), "{error}");
    assert!(v1_blastn::run_web_pair(with(&["-evalue", "+inf"]), fasta, fasta).is_ok());
    assert!(v1_blastn::run_web_pair(with(&["-evalue=+nan"]), fasta, fasta).is_ok());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:338-340
// Plan TD-1, revised (DW-48): ABI v1 reads its inputs with NCBI's reader, as the CLI: the
// same report for what the reader removes or changes, and every defline that it reads.
#[test]
fn inputs_are_read_by_ncbis_reader() {
    let dna = "GGATCCTTAGCAATCGGCTAAGCTTCCGATACGTTAGGCATCCAGTTCAGGATTACAGGCTTAACCGGT";
    let protein = "MKVLAAGIVGLLLAQPAMAAEIPVDPALAVKLTSGQTVEFRWDNGHYCPIM";
    for (program, letters) in [("blastn", dna), ("tblastx", dna), ("blastp", protein)] {
        let (head, tail) = letters.split_at(30);
        let subject = format!(">s1\n{letters}\n");
        let report = |query: &str| run_pair(program, query, &subject, "6", "");
        let expected = report(&format!(">q1 first\n{letters}\n")).expect("report");
        assert!(!expected.is_empty(), "{program}");
        for query in [
            format!(">q1 first\n{head}-{tail}\n"),
            format!(">q1 first\r\n{head}\r\n\r\n{tail}\r\n"),
            format!(";comment\n>q1 first\n{head} {tail}\n"),
            format!("  \n>q1 first\n{letters}\n>q2\n"),
        ] {
            assert_eq!(
                report(&query).as_ref(),
                Ok(&expected),
                "{program}: {query:?}"
            );
        }
        // A subject without residues among others gets its warning and counts in the
        // statistics of the search (the E-value differs), as in the CLI.
        let subjects = format!(">s0\n{subject}");
        let query = format!(">q1 first\n{letters}\n");
        let with_empty = run_pair(program, &query, &subjects, "6", "").expect("report");
        assert!(with_empty.starts_with(b"q1\ts1\t"), "{program}");
        // White space only is NCBI's `Query is Empty!`; comment lines only are not empty.
        assert_eq!(report(" \n"), Ok(Vec::new()), "{program}");
        let error = report(";comment\n").unwrap_err();
        assert!(error.contains("Empty sequence list"), "{error}");
        // A defline that is not ASCII is read as bytes.
        let named = report(&format!(">\u{3042}1\n{letters}\n")).expect("report");
        assert!(named.starts_with("\u{3042}1\t".as_bytes()), "{program}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:213-219
// TBLASTN (added on the Owner's request, 2026-11-04): `run_pair` returns the bytes of the
// shared vector (`tblastn::web::vector`), which `tests/web_v1_tblastn.rs` holds to the CLI.
#[test]
fn tblastn_web_pair_returns_the_cli_bytes_of_the_shared_vector() {
    use crate::algorithm::tblastn::web::vector;
    for case in vector::cases() {
        let extra = case.extra.join("\0");
        let expected = case
            .expected
            .map_err(|message| String::from_utf8(message).expect("UTF-8 message"));
        let (query, subject) = (vector::read(&case.query), vector::read(&case.subject));
        assert_eq!(
            run_pair(
                "tblastn",
                std::str::from_utf8(&query).expect("UTF-8 query"),
                std::str::from_utf8(&subject).expect("UTF-8 subject"),
                &case.outfmt,
                &extra
            ),
            expected,
            "{}",
            case.name
        );
    }
    let query = vector::read("query.faa");
    let subject = vector::read("subject.fna");
    let (query_text, subject_text) = (
        std::str::from_utf8(&query).expect("UTF-8 query"),
        std::str::from_utf8(&subject).expect("UTF-8 subject"),
    );
    // An empty `outfmt` is 6 (`web_outfmt_or_default`), as for the other programs.
    let fmt6 = vector::read("fmt6.out");
    assert_eq!(
        run_pair("tblastn", query_text, subject_text, " ", ""),
        Ok(fmt6)
    );
    // The words that name files or a database are refused before the search.
    assert_eq!(
        run_pair("tblastn", query_text, subject_text, "6", "-db\0nt"),
        Err("-db (a database search) is not supported in the browser yet".to_string())
    );
    assert_eq!(
        run_pair("tblastn", query_text, subject_text, "6", "-out\0x"),
        Err("file/help arguments are unsupported for the TBLASTN web API".to_string())
    );
    // `-help-full` asks for the CLI's help, as `-help` (line RG item E2).
    assert_eq!(
        run_pair("tblastn", query_text, subject_text, "6", "-help-full"),
        Err("file/help arguments are unsupported for the TBLASTN web API".to_string())
    );
    // A window with which NCBI's diagonal table never gets a length is refused, as the other
    // programs do (`check_diag_table_window`): from 2^30 less the 1660 letters of the three queries
    // and their sentinels, 1 more. The table's allocation ended the engine.
    for window in ["1073740165", "2147483647"] {
        let extra = format!("-window_size\0{window}");
        let error = run_pair("tblastn", query_text, subject_text, "6", &extra).unwrap_err();
        assert!(
            error.starts_with(&format!(
                "a -window_size of {window} with a query of 1660 letters ("
            )) && error.ends_with(" is not supported by LOSAT's TBLASTN"),
            "{error}"
        );
    }
    // A window with which positions of a subject's piece pass NCBI's 31 bits
    // (`check_diag_table_positions`): a second search lost hits without a word.
    for (program, query, subject) in [
        ("tblastn", query_text, subject_text),
        ("blastn", subject_text, subject_text),
    ] {
        assert_eq!(
            run_pair(program, query, subject, "6", "-window_size\x001068741824"),
            Err(format!(
                "a -window_size of 1068741824 (over 1068741823, where NCBI BLAST+ loses hits without a message) is not supported by LOSAT's {}",
                program.to_uppercase()
            ))
        );
    }
    // The serial module has no threads to give (as the CLI built without them).
    #[cfg(not(feature = "parallel"))]
    assert!(run_pair(
        "tblastn",
        query_text,
        subject_text,
        "6",
        "-num_threads\x002"
    )
    .is_err());
}

// The programs of ABI v1. BLASTX is none of them since the Owner's decision of 2026-12-31 (Q5): its
// word gets the error of any other unknown program.
#[test]
fn a_program_that_v1_does_not_run_is_refused_by_name() {
    for program in ["blastx", "psiblast", "BLASTN", ""] {
        assert_eq!(
            run_pair(program, ">q\nACGT\n", ">s\nMKV\n", "6", ""),
            Err(format!("unsupported LOSAT program: {program}"))
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:234-238 and 2570-2572
// `-searchsp` and `-dbsize` (added on gbdraw's request, 2026-11-10, so that a comparison's
// E-values have the scale of its genomes): `losat_web_run_pair` returns the bytes of the shared
// vector (`tests/fixtures/web_v1_search_space/`), which `tests/web_v1_search_space.rs` holds to
// the CLI.
#[test]
fn search_space_and_database_size_give_the_cli_bytes_of_the_shared_vector() {
    let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/web_v1_search_space");
    let read = |name: &str| {
        let path = dir.join(name);
        std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
    };
    let cases = String::from_utf8(read("cases.tsv")).expect("UTF-8 cases");
    let mut count = 0;
    for line in cases.lines().filter(|line| !line.starts_with('#')) {
        let [name, program, query, subject, outfmt, extra] =
            line.split('\t').collect::<Vec<_>>()[..]
        else {
            panic!("six columns: {line:?}");
        };
        let (query, subject) = (read(query), read(subject));
        let extra = extra.split_whitespace().collect::<Vec<_>>().join("\0");
        let expected = Ok(read(&format!("{name}.out")));
        assert_eq!(
            run_pair(
                program,
                std::str::from_utf8(&query).expect("UTF-8 query"),
                std::str::from_utf8(&subject).expect("UTF-8 subject"),
                outfmt,
                &extra
            ),
            expected,
            "{name}"
        );
        count += 1;
    }
    assert_eq!(count, 12);
}

// The two values are NCBI's `CArg_Int8` (`-dbsize`) and `CArg_Int8` of at least 0
// (`-searchsp`), read by the CLI's value parsers; an invalid one is refused with the parser's
// message, in the words of the other options of ABI v1 (`<flag> parse error: <detail>`).
#[test]
fn invalid_search_space_and_database_size_are_refused_as_the_cli_refuses_them() {
    use crate::web_v1_argv::ncbi_int8;
    use crate::web_v1_argv::nonnegative_ncbi_int8;
    let parse = |program: &str, words: &[&str]| -> Result<(Option<i64>, Option<i64>), String> {
        match program {
            "blastn" => parse_blastn_args(words).map(|args| (args.searchsp, args.dbsize)),
            "tblastx" => parse_tblastx_args(words).map(|args| (args.searchsp, args.dbsize)),
            _ => parse_blastp_args(words).map(|args| (args.searchsp, args.dbsize)),
        }
    };
    for program in ["blastn", "tblastx", "blastp"] {
        for (flag, parser) in [
            (
                "-searchsp",
                nonnegative_ncbi_int8 as fn(&str) -> Result<i64, String>,
            ),
            ("-dbsize", ncbi_int8 as fn(&str) -> Result<i64, String>),
        ] {
            for value in ["-1", "abc", "", "1.5", "0x", "9223372036854775808"] {
                let joined = format!("{flag}={value}");
                for words in [vec![flag, value], vec![joined.as_str()]] {
                    let expected = parser(value)
                        .err()
                        .map(|detail| format!("{flag} parse error: {detail}"));
                    let got = parse(program, &words).err();
                    assert_eq!(got, expected, "{program} {words:?}");
                }
            }
            let error = parse(program, &[flag]).unwrap_err();
            assert_eq!(error, format!("{flag} requires a value"), "{program}");
        }
        // The values that NCBI reads: a sign, hexadecimal, 64 bits; 0 is no search space.
        assert_eq!(
            parse(program, &["-searchsp", "0x10", "-dbsize=-3000000000"]),
            Ok((Some(16), Some(-3_000_000_000))),
            "{program}"
        );
        assert_eq!(
            parse(program, &["-searchsp=9223372036854775807"]),
            Ok((Some(i64::MAX), None)),
            "{program}"
        );
        assert_eq!(parse(program, &[]), Ok((None, None)), "{program}");
    }
}

/// What v1 states itself on top of the programs' defaults (`StrategyArgs::defaults`), and the
/// defaults that `docs/web/abi_v1.md` names. The other options follow the command line, whose
/// defaults `tests/fixtures/options/golden.txt` holds.
#[test]
fn v1_starts_from_the_programs_defaults_with_its_own_values() {
    let empty = Some(PathBuf::new());

    let blastn = parse_blastn_args(&[]).expect("blastn");
    assert_eq!((&blastn.subject, &blastn.out), (&empty, &empty));
    assert_eq!(blastn.query, PathBuf::new());
    assert_eq!(blastn.outfmt, "6");
    assert_eq!(blastn.evalue, Some(10.0));
    assert_eq!(
        (blastn.task.as_str(), blastn.word_size),
        ("megablast", None)
    );
    assert_eq!((blastn.strand.as_str(), blastn.num_threads), ("both", 1));

    let tblastx = parse_tblastx_args(&[]).expect("tblastx");
    assert_eq!((&tblastx.subject, &tblastx.out), (&empty, &empty));
    assert_eq!(tblastx.query, PathBuf::new());
    assert_eq!(
        (tblastx.outfmt.to_str(), tblastx.seg.to_str()),
        (Some("6"), Some("yes"))
    );
    assert_eq!((tblastx.evalue, tblastx.num_threads), (10.0, 1));
    assert_eq!((tblastx.query_gencode, tblastx.db_gencode), (1, 1));
    assert_eq!(tblastx.strand, "both");

    let blastp = parse_blastp_args(&[]).expect("blastp");
    assert_eq!((&blastp.subject, &blastp.out), (&empty, &empty));
    assert_eq!(blastp.query, PathBuf::new());
    assert_eq!(
        (blastp.outfmt.to_str(), blastp.task.as_str()),
        (Some("6"), "blastp")
    );
    assert_eq!((blastp.evalue, blastp.num_threads), (None, 1));
    assert_eq!(blastp.comp_based_stats, "2");
}
