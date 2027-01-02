//! The columns that a caller of `run_batches` names (`Batches::with_columns`), against the command
//! line of the same build: every column of `-outfmt 6` that the records do not hold.

use losat::api::{Batch, Column, ColumnData, ColumnValues, Columns, PackedRecords};

use super::*;

/// The columns of `-outfmt 6` that the records do not hold (`api::Column::in_record`).
const REPORT_COLUMNS: &str = "qseqid qgi qacc sseqid sallseqid sgi sallgi sacc sallacc staxid \
     staxids ssciname scomname sblastname sskingdom sscinames scomnames sblastnames sskingdoms \
     frames btop qcovs qcovhsp qcovus stitle salltitles";

/// The `losat` binary with this process's variables but LOSAT's own: the library's calls read NCBI's
/// (`BLASTDB`, `BATCH_SIZE`) here too, so that both see the same environment.
fn command_line() -> Command {
    let mut command = crate::support::losat();
    let own = |name: &std::ffi::OsStr| name.to_string_lossy().starts_with("LOSAT_");
    command.envs(std::env::vars_os().filter(|(name, _)| !own(name)));
    command
}

/// `check_columns` of every column of `REPORT_COLUMNS`.
fn check_report_columns(
    program: Program,
    query: &Path,
    subject: Result<&Path, &str>,
    pattern: Option<&Path>,
    options: &[&str],
) -> (Vec<u8>, usize) {
    let names: Vec<&str> = REPORT_COLUMNS.split_whitespace().collect();
    assert_eq!(names.len(), 26);
    check_columns(&names, program, query, subject, pattern, options)
}

/// The library's search of `query` (the file's bytes) against `subject` (`-subject`'s file) or
/// the database `db`, batch by batch with the columns `names`: the rows of
/// `-outfmt "6 std score <names> ppos"` after the fields of `std` are the command line's, and the
/// batches are those of a search without columns, also those of packed records (blastn) and with a
/// column alone. Gives the report and the number of batches.
pub(super) fn check_columns(
    names: &[&str],
    program: Program,
    query: &Path,
    subject: Result<&Path, &str>,
    pattern: Option<&Path>,
    options: &[&str],
) -> (Vec<u8>, usize) {
    let context = format!("{program} {} {subject:?} {options:?}", query.display());
    let search = validate(program, options).unwrap();
    let query_bytes = std::fs::read(query).unwrap();
    let subject_bytes = subject.map_or(Vec::new(), |path| std::fs::read(path).unwrap());
    let (queries, subjects) = read_inputs(&search, &query_bytes, &subject_bytes).unwrap();
    let mut inputs = match subject {
        Ok(_) => Inputs::new(&queries, &subjects),
        Err(db) => Inputs::database(&queries, db),
    };
    let pattern_bytes = pattern.map(|path| std::fs::read(path).unwrap());
    if let Some(bytes) = &pattern_bytes {
        inputs = inputs.phi_pattern(bytes);
    }
    let cli = |outfmt: &str| {
        let mut command = command_line();
        command.arg(program.name()).arg("-query").arg(query);
        match subject {
            Ok(path) => command.arg("-subject").arg(path),
            Err(db) => command.arg("-db").arg(db),
        };
        if let Some(path) = pattern {
            command.arg("-phi_pattern").arg(path);
        }
        let output = command
            .args(options)
            .args(["-outfmt", outfmt])
            .output()
            .expect("run the command line");
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert!(output.status.success(), "{context}: {stderr}");
        output
    };
    let columns = Columns::parse(names).unwrap();
    assert_eq!(columns.iter().count(), names.len());
    let of_all = with_columns(&search, inputs, &columns);
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    // The rows of the HSPs of the length 0, whose score and counts the records have otherwise.
    let mut empty = Vec::new();
    for (batch, values) in &of_all {
        diagnostics.extend_from_slice(&batch.diagnostics);
        for (at, hsp) in batch.hsps.iter().enumerate() {
            let own = match hsp.length {
                0 => "-".to_string(),
                _ => hsp.raw_score.to_string(),
            };
            empty.push(hsp.length == 0);
            report.extend_from_slice(own.as_bytes());
            for name in names {
                report.push(b'\t');
                match values.get(Column::from_name(name).unwrap()).unwrap() {
                    ColumnData::Int(numbers) => match numbers[at] {
                        Some(number) => report.extend_from_slice(number.to_string().as_bytes()),
                        None => report.extend_from_slice(b"N/A"),
                    },
                    ColumnData::Text(text) => report.extend_from_slice(text.get(at).unwrap()),
                    other => panic!("{name}: {other:?}"),
                }
            }
            // The row of a subject whose load throws has no counts; its record has them.
            let frames = values.get(Column::from_name("frames").unwrap());
            let ppos = match frames {
                Some(ColumnData::Text(frames)) if frames.get(at) == Some(b"0/0") => 0.0,
                _ => hsp.percent_positives(),
            };
            let ppos = match hsp.length {
                0 => "-".to_string(),
                _ => format!("{ppos:.2}"),
            };
            report.extend_from_slice(format!("\t{ppos}\n").as_bytes());
        }
    }
    let whole = cli(&format!("6 std score {} ppos", names.join(" ")));
    let rows: Vec<u8> = rows(&whole.stdout)
        .into_iter()
        .enumerate()
        .flat_map(|(at, row)| {
            let row = after_std(&whole.stdout[row]);
            if !empty.get(at).is_some_and(|empty| *empty) {
                return row.to_vec();
            }
            let tab = |byte: &u8| *byte == b'\t';
            let (first, last) = (row.iter().position(tab), row.iter().rposition(tab));
            [b"-", &row[first.unwrap()..=last.unwrap()], b"-\n"].concat()
        })
        .collect();
    assert!(
        report == rows,
        "{context}\n--- columns\n{}\n--- cli\n{}",
        String::from_utf8_lossy(&report),
        String::from_utf8_lossy(&rows)
    );
    if of_all.len() == 1 {
        let stderr = cli(&format!("6 std {}", names.join(" "))).stderr;
        assert_eq!(
            String::from_utf8_lossy(&diagnostics),
            String::from_utf8_lossy(&stderr),
            "{context}"
        );
    }
    if program == Program::Blastn {
        let packed = |bytes: &[u8]| PackedRecords::read(program, bytes).unwrap();
        let (queries, subjects) = (packed(&query_bytes), packed(&subject_bytes));
        let packed = match subject {
            Ok(_) => Inputs::packed(&queries, &subjects),
            Err(db) => Inputs::packed_database(&queries, db),
        };
        let packed = with_columns(&search, packed, &columns);
        assert!(packed == of_all, "{context}: packed records");
    }
    // A column asked for alone has the value that it has among all.
    for name in [
        "frames",
        "sscinames",
        "scomnames",
        "sskingdom",
        "sallacc",
        "stitle",
        "btop",
        "qcovs",
    ] {
        if !names.contains(&name) {
            continue;
        }
        let column = Column::from_name(name).unwrap();
        let alone = with_columns(&search, inputs, &Columns::parse([name]).unwrap());
        assert_eq!(alone.len(), of_all.len(), "{context}: {name}");
        for ((_, alone), (_, all)) in alone.iter().zip(&of_all) {
            assert_eq!(alone.get(column), all.get(column), "{context}: {name}");
        }
    }
    (report, of_all.len())
}

/// The fields of the report row `row` after the twelve of `std`, whose ids hold no tab.
fn after_std(row: &[u8]) -> &[u8] {
    row.splitn(13, |&byte| byte == b'\t').nth(12).unwrap()
}

/// Every batch of a search with `columns`, and its columns. Each batch is that of the search
/// without columns; its diagnostics hold those, and the messages of the columns' report.
fn with_columns(
    search: &losat::api::Search,
    inputs: Inputs,
    columns: &Columns,
) -> Vec<(Batch, ColumnValues)> {
    let context = format!(
        "{} {:?}",
        search.program(),
        columns.iter().map(Column::name).collect::<Vec<_>>()
    );
    let mut plain = run_batches(search, inputs).unwrap();
    let mut batches = run_batches(search, inputs)
        .unwrap()
        .with_columns(columns.clone());
    let all: Vec<(Batch, ColumnValues)> = std::iter::from_fn(|| {
        let batch = batches
            .next()?
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        let mut without = plain.next().unwrap().unwrap();
        let mut lines = batch.diagnostics.split(|&byte| byte == b'\n');
        for line in without.diagnostics.split(|&byte| byte == b'\n') {
            assert!(
                lines.any(|own| own == line),
                "{context}: {}",
                String::from_utf8_lossy(line)
            );
        }
        without.diagnostics.clone_from(&batch.diagnostics);
        assert!(without == batch, "{context}\n{without:?}\n{batch:?}");
        let values = batches.take_columns().unwrap();
        assert_eq!(values.len(), batch.hsps.len(), "{context}");
        Some((batch, values))
    })
    .collect();
    assert!(plain.next().is_none(), "{context}");
    all
}

/// The identities of TBLASTN's records are the same beside every report that reads the subject's
/// sequence: those on the letters of the sequence that the reports show for an id that two database
/// sequences share. Beside a report that reads nothing of the subject they are those on the
/// subject's own letters.
#[test]
fn the_records_identities_are_those_of_the_shown_sequence() {
    let query = std::fs::read(engine_tests("db_search/kb12i/pq6_ab.faa")).unwrap();
    let database = engine_tests("db_search/kb12i/nv6");
    let search = validate(Program::Tblastn, &["-evalue", "1e-5"]).unwrap();
    let (query, _) = read_inputs(&search, &query, b"").unwrap();
    let inputs = Inputs::database(&query, &database);
    let counts = |outfmt: &str| -> Vec<usize> {
        let whole = run_collect(&search, inputs, &[outfmt]).unwrap();
        whole.hsps.iter().map(|hsp| hsp.num_ident).collect()
    };
    let default = counts("6");
    assert!(default.contains(&5), "{default:?}");
    for outfmt in ["6 qseqid btop", "6 std btop", "6 qseqid slen", "0", "5"] {
        assert_eq!(counts(outfmt), default, "{outfmt}");
    }
    let own = counts("6 qseqid evalue");
    assert!(own.contains(&72) && !own.contains(&5), "{own:?}");
    assert_eq!(counts("11"), own);
}

/// The columns change no record of a batch, and no search is refused for them that is taken
/// without them: titles that a second report would read again (`tchar/tc_n`, row
/// `db.tchar.blastn.6t`), database sequences that share an id, whose identities the report counts
/// on the letters of the first (`kb12i/nv6`, row `db.kb12i.tblastn.nv6.ab.f6s`), and HSPs of the
/// length 0 (rows `db.x2g.bx.s1.subj.6i` and `.s1w.subj.6d`). In the last search the report with
/// `qcovs` fails, as NCBI's (row `db.x2g.bx.s1w.subj.7c`), and so does the batch.
#[test]
fn columns_change_no_batch() {
    let ungapped = [
        "-ungapped",
        "-window_size",
        "0",
        "-comp_based_stats",
        "0",
        "-seg",
        "no",
        "-word_size",
        "3",
        "-threshold",
        "3",
        "-evalue",
        "1e5",
    ];
    for (program, query, subject, options) in [
        (
            Program::Blastn,
            "db_search/tchar/tc_q1.fna",
            Err("db_search/tchar/tc_n"),
            &[][..],
        ),
        (
            Program::Tblastn,
            "db_search/kb12i/pq6_ab.faa",
            Err("db_search/kb12i/nv6"),
            &["-evalue", "1e-5"],
        ),
        (
            Program::Blastx,
            "fasta/outfmt0/x2g_s1_q.fna",
            Ok("fasta/outfmt0/x2g_s1_s.faa"),
            &ungapped,
        ),
        (
            Program::Blastx,
            "fasta/outfmt0/x2g_s1w_q.fna",
            Ok("fasta/outfmt0/x2g_s1o_s.faa"),
            &ungapped,
        ),
    ] {
        let query = engine_tests(query);
        let query = Path::new(&query);
        let (file, db) = (subject.map(engine_tests), subject.map_err(engine_tests));
        let subject = match (&file, &db) {
            (Ok(file), _) => Ok(Path::new(file)),
            (_, Err(db)) => Err(&**db),
            _ => unreachable!(),
        };
        let no_coverage = query.ends_with("x2g_s1w_q.fna");
        let every: Vec<&str> = REPORT_COLUMNS
            .split_whitespace()
            .filter(|name| !no_coverage || *name != "qcovs")
            .collect();
        check_columns(&every, program, query, subject, None, options);
        for names in [
            &["stitle"][..],
            &["sseqid"],
            &["frames"],
            &["qcovs", "qcovhsp"],
            &["stitle", "sallseqid", "btop"],
        ] {
            if no_coverage && names.contains(&"qcovs") {
                let search = validate(program, options).unwrap();
                let [query, subject] = [query, subject.unwrap()].map(|p| std::fs::read(p).unwrap());
                let (query, subject) = read_inputs(&search, &query, &subject).unwrap();
                let mut batches = run_batches(&search, Inputs::new(&query, &subject))
                    .unwrap()
                    .with_columns(Columns::parse(names).unwrap());
                let error = batches.next().unwrap().unwrap_err().to_string();
                assert!(error.contains("Row is empty"), "{error}");
                continue;
            }
            let (report, _) = check_columns(names, program, query, subject, None, options);
            assert!(!report.is_empty(), "{program}");
        }
    }
}

/// A search that is refused without columns is refused with them, with the same error: an
/// alignment file whose query NCBI cannot read as a protein (`-in_msa`, row
/// `db.ps.inmsa.f.fa.mol.other.7`), and a query whose Seq-id a database sequence has
/// (`-parse_deflines`, row `db.rf2.seen.tn.6i`).
#[test]
fn a_search_refused_without_columns_is_refused_with_them() {
    let msa = engine_tests("fixtures/msa/ps6b_fa_mol_other.aln");
    let query = std::fs::read(engine_tests("db_search/pdbchain/q_pdb1ab1.faa")).unwrap();
    let psiblast = validate(Program::Psiblast, &[]).unwrap();
    let tblastn = validate(Program::Tblastn, &["-parse_deflines"]).unwrap();
    let (queries, _) = read_inputs(&tblastn, &query, b"").unwrap();
    let (paja, pdb) = (
        engine_tests("db_search/paja"),
        engine_tests("db_search/pdbchain/pdbnthrow"),
    );
    for (search, inputs) in [
        (&psiblast, Inputs::msa_database(msa.as_ref(), &paja)),
        (&tblastn, Inputs::database(&queries, &pdb)),
    ] {
        let mut plain = run_batches(search, inputs).unwrap();
        let refused = plain.next().unwrap().unwrap_err();
        for names in [&["stitle"][..], &["qcovs"], &["btop"], &["sblastname"]] {
            let mut batches = run_batches(search, inputs)
                .unwrap()
                .with_columns(Columns::parse(names).unwrap());
            assert_eq!(batches.next().unwrap(), Err(refused.clone()), "{names:?}");
            assert!(batches.take_columns().is_none());
            assert_eq!(batches.failed_diagnostics(), plain.failed_diagnostics());
            assert!(batches.next().is_none());
        }
    }
}

/// Plan docs/losat_library_surface_plan.md 18.2 row 7: every column of `-outfmt 6` that the
/// records do not hold, for the five programs and psiblast with rounds and with a pattern, of
/// `-subject` records and of databases.
#[test]
fn columns_of_the_batches_are_the_command_lines() {
    for case in CASES {
        let (query, subject) = (fixture(case.query), fixture(case.subject));
        let (report, _) =
            check_report_columns(case.program, &query, Ok(&subject), None, case.options);
        // The case of a protein file that is read as a nucleotide query finds nothing.
        let finds_nothing = case.query == "outfmt0/sml_bx_tie_s.faa";
        assert_eq!(report.is_empty(), finds_nothing, "{}", case.query);
    }
    for case in DATABASE_CASES {
        let (query, db) = (engine_tests(case.query), engine_tests(case.db));
        let (report, _) =
            check_report_columns(case.program, query.as_ref(), Err(&db), None, case.options);
        assert!(!report.is_empty(), "{}", case.query);
    }
    let query = engine_tests("fasta/psiblast/tk.faa");
    let db = engine_tests("db_search/paja_taxid");
    let program = Program::Psiblast;
    let (report, _) =
        check_report_columns(program, query.as_ref(), Err(&db), None, &["-max_hsps", "1"]);
    assert!(!report.is_empty());
    // PHI-BLAST (the case of the rows `db.ak.ps.phi.ds55.long.*`).
    let query = engine_tests("db_search/aliaskeys/q_hba_long.faa");
    let db = engine_tests("db_search/taxfilter/tfp");
    let pattern = engine_tests("fixtures/phi/gkvg.pat");
    let pattern = Some(pattern.as_ref());
    let (report, _) = check_report_columns(program, query.as_ref(), Err(&db), pattern, &[]);
    assert!(!report.is_empty());
    // Queries with search messages, which the batches keep.
    let directory = TempPath::keep_on_failure(temp_path("columns_messages"));
    std::fs::create_dir_all(&directory).unwrap();
    let (query, subject) = (directory.join("q"), directory.join("s"));
    std::fs::write(
        &query,
        format!(">a\n{PROTEIN}\n>b\nXXXXXXXXXX\n>c\nO{PROTEIN}\n"),
    )
    .unwrap();
    std::fs::write(&subject, format!(">s\n{PROTEIN}\n")).unwrap();
    let options = ["-query_loc", "2-60"];
    for program in [Program::Blastp, Program::Psiblast] {
        if program == Program::Psiblast {
            // psiblast ends at a query without a valid letter.
            std::fs::write(&query, format!(">a\n{PROTEIN}\n>c\nO{PROTEIN}\n")).unwrap();
        }
        for options in [&[][..], &options] {
            let (report, _) = check_report_columns(program, &query, Ok(&subject), None, options);
            assert!(!report.is_empty());
        }
    }
}

/// A batch that fails gives the error, the diagnostics and the messages of a call without columns,
/// and no columns; the columns of the batch before stay takeable until then.
#[test]
fn a_batch_that_fails_has_no_columns() {
    let query = format!(">r0 a\n{PROTEIN}{}\n>bad\nACGTAC%%%%\n", "X".repeat(10_000));
    let search = validate(Program::Blastp, &[]).unwrap();
    let subject = format!(">s\n{PROTEIN}\n");
    let records = read_input_records(&search, query.as_bytes(), subject.as_bytes()).unwrap();
    let mut plain = run_batches(&search, records.inputs()).unwrap();
    let mut batches = run_batches(&search, records.inputs())
        .unwrap()
        .with_columns(Columns::parse(["stitle", "btop"]).unwrap());
    let first = batches.next().unwrap().unwrap();
    assert!(first == plain.next().unwrap().unwrap());
    let values = batches.take_columns().unwrap();
    assert_eq!((values.len(), first.hsps.len()), (1, 1));
    let failed = batches.next().unwrap().unwrap_err();
    assert_eq!(
        failed.to_string(),
        plain.next().unwrap().unwrap_err().to_string()
    );
    assert_eq!(batches.failed_diagnostics(), plain.failed_diagnostics());
    assert_eq!(
        batches.failed_query_messages(),
        plain.failed_query_messages()
    );
    assert!(batches.take_columns().is_none());
    assert!(batches.next().is_none());
}

/// The variable that makes [`columns_of_a_subject_whose_load_throws_in_a_child`] run.
const COLUMNS_THROW_CHILD: &str = "LOSAT_TEST_COLUMNS_THROW_CHILD";

/// Subjects of the second database whose load throws, after a loaded one (the cases of the rows
/// `db.pfo.*.tab.dflt.6`: each query a batch, whose formatter loads the subjects one by one). Such
/// a subject's row has the length 0 and the title of the subject before it. BLASTN, BLASTP, BLASTX
/// and TBLASTX write each hit with its own record and look none up by its id, so none of their loads
/// throws: the rows of all their hits have values.
#[test]
fn columns_of_a_subject_whose_load_throws() {
    run_in_child(
        "columns::columns_of_a_subject_whose_load_throws_in_a_child",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "1"),
            ("BATCH_SIZE", "1"),
            ("BLASTDB", &engine_tests("seqdb/taxdb/t5")),
            (COLUMNS_THROW_CHILD, "1"),
        ],
    );
}

/// The run of the test above in its child process; without [`COLUMNS_THROW_CHILD`] it does nothing.
#[test]
fn columns_of_a_subject_whose_load_throws_in_a_child() {
    if std::env::var_os(COLUMNS_THROW_CHILD).is_none() {
        return;
    }
    let nucleotide = ["multidb/na", "multidb/nnp"];
    let protein = ["multidb/pa", "ids/noacc_v5"];
    for (program, dbs, query) in [
        (Program::Blastn, nucleotide, "mix2_q.fna"),
        (Program::Blastp, protein, "mix2_qc.faa"),
        (Program::Blastx, protein, "mix2_qcx.fna"),
        (Program::Psiblast, protein, "mix2_qc.faa"),
        (Program::Tblastn, nucleotide, "mix2_qt.faa"),
        (Program::Tblastx, nucleotide, "mix2_q.fna"),
    ] {
        let db = dbs
            .map(|db| engine_tests(&format!("db_search/{db}")))
            .join(" ");
        let query = engine_tests(&format!("db_search/multidb/{query}"));
        let options = ["-evalue", "1e-10"];
        let (report, _) = check_report_columns(program, query.as_ref(), Err(&db), None, &options);
        let thrown = |row: &[u8]| {
            row.split(|&byte| byte == b'\t')
                .any(|value| value == b"0/0")
        };
        let rows: Vec<&[u8]> = report.split_inclusive(|&byte| byte == b'\n').collect();
        let count = rows.iter().copied().filter(|row| thrown(row)).count();
        // These load a hit by its place in the database, which no id leads astray (`AGENTS.md` rule 3).
        let own = matches!(
            program,
            Program::Blastn | Program::Blastp | Program::Blastx | Program::Tblastx
        );
        assert!(rows.len() > 1, "{program}");
        assert_eq!(count > 0, !own, "{program}: {count}");
        assert!(count < rows.len(), "{program}: {count}");
    }
    // The ids of a subject's second definition line throw, for `sall*` alone (row
    // `db.t7.b.gbs9.blastn.f6all`): with one of them the row's other columns fail too.
    let (program, options) = (Program::Blastn, ["-task", "blastn"]);
    let query = engine_tests("db_search/t7/nq.fna");
    let db = engine_tests("db_search/t7/ngbs9");
    let search = validate(program, &options).unwrap();
    let bytes = std::fs::read(&query).unwrap();
    let (queries, _) = read_inputs(&search, &bytes, b"").unwrap();
    let mut thrown = Vec::new();
    for names in [&["btop", "frames"][..], &["btop", "frames", "sallseqid"]] {
        let columns = Columns::parse(names).unwrap();
        let mut report = Vec::new();
        for (batch, values) in with_columns(&search, Inputs::database(&queries, &db), &columns) {
            assert_eq!(values.len(), batch.hsps.len());
            for at in 0..batch.hsps.len() {
                let row: Vec<&[u8]> = names
                    .iter()
                    .map(|name| match values.get(Column::from_name(name).unwrap()) {
                        Some(ColumnData::Text(text)) => text.get(at).unwrap(),
                        other => panic!("{name}: {other:?}"),
                    })
                    .collect();
                report.extend_from_slice(&row.join(&b'\t'));
                report.push(b'\n');
            }
        }
        let output = command_line()
            .args([program.name(), "-query", &query, "-db", &db])
            .args(options)
            .args(["-outfmt", &format!("6 std {}", names.join(" "))])
            .output()
            .expect("run the command line");
        let rows: Vec<u8> = output
            .stdout
            .split_inclusive(|&byte| byte == b'\n')
            .flat_map(|row| after_std(row).to_vec())
            .collect();
        assert!(!rows.is_empty());
        assert_eq!(
            String::from_utf8_lossy(&report),
            String::from_utf8_lossy(&rows),
            "{names:?}"
        );
        thrown.push(rows.windows(3).any(|text| text == b"0/0"));
    }
    assert_eq!(thrown, [false, true]);
}

/// A subject of which one definition line has no Seq-id (OID 1 of `ln`; row `db.il.ps.ln.qaq.rej.6`):
/// `sallacc` fails its batch as it fails the command line, after the batch before; every other
/// column has the command line's values.
#[test]
fn a_definition_line_without_a_seq_id_fails_sallacc_alone() {
    let query = engine_tests("db_search/idlist/lnq.faa");
    let db = engine_tests("db_search/idlist/ln");
    let options = ["-evalue", "1e-10"];
    let names: Vec<&str> = REPORT_COLUMNS
        .split_whitespace()
        .filter(|&name| name != "sallacc")
        .collect();
    for program in [Program::Blastp, Program::Psiblast] {
        let (report, _) = check_columns(&names, program, query.as_ref(), Err(&db), None, &options);
        assert!(!report.is_empty(), "{program}");
    }
    let program = Program::Psiblast;
    let search = validate(program, &options).unwrap();
    let bytes = std::fs::read(&query).unwrap();
    let (queries, _) = read_inputs(&search, &bytes, b"").unwrap();
    let inputs = Inputs::database(&queries, &db);
    let mut plain = run_batches(&search, inputs).unwrap();
    let mut batches = run_batches(&search, inputs)
        .unwrap()
        .with_columns(Columns::parse(["btop", "sallacc"]).unwrap());
    let first = batches.next().unwrap().unwrap();
    assert!(first == plain.next().unwrap().unwrap());
    let values = batches.take_columns().unwrap();
    assert!(!first.hsps.is_empty());
    assert_eq!(values.len(), first.hsps.len());
    let error = batches.next().unwrap().unwrap_err().to_string();
    assert!(plain.next().unwrap().is_ok());
    assert!(batches.take_columns().is_none());
    assert!(batches.next().is_none());
    let output = command_line()
        .args([program.name(), "-query", &query, "-db", &db])
        .args(options)
        .args(["-outfmt", "6 std btop sallacc"])
        .output()
        .expect("run the command line");
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        error.contains("has a definition line without a Seq-id"),
        "{error}"
    );
    assert!(stderr.contains(&error), "{error}\n{stderr}");
}

/// The files of `columns_of_unusual_titles_and_taxa` in `directory`: queries, subjects, and the
/// databases `plain` (ordinal ids) and `parsed` (parsed ids, records of several definition lines,
/// taxids with and without a name).
fn unusual_records(directory: &Path) {
    let path = |name: &str| directory.join(name);
    let other = PROTEIN.replace("QRQ", "QKQ");
    let mut records = Vec::new();
    for (title, letters) in [
        (&b"s;1 a title, with a comma"[..], PROTEIN),
        (b"", &other),
        (b"two  spaces ", PROTEIN),
    ] {
        records.extend_from_slice(b">");
        records.extend_from_slice(title);
        records.extend_from_slice(format!("\n{letters}\n").as_bytes());
    }
    let query = format!(">q;1 a query\n{PROTEIN}\n>q2\n{other}\n>q3 last\n{PROTEIN}\n");
    std::fs::write(path("q.faa"), query).unwrap();
    // The database has no byte outside ASCII: LOSAT refuses a search that reports such a title.
    let subjects = [&records[..], b">s\xe9 Latin-1\n", PROTEIN.as_bytes(), b"\n"].concat();
    std::fs::write(path("s.faa"), subjects).unwrap();
    let parsed = format!(
        ">a1 first title\u{1}a2 second title\u{1}a3\n{PROTEIN}\n>b1 a mouse\n{other}\n\
         >c1 no name\n{PROTEIN}K\n>d1 no taxid\n{PROTEIN}KK\n"
    );
    std::fs::write(path("p.faa"), &parsed).unwrap();
    std::fs::write(
        path("map"),
        "a1 9606\na2 10090\na3 999999\nb1 10090\nc1 999999\n",
    )
    .unwrap();
    let map = path("map");
    let parsing = ["-parse_seqids", "-taxid_map", map.to_str().unwrap()];
    for (name, input, options) in [
        ("plain", &records, &[][..]),
        ("parsed", &parsed.into_bytes(), &parsing[..]),
    ] {
        let out = path(name);
        let mut words = vec!["-dbtype", "prot", "-title", name];
        words.extend(["-out", out.to_str().unwrap()]);
        words.extend(options);
        let (mut log, mut warnings) = (Vec::new(), Vec::new());
        run_makeblastdb(&words, &mut &input[..], &mut log, &mut warnings)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
    }
}

/// The variable that makes [`columns_of_unusual_titles_and_taxa_in_a_child`] run: the directory of
/// its files.
const COLUMNS_CHILD: &str = "LOSAT_TEST_COLUMNS_CHILD";

/// An id with `;`, one that is not UTF-8, an empty title, records of several definition lines,
/// taxids with and without a name: without a taxonomy database, with
/// one, and with one whose super kingdoms hold tabs, one query per batch too. The variables are
/// set in a child process, as this one's other tests run at once.
#[test]
fn columns_of_unusual_titles_and_taxa() {
    if let Some((name, _)) = std::env::vars_os().find(|(name, _)| {
        let name = name.to_string_lossy();
        name.starts_with("NCBI") || matches!(&*name, "BATCH_SIZE" | "BLASTDB")
    }) {
        eprintln!("skipped: {} is set", name.to_string_lossy());
        return;
    }
    let directory = TempPath::keep_on_failure(temp_path("columns"));
    std::fs::create_dir_all(&directory).unwrap();
    unusual_records(&directory);
    let exe = std::env::current_exe().unwrap();
    for (taxdb, batch_size) in [
        (None, None),
        (Some("good"), None),
        (Some("tabs4"), Some("10")),
    ] {
        let mut child = command(exe.to_str().unwrap());
        if let Some(name) = taxdb {
            child.env("BLASTDB", engine_tests("seqdb/taxdb/") + name);
        }
        if let Some(size) = batch_size {
            child.env("BATCH_SIZE", size);
        }
        let child = child
            .env(COLUMNS_CHILD, directory.path())
            .args([
                "library_api::columns::columns_of_unusual_titles_and_taxa_in_a_child",
                "--exact",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .output()
            .unwrap();
        let stdout = String::from_utf8_lossy(&child.stdout);
        assert!(
            child.status.success() && stdout.contains("1 passed"),
            "{taxdb:?}\n{stdout}\n{}",
            String::from_utf8_lossy(&child.stderr)
        );
    }
}

/// The run of the test above in its child process; without [`COLUMNS_CHILD`] it does nothing.
#[test]
fn columns_of_unusual_titles_and_taxa_in_a_child() {
    let Some(directory) = std::env::var_os(COLUMNS_CHILD).map(PathBuf::from) else {
        return;
    };
    let [query, subject, plain, parsed] =
        ["q.faa", "s.faa", "plain", "parsed"].map(|name| directory.join(name));
    let shows = |report: &[u8], text: &[u8]| {
        assert!(
            report.windows(text.len()).any(|window| window == text),
            "{:?} is not in\n{}",
            String::from_utf8_lossy(text),
            String::from_utf8_lossy(report)
        );
    };
    let one_per_batch = std::env::var_os("BATCH_SIZE").is_some();
    for program in [Program::Blastp, Program::Psiblast] {
        let (report, count) = check_report_columns(program, &query, Ok(&subject), None, &[]);
        shows(&report, b"\tq;1\t0\tq;1\ts;1\t");
        shows(&report, b"\ts\xe9\t");
        assert_eq!(
            count,
            if one_per_batch || program == Program::Psiblast {
                3
            } else {
                1
            }
        );
        let plain = plain.to_str().unwrap();
        let (report, _) = check_report_columns(program, &query, Err(plain), None, &[]);
        shows(&report, b"a title, with a comma\t");
        let parsed = parsed.to_str().unwrap();
        // One super kingdom with a tab has its text; two in a row have no one reading.
        let tabs = std::env::var_os("BLASTDB")
            .is_some_and(|path| path.to_string_lossy().ends_with("tabs4"));
        let names: Vec<&str> = REPORT_COLUMNS
            .split_whitespace()
            .filter(|&name| !tabs || name != "sskingdoms")
            .collect();
        if tabs {
            let search = validate(program, &[]).unwrap();
            let bytes = std::fs::read(&query).unwrap();
            let (queries, _) = read_inputs(&search, &bytes, b"").unwrap();
            let mut batches = run_batches(&search, Inputs::database(&queries, parsed))
                .unwrap()
                .with_columns(Columns::parse(["sskingdom", "sskingdoms"]).unwrap());
            let error = batches.next().unwrap().unwrap_err().to_string();
            assert!(error.contains("without one reading"), "{error}");
            assert!(batches.take_columns().is_none() && batches.next().is_none());
        }
        for options in [&[][..], &["-parse_deflines", "-query_loc", "5-60"]] {
            let subject = Err(parsed);
            let (report, _) = check_columns(&names, program, &query, subject, None, options);
            shows(&report, b"first title<>second title<>");
            shows(&report, b"\t9606;10090;999999\t");
            if std::env::var_os("BLASTDB").is_some() {
                shows(&report, b"Homo sapiens;Mus musculus;N/A");
            }
            if tabs {
                shows(&report, b"Eukaryota\textra");
            }
        }
    }
}

/// The batches of a session take columns as those of `run_batches` do, in each of its calls.
#[test]
fn the_batches_of_a_session_have_the_same_columns() {
    let columns = Columns::parse(REPORT_COLUMNS.split_whitespace()).unwrap();
    for case in DATABASE_CASES {
        let context = format!("{} {}", case.program, case.db);
        let db = engine_tests(case.db);
        let search = validate(case.program, case.options).unwrap();
        let query = std::fs::read(engine_tests(case.query)).unwrap();
        let (queries, _) = read_inputs(&search, &query, b"").unwrap();
        let alone = with_columns(&search, Inputs::database(&queries, &db), &columns);
        let mut session = losat::api::open_session(&search, &db, &mut Vec::new()).unwrap();
        for call in 0..2 {
            let mut batches = session
                .batches(losat::api::Queries::new(&queries))
                .unwrap()
                .with_columns(columns.clone());
            for (batch, values) in &alone {
                let own = batches.next().unwrap().unwrap();
                assert!(own.hsps == batch.hsps, "{context}: call {call}");
                assert_eq!(batches.take_columns().as_ref(), Some(values), "{context}");
            }
            assert!(batches.next().is_none(), "{context}: call {call}");
        }
    }
}
