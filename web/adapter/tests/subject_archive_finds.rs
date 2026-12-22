//! LOSAT Web's run of `-outfmt 11` with `-subject` and `-parse_deflines` where a subject record is
//! found as a query (line RG-XT item X7-2h, lead answers L11 and L16): the run writes outfmt 0, 6
//! and 7 besides the argv's archive (`run::outputs`), and each of the four is what its run alone
//! writes or refuses (`query_bioseq::per_format`), in one query batch and in two. Before, one check
//! of the run's formats together refused the run where the pairwise report refuses the find.
//!
//! The finds are those that the archive writes: TBLASTX's by the query's own id and by a weak
//! match, and BLASTX's and TBLASTN's by an id that NCBI's Seq-align mapper does not take for the
//! query's (PD-LOSAT-NCBI-DEFECTS): the rows `db.x76.*.f11` of `LOSAT/tests/db_search_manifest`,
//! whose archive is NCBI BLAST+ 2.17.0's bytes in LOSAT's words. A find that the mapper takes ends
//! the run with the error of its command line. Each format is also as alone over `-subject`
//! records of one weak id family, which the archive lists and the reader of each other format
//! alone refuses: the run's 0, 6 and 7 fail alone (line RG-XT item X7-2h K7).
//!
//! The browser gives the engine no environment, so its runs batch at NCBI's default sizes: this
//! test process of its own sets `BATCH_SIZE` before each run, one run at a time, as the rows set
//! it (as `strategy_batches.rs` does). Its working directory is `LOSAT/`, where the rows' names are.

use losat::api::{read_input_records, run_collect, validate};
use losat_web_adapter::{emit, run, store};
use std::collections::BTreeMap;

/// The argv of a run without its `-outfmt`, its inputs' bytes and its `BATCH_SIZE`.
struct Search {
    program: String,
    query: (String, Vec<u8>),
    subject: (String, Vec<u8>),
    options: Vec<String>,
    batch_size: Option<String>,
}

/// The search of the row `name` of `db_search_manifest`'s file of the program's x76 rows.
fn row(name: &str) -> Search {
    let program = name.split('.').nth(2).unwrap();
    row_of(&format!("{program}.x76.tsv"), name)
}

/// The search of the row `name` of the file `table` of `db_search_manifest` (its columns: the id,
/// the program, the kind, the subject, the query, the arguments after their environment).
fn row_of(table: &str, name: &str) -> Search {
    let manifest = std::fs::read_to_string(format!("tests/db_search_manifest/{table}")).unwrap();
    let cells: Vec<&str> = manifest
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .find(|cells| cells[0] == name)
        .unwrap_or_else(|| panic!("no row {name}"));
    let file = |path: &str| (path.to_string(), std::fs::read(path).unwrap());
    let (environment, options): (Vec<&str>, Vec<&str>) = cells[5]
        .split(' ')
        .partition(|word| word.starts_with("BATCH_SIZE="));
    Search {
        program: cells[1].to_string(),
        query: file(cells[4]),
        subject: file(cells[3].strip_prefix("subject:").unwrap()),
        options: options.iter().map(|word| word.to_string()).collect(),
        batch_size: environment
            .first()
            .map(|word| word.trim_start_matches("BATCH_SIZE=").to_string()),
    }
}

impl Search {
    /// The search with a second query record of the first one's letters and another id, in a query
    /// batch of its own.
    fn in_two_batches(mut self) -> Self {
        let query = &mut self.query.1;
        let letters = query[query.iter().position(|&byte| byte == b'\n').unwrap()..].to_vec();
        query.extend_from_slice(b">lcl|qa second query");
        query.extend_from_slice(&letters);
        self.batch_size = Some("1".to_string());
        self
    }

    /// The library's run of `outfmt` alone, which is the command line's (`library_api.rs`).
    fn alone(&self, outfmt: &str) -> Result<Vec<u8>, String> {
        let options: Vec<&str> = self.options.iter().map(String::as_str).collect();
        let search = validate(self.program.parse().unwrap(), &options).unwrap();
        let records = read_input_records(&search, &self.query.1, &self.subject.1).unwrap();
        let inputs = records.inputs().named(&self.query.0, &self.subject.0);
        run_collect(&search, inputs, &[outfmt])
            .map(|mut outcome| outcome.reports.remove(0).bytes)
            .map_err(|error| error.to_string())
    }

    /// LOSAT Web's run of `-outfmt 11`: its result and the bytes of each stream, joined.
    fn web(&self) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
        let mut words = vec![self.program.as_str(), "-query", &self.query.0];
        words.extend(["-subject", &self.subject.0]);
        words.extend(self.options.iter().map(String::as_str));
        words.extend(["-outfmt", "11"]);
        let (query, subject, _) =
            store::register_inputs(&words, &self.query.1, &self.subject.1).unwrap();
        emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
        let result = store::with_inputs(
            run::Program::parse(words[0]).unwrap(),
            query,
            subject,
            &words,
            run::data_loaders(&words).ok(),
            |queries, end, subjects, ids| run::run_with_ids(&words, queries, end, subjects, ids),
        );
        store::release(query).unwrap();
        store::release(subject).unwrap();
        let mut streams: BTreeMap<u32, Vec<u8>> = BTreeMap::new();
        emit::EMITTED.with(|emitted| {
            for (stream, bytes) in emitted.borrow().iter() {
                streams.entry(*stream).or_default().extend_from_slice(bytes);
            }
        });
        (result.unwrap(), streams)
    }
}

/// The streams that a run's signals discard (stream 9: the stream, then the place of its error).
fn discarded(streams: &BTreeMap<u32, Vec<u8>>) -> Vec<u32> {
    streams
        .get(&emit::STREAM_DISCARD)
        .map_or(&[][..], Vec::as_slice)
        .chunks(8)
        .map(|signal| u32::from_le_bytes(signal[..4].try_into().unwrap()))
        .collect()
}

/// Checks the Web's run of `search` against the run of each format alone: those of `written` write
/// and the others refuse. Returns the archive, if it is written.
fn assert_each_format_is_as_alone(
    context: &str,
    search: &Search,
    written: &[&str],
) -> Option<Vec<u8>> {
    match &search.batch_size {
        Some(size) => std::env::set_var("BATCH_SIZE", size),
        None => std::env::remove_var("BATCH_SIZE"),
    }
    let formats = [("11", emit::STREAM_CUSTOM), ("0", 0), ("6", 6), ("7", 7)]
        .map(|(outfmt, stream)| (outfmt, stream, search.alone(outfmt)));
    let (result, streams) = search.web();
    std::env::remove_var("BATCH_SIZE");
    for (outfmt, _, alone) in &formats {
        assert_eq!(
            alone.is_ok(),
            written.contains(outfmt),
            "{context}: -outfmt {outfmt} alone: {:?}",
            alone.as_ref().err()
        );
    }
    // The argv's own format refuses: the run's error is the command line's.
    if let Err(error) = &formats[0].2 {
        assert_eq!(result.as_ref(), Err(error), "{context}: the run");
        return None;
    }
    assert_eq!(result, Ok(()), "{context}: the run");
    let bytes = |stream: &u32| streams.get(stream).map(Vec::as_slice).unwrap_or_default();
    let messages = String::from_utf8_lossy(bytes(&emit::STREAM_DIAGNOSTICS)).into_owned();
    let mut refused = Vec::new();
    for (outfmt, stream, alone) in &formats {
        match alone {
            Ok(alone) => assert!(
                bytes(stream) == alone.as_slice(),
                "{context}: -outfmt {outfmt}\n--- web\n{}\n--- alone\n{}",
                String::from_utf8_lossy(bytes(stream)),
                String::from_utf8_lossy(alone)
            ),
            Err(error) => {
                refused.push(*stream);
                assert!(bytes(stream).is_empty(), "{context}: stream {stream}");
                assert!(
                    messages.contains(error.trim()),
                    "{context}: {error}\n{messages}"
                );
            }
        }
    }
    let mut signalled = discarded(&streams);
    signalled.sort_unstable();
    assert_eq!(signalled, refused, "{context}: the streams that fail alone");
    formats.into_iter().next().unwrap().2.ok()
}

#[test]
fn the_archive_and_the_three_reports_are_each_as_alone() {
    std::env::set_current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/../../LOSAT")).unwrap();
    let all = &["11", "0", "6", "7"][..];
    let tables = &["11", "6", "7"][..];
    let archive = &["11"][..];
    for (name, written) in [
        // TBLASTX: the pairwise report refuses the find, the tables write it.
        ("db.x76.tblastx.own_lcl.p2.f11", tables),
        ("db.x76.tblastx.weak_pir.p2.f11", tables),
        ("db.x76.tblastx.weak_name.p2.f11", tables),
        ("db.x76.tblastx.weak_alone.p1.f11", tables),
        // BLASTX and TBLASTN: NCBI's tables fail for the found query, of the other molecule type.
        ("db.x76.blastx.weak_pir.p1.f11", archive),
        ("db.x76.blastx.weak_pir.p2.f11", archive),
        ("db.x76.blastx.own_nonbest.p1.f11", archive),
        ("db.x76.blastx.batch_first.f11", archive),
        ("db.x76.tblastn.weak_pir.p1.f11", archive),
        ("db.x76.tblastn.weak_pir.p2.f11", archive),
        ("db.x76.tblastn.own_nonbest.p1.f11", archive),
        ("db.x76.tblastn.batch_first.f11", archive),
        // BLASTN writes it in every format.
        ("db.x76.blastn.own_lcl.p1.f11", all),
        ("db.x76.blastn.batch_first.f11", all),
        // A find by the query's Seq-align id, which NCBI's mapper takes for one sequence.
        ("db.x76.blastx.own_lcl.p1.f11.reject", &[]),
        ("db.x76.tblastn.own_lcl.p1.f11.reject", &[]),
        // A find of the second batch, which LOSAT refuses in every format.
        ("db.x76.tblastn.batch_later.f6.reject", &[]),
        ("db.x76.blastn.batch_later.f6.reject", &[]),
    ] {
        let search = row(name);
        let archive = assert_each_format_is_as_alone(name, &search, written);
        if !name.ends_with(".reject") {
            let ncbi = std::fs::read(format!("tests/fixtures/db_search/{name}.out")).unwrap();
            assert!(
                archive.as_deref() == Some(&*losat::web_adapter::losat_output_bytes(&ncbi)),
                "{name}: NCBI's archive"
            );
        }
        if search.batch_size.is_none() {
            let context = format!("{name}, two batches");
            assert_each_format_is_as_alone(&context, &search.in_two_batches(), written);
        }
    }
    // The run of `run::tests::parse_deflines_errors_are_the_clis` whose query s1 finds the subject
    // record s1 of other letters, with the archive (WUX-3's set of formats): no hit.
    let search = Search {
        program: "blastn".to_string(),
        query: ("q".to_string(), b">s1 x\nACGT\n>?10\nACGT\n".to_vec()),
        subject: (
            "s".to_string(),
            b">s1 x\nACGTACGTACGTAAACCCGGGTTTACGTACGTACGTAAACCCGGGTTT\n".to_vec(),
        ),
        options: vec!["-parse_deflines".to_string()],
        batch_size: None,
    };
    assert_each_format_is_as_alone("blastn s1", &search, all);
    // `-subject` records of one weak id family (an accession with and without a version, a name
    // with and without an accession), which the archive lists in NCBI's order (the rows of line
    // DBID item s7wk-a11 and of line RG-XT item X7-6c, NCBI's archives): the reader of each other
    // format alone refuses the second as it reads it (`check_subject_id_families`), so the run's
    // 0, 6 and 7 fail alone. Before, the run wrote them (line RG-XT item X7-2h K7, 30 rows).
    for (table, name) in [
        ("blastn.x7.tsv", "db.x7.s7.bn.v4.f11"),
        ("blastn.x7.tsv", "db.x7.s7.bn.nv.f11"),
        ("blastp.x7.tsv", "db.x7.s7.bp.v3.f11"),
        ("blastp.x7.tsv", "db.x7.s7.bp.v4.f11"),
        ("blastp.x7.tsv", "db.x7.s7.bp.nv.f11"),
        ("blastp.x7.tsv", "db.x7.s7.bp.nr.f11"),
        ("blastx.x7.tsv", "db.x7.s7.bx.nv.f11"),
        ("blastp.x76.tsv", "db.x76.blastp.dup_a.f11"),
        ("blastp.x76.tsv", "db.x76.blastp.dup_b.f11"),
        ("blastp.x76.tsv", "db.x76.blastp.dup_c.f11"),
    ] {
        let written = assert_each_format_is_as_alone(name, &row_of(table, name), archive);
        let ncbi = std::fs::read(format!("tests/fixtures/db_search/{name}.out")).unwrap();
        assert!(
            written.as_deref() == Some(&*losat::web_adapter::losat_output_bytes(&ncbi)),
            "{name}: NCBI's archive"
        );
    }
    let k7 = || row_of("blastn.x7.tsv", "db.x7.s7.bn.v4.f11");
    // Two searches (format 0's hit list apart: `-num_descriptions 1 -num_alignments 1`): the search
    // of format 0, refused before it, is not run, and its stream fails alone as in one search.
    let mut split = k7();
    split
        .options
        .extend(["-num_descriptions", "1", "-num_alignments", "1"].map(String::from));
    assert_each_format_is_as_alone("db.x7.s7.bn.v4.f11, two searches", &split, archive);
    formats_refused_before_the_call_read_no_registry(k7());
}

/// `-html` with `search` (the K7 run of `db.x7.s7.bn.v4.f11`), in a working directory of its own
/// whose `./.ncbirc` sets an entry twice, which each read of it by an `-html` report posts (review
/// RV_U5 1): the formats that failed alone before the call are not in it
/// (`ReportOutputs::run_unrefused`), so no report of format 0 reads the file, as its run alone,
/// which refuses the subjects first, reads none; nor does the archive's (no `-html` report). The
/// same run of the first subject record alone writes format 0 and posts it (the control). The
/// working directory is `LOSAT/` again after it.
fn formats_refused_before_the_call_read_no_registry(mut search: Search) {
    let losat = std::env::current_dir().unwrap();
    let directory = std::env::temp_dir().join(format!("losat-u5-html-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    std::fs::write(
        directory.join(".ncbirc"),
        b"[BLASTFMTUTIL]\nPROTOCOL=https:\nPROTOCOL=https:\n",
    )
    .unwrap();
    search.options.push("-html".to_string());
    let subject = &search.subject.1;
    let second = 1 + subject[1..].iter().position(|&byte| byte == b'>').unwrap();
    let control = Search {
        subject: (search.subject.0.clone(), subject[..second].to_vec()),
        program: search.program.clone(),
        query: search.query.clone(),
        options: search.options.clone(),
        batch_size: None,
    };
    std::env::remove_var("FMTCFG");
    std::env::remove_var("NCBI");
    std::env::set_current_dir(&directory).unwrap();
    let post = "Found multiple [BLASTFMTUTIL] PROTOCOL settings";
    let messages = |search: &Search| {
        let (result, streams) = search.web();
        assert_eq!(result, Ok(()), "-html");
        let bytes = streams.get(&emit::STREAM_DIAGNOSTICS).cloned();
        String::from_utf8_lossy(&bytes.unwrap_or_default()).into_owned()
    };
    let written = messages(&control);
    assert!(written.contains(post), "the control:\n{written}");
    let refused = messages(&search);
    assert!(!refused.contains(post), "-html:\n{refused}");
    assert_each_format_is_as_alone("db.x7.s7.bn.v4.f11 -html", &search, &["11"]);
    std::env::set_current_dir(losat).unwrap();
    std::fs::remove_dir_all(&directory).unwrap();
}
