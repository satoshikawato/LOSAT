use super::super::{read_all, FastaInputSource, ReaderConfig};
use super::*;
use crate::seqid::id_scope::IdScope;

fn read(fasta: &[u8], protein: bool) -> Result<Vec<super::super::FastaRecord>, String> {
    let config = ReaderConfig::query("BLASTN", protein, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    read_all(&mut source, &mut |_| Ok(())).map_err(|error| format!("{error:#}"))
}

fn ids_of(record: &super::super::FastaRecord) -> &BelievedIds {
    record.believed().expect("-parse_deflines keeps the ids")
}

// NCBI BLAST+ 2.17.0 -parse_deflines (probe `DI7/ws/pd_probe.sh`, `pdo/*`): `Query=`, `qseqid`,
// `qacc`, `qaccver` and `qgi` of each defline.
#[test]
fn the_ids_of_a_defline_follow_the_ncbi_oracle() {
    for (defline, line, qseqid, qacc, qaccver, gi) in [
        (
            &b"gi|42|ref|NP_0042.1| t"[..],
            &b"NP_0042.1 t"[..],
            &b"gi|42|ref|NP_0042.1|"[..],
            &b"NP_0042"[..],
            &b"NP_0042.1"[..],
            42,
        ),
        (
            b"ref|NP_0043.1| t",
            b"NP_0043.1 t",
            b"ref|NP_0043.1|",
            b"NP_0043",
            b"NP_0043.1",
            0,
        ),
        (b"lcl|q3 t", b"q3 t", b"q3", b"q3", b"q3", 0),
        (
            b"qplain4 t",
            b"qplain4 t",
            b"qplain4",
            b"qplain4",
            b"qplain4",
            0,
        ),
        (
            b"gnl|qdb|q5 t",
            b"qdb:q5 t",
            b"gnl|qdb|q5",
            b"qdb:q5",
            b"qdb:q5",
            0,
        ),
        (b"gi|0 t", b"gi|0 t", b"gi|0", b"0", b"0", 0),
        (
            b"prf||123456A t",
            b"prf||123456A t",
            b"prf||123456A",
            b"123456A",
            b"123456A",
            0,
        ),
        (
            b"pdb|1ABC|A t",
            b"1ABC_A t",
            b"pdb|1ABC|A",
            b"1ABC_A",
            b"1ABC_A",
            0,
        ),
        (b"q1", b"q1", b"q1", b"q1", b"q1", 0),
        (b"a,b t", b"a_b t", b"a_b", b"a_b", b"a_b", 0),
    ] {
        let fasta = [b">", defline, b"\nACGTACGT\n"].concat();
        let records = read(&fasta, false).unwrap();
        let ids = ids_of(&records[0]);
        let text = String::from_utf8_lossy(defline).into_owned();
        assert_eq!(&*records[0].query_line(), line, "{text}");
        assert_eq!(ids.tabular[0], qseqid, "{text}");
        assert_eq!(ids.tabular[1], qacc, "{text}");
        assert_eq!(ids.tabular[2], qaccver, "{text}");
        assert_eq!(ids.gi, gi, "{text}");
    }
}

// NCBI BLAST+ 2.17.0 (probe `edge3`, `blastn.gen.*`): the generated ids count the records
// without ids, not the records.
#[test]
fn generated_ids_count_the_records_without_ids() {
    let records = read(b">has1 a\nACGT\n>\nACGT\n>has3 b\nACGT\n>\nACGT\n", false).unwrap();
    let lines: Vec<_> = records
        .iter()
        .map(|record| record.query_line().into_owned())
        .collect();
    assert_eq!(lines, [&b"has1 a"[..], b"Query_1", b"has3 b", b"Query_2"]);
}

// NCBI BLAST+ 2.17.0 (probe `edge2`, `range.*`): a range replaces the ids by a generated one.
#[test]
fn a_range_gives_a_generated_id_and_keeps_the_title() {
    let records = read(b">rq:10-40 t\nACGT\n", false).unwrap();
    assert_eq!(&*records[0].query_line(), b"Query_1 t");
    assert_eq!(records[0].title, b"t");
}

// NCBI BLAST+ 2.17.0 (`blastn -query <file> -subject <file> -outfmt 11`, with and without
// `-parse_deflines`, probe U11I of line RG-XT 2026-12-24, rows `db.pd.blastn.range.tab.*`): the
// Bioseq of a record holds the Seq-hist alignment where the reader read its first word as Seq-ids
// with a range, and only there. A first word that a tab, `\v` or `\f` ends, with a title that
// repeats it, gives the same title to both readers (`rq:10-40`), so the reader marks the record as
// it reads it (`BelievedIds::hist`; review RVU11C F3: the archive's writer told the two apart by
// the line and the title, and wrote the alignment without the option too). A reader that keeps no
// defline marks nothing.
#[test]
fn the_reader_marks_a_record_read_from_a_first_word_with_a_range() {
    use crate::api::input::RecordFiles;
    for (defline, read_with_ids, read_without) in [
        (&b">rq:10-40 t"[..], &b"t"[..], &b"rq:10-40 t"[..]),
        (b">rq:10-40\trq:10-40", b"rq:10-40", b"rq:10-40"),
        (b">rv:c30-5\x0brv:c30-5", b"rv:c30-5", b"rv:c30-5"),
        (b">rf:5-30\x0crf:5-30", b"rf:5-30", b"rf:5-30"),
        (b">rt:3-20\tother words", b"other words", b"rt:3-20"),
        (b">rq t", b"t", b"rq t"),
    ] {
        let fasta = [defline, &b"\nACGT\n"[..]].concat();
        for parse_deflines in [true, false] {
            for keep in [true, false] {
                let mut config =
                    ReaderConfig::query("BLASTN", false, false).with_parse_deflines(parse_deflines);
                if keep {
                    config = config.with_record_files(RecordFiles::new(true, false));
                }
                let mut source = FastaInputSource::from_bytes(&fasta[..], config);
                let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
                let case = (String::from_utf8_lossy(defline), parse_deflines, keep);
                let title = if parse_deflines {
                    read_with_ids
                } else {
                    read_without
                };
                assert_eq!(records[0].title, title, "{case:?}");
                let ranged = defline.contains(&b'-');
                assert_eq!(
                    records[0].archive_hist(),
                    ranged && parse_deflines && keep,
                    "{case:?}"
                );
                if keep {
                    assert_eq!(records[0].archive_defline(), Some(defline), "{case:?}");
                }
            }
        }
    }
}

// NCBI BLAST+ 2.17.0 (`blastn -parse_deflines -outfmt 11`, line RG-XT unit U11, probe
// `lead111/U11/probe/edge.asn`): the second row of the Seq-hist alignment is the best of the
// defline's ids (`gi 5` of `gi|5|ref|NM_000002.1`), and its start and end are `ParseRange`'s, 0-based
// in 32 bits (`z:0-5` starts at 2^32 - 1; `c` puts the start above the end).
#[test]
fn the_range_hist_is_the_best_defline_id_and_the_parsed_range() {
    use crate::seqid::model::{ObjectId, TextseqId};
    let local = |name: &[u8]| ParsedSeqId::Local(ObjectId::Str(name.to_vec()));
    let hist = |defline: &[u8]| range_hist(defline, false);
    assert_eq!(
        hist(b">rq:10-40 t"),
        Some(RangeHist {
            old_id: local(b"rq"),
            start: 9,
            end: 39
        })
    );
    assert_eq!(
        hist(b">neg:c40-10 n"),
        Some(RangeHist {
            old_id: local(b"neg"),
            start: 39,
            end: 9
        })
    );
    assert_eq!(
        hist(b">gi|5|ref|NM_000002.1:10-40 g").map(|range| range.old_id),
        Some(ParsedSeqId::Gi(5))
    );
    let other = hist(b">ref|NM_000001.1:10-40 r").map(|range| range.old_id);
    assert!(
        matches!(&other, Some(ParsedSeqId::Other(TextseqId { accession: Some(accession), version: Some(1), .. })) if accession.as_slice() == b"NM_000001"),
        "{other:?}"
    );
    assert_eq!(
        hist(b">z:0-5 z"),
        Some(RangeHist {
            old_id: local(b"z"),
            start: u32::MAX,
            end: 4
        })
    );
    assert_eq!(
        hist(b">h:1-99999999999 h").map(|range| (range.start, range.end)),
        Some((0, 1_215_752_190))
    );
    assert_eq!(hist(b">rq t"), None);
    assert_eq!(hist(b">rq:40-10 t"), None);
    assert_eq!(hist(b">"), None);
    // Without a title, and a first word that spaces or a tab end: the line gives the alignment
    // whatever the title; whether a Bioseq holds it is the reader's mark (`BelievedIds::hist`).
    assert_eq!(hist(b">rq:10-40").map(|range| range.start), Some(9));
    assert_eq!(hist(b">rq:10-40  t u ").map(|range| range.end), Some(39));
    assert_eq!(
        hist(b">rq:10-40\trq:10-40").map(|range| (range.start, range.end)),
        Some((9, 39))
    );
}

// Line RG-XT unit U11: the reader of a run that writes the archive (or a search strategy) reads a
// record whose first word has a range, as NCBI BLAST+ 2.17.0 does (its archive holds the record's
// Seq-hist alignment), where it refused it before.
#[test]
fn the_archive_s_reader_reads_a_record_with_a_range() {
    use crate::api::input::RecordFiles;
    for files in [RecordFiles::new(true, false), RecordFiles::new(false, true)] {
        for role in ["query", "subject"] {
            let config = match role {
                "query" => ReaderConfig::query("BLASTN", false, false),
                _ => ReaderConfig::subject("BLASTN", false, false),
            }
            .with_parse_deflines(true)
            .with_record_files(files);
            let mut source = FastaInputSource::from_bytes(&b">rq:10-40 t\nACGT\n"[..], config);
            let records = read_all(&mut source, &mut |_| Ok(()))
                .unwrap_or_else(|error| panic!("{role} {files:?}: {error:#}"));
            assert_eq!(records[0].archive_defline(), Some(&b">rq:10-40 t"[..]));
            assert!(records[0].archive_hist(), "{role} {files:?}");
        }
    }
}

/// The scope of the query records `fasta` of `program` (`QueryScopes`), read as one batch.
fn one_scope(fasta: &[u8], program: &'static str) -> Result<(), String> {
    let config = ReaderConfig::query(program, false, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    let records = read_all(&mut source, &mut |_| Ok(())).map_err(|e| e.to_string())?;
    crate::blastinput::query_batch::QueryScopes::new(
        crate::blastinput::query_batch::QueryScopeSpan::Batch,
        program,
    )
    .add_batch(&records, &vec![false; records.len()], 0)
    .map_err(|error| error.to_string())
}

// Two queries of one scope (series Q of line RG, Q1c): the reader reads them, the batch that
// holds both refuses them where NCBI's search does not go on past the second (PSIBLAST, whose
// second reads past its earlier record's letters, `follows_repeats`), two batches do not (NCBI
// empties its scope after a batch) but with `-subject` and outfmt 5 (`QueryScopeSpan::Run`).
// Where NCBI's search goes on (BLASTP, the second read within the earlier record's letters), the
// batch is searched (`RepeatQuery`, line RG-KB item 7d). The subject reader refuses two records
// of one id; one name with and without an accession is a weak family, which it reads
// (`subjects_of_a_weak_family_are_left_to_the_report`).
#[test]
fn two_records_with_one_id_are_refused_in_one_scope() {
    one_scope(b">dup1 a\nACGT\n>dup1 b\nACGT\n", "BLASTP").unwrap();
    for (fasta, weak) in [
        (&b">dup1 a\nACGT\n>dup1 b\nACGTACGT\n"[..], false),
        (b">abc a\nACGT\n>ABC b\nACGTACGT\n", false),
        (
            b">gb|AB000001.1| a\nACGT\n>emb|AB000001.1| b\nACGTACGT\n",
            false,
        ),
        (
            b">gi|5|ref|NM_000001.1| a\nACGT\n>gi|5 b\nACGTACGT\n",
            false,
        ),
        (
            b">gb|AAA00007.1|NAMEA a\nACGT\n>gb||NAMEA b\nACGTACGT\n",
            true,
        ),
        (
            b">gb||NAMEA a\nACGT\n>gb|AAA00007.1|NAMEA b\nACGTACGT\n",
            true,
        ),
    ] {
        let records = read(fasta, false).unwrap();
        let error = one_scope(fasta, "PSIBLAST").unwrap_err();
        assert!(error.contains("two query records"), "{error}");
        use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
        let mut batches = QueryScopes::new(QueryScopeSpan::Batch, "PSIBLAST");
        batches.add_batch(&records[..1], &[false], 0).unwrap();
        batches.add_batch(&records[1..], &[false], 1).unwrap();
        let mut run = QueryScopes::new(QueryScopeSpan::Run, "PSIBLAST");
        run.add_batch(&records[..1], &[false], 0).unwrap();
        let error = run
            .add_batch(&records[1..], &[false], 1)
            .unwrap_err()
            .to_string();
        assert!(error.contains("two query records"), "{error}");
        let config = ReaderConfig::subject("BLASTN", false, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        match read_all(&mut source, &mut |_| Ok(())) {
            Ok(records) => assert!(weak && records.len() == 2, "{fasta:?}"),
            Err(error) => assert!(!weak && error.to_string().contains("two subject records")),
        }
    }
}

// NCBI BLAST+ 2.17.0 (probes of the review): NCBI's scope finds these as two sequences.
#[test]
fn a_version_or_a_chain_tells_two_ids_apart() {
    for fasta in [
        &b">NM_000001.1 a\nACGT\n>NM_000001.2 b\nACGT\n"[..],
        b">pdb|1ABC|A a\nACGT\n>pdb|1ABC|B b\nACGT\n",
        b">gb|AAA00007.1|NAMEA a\nACGT\n>gb|AAA00008.1|NAMEA b\nACGT\n",
        b">sp|P12345.2|NAME_X a\nACGT\n>sp|Q99999.1|NAME_X b\nACGT\n",
    ] {
        one_scope(fasta, "BLASTN").unwrap();
    }
}

// NCBI BLAST+ 2.17.0 (`db.pd.*.ver`): the same letters and reports, but BLASTN warns.
#[test]
fn an_accession_with_and_without_a_version_is_refused_by_blastn_only() {
    let fasta = b">NM_000005 a\nACGT\n>NM_000005.1 b\nACGT\n";
    let error = one_scope(fasta, "BLASTN").unwrap_err();
    assert!(error.contains("with and without a version"), "{error}");
    one_scope(fasta, "TBLASTX").unwrap();
}

// Line DBID items s7wk-a11 (NCBI BLAST+ 2.17.0's archives: rows db.x7.s7.bp.v3.f11, .bp.v4.f11,
// .bn.v4.f11, .bp.nv.f11, .bp.nr.f11) and s7v (its tables: rows db.x7.s7.v.*, such as
// db.x7.s7.v.bp.sn3.f7 and .tn.sn3.f6): two subjects of one accession with and without a
// version, or of one name with and without an accession (either order), are read, BLASTN's too:
// every report shows each as NCBI's scope reads it, or refuses the pair (`SubjectPairs`).
#[test]
fn subjects_of_a_weak_family_are_left_to_the_report() {
    for fasta in [
        &b">gb|LOCUSV.1| a\nACGT\n>gb|LOCUSV| b\nACGT\n"[..],
        b">gb|AAA00001| a\nACGT\n>gb|AAA00001.1| b\nACGT\n",
        b">gb|AB000001.1|LOCN a\nACGT\n>gb||LOCN b\nACGT\n",
        b">gb||LOCN a\nACGT\n>gb|AB000001.1|LOCN b\nACGT\n",
    ] {
        for program in ["BLASTP", "BLASTN"] {
            let config = ReaderConfig::subject(program, program == "BLASTP", false)
                .with_parse_deflines(true);
            let mut source = FastaInputSource::from_bytes(fasta, config);
            assert_eq!(read_all(&mut source, &mut |_| Ok(())).unwrap().len(), 2);
            // Noted in the search's scope for its resolution.
            let scope = std::sync::Arc::new(IdScope::default());
            read_in(&scope, "subject", program, program == "BLASTP", fasta).unwrap();
            assert!(scope.resolves() && !scope.differs());
        }
    }
    // Two versions, or two queries of one family, are no pair.
    let scope = std::sync::Arc::new(IdScope::default());
    let versions = b">gb|LOCUSV.1| a\nACGT\n>gb|LOCUSV.2| b\nACGT\n";
    read_in(&scope, "subject", "BLASTP", true, versions).unwrap();
    let queries = b">gb|LOCUSW.1| a\nACGT\n>gb|LOCUSW| b\nACGT\n";
    read_in(&scope, "query", "BLASTP", true, queries).unwrap();
    assert!(!scope.resolves());
}

// fasta.cpp:1005, 2117-2125: the message names the molecule that the accession named.
#[test]
fn the_invalid_letters_message_names_the_molecule_of_the_accession() {
    let message = |fasta: &[u8], protein: bool| {
        let config = ReaderConfig::query("BLASTN", protein, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        let mut text = Vec::new();
        read_all(&mut source, &mut |line| {
            text.extend_from_slice(line);
            Ok(())
        })
        .unwrap();
        String::from_utf8(text).unwrap()
    };
    assert!(message(b">NM_000009.1 x\nACGTACGTAC!GTACGTACGT\n", false)
        .starts_with("FASTA-Reader: Ignoring invalid nucleotide residues"));
    assert!(message(b">NP_000009.1 x\nMKLVMKLVMK!LVMKLVMKLV\n", true)
        .starts_with("FASTA-Reader: Ignoring invalid protein residues"));
    assert!(message(b">plain x\nACGTACGTAC!GTACGTACGT\n", false)
        .starts_with("FASTA-Reader: Ignoring invalid residues"));
}

// NCBI BLAST+ 2.17.0, `-subject -parse_deflines` (line RG-XT item subj-pair-other-handle,
// 2026-12-24: probes of 21 pairs in six programs and outfmt 0, 5, 6 and 11, and of 74 more pairs
// and sets of three records in BLASTP and BLASTN and outfmt 0, 6 and 11 (5 for 51 of them), with the first record
// longer and shorter): what NCBI does with a subject that LOSAT refuses for an id of an earlier
// record. NCBI reads the subject's letters by its Seq-loc id (the `BestRank` best of its ids) in
// the earliest record that has that id: where a record read before has the key of an id without
// an accession, NCBI shows that record in the later one's place, or stops with an error (exit
// status 3) where that record is shorter, also where that record is not the one of the refused id
// (three records). Where it has the key of an accession, NCBI may do either, or show the later one
// in the earlier one's place, by ids that the reader does not keep (another name: the first or the
// second for both; one handle: the error where the first is shorter). Where no record read before
// has the Seq-loc id's key, NCBI reads the subject's own letters and may show one in the other's
// place (`gb|X.1|N` then `gi|2|gb|X.1|N`: the second for both) or each as its own (a gi on the
// second that the first lacks, an accession beside a local or general id that the first has).
#[test]
fn the_reason_of_two_subjects_of_one_id_is_what_ncbi_shows() {
    let own = || "(NCBI BLAST+ may show one in the other's place)".to_owned();
    let earlier = |id: &str| {
        format!(
            "(NCBI BLAST+ shows the earlier record of {id} in the later one's place, or stops \
             with an error where that record is shorter)"
        )
    };
    let accession = |id: &str| {
        format!(
            "(NCBI BLAST+ may show the earlier record of {id} in the later one's place or the \
             other way round, or stop with an error where that record is shorter)"
        )
    };
    for (fasta, reason) in [
        // A record read before has the key of the Seq-loc id, an accession: the first or the
        // second for both, one hit with the first's heading, each in outfmt 6, or the error.
        (
            &b">gb|KCW99999.1|KCNA a\nACGT\n>gb|KCW99999.1|KCNB b\nACGT\n"[..],
            accession("gb|KCW99999.1|KCNB"),
        ),
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>gb|KCW99999.1| b\nACGT\n",
            accession("gb|KCW99999.1|"),
        ),
        (
            b">gb|KCW99999.1| a\nACGT\n>emb|KCW99999.1| b\nACGT\n",
            accession("emb|KCW99999.1|"),
        ),
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>dbj|KCW99999.1|KCNB b\nACGT\n",
            accession("dbj|KCW99999.1|KCNB"),
        ),
        (
            b">gb|KCW99999.1| a\nACGT\n>ref|KCW99999.1| b\nACGT\n",
            accession("ref|KCW99999.1|"),
        ),
        (
            b">gi|900001|gb|KCW99999.1|KCNA a\nACGT\n>gb|KCW99999.1|KCNB b\nACGT\n",
            accession("gb|KCW99999.1|KCNB"),
        ),
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>gb|KCW99999.1|KCNA b\nACGT\n",
            accession("gb|KCW99999.1|KCNA"),
        ),
        // Three records: the Seq-loc id of the third has the key of the first, the refused id
        // that of the second.
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>lcl|b b\nACGT\n>lcl|b|gb|KCW99999.1|KCNA c\nACGT\n",
            accession("gb|KCW99999.1|KCNA"),
        ),
        // No record read before has the key of the Seq-loc id: the second for both, or each as
        // its own.
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>gi|900002|gb|KCW99999.1|KCNA b\nACGT\n",
            own(),
        ),
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>gi|900002|gb|KCW99999.1|KCNB b\nACGT\n",
            own(),
        ),
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>gb|KCW99999.1|KCNB|gi|900002 b\nACGT\n",
            own(),
        ),
        (
            b">gi|900001|gb|KCW99999.1|KCNA a\nACGT\n>gi|900002|gb|KCW99999.1|KCNA b\nACGT\n",
            own(),
        ),
        (
            b">lcl|a a\nACGT\n>lcl|a|gb|KCW99999.1|KCNB b\nACGT\n",
            own(),
        ),
        (
            b">lcl|a|gb|KCW99999.1|KCNA a\nACGT\n>lcl|a|gb|KCW99998.1|KCNB b\nACGT\n",
            own(),
        ),
        (
            b">gnl|DB|x a\nACGT\n>gnl|DB|x|gb|KCW99999.1|KCNB b\nACGT\n",
            own(),
        ),
        (
            b">gi|900007 a\nACGT\n>lcl|a b\nACGT\n>gi|900008|lcl|a c\nACGT\n",
            own(),
        ),
        // A record read before has the key of the Seq-loc id, an id without an accession: that
        // record for both, or the error.
        (b">lcl|a a\nACGT\n>lcl|a b\nACGT\n", earlier("lcl|a")),
        (b">lcl|a a\nACGT\n>lcl|A b\nACGT\n", earlier("lcl|A")),
        (
            b">gi|900001 a\nACGT\n>gi|900001 b\nACGT\n",
            earlier("gi|900001"),
        ),
        (
            b">gnl|DB|x a\nACGT\n>gnl|DB|x b\nACGT\n",
            earlier("gnl|DB|x"),
        ),
        (
            b">gb||KCNA a\nACGT\n>gb||KCNA b\nACGT\n",
            earlier("gb||KCNA"),
        ),
        (
            b">pdb|1ABC|A a\nACGT\n>pdb|1ABC|A b\nACGT\n",
            earlier("pdb|1ABC|A"),
        ),
        (
            b">pat|US|123|1 a\nACGT\n>pgp|US|123|1 b\nACGT\n",
            earlier("pat|US|123|1"),
        ),
        (
            b">lcl|a|gb|KCW99999.1|KCNA a\nACGT\n>lcl|a b\nACGT\n",
            earlier("lcl|a"),
        ),
        (
            b">lcl|a a\nACGT\n>lcl|a|gnl|DB|y b\nACGT\n",
            earlier("lcl|a"),
        ),
        (
            b">gi|900001 a\nACGT\n>gi|900001|gb|KCW99999.1|KCNB b\nACGT\n",
            earlier("gi|900001"),
        ),
        (
            b">gi|900001|gb|KCW99999.1|KCNA a\nACGT\n>gi|900001|gb|KCW99998.1|KCNB b\nACGT\n",
            earlier("gi|900001"),
        ),
        (
            b">gi|900001 a\nACGT\n>lcl|b|gi|900001 b\nACGT\n",
            earlier("gi|900001"),
        ),
        // The Seq-loc id after the refused id.
        (
            b">lcl|a|gi|900001 a\nACGT\n>lcl|a|gi|900001 b\nACGT\n",
            earlier("gi|900001"),
        ),
        (
            b">gnl|DB|x|gi|900001 a\nACGT\n>gnl|DB|x|gi|900001 b\nACGT\n",
            earlier("gi|900001"),
        ),
        // Three records: the Seq-loc id of the third is held by another record than the refused
        // id (the first in the third's place, or the error at the second's end).
        (
            b">gi|900007 a\nACGT\n>lcl|a b\nACGT\n>lcl|a|gi|900007 c\nACGT\n",
            earlier("gi|900007"),
        ),
        (
            b">lcl|a a\nACGT\n>gi|900007 b\nACGT\n>lcl|a|gi|900007 c\nACGT\n",
            earlier("gi|900007"),
        ),
        (
            b">gb|KCW99999.1|KCNA a\nACGT\n>gi|900007 b\nACGT\n\
              >gb|KCW99999.1|KCNB|gi|900007 c\nACGT\n",
            earlier("gi|900007"),
        ),
        (
            b">lcl|a a\nACGT\n>lcl|b b\nACGT\n>lcl|a|lcl|b c\nACGT\n",
            earlier("lcl|a"),
        ),
    ] {
        for program in ["BLASTP", "BLASTN"] {
            let config = ReaderConfig::subject(program, program == "BLASTP", false)
                .with_parse_deflines(true);
            let mut source = FastaInputSource::from_bytes(fasta, config);
            let error = read_all(&mut source, &mut |_| Ok(()))
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("two subject records have the Seq-id") && error.contains(&reason),
                "{program} {}: {error}",
                String::from_utf8_lossy(fasta)
            );
        }
    }
}

#[test]
fn a_geninfo_import_id_is_refused() {
    let error = read(b">gim|123 a\nACGT\n", false).unwrap_err();
    assert!(error.contains("Geninfo import id"), "{error}");
}

#[test]
fn a_database_ordinal_is_refused() {
    let error = read(b">gnl|BL_ORD_ID|5 a\nACGT\n", false).unwrap_err();
    assert!(error.contains("database ordinal"), "{error}");
}

// `xSetSeqMol` + `AssignMolType` + `CSeqportUtil::Pack`: NCBI reads each data line with the
// molecule the accession names (warning on letters invalid for that molecule), then encodes the
// record for the program's molecule (line RG-XT item X7-5).
#[test]
fn other_molecule_accession_follows_ncbis_reading() {
    let read_with_warnings = |fasta: &[u8], protein: bool| {
        let config = ReaderConfig::query("BLASTN", protein, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        let mut warnings = Vec::new();
        let records = read_all(&mut source, &mut |line| {
            warnings.extend_from_slice(line);
            Ok(())
        })
        .unwrap();
        (records, String::from_utf8(warnings).unwrap())
    };
    // Protein program reading a nucleotide-named accession: non-IUPACna letters are dropped with
    // NCBI's nucleotide warning; kept nucleotide letters (including U/u) stay as protein letters.
    let (records, warnings) = read_with_warnings(b">NM_000001.1 a\nMKLVEFu\n", true);
    assert_eq!(records[0].seq(), b"MKVu");
    assert_eq!(
        warnings,
        "FASTA-Reader: Ignoring invalid nucleotide residues at position(s): On line 2: 3, 5-6\n"
    );
    // Nucleotide program reading a protein-named accession: all protein letters are accepted
    // without warning; `CSeqportUtil::Pack` maps U->T and non-IUPACna letters to N, keeping masks
    // across `>?` gap lines and on ranged accessions (`xSetSeqMol` runs before `PostProcessIDs`).
    let nuc_cases: [(&[u8], &[u8]); 5] = [
        (b">NP_000001.1 a\nACGUefILPQXZ*\n", b"ACGTnnNNNNNNN"),
        (b">NP_000001.1 a\nACGTNNRY\n", b"ACGTNNRY"),
        (b">NP_000001.1 a\nACGU\n", b"ACGT"),
        (b">NP_000001.1 a\nae\n>?2\nfgA\n", b"annnngA"),
        (b">NP_000001.1:10-40 a\nACGEF\n", b"ACGNN"),
    ];
    for (fasta, expected) in nuc_cases {
        let (records, warnings) = read_with_warnings(fasta, false);
        assert_eq!(records[0].seq(), expected);
        assert_eq!(records[0].believed().unwrap().named_molecule, Some(true));
        assert!(warnings.is_empty(), "{warnings}");
    }
    // Protein program with a nucleotide-named accession: lowercase mask stays open across a `>?`
    // gap line (`X`), and ranged accessions still set `named_molecule` to nucleotide.
    let (records, warnings) = read_with_warnings(b">NM_000001.1 a\naeu\n>?2\nfgcA\n", true);
    assert_eq!(records[0].seq(), b"auxxgcA");
    assert!(
        warnings.contains("On line 2: 2") && warnings.contains("On line 4: 1"),
        "{warnings}"
    );
    let (records, warnings) = read_with_warnings(b">NM_000001.1:10-40 a\nMKLVEF\n", true);
    assert_eq!(records[0].seq(), b"MKV");
    assert_eq!(records[0].believed().unwrap().named_molecule, Some(false));
    assert!(
        warnings.contains("invalid nucleotide residues"),
        "{warnings}"
    );
    assert!(read(b">NM_000001.1 a\nACGT\n", false).is_ok());
    assert!(read(b">NP_000001.1 a\nMKLVEF\n", true).is_ok());
}

// fasta.cpp:386-397: without fDLOptional a defline is required.
#[test]
fn a_record_without_a_defline_is_nothing_read() {
    let error = read(b"ACGT\n", false).unwrap_err();
    assert!(
        error.contains("Input doesn't start with a defline"),
        "{error}"
    );
}

#[test]
fn the_archive_form_follows_the_id() {
    let local = read(b">lcl|q a\nACGT\n", false).unwrap();
    assert!(local[0].archive_seq_loc().is_none());
    let general = read(b">gnl|db|q a\nACGT\n", false).unwrap();
    assert!(general[0].archive_seq_loc().is_none());
    let mut text = read(b">NM_000001.1 a\nACGTACGT\n", false).unwrap();
    let loc = text[0].archive_seq_loc().unwrap();
    assert_eq!((loc.from, loc.to), (0, 7));
    text[0].cut_in_place(2, 6);
    let loc = text[0].archive_seq_loc().unwrap();
    assert_eq!((loc.from, loc.to), (2, 5));
}

/// The records of `fasta` read by the reader of `role` of `program` in the search `scope`.
fn read_in(
    scope: &std::sync::Arc<IdScope>,
    role: &str,
    program: &'static str,
    protein: bool,
    fasta: &[u8],
) -> Result<Vec<super::super::FastaRecord>, String> {
    let config = if role == "query" {
        ReaderConfig::query(program, protein, false)
    } else {
        ReaderConfig::subject(program, protein, false)
    };
    let mut source = FastaInputSource::from_bytes(fasta, config.with_parse_deflines(true));
    source.set_id_scope(Some(scope.clone()));
    read_all(&mut source, &mut |_| Ok(())).map_err(|error| format!("{error:#}"))
}

// A query and a subject share no id, unless they are one record: defline and letters (DECISIONS
// 12, 15, 19), nor does a subject's id find a query's weakly: an accession without a version finds
// its versions, a name alone and an accession with that name find each other. A subject's version
// beside the query's accession without one is the subject's own record (NCBI BLAST+ 2.17.0's
// BLASTN and BLASTP: rc 0, the subject shown as itself, and the reverse shown as the query; probe
// of fix round 1 of line RG-X item X7-1w, fix1/tests_probe).
#[test]
fn a_query_and_a_subject_share_an_id_only_as_one_record() {
    const QUERY: &[u8] =
        b">q1 t\nACGT\n>NM_000001 t\nACGT\n>ref|NM_000002.1| t\nACGT\n>NM_000003.1 t\nACGT\n\
              >gb|AAA00007.1|NAMEA t\nACGT\n>gb||NAMEB t\nACGT\n";
    for (subject, found) in [
        (&b">s1 t\nACGT\n"[..], false),
        (b">NM_000002.2 t\nACGT\n", false),
        (b">q1 t\nACGT\n", false),
        (b">ref|NM_000002.1| t\nACGT\n", false),
        (b">lcl|q1 t\nACGT\n", true),
        (b">q1  t\nACGT\n", true),
        (b">q1 t\nAC\nGT\n", false),
        (b">q1 t\nacgu\n", false),
        (b">q1 other\nACGT\n", true),
        (b">q1\nACGT\n", true),
        (b">q1 t\nACGA\n", true),
        (b">NM_000001.1 t\nACGT\n", false),
        (b">NM_000002 t\nACGT\n", true),
        (b">NM_000002.1 t\nACGT\n", true),
        (b">NM_000003 t\nACGT\n", true),
        (b">gb|AAA00007.1|NAMEA t\nACGT\n", false),
        (b">gb||NAMEB t\nACGT\n", false),
        (b">gb|AAA00008.1|NAMEA t\nACGT\n", false),
        (b">gb||NAMEA t\nACGT\n", true),
        (b">gb|AAA00009.1|NAMEB t\nACGT\n", true),
    ] {
        // The order of the readers does not change it (`pssm_search` reads the subjects first).
        for subjects_first in [false, true] {
            let scope = std::sync::Arc::new(IdScope::default());
            if subjects_first {
                read_in(&scope, "subject", "BLASTN", false, subject).unwrap();
                read_in(&scope, "query", "BLASTN", false, QUERY).unwrap();
            } else {
                read_in(&scope, "query", "BLASTN", false, QUERY).unwrap();
                read_in(&scope, "subject", "BLASTN", false, subject).unwrap();
            }
            let text = format!("{} {subjects_first}", String::from_utf8_lossy(subject));
            // Found as the other record: read, and marked for the search to resolve.
            assert_eq!(scope.differs(), found, "{text}");
        }
    }
}

// NCBI's scope finds a query for a subject's `pir` or `prf` accession alone that the query has as
// a name with nothing else, in any case and of any text type (not `sp||X` or `tr||X`, which have a
// release), and shows the query for the subject; a query's accession is not found for a subject's
// name (line RG-XT probe x72l). The order of the readers does not change it (`pssm_search`
// reads the subjects first). The reads keep such a subject for the search to resolve (line RG-XT
// item X7-6).
#[test]
fn a_subject_whose_id_finds_a_query_weakly_is_found_as_it() {
    for (query, subject, found) in [
        (
            &b">pir||KCPIR7 t\nACGT\n"[..],
            &b">pir|KCPIR7| t\nACGT\n"[..],
            true,
        ),
        (b">prf||KCPRF7 t\nACGT\n", b">prf|KCPRF7| t\nACGT\n", true),
        (b">pir||kcpir7 t\nACGT\n", b">pir|KCPIR7| t\nACGT\n", true),
        (b">gb||KCPIR7 t\nACGT\n", b">pir|KCPIR7| t\nACGT\n", true),
        (b">pir||KCPIR7 t\nACGT\n", b">prf|kcpir7| t\nACGT\n", true),
        (b">sp||KCPIR7 t\nACGT\n", b">prf|KCPIR7| t\nACGT\n", false),
        (b">tr||KCPIR7 t\nACGT\n", b">pir|KCPIR7| t\nACGT\n", false),
        (
            b">pir||KCPIR7 t\nACGT\n",
            b">pir|KCPIR7|NAMEX t\nACGT\n",
            false,
        ),
        (b">pir|KCPIR7| t\nACGT\n", b">pir||KCPIR7 t\nACGT\n", false),
        (b">pir||KCPIR7 t\nACGT\n", b">gb|KCPIR7| t\nACGT\n", false),
        (
            b">pir||KCPIR7 t\nACGT\n",
            b">pir|KCPIR7.1| t\nACGT\n",
            false,
        ),
        (b">pir||KCPIR7 t\nACGT\n", b">pir|KCPIR8| t\nACGT\n", false),
        (b">pir||KCPIR7 t\nACGT\n", b">pir||KCPIR7 t\nACGT\n", false),
        (b">pir|KCPIR7| t\nACGT\n", b">pir|KCPIR7| t\nACGT\n", false),
    ] {
        for subjects_first in [false, true] {
            let scope = std::sync::Arc::new(IdScope::default());
            if subjects_first {
                read_in(&scope, "subject", "BLASTP", true, subject).unwrap();
                read_in(&scope, "query", "BLASTP", true, query).unwrap();
            } else {
                read_in(&scope, "query", "BLASTP", true, query).unwrap();
                read_in(&scope, "subject", "BLASTP", true, subject).unwrap();
            }
            let text = format!(
                "{} {} {subjects_first}",
                String::from_utf8_lossy(query),
                String::from_utf8_lossy(subject)
            );
            assert_eq!(scope.differs(), found, "{text}");
        }
    }
}

// The order of the readers does not change it, the case of the letters neither, and the second
// reader's record knows.
#[test]
fn one_record_is_marked_whatever_the_case_of_either_copy() {
    for (first, second) in [
        (&b">q1 t\nACGT\n"[..], &b">q1 t\nACGT\n"[..]),
        (b">q1 t\nacGT\n", b">q1 t\nACGT\n"),
        (b">q1 t\nACGT\n", b">q1 t\nacGT\n"),
    ] {
        let scope = std::sync::Arc::new(IdScope::default());
        let subjects = read_in(&scope, "subject", "BLASTN", false, first).unwrap();
        assert_eq!(ids_of(&subjects[0]).shared, None);
        let queries = read_in(&scope, "query", "BLASTN", false, second).unwrap();
        assert_eq!(ids_of(&queries[0]).shared, Some(SharedRecord));
    }
}

// Line DBID item U1d (2026-12-01; R2): `BelievedIds` keeps no per-record hash mark (zero
// growth over dev); `written_ids` fits in the existing trailing padding.
#[test]
fn believed_ids_size_and_written_ids_flag() {
    // Pin `size_of::<BelievedIds>()` to dev's size (264 bytes on 64-bit) so per-record memory
    // under `-parse_deflines` does not grow (no `Option<RecordMark>` field on `BelievedIds`). The
    // module's own type (`super::*`): a 32-bit build (wasm32), without the check, imports nothing.
    #[cfg(target_pointer_width = "64")]
    assert_eq!(std::mem::size_of::<BelievedIds>(), 264);
    let records = read(
        b">lcl|q1 t\nACGT\n>lcl|q1 t\nacGT\n>lcl|q1 u\nACGT\n>lcl|q1 t\nACGA\n>q1 t\nACGT\n>lcl|q1:1-2 t\nACGT\n>\nACGT\n",
        false,
    )
    .unwrap();
    let written: Vec<bool> = records
        .iter()
        .map(|record| ids_of(record).written_ids)
        .collect();
    assert_eq!(written, [true, true, true, true, true, false, false]);
    let config = ReaderConfig::subject("BLASTN", false, false).with_parse_deflines(true);
    let mut source =
        FastaInputSource::from_bytes(b">lcl|Subject_1 t\nACGT\n>lcl|s1 t\nACGT\n", config);
    let subjects = read_all(&mut source, &mut |_| Ok(())).unwrap();
    assert!(!ids_of(&subjects[0]).written_ids);
    assert!(ids_of(&subjects[1]).written_ids);
    // `IdScope` keeps the first query's mark when a later query repeats its Seq-id with other
    // letters, matching NCBI's scope where the first Bioseq stays bound to the id.
    let scope = std::sync::Arc::new(IdScope::default());
    read_in(
        &scope,
        "query",
        "BLASTN",
        false,
        b">lcl|q1 t\nACGT\n>lcl|q1 u\nTTTT\n",
    )
    .unwrap();
    read_in(&scope, "subject", "BLASTN", false, b">lcl|q1 t\nACGT\n").unwrap();
    assert!(!scope.differs());
    read_in(&scope, "subject", "BLASTN", false, b">lcl|q1 u\nTTTT\n").unwrap();
    assert!(scope.differs());
}

// BLASTX and TBLASTN: a nucleotide and a protein reader never read one record (DECISIONS 19).
#[test]
fn a_nucleotide_and_a_protein_reader_do_not_read_one_record() {
    let scope = std::sync::Arc::new(IdScope::default());
    read_in(&scope, "query", "TBLASTN", true, b">q1 t\nACGT\n").unwrap();
    read_in(&scope, "subject", "TBLASTN", false, b">q1 t\nACGT\n").unwrap();
    assert!(scope.differs());
}

// DECISIONS 16: the ids belong to one search, not to the process.
#[test]
fn the_ids_of_a_search_do_not_reach_the_next_search() {
    let first = std::sync::Arc::new(IdScope::default());
    read_in(&first, "query", "BLASTN", false, b">kept1 t\nACGT\n").unwrap();
    read_in(&first, "subject", "BLASTN", false, b">kept1 u\nACGT\n").unwrap();
    assert!(first.differs());
    let second = std::sync::Arc::new(IdScope::default());
    read_in(&second, "subject", "BLASTN", false, b">kept1 u\nACGT\n").unwrap();
    assert!(!second.differs());
}

// NCBI BLAST+ 2.17.0 (probe `DI7/ws/pd_sub.py` `subjname`, `noid`): a `-subject` record with a
// local id `Subject_N`, written or generated, is shown as one read without the option. One whose
// only id is `gnl|BL_ORD_ID|n` shows the title's first word in its id lists (probe of 2026-12-23:
// `s1` for `gnl|BL_ORD_ID|7 s1`) but its own ids in XML (`7` as its accession), so it is not.
#[test]
fn subject_local_ids_are_shown_as_records() {
    for (defline, local) in [
        (&b">lcl|Subject_1 x"[..], true),
        (b">Subject_x x", true),
        (b">", true),
        (b">gnl|BL_ORD_ID|7 x", false),
        (b">gnl|BL_ORD_ID|1000000", false),
        (b">gb|AB000001.1|gnl|BL_ORD_ID|7 x", false),
        (b">gnl|BL_ORD_ID|7|gb|AB000001.1| x", false),
        (b">gnl|BL_ORD_IDX|7 x", false),
        (b">Subjectx x", false),
        (b">plain1 x", false),
        (b">NM_000003.1 x", false),
    ] {
        let mut fasta = defline.to_vec();
        fasta.extend_from_slice(b"\nACGT\n");
        let config = ReaderConfig::subject("BLASTN", false, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(&fasta, config);
        let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
        let ids = records[0].believed().unwrap();
        assert_eq!(
            ids.subject_local(),
            local,
            "{}",
            String::from_utf8_lossy(defline)
        );
    }
}
