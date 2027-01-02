//! What the XML2 `Report` and `Parameters` need beyond outfmt 5's `XmlRun` (DESIGN_OF5 2.1).

/// What a search is run against: the `-db` name (`XmlRun::db_name`) or a `-subject` set of
/// `Subject_1 .. Subject_N`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Xml2Target {
    /// `-db`: `Target` is the `db` variant; `Statistics` has `db-num` and `db-len`; a `Hit`
    /// has an accession and a taxid.
    Database,
    /// `-subject`: `Target` is the `subjects` variant with this many `Subject_N` strings, one
    /// for every record of the file, empty records too (blastxml2_format.cpp:668-669,
    /// data4xml2format.cpp:174-185); the results are `bl2seq`.
    Subjects(usize),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:121, :196
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:862-867
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2377, :2376-2377
/// NCBI's `m_IsBl2Seq` or `m_IsIterative`: whether the XML2 and JSON documents of a search hold each
/// query's report back until a result of a query whose Seq-id does not match arrives (or the
/// epilog): a search of subject records (`subject_search`: `-subject`, no database name) or of an
/// iterative program (`iterative`: psiblast, tblastn `-in_pssm`). The one rule behind the writer's
/// hold (`Xml2Target::holds_back`), the place where a matrix name NCBI's XML does not know fails
/// (`blast_xml::matrix::xml_formatting_failure`) and BLASTX's checks of the reports' titles before
/// the search (`blastx::blast_xml::scan_queries`).
pub fn reports_held(subject_search: bool, iterative: bool) -> bool {
    subject_search || iterative
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:180-183
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqvec.cpp:61-77
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:630-666
/// The `subjects` string of a subject whose Seq-loc names `id`: `GetSeqIdString` of that one id,
/// believing local ids, is its bare id. That id is the `BestRank` best of the subject's ids, in a
/// search (the FASTA reader's, blast_fasta_input.cpp:462-463) and in blast_formatter (the
/// archive's Bioseq, blast_formatter.cpp:241-245) alike: a gi before an accession, a GenBank
/// accession before a RefSeq one.
pub fn subject_name(id: &crate::seqid::ParsedSeqId) -> String {
    let mut out = Vec::new();
    crate::seqid::label::bare(id, &mut out);
    String::from_utf8_lossy(&out).into_owned()
}

/// The `subjects` strings of the `-subject` records whose Seq-ids are `records`
/// (`FastaRecord::believed`), in their order: the `subject_name` of each record's best id, and
/// `Subject_<its place>` of a record without ids, which a search strategy's subjects have beside
/// records with ids (`believed::StrategySubjects`). `None` where no record has ids: every string is
/// then `Subject_N`.
pub fn subject_names<'a>(
    records: impl Iterator<Item = Option<&'a crate::blastinput::fasta_reader::believed::BelievedIds>>
        + Clone,
) -> Option<std::sync::Arc<[String]>> {
    records.clone().flatten().next()?;
    let names = records.enumerate().map(|(place, ids)| {
        ids.map_or_else(
            || format!("Subject_{}", place + 1),
            |ids| subject_name(&ids.best),
        )
    });
    Some(names.collect())
}

/// The values of an XML2 document that outfmt 5 does not have (`s_SetBlastXMLParameters`,
/// blastxml2_format.cpp:514-555), read once per run from the program's resolved arguments.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Xml2Run {
    pub target: Xml2Target,
    /// The `subjects` strings of `-subject` records of which one or more have Seq-ids
    /// (`subject_names`); `None`: `Subject_N`.
    pub subject_names: Option<std::sync::Arc<[String]>>,
    /// Whether the search is gapped: `gap-open` and `gap-extend` are written only then (not
    /// for TBLASTX and `-ungapped`); megablast writes its 0 and 0.
    pub gapped: bool,
    /// `-comp_based_stats` when non-zero (`Parameters_cbs`), else 0 for none.
    pub cbs: i32,
    /// The query / database genetic code, for a translated query (BLASTX, TBLASTX) / subject
    /// (TBLASTN, TBLASTX); none otherwise.
    pub query_gencode: Option<i32>,
    pub db_gencode: Option<i32>,
    /// The program type of the search where its program does not name it
    /// (`report::record::RunRecord::program_type`; `None`: the program's own): an iterative
    /// one's reports are held (`holds_back`, `iterative`), and the frames written are the
    /// sequences' that the type translates.
    pub program_type: Option<crate::report::record::ProgramType>,
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-532
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153, 585-595
    /// Whether NCBI's formatter has dropped the queries from its scope before it makes the held
    /// reports (`query_dropped`): psiblast's FASTA queries against a database, whose loop resets
    /// the scope after each query's rounds (`ResetScopeHistory`), before the next query's first
    /// result or the epilog makes the held report (deltablast's: the queries of each batch's trailing
    /// run of results that join one held report, `QueryBatches::dropped_run`, `queries_dropped`). Its `Search` then names the query by its
    /// Seq-loc's id (`AsFastaString`) without a title, and each `Hsp` is the catch's: its Seq-align
    /// scores without coordinates or rows (`blast_xml::writer::write_caught_hsp`), unless the
    /// database holds that id in a sequence whose Bioseq the load builds (`XmlQuery::found`; a
    /// load of the id that throws leaves the catch's, `report::query_bioseq::DroppedLoad`). A
    /// `-subject` search never resets its scope, and psiblast's PSSM query (`-in_pssm`,
    /// `-in_msa`) is not reset either (`query_dropped`).
    pub query_dropped: bool,
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-562
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// Whether the XML2 and JSON reports of a search are made after NCBI's formatter dropped its
/// queries from the scope (`Xml2Run::query_dropped`): an iterative search (`iterative`) of FASTA
/// queries (`fasta_queries`; not psiblast's PSSM query of `-in_pssm` or `-in_msa`, which is added
/// to the scope once, outside the loop of queries that resets it) against a database
/// (`subject_search` false: `ResetScopeHistory` does nothing for a search of subject records),
/// for a query of its batch's trailing joined run (`last_of_batch`, `QueryBatches::dropped_run`:
/// the run of the batch's last queries whose results join one held report, a run of one query
/// where the last query's result joins none): the loop resets the scope after each batch, and a
/// held report is made at the next result that does not join it, which for the queries before
/// the batch's trailing run of a deltablast batch of one round comes inside the batch (psiblast's
/// batches are of one query, psiblast_app.cpp:468; deltablast_app.cpp:236-242). The one rule of
/// the programs' `Xml2Run`s.
pub fn queries_dropped(
    subject_search: bool,
    iterative: bool,
    fasta_queries: bool,
    last_of_batch: bool,
) -> bool {
    iterative && fasta_queries && !subject_search && last_of_batch
}

impl Xml2Run {
    /// Whether the search is an iterative program's (NCBI's `m_IsIterative`,
    /// `ProgramType::is_iterative`: psiblast, tblastn `-in_pssm`): its reports are held
    /// (`holds_back`), and the results of a database search are its rounds, `iterations`
    /// (`s_FillBlastOutput`; a `-subject` search's are `bl2seq` all the same).
    pub fn iterative(&self) -> bool {
        self.program_type
            .is_some_and(crate::report::record::ProgramType::is_iterative)
    }

    /// Whether the documents of the search hold each query's report back until the next query's
    /// arrives (`reports_held`; `Xml2Document`): a `-subject` search, or an iterative one.
    pub fn holds_back(&self) -> bool {
        reports_held(
            matches!(self.target, Xml2Target::Subjects(_)),
            self.iterative(),
        )
    }
}
