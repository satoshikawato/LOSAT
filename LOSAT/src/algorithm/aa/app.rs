/// How a format's formatter cuts an app's traceback hit lists to the hit list size
/// (`BlastpApp::list_cut`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ListCut {
    /// The lists as the search made them.
    Uncut,
    /// A copy of the lists cut after the round's PSSM and inclusion set are made from them.
    AfterPssm,
    /// The round's lists cut in place before its PSSM and inclusion set are made (psiblast's XML).
    BeforePssm,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:877-886
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/psiblast_args.cpp:44-56
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:418-421
// NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:117-120
/// The NCBI application whose search the blastp engine runs: blastp, the first round of
/// psiblast (`algorithm/psiblast`), whose program is `ePSIBlast` (`eBlastTypePsiBlast` in the
/// core) with blastp's search until a PSSM exists except blastp's restricted gapped alignment
/// (blast_parameters.c:852-855, `blast_engine::blastp_restricted_align_enabled`), or rpsblast
/// (`algorithm/rpsblast`), whose search blastp's driver hands to the RPS engine
/// (`algorithm::rps_search`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BlastpApp {
    #[default]
    Blastp,
    Psiblast,
    Rpsblast,
    /// deltablast (`algorithm/deltablast`): psiblast's rounds (`is_psi`) whose round 1 searches
    /// the PSSM of the conserved domains that an RPS search of the query found.
    Deltablast,
}

impl BlastpApp {
    /// Whether the app runs psiblast's rounds and PSSM searches: psiblast and deltablast.
    pub fn is_psi(self) -> bool {
        matches!(self, BlastpApp::Psiblast | BlastpApp::Deltablast)
    }

    /// The program's name in NCBI's messages (`Warning: [psiblast] ...`) and reports
    /// (`# PSIBLAST 2.17.0+` in upper case): its application's name
    /// (`options::RequestKind::application`, the table of the names).
    pub fn ncbi_name(self) -> &'static str {
        self.request_kind().application()
    }

    /// The program type of the app's Seq-aligns where BLASTP does not name it
    /// (`RunRecord::program_type`): psiblast's (every round), deltablast's (every round), and
    /// rpsblast's.
    pub fn program_type(self) -> Option<crate::report::record::ProgramType> {
        use crate::report::record::ProgramType;
        match self {
            BlastpApp::Blastp => None,
            BlastpApp::Psiblast => Some(ProgramType::PsiBlast),
            BlastpApp::Deltablast => Some(ProgramType::DeltaBlast),
            BlastpApp::Rpsblast => Some(ProgramType::RpsBlast),
        }
    }

    /// The app's NCBI application (`options::RequestKind`).
    pub fn request_kind(self) -> crate::report::archive::options::RequestKind {
        use crate::report::archive::options::RequestKind;
        match self {
            BlastpApp::Blastp => RequestKind::Blastp,
            BlastpApp::Psiblast => RequestKind::Psiblast,
            BlastpApp::Deltablast => RequestKind::Deltablast,
            BlastpApp::Rpsblast => RequestKind::Rpsblast,
        }
    }

    /// Whether the app's Seq-aligns come from traceback hit lists longer than `max_target_seqs`
    /// that the formatter then cuts (`PruneSeqalign`): psiblast's larger lists, and rpsblast's
    /// merged volumes. `# N hits found` of outfmt 7 counts before the cut.
    pub fn prunes_after_traceback(self) -> bool {
        matches!(
            self,
            BlastpApp::Psiblast | BlastpApp::Rpsblast | BlastpApp::Deltablast
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:707-711
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2362
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:873-901
    /// How the formatter of the output format `outfmt` cuts the app's hit lists: the one owner of
    /// this rule for the search (`report_prep::report_values` reads it of the first format) and
    /// for the library's grouping of formats into searches (`api::run::search_groups`), since a
    /// search's lists are cut once for all its reports. `WriteArchive` and the organism report
    /// (`x_PrintTaxReport`, outfmt 18) cut nothing; psiblast's XML formatter and its XML2 and JSON
    /// formatters (outfmt 13 to 16) cut the round's results themselves before the round's PSSM and
    /// inclusion set are made (`TrimSeqAlign`); the other formats of psiblast and rpsblast cut a
    /// copy after them (`PruneSeqalign`); the lists of the other apps are never longer than the
    /// formats show.
    pub fn list_cut(self, outfmt: i32) -> ListCut {
        use crate::blastinput::app::output_format::{
            ARCHIVE_FORMAT, JSON, TAX_FORMAT, XML, XML2_S,
        };
        match (self, outfmt) {
            _ if !self.prunes_after_traceback() => ListCut::Uncut,
            (_, ARCHIVE_FORMAT | TAX_FORMAT) => ListCut::Uncut,
            (BlastpApp::Psiblast | BlastpApp::Deltablast, XML | JSON..=XML2_S) => {
                ListCut::BeforePssm
            }
            _ => ListCut::AfterPssm,
        }
    }

    /// The cut by which each format of `numbers` (a call's `-outfmt` numbers in the order of its
    /// searches' formats) is searched with others: formats of one value share one search
    /// (`api::run::search_groups`, the Web adapter's `search_groups`, the engine's check in
    /// `resolve_for_formats`). It is the format's `list_cut`, except that the archive (outfmt 11)
    /// joins the formats that cut a copy of the lists after the round's PSSM where one of them
    /// comes before it and `joins` says so of the first of them (`BlastpArgs::archive_joins`,
    /// LOSAT_X_PSIARCH; asked once, and only there): such a search keeps the lists before the cut
    /// for the archive (`report_prep::report_values`). The first of them is the search's first
    /// format, which decides its reads of the subjects and its warnings, so an archive that comes
    /// first keeps its own search; and the archive does not join where the organism report
    /// (outfmt 18) is asked, whose search keeps the lists as the archive's does (the two stay one
    /// search, which keeps no copy). `joins` false gives each format's `list_cut`.
    pub fn search_cuts(self, numbers: &[i32], joins: impl FnOnce(i32) -> bool) -> Vec<ListCut> {
        use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, TAX_FORMAT};
        let organism_report = numbers.contains(&TAX_FORMAT);
        let mut joins = Some(joins);
        let mut joined: Option<bool> = None;
        let mut first_after_pssm: Option<i32> = None;
        numbers
            .iter()
            .map(|&number| {
                let cut = self.list_cut(number);
                if cut == ListCut::AfterPssm {
                    first_after_pssm.get_or_insert(number);
                }
                match (cut, first_after_pssm) {
                    (ListCut::Uncut, Some(first))
                        if number == ARCHIVE_FORMAT && !organism_report =>
                    {
                        let joined = *joined
                            .get_or_insert_with(|| joins.take().is_some_and(|joins| joins(first)));
                        match joined {
                            true => ListCut::AfterPssm,
                            false => ListCut::Uncut,
                        }
                    }
                    (cut, _) => cut,
                }
            })
            .collect()
    }

    /// The name in LOSAT's rejections ("... is not supported by LOSAT's PSIBLAST").
    pub fn name(self) -> &'static str {
        match self {
            BlastpApp::Blastp => "BLASTP",
            BlastpApp::Psiblast => "PSIBLAST",
            BlastpApp::Rpsblast => "RPSBLAST",
            BlastpApp::Deltablast => "DELTABLAST",
        }
    }

    /// The application's name in NCBI's posts (`[psiblast]`).
    pub fn post_name(self) -> &'static str {
        match self {
            BlastpApp::Blastp => "blastp",
            BlastpApp::Psiblast => "psiblast",
            BlastpApp::Rpsblast => "rpsblast",
            BlastpApp::Deltablast => "deltablast",
        }
    }
}
