//! What each format of a call reads for its report, as the run alone of that format does.

use anyhow::Result;

use crate::algorithm::tblastx::args::TblastxArgs;
use crate::algorithm::tblastx::blast_engine::TblastxHsp;
use crate::algorithm::tblastx::database::{ReportedSubjects, TblastxDatabase, XmlTaxa};
use crate::algorithm::tblastx::report::{self, TblastxOutputFormat};
use crate::api::local_blast::FormatOutput;
use crate::report::tabular::{TabularNames, TabularTaxonomy};

/// What the report of one format shows of the taxonomy database.
#[derive(Default)]
pub(crate) struct FormatNames {
    /// `-db`, XML2 and JSON: the taxid of each reported sequence by rank and what the taxonomy
    /// database says about it (empty for the other formats).
    pub(crate) xml_taxa: XmlTaxa,
    /// A custom tabular report: the names that its rows look up (`TblastxDatabase::tabular_names`;
    /// of a `-subject` search's organism report, in the run's database); `None`: every lookup fails
    /// (no name field, no `taxdb.bti`, `-subject`).
    pub(crate) tabular: Option<TabularNames>,
}

/// The [`FormatNames`] of each of the call's formats `formats`, in order, looked up before any
/// byte of a report: the reported sequences of a `-db` search (`None`: `-subject`), its hits
/// `hits` by rank, and the sequences' taxonomy (`TblastxDatabase::tabular_taxonomy`). A refusal
/// of the lookups is its format's (`FormatRefusal::check`).
pub(super) fn names_of_formats(
    args: &TblastxArgs,
    database: Option<(&TblastxDatabase, &ReportedSubjects)>,
    formats: &mut [FormatOutput<'_>],
    hits: &[TblastxHsp],
    taxonomy: &[TabularTaxonomy],
) -> Result<Vec<FormatNames>> {
    (formats.iter_mut())
        .map(|format| {
            if format.refusal.refused() {
                return Ok(FormatNames::default());
            }
            let output = report::output_format(format.outfmt);
            let names = names_of(args, database, output, hits, taxonomy);
            names.or_else(|error| {
                format.refusal.check(Err(error))?;
                Ok(FormatNames::default())
            })
        })
        .collect()
}

/// The [`FormatNames`] of the format `output`.
fn names_of(
    args: &TblastxArgs,
    database: Option<(&TblastxDatabase, &ReportedSubjects)>,
    output: TblastxOutputFormat,
    hits: &[TblastxHsp],
    taxonomy: &[TabularTaxonomy],
) -> Result<FormatNames> {
    let mut names = FormatNames::default();
    match (output, database) {
        (TblastxOutputFormat::Xml2(_), Some((database, reported))) => {
            names.xml_taxa = database.read_taxids(reported, hits)?;
        }
        (TblastxOutputFormat::CustomTabular(spec), Some((database, _))) => {
            names.tabular = database.tabular_names(spec, taxonomy)?;
        }
        (TblastxOutputFormat::CustomTabular(_), None) => {
            names.tabular = (args.subject_taxdb.as_ref())
                .map(|taxdb| taxdb.report_names(Some(args.app().ncbi_name())));
        }
        _ => {}
    }
    Ok(names)
}
