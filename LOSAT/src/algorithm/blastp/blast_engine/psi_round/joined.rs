//! A wave of independent single-query rounds. The original round driver still decides
//! when to rebuild the PSSM and when to stop. DELTA lanes share one database
//! scan. Two independent PSI drivers share the original pool without a barrier
//! between their rounds, so a serial redo can overlap another query's scan.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532
//! NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-242,291-447
//! One input record per batch, all rounds of a query before the next query's output.
//! The first query runs by itself, including DELTA's first score block, database opens
//! and warnings. No speculation across a shared query scope, file or report document.

use std::io::{self, Write};
use std::ops::Range;
use std::sync::Mutex;

use anyhow::Result;
use rayon::prelude::*;

use super::super::{database::BlastpDatabase, pssm_hooks};
use super::{
    write_converged, BlastpApp, PsiRoundPlan, QueryBatches, ResolvedBlastpArgs, RoundFiles,
};
use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink, ReportOutputs};
use crate::report::ostream::ReportWrite;
use crate::utils::threading::SearchPool;

const MAX_LANES: usize = 4;

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532
// The reports are always consumed in input order. Keep the *same* pool
// for both searches, including nested work on their database blocks.
fn psi_pair<T: Send>(
    pool: &SearchPool<'_>,
    work: impl Fn(usize, &SearchPool<'_>) -> T + Sync,
) -> Vec<T> {
    let (left, right) = pool.install(|| rayon::join(|| work(0, pool), || work(1, pool)));
    vec![left, right]
}

/// A plain BL_ORD_ID database has no parsed subject identifiers for the run's scope
/// to resolve. Rule out header reads that can post once per process, or load taxonomy.
/// A failed preflight is only a reason to keep the original driver, never a search error.
fn independent_database(database: &BlastpDatabase, pool: &SearchPool<'_>) -> bool {
    let db = database.seqdb();
    if !db.ordinal_ids_are_oids() || !db.oid_list_cerr().is_empty() {
        return false;
    }
    const STEP: u32 = crate::seqdb::HEADER_RANGE_SEQS;
    pool.install(|| {
        (0..db.x_header_range_count(STEP)).into_par_iter().all(|i| {
            db.visit_deflines(db.x_header_range(STEP, i), |ordinal, lines| {
                lines.is_ok_and(|lines| {
                    matches!(lines.as_slice(), [line] if line.bl_ord_id == ordinal
                        && !line.utf8 && line.replaced_title_bytes == 0 && line.taxid == 0)
                })
            })
        })
    })
}

/// Without -show_domain_hits the RPS headers are read by the CDD step alone. Their
/// IDs can be parsed, but a first UTF8String or list warning must stay in query order.
fn independent_domains(args: &ResolvedBlastpArgs, pool: &SearchPool<'_>) -> bool {
    let Some(delta) = args.delta.as_deref() else {
        return true;
    };
    let Some(side) = delta.opened_side() else {
        return false;
    };
    let db = side.database().seqdb();
    db.ordinal_ids_are_oids()
        && db.oid_list_cerr().is_empty()
        && pool.install(|| {
            (0..db.num_seqs())
                .into_par_iter()
                .all(|oid| db.defline_set(oid).is_ok_and(|set| !set.utf8))
        })
}

pub(super) fn eligible(
    args: &ResolvedBlastpArgs,
    plan: &PsiRoundPlan,
    batches: &QueryBatches,
    database: &BlastpDatabase,
    outputs: &ReportOutputs<'_>,
    pool: &SearchPool<'_>,
) -> bool {
    let [format] = outputs.formats.as_slice() else {
        return false;
    };
    pool.enabled()
        && pool.threads() >= 2
        && batches.starts.len() > pool.threads().min(MAX_LANES)
        && matches!(args.app, BlastpApp::Psiblast | BlastpApp::Deltablast)
        && plan.num_iterations > 1
        && plan.input.is_none()
        && plan.file_request().is_none()
        && !plan.save_last
        && args.psi_search.is_none()
        && args.phi.is_none()
        && args.phi_rounds.is_none()
        && !args.delta.as_ref().is_some_and(|delta| delta.show_domain_hits())
        && args.strategy.is_none()
        && args.archive.is_none()
        && args.db_mask.is_none()
        && args.query_range.is_none()
        && args.batch_scope.is_none()
        && !args.parse_deflines
        && !args.is_html
        && format.outfmt == b"6"
        && matches!(format.refusal, FormatRefusal::FailsCall)
        && outputs.other_outfmts.is_empty()
        && outputs.hits.is_none()
        && outputs.observer.is_none()
        && outputs.later_warnings.is_none()
        && outputs.html_posts.is_none()
        && batches.query_scopes.is_none()
        && batches.stop.is_none()
        && batches.searched_done == batches.starts.len()
        && batches.input_done == batches.searched_done
        && batches.starts.iter().enumerate().all(|(i, &start)| start == (i, i))
        // Timing and thread probes post directly to the caller's diagnostic stream.
        && !super::super::blastp_timing_env_enabled()
        && !crate::utils::threading::diagnostics_enabled()
        && independent_database(database, pool)
}

/// One bounded record per worker, tracking the order and boundaries of both streams.
/// The main thread still owns the actual writers and sees every I/O error. If a
/// record would exceed either bound, discard it and retry at the corresponding query
/// with the ordinary driver. No lane writes a file, a live diagnostic or a sink.
#[derive(Default)]
struct Report {
    bytes: Vec<u8>,
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
    // One row has many short insertions. Keep their individual lengths
    // and flush boundaries in two bytes each. Long writes (including
    // diagnostics) use a separate length in the same order.
    actions: Vec<(Action, u8)>,
    long_lengths: Vec<u32>,
    overflow: bool,
    converged: bool,
}

#[derive(Clone, Copy)]
enum Action {
    Output,
    Diagnostic,
    FlushOutput,
    FlushDiagnostic,
}

impl Report {
    const MAX_BYTES: usize = 256 * 1024;
    const MAX_ACTIONS: usize = 120 * 1024;

    fn record(&mut self, action: Action, bytes: &[u8]) {
        if self.overflow
            || bytes.len() > Self::MAX_BYTES - self.bytes.len()
            || self.actions.len() == Self::MAX_ACTIONS
        {
            self.overflow = true;
            return;
        }
        self.bytes.extend_from_slice(bytes);
        let len = bytes.len().min(usize::from(u8::MAX)) as u8;
        if len == u8::MAX {
            self.long_lengths.push(bytes.len() as u32);
        }
        self.actions.push((action, len));
    }

    fn replay(self, outputs: &mut ReportOutputs<'_>) -> Result<()> {
        debug_assert!(!self.overflow);
        {
            let mut writer = crate::cli::NcbiOstream::sink(&mut outputs.formats[0].sink)?;
            let mut start = 0;
            let mut long = self.long_lengths.into_iter();
            for (action, len) in self.actions {
                let end = start
                    + if len == u8::MAX {
                        long.next().expect("long insertion") as usize
                    } else {
                        usize::from(len)
                    };
                let bytes = &self.bytes[start..end];
                match action {
                    Action::Output => writer.write_all(bytes)?,
                    Action::Diagnostic => outputs.diagnostics.write_all(bytes)?,
                    Action::FlushOutput => {
                        // One query per round: write_blastp_tabular_hit_lists closes
                        // its table with an NCBI flush, then write_text flushes the sink.
                        writer.ncbi_flush()?;
                        writer.flush()?;
                    }
                    Action::FlushDiagnostic => outputs.diagnostics.flush()?,
                }
                start = end;
            }
        }
        if self.converged {
            write_converged(outputs)?;
        }
        Ok(())
    }
}

struct Recorder<'a> {
    report: &'a Mutex<Report>,
    diagnostic: bool,
}

impl Write for Recorder<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let action = if self.diagnostic {
            Action::Diagnostic
        } else {
            Action::Output
        };
        self.report
            .lock()
            .expect("round output")
            .record(action, bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        let action = if self.diagnostic {
            Action::FlushDiagnostic
        } else {
            Action::FlushOutput
        };
        self.report
            .lock()
            .expect("round output")
            .record(action, &[]);
        Ok(())
    }
}

/// Keep the run's real batch and query indices, including references from the reader
/// and from DELTA's round-one reports. A failed wave has no externally visible effects
/// after its last successful query. Retry from there in the caller to preserve the
/// ordinary error, partial report and precedence of a failed write over a search error.
#[allow(clippy::too_many_arguments)]
pub(super) fn drive(
    args: &ResolvedBlastpArgs,
    plan: &PsiRoundPlan,
    database: &BlastpDatabase,
    batches: usize,
    pool: &SearchPool<'_>,
    outputs: &mut ReportOutputs<'_>,
    files: &mut RoundFiles,
    run: impl Fn(
            Range<usize>,
            &SearchPool<'_>,
            &mut ReportOutputs<'_>,
            &mut RoundFiles,
            Option<&mut bool>,
        ) -> Result<()>
        + Sync,
) -> Result<()> {
    run(0..1, pool, outputs, files, None)?;
    let mut first = 1;
    if !independent_domains(args, pool) {
        return run(first..batches, pool, outputs, files, None);
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532
    // Keep at most one subsequent FASTA query live beside the oldest.
    // Each gets its own tables, heaps and stopping decisions. No lane
    // coordinates its iterations with another, so the first scan (a matrix
    // search) and later PSSM searches can both use the same Rayon workers.
    let psi = args.app == BlastpApp::Psiblast;
    let width = if psi {
        2
    } else {
        pool.threads().min(MAX_LANES)
    };
    while first < batches {
        let count = (batches - first).min(width);
        if count == 1 || crate::ncbi_exception::main_diag_failbit() {
            return run(first..batches, pool, outputs, files, None);
        }
        let work = |index: usize, workers: &SearchPool<'_>| {
            let batch = first + index;
            let report = Mutex::new(Report::default());
            let mut stdout = Recorder {
                report: &report,
                diagnostic: false,
            };
            let mut diagnostics = Recorder {
                report: &report,
                diagnostic: true,
            };
            let mut buffered = ReportOutputs {
                formats: vec![FormatOutput {
                    outfmt: b"6",
                    sink: OutputSink::Writer(&mut stdout),
                    refusal: FormatRefusal::FailsCall,
                }],
                diagnostics: &mut diagnostics,
                later_warnings: None,
                hits: None,
                observer: None,
                other_outfmts: &[],
                html_posts: None,
            };
            let mut local_files = RoundFiles::new(&plan.request, args.app.ncbi_name());
            let mut converged = false;
            run(
                batch..batch + 1,
                workers,
                &mut buffered,
                &mut local_files,
                Some(&mut converged),
            )
            .ok()?;
            local_files.end().ok()?;
            drop(buffered);
            let mut report = report.into_inner().expect("round output");
            report.converged = converged;
            (!report.overflow).then_some(report)
        };
        let reports = if psi {
            psi_pair(pool, work)
        } else {
            pssm_hooks::joined::coordinate(database, pool, count, work)
        };
        assert_eq!(reports.len(), count);
        for report in reports {
            let Some(report) = report.filter(|_| !crate::ncbi_exception::main_diag_failbit())
            else {
                return run(first..batches, pool, outputs, files, None);
            };
            report.replay(outputs)?;
            first += 1;
        }
    }
    Ok(())
}

#[cfg(test)]
#[path = "joined_tests.rs"]
mod tests;
