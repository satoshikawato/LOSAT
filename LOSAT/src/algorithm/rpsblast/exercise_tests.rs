//! A small rpsblast search that the damaged-input test (`damaged_tests.rs`) and the fuzz targets
//! (`LOSAT/fuzz`, through `crate::fuzz_entry`) run on damaged files. Compiled for tests and under
//! `cfg(losat_fuzz)`, never in a build of the product. No NCBI counterpart: test plumbing.

use std::path::{Path, PathBuf};

use super::RpsblastArgs;
use crate::cli::{Cli, Commands};
use crate::read_trace_tests::Trace;
use crate::seqdb::{SeqDb, SeqType};

/// The letters of NCBIstdaa.
const LETTERS: &[u8; 28] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";

/// The command line of a search of a database, with the query written once from intact files.
pub(crate) struct SmallSearch {
    args: RpsblastArgs,
    out: PathBuf,
}

impl SmallSearch {
    /// The search of the database `stem` in `dir` with the first 30 letters of its first consensus
    /// sequence, which has hits; the query and the report are files of `dir`. `freq`: with
    /// composition-based statistics, which read the `.freq` file.
    pub(crate) fn new(dir: &Path, stem: &str, freq: bool) -> Self {
        let db = dir.join(stem);
        let consensus = SeqDb::open(db.to_str().unwrap(), SeqType::Protein)
            .and_then(|db| db.read_sequence(0))
            .expect("the intact database reads");
        let letters = consensus.protein(0).iter().take(30);
        let letters: Vec<u8> = letters.map(|&code| LETTERS[usize::from(code)]).collect();
        let query = dir.join("query.faa");
        std::fs::write(&query, [b">q\n", &letters[..], b"\n"].concat()).unwrap();
        let out = dir.join("report.txt");
        let argv = [
            "losat",
            "rpsblast",
            "-query",
            query.to_str().unwrap(),
            "-db",
            db.to_str().unwrap(),
            "-out",
            out.to_str().unwrap(),
            "-outfmt",
            "6",
            "-evalue",
            "1000",
            "-num_threads",
            "1",
            "-comp_based_stats",
            if freq { "1" } else { "0" },
        ];
        let search = match crate::cli::try_parse_from(argv) {
            Ok(Cli {
                command: Commands::Rpsblast(args),
                ..
            }) => Self { args, out },
            _ => panic!("the options are rpsblast's"),
        };
        let report = search.report().expect("the intact database searches");
        assert!(!report.is_empty(), "{stem}: the search has hits");
        search
    }

    /// Runs the search as the program does: its report, or its error.
    pub(super) fn report(&self) -> anyhow::Result<Vec<u8>> {
        super::run(self.args.clone(), Default::default())?;
        Ok(std::fs::read(&self.out)?)
    }

    /// Reads the report. One counts as an opened reader.
    pub(crate) fn run(&self, trace: &mut Trace) {
        match self.report() {
            Ok(report) => {
                trace.opened += 1;
                trace.note_bytes(&report);
            }
            Err(error) => trace.note(&error.to_string()),
        }
    }
}
