use super::*;
use crate::algorithm::blastx::database::BlastxDatabase;
use crate::algorithm::blastx::x_db_stream::{XStream, XStreamDb};
use crate::blastinput::ncbi_environment::ApplicationSettings;

thread_local! {
    static SKIPPED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

pub(super) fn note(count: usize) {
    SKIPPED.set(SKIPPED.get() + count);
}

#[derive(Default, Debug, PartialEq, Eq)]
struct Recorded {
    starts: Vec<(usize, bool)>,
    hits: Vec<(usize, Vec<PreliminaryHsp>)>,
}

impl PreliminarySink for Recorded {
    fn subject_start(
        &mut self,
        oid: usize,
        _: &PreparedQueryBatch,
        _: &[ContextParameters],
        cutoffs: Option<crate::core::link_hsps::LinkCutoffs>,
    ) -> Result<()> {
        self.starts.push((oid, cutoffs.is_some()));
        Ok(())
    }

    fn subject(
        &mut self,
        oid: usize,
        hsps: &[PreliminaryHsp],
        _: &PreparedQueryBatch,
        _: &[ContextParameters],
    ) -> Result<()> {
        self.hits.push((oid, hsps.to_vec()));
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1458
// LOSAT cache test, no NCBI test analogue. The first frame encodes the first 36 residues of
// OID 0 in tests/seqdb/expected/prot_v4.entries.tsv, also stored in the six-volume prot_mv.
#[test]
fn word_index_blastx_warm_stream_keeps_preliminary_results() {
    let query = FastaRecord {
        internal_id: "Query_1".into(),
        title: b"fixture".to_vec(),
        sequence: b"CAAGCTTGTGCTTGTGTTACTGATATTCCTTGTGGTATTGTTGTTATTGATTATGTTATGCAAGAAGTTTTTGATATGAAATATTGGCGTTATGATCTGGAAGATCCT".to_vec(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    };
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/prot_mv");
    for task in ["blastx", "blastx-fast"] {
        let database = BlastxDatabase::open(
            path.to_str().unwrap(),
            &ApplicationSettings::default(),
        )
        .unwrap();
        let (longest, count) = database.x_open_stream().unwrap();
        let stream = XStreamDb::new(database.x_seqdb(), longest);
        let cli: crate::cli::Cli = crate::cli::try_parse_from([
            "losat", "blastx", "-task", task, "-query", "unused.fna", "-db",
            path.to_str().unwrap(), "-seg", "no", "-comp_based_stats", "0",
        ])
        .unwrap();
        let crate::cli::Commands::Blastx(args) = cli.command else {
            unreachable!()
        };
        let mut options = args.resolve().unwrap();
        // Restrict the standard table's neighbourhood so the fixture contains negatives
        // as well as the exact query match. The scanner still builds the table itself.
        if task == "blastx" {
            options.threshold = 30.0;
        }
        let pass = |options: &ResolvedOptions| {
            SKIPPED.set(0);
            let mut found = Recorded::default();
            crate::utils::threading::with_search_pool(1, "blastx", |pool| {
                search_core(
                    std::slice::from_ref(&query),
                    Subjects::Stream(XStream {
                        db: &stream,
                        block: None,
                    }),
                    options,
                    &mut found,
                    pool,
                    None,
                    None,
                )
            })
            .unwrap();
            assert_eq!(found.starts.len(), count);
            assert_eq!(found.hits.len(), count);
            (found, SKIPPED.get())
        };
        let (cold, first_skipped) = pass(&options);
        assert_eq!(first_skipped, 0);
        assert!(stream.x_checked());
        assert!(!cold.hits[0].1.is_empty(), "{task}");
        let (warm, second_skipped) = pass(&options);
        assert_eq!(cold, warm, "{task}");
        assert!(second_skipped > 0, "{task}");
    }
}
