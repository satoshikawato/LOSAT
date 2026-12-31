//! The reading of the GI masks of a database that the damaged-input tests
//! (`gi_mask_damaged_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through `crate::fuzz_entry`)
//! share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of the product.
//! No NCBI counterpart: test plumbing.

use std::path::Path;

use crate::read_trace_tests::Trace;
use crate::seqdb::{SearchPath, SeqDb, SeqType};

/// The most sequences read of a damaged database. The fixtures hold at most 14.
const MAX_ORDINALS: u32 = 64;

/// Opens the database `name` of `dir`, whose alias file names GI masks (one of them `mask`), and
/// reads them as the searches and `blastdbcmd` do: the algorithms, the id of a mask by its name, and
/// the ranges of each sequence, which the volume's GI index (`.?og`) finds. The files of a mask are
/// looked for along the search path, not beside the alias file, so `dir` is its current directory.
pub(crate) fn read_gi_masks(
    dir: &Path,
    name: &str,
    seqtype: SeqType,
    mask: &str,
    trace: &mut Trace,
) {
    let path = SearchPath::new(dir, None, None);
    let Some(db) = trace.open(SeqDb::open_in(name.as_bytes(), seqtype, &path)) else {
        return;
    };
    let Some(algorithms) = trace.open(db.mask_algorithms()) else {
        return;
    };
    for name in [mask, "none"] {
        let id = algorithms.id_of(name.as_bytes());
        trace.note(&id.map_err(|text| String::from_utf8_lossy(&text).into_owned()));
    }
    if let Some(descriptions) = trace.open(algorithms.descriptions()) {
        trace.note(&descriptions);
    }
    let ids = algorithms.ids();
    // One past the last id: a search checks the id first, `blastdbcmd` asks for its text.
    for id in ids.iter().copied().take(4).chain([ids.len() as i32]) {
        trace.read(algorithms.details(id));
        for ordinal in 0..db.num_seqs().min(MAX_ORDINALS) {
            trace.read(
                db.locate_oid(ordinal)
                    .and_then(|at| db.mask_ranges_at(at, id)),
            );
        }
    }
}
