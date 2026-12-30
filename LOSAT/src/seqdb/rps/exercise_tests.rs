//! The reading of the RPS files of a profile database's volume that the damaged-input tests
//! (`algorithm/rpsblast/damaged_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use std::path::Path;

use super::*;
use crate::read_trace_tests::{ErrorText, Trace};

/// The most profiles whose data are read one by one. The fixtures hold at most 6.
const MAX_PROFILES: usize = 16;

impl ErrorText for RpsVolumeFault {
    fn text(&self) -> String {
        format!("{self:?}")
    }
}

impl ErrorText for RpsOpenError {
    fn text(&self) -> String {
        format!("{self:?}")
    }
}

impl ErrorText for RpsHeaderError {
    fn text(&self) -> String {
        format!("{self:?}")
    }
}

/// A volume as `read_rps` found it.
#[derive(Clone, Copy, PartialEq, Debug)]
pub(crate) enum Opened {
    /// Not opened: a search ends with that error.
    No,
    Yes,
    /// Opened, with a profile whose rows' best scores add up to more than half of `INT4_MAX`. In a
    /// build with overflow checks (the tests, the fuzz program) the gapped extension of an alignment
    /// that scores more than that can panic, where the product wraps around and then refuses the
    /// search (`pssm_search::rows::a_side_can_overflow`): such a volume is not searched here.
    HighScores,
}

/// Reads the RPS files of the database `stem` in `dir`, a database of one volume, as rpsblast,
/// deltablast (its domain search, then its PSSM's profile files) and `blastdbcheck -cdd_delta` open
/// and read them. What a search of the volume without composition-based statistics meets.
pub(crate) fn read_rps(dir: &Path, stem: &str, trace: &mut Trace) -> Opened {
    let base = dir.join(stem);
    read_headers(dir, &base, trace);
    // The searches take the profiles' lengths from the volume's index first.
    let Some(db) = trace.open(SeqDb::open(base.to_str().unwrap(), SeqType::Protein)) else {
        return Opened::No;
    };
    let Some(volume) = db.volumes.first() else {
        return Opened::No;
    };
    let lengths: Result<Vec<u32>, _> = (0..volume.num_oids())
        .map(|oid| volume.protein_length(oid))
        .collect();
    let Some(lengths) = trace.open(lengths) else {
        return Opened::No;
    };
    let open = |freq, buffered| {
        let named = VolumeNamed::AsRecorded;
        let program = "RPSBLAST";
        RpsVolumeFiles::open_for_in_pool(&base, named, &lengths, program, freq, None, buffered)
    };
    // The check of the table's hits through the mapping and through the buffer give one answer.
    let answer = |opened: &Result<RpsVolumeFiles, RpsVolumeFault>| match opened {
        Ok(files) => Ok((files.is_regrouped(), files.pv().to_vec())),
        Err(fault) => Err(fault.clone()),
    };
    let mapped = open(None, false);
    assert!(
        answer(&mapped) == answer(&open(None, true)),
        "the two checks of the .loo file differ"
    );
    let mut opened = Opened::No;
    if let Some(files) = trace.open(mapped) {
        let bounds = files.profile_score_bounds(&base);
        let most = bounds.iter().flat_map(|(sums, _)| sums).max();
        opened = match most.is_some_and(|&most| most > i64::from(i32::MAX / 2)) {
            true => Opened::HighScores,
            false => Opened::Yes,
        };
        trace.note(&bounds);
        read_files(&files, trace);
        // The letters that the traceback and the reports read.
        for oid in 0..lengths.len().min(MAX_PROFILES) {
            match db.read_sequence(oid as u32) {
                Ok(sequence) => trace.note_bytes(sequence.protein(0)),
                Err(error) => trace.note(&error.text()),
            }
        }
    }
    // The opening with composition-based statistics, then that of each later batch of queries.
    let freq = Some(FreqNamed::Volume);
    if let Some(files) = trace.open(open(freq, false)) {
        read_ratios(&files, &lengths, trace);
        let named = VolumeNamed::AsRecorded;
        let regroup = files.is_regrouped();
        let again = RpsVolumeFiles::open_checked(&base, named, &lengths, "RPSBLAST", freq, regroup);
        if let Some(again) = trace.open(again) {
            assert!(files.pv() == again.pv() && files.cells() == again.cells());
        }
    }
    read_domains(&base, &lengths, trace);
    opened
}

/// What every search reads of the opened files.
fn read_files(files: &RpsVolumeFiles, trace: &mut Trace) {
    trace.note(&files.aux);
    trace.note(files.offsets());
    let sum = |values: &[i32]| values.iter().fold(0i32, |sum, &v| sum.wrapping_add(v));
    let rows = files.rows();
    trace.note(&rows.iter().map(|row| sum(row)).collect::<Vec<_>>());
    let cells = files.cells().expect("checked when the volume was opened");
    let overflow = files
        .overflow()
        .expect("checked when the volume was opened");
    trace.note(&cells.iter().fold(0i32, |all, cell| all ^ sum(cell)));
    trace.note(&sum(overflow));
    trace.note(files.pv());
    trace.note(&files.row_after_rows());
}

/// The rows of `.freq` that the redo asks of each profile (`rps_search::profile::freq_rows`): its
/// `.pin` length from its offset, as far as one row past the volume's rows.
fn read_ratios(files: &RpsVolumeFiles, lengths: &[u32], trace: &mut Trace) {
    let rows = files.rows();
    let asked = files.offsets().iter().zip(lengths).take(MAX_PROFILES);
    let mut asked: Vec<(usize, usize)> = asked
        .map(|(&start, &length)| (start as usize, length as usize))
        .collect();
    asked.push((rows.len(), 1));
    asked.push((rows.len() - 1, 2));
    let mut bytes = Vec::new();
    for (start, count) in asked {
        if start + count > rows.len() + 1 {
            continue;
        }
        match files.freq_ratios(start, count, &mut bytes) {
            Ok(ratios) => trace.note(&ratios.map(|rows| rows.flatten().sum::<f64>())),
            Err(error) => trace.note(&error.to_string()),
        }
    }
}

/// The columns of the hits of a domain search, segment after segment (`rps_search::cdd_input`):
/// each segment lies in the profile's `.pin` length and ends at the hit's end or before.
fn read_domains(base: &Path, lengths: &[u32], trace: &mut Trace) {
    let Some(files) = trace.open(CdProfileFiles::open(base, "DELTABLAST")) else {
        return;
    };
    for (oid, &length) in lengths.iter().enumerate().take(MAX_PROFILES) {
        let length = length as usize;
        for segments in [
            &[(0, length)][..],
            &[(length / 3, length / 2), (length / 2, length)],
            &[(length / 2, length), (0, length / 4)],
        ] {
            let end = segments.iter().map(|&(_, to)| to).max().unwrap_or(0);
            let mut hit = files.hit(oid, end);
            for &(from, to) in segments {
                match hit.columns(from, to) {
                    Ok(columns) => {
                        trace.note(&columns.wfreqs.iter().flatten().sum::<f64>());
                        trace.note(&columns.iobsr);
                    }
                    Err(error) => trace.note(&error.text()),
                }
            }
        }
    }
}

/// `blastdbcheck -cdd_delta`: the header of the `.rps` file, then those of the frequency files with
/// its number of profiles.
fn read_headers(dir: &Path, base: &Path, trace: &mut Trace) {
    let name = crate::utils::os_bytes::path_bytes(base);
    let path = SearchPath::new(dir, None, None);
    let Some(header) = trace.open(read_cdd_rps_header(&name, &path, "BLASTDBCHECK")) else {
        return;
    };
    trace.note(&header);
    for kind in [
        CddFreqsKind::Freq,
        CddFreqsKind::Wcounts,
        CddFreqsKind::Obsr,
    ] {
        let count = header.num_profiles;
        trace.read(read_cdd_freqs_header(
            &name,
            &path,
            kind,
            count,
            "BLASTDBCHECK",
        ));
    }
}
