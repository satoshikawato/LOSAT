//! The profiles that a run of makeprofiledb opens, for the check that `-logfile` names no input of
//! the run (`report::log_inputs`, line WQA D54, Owner decision `Q-D23=A`): the names of the `-in`
//! list up to the one at which the run stops reading, from the run's own reader of the list and of
//! a profile (`super::work`).
//!
//! No NCBI counterpart: NCBI BLAST+ 2.17.0 opens the file of `-logfile` for its own log before its
//! profiles, and empties it there (`AsOutputFile` of a key without `fAppend`).
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:490-491
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:2231-2235

use std::ffi::{OsStr, OsString};
use std::path::Path;

use crate::ncbi_app::args::Args;
use crate::utils::os_bytes::path_of_bytes;
use crate::writedb::taxid_set::TaxIdSet;

use super::delta::check_delta;
use super::profile::{check_input_scoremat, query_length};
use super::work::{
    op_mode, parse_profile, profile_path, refusal, scale_factor, smp_filenames, volume_count,
    OpMode,
};

/// The profiles of the `-in` list of a run that goes on to read them, in the order it opens them.
#[derive(Debug)]
pub(crate) struct ProfileList {
    names: Vec<Vec<u8>>,
    /// `-binary`.
    binary: bool,
    /// `-obsr_threshold` and `-exclude_invalid` of `-dbtype delta`, whose first pass
    /// (`create_delta_list`) reads every profile; `None` for `-dbtype rps`.
    delta: Option<(f64, bool)>,
    /// `-taxid_map`, which `Init` reads before the profiles.
    taxid_map: Option<OsString>,
}

impl ProfileList {
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1328-1364
    /// The profiles that the run of `args` names in the bytes `list` of its `-in` list; `None`
    /// where the run stops before it opens the first: a list without names, `-dbtype cobalt`, and
    /// with `-dbtype rps` a `-max_smp_vol` that gives no volume or a first volume without profiles
    /// (1), or a `-scale` out of range.
    pub(crate) fn of(args: &Args, list: &[u8]) -> Option<Self> {
        if refusal(args).is_some() {
            return None;
        }
        let names = smp_filenames(list).ok()?;
        let delta = match op_mode(args) {
            OpMode::Delta => Some((
                args.double("obsr_threshold")?,
                args.boolean("exclude_invalid")?,
            )),
            OpMode::Rps => {
                let count = i32::try_from(names.len()).ok()?;
                // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1336-1349,1200-1203
                // The first volume takes `count / volumes` profiles: with more volumes than profiles
                // (`-max_smp_vol 1`) none, which ends the run ("Empty database").
                let volumes = volume_count(count, args.integer("max_smp_vol")?)?;
                if volumes <= 0 || volumes > count {
                    return None;
                }
                scale_factor(args.double("scale")?).ok()?;
                None
            }
        };
        Some(Self {
            names: names.into_iter().map(<[u8]>::to_vec).collect(),
            binary: args.flag("binary"),
            delta,
            taxid_map: args.os_value("taxid_map").map(OsStr::to_os_string),
        })
    }

    /// Whether the run opens a profile that `is_log` finds to be the file of its `-logfile`. A
    /// name that is not there counts where the run reaches it: the log is then made there, and
    /// read. The files before it and `-taxid_map` are read only once a name is found.
    pub(crate) fn opens(&self, is_log: impl Fn(&Path) -> bool) -> bool {
        let Some(index) = self
            .names
            .iter()
            .position(|name| is_log(&path_of_bytes(name)))
        else {
            return false;
        };
        let log = path_of_bytes(&self.names[index]);
        !std::fs::metadata(&log).is_ok_and(|meta| !meta.is_file())
            && self.taxid_map.as_deref().is_none_or(taxid_map_reads)
            && self.names[..index].iter().all(|name| self.goes_on(name))
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1376-1403,1516-1565,1752-1818
    /// Whether the run goes on after it has read the profile `name`: the file is there, reads as a
    /// profile and passes `x_CheckInputScoremat`, and with `-dbtype delta` `x_CheckDelta`.
    fn goes_on(&self, name: &[u8]) -> bool {
        let Ok(path) = profile_path(name) else {
            return false;
        };
        let (Ok(profile), _) = parse_profile(&path, name, self.binary) else {
            return false;
        };
        check_input_scoremat(&profile, name).is_ok()
            && self.delta.is_none_or(|(obsr_threshold, exclude_invalid)| {
                let length = query_length(&profile);
                check_delta(&profile.pssm, length, name, obsr_threshold, exclude_invalid).is_ok()
            })
    }
}

/// Whether `Init` reads the file `name` of `-taxid_map` to its end. The standard input, a pipe or
/// a device, which the run reads once, is not read here: it counts as read, and so does a folder.
fn taxid_map_reads(name: &OsStr) -> bool {
    if name == "-" {
        return true;
    }
    match std::fs::metadata(name) {
        Ok(meta) if meta.is_file() => {
            crate::ncbi_app::files::open_text_file(name).is_ok_and(|file| {
                TaxIdSet::default()
                    .set_mapping_from_file(&mut std::io::BufReader::new(file), &mut |_| {})
                    .is_ok()
            })
        }
        Ok(_) => true,
        Err(_) => false,
    }
}
