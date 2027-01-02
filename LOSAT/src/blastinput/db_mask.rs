//! `-db_soft_mask` and `-db_hard_mask`: the masks of a BLAST database's sequences that a search
//! applies (NCBI's `CBlastDatabaseArgs` with `SetDatabaseMaskingSupport` set to true and the filtering
//! algorithm of `CSearchDatabase`), from the option to the algorithm the search and its reports
//! use. One resolver for NCBI's whole sequence (decision D2 of M4a-2), in NCBI's order:
//!
//! 1. the command line keeps the option's text (`DbMaskArgs::option`): an id when it is an `Int4`
//!    in NCBI's form, else a name;
//! 2. the database is opened: an id above 0 that the database does not have is NCBI's options
//!    error (`DbMaskOption::validate_at_open`);
//! 3. after `Query is Empty!`, the formatter: a name that the database does not know and the id -1
//!    are NCBI's warning and a search without masks; any other id must be in the table of each
//!    name of the `-db` list, else NCBI's database error (`DbMaskOption::resolved`). The result
//!    (`ResolvedMask`) is the search's algorithm, the program options of the BLAST archive and of
//!    the search strategy, and the `Masked using:` lines of the pairwise report.
//!
//! LOSAT's BLASTN (series NP, M4a-2a and M4a-2b), BLASTP and BLASTX (series NP, M4b) search with
//! `-db_soft_mask` and `-db_hard_mask`, as do TBLASTN and TBLASTX (M4b PR 2); they refuse the
//! databases of `SeqDb::check_search_masks`, with `-db_hard_mask` a searched sequence of a
//! `HardMaskShape`, and with `-db_soft_mask` (BLASTN also with `-db_hard_mask`) a sequence whose
//! scan reads outside its own data (`ResolvedMask::check_losat_limits`). psiblast, rpsblast and rpstblastn have
//! neither option, as in NCBI.

use crate::wording::{DATABASE_ERROR, OPTIONS_ERROR};
use anyhow::Result;

use std::ffi::OsString;

use crate::algorithm::common::hard_chunk_walk::{HardStarts, NcbiStart, NcbiWalk};
use crate::cli::NativeError;
use crate::core::subject_split::{
    clipped_letters, masks_in_start_order, scan_reach, ChunkSide, HardSplitState, PastScan,
    ScanData, ScanReach,
};
use crate::report::archive::fields;
use crate::report::archive::options::{Param, ParamValue};
use crate::seqdb::{MaskAlgorithm, MaskChoice, NameMaskError, SeqDb, SeqDbError};
use crate::utils::os_bytes::os_str_bytes;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2342-2356
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2226-2229,2367-2382
// NCBI's argument reader reports the exclusions (`cli::reader`).
/// The two options of a program whose database arguments support masking (BLASTN).
#[derive(Debug, Clone, Default)]
pub struct DbMaskArgs {
    /// `-db_soft_mask` (refused for masks whose scan reads outside a sequence:
    /// `ResolvedMask::check_losat_limits`).
    pub db_soft_mask: Option<OsString>,
    /// `-db_hard_mask` (refused for those too, and for the masks of `HardMaskShape`).
    pub db_hard_mask: Option<OsString>,
}

impl DbMaskArgs {
    // No NCBI counterpart: NCBI's programs read `CArgs` where their option handles take each value
    // (line RG DECISIONS K4i-3-1).
    /// The options of `args`, the arguments as NCBI's argument reader read them
    /// (`ncbi_app::args`): each key as given, or its default in NCBI's tables where the option
    /// has one, each flag whether it was given, and the run's state, which the run fills in at
    /// its start.
    pub(crate) fn from_args(
        args: &crate::ncbi_app::args::Args,
    ) -> Result<Self, crate::ncbi_app::args::NotConverted> {
        Ok(DbMaskArgs {
            db_soft_mask: args.given_option("db_soft_mask")?,
            db_hard_mask: args.given_option("db_hard_mask")?,
        })
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:234-239
/// `ESubjectMaskingType` of a masked search (`eNoSubjMasking` is no `DbMaskOption`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MaskKind {
    /// `eSoftSubjMasking` (1): the masks keep words of the database sequences out of the scan.
    Soft = 1,
    /// `eHardSubjMasking` (2): the masked letters are cut out of the search.
    Hard = 2,
}

/// What the option's text names (`CSearchDatabase::SetFilteringAlgorithm` with the string and the type).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FilteringAlgorithm {
    /// `m_FilteringAlgorithmId`: a text that is an `Int4` in NCBI's form (`s_IsNumericId`).
    Id(i32),
    /// `m_FilteringAlgorithmString`: any other text, looked up by the database
    /// (`GetMaskAlgorithmId`, case-sensitive).
    Name(Vec<u8>),
}

/// The masking of a `-db` search that the command line asks for.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DbMaskOption {
    /// The masking type.
    pub kind: MaskKind,
    /// The option's algorithm.
    pub algorithm: FilteringAlgorithm,
}

impl DbMaskArgs {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2517-2523
    /// The masking that the options ask for (the soft one first; the parser refuses both), for a
    /// search of `-db` (the parser refuses them with `-subject` and `-subject_loc`).
    pub fn option(&self) -> Option<DbMaskOption> {
        let (kind, text) = match (&self.db_soft_mask, &self.db_hard_mask) {
            (Some(text), _) => (MaskKind::Soft, text),
            (None, Some(text)) => (MaskKind::Hard, text),
            (None, None) => return None,
        };
        let bytes = os_str_bytes(text);
        Some(DbMaskOption {
            kind,
            algorithm: FilteringAlgorithm::parse(&bytes),
        })
    }
}

impl FilteringAlgorithm {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:149-171
    // `x_ValidateMaskingAlgorithm` returns at once here: the database is not open yet.
    /// The algorithm that the option's text names: `+11` and `011` are the id 11; ` 11`, `11 `,
    /// `11x`, `2147483648` and the empty text are names.
    pub fn parse(text: &[u8]) -> Self {
        // `s_IsNumericId` is `StringToInt` that converts (`seqdb::mask::is_numeric_id`).
        match crate::ncbi_str::string_to_int(text, 0) {
            Ok(id) => FilteringAlgorithm::Id(id),
            Err(_) => FilteringAlgorithm::Name(text.to_vec()),
        }
    }

    /// The algorithm as the database looks it up.
    pub(crate) fn choice(&self) -> MaskChoice<'_> {
        match self {
            FilteringAlgorithm::Id(id) => MaskChoice::Id(*id),
            FilteringAlgorithm::Name(name) => MaskChoice::Name(name),
        }
    }
}

/// The masking of a search as the formatter resolved it (`DbMaskOption::resolve_id`,
/// `DbMaskOption::resolved`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResolvedMask {
    /// The masking type.
    pub kind: MaskKind,
    /// The database-wide id of the algorithm (`GetFilteringAlgorithm`).
    pub id: i32,
    /// `GetFilteringAlgorithmKey`: the option's text where it was a name.
    pub key: Option<Vec<u8>>,
    /// The algorithm in the database of each name of the `-db` list, in the order of the list
    /// (`SDbInfo::filt_algorithm_name`, `filt_algorithm_options`).
    pub shown: Vec<MaskAlgorithm>,
    /// With `-db_hard_mask` in BLASTP, BLASTX, TBLASTN and TBLASTX: the searched sequences that
    /// the search starts on a new table at NCBI's one-thread offset (or apart for walked
    /// translated sequences), from the walk of `ResolvedMask::check_losat_limits` (shared by the
    /// clones of the masking).
    pub(crate) starts: std::sync::Arc<std::sync::OnceLock<HardStarts>>,
    /// With `-db_soft_mask` in BLASTN: the scanned range that starts furthest before its sequence
    /// ([`ScanReach::Before`]), from the walk of `ResolvedMask::check_losat_limits`, for each query
    /// batch's `ResolvedMask::check_batch_scan` (shared by the clones of the masking).
    pub(crate) before: std::sync::Arc<std::sync::OnceLock<EarlyScan>>,
    /// With `-db_soft_mask`: whether a scanned sequence has masks out of the order of their start,
    /// from the walk of `ResolvedMask::check_losat_limits`, for
    /// `ResolvedMask::soft_ranges_go_back` (shared by the clones of the masking).
    pub(crate) out_of_order: std::sync::Arc<std::sync::OnceLock<bool>>,
    /// With `-db_soft_mask`: whether a scanned sequence whose reading frames may be cut into chunks
    /// has masks that overlap (`translated_walked`), from the walk of
    /// `ResolvedMask::check_losat_limits`, for `ResolvedMask::translated_scans_ascend` (shared by
    /// the clones of the masking).
    pub(crate) chunks_overlapped: std::sync::Arc<std::sync::OnceLock<bool>>,
    /// The first scanned sequence, by ordinal id, whose masks or length
    /// `ResolvedMask::check_losat_limits` could not read: the ones after it are not checked, so
    /// BLASTN's search does not scan them and ends with an error (shared by the clones of the
    /// masking).
    pub(crate) unread: std::sync::Arc<std::sync::OnceLock<u32>>,
}

/// A scanned range that starts before its sequence, with the sequence's OID and volume.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct EarlyScan {
    pub(crate) oid: u32,
    pub(crate) volume: std::path::PathBuf,
    pub(crate) range: PastScan,
}

impl DbMaskOption {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:295-318
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:216-220
    /// NCBI's check of an id when it opens the database `db` of the `-db` value `db_name`
    /// (`x_InitializeDb`): an id above 0 must be one of the database's algorithms (all its
    /// volumes'), else NCBI's options error, exit 1. A name is not looked up here, nor an id of
    /// 0 or less. `program` names the program in LOSAT's refusals.
    pub fn validate_at_open(
        &self,
        db: &SeqDb,
        db_name: &[u8],
        nucleotide: bool,
        program: &str,
    ) -> Result<()> {
        let FilteringAlgorithm::Id(id) = self.algorithm else {
            return Ok(());
        };
        if id <= 0 {
            return Ok(());
        }
        let algorithms = db
            .mask_algorithms()
            .map_err(|error| crate::algorithm::common::database::database_error(error, program))?;
        if !algorithms.ids().contains(&id) {
            let kind = if nucleotide { "nucleotide" } else { "protein" };
            let mut message =
                format!("{OPTIONS_ERROR} Masking algorithm ID {id} is not supported in {kind} '")
                    .into_bytes();
            message.extend_from_slice(db_name);
            message.extend_from_slice(b"' BLAST database\n");
            return Err(NativeError { exit: 1, message }.into());
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:195-231
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:228-242
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:196-200
    /// The formatter's id of the masking, after `Query is Empty!` (`GetFilteringAlgorithm`): the
    /// id of a name (by the table of all the database's volumes, `MaskAlgorithms::id_of`), with
    /// the option's text as its key. A name that the database `db` (the `-db` value `db_name`)
    /// does not have (or that NCBI's reader of the table fails on) and the id -1 write NCBI's
    /// warning to `warning` and give `None`: the search is not masked. `app` is the running
    /// application, the prefix of the warning. The formatter then opens each name of the `-db`
    /// list again (`SeqDb::read_name_records`, `GetBlastDbInfo`) and reads the id's details in
    /// each (`DbMaskOption::resolved`): `algorithm::common::database::open_names_at_formatter`.
    pub fn resolve_id(
        &self,
        db: &SeqDb,
        db_name: &[u8],
        program: &str,
        app: &str,
        warning: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    ) -> Result<Option<(i32, Option<Vec<u8>>)>> {
        let (table, key) = match &self.algorithm {
            FilteringAlgorithm::Id(_) => (None, None),
            FilteringAlgorithm::Name(name) => {
                let table = match db.mask_algorithms() {
                    Ok(algorithms) => Some(algorithms),
                    // NCBI catches its `CSeqDBException` and answers -1.
                    Err(error) if error.ncbi_message().is_some() => None,
                    Err(error) => {
                        return Err(crate::algorithm::common::database::database_error(
                            error, program,
                        ))
                    }
                };
                (table, Some(name.clone()))
            }
        };
        let Some(id) = self.algorithm.choice().id_in(table) else {
            let mut line = format!("Warning: [{app}] Subject mask not found in ").into_bytes();
            line.extend_from_slice(db_name);
            line.extend_from_slice(b", proceeding without subject masking.\n");
            warning(&line)?;
            return Ok(None);
        };
        Ok(Some((id, key)))
    }

    /// The masking of the id `id` (of the key `key`, `resolve_id`), looked up in the database of
    /// each name of the `-db` list of `db` (`SeqDb::name_mask_details`, the tables that the
    /// database's name records keep, read by the formatter's opening of each name): an id that one
    /// of them does not have is NCBI's database error, exit 2 (the id 0, an id below -1, or a
    /// name's id that a database of the list lacks).
    pub fn resolved(
        &self,
        db: &SeqDb,
        id: i32,
        key: Option<Vec<u8>>,
        program: &str,
    ) -> Result<ResolvedMask> {
        let shown = db
            .name_mask_details(id)
            .map_err(|error| name_mask_error(&error, program))?;
        Ok(ResolvedMask {
            kind: self.kind,
            id,
            key,
            shown,
            starts: Default::default(),
            before: Default::default(),
            out_of_order: Default::default(),
            chunks_overlapped: Default::default(),
            unread: Default::default(),
        })
    }
}

impl DbMaskOption {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:644-651
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:54-58
    // The search strategy reads the command line's `CSearchDatabase`; the formatter's warning
    // resets the database adapter's copy (blast_format.cpp:146), which the archive reads. So
    // after the warning the strategy still writes the name as its key (search_strategy.cpp:500-505,
    // cited at `ResolvedMask::archive_params`); an empty name and the id -1 write nothing.
    /// The search strategy's program options of the masking (`-export_search_strategy`): the
    /// archive's (`ResolvedMask::archive_params`) when the formatter resolved it (`resolved`), else,
    /// after its warning, `DbFilteringAlgorithmKey` and `SubjectMaskingType` of a name that is not
    /// empty.
    pub fn strategy_params(&self, resolved: Option<&ResolvedMask>) -> Vec<Param> {
        match (resolved, &self.algorithm) {
            (Some(mask), _) => mask.archive_params(),
            (None, FilteringAlgorithm::Name(name)) if !name.is_empty() => vec![
                Param::new(
                    fields::DB_FILTERING_ALGORITHM_KEY,
                    ParamValue::Str(name.clone()),
                ),
                Param::new(
                    fields::SUBJECT_MASKING_TYPE,
                    ParamValue::Integer(self.kind as i32),
                ),
            ],
            (None, _) => Vec::new(),
        }
    }
}

impl ResolvedMask {
    /// Whether this resolved masking is `-db_hard_mask` (`eHardSubjMasking`).
    pub(crate) fn is_hard(&self) -> bool {
        self.kind == MaskKind::Hard
    }

    /// LOSAT's refusals of the masked search of `db`, where NCBI starts the search (after its own
    /// checks; `program` names the program), before anything is written: the databases whose masks
    /// NCBI reads from undefined or reversed data (`SeqDb::check_search_masks`; decision D5 of
    /// M4a-2), then with `-db_hard_mask` the first searched sequence whose masks NCBI's chunks
    /// do not handle (`HardMaskShape`; series NP, M4a-2b decisions H3-H5, and M4a-2c: a mask that
    /// runs to the end only below `TAIL_MASK_SEARCHED_WORD`, in BLASTN; series NP, M4b-3: no such
    /// mask in the protein and translated programs), for a search whose scan is `scan`
    /// (`HardMaskShape::of_scan`). The protein programs' walk visits every searched sequence and
    /// keeps the sequences that the search starts on a new table (`ResolvedMask::hard_starts`).
    /// With `-db_soft_mask`, and in BLASTN with `-db_hard_mask`, also the first sequence whose scan
    /// reads outside its own data (`first_past_scan`).
    pub fn check_losat_limits(&self, db: &SeqDb, program: &str, scan: HardScan) -> Result<()> {
        self.check_losat_limits_where(db, program, scan, &|_| true)
    }

    /// `check_losat_limits` of a search that scans only the sequences whose OID `scanned` holds
    /// for: the soft ranges of the others are not read (a MegaBLAST index's volumes).
    pub(crate) fn check_losat_limits_where(
        &self,
        db: &SeqDb,
        program: &str,
        scan: HardScan,
        scanned: &dyn Fn(u32) -> bool,
    ) -> Result<()> {
        db.check_search_masks(self.id)
            .map_err(|error| crate::algorithm::common::database::database_error(error, program))?;
        let mut unread = None;
        if self.kind == MaskKind::Soft {
            let mut before: Option<EarlyScan> = None;
            let mut out_of_order = false;
            let mut chunks_overlapped = false;
            let past = db.first_searched_masks(
                self.id,
                scanned,
                &mut unread,
                |masks, bounds, length, sequence| {
                    if !scanned(sequence.oid) {
                        return Ok(None);
                    }
                    out_of_order = out_of_order || !masks_in_start_order(masks);
                    chunks_overlapped = chunks_overlapped
                        || (chunked_frames(bounds.map(|(_, high)| high).or_else(length))
                            && translated_walked(masks));
                    let mapped = || sequence.mapped_bytes();
                    Ok(searched_past_scan(
                        masks,
                        bounds,
                        length,
                        &mapped,
                        scan,
                        true,
                        &mut |range| {
                            if before.as_ref().map_or(0, |kept| kept.range.left) > range.left {
                                before = Some(EarlyScan {
                                    oid: sequence.oid,
                                    volume: sequence.volume_path().to_path_buf(),
                                    range,
                                });
                            }
                        },
                    ))
                },
            );
            if let Some((oid, volume, past)) = past {
                return Err(self.past_scan_refusal(oid, &volume, past, program));
            }
            if let Some(before) = before {
                // A second check of the same masking finds the same range.
                let _ = self.before.set(before);
            }
            // (a second check of the same masking finds the same answer)
            let _ = self.out_of_order.set(out_of_order);
            let _ = self.chunks_overlapped.set(chunks_overlapped);
        }
        if self.kind == MaskKind::Hard {
            let found = match scan {
                HardScan::Protein {
                    word,
                    window,
                    zero_words,
                } => {
                    let (starts, found) = protein_walk(db, self.id, word, window, zero_words);
                    if found.is_none() {
                        // A second check of the same masking finds the same table.
                        let _ = self.starts.set(starts);
                    }
                    found
                }
                HardScan::Translated {
                    word,
                    window,
                    zero_words,
                } => {
                    enum FirstPass {
                        Refused(HardMaskShape),
                        Walked,
                    }
                    let first = db.first_searched_masks(
                        self.id,
                        scanned,
                        &mut unread,
                        |masks, bounds, length, _| {
                            if let Some(shape) =
                                HardMaskShape::of_scan(masks, bounds, length, scan, None)?
                            {
                                return Ok(Some(FirstPass::Refused(shape)));
                            }
                            if translated_walked(masks) {
                                return Ok(Some(FirstPass::Walked));
                            }
                            Ok(None)
                        },
                    );
                    match first {
                        None => None,
                        Some((oid, volume, FirstPass::Refused(shape))) => {
                            Some((oid, volume, shape))
                        }
                        Some((_, _, FirstPass::Walked)) => {
                            let (starts, found) =
                                translated_walk(db, self.id, word, window, zero_words);
                            if found.is_none() {
                                let _ = self.starts.set(starts);
                            }
                            found
                        }
                    }
                }
                HardScan::Nucleotide { .. } => {
                    enum Found {
                        Past(PastScan),
                        Shape(HardMaskShape),
                    }
                    let found = db.first_searched_masks(
                        self.id,
                        scanned,
                        &mut unread,
                        |masks, bounds, length, sequence| {
                            let mapped = || sequence.mapped_bytes();
                            if let Some(past) = searched_past_scan(
                                masks,
                                bounds,
                                length,
                                &mapped,
                                scan,
                                false,
                                &mut |_| {},
                            ) {
                                return Ok(Some(Found::Past(past)));
                            }
                            Ok(HardMaskShape::of_scan(masks, bounds, length, scan, None)?
                                .map(Found::Shape))
                        },
                    );
                    match found {
                        Some((oid, volume, Found::Past(past))) => {
                            return Err(self.past_scan_refusal(oid, &volume, past, program));
                        }
                        Some((oid, volume, Found::Shape(shape))) => Some((oid, volume, shape)),
                        None => None,
                    }
                }
            };
            if let Some((oid, volume, shape)) = found {
                return Err(self.mask_refusal(oid, &volume, shape.text(), program));
            }
        }
        if let Some(unread) = unread {
            // A second check of the same masking stops at the same sequence.
            let _ = self.unread.set(unread);
        }
        Ok(())
    }

    /// Whether the scan ranges of a searched sequence can go back in a search with this
    /// `-db_soft_mask`: a sequence has masks out of the order of their start
    /// (`core::subject_split::masks_in_start_order`), as the walk of
    /// `ResolvedMask::check_losat_limits` found; also in a search that a caller set up without that
    /// check. (A search with `-db_hard_mask` scans each range as its own chunk;
    /// `HardMaskShape::of_scan` refuses masks out of order.)
    pub(crate) fn soft_ranges_go_back(&self) -> bool {
        self.kind == MaskKind::Soft && self.out_of_order.get().copied().unwrap_or(true)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-311, 805-830 and
    // c++/src/algo/blast/core/aa_ungapped.c:495-500
    // With masks in the order of their start, a range that holds a word ends before the next one
    // that does starts, in every frame. Only the first range of a chunk is scanned at its left
    // without holding a word; in a chunk cut from a frame that range can be an inverted one,
    // whose left (the end of a mask) lies after the left of a later range where a mask holds the
    // next one.
    /// Whether the scan of every chunk of a translated sequence in a search with this masking goes
    /// through its subject offsets without a step back, and NCBI's diagonal offset moves on after
    /// every chunk: with `-db_soft_mask` no scanned sequence has masks out of order
    /// (`soft_ranges_go_back`), nor overlapping ones in a frame of several chunks; with
    /// `-db_hard_mask` none has overlapping ones (`translated_starts`). As the walk of
    /// `ResolvedMask::check_losat_limits` found; false for a soft masking before it.
    pub(crate) fn translated_scans_ascend(&self) -> bool {
        match self.kind {
            MaskKind::Soft => {
                !self.soft_ranges_go_back() && self.chunks_overlapped.get() == Some(&false)
            }
            MaskKind::Hard => self.translated_starts().is_none(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
    // The scan of a soft range starts `word - lookup_word` letters after its left, and the
    // extension to the word goes that far back at most: from a left no lower than
    // `lookup_word - word` it reads the sequence's own letters and finds the matches from 0.
    /// LOSAT's refusal of a BLASTN query batch whose lookup table, of words of `lookup_word`
    /// letters for the word size `word`, scans the letters before a sequence
    /// ([`ResolvedMask::before`]).
    pub(crate) fn check_batch_scan(
        &self,
        word: usize,
        lookup_word: usize,
        program: &str,
    ) -> Result<()> {
        match self.before.get() {
            Some(early) if early.range.left + (word as i64) < lookup_word as i64 => {
                Err(self.past_scan_refusal(early.oid, &early.volume, early.range, program))
            }
            _ => Ok(()),
        }
    }

    /// LOSAT's refusal of a search whose scan of the sequence of OID `oid` (volume `volume`) reads
    /// past its letters (`past`, [`first_past_scan`]): rule 3 of AGENTS.md, as `PastEnd` and
    /// `WordPastEnd`, in the text of [`ResolvedMask::mask_refusal`]. NCBI reads outside the
    /// sequence's own data there: in BLASTN and the protein programs another sequence's letters or
    /// unmapped memory, in the translated programs another reading frame's letters or memory outside
    /// the translation. Just past the right limit TBLASTX's NCBI output can be deterministic; it is
    /// refused as `WordPastEnd` is. A range that ends past its chunk (`ChunkSide::End`) reads the
    /// sequence's own letters, but NCBI's gapped stage then starts past the chunk's end, where it
    /// gives rows or crashes. A range that starts before its chunk (`ChunkSide::Start`) reads the
    /// sequence's own letters too, and NCBI gives its rows; the scans of LOSAT's BLASTN and BLASTP
    /// would leave letters out there.
    fn past_scan_refusal(
        &self,
        oid: u32,
        volume: &std::path::Path,
        past: PastScan,
        program: &str,
    ) -> anyhow::Error {
        let frame = past
            .frame
            .map(|frame| format!(" of frame {frame:+}"))
            .unwrap_or_default();
        let end = match past.past_chunk {
            None => "its letters".to_string(),
            Some(ChunkSide::Start(start)) => format!("the start of its chunk at {start}"),
            Some(ChunkSide::End(end)) => format!("the end of its chunk at {end}"),
        };
        let what = format!(
            "has masks that leave [{}, {}) to the scan{frame}, which reads past {end}",
            past.left, past.right,
        );
        self.mask_refusal(oid, volume, what, program)
    }

    /// The one text of LOSAT's refusals of a masked search for the sequence of OID `oid` (volume
    /// `volume`) whose masks `what` describes (a `HardMaskShape` or a scan past the letters), the
    /// option named from the masking's kind and `program` the program.
    fn mask_refusal(
        &self,
        oid: u32,
        volume: &std::path::Path,
        what: impl std::fmt::Display,
        program: &str,
    ) -> anyhow::Error {
        let option = match self.kind {
            MaskKind::Soft => "-db_soft_mask",
            MaskKind::Hard => "-db_hard_mask",
        };
        anyhow::anyhow!(
            "{option}: the sequence of OID {oid} (volume {}) {what}; LOSAT's {program} does not \
             search such a database with {option}",
            volume.display(),
        )
    }

    /// The searched sequences that a BLASTP or BLASTX search of `db` with `-db_hard_mask`, the word
    /// `word` and the window `window` starts on a new table at NCBI's one-thread offset
    /// (`algorithm::common::hard_chunk_walk::NcbiWalk`): the table of `check_losat_limits`, which
    /// the search's start runs, or the same walk where it did not run (a search that a caller
    /// set up without it).
    pub(crate) fn hard_starts(&self, db: &SeqDb, word: i32, window: i32) -> &HardStarts {
        self.starts
            .get_or_init(|| protein_walk(db, self.id, word, window, false).0)
    }

    /// The searched sequences of a TBLASTN or TBLASTX `-db_hard_mask` search that run in order on
    /// their own diagonal table (`translated_walk`): `None` when no sequence in the database had
    /// overlapping masks (no walk ran).
    pub(crate) fn translated_starts(&self) -> Option<&HardStarts> {
        self.starts.get()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:499-516
    /// The program options of the BLAST archive and of the search strategy (after the list's).
    /// An empty name is no key (only an `algo_key` other than `kEmptyStr` is one): the id it was
    /// translated to is written.
    pub fn archive_params(&self) -> Vec<Param> {
        let algorithm = match self.key.as_deref() {
            Some(key) if !key.is_empty() => Param::new(
                fields::DB_FILTERING_ALGORITHM_KEY,
                ParamValue::Str(key.to_vec()),
            ),
            _ => Param::new(
                fields::DB_FILTERING_ALGORITHM_ID,
                ParamValue::Integer(self.id),
            ),
        };
        vec![
            algorithm,
            Param::new(
                fields::SUBJECT_MASKING_TYPE,
                ParamValue::Integer(self.kind as i32),
            ),
        ]
    }
}

/// The error of `SeqDb::name_mask_details`, as the formatter's `GetBlastDbInfo` ends the run with
/// it (`CATCH_ALL`, cited at `DbMaskOption::resolve_id`): NCBI's `Filtering algorithm ID ... is not
/// supported.` of a name's database that lacks the id, or the error of reading its table, as
/// `LOSAT database error: <text>` with exit status 2 (`common::database::database_error_of`).
/// The one mapping of these errors: the search programs' database masking (`resolved`) and
/// blast_formatter's database of an archive (`blast_formatter::archive`).
pub(crate) fn name_mask_error(error: &NameMaskError<'_>, program: &str) -> anyhow::Error {
    let error = match error {
        NameMaskError::Table(error) => *error,
        NameMaskError::Details(error) => error,
        NameMaskError::NotRead => {
            return anyhow::anyhow!(
                "LOSAT internal error: the database's names were read without their mask algorithms"
            )
        }
    };
    match error {
        SeqDbError::Range(text) => NativeError {
            exit: 2,
            message: format!("{DATABASE_ERROR} {text}\n").into(),
        }
        .into(),
        error => crate::algorithm::common::database::database_error_of(error, program),
    }
}

/// The walk of a BLASTP or BLASTX search of `db` with `-db_hard_mask` (the filtering algorithm
/// `algo_id`, the word `word`, the window `window`; `zero_words` as in `HardScan::Protein`) over
/// every sequence that it searches, in the order of the search (`SeqDb::searched_sequences`):
/// NCBI's one-thread offsets (`NcbiWalk`) with the sequences that the search starts on a new
/// table and whether a sequence is kept apart (`HardStarts::keeps_apart`), and the first sequence
/// whose masks LOSAT refuses (`HardMaskShape::of_scan`, at the place that the walk gives it),
/// after which the table is not complete (the search does not run). A sequence whose masks or
/// length cannot be read ends the walk without a finding (the search meets that read error first).
/// With a negative window (a search strategy's; the command line takes none) the search itself runs
/// on NCBI's one-thread table, in NCBI's order (BLASTP's `db_masked::neg_window_chunks`, BLASTX's
/// `search_db_masked.rs`): no sequence starts on a new table or is kept apart, and the walk only
/// finds the refusals.
fn protein_walk(
    db: &SeqDb,
    algo_id: i32,
    word: i32,
    window: i32,
    zero_words: bool,
) -> (HardStarts, Option<(u32, std::path::PathBuf, HardMaskShape)>) {
    let scan = HardScan::Protein {
        word,
        window,
        zero_words,
    };
    let carried = window < 0;
    let mut walk = NcbiWalk::new(word, window);
    let mut starts = HardStarts::default();
    let mut plan = crate::algorithm::common::db_mask_search::SubjectPlan::default();
    let mut chunks = Vec::new();
    let found = db
        .searched_sequences(algo_id, |ordinal, length, masks| {
            let masks = masks.read()?;
            if masks.is_empty() {
                if let Some(start) = walk.plain(length).filter(|_| !carried) {
                    starts.push(ordinal, start);
                }
                return Ok(None);
            }
            // The search's chunker (`db_mask_search::SubjectPlan`), so that the walk and the search
            // read the same chunks.
            plan.start_hard(masks, length);
            plan.hard_chunks(&mut chunks);
            let (start, reads_back) = walk.masked(length, &chunks);
            let (start, reads_back) = if carried {
                (None, false)
            } else {
                (start, reads_back)
            };
            if let Some(start) = start {
                starts.push(ordinal, start);
            } else if reads_back {
                starts.push_reads_back();
            }
            // The length is exact: never read.
            Ok(
                HardMaskShape::of_scan(
                    masks,
                    Some((length, length)),
                    &|| Some(length),
                    scan,
                    start,
                )
                .ok()
                .flatten(),
            )
        })
        .ok()
        .flatten();
    (starts, found)
}

/// The shortest translated subject searched for a word size in residues (three times the word
/// size plus two bases, NCBI's `min_subj_seq_length` in `blast_engine.c:1318-1331`).
fn translated_min_length(word: i32) -> usize {
    usize::try_from(word).unwrap_or(0) * 3 + 2
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276, 805-830
// Each frame maps nucleotide mask boundaries by dividing by 3, so two consecutive stored masks
// yield a negative frame chunk in every reading frame iff the first mask's floor-divided end
// exceeds the next mask's floor-divided start.
/// Whether a translated sequence with stored masks `masks` has a negative frame chunk (a walked
/// sequence: two consecutive masks whose frame-mapped end and start overlap).
pub(crate) fn translated_walked(masks: &[(u32, u32)]) -> bool {
    masks.windows(2).any(|pair| pair[0].1 / 3 > pair[1].0 / 3)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-264
/// Whether NCBI can cut a reading frame of a sequence of `letters` letters (`None`: not known) into
/// chunks.
fn chunked_frames(letters: Option<usize>) -> bool {
    letters.is_none_or(|letters| letters / 3 > crate::core::subject_split::MAX_DBSEQ_LEN)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276, 478-500, 804-855,
// 1318-1331, 1368-1369, 1429
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:40-66, 87-107, 162-173
/// The one-thread walk of a TBLASTN or TBLASTX search of `db` with `-db_hard_mask` (series NP,
/// M4b-3c part 2): runs only when the first pass of `ResolvedMask::check_losat_limits` finds a
/// walked sequence (`translated_walked`). Walks every searched sequence in database order with
/// exact nucleotide lengths (`SeqDb::searched_sequences`), checks the first-pass shapes and the
/// walk's refusals in order (`of_scan`, `WordPastEnd`, `NoChunkingWithOverlaps`), and records the
/// `HardStarts` for every walked or New sequence (approved exception 29: a sequence whose hits
/// would reach another sequence's entries runs on a table of its own at NCBI's offset where it
/// meets unwritten entries, else apart at `window + below_start`).
fn translated_walk(
    db: &SeqDb,
    algo_id: i32,
    word: i32,
    window: i32,
    zero_words: bool,
) -> (HardStarts, Option<(u32, std::path::PathBuf, HardMaskShape)>) {
    use crate::algorithm::common::translated_chunks::{frame_length, translated_db_mask_chunks};
    use crate::core::subject_split::complement_masks;
    const NCBI_FRAMES: [i8; 6] = [1, 2, 3, -1, -2, -3];

    let scan = HardScan::Translated {
        word,
        window,
        zero_words,
    };
    let min_length = translated_min_length(word);
    let carried = window < 0;
    let mut walk = NcbiWalk::new(word, window);
    let mut starts = HardStarts::default();
    let mut ranges = Vec::new();
    let mut split = HardSplitState::default();
    let mut items = Vec::new();

    let found = db
        .searched_sequences(algo_id, |ordinal, length, masks| {
            let masks = masks.read()?;
            if let Some(shape) =
                HardMaskShape::of_scan(masks, Some((length, length)), &|| Some(length), scan, None)
                    .ok()
                    .flatten()
            {
                return Ok(Some(shape));
            }
            if length < min_length {
                return Ok(None);
            }
            let walked = translated_walked(masks);
            complement_masks(masks, length, &mut ranges);
            let neg_first = frame_length(length, -1).unwrap_or(0);
            items.clear();
            let mut no_chunking: Option<(i8, u32, u32)> = None;
            for frame in NCBI_FRAMES {
                let Some(fl) = frame_length(length, frame) else {
                    continue;
                };
                let Ok(frame_chunks) =
                    translated_db_mask_chunks(&ranges, true, frame, fl, neg_first, &mut split)
                else {
                    return Ok(None);
                };
                for (chunk_idx, (chunk, _)) in frame_chunks.iter().enumerate() {
                    if walked && no_chunking.is_none() && chunk.full_range {
                        let mask_idx = chunk_idx.min(masks.len() - 1);
                        let (start, end) = if frame > 0 {
                            masks[mask_idx]
                        } else {
                            masks[masks.len() - 1 - mask_idx]
                        };
                        no_chunking = Some((frame, start, end));
                    }
                    items.push((fl, chunk.offset, chunk.ncbi_length));
                }
            }
            let step = walk.translated_masked(&items, zero_words);
            if let Some(offset) = step.word_past_end {
                return Ok(Some(HardMaskShape::WordPastEnd { offset }));
            }
            if let Some((frame, start, end)) = no_chunking {
                return Ok(Some(HardMaskShape::NoChunkingWithOverlaps {
                    frame,
                    start,
                    end,
                }));
            }
            if !carried {
                if let Some(start) = step.ncbi {
                    starts.push(ordinal, start);
                } else if walked {
                    let offset =
                        i32::try_from(i64::from(window) + step.below_start).unwrap_or(i32::MAX);
                    starts.push(
                        ordinal,
                        NcbiStart {
                            offset,
                            cleared: false,
                        },
                    );
                }
            }
            Ok(None)
        })
        .ok()
        .flatten();
    (starts, found)
}

#[cfg(test)]
#[path = "db_mask_tests.rs"]
mod db_mask_tests;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:447-448, 478-479
// The chunker is told whether the program's subjects are nucleotide; for a protein subject it
// takes no residual, so each chunk starts at its hard range's left.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-500 and 762-766 (cited
// at `blastp::blast_engine::x_soft_subject::x_for_each_hit`): the two-hit scan of a protein
// subject raises the end of its first range to its start, so it reads one word of a chunk shorter
// than a word, running past the chunk; the one-hit scan does not, and reads no word there.
/// The scan of a hard-masked search, which decides the chunks of its sequences and which of
/// their shapes LOSAT refuses (`HardMaskShape::of_scan`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HardScan {
    /// BLASTN: chunks from a multiple of `COMPRESSION_RATIO` (NCBI's `is_nucleotide`), whose scan
    /// reads words of `scanned_word` letters (the word size, or the discontiguous template's
    /// length).
    Nucleotide {
        /// The letters of a scanned word.
        scanned_word: usize,
        /// The letters before a sequence that a soft range may start at with the narrowest lookup
        /// word of the search (`blastn::coordination::narrowest_lookup_word`; 0 for a
        /// discontiguous template, whose scan starts at the range's left).
        lead: usize,
        /// `-ungapped`: the hits in a hard range are evaluated again on the unpacked letters.
        ungapped: bool,
        /// The two-hit window (0 or less: the one-hit search): how far past the sequence a soft
        /// range may end (`core::subject_split::ScanData::Packed`).
        window: i32,
    },
    /// blastp and blastx (protein subjects, series NP, M4b): chunks from their hard range's left
    /// (`residual` 0), in a search whose words have `word` letters and whose two-hit window is
    /// `window` (0: the one-hit search, `-window_size 0`). A mask that runs to the end after the
    /// chunk from the start (after empty masks at 0 too) is searched over that chunk alone, at
    /// every word (`HardMaskShape::TailMask` is never refused here: the same NCBI defect as
    /// BLASTN's [`TAIL_MASK_SEARCHED_WORD`] (PD-LOSAT-NCBI-DEFECTS exception 13), approved for
    /// these programs at every word as exception 21; the Owner's answer Q1 = B of M4b,
    /// 2026-11-21). Masks may overlap or nest, and be out of the order of their start (series NP,
    /// M4b-3b: the Owner's answer of 2026-11-21 on overlapping masks): every chunk is searched as
    /// NCBI searches it, those between overlapping masks of a negative length too, and the
    /// diagonal offset moves by each chunk's length plus the window
    /// (`algorithm::common::hard_chunk_walk::DiagonalWalk`); the one-hit scan reads no word of a
    /// chunk shorter than the word, the two-hit scan the one word at its start. Ranges longer than
    /// `MAX_DBSEQ_LEN` and out-of-order parts whose alignments overlap are merged across their
    /// overlap by `core::blast_hits::merge_subject_chunk_hsps` (`Blast_HSPListsMerge`, series NP,
    /// M4b-3d). Refused: a mask that ends before it starts (`HardMaskShape::Inverted`), a mask
    /// that ends past the sequence (`HardMaskShape::PastEnd`), a mask that runs to the end after
    /// the chunk from the start with masks stored after it
    /// `HardMaskShape::TailMaskWithLaterMasks`), masks out of order whose final chunk overlaps an
    /// earlier range across NCBI's out-of-bounds overlap read (`HardMaskShape::LastRangeOverlap`),
    /// and the one word of a chunk that runs past the sequence's sentinel where it can change a
    /// result (`HardMaskShape::WordPastEnd`). Chunks whose word hits would reach the diagonal entries of
    /// other sequences are searched with those entries out of reach (PD-LOSAT-NCBI-DEFECTS
    /// exception 29, the Owner's answer Q5 = B of M4b, 2026-11-22: `algorithm::common::
    /// hard_chunk_walk::DiagonalWalk::start`), and those whose hits meet entries that no sequence
    /// wrote in NCBI's one-thread search start on such a table at NCBI's offset (`algorithm::
    /// common::hard_chunk_walk::NcbiWalk`).
    Protein {
        /// The letters of a word.
        word: i32,
        /// The two-hit window (0: the one-hit search).
        window: i32,
        /// Whether the query's lookup table can hold a word with the residue 0, the sequence's
        /// sentinel byte (BLASTP: a query that holds the gap `-`; BLASTX never, its translation
        /// gives `X` for a codon with a gap): `common::hard_chunk_walk::DiagonalWalk::new`.
        zero_words: bool,
    },
    /// tblastn and tblastx (translated nucleotide subjects; series NP, M4b PR 2 and M4b-3c part 2):
    /// the complement of a sequence's stored masks is mapped to each of its six frames (dividing
    /// by 3, the minus frames reflected on frame -1's length; `common::translated_chunks::
    /// translated_frame_ranges`) and each frame is chunked as a protein subject (residual 0). Masks
    /// that overlap or nest in the order of their start are searched as NCBI searches them (every
    /// frame's chunk moves the diagonal table by its `Int4` length plus the window, a chunk shorter
    /// than the word gets its one word in the two-hit scan, and all six frames of a walked or New
    /// sequence run in order on one table); masks that end before they start or start before the
    /// start of an earlier mask stay refused (`HardMaskShape::Unsorted`), as do a mask ending past
    /// the sequence (`HardMaskShape::PastEnd`), a one word past a frame's sentinel when
    /// `zero_words` is true (`HardMaskShape::WordPastEnd`), and a walked sequence with a frame
    /// taking NCBI's no-chunking branch (`HardMaskShape::NoChunkingWithOverlaps`). A sequence whose
    /// hits would reach entries written by earlier sequences is searched on a table of its own
    /// (PD-LOSAT-NCBI-DEFECTS approved exception 29).
    /// For masks apart, `TailMask` read per frame (exception 21) and an empty first part before the
    /// no-chunking branch (exception 27) are searched as before. Both engines join the chunks of a
    /// frame longer than `MAX_DBSEQ_LEN` across their overlap, as for an unmasked subject. A
    /// sequence shorter than three times `word` plus two bases is not searched
    /// (NCBI's subject loop skips it), so it is never refused.
    Translated {
        /// The letters of a word.
        word: i32,
        /// The two-hit window (0: the one-hit search).
        window: i32,
        /// Whether the query's lookup table can hold a word with the residue 0, the frame's
        /// sentinel byte (TBLASTN: a query with `-` or a PSSM whose column 0 scores above
        /// `BLAST_SCORE_MIN`; TBLASTX never, its translation has no residue 0).
        zero_words: bool,
    },
}

/// [`first_past_scan`] of a searched sequence with the stored masks `masks`, whose length lies in
/// `bounds` (from the index, `None` where it does not say) or is `length()`: none where every mask
/// starts within the sequence and ends below `2^31` (every range that is scanned then lies in
/// `[0, L]`, in each frame in `[0, n + 1]`: its left is 0 or an end, its right a start or `L`)
/// and, in a sequence that is cut into chunks, the masks are in the order of their start and none
/// ends before it starts (only then can a range that is not its chunk's last end past the chunk, or
/// one that is not its first start before it), without reading the length past the index.
/// `mapped` reads `Volume::protein_mapped_bytes`, only for a protein whose masks do not decide so.
fn searched_past_scan(
    masks: &[(u32, u32)],
    bounds: Option<(usize, usize)>,
    length: &dyn Fn() -> Option<usize>,
    mapped: &dyn Fn() -> Option<(i64, i64)>,
    scan: HardScan,
    soft: bool,
    before: &mut dyn FnMut(PastScan),
) -> Option<PastScan> {
    let inside = |low: usize, high: usize| {
        masks
            .iter()
            .all(|&(start, end)| start as usize <= low && i32::try_from(end).is_ok())
            && (high <= crate::core::subject_split::MAX_DBSEQ_LEN || masks_in_start_order(masks))
    };
    if bounds.is_some_and(|(low, high)| inside(low, high)) {
        return None;
    }
    let letters = length()?;
    if inside(letters, letters) {
        return None;
    }
    let readable = match scan {
        HardScan::Protein { .. } => mapped()?,
        HardScan::Nucleotide { .. } | HardScan::Translated { .. } => ALL_READABLE,
    };
    first_past_scan(masks, letters, readable, scan, soft, before)
}

/// The `readable` of [`ScanData::Residues`] where no byte bounds the scan.
const ALL_READABLE: (i64, i64) = (i64::MIN, i64::MAX);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:252-308
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:808-830
// The ranges NCBI scans: a subject (or frame) of at most `MAX_DBSEQ_LEN` letters takes its soft
// ranges whole; a longer one is cut into chunks, each taking the ranges that meet it with only the
// first left and the last right cut to the chunk (`soft_chunk_cuts`, the translated programs'
// cut; BLASTP's `cut_chunk_soft_ranges` and BLASTN's `SubjectSplitState::next_chunk`
// select the same ranges at the same chunk offsets, multiples of `MAX_DBSEQ_LEN -
// DBSEQ_CHUNK_OVERLAP`, which is a multiple of `COMPRESSION_RATIO`; pinned by the tests
// `soft_chunks_follow_the_past_end_model_and_the_clamp` of both). A translated subject's frames
// take the complement mapped per strand (`translated_frame_ranges`). BLASTN's hard ranges are
// scanned whole (each chunk of a hard range reads within it).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:762-769
// The one-hit scan of a protein subject or a frame reads nothing of a chunk whose first range is
// shorter than a word, its later ranges included.
/// The first range that the scan of a sequence of `length` letters with the stored masks `masks`
/// reads past the sequence's letters ([`scan_reach`] is [`ScanReach::Past`]), in the order NCBI
/// scans them, for a search with `scan` and `-db_soft_mask` (`soft`) or `-db_hard_mask` (BLASTN
/// only: the protein and translated programs refuse every mask past the end, `PastEnd`).
/// `readable`: the bytes NCBI maps around a protein (`Volume::protein_mapped_bytes`). `before`
/// gets each range that is [`ScanReach::Before`]. A chunk of the one-hit scan whose first range is
/// scanned but holds no word once clipped, with a later range that does, is refused too: LOSAT's
/// scan, which tests the clipped range, would leave the later one out. So is a scanned range that
/// ends past its chunk's end inside the sequence (`ChunkSide::End`): NCBI cuts only the last
/// range of a chunk, and an inverted mask puts another one's end past it. In BLASTN, BLASTP and
/// BLASTX so is one that starts before its chunk (`ChunkSide::Start`): NCBI raises only the first
/// range of a chunk to its start, and with masks out of the order of their start a later one can
/// start before the chunk, where NCBI scans the letters at negative offsets of the chunk. TBLASTN
/// and TBLASTX scan them (`common::translated_chunks::scan_lead`).
pub(crate) fn first_past_scan(
    masks: &[(u32, u32)],
    length: usize,
    readable: (i64, i64),
    scan: HardScan,
    soft: bool,
    before: &mut dyn FnMut(PastScan),
) -> Option<PastScan> {
    use crate::algorithm::common::translated_chunks::{
        frame_length, soft_chunk_cuts, translated_frame_ranges, NCBI_FRAMES,
    };
    let one_hit = match scan {
        HardScan::Nucleotide { .. } => false,
        HardScan::Protein { window, .. } | HardScan::Translated { window, .. } => window <= 0,
    };
    let mut ranges = Vec::new();
    crate::core::subject_split::complement_masks(masks, length, &mut ranges);
    let mut first_in =
        |frame: Option<i8>, ranges: &[(i32, i32)], letters: usize, word: usize, data: ScanData| {
            let scanned = if soft {
                soft_chunk_cuts(ranges, letters).ok()?
            } else {
                let whole = ranges
                    .iter()
                    .map(|&(left, right)| (i64::from(left), i64::from(right)))
                    .collect();
                vec![(
                    crate::algorithm::common::translated_chunks::TranslatedChunk::new(0, letters),
                    whole,
                )]
            };
            for (chunk, ranges) in scanned {
                let chunk_end = chunk.offset + chunk.length;
                let last = ranges.len().saturating_sub(1);
                if one_hit {
                    let shorter = |letters: i64| letters < word as i64;
                    let clipped =
                        |&(left, right): &(i64, i64)| clipped_letters(left, right, letters);
                    let Some((first, later)) = ranges.split_first() else {
                        continue;
                    };
                    let &(left, right) = first;
                    if shorter(right - left) {
                        continue;
                    }
                    if shorter(clipped(first)) && later.iter().any(|range| !shorter(clipped(range)))
                    {
                        return Some(PastScan {
                            frame,
                            left,
                            right,
                            past_chunk: None,
                        });
                    }
                }
                for (index, (left, right)) in ranges.into_iter().enumerate() {
                    let range = PastScan {
                        frame,
                        left,
                        right,
                        past_chunk: None,
                    };
                    match scan_reach(left, right, word, data) {
                        ScanReach::Past => return Some(range),
                        ScanReach::Before => before(range),
                        ScanReach::Own | ScanReach::Clipped => {}
                    }
                    let side = if index < last && chunk_end < letters && right > chunk_end as i64 {
                        ChunkSide::End(chunk_end as i64)
                    } else if index > 0
                        && chunk.offset > 0
                        && left < chunk.offset as i64
                        && !matches!(scan, HardScan::Translated { .. })
                    {
                        ChunkSide::Start(chunk.offset as i64)
                    } else {
                        continue;
                    };
                    if right - left >= word as i64 {
                        return Some(PastScan {
                            past_chunk: Some(side),
                            ..range
                        });
                    }
                }
            }
            None
        };
    match scan {
        HardScan::Nucleotide {
            scanned_word,
            lead,
            ungapped,
            window,
        } => first_in(
            None,
            &ranges,
            length,
            scanned_word,
            ScanData::Packed {
                letters: length,
                lead: if soft { lead as i64 } else { 0 },
                past: if soft {
                    // (a word that starts past the last letter: `ScanData::Packed`'s `past`)
                    usize::try_from(window)
                        .unwrap_or(0)
                        .min(scanned_word.saturating_sub(1))
                } else if ungapped {
                    1
                } else {
                    4
                },
            },
        ),
        HardScan::Protein {
            word, zero_words, ..
        } => first_in(
            None,
            &ranges,
            length,
            usize::try_from(word).unwrap_or(0),
            ScanData::Residues {
                length,
                zero_words,
                readable,
            },
        ),
        HardScan::Translated {
            word, zero_words, ..
        } => {
            let word = usize::try_from(word).unwrap_or(0);
            // NCBI's subject loop skips a sequence shorter than three words plus two bases.
            if length < word.saturating_mul(3).saturating_add(2) {
                return None;
            }
            NCBI_FRAMES.iter().find_map(|&frame| {
                let letters = frame_length(length, frame)?;
                let frame_ranges = translated_frame_ranges(&ranges, frame, length / 3);
                // The frames lie one after another in NCBI's buffer; past the end sentinel of the
                // last one nothing is set.
                let readable = if frame == -3 {
                    (i64::MIN, letters as i64 + 1)
                } else {
                    ALL_READABLE
                };
                first_in(
                    Some(frame),
                    &frame_ranges,
                    letters,
                    word,
                    ScanData::Residues {
                        length: letters,
                        zero_words,
                        readable,
                    },
                )
            })
        }
    }
}

impl HardScan {
    /// NCBI's `is_nucleotide` of the chunks (`HardSplitState::start`): a translated subject's
    /// frames are chunked as protein subjects.
    fn nucleotide(self) -> bool {
        matches!(self, HardScan::Nucleotide { .. })
    }
}

/// A searched sequence's masks that `-db_hard_mask` refuses (`ResolvedMask::check_losat_limits`;
/// series NP, M4a-2b, ncbi-parity-20261019/M/m4a2/SURVEY.md §7.1-7.3): NCBI's hard chunks
/// (`s_GetNextSubjectChunk`, blast_engine.c:221-310) give no result that LOSAT can check for them.
/// The shapes are read off the chunks themselves (`core::subject_split::HardSplitState`, the
/// chunker that the search runs; review S1 of M4a-2b), except `Unsorted` and `Inverted`, checks of
/// the stored masks. The first shape is refused only in BLASTN at a scanned word below
/// [`TAIL_MASK_SEARCHED_WORD`] (blastn-short): at that word and above, and at every word in the
/// protein and translated programs, LOSAT searches it over the chunk before the mask, an approved
/// NCBI defect (series NP, M4a-2c: the Owner's answer of 2026-11-15 to question Q1; M4b-3: the
/// Owner's answers of 2026-11-21 to questions Q1 and Q2 of M4b).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HardMaskShape {
    /// The mask `[start, end)` runs to the subject's end after a chunk from the subject's start
    /// (only empty masks at 0 before it), which takes NCBI's "no chunking" branch and so scans
    /// the full range past the chunk, in a subject that the scan reads a word of, at a scanned
    /// word below [`TAIL_MASK_SEARCHED_WORD`] (BLASTN only).
    TailMask { start: u32, end: u32 },
    /// A mask that ends before it starts, or that starts before the end of the mask before it in
    /// BLASTN (`HardScan::Nucleotide`), or before the start of the mask before it in TBLASTN and
    /// TBLASTX (`HardScan::Translated`: masks that overlap or nest in the order of their start are
    /// searched, while masks out of start order fail NCBI's partial-fetch slice scan and merge;
    /// the protein programs, `HardScan::Protein`, refuse only an inverted mask before the chunks:
    /// `HardMaskShape::Inverted`).
    Unsorted {
        before: (u32, u32),
        mask: (u32, u32),
    },
    /// The last mask `[start, end)`, after which the subject's final chunk (one chunk for the
    /// last hard range) starts before the end of an earlier chunk of another hard range, both
    /// chunks scanning a word (so both can hold HSPs): the mask is shorter than the `end % 4`
    /// letters that the final chunk starts with, and the overlap that NCBI reads past its list of
    /// ranges decides which of the final chunk's HSPs merge with the earlier chunk's across the
    /// mask.
    ShortLastMask { start: u32, end: u32 },
    /// A mask `[start, end)` that ends past the sequence's `length` letters, in a protein program
    /// (`HardScan::Protein`; series NP, M4b; review L1 of PR 1) or a translated one
    /// (`HardScan::Translated`, PR 2: `length` bases). makeblastdb does not write such
    /// a mask (it refuses one, writedb_impl.cpp:1376-1384), so only a database written by another
    /// tool, or a damaged one, has it; where such a mask starts past the end, NCBI's chunk before
    /// it runs past the sequence's letters (blast_engine.c:254-258).
    PastEnd { start: u32, end: u32, length: usize },
    /// A chunk at `offset` shorter than the word, of a two-hit search in a protein or translated
    /// program (`HardScan::Protein`, `HardScan::Translated`), whose one word runs past the
    /// sequence's or frame's sentinel where its hits can change a result
    /// (`algorithm::common::hard_chunk_walk::DiagonalWalk::word_past_end`).
    WordPastEnd { offset: usize },
    /// A mask `[start, end)` that ends before it starts, in a protein program
    /// (`HardScan::Protein`; series NP, M4b-3b). makeblastdb does not write such a mask (it
    /// refuses one, writedb_impl.cpp:1376-1384), so only a database written by another tool, or a
    /// damaged one, has it.
    Inverted { start: u32, end: u32 },
    /// A mask `[start, end)` that runs to the end after the chunk from the start, with masks
    /// stored after it, in a protein program (`HardScan::Protein`; series NP, M4b-3b, review L1):
    /// NCBI's chunk loop ends at that chunk (its "no chunking" branch scans the full range past
    /// it, PD-LOSAT-NCBI-DEFECTS exception 21) and never applies the later masks in its search,
    /// while its alignments read their letters as masked (probe of M/m4b3b/probe/fix1: rows that
    /// differ from those of the masks without the later one, and searches that never end in the
    /// one-hit search). Exception 21 defines LOSAT's result of a tail mask by the input with that
    /// mask one letter shorter, whose chunks differ here, so no near input defines it.
    TailMaskWithLaterMasks { start: u32, end: u32 },
    /// Masks out of order (`mask` after `before`) in a protein program (`HardScan::Protein`,
    /// series NP, M4b-3d) where the subject's final chunk (after which NCBI reads
    /// `backup.hard_ranges[num_hard_ranges].left` one slot past its list, blast_engine.c:579-580)
    /// scans a word and starts before the end of an earlier chunk from another hard range that
    /// also scans a word, so that out-of-bounds read decides whether their alignments merge across
    /// the mask (same boundary as BLASTN's [`HardMaskShape::ShortLastMask`], decision B-d).
    /// Merges within the final range itself (a final range longer than `MAX_DBSEQ_LEN`) are kept
    /// with `DBSEQ_CHUNK_OVERLAP`.
    LastRangeOverlap {
        before: (u32, u32),
        mask: (u32, u32),
    },
    /// A walked translated sequence (`HardScan::Translated` with overlapping masks giving a
    /// negative frame chunk) one of whose reading frames has a chunk taking NCBI's no-chunking
    /// branch (`HardChunk::full_range`), which scans the whole frame past the later masks
    /// (exceptions 21 and 27 define a result only for masks apart).
    NoChunkingWithOverlaps { frame: i8, start: u32, end: u32 },
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:264-268 (cited at
// `core::subject_split::HardSplitState::next_chunk`)
/// The shortest scanned word (the word size, or the discontiguous template's length) at which
/// `-db_hard_mask` searches a sequence of the shape [`HardMaskShape::TailMask`] instead of refusing
/// it: over the chunk before the mask alone, scanned from its start as NCBI scans its other hard
/// chunks (`core::subject_split::HardSplitState::next_chunk`). An approved NCBI defect
/// (PD-LOSAT-NCBI-DEFECTS exception 13, version 1.35; the Owner's decision of 2026-11-15, 「M4a
/// Q1=B」; series NP, M4a-2c): NCBI BLAST+ 2.17.0 takes the "no chunking" branch for that chunk,
/// so it scans the subject's stored letters over the full range (its soft ranges,
/// blast_engine.c:162-164), the masked ones included, while its extensions and its interval tree
/// take the chunk's length (blast_gapalign.c:3830-3831). In the 900 runs of the Owner's question
/// at words of 11 and more (megablast, blastn, dc-megablast) its output was the same as for the
/// input with the mask one letter shorter, which its normal chunks search, while at blastn-short's
/// 7 it differed in 29 of 300 runs and crashed in 71, so the refusal stays below this word. At 11
/// and more NCBI can still add a row from a word across the mask's start, lose the hits of the
/// subject it searches next on the diagonals of the masked words (its diagonal table is left
/// beyond the offset that `Blast_ExtendWordExit` moves on by the chunk's length; with threads
/// which subject comes next varies by run), or run out of memory in its interval tree and crash.
/// LOSAT's traceback reads the whole mask as `B`, as NCBI's does; everywhere else LOSAT gives
/// what NCBI's normal chunks give for the near input (the exception's text). The protein and
/// translated programs search the shape at every word (`HardScan::Protein`, `HardScan::Translated`;
/// PD-LOSAT-NCBI-DEFECTS exception 21, the Owner's answers Q1 = B and Q2 = B of M4b, 2026-11-21:
/// NCBI BLAST+ 2.17.0 crashes on some of these sequences and gives rows that differ from the near
/// input's on others, in tblastx the same row many times, M/m4b/SURVEY.md §4).
pub const TAIL_MASK_SEARCHED_WORD: usize = 11;

impl HardMaskShape {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276 and 579-584
    // (cited at `core::subject_split::HardSplitState::next_chunk`): the chunks, the "no
    // chunking" branch, and the overlap after each chunk, read one range past the list after the
    // last one.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1668
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1354, 1368-1370
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:493-500, 565
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2873-2911, 2956
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1527-1537
    // (cited at blastn's `database::mask_hard_letters`): the partial fetch's slices are masked by
    // a scan that assumes sorted masks.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:233-242
    // A protein database is never fetched in part.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1326-1333
    /// The shape of the stored masks `masks` (`[start, end)`, as stored, not empty) of a sequence
    /// whose length `length` gives, that `-db_hard_mask` refuses in a search whose scan is `scan`
    /// (in the protein programs where the search starts it: on a new table at `ncbi`, else
    /// after sequences whose entries do not reach it, `algorithm::common::hard_chunk_walk::
    /// NcbiWalk`)
    /// (BLASTN's `HardScan::Nucleotide`, whose words have `scanned_word` letters: the word size,
    /// or the discontiguous template's length), or
    /// `None`; `Err(())` when the length cannot be read (`SeqDb::first_searched_masks`). With
    /// `bounds`, the lowest and highest length that the index gives (`Volume::
    /// nucleotide_length_bounds`; the sequence's length is one of the four), `length` is read
    /// only where the masks end at or after the lowest (a mask that may run to the end) or the
    /// shapes at the two ends differ (review 2 S4 of M4a-2b). With every mask ending before
    /// the lowest, the chunks of the ranges before the last are the same at every length, no
    /// chunk shorter than the sequence takes the "no chunking" branch, and the last range gives
    /// `ShortLastMask` only while it is one chunk (fewer letters; after a full chunk of its own
    /// range its final chunk starts past every other range's chunks) and that chunk scans a
    /// word (more letters): the two conditions change within the bounds' three letters only for
    /// a word of more than `MAX_DBSEQ_LEN - 6` letters, and BLASTN's words have at most
    /// `DBSEQ_CHUNK_OVERLAP` (blast_options.c:1326-1333; templates 16 to 21), so the shape at
    /// both ends is the shape at every length between them:
    /// - masks out of order (a check of the masks, before the chunks): hard ranges that go back
    ///   (negative chunk lengths, which move the diagonal offset back) and slices that NCBI's
    ///   partial fetch masks by a scan of sorted masks (§7.2); in the protein programs, which
    ///   NCBI never fetches in part (seqsrc_seqdb.cpp:233-242), only a mask that ends before it
    ///   starts (`Inverted`), with out-of-order chunks merged across their overlap (series NP,
    ///   M4b-3d);
    /// - else the sequence's chunks (`HardSplitState` on the complement of the masks, the
    ///   search's own chunker, with `DBSEQ_CHUNK_OVERLAP`): a chunk that takes the "no chunking"
    ///   branch while it is shorter than the sequence (so a mask with letters follows it) scans
    ///   the full range `[0, length)` past the chunk, which reads a word when `length >=
    ///   scanned_word` (`min_subj_seq_length` is 1 for BLASTN, so every subject is scanned):
    ///   NCBI reads seeds past the chunk (§7.1: rows of the input with the mask one letter
    ///   shorter, rows of its own, or a crash; PD-LOSAT-NCBI-DEFECTS exception 13), refused at a
    ///   `scanned_word` below [`TAIL_MASK_SEARCHED_WORD`] (at that word and above LOSAT scans the
    ///   chunk alone, the approved NCBI defect; the chunk is the sequence's last, so the next rule
    ///   never reads it);
    /// - the final chunk, after which NCBI reads the overlap one range past the list (another
    ///   sequence's mask end, or unset memory, §7.3), where that overlap can decide a merge: the
    ///   final chunk scans a word (else its list is empty and NCBI goes on to the next chunk
    ///   before it reads the overlap, blast_engine.c:500, 565), and an earlier chunk of another
    ///   hard range that scans a word ends after the final chunk's offset (its HSPs can then end
    ///   there, the merge's `hspcnt1`; a chunk that scans no word holds none, review 2 F1). A
    ///   chunk's scan reads a word when its range `[residual, length)` (the full range in the
    ///   "no chunking" branch) holds `scanned_word` letters (`s_DetermineScanningOffsets`). Where
    ///   only full chunks of the final chunk's own long range (a last range over
    ///   `MAX_DBSEQ_LEN` letters) end after its offset, the merge is within the range and
    ///   LOSAT's overlap (`dbseq_chunk_overlap`) is kept, as the unmasked search keeps it
    ///   (decision B-d).
    ///
    /// The protein programs' scan (`HardScan::Protein`, series NP, M4b) has chunks that start at
    /// their range's left, so that `ShortLastMask` (a residual before the final chunk's range)
    /// never occurs, a mask that runs to the end after the chunk from the start is searched over
    /// that chunk (series NP, M4b-3), a mask that ends past the sequence is `PastEnd` (before its
    /// chunks: NCBI's chunk before a mask that starts past the end reads past the sequence),
    /// ranges longer than `MAX_DBSEQ_LEN` and overlapping out-of-order chunks are merged across
    /// their overlap (series NP, M4b-3d) except where the final chunk (`overlap_past_list`) starts
    /// before the end of an earlier range (`LastRangeOverlap`, same boundary as BLASTN decision
    /// B-d), and the walk of the chunks' diagonal offsets gives
    /// `WordPastEnd` (series NP, M4b-3b, `HardMaskShape::of_protein_chunks`). Its shape is read at
    /// the sequence's length only, which
    /// a protein database's index gives exactly (`SeqDb::first_searched_masks`): whether the one
    /// word of a short chunk near the end covers the sentinel changes with the length.
    pub fn of_scan(
        masks: &[(u32, u32)],
        bounds: Option<(usize, usize)>,
        length: &dyn Fn() -> Option<usize>,
        scan: HardScan,
        ncbi: Option<NcbiStart>,
    ) -> Result<Option<HardMaskShape>, ()> {
        if masks.is_empty() {
            return Ok(None);
        }
        // The protein programs search masks in any order that end where they start or after, the
        // order read off their chunks (`of_protein_chunks`); TBLASTN and TBLASTX accept masks in
        // the order of their start (overlapping or nested included) and refuse masks out of start
        // order or inverted; BLASTN needs the masks apart and sorted.
        if matches!(scan, HardScan::Protein { .. }) {
            if let Some(&(start, end)) = masks.iter().find(|&&(start, end)| end < start) {
                return Ok(Some(HardMaskShape::Inverted { start, end }));
            }
        } else {
            let start_order_only = matches!(scan, HardScan::Translated { .. });
            let mut before: Option<(u32, u32)> = None;
            for &mask in masks {
                let out_of_order = before.is_some_and(|(start, end)| {
                    mask.0 < if start_order_only { start } else { end }
                });
                if mask.1 < mask.0 || out_of_order {
                    return Ok(Some(HardMaskShape::Unsorted {
                        before: before.unwrap_or(mask),
                        mask,
                    }));
                }
                before = Some(mask);
            }
        }
        if let HardScan::Translated { word, .. } = scan {
            // Only a mask that ends past the sequence is refused here (`HardMaskShape::of_frames`;
            // overlapping masks may nest, so the last mask need not have the largest end): where
            // every mask ends at or before the shortest length within the bounds none does, and
            // the length is not read.
            let max_end = masks
                .iter()
                .map(|&(_, end)| end as usize)
                .max()
                .unwrap_or(0);
            if bounds.is_some_and(|(low, _)| max_end <= low) {
                return Ok(None);
            }
            let length = length().ok_or(())?;
            return Ok(Self::of_frames(masks, length, translated_min_length(word)));
        }
        let mut split = HardSplitState::default();
        split.ranges.reserve(masks.len() + 1);
        if matches!(scan, HardScan::Protein { .. }) {
            // The exact length, from the index or read.
            let length = match bounds {
                Some((low, high)) if low == high => low,
                _ => length().ok_or(())?,
            };
            return Ok(Self::of_chunks(masks, length, scan, ncbi, &mut split));
        }
        let last_end = masks[masks.len() - 1].1 as usize;
        if let Some((low, high)) = bounds.filter(|&(low, _)| last_end < low) {
            let shape = Self::of_chunks(masks, low, scan, ncbi, &mut split);
            if Self::of_chunks(masks, high, scan, ncbi, &mut split) == shape {
                return Ok(shape);
            }
        }
        let length = length().ok_or(())?;
        Ok(Self::of_chunks(masks, length, scan, ncbi, &mut split))
    }

    /// The shape of the masks `masks` of a sequence of `length` letters (sorted and apart except in
    /// a protein program, where the search starts it on a new table at `ncbi`, or not), read off
    /// its chunks (`HardMaskShape::of_scan`); `split` is the chunker, whose buffer of ranges is
    /// reused.
    fn of_chunks(
        masks: &[(u32, u32)],
        length: usize,
        scan: HardScan,
        ncbi: Option<NcbiStart>,
        split: &mut HardSplitState,
    ) -> Option<HardMaskShape> {
        use crate::algorithm::common::hard_chunk_walk::DiagonalWalk;
        use crate::core::subject_split::{complement_masks, HardChunk, DBSEQ_CHUNK_OVERLAP};
        let protein = matches!(scan, HardScan::Protein { .. });
        if protein {
            if let Some(&(start, end)) = masks.iter().find(|&&(_, end)| end as usize > length) {
                return Some(HardMaskShape::PastEnd { start, end, length });
            }
        }
        let mut ranges = std::mem::take(&mut split.ranges);
        complement_masks(masks, length, &mut ranges);
        split.start(length, ranges, scan.nucleotide());
        let (scanned_word, tail_refused) = match scan {
            HardScan::Nucleotide { scanned_word, .. } => {
                (scanned_word, scanned_word < TAIL_MASK_SEARCHED_WORD)
            }
            HardScan::Protein {
                word,
                window,
                zero_words,
            } => {
                let walk = DiagonalWalk::new(word, window, length, zero_words);
                return Self::of_protein_chunks(masks, length, word, walk, ncbi, split);
            }
            HardScan::Translated { .. } => (0, false),
        };
        let scans_word = |chunk: &HardChunk| {
            if chunk.full_range {
                length >= scanned_word
            } else {
                chunk.letters().saturating_sub(chunk.residual) >= scanned_word
            }
        };
        // The farthest end of the chunks that scan a word: of the ranges before the chunk's
        // range, and of the chunk's own range so far.
        let (mut before_range, mut in_range, mut range) = (0usize, 0usize, 0usize);
        while let Some(chunk) = split.next_chunk(DBSEQ_CHUNK_OVERLAP) {
            if chunk.range != range {
                (before_range, in_range, range) = (before_range.max(in_range), 0, chunk.range);
            }
            let scans = scans_word(&chunk);
            // The chunk's range ends where the mask of the same index starts.
            if chunk.full_range && chunk.letters() < length && scans && tail_refused {
                let (start, end) = masks[chunk.range];
                return Some(HardMaskShape::TailMask { start, end });
            }
            if chunk.overlap_past_list && scans && before_range > chunk.offset {
                let (start, end) = masks[chunk.range - 1];
                return Some(HardMaskShape::ShortLastMask { start, end });
            }
            if scans {
                in_range = in_range.max(chunk.offset + chunk.letters());
            }
        }
        None
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276, 579-584
    // (cited at `core::subject_split::HardSplitState::next_chunk`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:40-66, 87-107, 110-155,
    // 162-173 (cited at `algorithm::common::hard_chunk_walk::DiagonalWalk`): a thread's table is
    // made with its entries 0 and its offset the window, a clear sets every entry to the window
    // less than 0, and the exit of each chunk's word finder moves the offset.
    /// The shape of a protein program's chunks of a sequence of `length` letters (`split`, started
    /// on the hard ranges of its masks `masks`), walked with `walk` (a new walk of the search's
    /// word and window) from where the search starts it (`ncbi`: on a new table at NCBI's
    /// one-thread offset, `NcbiWalk`): refused where the chunk from the start before a mask that
    /// runs to the end has masks stored after that mask (`TailMaskWithLaterMasks`), where the
    /// final chunk (`overlap_past_list`) scans a word and starts before the end of an earlier
    /// chunk from another hard range (`LastRangeOverlap`, same boundary as BLASTN's decision B-d;
    /// merges within a final range longer than `MAX_DBSEQ_LEN` are kept with
    /// `DBSEQ_CHUNK_OVERLAP`), else by the walk of their diagonal offsets that the search runs
    /// (`DiagonalWalk`) where the one word of a short chunk runs past its sentinel with an effect
    /// (`WordPastEnd`; on a new table the walk starts after its entries, which a chunk below the
    /// start can meet, `DiagonalWalk::start_on_ncbi_table`; other sequences' entries never reach
    /// the hits of the others, `DiagonalWalk::start_after_others`).
    fn of_protein_chunks(
        masks: &[(u32, u32)],
        length: usize,
        word: i32,
        mut walk: crate::algorithm::common::hard_chunk_walk::DiagonalWalk,
        ncbi: Option<NcbiStart>,
        split: &mut HardSplitState,
    ) -> Option<HardMaskShape> {
        use crate::core::subject_split::DBSEQ_CHUNK_OVERLAP;
        if let Some(start) = ncbi {
            walk.start_on_ncbi_table(start);
        }
        // The farthest end of earlier ranges' chunks that scan a word (`before_range`, with the
        // index of the mask that ended that range), and of the current range's chunks so far
        // (`in_range`). Only earlier ranges trigger `LastRangeOverlap` on the final chunk: merges
        // within a final range longer than `MAX_DBSEQ_LEN` keep `DBSEQ_CHUNK_OVERLAP`, matching
        // BLASTN decision B-d (`of_chunks`).
        let mut before_range: Option<(usize, usize)> = None;
        let (mut in_range, mut range) = (0usize, 0usize);
        while let Some(chunk) = split.next_chunk(DBSEQ_CHUNK_OVERLAP) {
            if chunk.range != range {
                if in_range > 0 && before_range.is_none_or(|(end, _)| in_range > end) {
                    before_range = Some((in_range, range));
                }
                in_range = 0;
                range = chunk.range;
            }
            // The chunk's range ends where the mask of the same index starts: a mask that runs to
            // the end, after which the loop ends.
            if chunk.full_range && chunk.letters() < length && chunk.range + 1 < masks.len() {
                let (start, end) = masks[chunk.range];
                return Some(HardMaskShape::TailMaskWithLaterMasks { start, end });
            }
            if chunk.length >= word {
                if chunk.overlap_past_list {
                    if let Some((held_end, held_range)) = before_range {
                        if held_end > chunk.offset {
                            return Some(HardMaskShape::LastRangeOverlap {
                                before: masks[held_range],
                                mask: masks[chunk.range - 1],
                            });
                        }
                    }
                }
                in_range = in_range.max(chunk.offset + chunk.letters());
            }
            walk.chunk(chunk.offset, chunk.length);
        }
        walk.word_past_end()
            .map(|offset| HardMaskShape::WordPastEnd { offset })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:254-258 (cited at
    // `HardMaskShape::PastEnd`)
    /// The refused shape of the sorted masks `masks` of a translated subject of `length` bases
    /// (`HardScan::Translated`): a mask that ends past the sequence (`PastEnd`), in a sequence that
    /// the search reads (`min_length` bases or more). Every other shape of sorted masks is
    /// searched as its frames' chunks give it (`common::translated_chunks::
    /// translated_db_mask_chunks`): a frame's first part that NCBI's "no chunking" branch scans
    /// past (exception 21, series NP, M4b-3) and one after an empty first part, on which NCBI
    /// crashes (exception 27, M4b-3c).
    fn of_frames(masks: &[(u32, u32)], length: usize, min_length: usize) -> Option<HardMaskShape> {
        if length < min_length {
            return None;
        }
        // Masks are in start order but may overlap or nest, so scan all ends for one past the
        // sequence. Past the sequence, its nucleotide range would be inverted.
        masks
            .iter()
            .find(|&&(_, end)| end as usize > length)
            .map(|&(start, end)| HardMaskShape::PastEnd { start, end, length })
    }

    /// The refusal's words for the shape.
    pub fn text(&self) -> String {
        match *self {
            HardMaskShape::TailMask { start, end } => format!(
                "has a mask, [{start}, {end}), running to its end after the chunk from its \
                 start, for which NCBI BLAST+ 2.17.0 scans the masked letters past that chunk \
                 while it extends within the chunk (at a word of fewer than \
                 {TAIL_MASK_SEARCHED_WORD} letters: rows that differ from a near input's, or a \
                 crash)"
            ),
            HardMaskShape::Unsorted { before, mask } => format!(
                "has masks out of order ([{}, {}) after [{}, {})), whose hard masking NCBI BLAST+ \
                 2.17.0 ties to the slices of its partial fetch",
                mask.0, mask.1, before.0, before.1
            ),
            HardMaskShape::ShortLastMask { start, end } => format!(
                "has a last mask, [{start}, {end}), shorter than the {} letters before its end \
                 that the last chunk starts with, after which NCBI BLAST+ 2.17.0 merges that \
                 chunk's alignments with an earlier chunk's by an overlap read past its list of \
                 ranges",
                end % 4
            ),
            HardMaskShape::PastEnd { start, end, length } => format!(
                "has a mask, [{start}, {end}), ending past its {length} letters, which \
                 makeblastdb does not write (NCBI BLAST+ 2.17.0's chunk before a mask that \
                 starts past the end reads past the sequence)"
            ),
            HardMaskShape::WordPastEnd { offset } => format!(
                "has a part between masks at {offset} shorter than the word, whose one word NCBI \
                 BLAST+ 2.17.0 reads past the sequence's end, from the next sequence's letters, \
                 where its hits can change the rows"
            ),
            HardMaskShape::Inverted { start, end } => format!(
                "has a mask, [{start}, {end}), that ends before it starts, which makeblastdb does \
                 not write"
            ),
            HardMaskShape::TailMaskWithLaterMasks { start, end } => format!(
                "has a mask, [{start}, {end}), running to its end after the part from its start, \
                 and masks stored after it, which NCBI BLAST+ 2.17.0 does not apply when it \
                 searches that part past its end but applies to the letters of its alignments"
            ),
            HardMaskShape::LastRangeOverlap { before, mask } => format!(
                "has masks out of order ([{}, {}) after [{}, {})), whose final part starts \
                 before the end of an earlier part from another range, after which NCBI BLAST+ \
                 2.17.0 merges alignments across an overlap read past its list of ranges",
                mask.0, mask.1, before.0, before.1
            ),
            HardMaskShape::NoChunkingWithOverlaps { frame, start, end } => format!(
                "has masks that overlap and reading frame {frame}'s part from its start running \
                 to the frame's end at the mask [{start}, {end}), which NCBI BLAST+ 2.17.0 \
                 searches as the whole frame past the later masks"
            ),
        }
    }
}
