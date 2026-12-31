//! `-use_index true` of a megablast search of a database: NCBI's loader of the MegaBLAST
//! database index (`CSetupFactory::InitializeMegablastDbIndex`, `DbIndexInit`), before the
//! formatter.
//!
//! NCBI looks for a new-style index first (the `-db` value: a super header `<volume>.shd` and
//! index volumes `<volume>.NN.idx` beside each database volume, `CIndexedDb_New`), then for an
//! old-style one (`-index_name`, or the `-db` value when the new style failed: index volumes
//! `<name>.NN.idx`, `CIndexedDb_Old`), and checks the word size against the first index volume
//! (`s_CheckMinWordSize`). Its error lines about the volumes it skips come first; when no index
//! loads, the first volume's header does not read, or the word size is below the index's, it
//! warns that the index will not be used and searches as without `-use_index` (it installs the
//! indexed search only while `-use_index` still holds), which LOSAT does with NCBI's bytes. When
//! an index loads, NCBI searches with it, as LOSAT does (`mb_index_seeds`, line RG items D5b-2
//! and D5b-3: also an index of only some database volumes, whose other volumes the search scans,
//! and the two-hit search; with `-db_hard_mask` the seeds placed into the hard ranges, item D5b-5,
//! the Owner's answer C to Q-HARDIDX), and LOSAT refuses the index files whose reading NCBI leaves
//! undefined or crashes on.

use std::ops::Range;
use std::path::Path;
use std::sync::Arc;

use anyhow::Result;

use super::database::BlastnDatabase;
use crate::algorithm::blastn::args::BlastnArgs;
use crate::blastinput::ncbi_environment::PathRules;
use crate::dbindex::format::{volume_name, Header, LoadedSuperHeader, SuperHeader, VolumeOids};
use crate::dbindex::search::{IndexedVolume, LoadedIndex};
use crate::dbindex::volume::{IndexVolume, Unread};
use crate::ncbi_app::files::LineEnds;
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::diag_log::{ERROR, WARNING};
use crate::seqdb::alias::volume_order;

/// What `-use_index true` gives the search (`megablast_index`).
#[derive(Debug)]
pub(super) enum MegablastIndex {
    /// NCBI searches without an index: it was not asked for, or none was used (after NCBI's
    /// warning).
    NotUsed,
    /// NCBI searches with an index that LOSAT does not search with, or reads one in a way that
    /// leaves its result undefined: LOSAT's refusal, the text after `-use_index true with `.
    Refused(String),
    /// NCBI searches with this index (`GetMBIndexLoaded`).
    Used(Arc<LoadedIndex>),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:2619-2632 (cited at
// `report::archive::options::algorithm_options`)
/// The program options of a search with an index: `CMbIndexArgs` set `ForceMbIndex` TRUE, which
/// stays when the index loads (the archive and the search strategy record FALSE for an index
/// that does not load, `algorithm_options`); set in the run's options handle, which the archive
/// and the search strategy share, before the batches.
pub(super) fn note_index_use(
    archive: Option<&crate::report::archive::ArchiveHandle>,
    strategy: Option<&crate::report::archive::strategy::StrategyExport>,
) -> Result<()> {
    let options = match (archive, strategy) {
        (Some(handle), _) => handle.options(),
        (None, Some(strategy)) => strategy.options(),
        (None, None) => return Ok(()),
    };
    options.set_search_sets(
        vec![crate::report::archive::options::Param::new(
            crate::report::archive::fields::FORCE_MB_INDEX,
            crate::report::archive::options::ParamValue::Boolean(true),
        )],
        Vec::new(),
        Vec::new(),
    )
}

/// LOSAT's refusal `-use_index true with {what}`, naming `program` (the running application's,
/// `BlastnArgs::app`).
pub(super) fn refusal(what: &str, program: &str) -> anyhow::Error {
    anyhow::anyhow!("-use_index true with {what} is not supported by LOSAT's {program}")
}

impl MegablastIndex {
    /// The index that the search uses, or LOSAT's refusal of a search that NCBI runs with an
    /// index LOSAT does not search with (the loader's refusals). With `-db_hard_mask` the search
    /// places the index's seeds into the hard ranges (`mb_index_seeds::HardSeeds`; item D5b-5,
    /// the Owner's answer C to Q-HARDIDX). The refusal names `program`.
    pub(super) fn check(&self, program: &str) -> Result<Option<Arc<LoadedIndex>>> {
        match self {
            Self::NotUsed => Ok(None),
            Self::Refused(what) => Err(refusal(what, program)),
            Self::Used(index) => Ok(Some(Arc::clone(index))),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:216-221
// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:429-463
/// `-use_index true` of a megablast search of `-db` (`BlastnArgs::megablast_index_name`): NCBI's
/// loader, its error lines (`ERR_POST` at the error level) and its warning when it uses no index, each
/// one diagnostic (the archive saves each as one message, the warnings with code 1 and the error
/// lines with code 2). With a template (`-template_type` and `-template_length`, which require
/// each other) NCBI looks for no index.
pub(super) fn megablast_index(
    args: &BlastnArgs,
    database: &BlastnDatabase,
    diagnostics: &mut (dyn std::io::Write + Send),
) -> Result<MegablastIndex> {
    let Some((index_name, old_style)) = args.megablast_index_name() else {
        return Ok(MegablastIndex::NotUsed);
    };
    let (posts, result) = if args.template_length.is_some() {
        let text = "Database indexing is not available for discontiguous searches.";
        (Vec::new(), Init::NotUsed(text.as_bytes().to_vec()))
    } else {
        let word_size = crate::algorithm::blastn::coordination::determine_effective_word_size(args);
        let mut loader = Loader {
            database,
            posts: Vec::new(),
            text_mode: LineEnds::HOST,
        };
        let result = loader.db_index_init(&index_name, old_style, word_size);
        (loader.posts, result)
    };
    let index = match result {
        Init::NotUsed(text) => Err(text),
        Init::Used(loaded) => match loaded.into_index(database) {
            Ok(index) => Ok(index),
            Err(Unused::Refused(what)) => return Ok(MegablastIndex::Refused(what)),
            Err(Unused::OtherSequences) => Err(OTHER_SEQUENCES.to_vec()),
        },
        Init::Refused(what) => return Ok(MegablastIndex::Refused(what)),
    };
    for post in posts {
        let mut error = |text: &[u8]| {
            let line = [
                format!("Error: [{}] ", args.app().ncbi_name()).as_bytes(),
                text,
                b"\n",
            ]
            .concat();
            write_post(args, diagnostics, ERROR, &line)
        };
        match post {
            Post::Line(text) => error(&text)?,
            Post::Gaps(from, to) => {
                for j in from..to {
                    error(format!("Index volume {j} not resolved.").as_bytes())?;
                }
            }
        }
    }
    let text = match index {
        Ok(index) => return Ok(MegablastIndex::Used(Arc::new(index))),
        Err(text) => text,
    };
    // The warning that `ERR_POST_EX` posts (code 1, subcode 1): `errstr`, then
    // " Database index will not be used.".
    let warning = [
        format!("Warning: (1.1) [{}] ", args.app().ncbi_name()).as_bytes(),
        &text,
        b" Database index will not be used.\n",
    ]
    .concat();
    write_post(args, diagnostics, WARNING, &warning)?;
    Ok(MegablastIndex::NotUsed)
}

/// Writes NCBI's post `text` (of `severity`) in LOSAT's words, one message of the archive.
fn write_post(
    args: &BlastnArgs,
    diagnostics: &mut (dyn std::io::Write + Send),
    severity: i32,
    text: &[u8],
) -> Result<()> {
    let text = crate::wording::losat_bytes(text);
    match &args.archive {
        Some(handle) => handle.write_post(diagnostics, severity, &text)?,
        None => diagnostics.write_all(&text)?,
    }
    Ok(())
}

/// What `DbIndexInit` returns.
enum Init {
    /// NCBI's text of why no index is used (`errstr`, NCBI's words).
    NotUsed(Vec<u8>),
    /// NCBI searches with this index.
    Used(Loaded),
    /// NCBI's reading of the index is undefined, or it crashes: LOSAT's refusal.
    Refused(String),
}

/// NCBI's error lines (without `Error: [blastn] `).
enum Post {
    /// One line.
    Line(Vec<u8>),
    /// `Index volume j not resolved.` for each `j` of `from..to`, the old-style volumes missing
    /// between two found ones (as many as the range of `-index_name` has).
    Gaps(i64, i64),
}

/// The loader's state: the database, NCBI's error lines so far, and the platform whose text
/// mode NCBI's streams of the super headers and of the index volumes' headers read in
/// (`LineEnds::HOST`; the tests read another platform's).
struct Loader<'a> {
    database: &'a BlastnDatabase,
    posts: Vec<Post>,
    text_mode: LineEnds,
}

/// Why a loader did not load: NCBI's exception (`e.what()` goes into the result) or LOSAT's
/// refusal.
enum Failed {
    Ncbi(NcbiException),
    Refused(String),
}

/// Why the search does not use an index that loaded ([`Loaded::into_index`]).
#[derive(Debug)]
enum Unused {
    /// LOSAT's refusal.
    Refused(String),
    /// An old-style index that does not hold the database's sequences ([`index_order`]).
    OtherSequences,
}

/// The text of [`Unused::OtherSequences`] before " Database index will not be used." (LOSAT's words).
const OTHER_SEQUENCES: &[u8] =
    b"The MegaBLAST database index does not hold every sequence of the database in its place.";

/// What a loader found: the index volume whose header `s_CheckMinWordSize` reads, and the
/// volumes (`volumes_` of `CIndexedDb_New`: each index volume of an indexed database volume
/// with its number of sequences, or the path and the sequences of a database volume without an
/// index; the index volumes of `CIndexedDb_Old`, whose numbers of sequences their headers give).
struct Loaded {
    first: Vec<u8>,
    old_style: bool,
    volumes: Vec<Entry>,
}

/// One of `volumes_`: a path (as NCBI's `std::string` bytes), the name whose volume it is of an
/// old-style index (`OldStyleName::base`, else empty), whether it is an index volume, and its
/// number of sequences (of a new-style volume; an old-style one's is read from its header).
struct Entry {
    path: Vec<u8>,
    base: Vec<u8>,
    has_index: bool,
    n_oids: u32,
}

impl Loaded {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:812-857
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1036-1066
    /// The index the search uses: its volumes with their first OIDs (`GetNextUnusedOID`; an
    /// old-style one's `seqmap_`, of the span from `StartSeq()` to `StopSeq()` of each header),
    /// each database volume without an index kept for the scan (a mixed search). A new-style
    /// volume is not read here: NCBI loads it when the search reaches it
    /// (`IndexSeeds::search_volumes`). Of an old-style index, a volume whose `CDbIndex::Load`
    /// throws (a file that does not open, a wrong version, a header whose Nmer length word is over
    /// 15) ends the volumes there, the first volume too: `CIndexedDb_Old::PreSearch` loads the
    /// volumes in turn at the first search and throws its `could not load index` for that one
    /// (`LoadedIndex::load_failure`, which the search raises after the volumes before it).
    /// The volumes of an old-style index stand in the order of the sequences of `database`
    /// ([`index_order`]), where NCBI's always stand in that of the names. `Err`: LOSAT's refusal of an
    /// old-style volume that LOSAT does not read as an index, or an index that is not used.
    fn into_index(self, database: &BlastnDatabase) -> Result<LoadedIndex, Unused> {
        let mut volumes: Vec<IndexedVolume> = Vec::with_capacity(self.volumes.len());
        let mut held: Vec<Option<Vec<Run>>> = Vec::new();
        let mut name: Option<(Vec<u8>, Option<Vec<Run>>)> = None;
        let mut next_oid: u32 = 0;
        for entry in self.volumes {
            let n_oids = if !(entry.has_index && self.old_style) {
                entry.n_oids
            } else {
                let volume =
                    match IndexVolume::open(&crate::utils::os_bytes::path_of_bytes(&entry.path)) {
                        Ok(volume) => volume,
                        Err(Unread {
                            thrown: Some(thrown),
                            ..
                        }) => {
                            let message = [
                                b"CIndexedDb: could not load index".as_slice(),
                                &entry.path,
                                b": ",
                                &thrown.what(),
                            ]
                            .concat();
                            let mut index = LoadedIndex::new(self.old_style, volumes);
                            index.load_failure = Some(NcbiException::new(COULD_NOT_LOAD, message));
                            return Ok(index);
                        }
                        Err(unread) => {
                            return Err(Unused::Refused(format!(
                                "a MegaBLAST index volume that LOSAT does not read ({}: {})",
                                String::from_utf8_lossy(&entry.path),
                                unread.why
                            )))
                        }
                    };
                let (_, name_volumes) = match name.take().filter(|(base, _)| *base == entry.base) {
                    Some(same) => name.insert(same),
                    None => {
                        let volumes = database.volumes_of_name(&entry.base);
                        name.insert((entry.base, volumes))
                    }
                };
                held.push(runs_of(name_volumes.as_deref(), volume.start..volume.stop));
                volume.stop.wrapping_sub(volume.start)
            };
            volumes.push(IndexedVolume {
                path: entry.path,
                start_oid: next_oid,
                n_oids,
                has_index: entry.has_index,
            });
            next_oid = next_oid.wrapping_add(n_oids);
        }
        if self.old_style {
            let Some(order) = index_order(&held, database.num_oids()) else {
                return Err(Unused::OtherSequences);
            };
            let mut start_oid: u32 = 0;
            volumes = order
                .into_iter()
                .map(|at| {
                    let volume = IndexedVolume {
                        start_oid,
                        ..volumes[at].clone()
                    };
                    start_oid = start_oid.wrapping_add(volume.n_oids);
                    volume
                })
                .collect();
        }
        Ok(LoadedIndex::new(self.old_style, volumes))
    }
}

/// Sequences of the database that has an index's name, one after another: how many, and the OID of
/// the first in the searched database (`None`: the searched one does not hold them).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Run {
    pub(super) start: Option<u32>,
    pub(super) len: u32,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/makeindex/mkindex_app.cpp:208,354-368
/// The sequences `held` of an old-style index volume (`StartSeq()..StopSeq()`, which `makembindex`
/// counts through all the volumes of the index) as runs of the searched database; `volumes` are the
/// volumes of the database that has the index's name (`BlastnDatabase::volumes_of_name`). `None`
/// where they are not known: no such database, or sequences past its last one.
fn runs_of(volumes: Option<&[Run]>, held: Range<u32>) -> Option<Vec<Run>> {
    let (start, stop) = (u64::from(held.start), u64::from(held.end));
    let mut runs: Vec<Run> = Vec::new();
    let mut first = 0u64;
    for volume in volumes? {
        let next = first + u64::from(volume.len);
        let (from, to) = (start.max(first), stop.min(next));
        if from < to {
            // Both lie within the volume.
            let run = Run {
                start: volume.start.map(|oid| oid + (from - first) as u32),
                len: (to - from) as u32,
            };
            match runs.last_mut() {
                Some(last) if run.start == last.start.map(|oid| oid + last.len) => {
                    last.len += run.len;
                }
                _ => runs.push(run),
            }
        }
        first = next;
    }
    (start <= stop && stop <= first).then_some(runs)
}

// No NCBI counterpart: `CIndexedDb_Old` numbers the sequences of its volumes in the order of the
// names typed and takes them for the database's (PD-LOSAT-NCBI-DEFECTS #2679).
/// The order in which the volumes of an old-style index, whose sequences are `volumes` (`runs_of`),
/// give the OIDs from 0 to `end` their own sequences; `None` where there is none. NCBI's order
/// stays where it does so, and where the sequences of a volume are not known. Else a volume without a
/// sequence of the database, or whose OIDs the ones before it hold, is left out.
fn index_order(volumes: &[Option<Vec<Run>>], end: u32) -> Option<Vec<usize>> {
    let known: Option<Vec<&[Run]>> = volumes.iter().map(Option::as_deref).collect();
    let as_named = || (0..volumes.len()).collect();
    let Some(known) = known else {
        return Some(as_named());
    };
    let mut next = 0u64;
    let in_place = known.iter().copied().flatten().all(|run| {
        let here = run.start.map(u64::from) == Some(next) || next >= u64::from(end);
        next += u64::from(run.len);
        here
    });
    if in_place && next >= u64::from(end) {
        return Some(as_named());
    }
    let mut spans = Vec::with_capacity(known.len());
    for (at, runs) in known.into_iter().enumerate() {
        if runs.iter().all(|run| run.start.is_none()) {
            continue;
        }
        // Sequences that the database does not hold may follow only its last one.
        let (start, len) = match *runs {
            [Run {
                start: Some(start),
                len,
            }] => (start, len),
            [Run {
                start: Some(start),
                len,
            }, Run { start: None, .. }]
                if start + len == end =>
            {
                (start, len)
            }
            _ => return None,
        };
        spans.push((start, std::cmp::Reverse(start + len), at));
    }
    spans.sort_unstable();
    let mut next = 0;
    let mut order = Vec::with_capacity(spans.len());
    for (start, std::cmp::Reverse(stop), at) in spans {
        if start == next {
            order.push(at);
            next = stop;
        } else if stop > next {
            return None;
        }
    }
    (next == end).then_some(order)
}

/// The place of NCBI's `CDbIndex_Exception` throws of `eBadOption` in `blast_dbindex.cpp`.
const fn dbindex_option(line: u32, function: &'static str) -> ThrowSite {
    ThrowSite {
        file: "src/algo/blast/api/blast_dbindex.cpp",
        line,
        kind: "CDbIndex_Exception::bad index creation option",
        function: Some(function),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:794-797
const NO_VOLUME_INDEX: ThrowSite =
    dbindex_option(795, "BLAST::ncbi::blast::CIndexedDb_New::CIndexedDb_New");
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1023-1027
const NO_INDEX_FILE: ThrowSite =
    dbindex_option(1026, "BLAST::ncbi::blast::CIndexedDb_Old::CIndexedDb_Old");
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1050-1056
/// `CIndexedDb_Old::PreSearch`'s throw for an index volume that `CDbIndex::Load` does not load
/// (`eIndexInitError`).
const COULD_NOT_LOAD: ThrowSite = ThrowSite {
    file: "src/algo/blast/api/blast_dbindex.cpp",
    line: 1054,
    kind: "CIndexedDbException::eIndexInitError",
    function: Some("BLAST::ncbi::blast::CIndexedDb_Old::PreSearch"),
};
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:87-93
/// `CheckStream`'s throw for a stream that ended (`CIndexSuperHeader_Exception::eRead`).
const READ_FAILURE: ThrowSite = ThrowSite {
    file: "src/algo/blast/dbindex/dbindex.cpp",
    line: 92,
    kind: "CIndexSuperHeader_Exception::read failure",
    function: Some("ncbi::blastdbindex::{anonymous}::CheckStream"),
};

impl Loader<'_> {
    /// Keeps NCBI's error line `text` (bytes).
    fn error(&mut self, text: impl Into<Vec<u8>>) {
        self.posts.push(Post::Line(text.into()));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1122-1171
    /// `DbIndexInit` of `indexname`, `old_style`, `partial` and `word_size`: the new style (unless
    /// `-index_name` asks for the old one), then the old style after a failure, whose
    /// exceptions' texts join with a line feed; a loaded index gets the word size check, whose
    /// text replaces any earlier one.
    fn db_index_init(&mut self, indexname: &[u8], old_style: bool, word_size: usize) -> Init {
        let mut result = Vec::new();
        if !old_style {
            match self.new_style(indexname) {
                Ok(loaded) => return self.check_min_word_size(loaded, word_size),
                Err(Failed::Ncbi(e)) => result = e.ncbi_what(),
                Err(Failed::Refused(what)) => return Init::Refused(what),
            }
        }
        match self.old_style(indexname) {
            Ok(loaded) => self.check_min_word_size(loaded, word_size),
            Err(Failed::Ncbi(e)) => {
                result.push(b'\n');
                result.extend_from_slice(&e.ncbi_what());
                // `what()` ends with a line feed, which NCBI's post shows before " Database
                // index will not be used.".
                Init::NotUsed(result)
            }
            Err(Failed::Refused(what)) => Init::Refused(what),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:753-803
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:631-651
    /// `CIndexedDb_New` of `indexname` and `partial`: the database of the `-db` value (its names split
    /// at single spaces and joined again by `SeqDB_CombineAndQuote`, which drops only leading
    /// spaces that `CSeqDB` ignores anyway), its volumes in `FindVolumePaths` order, each with
    /// `AddIndexInfo`; an exception when no volume has an index, or the database reader's when
    /// the value does not open as it is (white space other than spaces at its ends, which the
    /// search's own opening drops).
    fn new_style(&mut self, indexname: &[u8]) -> Result<Loaded, Failed> {
        let volumes = self
            .database
            .index_volumes(indexname)
            .map_err(|error| match error {
                Some(exception) => Failed::Ncbi(exception),
                None => Failed::Refused(format!(
                    "a -db value that NCBI's index loader opens apart from the search ('{}')",
                    String::from_utf8_lossy(indexname)
                )),
            })?;
        // `volumes_`: each index volume of an indexed database volume, or the database
        // volume's own path for one without an index.
        let mut entries: Vec<Entry> = Vec::new();
        for (vol_name, dbnseq) in volumes {
            self.add_index_info(&vol_name, dbnseq, &mut entries)?;
        }
        if !entries.iter().any(|entry| entry.has_index) {
            return Err(Failed::Ncbi(NcbiException::new(
                NO_VOLUME_INDEX,
                "no database volume has an index",
            )));
        }
        // `MinIndexWordSize` reads `volumes_[0].name`: an index volume, or the path of a
        // first database volume without an index, which does not read as an index header
        // ("Failed to read ...": no index is used, Q-FIRSTVOL).
        Ok(Loaded {
            first: entries[0].path.clone(),
            old_style: false,
            volumes: entries,
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:664-750
    /// `AddIndexInfo` (with `partial`) of the database volume `vol_name` of `dbnseq`
    /// sequences: its index volumes into `entries` when its index is used, else the volume
    /// itself after NCBI's error lines (a missing or unreadable super header is posted at the
    /// level `Info`, which is not shown). A volume without sequences whose super header lists
    /// no index volume adds nothing.
    fn add_index_info(
        &mut self,
        vol_name: &[u8],
        dbnseq: u32,
        entries: &mut Vec<Entry>,
    ) -> Result<(), Failed> {
        let resolved = self.resolve_volume_index(vol_name, dbnseq)?;
        match resolved {
            Some(names) => entries.extend(names.into_iter().map(|(path, n_oids)| Entry {
                path,
                base: Vec::new(),
                has_index: true,
                n_oids,
            })),
            None => entries.push(Entry {
                path: vol_name.to_vec(),
                base: Vec::new(),
                has_index: false,
                n_oids: dbnseq,
            }),
        }
        Ok(())
    }

    /// `AddIndexInfo`'s checks of the index of `vol_name`: its index volumes with their numbers
    /// of sequences, or `None` (not resolved) after the error line of the check that failed.
    fn resolve_volume_index(
        &mut self,
        vol_name: &[u8],
        dbnseq: u32,
    ) -> Result<Option<Vec<(Vec<u8>, u32)>>, Failed> {
        let Some(shdr) = volume_super_header(vol_name, self.text_mode).1 else {
            return Ok(None);
        };
        if shdr.num_seq != dbnseq {
            self.error(
                [
                    b"numbers of OIDs reported by the database and by the index do not match. \
                      Index for volume "
                        .as_slice(),
                    vol_name,
                    b" will not be used",
                ]
                .concat(),
            );
            return Ok(None);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:694
        // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:218-221
        // The loop's bound is the number of index volumes, which NCBI's text-mode read can leave
        // partly unset (`LoadedSuperHeader::num_vol`, Windows only): an undefined value, refused
        // there (PD-LOSAT-NCBI-DEFECTS #2047, rule 3 as 1.65).
        let Some(num_vol) = shdr.num_vol else {
            return Err(Failed::Refused(format!(
                "a MegaBLAST index super header whose number of index volumes NCBI does not read \
                 whole ({})",
                String::from_utf8_lossy(&[vol_name, b".shd"].concat())
            )));
        };
        let mut names = Vec::new();
        let mut total_idxvol_oids: u64 = 0;
        for candidate in index_volume_names(vol_name, num_vol) {
            let Some(name) = self.database.resolve_db_path(&candidate) else {
                self.error(
                    [
                        b"index volume  not resolved; index will not be used for ".as_slice(),
                        vol_name,
                    ]
                    .concat(),
                );
                return Ok(None);
            };
            let idxvol_oids = match crate::dbindex::format::volume_oids(
                &crate::utils::os_bytes::path_of_bytes(&name),
                self.text_mode,
            ) {
                VolumeOids::Count(count) => count,
                VolumeOids::ReadFailure(place) => {
                    return Err(Failed::Ncbi(NcbiException::new(
                        READ_FAILURE,
                        [b"[".as_slice(), &name, b"] ", place.as_bytes()].concat(),
                    )))
                }
                // PD-LOSAT-NCBI-DEFECTS 1.65, and #2047 for the volumes of any size whose header
                // Windows' text mode cuts there.
                VolumeOids::Undefined => {
                    return Err(Failed::Refused(format!(
                        "a MegaBLAST index volume whose header NCBI does not read whole ({})",
                        String::from_utf8_lossy(&name)
                    )))
                }
            };
            if idxvol_oids == 0 {
                self.error(
                    [
                        b"index volume ".as_slice(),
                        &name,
                        b" reports no sequences; index will not be used for ",
                        vol_name,
                    ]
                    .concat(),
                );
                return Ok(None);
            }
            names.push((name, idxvol_oids));
            total_idxvol_oids += u64::from(idxvol_oids);
        }
        if u64::from(dbnseq) != total_idxvol_oids {
            self.error(
                [
                    format!(
                        "total of oids reported by index volumes ({total_idxvol_oids}) does not \
                         match the number of oids reported by the superheader ({dbnseq}); index \
                         will not be used for "
                    )
                    .as_bytes(),
                    vol_name,
                ]
                .concat(),
            );
            return Ok(None);
        }
        Ok(Some(names))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:944-1028
    /// `CIndexedDb_Old` of `indexnames`: the names (separated by runs of spaces) in
    /// `SeqDB_CompareVolume` order, each `base[,ignored[,first[,last]]]` (volumes 0 to 99 by
    /// default, `atoi` of the numbers), the volumes `<base>.NN.idx` found on the search path
    /// (`SeqDB_ResolveDbPath`), an error line for each volume missing between two found ones;
    /// an exception when none is found.
    fn old_style(&mut self, indexnames: &[u8]) -> Result<Loaded, Failed> {
        let mut entries: Vec<Entry> = Vec::new();
        for name in old_style_names(indexnames) {
            let Some(volumes) = name.volume_files() else {
                return Err(Failed::Refused(format!(
                    "an -index_name range of volumes that NCBI's loader does not finish ('{}')",
                    String::from_utf8_lossy(&name.text)
                )));
            };
            let mut last_i: i64 = -1;
            for (i, candidate) in volumes {
                if let Some(found) = self.database.resolve_db_path(&candidate) {
                    if last_i + 1 < i {
                        self.posts.push(Post::Gaps(last_i + 1, i));
                    }
                    entries.push(Entry {
                        path: found,
                        base: name.base.clone(),
                        has_index: true,
                        n_oids: 0,
                    });
                    last_i = i;
                }
            }
        }
        match entries.first() {
            Some(first) => Ok(Loaded {
                first: first.path.clone(),
                old_style: true,
                volumes: entries,
            }),
            None => Err(Failed::Ncbi(NcbiException::new(
                NO_INDEX_FILE,
                [
                    b"no index file specified or index '".as_slice(),
                    indexnames,
                    b"*' not found.",
                ]
                .concat(),
            ))),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1098-1120
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:453-457
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:200-204
    /// `s_CheckMinWordSize` of `word_size` on a loaded index: the minimum of the index volume
    /// `loaded.first`. A word size below it resets the index, and a header that does not read
    /// gives NCBI's "Failed to read" text with the index still loaded; after either text NCBI
    /// clears `-use_index` and so never installs the indexed search. An empty volume crashes
    /// NCBI's reading.
    fn check_min_word_size(&self, loaded: Loaded, word_size: usize) -> Init {
        let min_ws =
            match min_index_word_size(&crate::utils::os_bytes::path_of_bytes(&loaded.first)) {
                MinWordSize::Read(min_ws) => min_ws,
                MinWordSize::Unreadable => {
                    return Init::NotUsed(
                        b"Failed to read index MegaBLAST db min word size.".to_vec(),
                    )
                }
                MinWordSize::Empty => {
                    return Init::Refused(format!(
                        "an empty MegaBLAST index volume ({})",
                        String::from_utf8_lossy(&loaded.first)
                    ))
                }
            };
        if (word_size as i64) < i64::from(min_ws) {
            return Init::NotUsed(
                format!("MegaBLAST database index requires word size greater than {min_ws}.")
                    .into_bytes(),
            );
        }
        Init::Used(loaded)
    }
}

/// What `s_GetMinimumSupportedWordSizeByIndex` reads of a file.
enum MinWordSize {
    /// The minimum word size of the header.
    Read(i32),
    /// NCBI's mapping or header check throws.
    Unreadable,
    /// An empty regular file, which NCBI maps as no memory and reads through a null pointer.
    Empty,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:906-942
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
/// `s_GetMinimumSupportedWordSizeByIndex` of `fname`: the header of the file `fname` as `CMemoryFile`
/// maps it. The mapping throws for a path that is not a regular file (after links) or does not
/// open, maps an empty file as nothing (without opening it), and reads zeros past the end of a
/// file shorter than the header; the header check throws for a word size field over 15. The path
/// is examined before it is opened, as NCBI does (opening a FIFO would wait):
/// `utils::mapped_file::open_regular_file`.
fn min_index_word_size(fname: &Path) -> MinWordSize {
    use crate::utils::mapped_file::{open_regular_file, RegularFile};
    let file = match open_regular_file(fname) {
        Ok(RegularFile::Open(file)) => file,
        Ok(RegularFile::Empty) => return MinWordSize::Empty,
        Err(_) => return MinWordSize::Unreadable,
    };
    let mut bytes = Vec::with_capacity(crate::dbindex::format::HEADER_SIZE);
    let read = std::io::Read::read_to_end(
        &mut std::io::Read::take(file, crate::dbindex::format::HEADER_SIZE as u64),
        &mut bytes,
    );
    match read.ok().and_then(|_| Header::read(&bytes).ok()) {
        Some(header) => MinWordSize::Read(header.min_word_size()),
        None => MinWordSize::Unreadable,
    }
}

/// The super header file `<volume>.shd` of the database volume `vol_name` that `AddIndexInfo`
/// reads (cited at `Loader::add_index_info`), and its header when it loads, read in the text
/// mode of `text_mode` (`SuperHeader::load`; `LineEnds::HOST` in a run).
pub(crate) fn volume_super_header(
    vol_name: &[u8],
    text_mode: LineEnds,
) -> (Vec<u8>, Option<LoadedSuperHeader>) {
    let shd = [vol_name, b".shd"].concat();
    let header = SuperHeader::load(&crate::utils::os_bytes::path_of_bytes(&shd), text_mode);
    (shd, header)
}

/// The index volumes `<volume>.NN.idx` that `AddIndexInfo` looks for along the search path for
/// the database volume `vol_name` whose super header lists `num_vol` of them, in its order (it
/// stops at the first one not found).
pub(crate) fn index_volume_names(
    vol_name: &[u8],
    num_vol: u32,
) -> impl Iterator<Item = Vec<u8>> + '_ {
    (0..num_vol).map(move |i| volume_name(vol_name, i))
}

/// One name of `CIndexedDb_Old` (`old_style_names`): its text, its base and the first and last
/// volumes of its range (`parse_old_style_name`).
pub(crate) struct OldStyleName {
    text: Vec<u8>,
    base: Vec<u8>,
    first: u64,
    last: u64,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:944-1028
/// The names of `indexnames` that `CIndexedDb_Old` reads, in its order (`SeqDB_CompareVolume` of
/// the names that `split_old_style_names` gives, on Windows with each '/' as a '\\'; none for an
/// empty value): the run's loader
/// (`Loader::old_style`) and the check of `-logfile` against the run's inputs
/// (`report::log_inputs`) read the same names.
pub(crate) fn old_style_names(indexnames: &[u8]) -> Vec<OldStyleName> {
    if indexnames.is_empty() {
        return Vec::new();
    }
    let mut dbnames = split_old_style_names(indexnames);
    // Where the names are not the database's, the index numbers its OIDs in this order, and the
    // search takes it for the database's (`index_order`). On Windows the database's
    // names have only '\\' (`alias::fix_delimiters`), but NCBI sorts these as typed: `d1/a d0/b`
    // gives each database the seeds of the other there.
    let rules = PathRules::HOST;
    let host_form = |name: &[u8]| -> Vec<u8> {
        let host = |&byte: &u8| match rules.is_dir_separator(byte) {
            true => rules.separator(),
            false => byte,
        };
        name.iter().map(host).collect()
    };
    dbnames.sort_by(|a, b| volume_order(&host_form(a), &host_form(b)));
    dbnames
        .into_iter()
        .map(|text| {
            let (base, first, last) = parse_old_style_name(&text);
            OldStyleName {
                text,
                base,
                first,
                last,
            }
        })
        .collect()
}

impl OldStyleName {
    /// The name without its range: the path of the index volumes up to their number.
    pub(crate) fn base(&self) -> &[u8] {
        &self.base
    }

    /// The index volumes `<base>.NN.idx` that NCBI's loop looks for along the search path, with
    /// their numbers, in order (none for a first volume past the last); `None` for a range that
    /// the loop never finishes. NCBI's loop counts `i` (a `long`) up by one from the first volume
    /// while `i` cast to `unsigned long` is at most the last: a last volume of `ULONG_MAX`, or one
    /// past `LONG_MAX` after a first one below it, never ends the loop (the `long` overflows). A
    /// number below 0 (a first volume past `LONG_MAX`) is written without the two digits.
    pub(crate) fn volume_files(&self) -> Option<impl Iterator<Item = (i64, Vec<u8>)> + '_> {
        let (first, last) = (self.first, self.last);
        if first <= last
            && (last == u64::MAX || (last > i64::MAX as u64 && first <= i64::MAX as u64))
        {
            return None;
        }
        let mut i = first as i64;
        Some(std::iter::from_fn(move || {
            if (i as u64) > last {
                return None;
            }
            let number = if i >= 0 {
                format!(".{i:02}.idx")
            } else {
                format!(".{i}.idx")
            };
            let item = (i, [self.base.as_slice(), number.as_bytes()].concat());
            i += 1;
            Some(item)
        }))
    }
}

/// `CIndexedDb_Old`'s names: the bytes up to each space, then from the next byte that is
/// not a space (`find_first_of(" ")`, `find_first_not_of(" ")`): a leading space gives an
/// empty first name, trailing spaces none.
fn split_old_style_names(bytes: &[u8]) -> Vec<Vec<u8>> {
    let mut names = Vec::new();
    let mut start = Some(0usize);
    while let Some(at) = start {
        let end = bytes[at..].iter().position(|&b| b == b' ').map(|o| at + o);
        names.push(bytes[at..end.unwrap_or(bytes.len())].to_vec());
        start = end.and_then(|end| {
            bytes[end..]
                .iter()
                .position(|&b| b != b' ')
                .map(|o| end + o)
        });
    }
    names
}

/// `CIndexedDb_Old`'s reading of one name `base[,ignored[,first[,last]]]`: the base bytes and the
/// first and last volumes (0 and 99 unless given; `atoi` of the text, kept as `unsigned long`).
fn parse_old_style_name(bytes: &[u8]) -> (Vec<u8>, u64, u64) {
    let len = bytes.len();
    let find = |from: usize| -> Option<usize> {
        bytes
            .get(from..)
            .and_then(|rest| rest.iter().position(|&b| b == b',').map(|o| from + o))
    };
    // `substr(start, end - start)` with `end` npos: to the end.
    let substr = |from: usize, end: Option<usize>| -> &[u8] {
        &bytes[from.min(len)..end.unwrap_or(len).max(from.min(len))]
    };
    let atoi = |text: &[u8]| -> u64 { crate::ncbi_str::c_atoi(text) as i64 as u64 };
    let mut start_vol: u64 = 0;
    let mut stop_vol: u64 = 99;
    let end = find(0);
    let index_base = substr(0, end).to_vec();
    // `start = end + 1`: npos + 1 is 0.
    let mut start = end.map_or(0, |end| end + 1);
    if start < len && end.is_some() {
        let end = find(start);
        start = end.map_or(0, |end| end + 1);
        if start < len && end.is_some() {
            let end = find(start);
            let start_vol_str = substr(start, end);
            if !start_vol_str.is_empty() {
                start_vol = atoi(start_vol_str);
            }
            start = end.map_or(0, |end| end + 1);
            if start < len && end.is_some() {
                let end = find(start);
                let stop_vol_str = substr(start, end);
                if !stop_vol_str.is_empty() {
                    stop_vol = atoi(stop_vol_str);
                }
            }
        }
    }
    (index_base, start_vol, stop_vol)
}

#[cfg(any(test, losat_fuzz))]
#[path = "mb_index_exercise_tests.rs"]
pub(crate) mod exercise_tests;
#[cfg(test)]
#[path = "mb_index_tests.rs"]
mod tests;
