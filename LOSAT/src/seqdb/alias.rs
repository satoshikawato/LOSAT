//! Alias files (`.pal` / `.nal`) and the list of volumes behind a database name.
//!
//! LOSAT reads the keys a multi-volume database of makeblastdb uses, `TITLE`
//! and `DBLIST`, the counts NCBI's reader takes from its walks of the alias
//! tree (`NSEQ`, `LENGTH`, `MIN_SEQ_LENGTH`, `STATS_NSEQ`, `STATS_TOTLEN`:
//! `walk_totals`), the OID ranges `FIRST_OID` / `LAST_OID`, the OID lists of
//! `OIDLIST` and the mask type of each, `OID_MASK_TYPE` (`compute_masks`,
//! `alias_oids`), the id lists `GILIST`, `TILIST`, `SEQIDLIST` and `TAXIDLIST`
//! (`compute_masks`), the membership bit `MEMB_BIT` (`compute_masks`,
//! `alias_oids`), and `MASKLIST`, the names of the GI-indexed masks of the top
//! alias file (`gi_mask_list`, read by `super::gi_mask`). Unknown keys,
//! `VDBLIST` and `MAX_SEQ_LENGTH` among them, are ignored, as in NCBI.
//!
//! Two ways lead from a name to its volumes. `resolve_in` is NCBI's: the
//! name of a search program's `-db` is looked for in the directories of a
//! [`SearchPath`] (the current directory, `BLASTDB`, the registry value
//! `[BLAST] BLASTDB`), names inside alias files are looked for there too when
//! they are found nowhere else, and volumes are recorded under normalised
//! directory names. `resolve_one_name` takes the path of one database as it
//! is and looks nowhere else (`losat makeblastdb`).

use std::collections::VecDeque;
use std::ffi::OsStr;
use std::path::{Path, PathBuf, MAIN_SEPARATOR};

use crate::utils::os_bytes::{os_str_bytes, path_bytes, path_from_bytes, path_of_bytes};
use crate::utils::same_file::{folder_identity, FolderIdentity};
use crate::writedb::build_db::{LMDB_EXTENSIONS, VOLUME_EXTENSIONS};

use super::file::DbFile;
use super::id_list::{AliasIdList, IdListKind, PackedStrings, SeqIdSlice};
use super::oid_list::{self, OidListError, OidListFile};
use super::volume::with_extension;
use super::{SeqDbError, SeqType};
use crate::ncbi_exception::NcbiException;
use crate::ncbi_str::{string_to_int8, string_to_uint, string_to_uint8};

/// One node of the alias tree: the database name given by the caller (the
/// top node) or one alias file.
#[derive(Debug, Default, Clone)]
pub(super) struct AliasNode {
    /// The values of the alias file (`m_Values`, `read_values`), the last value of a repeated
    /// key; empty for the top node, whose only value is the `DBLIST` of the names it was given.
    pub values: AliasValues,
    /// `FIRST_OID` / `LAST_OID` of the alias file as `ComputeMasks` reads them
    /// (`compute_masks`); `None` before it ran and for a node without them.
    pub range: Option<OidRange>,
    /// The path of the OID list file of the alias file's `OIDLIST` as `ComputeMasks`
    /// resolves it (`compute_masks`); `None` before it ran and for a node without the key.
    pub oid_list: Option<Vec<u8>>,
    /// The `OID_MASK_TYPE` of that OID list (`EOidMaskType` bits, `NStr::StringToUInt` of the
    /// value: `compute_masks`); 0 without the key, before `compute_masks` ran and for a node
    /// without `OIDLIST`.
    pub oid_mask_type: u32,
    /// The id lists of the alias file's `GILIST`, `TILIST`, `SEQIDLIST` and `TAXIDLIST`, in that
    /// order, with their paths as `ComputeMasks` resolves them (`compute_masks`); empty before it
    /// ran.
    pub lists: Vec<AliasList>,
    /// `MEMB_BIT` of the alias file as `ComputeMasks` converts it (`NStr::StringToUInt`,
    /// `compute_masks`); `None` before it ran and for a node without the key. `Some(0)` stays a
    /// filter of the node, as NCBI pushes an alias mask of 0.
    pub memb_bit: Option<u32>,
    /// The directory of the alias file (`m_DBPath`), which a relative `OIDLIST` or id list is
    /// joined to; empty for the top node.
    pub db_path: Vec<u8>,
    /// Alias files named in `DBLIST`, in order.
    pub subnodes: Vec<AliasNode>,
    /// Volumes named in `DBLIST` (paths without extension), in order.
    pub vol_names: Vec<Vec<u8>>,
    /// Path of the alias file of this node (`m_ThisName`); `None` for the
    /// top node, which NCBI names "-".
    pub this_name: Option<Vec<u8>>,
}

impl AliasNode {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1578-1583
    /// The value of `key` in the alias file of this node (`find` of `key` in `m_Values`).
    pub fn value(&self, key: AliasKey) -> Option<&[u8]> {
        self.values.get(key)
    }
}

/// The OID range of one alias file: the values of `FIRST_OID` and `LAST_OID`
/// as `NStr::StringToUInt` converts them (`compute_masks`), before NCBI keeps
/// them in an `int`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct OidRange {
    /// `FIRST_OID`, 1-based; `None` without the key.
    pub first_oid: Option<u32>,
    /// `LAST_OID`, 1-based and inclusive; `None` without the key.
    pub last_oid: Option<u32>,
}

impl OidRange {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1975-1998
    // `NStr::StringToUInt` gives a `Uint4` that NCBI stores in an `int`: GCC wraps a value of 2^31
    // or more to a negative number (defined since C++20, implementation-defined before). For
    // `FIRST_OID 2147483648`, `first_oid` holds `INT_MIN` when NCBI decrements it, which is
    // undefined; NCBI BLAST+ 2.17.0 gives `INT_MAX` (probe p4a_r2_ao_fo2147483648 of line RG
    // D1a-2), the value of `wrapping_sub(1)` here, which is also 2^31 - 1 without the wrap.
    /// `(begin, end)` as NCBI's `CSeqDB_AliasMask` holds them (`int`): `begin` the 0-based
    /// first OID (0 without `FIRST_OID`), `end` the `LAST_OID` (`INT_MAX` without it), in the
    /// OIDs of the whole volume set. A value of 2^31 or more is negative, as NCBI reads it.
    pub fn bounds(&self) -> (i32, i32) {
        let begin = match self.first_oid {
            None | Some(0) => 0,
            Some(first) => first.wrapping_sub(1) as i32,
        };
        let end = self.last_oid.map_or(i32::MAX, |last| last as i32);
        (begin, end)
    }
}

/// An id list of an alias file (`CSeqDB_AliasMask` of `eGiList`, `eTiList`, `eSiList` or
/// `eTaxIdList`): its kind and the path of its file, the value joined to the alias file's
/// directory.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct AliasList {
    pub kind: IdListKind,
    pub path: Vec<u8>,
}

/// The resolved database: the alias tree and its volumes in NCBI's order.
#[derive(Debug)]
pub(super) struct AliasTree {
    pub root: AliasNode,
    /// Volume paths without extension, sorted as NCBI opens them.
    pub volumes: Vec<Vec<u8>>,
    /// The names of the GI-indexed masks that NCBI's reader uses for the database
    /// (`gi_mask_list`), their bytes; `None` where it uses the mask columns of the volumes.
    pub gi_masks: Option<Vec<Vec<u8>>>,
    /// The names that the reports open alone, each with its own nodes.
    pub names: NameTrees,
}

// No NCBI counterpart: NCBI's formatter resolves each name of the list again.
/// The top node, before `ComputeMasks`, of each name of a `-db` list whose resolution alone gives
/// the nodes that the resolution of the list gave for it: what the reports' opening of the name
/// alone (`SeqDb::read_name_records`) takes instead of looking for its files again. A name is
/// its bytes as the reader splits it from the list (`split_quoted`, `fix_delimiters`). The top
/// node of a name holds nothing but its alias files and its volumes (`Resolver::expand`); its
/// volumes are kept as their places in the database's order (`AliasTree::volumes`), whose
/// volumes hold their paths, so that a list of volumes keeps no path twice.
#[derive(Debug, Default)]
pub(super) struct NameTrees {
    /// The names, ordered by their bytes, each once.
    names: Vec<NameNodes>,
    /// The volumes of the names (`NameNodes::volumes`), their places in the database's order.
    volumes: Vec<usize>,
}

/// The top node of one name of [`NameTrees`].
#[derive(Debug)]
struct NameNodes {
    name: Vec<u8>,
    /// The alias files of the node (`AliasNode::subnodes`).
    subnodes: Vec<AliasNode>,
    /// The volumes of the node (`AliasNode::vol_names`), in its order: a range of
    /// `NameTrees::volumes`.
    volumes: std::ops::Range<usize>,
}

impl NameTrees {
    /// Whether no name's nodes are held.
    pub(super) fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// Keeps the top node of the name `name`, whose alias files are `subnodes` and whose volumes
    /// are the entries of the top node of the list (`AliasNode::vol_names`) pushed to
    /// `NameTrees::volumes` from `first` on, until [`NameTrees::place_volumes`].
    fn push(&mut self, name: Vec<u8>, subnodes: Vec<AliasNode>, first: usize) {
        self.names.push(NameNodes {
            name,
            subnodes,
            volumes: first..self.volumes.len(),
        });
    }

    /// Turns the volumes pushed as entries of `vol_names` (the top node's of the list) into their
    /// places in `volumes` (the database's order, `volumes_in_order`), and orders the names for
    /// [`NameTrees::tree`]. A name given twice gives the same nodes each time: one is kept.
    fn place_volumes(&mut self, vol_names: &[Vec<u8>], volumes: &[Vec<u8>]) {
        for at in &mut self.volumes {
            *at = volumes
                .binary_search_by(|volume| volume_order(volume, &vol_names[*at]))
                .expect("every volume of the top node is a volume of the database");
        }
        self.names.sort_unstable_by(|a, b| a.name.cmp(&b.name));
        self.names.dedup_by(|a, b| a.name == b.name);
    }

    /// The tree that `resolve_in` gives for the database name `one` (a name of
    /// [`report_names`]) alone; `None` where its nodes are not held. `volume` gives the path of
    /// the volume at a place of the database's order.
    pub(super) fn tree(&self, one: &[u8], volume: impl Fn(usize) -> Vec<u8>) -> Option<AliasTree> {
        let split = split_quoted(one, false);
        let [name] = split.as_slice() else {
            return None;
        };
        let name = fix_delimiters(name);
        let at = self
            .names
            .binary_search_by(|held| held.name.cmp(&name))
            .ok()?;
        let held = &self.names[at];
        let root = AliasNode {
            subnodes: held.subnodes.clone(),
            vol_names: self.volumes[held.volumes.clone()]
                .iter()
                .map(|&at| volume(at))
                .collect(),
            ..AliasNode::default()
        };
        Some(tree_of_names(root, 1))
    }
}

/// The alias keys whose value is a path (`compute_masks`).
const PATH_KEYS: [AliasKey; 5] = [
    AliasKey::OidList,
    AliasKey::GiList,
    AliasKey::TiList,
    AliasKey::SeqIdList,
    AliasKey::TaxIdList,
];

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:232-262
/// Extensions that `s_SeqDB_DBExists` (`SearchPath::find`) checks for a database name, in NCBI's
/// lookup order: alias file (`.nal`/`.pal`) before index file (`.nin`/`.pin`).
const DB_LOOKUP_EXTNS: [&str; 2] = ["al", "in"];

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:48
/// Group alias file name checked before an alias file or volume (`kSeqDBGroupAliasFileName`).
const GROUP_ALIAS_FILE: &[u8] = b"index.alx";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbatlas.cpp:160-182
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3204-3216
/// `CSeqDBAtlas::DoesFileExist`: `path` is a regular file, or a symbolic link
/// to one (`GetFileSizeL`'s `CFile::GetLength`, `utils::mapped_file::regular_file_len`).
pub(crate) fn exists(path: &Path) -> bool {
    matches!(
        crate::utils::mapped_file::regular_file_len(path),
        Ok(Some(_))
    )
}

/// The path separator of the host (`CDirEntry::GetPathSeparator`) as a byte: NCBI's paths are
/// the bytes of a `std::string`.
const SEPARATOR: u8 = MAIN_SEPARATOR as u8;

fn dir_name(path: &[u8]) -> &[u8] {
    path.iter()
        .rposition(|&byte| byte == SEPARATOR)
        .map_or(&[], |at| &path[..at])
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:50-59
/// `SeqDB_RemoveDirName` (`CSeqDB_Path::FindFileName`): `path` after its last path separator.
pub(crate) fn base_name(path: &[u8]) -> &[u8] {
    path.iter()
        .rposition(|&byte| byte == SEPARATOR)
        .map_or(path, |at| &path[at + 1..])
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:88-107
// `CSeqDB_Path::FindBaseName` is `SeqDB_RemoveExtn` of `SeqDB_RemoveDirName` of the path
// (seqdbgeneral.hpp:975-979): the file name without a final `.pal`, `.nal`,
// `.pin`, `.nin`, `.pdb` or `.ndb`. `SeqDB_CompareVolume` compares these.
pub(crate) fn path_base_name(path: &[u8]) -> &[u8] {
    remove_extn(base_name(path))
}

/// `SeqDB_RemoveExtn` (cited above): `s` without a final `.pal`, `.nal`,
/// `.pin`, `.nin`, `.pdb` or `.ndb`, when something precedes it.
fn remove_extn(s: &[u8]) -> &[u8] {
    let len = s.len();
    if len > 4
        && s[len - 4] == b'.'
        && (s[len - 3] == b'n' || s[len - 3] == b'p')
        && matches!(&s[len - 2..], b"al" | b"in" | b"db")
    {
        &s[..len - 4]
    } else {
        s
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:284-295
pub(super) fn fix_delimiters(name: &[u8]) -> Vec<u8> {
    name.iter()
        .map(|&byte| {
            if byte == b'/' || byte == b'\\' {
                SEPARATOR
            } else {
                byte
            }
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:140-181
pub(super) fn combine_path(one: &[u8], two: &[u8]) -> Vec<u8> {
    if two.is_empty() {
        return one.to_vec();
    }
    if one.is_empty() || is_rooted(two) {
        return two.to_vec();
    }
    // One allocation: the room of the separator and of `two` is reserved with `one`.
    let mut out = Vec::with_capacity(one.len() + 1 + two.len());
    out.extend_from_slice(one);
    if out.last() != Some(&SEPARATOR) {
        out.push(SEPARATOR);
    }
    out.extend_from_slice(two);
    out
}

/// Whether [`combine_path`] of `one` and `two` is `path`, told without making it.
pub(super) fn combines_to(one: &[u8], two: &[u8], path: &[u8]) -> bool {
    if two.is_empty() {
        return one == path;
    }
    if one.is_empty() || is_rooted(two) {
        return two == path;
    }
    let Some(rest) = path.strip_prefix(one) else {
        return false;
    };
    let rest = if one.last() == Some(&SEPARATOR) {
        rest
    } else {
        match rest.split_first() {
            Some((&byte, rest)) if byte == SEPARATOR => rest,
            _ => return false,
        }
    };
    rest == two
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:235-240
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbgeneral.hpp:961-965
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:62-73
// `CSeqDBLMDBSet` joins the volume's directory (the path before its last host separator, empty
// without one) and the name the volume's index holds with `SeqDB_CombinePath`, on every
// platform: a name that starts with the host separator, or a volume without a directory part,
// keeps the name alone. So a volume in the root directory (`/p5`) names `p5.pdb` of the current
// directory, and on Windows a name that starts with `/` (makeblastdb `-out /x/db`) follows the
// volume's directory and a `\`.
/// The path of the LMDB file `lmdb_name` that the index of the volume `volume` (its path without
/// extension, as bytes) names, where NCBI's reader opens it when it opens the database.
pub(crate) fn lmdb_path(volume: &[u8], lmdb_name: &[u8]) -> Vec<u8> {
    combine_path(dir_name(volume), lmdb_name)
}

/// `SeqDB_CombinePath` (cited above) takes `two` alone, whatever `one` is: a path that starts
/// with the separator, or on Windows one that starts with a disk and more (`C:\x`).
fn is_rooted(two: &[u8]) -> bool {
    two.first() == Some(&SEPARATOR)
        || (SEPARATOR == b'\\'
            && two.len() > 3
            && two[0].is_ascii_alphabetic()
            && two[1] == b':'
            && two[2] == b'\\')
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:465-472
// `DIR_SEPARATORS` is "/" on Unix and "/\\" on Windows (ncbifile.cpp:110, 114).
fn delete_trailing_path_separator(path: &[u8]) -> &[u8] {
    let separator = |byte: &u8| *byte == b'/' || (cfg!(windows) && *byte == b'\\');
    let end = path
        .iter()
        .rposition(|byte| !separator(byte))
        .map_or(0, |at| at + 1);
    &path[..end]
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:820-972
// `DIR_SEPARATOR` is '/' on Unix and '\\' on Windows, where `DISK_SEPARATOR`
// is ':' (ncbifile.cpp:102-116). `NStr::Split` without flags keeps empty
// pieces. NCBI applies the function to a whole value such as `BLASTDB`, the
// separators of a list included, so `/a/x:/../b` becomes `/a/b`.
//
// The symbolic links are read as NCBI reads them, one path component at a
// time and only outside Windows; a relative path is read relative to the
// current directory of the process. The warning NCBI posts at the depth
// limit is not printed. The path is the bytes of NCBI's `std::string`, a
// link's target too (`CDirEntry::LookupLink`).
/// `CDirEntry::NormalizePath` of `path` with `eFollowLinks`.
fn normalize_path(path: &[u8]) -> Vec<u8> {
    normalize_path_settled(path).0
}

/// [`normalize_path`] of `path`, and whether the result is settled: `normalize_path` gives it back
/// unchanged while the files stay as they are. That holds outside Windows when every link was
/// followed to its end (the depth limit not reached): each component of the result was read as no
/// link under the same leading path, and a `.` or `..` is left only where a second pass leaves it
/// too, so a second pass reads the same components and keeps them all.
fn normalize_path_settled(path: &[u8]) -> (Vec<u8>, bool) {
    let windows = cfg!(windows);
    if path.is_empty() {
        return (Vec::new(), !windows);
    }
    let sep = SEPARATOR;
    let disk_separator = b':';
    let has_disk = |piece: &[u8]| piece.contains(&disk_separator);

    let mut current = if windows && has_disk(path) {
        path.to_vec()
    } else {
        delete_trailing_path_separator(path).to_vec()
    };
    if current.is_empty() {
        return (vec![sep], !windows);
    }
    if windows {
        for byte in &mut current {
            if *byte == b'/' {
                *byte = b'\\';
            }
        }
    }
    follow_pieces(Vec::new(), VecDeque::new(), current)
}

/// [`normalize_path`] of `settled`, a settled result that is neither `.` nor the root, followed by
/// a separator and `rest` (as settled as [`normalize_path_settled`] says). The components of
/// `settled` are taken as they are: a first pass over them would read each as no link and keep
/// it, with no link followed, so only those of `rest` are read.
fn normalize_path_under(settled: &[u8], rest: &[u8]) -> (Vec<u8>, bool) {
    let split = |path: &[u8]| -> Vec<Vec<u8>> {
        path.split(|&byte| byte == SEPARATOR)
            .map(<[u8]>::to_vec)
            .collect()
    };
    let head = split(settled);
    let tail = split(delete_trailing_path_separator(rest)).into();
    follow_pieces(head, tail, Vec::new())
}

/// [`normalize_path_settled`] of `dir` where it is `settled`, a settled result that is neither
/// empty, `.` nor the root, or lies under it ([`normalize_path_under`]); `None` where it does not.
/// Only the bytes are compared: whatever way `dir` was made, a first pass over the components of
/// `settled` would read each as no link and keep it.
fn normalize_path_from(settled: &[u8], dir: &[u8]) -> Option<(Vec<u8>, bool)> {
    if settled.is_empty() || settled == b"." || settled == [SEPARATOR] {
        return None;
    }
    if dir == settled {
        return Some((dir.to_vec(), true));
    }
    let rest = dir.strip_prefix(settled)?.strip_prefix(&[SEPARATOR])?;
    Some(normalize_path_under(settled, rest))
}

/// The steps of [`normalize_path_settled`] from the components `head` already taken, the
/// components `tail` still to take and the path `current` to split before them.
fn follow_pieces(
    mut head: Vec<Vec<u8>>,
    mut tail: VecDeque<Vec<u8>>,
    mut current: Vec<u8>,
) -> (Vec<u8>, bool) {
    let windows = cfg!(windows);
    let sep = SEPARATOR;
    let disk_separator = b':';
    let has_disk = |piece: &[u8]| piece.contains(&disk_separator);
    let mut link_depth = 0;
    let mut follow_links = true;

    while !current.is_empty() || !tail.is_empty() {
        if !current.is_empty() {
            let mut pretail: VecDeque<Vec<u8>> = current
                .split(|&byte| byte == sep)
                .map(<[u8]>::to_vec)
                .collect();
            current.clear();
            let absolute = pretail
                .front()
                .is_some_and(|front| front.is_empty() || (windows && has_disk(front)));
            if absolute {
                head.clear();
                if windows {
                    const UNC: [&[u8]; 4] = [b"", b"", b"?", b"UNC"];
                    let mut matched = 0;
                    while matched < 4
                        && pretail
                            .front()
                            .is_some_and(|front| front.eq_ignore_ascii_case(UNC[matched]))
                    {
                        pretail.pop_front();
                        matched += 1;
                    }
                    match matched {
                        2 | 4 => {
                            head.push(Vec::new());
                            head.push(Vec::new());
                        }
                        1 => head.push(Vec::new()),
                        _ => {}
                    }
                }
            }
            while let Some(piece) = pretail.pop_back() {
                tail.push_front(piece);
            }
        }

        let next = tail.pop_front().unwrap_or_default();
        if let Some(last) = head.last_mut() {
            if last.as_slice() == b"." {
                if !next.is_empty() {
                    head.pop();
                }
            } else if windows && last.last() == Some(&disk_separator) {
                // Allow almost anything right after a volume specification
            } else if next.as_slice() == b"." || next.is_empty() {
                continue;
            } else if next.as_slice() == b".." {
                if last.is_empty() {
                    continue;
                } else if windows && has_disk(last) {
                    // `pos` receives the result of the comparison, 1, so
                    // erasing `last` from the byte after `pos` keeps the first two bytes.
                    last.truncate(2);
                } else if last.as_slice() != b".." {
                    head.pop();
                    continue;
                }
            }
        }
        if follow_links && !windows {
            let link = if head.is_empty() {
                next.clone()
            } else {
                let mut link = head.join(&sep);
                link.push(sep);
                link.extend_from_slice(&next);
                link
            };
            let link = path_of_bytes(&link);
            let target = std::fs::read_link(&link);
            crate::utils::files_read::note_link(&link, &target);
            if let Ok(target) = target {
                let target = path_bytes(&target).into_owned();
                if !target.is_empty() {
                    current = target;
                    link_depth += 1;
                    if link_depth >= 1024 {
                        follow_links = false;
                    }
                    continue;
                }
            }
        }
        head.push(next);
    }

    let settled = !windows && follow_links;
    if head.is_empty() || (head.len() == 2 && head[0].as_slice() == b"." && head[1].is_empty()) {
        return (b".".to_vec(), settled);
    }
    if head.len() == 1 && head[0].is_empty() {
        return (vec![sep], settled);
    }
    if windows
        && has_disk(&head[0])
        && ((head.len() == 2 && head[1].as_slice() == b".")
            || (head.len() == 3 && head[1].as_slice() == b"." && head[2].is_empty()))
    {
        let mut root = head[0].clone();
        root.push(sep);
        return (root, settled);
    }
    (head.join(&sep), settled)
}

/// The separator of the directories of a search path: `s_GetPathSplitter`
/// (seqdbcommon.cpp:270-281), ":" on Unix and ";" elsewhere.
fn path_splitter() -> u8 {
    if cfg!(windows) {
        b';'
    } else {
        b':'
    }
}

/// The directories where NCBI BLAST+ looks for a database name: the current
/// directory, the environment variable `BLASTDB`, and the registry value
/// `[BLAST] BLASTDB` (`.ncbirc`, the program's `.ini` file, or the variable
/// `NCBI_CONFIG__BLAST__BLASTDB`), in this order.
///
/// A relative directory of `BLASTDB` or of the registry value is used as it
/// is written, so the operating system resolves it against the current
/// directory of the process, as for NCBI. The directories are the bytes of
/// NCBI's `std::string` (`utils::os_bytes`), UTF-8 or not.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SearchPath {
    /// `CDir::GetCwd()`: where a volume named in an alias file is looked for
    /// first ("local copy").
    cwd: Vec<u8>,
    /// The string of `CSeqDBAtlas::GenerateSearchPath`.
    path: Vec<u8>,
    /// The length of the working directory's part of `path` (its `NormalizePath`), which the
    /// splitter after it ends: the directories of the path that start in it are the working
    /// directory's ([`Self::along_cwd`]).
    cwd_end: usize,
    /// Whether that `NormalizePath` is settled ([`normalize_path_settled`]): a directory in or
    /// under it is normalised from there ([`Self::settled_cwd`]).
    cwd_settled: bool,
    /// Files that every look-up along this path takes for absent ([`Self::without_files`]);
    /// none (an empty list, never allocated) except on the paths of the look-ups that
    /// makeprofiledb and makeblastdb make after the removal of a database that it kept files of.
    absent: AbsentFiles,
}

/// The folder that holds the entry `path`: its parent, the working directory for a bare name.
fn folder_of(path: &Path) -> &Path {
    match path.parent() {
        Some(folder) if !folder.as_os_str().is_empty() => folder,
        _ => Path::new("."),
    }
}

/// Whether the files or volumes `one` and `two` lie in one folder that exists (`folder_identity`,
/// through symbolic links); a name without a folder lies in the working directory.
fn same_folder(one: &[u8], two: &[u8]) -> bool {
    let folder = |name: &[u8]| folder_identity(folder_of(&path_of_bytes(name)));
    folder(one).is_some_and(|one| folder(two) == Some(one))
}

/// The identities of folders (`folder_identity`, through symbolic links), each spelling read
/// once ([`OutputFolder`]).
#[derive(Default)]
struct FolderIds(Vec<(PathBuf, Option<FolderIdentity>)>);

impl FolderIds {
    /// The identity of the folder `folder`; `None` where it cannot be read.
    fn of(&mut self, folder: &Path) -> Option<FolderIdentity> {
        if let Some((_, identity)) = self
            .0
            .iter()
            .find(|(spelled, _)| spelled.as_os_str() == folder.as_os_str())
        {
            return identity.clone();
        }
        let identity = folder_identity(folder);
        self.0.push((folder.to_path_buf(), identity.clone()));
        identity
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// A volume or an alias file that NCBI's removal takes and LOSAT keeps ([`AbsentFiles`]): of a
/// database found outside the output's folder, or a volume of the working directory that NCBI
/// takes for one that an alias file names. As its directory entry: its folder's identity
/// (`folder_identity`, through symbolic links), so that every spelling of the folder finds it
/// (the entry, not a link's target, as `CDirEntry::Remove` removes a link), and its name. The
/// name of a volume is its own and the molecule's letter (`db.00.p`): its files are those that
/// NCBI's removal names for it, that name and one of `VOLUME_EXTENSIONS` (`db.00.pin`).
#[derive(Debug, Clone, PartialEq, Eq)]
struct Kept {
    folder: FolderIdentity,
    name: Vec<u8>,
    volume: bool,
}

impl Kept {
    /// Whether the file named `name` (without its folder) is this alias file, or a file of this
    /// volume.
    fn names(&self, name: &[u8]) -> bool {
        match name.strip_prefix(self.name.as_slice()) {
            Some(extension) if self.volume => VOLUME_EXTENSIONS
                .iter()
                .any(|volume_extension| volume_extension.as_bytes() == extension),
            Some(rest) => rest.is_empty(),
            None => false,
        }
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// The files that the run's look-ups after the removal of a database before a build take for
/// absent ([`SearchPath::without_files`], [`resolve_one_name_as`]): those that NCBI's removal
/// takes and LOSAT keeps ([`OutputFolder::removal`]), and those along the search path of a name
/// that NCBI's look-up splits and does not find, one entry per volume. A look-up compares
/// a file's name first and reads its folder only where the name is one of theirs; with none, it
/// reads nothing.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct AbsentFiles(Vec<Kept>);

/// No file taken for absent: the look-ups of a run that kept none.
pub(crate) static NO_FILES: AbsentFiles = AbsentFiles(Vec::new());

impl AbsentFiles {
    /// Whether the file `path` is one of these, however it spells its folder.
    fn contains(&self, path: &Path) -> bool {
        if self.0.is_empty() {
            return false;
        }
        let Some(name) = path.file_name() else {
            return false;
        };
        let name = os_str_bytes(name);
        self.0.iter().any(|kept| kept.names(&name))
            && folder_identity(folder_of(path)).is_some_and(|folder| {
                self.0
                    .iter()
                    .any(|kept| kept.folder == folder && kept.names(&name))
            })
    }
}

/// The volumes (paths without extension, in NCBI's order) and the paths of the alias files of a
/// database ([`find_volume_paths`]).
pub(crate) type DbFiles = (Vec<Vec<u8>>, Vec<Vec<u8>>);

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:85-97
// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
/// The output's folder of a database name, for the removal before a build (`delete_blast_db` of
/// makeblastdb and makeprofiledb): the folder of the name as NCBI's look-up spells it
/// (`x_Tokenize`'s `FixDelimiters`, [`fix_delimiters`]: on Unix a `\` separates folders as a `/`
/// does, so `b\db` names `db` in `b`). It says whether the database a look-up found lies there
/// and which of its volumes and alias files do, however each path spells that folder (its
/// identity), each folder read once. The folder is made at the first comparison
/// ([`Self::compare`]): a removal that compares none (makeblastdb's, or makeprofiledb's of a name
/// found by its spelling, without a volume of the current directory noted) makes nothing.
pub(crate) struct OutputFolder<'n> {
    name: &'n [u8],
    folder: Option<PathBuf>,
    ids: FolderIds,
}

/// What the removal before a build takes of an old database that the look-up of the output's
/// name found outside the output's folder (in a directory of `BLASTDB` or of the registry's
/// `[BLAST] BLASTDB` that the command line did not name): the program's rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FoundOutside {
    /// All of its files that NCBI's removal takes: makeblastdb (whose name is from the root,
    /// found by its spelling, except in a working directory that NCBI cannot read, where a
    /// relative name is found along `BLASTDB` and that database is removed, as NCBI removes it,
    /// but for the volumes outside the output's folder that NCBI passes over for the working
    /// directory's, [`OldDbFiles::passed_over`]). A name with a double quote NCBI splits and does
    /// not find, so a database of that name there is kept ([`Self::Split`]); one with a space
    /// makeblastdb refuses.
    Removed,
    // PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
    /// Its files in the output's folder; the others are kept ([`OutputFolder::split`]):
    /// makeprofiledb.
    Split,
}

impl<'n> OutputFolder<'n> {
    /// The output's folder of the database name `name` (made when it is first compared).
    fn of(name: &'n [u8]) -> Self {
        Self {
            name,
            folder: None,
            ids: FolderIds::default(),
        }
    }

    /// [`Self::removing`] under makeprofiledb's rule: the output's folder where the database found
    /// lies outside it, else `None`.
    #[cfg(test)]
    pub(crate) fn outside(name: &'n [u8], found: &Found) -> Option<Self> {
        let (output, outside) = Self::removing(name, found, FoundOutside::Split);
        outside.then_some(output)
    }

    /// The output's folder of the database name `name` for the removal of the database that the
    /// look-up of the name found (`found`, [`find_volume_paths`] along this process's search
    /// path), and whether the program's rule `rule` splits that database as one that lies outside
    /// the folder ([`FoundOutside::Split`], [`Self::split`]). Under [`FoundOutside::Removed`]
    /// (makeblastdb) it is removed whole wherever the look-up found it, but for a name that NCBI's
    /// look-up splits and so does not find ([`is_split_name`]), and under [`FoundOutside::Split`]
    /// where the look-up found it by the name's spelling, removed as NCBI removes it
    /// ([`Found::by_spelling`]: a name from the root, or one found along the working directory as
    /// NCBI's look-up spells it, on Unix `c\d` searched as `c/d`): then no folder is read. Else the
    /// folders' identities tell (a directory of `BLASTDB` or of the registry's entry may also be
    /// the output's folder).
    pub(crate) fn removing(name: &'n [u8], found: &Found, rule: FoundOutside) -> (Self, bool) {
        let mut output = Self::of(name);
        let splits = rule == FoundOutside::Split || is_split_name(name);
        let outside = splits
            && !found.by_spelling
            && !output.compare(folder_of(&path_of_bytes(&found.path))).0;
        (output, outside)
    }

    /// Whether the file `path` lies in this folder ([`Self::compare`]).
    fn holds(&mut self, path: &[u8]) -> bool {
        self.compare(folder_of(&path_of_bytes(path))).0
    }

    /// Whether the folder `folder` is this one, by its spelling or its identity (`false` where
    /// neither tells), and its identity.
    fn compare(&mut self, folder: &Path) -> (bool, Option<FolderIdentity>) {
        let identity = self.ids.of(folder);
        let name = self.name;
        let own = self
            .folder
            .get_or_insert_with(|| folder_of(&path_of_bytes(&fix_delimiters(name))).to_path_buf());
        let here = self.ids.of(own);
        let same =
            folder.as_os_str() == own.as_os_str() || (identity.is_some() && identity == here);
        (same, identity)
    }

    /// The volumes and alias files `files` of a database found outside this folder
    /// ([`Self::removing`]), split by it: those in this folder, which the removal takes as NCBI's
    /// does, and the others, kept, as the files that the run's later look-ups take for absent
    /// (each volume with the files of the letter of `seqtype` that NCBI's removal names for it).
    /// The files of a volume share its folder, so the split reads each folder once
    /// for all of them. None of the files kept is a file the run writes: those are in this folder
    /// or, for a name with a `\` on Unix, hold the `\` in their own names, which no file of a
    /// database found does (its names are spelled with the delimiters fixed). A volume or alias
    /// file whose folder cannot be read is neither, unless it is spelled as this one.
    fn split(&mut self, files: DbFiles, seqtype: SeqType) -> (DbFiles, AbsentFiles) {
        let letter = seqtype.letter().as_bytes();
        let mut kept = Vec::new();
        let mut take = |paths: Vec<Vec<u8>>, volume: bool| -> Vec<Vec<u8>> {
            let mut here = Vec::new();
            for path in paths {
                let (inside, entry) = {
                    let file = path_of_bytes(&path);
                    let (inside, folder) = self.compare(folder_of(&file));
                    let name = file.file_name().map(|name| os_str_bytes(name).into_owned());
                    (inside, folder.zip(name))
                };
                if inside {
                    here.push(path);
                } else if let Some((folder, mut name)) = entry {
                    if volume {
                        name.push(b'.');
                        name.extend_from_slice(letter);
                    }
                    kept.push(Kept {
                        folder,
                        name,
                        volume,
                    });
                }
            }
            here
        };
        let (volumes, alias_files) = files;
        let removed = (take(volumes, true), take(alias_files, false));
        (removed, AbsentFiles(kept))
    }

    // PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
    // PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-848
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1574-1584
    // For each volume that an alias file names, NCBI's `FindVolumePaths` takes the volume of its
    // name in the working directory when its index file is there, else the one beside the alias
    // file, and `DeleteBlastDb` unlinks the files of each volume taken. LOSAT removes the volume
    // beside the alias file and keeps the working directory's (#2199-2); NCBI's run then finds
    // those gone, so the run's later look-ups take them for absent. In the output's folder (the
    // working directory is the output's folder) the run writes its own volumes, which those
    // look-ups must find: a volume there is not taken for absent, and only the output's own is
    // removed (`is_volume_of`).
    // PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:877-917
    // A name that an alias file names and that is neither in the working directory nor beside
    // the alias file NCBI's look-up restarts along the search path, and its removal unlinks
    // what that finds, also another database's files in a directory of `BLASTDB`. LOSAT
    // removes, of what it finds along `BLASTDB` or the registry's entry, the files in the
    // output's folder and keeps the others, which the run's later look-ups take for absent, as
    // NCBI's run finds them gone.
    /// The files of the database `listed` that its removal takes (its volumes and alias files:
    /// all of them, or of a database found `outside` this folder those in it, [`Self::split`];
    /// and those in it of the files that the restart of a name found along `BLASTDB` or the
    /// registry's entry, [`OldDbFiles::restarted`]), and the files kept that the run's later
    /// look-ups take for absent: those that [`Self::split`] keeps, and each volume of the
    /// current directory that NCBI's removal takes first ([`OldDbFiles::local_copies`]) that is
    /// neither in this folder nor a volume removed (beside its alias file, the current
    /// directory's own). With nothing restarted the split of the restarted files compares no
    /// folder.
    ///
    /// Of the volumes that NCBI's look-up passes over for the working directory's
    /// ([`OldDbFiles::passed_over`]) only those in this folder, the old database's own, are removed
    /// (exception #2199-2). The others, in the folder where the search path found the database or
    /// in a third one that its alias file names, are neither removed nor taken for absent: NCBI
    /// leaves them. The working directory's volumes that NCBI takes for them are removed where they
    /// are the output's own (`db`, `db.00` in this folder), as NCBI removes them; not where
    /// `GetCwd` does not read the working directory (NCBI looks for them in the root folder,
    /// `/db.pin`). With no volume passed over and no local copy no folder is compared (but for a
    /// name that NCBI's look-up splits, below).
    ///
    /// Of a database at the output's own path whose name NCBI's look-up splits
    /// ([`is_split_name`]), which NCBI's removal does not find, the old database's own files are
    /// removed (exception #2199): in this folder its alias file and its volumes, `db` or `db.00`,
    /// `db.01` and so on, numbered from 00 without a gap ([`own_names`]). A volume or alias file of
    /// another name or in another folder is neither removed nor taken for absent: NCBI leaves it.
    pub(crate) fn removal(
        &mut self,
        listed: OldDbFiles,
        outside: bool,
        seqtype: SeqType,
    ) -> (DbFiles, AbsentFiles) {
        let OldDbFiles {
            mut files,
            local_copies,
            passed_over,
            mut restarted,
        } = listed;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
        let own = is_split_name(self.name)
            .then(|| own_names(self.name, [&files, &restarted], &local_copies));
        if let Some(own) = &own {
            let is_own = |name: &[u8]| own.iter().any(|own| own == name);
            for (volumes, alias_files) in [&mut files, &mut restarted] {
                volumes.retain(|volume| {
                    if self.holds(volume) {
                        is_own(base_name(volume))
                    } else {
                        outside
                    }
                });
                alias_files.retain(|file| {
                    if self.holds(file) {
                        is_own(path_base_name(file))
                    } else {
                        outside
                    }
                });
            }
        } else {
            for volumes in [&mut files.0, &mut restarted.0] {
                volumes.retain(|volume| !passed_over.contains(volume) || self.holds(volume));
            }
        }
        for local in &local_copies {
            let volume = base_name(local);
            let is_own = match &own {
                Some(own) => own.iter().any(|own| own == volume),
                None => is_volume_of(volume, base_name(&fix_delimiters(self.name))),
            };
            if is_own && !dir_name(local).is_empty() && self.holds(local) {
                push_unique(&mut files.0, local.clone());
            }
        }
        let (mut removed, mut kept) = if outside {
            self.split(files, seqtype)
        } else {
            (files, AbsentFiles::default())
        };
        let ((volumes, alias_files), aside) = self.split(restarted, seqtype);
        for volume in volumes {
            push_unique(&mut removed.0, volume);
        }
        for file in alias_files {
            push_unique(&mut removed.1, file);
        }
        kept.0.extend(aside.0);
        for local in local_copies {
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
            // Where `GetCwd` does not read the working directory NCBI's removal names the volume in
            // the root folder (`/db.00.pin`): the working directory's stays and is found again.
            if dir_name(&local).is_empty() {
                continue;
            }
            let file = path_of_bytes(&local);
            let (here, folder) = self.compare(folder_of(&file));
            let (Some(folder), Some(name), false) = (folder, file.file_name(), here) else {
                continue;
            };
            let name = os_str_bytes(name);
            let beside = removed.0.iter().any(|volume| {
                let volume = path_of_bytes(volume);
                volume
                    .file_name()
                    .is_some_and(|other| os_str_bytes(other) == name)
                    && self.ids.of(folder_of(&volume)).as_ref() == Some(&folder)
            });
            if !beside {
                kept.0.push(Kept {
                    folder,
                    name: [name.as_ref(), b".", seqtype.letter().as_bytes()].concat(),
                    volume: true,
                });
            }
        }
        (removed, kept)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
/// Whether NCBI's look-up splits the database name `name` (`SeqDB_SplitQuoted`: at a space, and at
/// a double quote), so that it does not find the database.
pub(crate) fn is_split_name(name: &[u8]) -> bool {
    name.iter().any(|byte| matches!(byte, b' ' | b'"'))
}

/// Whether `volume` (a name without its folder) is that of a volume of the database `name`: the
/// name itself, or the name with a volume number (`db.00`).
fn is_volume_of(volume: &[u8], name: &[u8]) -> bool {
    volume.strip_prefix(name).is_some_and(|rest| {
        rest.is_empty()
            || rest
                .strip_prefix(b".")
                .is_some_and(|number| number.len() >= 2 && number.iter().all(u8::is_ascii_digit))
    })
}

/// The names of the own files of the database `name` among the files `listed` and the working
/// directory's volumes `local_copies`: its own name, and those of its volumes, which the writer
/// numbers from 00 without a gap (`db.2024` without the volumes before it is another database).
fn own_names(name: &[u8], listed: [&DbFiles; 2], local_copies: &[Vec<u8>]) -> Vec<Vec<u8>> {
    let name = fix_delimiters(name);
    let name = base_name(&name);
    let is_listed = |own: &[u8]| {
        local_copies.iter().any(|local| base_name(local) == own)
            || listed.iter().any(|(volumes, alias_files)| {
                volumes.iter().any(|volume| base_name(volume) == own)
                    || alias_files.iter().any(|file| path_base_name(file) == own)
            })
    };
    let mut own = vec![name.to_vec()];
    for index in 0u32.. {
        let volume = [name, format!(".{index:02}").as_bytes()].concat();
        if !is_listed(&volume) {
            break;
        }
        own.push(volume);
    }
    own
}

/// Where [`SearchPath::find_db`] found a database name, which it hands to its caller's `take`
/// ([`Self::into_path`]) before it drops the search path: a look-up takes nothing,
/// the removal before a build the output's folder ([`OutputFolder::removing`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Found {
    /// The name (fixed delimiters) joined with the directory of the search path that holds it;
    /// a rooted name itself.
    pub(crate) path: Vec<u8>,
    /// Whether the look-up found the name by its spelling, as the look-up's walk tells it: a
    /// name from the root, or a name found along a directory of the working directory's part of
    /// the search path ([`SearchPath::along_cwd`]), which NCBI's removal removes and which is
    /// removed whole here too. A name found in a directory of `BLASTDB` or of the registry's
    /// entry is not: then only the folders tell ([`OutputFolder::removing`]).
    by_spelling: bool,
}

impl Found {
    /// The found path and what `take` takes from where it was found.
    fn into_path<T>(self, take: impl FnOnce(&Self) -> T) -> (Vec<u8>, T) {
        let taken = take(&self);
        (self.path, taken)
    }
}

/// The working directory as `CDir::GetCwd` gives it: empty where it cannot be read, also for one
/// of 4095 bytes or more (`blastinput::ncbi_environment::ncbi_cwd`, which a test's count of
/// its reads counts).
fn ncbi_cwd() -> PathBuf {
    crate::blastinput::ncbi_environment::ncbi_cwd()
        .map(PathBuf::from)
        .unwrap_or_default()
}

/// [`ncbi_cwd`] as bytes, taken from the string that `getcwd` gave (no copy on Unix).
fn ncbi_cwd_bytes() -> Vec<u8> {
    crate::blastinput::ncbi_environment::ncbi_cwd()
        .map(crate::utils::os_bytes::os_string_into_bytes)
        .unwrap_or_default()
}

impl SearchPath {
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
    // `env.Get` gives the empty string for a variable that is not set
    // (ncbienv.cpp:109-130), and `NormalizePath` returns an empty string as
    // it is, so the string is `CWD::` without `BLASTDB` and without a
    // registry entry.
    /// The search path of a process whose current directory is `cwd`, whose
    /// environment variable `BLASTDB` is `blastdb` (`None`: not set) and
    /// whose registry has the entry `[BLAST] BLASTDB` with the value
    /// `registry` (`None`: no such entry;
    /// `blastinput::ncbi_environment::ApplicationSettings::blastdb`).
    pub fn new(cwd: &Path, blastdb: Option<&OsStr>, registry: Option<&[u8]>) -> Self {
        let cwd = path_bytes(cwd).into_owned();
        let blastdb = blastdb.map(os_str_bytes).unwrap_or_default();
        let splitter = path_splitter();
        let (mut path, cwd_settled) = normalize_path_settled(&cwd);
        let cwd_end = path.len();
        path.push(splitter);
        path.extend_from_slice(&normalize_path(&blastdb));
        path.push(splitter);
        if let Some(registry) = registry {
            path.extend_from_slice(&normalize_path(registry));
            path.push(splitter);
        }
        Self {
            cwd,
            path,
            cwd_end,
            cwd_settled,
            absent: AbsentFiles::default(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3708-3716
    /// The search path of this process: its current directory (the empty
    /// string when it cannot be read, as `CDir::GetCwd` gives), its
    /// environment variable `BLASTDB`, and `registry` as in [`Self::new`]. In a session's call the
    /// first two are those of the session's opening (`utils::files_read::search_environment`).
    pub fn from_environment(registry: Option<&[u8]>) -> Self {
        let (cwd, blastdb) = crate::utils::files_read::search_environment(|| {
            (ncbi_cwd(), std::env::var_os("BLASTDB"))
        });
        Self::new(&cwd, blastdb.as_deref(), registry)
    }

    /// The search path that holds the current directory only (`SeqDb::open`: `BLASTDB` and
    /// the registry are not consulted).
    pub(crate) fn current_dir() -> Self {
        Self::new(&ncbi_cwd(), None, None)
    }

    // PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
    // `s_DeleteMakeprofileDb` hands `-out` as given to `DeleteBlastDb`, whose
    // `CSeqDB::FindVolumePaths` looks a relative name up along the whole search path: where the
    // working directory does not hold the name, NCBI 2.17.0 removes the volume and alias files of
    // a database of it in a directory of `BLASTDB` or of the registry's `[BLAST] BLASTDB`, a
    // folder the command line did not name. LOSAT keeps the files of such a database that lie
    // outside the output's folder (`delete_makeprofile_db`), and the run's later look-ups take
    // them for absent, as NCBI's run does.
    /// This search path with the files `absent` taken for absent by every look-up along it (the
    /// name in each directory, the volumes and alias files that an alias file names, the local
    /// copy): the files that NCBI's removal before a build takes and LOSAT keeps
    /// ([`OutputFolder::removal`]), for the run's later look-ups along the search path:
    /// makeprofiledb's of its output name (`create_alias_file`) and makeblastdb's of its input
    /// databases (`copy_input_databases`; not where NCBI's look-up splits the output's name,
    /// [`is_split_name`]) and of the new database (`open_new_database`).
    pub(crate) fn without_files(mut self, absent: AbsentFiles) -> Self {
        self.absent = absent;
        self
    }

    /// Whether a look-up along this path takes the file `path` for absent
    /// ([`Self::without_files`]).
    pub(super) fn takes_absent(&self, path: &Path) -> bool {
        self.absent.contains(path)
    }

    /// The string NCBI names in its "No alias or index file found" message:
    /// the directories, each followed by the separator.
    pub fn as_bytes(&self) -> &[u8] {
        &self.path
    }

    /// `CDir::GetCwd()` held by this search path.
    pub(super) fn cwd_bytes(&self) -> &[u8] {
        &self.cwd
    }

    /// The working directory's `NormalizePath`, the first directory of this path, where it is
    /// settled ([`normalize_path_settled`]): a name found from the working directory lies in or
    /// under it, and [`normalize_path_from`] reads only the components below it.
    fn settled_cwd(&self) -> Option<&[u8]> {
        self.cwd_settled.then(|| &self.path[..self.cwd_end])
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:332-376
    // `s_SeqDB_TryPaths` splits the search path at the splitter and joins the name with
    // `SeqDB_MakeOSPath` of each piece, so the working directory's part is searched as its
    // pieces with fixed delimiters: on Unix `/x/c\d` as `/x/c/d`, `/x/a:b` as `/x/a` and `b`.
    // A database that these find is removed by NCBI's and dev's removal; the Owner's exception
    // #2082 is about a folder of `BLASTDB` or of the registry's entry, so it is removed whole
    // here too, wherever that spelling leads ([`Found::by_spelling`]).
    /// Whether `road`, a directory that a look-up along this path walks (a piece of this path's
    /// string, as [`split_search_dirs`] gives it), is one of the working directory's: whether it
    /// starts in the working directory's part of the string. A splitter ends that part, so no
    /// directory of the path crosses its end; no byte of either is read.
    fn along_cwd(&self, road: &[u8]) -> bool {
        self.path[..self.cwd_end]
            .as_ptr_range()
            .contains(&road.as_ptr())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:330-374
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:232-262
    // `fSplit_Tokenize` is `fSplit_MergeDelimiters` and `fSplit_Truncate` together
    // (ncbistr.hpp:2500-2510): empty directories are left out. With
    // `seqtype` the name is a database name and `s_SeqDB_DBExists` looks for
    // its alias file, then for its index file, inside one directory before
    // the next directory is tried; without it the name is a file name
    // ("exact"). A file exists when it is a regular file (`exists`).
    /// The first directory of the path that holds `dbname`, joined with it.
    fn find(&self, dbname: &[u8], seqtype: Option<SeqType>) -> Option<Vec<u8>> {
        self.find_recording(dbname, seqtype, None, None)
    }

    /// [`Self::find`], optionally recording every candidate file path tested (`record`), with
    /// the alias file `written` there before it is written ([`WrittenAlias`]). When `record` and
    /// `written` are `None` (the default engine path), nothing is recorded or allocated.
    #[inline]
    fn find_recording(
        &self,
        dbname: &[u8],
        seqtype: Option<SeqType>,
        record: Option<&mut Vec<Vec<u8>>>,
        written: Option<&WrittenAlias<'_>>,
    ) -> Option<Vec<u8>> {
        self.find_road(dbname, seqtype, record, written)
            .map(|(path, _)| path)
    }

    /// [`Self::find_recording`], with the directory of this path along which it found the name
    /// (a piece of its string, as the walk has it: [`Self::along_cwd`]).
    fn find_road(
        &self,
        dbname: &[u8],
        seqtype: Option<SeqType>,
        mut record: Option<&mut Vec<Vec<u8>>>,
        written: Option<&WrittenAlias<'_>>,
    ) -> Option<(Vec<u8>, &[u8])> {
        self.find_visiting(dbname, seqtype, written, |path, _| {
            if let Some(log) = record.as_deref_mut() {
                push_unique(log, path_bytes(path).into_owned());
            }
        })
    }

    /// The walk of [`Self::find_road`], with the alias file `written` there before it is written
    /// ([`WrittenAlias`]): each candidate file path that it tests goes to `visit`, in its order,
    /// with whether it is there (`found`: `written`, or a regular file, [`exists`], that this
    /// path does not take for absent, [`Self::takes_absent`]); the first found ends the walk, which
    /// gives it with the directory of this path along which it found it.
    fn find_visiting(
        &self,
        dbname: &[u8],
        seqtype: Option<SeqType>,
        written: Option<&WrittenAlias<'_>>,
        mut visit: impl FnMut(&Path, bool),
    ) -> Option<(Vec<u8>, &[u8])> {
        let mut present = |path: &Path| {
            let found = written.is_some_and(|file| file.is(path, self))
                || (exists(path) && !self.takes_absent(path));
            visit(path, found);
            found
        };
        for road in split_search_dirs(&self.path) {
            let attempt = combine_path(&fix_delimiters(road), dbname);
            let base = path_of_bytes(&attempt);
            let found = match seqtype {
                Some(seqtype) => DB_LOOKUP_EXTNS
                    .iter()
                    .any(|ext| present(&with_extension(&base, seqtype, ext))),
                None => present(&base),
            };
            if found {
                return Some((attempt, road));
            }
        }
        None
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:453-462
    // `exact` is true, so `s_SeqDB_TryPaths` takes the file name as it is
    // (the `dbtype` `'-'` is not used) and returns the first directory of the
    // search path in which `CFile::GetLength` finds a regular file of that
    // name; the search path is `CSeqDBAtlas::GenerateSearchPath()` (the
    // string of this `SearchPath`).
    /// `SeqDB_ResolveDbPath`: the first directory of the path that holds a
    /// regular file `filename`, joined with it (`None`: NCBI's empty string).
    pub fn resolve_file(&self, filename: &[u8]) -> Option<Vec<u8>> {
        self.find(filename, None)
    }

    /// [`Self::resolve_file`] of `filename`, handing every path that it checks to `visit` in its
    /// order, the one found last, with whether it is there (`found`; `taxdb::read_paths`).
    pub(super) fn resolve_file_visiting(
        &self,
        filename: &[u8],
        visit: impl FnMut(&Path, bool),
    ) -> Option<Vec<u8>> {
        self.find_visiting(filename, None, None, visit)
            .map(|(path, _)| path)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:464-470
    /// `SeqDB_ResolveDbPathNoExtension` of `dbname` and the type's letter: the first directory of
    /// the path that holds its alias file or its index file, joined with it (`None`: NCBI's
    /// empty string).
    pub(crate) fn resolve_db(&self, dbname: &[u8], seqtype: SeqType) -> Option<Vec<u8>> {
        self.find(dbname, Some(seqtype))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:249-275
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:332-392
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:140-181
    // `x_ResolveNames` finds the name in the directories of the search path
    // (`SeqDB_FindBlastDBPath`): a relative name is joined with each in turn, while
    // `SeqDB_CombinePath` gives a rooted name (`is_rooted`) itself in each of them, so a rooted
    // name is found where its alias or index file is, if the search path has a directory. A
    // search path without one (`[::]`: a working directory that `CDir::GetCwd` does not read, of
    // 4095 bytes or more, and neither `BLASTDB` nor the registry's entry) finds no name, a
    // rooted one included. The working directory that `GetCwd` reads is the first directory of
    // the path (`from_environment`, `current_dir`; it starts at the root, so `NormalizePath`
    // and the split at the splitter keep a directory of it), so the path's directories are read
    // only for a relative name and for a rooted one in a working directory that `GetCwd` does
    // not read; a rooted name whose files are not there is in none of them.
    /// `SeqDB_FindBlastDBPath` of the database `dbname` (fixed delimiters) along the search path
    /// that `make` makes (`from_environment` or `current_dir`), made only where the answer
    /// depends on its directories. `cwd` holds the working directory as `CDir::GetCwd` reads it
    /// (empty where it does not; the first directory of that path) once it is read: by the
    /// caller, else here for a rooted name that is there (whether `GetCwd` reads it decides),
    /// else it is the one that the made search path read, so that the look-up reads it at most
    /// once (twice, as dev's, where the caller read it and the name is relative, and for a rooted
    /// name in a working directory that `GetCwd` does not read);
    /// it is read wherever the database is found. Where the database is, with what `take`
    /// takes from where the look-up found it ([`Found`]: also whether by the name's spelling,
    /// which the walk of the search path tells without reading a directory's bytes again; the
    /// search path is dropped after `take`, before this returns, as on dev), else that search
    /// path (`None`: a rooted name that is not there), which NCBI's not-found message names.
    pub(crate) fn find_db<T>(
        make: &dyn Fn() -> SearchPath,
        cwd: &std::cell::OnceCell<Vec<u8>>,
        dbname: Vec<u8>,
        seqtype: SeqType,
        take: impl FnOnce(&Found) -> T,
    ) -> Result<(Vec<u8>, T), Option<SearchPath>> {
        let rooted = is_rooted(&dbname);
        if rooted {
            let there = {
                let base = path_of_bytes(&dbname);
                DB_LOOKUP_EXTNS
                    .iter()
                    .any(|ext| exists(&with_extension(&base, seqtype, ext)))
            };
            if !there {
                return Err(None);
            }
            if !cwd.get_or_init(ncbi_cwd_bytes).is_empty() {
                return Ok(Found {
                    path: dbname,
                    by_spelling: true,
                }
                .into_path(take));
            }
        }
        let search = make();
        match search.find_found(&dbname, seqtype) {
            Some(found) => {
                let found = found.into_path(take);
                // The working directory that the search path read (`from_environment`,
                // `current_dir`), moved out of it, where the caller has not read it.
                let _ = cwd.set(search.cwd);
                Ok(found)
            }
            None => Err(Some(search)),
        }
    }

    /// `SeqDB_FindBlastDBPath` of the database `dbname` (fixed delimiters) along this path, as a
    /// [`Found`]: where its alias or index file is, and whether the look-up found it by the name's
    /// spelling (a name from the root, or one found along a directory of the working directory's
    /// part of the path, [`Self::along_cwd`]), as [`Self::find_db`] and the removal's restart of a
    /// name that an alias file names ([`Noted::restart`]) tell it.
    fn find_found(&self, dbname: &[u8], seqtype: SeqType) -> Option<Found> {
        self.find_road(dbname, Some(seqtype), None, None)
            .map(|(path, road)| Found {
                path,
                by_spelling: is_rooted(dbname) || self.along_cwd(road),
            })
    }

    /// [`Self::resolve_db`], recording each path that it checks into `record` (once each).
    pub(crate) fn resolve_db_recording(
        &self,
        dbname: &[u8],
        seqtype: SeqType,
        record: &mut Vec<Vec<u8>>,
    ) -> Option<Vec<u8>> {
        self.find_recording(dbname, Some(seqtype), Some(record), None)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1807
// `keep_quote` is false for a `DBLIST` and for the names the reader opens
// (seqdbalias.cpp:85-88), true for the names of the reports (`report_names`).
// With `keep_quote`, the closing quote stays in the name and NCBI's step of `i` also
// skips the character after it (`"a"b` gives `"a"` alone).
fn split_quoted(dbname: &[u8], keep_quote: bool) -> Vec<&[u8]> {
    let mut dbs = Vec::new();
    let mut quoted = false;
    let mut begin = 0;
    let mut i = 0;
    while i < dbname.len() {
        let ch = dbname[i];
        if quoted {
            if ch == b'"' {
                if begin < i {
                    if keep_quote {
                        i += 1;
                    }
                    dbs.push(&dbname[begin..i]);
                }
                begin = i + 1;
                quoted = false;
            }
        } else if ch == b' ' {
            if begin < i {
                dbs.push(&dbname[begin..i]);
            }
            begin = i + 1;
        } else if ch == b'"' {
            if begin < i {
                dbs.push(&dbname[begin..i]);
            }
            begin = if keep_quote { i } else { i + 1 };
            quoted = true;
        }
        i += 1;
    }
    if begin < dbname.len() {
        dbs.push(&dbname[begin..]);
    }
    dbs
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:476-500
// `TruncateSpaces` drops `isspace` bytes at both ends (`db_argument_name`).
/// The names of the `-db` value `dbname` as NCBI's reports take them, one per database of
/// the list, each of which they open alone (`CAlignFormatUtil::GetBlastDbInfo`): split at
/// spaces with the double quotes kept, without white space at the ends, empty names left
/// out.
pub(crate) fn report_names(dbname: &[u8]) -> Vec<Vec<u8>> {
    split_quoted(dbname, true)
        .into_iter()
        .map(|name| super::db_argument_name_bytes(name).to_vec())
        .filter(|name| !name.is_empty())
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:689-710
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:406-436
// `SEQDB_ISEOL` of `x` is true for a newline or a carriage return (seqdbgeneral.hpp:192).
/// Reads the key / value lines of the alias file `text` as NCBI reads them: makes the tabs of each
/// value spaces, and gives `line` the bytes and the start and end of the key and of the value of
/// each line that has a key, in the order of the file.
fn alias_lines(text: &mut [u8], mut line: impl FnMut(&[u8], [usize; 4])) {
    let ep = text.len();
    let mut p = 0;
    while p < ep {
        while p < ep && text[p] == b' ' {
            p += 1;
        }
        let mut eolp = p;
        while eolp < ep && text[eolp] != b'\n' && text[eolp] != b'\r' {
            eolp += 1;
        }
        if eolp != p && text[p] != b'#' {
            let mut spacep = p;
            while spacep < eolp && text[spacep] != b' ' && text[spacep] != b'\t' {
                spacep += 1;
            }
            let name_end = spacep;
            while spacep < eolp && (text[spacep] == b' ' || text[spacep] == b'\t') {
                spacep += 1;
            }
            let mut end = eolp;
            while spacep < end && (text[end - 1] == b' ' || text[end - 1] == b'\t') {
                end -= 1;
            }
            for byte in &mut text[spacep..end] {
                if *byte == b'\t' {
                    *byte = b' ';
                }
            }
            if name_end != p {
                line(text, [p, name_end, spacep, end]);
            }
        }
        p = eolp + 1;
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:446-449
// A key that appears again replaces the earlier value: NCBI swaps the value into the map's entry
// of the name, a map's lookup per line. LOSAT looks up only the keys of `AliasKey`, so it keeps
// the place of the last value of each of them, a slot a key, made at the first of them: a line
// costs one match of its key, a file of many lines (a large file that is not an alias file, many
// lines of distinct first words) is read in time that grows with its size, not with the square of
// its lines, and a lookup is one index.
/// The values of the alias file `text` (`m_Values`).
fn read_values(mut text: Vec<u8>) -> AliasValues {
    let mut values: Option<Box<AliasSlots>> = None;
    alias_lines(&mut text, |bytes, [key, key_end, start, end]| {
        if let Some(key) = AliasKey::of(&bytes[key..key_end]) {
            values.get_or_insert_with(Box::default)[key as usize] = Some((start, end));
        }
    });
    AliasValues { text, values }
}

/// The start and end of the last value of each `AliasKey` in the bytes of an alias file.
type AliasSlots = [Option<(usize, usize)>; AliasKey::COUNT];

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.hpp:938
/// The keys of an alias file that LOSAT reads. NCBI keeps every key of the file in `m_Values` and
/// finds these there by their names; no other key is looked up.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum AliasKey {
    DbList,
    Title,
    MaskList,
    NSeq,
    Length,
    MinSeqLength,
    StatsNSeq,
    StatsTotLen,
    FirstOid,
    LastOid,
    OidList,
    OidMaskType,
    MembBit,
    GiList,
    TiList,
    SeqIdList,
    TaxIdList,
}

impl AliasKey {
    /// The number of keys.
    const COUNT: usize = AliasKey::TaxIdList as usize + 1;

    /// The key whose name in an alias file is `name`, its bytes compared as NCBI's map compares
    /// them (all of them, case kept); `None` for a name that LOSAT does not look up.
    fn of(name: &[u8]) -> Option<AliasKey> {
        Some(match name {
            b"DBLIST" => AliasKey::DbList,
            b"TITLE" => AliasKey::Title,
            b"MASKLIST" => AliasKey::MaskList,
            b"NSEQ" => AliasKey::NSeq,
            b"LENGTH" => AliasKey::Length,
            b"MIN_SEQ_LENGTH" => AliasKey::MinSeqLength,
            b"STATS_NSEQ" => AliasKey::StatsNSeq,
            b"STATS_TOTLEN" => AliasKey::StatsTotLen,
            b"FIRST_OID" => AliasKey::FirstOid,
            b"LAST_OID" => AliasKey::LastOid,
            b"OIDLIST" => AliasKey::OidList,
            b"OID_MASK_TYPE" => AliasKey::OidMaskType,
            b"MEMB_BIT" => AliasKey::MembBit,
            b"GILIST" => AliasKey::GiList,
            b"TILIST" => AliasKey::TiList,
            b"SEQIDLIST" => AliasKey::SeqIdList,
            b"TAXIDLIST" => AliasKey::TaxIdList,
            _ => return None,
        })
    }

    /// The key of the ID list of `kind`.
    fn of_list(kind: IdListKind) -> AliasKey {
        match kind {
            IdListKind::Gi => AliasKey::GiList,
            IdListKind::Ti => AliasKey::TiList,
            IdListKind::Si => AliasKey::SeqIdList,
            IdListKind::TaxId => AliasKey::TaxIdList,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.hpp:430
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.hpp:938
/// The values of an alias file as NCBI's reader keeps them (`m_Values`, a
/// `map<string, string>`), for the keys that LOSAT reads: the bytes of the file, the tabs of its
/// values made spaces, and for each `AliasKey` the start and end of its last value in them
/// (`None`: a file without any of them, and the top node).
#[derive(Debug, Default, Clone)]
pub(super) struct AliasValues {
    text: Vec<u8>,
    values: Option<Box<AliasSlots>>,
}

impl AliasValues {
    /// The value of the key `key` (`find` of `key` in `m_Values`).
    fn get(&self, key: AliasKey) -> Option<&[u8]> {
        let (start, end) = self.values.as_ref()?[key as usize]?;
        Some(&self.text[start..end])
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:117-139
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1743-1757
// `m_HasGiMask` starts true (seqdbalias.cpp:106). `MASKLIST` anywhere else (an alias file over
// the database, a database among several names, a deeper alias file) is passed over without a
// word: the volumes' mask columns are then the database's masks.
/// The names of the GI-indexed masks that NCBI's reader uses for the top node `root` of the
/// database given as `names` names (`CSeqDBAliasFile::GetMaskList` when `HasGiMask`): one name,
/// whose alias file (the root's one subnode) has `MASKLIST`, whose value is split as a list of
/// database names is. `None` otherwise. Each name is its bytes (NCBI's `std::string`: the
/// file names of the mask and its line of the names table; item K10a of line RG, 2026-11-24).
fn gi_mask_list(root: &AliasNode, names: usize) -> Option<Vec<Vec<u8>>> {
    let [subnode] = root.subnodes.as_slice() else {
        return None;
    };
    if names != 1 {
        return None;
    }
    let value = subnode.value(AliasKey::MaskList)?;
    Some(
        split_quoted(value, false)
            .into_iter()
            .map(<[u8]>::to_vec)
            .collect(),
    )
}

// No NCBI counterpart: the `-logfile` check (`report::log_inputs`, line WQA D26) counts the files
// that `blastdb_aliastool` reads when it opens the alias file that it has just written
// (`writedb::alias_file::create_alias_file`), before the file is there. The run writes the file
// into the folder of its name and then opens its name on the search path, whose first folder is
// the current one: the resolution then finds and reads the new file.
/// The alias files that a run writes before it opens its database: the resolution finds each,
/// and reads its bytes from it, wherever it looks for that file (`resolve_in_recording`).
pub(crate) struct WrittenAlias<'a> {
    /// Each file's path with its folder normalised (`written_identity`), and what the run writes
    /// into it.
    files: Vec<(Vec<u8>, &'a [u8])>,
    /// Whether the databases that the files' `DBLIST` names are not known (those of a list that
    /// the run reads once, which the `-logfile` check does not read): the resolution then reads
    /// each file without expanding its `DBLIST`, so what the file's own values name (its id
    /// list, `ComputeMasks`) is found, and none of its databases.
    names_unknown: bool,
}

impl<'a> WrittenAlias<'a> {
    /// The alias file `path` (relative to the current folder of `search`, as the run names it)
    /// holding `bytes` ([`Self::of_files`]), whose `DBLIST` names databases that are not known
    /// where `names_unknown`.
    pub(crate) fn new(
        path: &[u8],
        bytes: &'a [u8],
        names_unknown: bool,
        search: &SearchPath,
    ) -> Option<Self> {
        let written = Self::of_files(&[(path, bytes)], search)?;
        Some(Self {
            names_unknown,
            ..written
        })
    }

    /// The alias files `files` (paths relative to the current folder of `search`, as the run
    /// names them, and their bytes) that the run's write makes ([`run_creates`]): one that it
    /// cannot write is left out, and its reading finds what is on the disk. `None`: none.
    pub(crate) fn of_files(files: &[(&[u8], &'a [u8])], search: &SearchPath) -> Option<Self> {
        let files: Vec<(Vec<u8>, &'a [u8])> = files
            .iter()
            .filter(|(path, _)| {
                run_creates(&path_of_bytes(&combine_path(
                    &search.cwd,
                    &fix_delimiters(path),
                )))
            })
            .map(|&(path, bytes)| (written_identity(path, search), bytes))
            .collect();
        (!files.is_empty()).then_some(Self {
            files,
            names_unknown: false,
        })
    }

    /// What the run writes into the file `path`: `None` when it is none of these files.
    fn bytes_of(&self, path: &Path, search: &SearchPath) -> Option<&'a [u8]> {
        let path = path_bytes(path);
        self.files
            .iter()
            .find(|(identity, _)| {
                base_name(&path) == base_name(identity)
                    && written_identity(&path, search) == *identity
            })
            .map(|&(_, bytes)| bytes)
    }

    /// Whether `path` names one of these files.
    fn is(&self, path: &Path, search: &SearchPath) -> bool {
        self.bytes_of(path, search).is_some()
    }
}

// No NCBI counterpart: NCBI writes the alias files with an `ofstream` whose failure it does not
// check (writedb.cpp:374, :612-616); LOSAT's run ignores the failure likewise
// (`writedb::alias_file`). `File::create` opens an existing file to write it, through its links,
// and makes a missing one in its folder, also at the target of a link that names no file.
/// Whether the run's `File::create` of `at` succeeds, without changing anything: the `-logfile`
/// check's one form of that question, which it also asks of the files that the argument reader
/// opens (`report::run_files::disk_can_create`, which tells there how each kind of file is asked
/// without being emptied or waited for).
fn run_creates(at: &Path) -> bool {
    crate::report::run_files::disk_can_create(at.as_os_str()).is_ok()
}

/// `path` (relative to the current folder of `search`) with its folder normalised
/// (`normalize_path`, links followed): one text for the names of a file in a folder that exists,
/// and the path of a volume of several of an RPS search as NCBI finds it again from the current
/// folder (`rps::VolumeNamed::FoundAgain`).
pub(super) fn written_identity(path: &[u8], search: &SearchPath) -> Vec<u8> {
    let path = combine_path(&search.cwd, &fix_delimiters(path));
    let mut identity = normalize_path(dir_name(&path));
    identity.push(SEPARATOR);
    identity.extend_from_slice(base_name(&path));
    identity
}

struct Resolver<'a, 'r> {
    seqtype: SeqType,
    /// Alias files being expanded, outermost first.
    recurse: Vec<Vec<u8>>,
    /// The directory where a volume named in an alias file is looked for
    /// before the alias file's own directory: NCBI's "local copy", in the
    /// current directory (the working directory as the look-up read it,
    /// [`SearchPath::find_db`], or the directory that the caller gives).
    local_dir: Vec<u8>,
    /// NCBI's search path, when the name is resolved as a search program
    /// resolves it (`resolve_in`). `None`: the name is the path of one
    /// database (`resolve_one_name`), and names are looked for where they
    /// point only, except by the removal's listing, which restarts a name
    /// along its own search path ([`Noted::restart`]).
    search: Option<&'a SearchPath>,
    /// Optional recorder of every path checked or opened during resolution
    /// (`database_lookup_files`); `None` on the default engine path.
    record: Option<&'r mut Vec<Vec<u8>>>,
    /// When resolving a host-placed database (`resolve_one_name_as`), maps the host folder prefix
    /// (with trailing separator) to NCBI's database folder prefix for every diagnostic emitted
    /// while walking the alias tree.
    display_dir: Option<(Vec<u8>, Vec<u8>)>,
    /// The alias file that the run writes before it opens the database, which the resolution
    /// finds and reads as its bytes (`resolve_in_recording`); `None` on the engine's path.
    written: Option<&'a WrittenAlias<'a>>,
    /// The files that the resolution takes for absent ([`SearchPath::without_files`]): those of
    /// the search path (`resolve_in`), or those the caller gives (`resolve_one_found`); none
    /// (an empty list) except after the removal of a database before a build.
    absent: &'a AbsentFiles,
    /// What the removal's listing notes besides the tree ([`LocalCopy::Noted`]); `None`
    /// elsewhere.
    noted: Option<Noted<'a>>,
    /// A directory that [`normalize_path`] gives back unchanged ([`normalize_path_settled`]): the
    /// normalised directory of the name being expanded (`resolve_in_recording`), so that
    /// `normal_name` takes the volumes there without normalising the directory a second time,
    /// and reads only the components below it of a volume in a directory under it
    /// ([`normalize_path_under`]).
    settled_dir: Option<Vec<u8>>,
    /// The directory that [`Self::normal_dir`] normalised last in this resolution: the same bytes
    /// normalise to the same result while the files stay as they are (the ground of
    /// [`Self::settled_dir`]), so the volumes that follow it in one directory take its result as
    /// it is, wherever the directory lies.
    last_dir: Option<NormalDir>,
}

/// A directory normalised in a resolution ([`Resolver::normal_dir`]): its normal form, whether
/// that is settled, and its own bytes only where they differ from the normal form.
struct NormalDir {
    normal: Vec<u8>,
    settled: bool,
    /// The directory's bytes, where they are not those of `normal`.
    other: Option<Vec<u8>>,
}

impl NormalDir {
    /// The bytes of the directory.
    fn bytes(&self) -> &[u8] {
        self.other.as_deref().unwrap_or(&self.normal)
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
// PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
/// What the listing of a database for its removal before a build ([`find_volume_paths`],
/// [`LocalCopy::Noted`]) notes besides its tree: the volumes of the local copy's directory that
/// NCBI's rule takes first, and the files that NCBI's restart of a name along the search path
/// finds other than by the name's spelling.
struct Noted<'a> {
    /// The volumes of the local copy's directory that NCBI's rule takes first, each once, where
    /// the volumes are those beside the alias files ([`OldDbFiles::local_copies`]).
    local_copies: Vec<Vec<u8>>,
    /// The volumes that NCBI's rule passes over for those ([`OldDbFiles::passed_over`]).
    passed_over: Vec<Vec<u8>>,
    /// Makes the search path along which NCBI's look-up restarts a name that an alias file names
    /// and that is neither a local copy nor beside the alias file (`find_volume_paths`'
    /// `search`).
    make: &'a dyn Fn() -> SearchPath,
    /// That search path, made at the first restart (a listing that restarts none makes none and
    /// reads the working directory no more).
    search: Option<SearchPath>,
    /// The volumes (each once) and alias files that a restart found other than by the name's
    /// spelling, in a directory of `BLASTDB` or of the registry's `[BLAST] BLASTDB`, with those of
    /// the alias tree of an alias file found so ([`OldDbFiles::restarted`]).
    restarted: DbFiles,
}

impl<'a> Noted<'a> {
    /// Nothing noted yet, with the search path that `make` makes for a restart.
    fn new(make: &'a dyn Fn() -> SearchPath) -> Self {
        Self {
            local_copies: Vec::new(),
            passed_over: Vec::new(),
            make,
            search: None,
            restarted: DbFiles::default(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:877-917
    /// NCBI's restart of the name `entry` along the search path (`FindBlastDBPath`): where its
    /// alias or index file is, and whether it was found by the name's spelling
    /// ([`SearchPath::find_found`]).
    fn restart(&mut self, entry: &[u8], seqtype: SeqType) -> Option<Found> {
        let make = self.make;
        self.search
            .get_or_insert_with(make)
            .find_found(entry, seqtype)
    }

    /// Sets the volumes and alias files of the alias tree `node`, whose alias file a restart found
    /// other than by its name's spelling, apart from the database's tree ([`Self::restarted`]).
    fn set_aside(&mut self, node: &AliasNode) {
        let mut volumes = Vec::new();
        collect_volumes(node, &mut volumes);
        let mut alias_files = std::collections::BTreeSet::new();
        collect_alias_files(node, &mut alias_files);
        for volume in volumes {
            push_unique(&mut self.restarted.0, volume);
        }
        for file in alias_files {
            push_unique(&mut self.restarted.1, file);
        }
    }

    /// What was noted, without the files of the database's tree.
    fn into_listed(self) -> OldDbFiles {
        OldDbFiles {
            local_copies: self.local_copies,
            passed_over: self.passed_over,
            restarted: self.restarted,
            ..OldDbFiles::default()
        }
    }
}

/// Where the volumes that an alias file names, and that of a top-level name without a path
/// separator, are looked for.
#[derive(Clone, Copy)]
pub(super) enum LocalCopy<'a> {
    /// In the current directory, then in the alias file's (NCBI's rule).
    CurrentDir,
    /// In this directory, then in the alias file's: the rule above with the
    /// directory given by the caller.
    #[cfg_attr(not(test), allow(dead_code))]
    Dir(&'a [u8]),
    // PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
    /// In the alias file's directory, with the volume of the same name in the current
    /// directory, which NCBI's rule takes first, noted ([`Resolver::noted`]; the removal of a
    /// database before a build, [`find_volume_paths`]): a volume found there only is NCBI's, and
    /// so not missing. A name found in neither is restarted along the search path, as NCBI's
    /// look-up restarts it, and what that finds other than by the name's spelling is set apart
    /// ([`Noted::restart`], [`OldDbFiles::restarted`]).
    Noted,
    /// [`Self::Noted`] with the directory given by the caller for the current one.
    #[cfg_attr(not(test), allow(dead_code))]
    NotedIn(&'a [u8]),
}

impl Resolver<'_, '_> {
    fn display_bytes<'a>(&self, path: &'a [u8]) -> std::borrow::Cow<'a, [u8]> {
        if let Some((host, shown)) = &self.display_dir {
            if let Some(rest) = path.strip_prefix(host.as_slice()) {
                return std::borrow::Cow::Owned([shown.as_slice(), rest].concat());
            }
        }
        std::borrow::Cow::Borrowed(path)
    }

    fn display_path(&self, path: PathBuf) -> PathBuf {
        let Some((host, shown)) = &self.display_dir else {
            return path;
        };
        let bytes = path_bytes(&path);
        match bytes.strip_prefix(host.as_slice()) {
            Some(rest) => path_from_bytes([shown.as_slice(), rest].concat()),
            None => path,
        }
    }

    fn display_error(&self, error: SeqDbError) -> SeqDbError {
        match &self.display_dir {
            Some((host, shown)) => error.replace_path_prefix(host, shown),
            None => error,
        }
    }

    fn alias_path(&self, base: &[u8]) -> PathBuf {
        with_extension(&path_of_bytes(base), self.seqtype, "al")
    }

    fn index_path(&self, base: &[u8]) -> PathBuf {
        with_extension(&path_of_bytes(base), self.seqtype, "in")
    }

    #[inline]
    fn record_path(&mut self, path: &Path) {
        if let Some(log) = self.record.as_deref_mut() {
            push_unique(log, path_bytes(path).into_owned());
        }
    }

    #[inline]
    fn exists_recorded(&mut self, path: &Path) -> bool {
        self.record_path(path);
        self.is_written(path) || (exists(path) && !self.takes_absent(path))
    }

    /// Whether the resolution takes the file `path` for absent ([`Self::absent`]).
    fn takes_absent(&self, path: &Path) -> bool {
        self.absent.contains(path)
    }

    /// Whether `path` names the alias file that the run writes first ([`WrittenAlias`]).
    fn is_written(&self, path: &Path) -> bool {
        match (self.written, self.search) {
            (Some(file), Some(search)) => file.is(path, search),
            _ => false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:851-862
    // `m_ExpandLinks` is true for the alias file of a database that is opened
    // (seqdbalias.hpp:1005-1008, the default of `CSeqDBAliasFile`;
    // seqdbimpl.cpp:56 passes no value). The same lines stand at the three
    // other places where NCBI records a volume (seqdbalias.cpp:777-786,
    // 894-903) or a resolved name (seqdbalias.cpp:325-335).
    /// The name under which NCBI records the volume `base`: its directory
    /// normalised, with symbolic links followed. `resolve_one_name` keeps
    /// the name as it is.
    fn normal_name(&mut self, base: &[u8]) -> Vec<u8> {
        if self.search.is_none() {
            return base.to_vec();
        }
        let (dir, _) = self.normal_dir(dir_name(base));
        joined_name(dir, base_name(base))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
    // Where `CDir::GetCwd` gives the empty string (a path of 4095 bytes or more), NCBI finds the
    // local copy by its name alone, in the working directory, and records it as a file of the
    // root folder (`NormalizePath` of the empty string, a separator and the name): the open then
    // ends with "File (/db.pin) not found." `normal_name` gives a search program that name.
    // PD-LOSAT-NCBI-DEFECTS exception #2199 (Q-DELDB-LONG2=A, Q-DELDB-LONGCFG=A): where the
    // volume beside the alias file, or the name found, is that same file (`BLASTDB=.`),
    // makeblastdb's open takes it.
    /// The name of the volume `local`, a local copy that NCBI's rule takes before the volume
    /// `beside` ([`LocalCopy::CurrentDir`]), for a look-up without a search path: `local` itself,
    /// but where `GetCwd` does not read the working directory and `beside` lies in another folder
    /// NCBI's name of it, in the root folder. Folders are read only where `GetCwd` does not read
    /// the working directory.
    fn local_volume(&self, local: Vec<u8>, beside: &[u8]) -> Vec<u8> {
        if self.search.is_some() || !dir_name(&local).is_empty() {
            return local;
        }
        if same_folder(&local, beside) {
            return beside.to_vec();
        }
        joined_name(b"", &local)
    }

    /// [`normalize_path_settled`] of `dir`: the result of the directory normalised last where it
    /// has the same bytes ([`Self::last_dir`]), else read from a settled directory that holds it
    /// where there is one ([`normalize_path_from`]): the directory of the name being expanded
    /// ([`Self::settled_dir`]), else the working directory's ([`SearchPath::settled_cwd`]).
    fn normal_dir(&mut self, dir: &[u8]) -> (&[u8], bool) {
        let last = match self.last_dir.take() {
            Some(last) if last.bytes() == dir => last,
            _ => {
                let cwd = self.search.and_then(SearchPath::settled_cwd);
                let (normal, settled) = [self.settled_dir.as_deref(), cwd]
                    .into_iter()
                    .flatten()
                    .find_map(|settled| normalize_path_from(settled, dir))
                    .unwrap_or_else(|| normalize_path_settled(dir));
                let other = (normal != dir).then(|| dir.to_vec());
                NormalDir {
                    normal,
                    settled,
                    other,
                }
            }
        };
        let last = self.last_dir.insert(last);
        (&last.normal, last.settled)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:809-813
    // NCBI compares the names as they are spelled. A relative name such as `./a` or `../x/a` makes a
    // longer spelling of the same file at each pass, so NCBI opens the file again and again
    // (PD-LOSAT-NCBI-DEFECTS exception #2598).
    /// Whether the alias file `path` is one of those being expanded, however both are spelled: the
    /// same file name in the same folder ([`same_folder`]). A link of another folder to such a
    /// file is another alias file: its names are looked for beside the link.
    fn is_being_read(&self, path: &Path) -> bool {
        let path = path_bytes(path);
        self.recurse.iter().any(|name| {
            base_name(name) == base_name(&path) && (**name == *path || same_folder(name, &path))
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:829-840
    // NCBI, once the spelling of `./a` is too long to open, finds neither the alias file nor the
    // volume beside it, and takes the local copy: where the working directory is the alias file's
    // folder, that is the volume beside it (exception #2598). An absolute name repeats its
    // spelling, and is the error.
    /// Whether the entry `entry` (`base` with its folder) of the alias file `this_name`, an alias
    /// file being expanded, is the volume beside `this_name` for NCBI too: a relative name of
    /// `this_name` itself, in the working directory. The volume is asked for by the entry's own
    /// spelling, so that a session's record (`utils::files_read`) holds the name.
    fn is_own_volume(&mut self, entry: &[u8], base: &[u8], this_name: &[u8]) -> bool {
        !is_rooted(entry)
            && base_name(entry) == base_name(this_name)
            && same_folder(base, this_name)
            && same_folder(&combine_path(&self.local_dir, base_name(entry)), this_name)
            && self.exists_recorded(&self.index_path(base))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:203-222
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:453-460
    // `kSeqDBGroupAliasFileName` is "index.alx" (seqdbcommon.cpp:48), and
    // `FindBlastDBPath` of a `CSeqDB_Path` looks for that file name in the
    // directories of the search path (seqdbalias.hpp:285-300, "exact").
    // NCBI looks a name up in the group alias file before the alias file or
    // the volume of that name, and goes on when the group file has no entry
    // for it. LOSAT does not read group alias files, so the group file NCBI
    // would read is an explicit error whatever it holds.
    /// Rejects the group alias file that NCBI would consult for the alias
    /// file or volume `base`.
    fn reject_group_alias(&mut self, base: &[u8]) -> Result<(), SeqDbError> {
        let aset_path = combine_path(dir_name(base), GROUP_ALIAS_FILE);
        let found = match self.search {
            Some(search) => {
                search.find_recording(&aset_path, None, self.record.as_deref_mut(), self.written)
            }
            None => self
                .exists_recorded(&path_of_bytes(&aset_path))
                .then_some(aset_path),
        };
        match found {
            Some(group) => Err(SeqDbError::Unsupported {
                path: self.display_path(path_from_bytes(group)),
                message: "the directory has a group alias file; LOSAT does not read group \
                          alias files"
                    .to_string(),
            }),
            None => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:169-176
    /// Reads the alias file of `base` and expands its `DBLIST` (not that of a file that the run
    /// writes with names that are not known: [`WrittenAlias`]).
    fn alias_node(&mut self, base: &[u8]) -> Result<AliasNode, SeqDbError> {
        let path = self.alias_path(base);
        self.record_path(&path);
        // NCBI maps the alias file (`CSeqDBFileMemMap` made from `m_Atlas` and `path.GetPathS()`,
        // seqdbalias.cpp:662-667); a file that cannot be opened gives the
        // errors of `DbFile::open`.
        let written = self
            .written
            .zip(self.search)
            .and_then(|(file, search)| Some((file.bytes_of(&path, search)?, file.names_unknown)));
        let (bytes, names_unknown) = match written {
            Some((bytes, names_unknown)) => (bytes.to_vec(), names_unknown),
            None => (
                DbFile::open(&path)
                    .and_then(|file| file.read_all())
                    .map_err(|error| self.display_error(error))?,
                false,
            ),
        };
        let values = read_values(bytes);
        let dblist = values.get(AliasKey::DbList).unwrap_or(&[]);
        let entries: Vec<Vec<u8>> = split_quoted(dblist, false)
            .into_iter()
            .map(fix_delimiters)
            .collect();

        let this_name = path_bytes(&path).into_owned();
        let dir = dir_name(base);
        let mut node = AliasNode {
            this_name: Some(this_name.clone()),
            values,
            db_path: dir.to_vec(),
            ..AliasNode::default()
        };
        if names_unknown {
            return Ok(node);
        }
        self.recurse.push(this_name);
        let result = self.expand(&mut node, dir, base, &entries, false);
        self.recurse.pop();
        result.map(|()| node)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:740-926
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:877-917
    // `resolve_one_name` (no search path) does not take this last step and
    // keeps the names as they are written; `resolve_in` follows NCBI: the
    // name as the alias file writes it is looked up in the directories of the
    // search path, and a volume is recorded under its normalised name
    // (`normal_name`).
    //
    // NCBI does not test an alias file found by this last step against the
    // files being expanded: it expands it again. Where one alias file of the
    // cycle lies beside the alias file that names it, NCBI's next pass ends
    // at the check of that file (its error of mutually recursive alias
    // files); where every alias file of the cycle was found by this step,
    // NCBI recurses without end. LOSAT walks as NCBI does and reports the
    // second as an unsupported database (at the restart below).
    fn expand(
        &mut self,
        node: &mut AliasNode,
        db_path: &[u8],
        this_name: &[u8],
        db_list: &[Vec<u8>],
        skip_local: bool,
    ) -> Result<(), SeqDbError> {
        if db_list.is_empty() {
            let shown = self.display_bytes(this_name);
            return Err(SeqDbError::NotFound(
                [
                    b"No database names were found in alias file [".as_slice(),
                    shown.as_ref(),
                    b"].",
                ]
                .concat(),
            ));
        }
        for entry in db_list {
            if dir_name(entry).is_empty() && base_name(entry) == base_name(this_name) {
                let vol = self.normal_name(this_name);
                if self.record.is_some() {
                    let idx = self.index_path(&vol);
                    self.record_path(&idx);
                }
                push_unique(&mut node.vol_names, vol);
                continue;
            }

            let base = combine_path(db_path, entry);
            let new_db_path = self.alias_path(&base);
            if self.is_being_read(&new_db_path) {
                if self.is_own_volume(entry, &base, this_name) {
                    let volume = self.normal_name(this_name);
                    push_unique(&mut node.vol_names, volume);
                    continue;
                }
                return Err(SeqDbError::Format {
                    path: self.display_path(new_db_path),
                    message: "Illegal configuration: DB alias files are mutually recursive."
                        .to_string(),
                });
            }
            // NCBI looks a name up in the group alias file of its directory
            // before the alias file itself (`FindAliasPath` above,
            // seqdbalias.cpp:206-247); LOSAT does not read group alias files.
            self.reject_group_alias(&base)?;
            if self.exists_recorded(&new_db_path) {
                let subnode = self.alias_node(&base)?;
                node.subnodes.push(subnode);
                continue;
            }

            let mut found = None;
            let mut noted = false;
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:829-840
            // NCBI reads the working directory (`CDir::GetCwd`) for each volume that an alias
            // file names, where it looks for the volume's local copy, and for a top-level name; one
            // with a path separator skips the local copy (`m_SkipLocal`, seqdbalias.cpp:255-259) and
            // does not read it there. LOSAT reads it once for the whole look-up (`local_dir`).
            // The local copy, unless it is the volume beside the alias file as both are spelled
            // (the alias file's directory is the local copy's, told without making its path):
            // that file is checked below, once.
            let local_base = if skip_local || combines_to(&self.local_dir, base_name(entry), &base)
            {
                None
            } else {
                Some(combine_path(&self.local_dir, base_name(entry)))
            };
            if let Some(local_base) = local_base {
                let local_idx = self.index_path(&local_base);
                if let Some(log) = self.record.as_deref_mut() {
                    push_unique(log, path_bytes(&local_idx).into_owned());
                }
                if exists(&local_idx) && !self.takes_absent(&local_idx) {
                    match &mut self.noted {
                        Some(listing) => {
                            push_unique(&mut listing.local_copies, local_base);
                            noted = true;
                        }
                        None => found = Some(self.local_volume(local_base, &base)),
                    }
                }
            }
            if found.is_none() {
                let base_idx = self.index_path(&base);
                if self.exists_recorded(&base_idx) {
                    found = Some(base);
                }
            }
            if let Some(volume) = found {
                let volume = self.normal_name(&volume);
                if let (true, Some(listing)) = (noted, &mut self.noted) {
                    push_unique(&mut listing.passed_over, volume.clone());
                }
                push_unique(&mut node.vol_names, volume);
                continue;
            }
            // The volume that NCBI's look-up finds in the current directory only, noted: the
            // alias file names no volume beside it here.
            if noted {
                continue;
            }

            // PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
            // The restart along the search path: the search program's (`resolve_in`), or the
            // removal's own ([`Noted::restart`]). What the removal's restart finds other than by
            // the name's spelling (in a directory of `BLASTDB` or of the registry's entry: a
            // volume, or an alias file with its tree) is set apart from the database's tree
            // (`aside`, [`OldDbFiles::restarted`]); what it finds by the spelling joins the tree,
            // as NCBI's does.
            let written = self.written;
            let restarted = match (self.search, &mut self.noted) {
                (Some(search), _) => search
                    .find_recording(
                        entry,
                        Some(self.seqtype),
                        self.record.as_deref_mut(),
                        written,
                    )
                    .map(|path| (path, false)),
                (None, Some(listing)) => listing
                    .restart(entry, self.seqtype)
                    .map(|found| (found.path, !found.by_spelling)),
                (None, None) => None,
            };
            if let Some((result, aside)) = restarted {
                let new_alias = self.alias_path(&result);
                if self.exists_recorded(&new_alias) {
                    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:169,809-813,891
                    // NCBI expands the alias file that the restart finds (`x_AppendSubNode`,
                    // :891, pushed at :169) without the check of :809-813, so one already being
                    // expanded is expanded again. That pass walks as the one before it, so it
                    // ends at the first alias file of the cycle that lies beside the one naming
                    // it: the check above finds it on the stack (NCBI's error, which the removal
                    // before a build ignores as NCBI's `DeleteBlastDb` does). LOSAT goes on as
                    // NCBI does and ends at an alias file that a restart finds on the stack twice
                    // already: no alias file between its two entries lies beside the one naming
                    // it (the pass from the second entry would have ended there), and NCBI
                    // repeats that pass without end. Twice, not once: a link of the cycle that
                    // lies beside the alias file naming it is found on the stack only by the pass
                    // after the one that pushed it. How the top alias file is spelled
                    // (`resolve_in` normalises it) does not matter: the passes repeat their
                    // spellings from the first alias file that a restart found.
                    let entered = self
                        .recurse
                        .iter()
                        .filter(|name| **name == *path_bytes(&new_alias))
                        .count();
                    if entered >= 2 {
                        return Err(SeqDbError::Unsupported {
                            path: self.display_path(new_alias),
                            message: "the alias files name each other through the database \
                                      search path (NCBI BLAST+ does not end on them)"
                                .to_string(),
                        });
                    }
                    let subnode = self.alias_node(&result)?;
                    match (aside, &mut self.noted) {
                        (true, Some(listing)) => listing.set_aside(&subnode),
                        _ => node.subnodes.push(subnode),
                    }
                } else {
                    let idx = self.index_path(&result);
                    if self.exists_recorded(&idx) {
                        let volume = self.normal_name(&result);
                        let volumes = match (aside, &mut self.noted) {
                            (true, Some(listing)) => &mut listing.restarted.0,
                            _ => &mut node.vol_names,
                        };
                        push_unique(volumes, volume);
                    }
                }
                continue;
            }

            let shown_entry = self.display_bytes(entry);
            let shown_alias = self.display_bytes(this_name);
            return Err(SeqDbError::NotFound(
                [
                    b"Could not find volume or alias file (".as_slice(),
                    shown_entry.as_ref(),
                    b") referenced in alias file (",
                    shown_alias.as_ref(),
                    b").",
                ]
                .concat(),
            ));
        }
        Ok(())
    }
}

/// The name `base` in the directory `dir`, joined by one separator.
fn joined_name(dir: &[u8], base: &[u8]) -> Vec<u8> {
    let mut name = Vec::with_capacity(dir.len() + 1 + base.len());
    name.extend_from_slice(dir);
    name.push(SEPARATOR);
    name.extend_from_slice(base);
    name
}

fn push_unique(names: &mut Vec<Vec<u8>>, name: Vec<u8>) -> usize {
    match names.iter().position(|held| *held == name) {
        Some(at) => at,
        None => {
            names.push(name);
            names.len() - 1
        }
    }
}

/// Non-empty directory entries of a `BLASTDB`-formatted path list (`SearchPath::find`).
fn split_search_dirs(raw: &[u8]) -> impl Iterator<Item = &[u8]> {
    raw.split(|&byte| byte == path_splitter())
        .filter(|road| !road.is_empty())
}

/// A path that `search` gives, relative to its working directory when it lies inside it, so that
/// `run_files` matches it without making missing parent folders present; any other path as it is
/// (`database_files`, `taxdb::lookup_files`).
pub(super) fn under_working_directory(search: &SearchPath) -> impl Fn(&[u8]) -> Vec<u8> {
    let cwd = fix_delimiters(&search.cwd);
    let norm_cwd = normalize_path(&cwd);
    move |path| {
        strip_dir_prefix(path, &norm_cwd)
            .or_else(|| strip_dir_prefix(path, &cwd))
            .unwrap_or(path)
            .to_vec()
    }
}

/// Strips directory prefix `dir` (with its path separator) from `path`, returning the non-empty
/// relative tail when `path` lies strictly inside `dir`.
fn strip_dir_prefix<'a>(path: &'a [u8], dir: &[u8]) -> Option<&'a [u8]> {
    if dir.is_empty() {
        return None;
    }
    let rest = path.strip_prefix(dir)?;
    if dir.last() == Some(&SEPARATOR) {
        (!rest.is_empty()).then_some(rest)
    } else {
        let rest = rest.strip_prefix(&[SEPARATOR])?;
        (!rest.is_empty()).then_some(rest)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:2629-2668
// (`SeqDB_GetFileExtensions`, `SeqDB_GetLMDBFileExtensions`)
/// The path without extension of the database of `seqtype`, or of its volume, that the file `file`
/// is one of by its name (`db.00` for `db.00.phr`); `None` for a file with another extension.
pub(crate) fn database_of_file(file: &[u8], seqtype: SeqType) -> Option<&[u8]> {
    let dot = file.iter().rposition(|&byte| byte == b'.')?;
    let extension = file[dot + 1..].strip_prefix(seqtype.letter().as_bytes())?;
    VOLUME_EXTENSIONS
        .iter()
        .chain(&LMDB_EXTENSIONS)
        .any(|known| known.as_bytes() == extension)
        .then_some(&file[..dot])
}

// No NCBI counterpart: LOSAT Web reads `-logfile` and `windowmasker -out` against the files that
// reading `dbname` checks or opens, so a write name equal to a missing alias/index/group-alias or
// component file is refused instead of diverging from the command line, which creates the file
// and then reads it back (line WQA D19b); the command line refuses the same files for `-logfile`
// (line WQA D23, `report::log_inputs`), both from `SeqDb::read_paths` (line WQA D26).
/// The files that reading a BLAST database checks or opens ([`database_files`]), each once.
#[derive(Debug, Default)]
pub(crate) struct DatabaseFiles {
    /// The files whose presence the resolution and `ComputeMasks` check, a file made there
    /// changing what the opening reads (`DbReadPaths::looked_up`).
    pub(crate) looked_up: Vec<Vec<u8>>,
    /// The other files that reading the database opens: those of the alias files, the GI masks
    /// and the volumes found.
    pub(crate) found: Vec<Vec<u8>>,
    /// The files that it opens only if what the check has not read says so
    /// (`DbReadPaths::pending`, line WQA D41), with their paths as `found`'s.
    pub(crate) pending: Vec<super::PendingRead>,
}

/// The files that reading `dbname` (`seqtype`) along the engine's own
/// [`SearchPath::from_environment`] checks or opens for a run of `db_use`
/// ([`super::SeqDb::read_paths`]), with the paths
/// inside the working directory relative to it so `run_files` matches them without making missing
/// parent folders present.
pub(crate) fn database_files(
    dbname: &[u8],
    seqtype: SeqType,
    blastdb: Option<&[u8]>,
    db_use: super::DbUse,
) -> DatabaseFiles {
    let search = SearchPath::from_environment(blastdb);
    let read = super::SeqDb::read_paths(dbname, seqtype, &search, db_use);
    let relative_of = under_working_directory(&search);
    let mut seen = std::collections::HashSet::with_capacity(read.files.len());
    let mut files = DatabaseFiles {
        pending: read
            .pending
            .into_iter()
            .map(|mut pending| {
                let relative = relative_of(pending.file());
                match &mut pending {
                    super::PendingRead::Headers { file, .. }
                    | super::PendingRead::EntryBatch { file }
                    | super::PendingRead::GiMiss { file, .. } => *file = relative,
                }
                pending
            })
            .collect(),
        ..DatabaseFiles::default()
    };
    for (index, path) in read.files.iter().enumerate() {
        let relative = relative_of(path);
        if !seen.insert(relative.clone()) {
            continue;
        }
        if index < read.looked_up {
            files.looked_up.push(relative);
        } else {
            files.found.push(relative);
        }
    }
    files
}

/// Every file of [`database_files`] for `dbname`, the looked-up ones first, then those of its
/// `pending` files that the run's `-logfile` (`log`, its name as the argv gives it) may name (the
/// same last path component, which the run's own check of the name then compares in full) and
/// that the run reads ([`super::PendingRead::read`]; an `-entry_batch` that LOSAT Web does not
/// read counts every kind, and a bare number counts as no GI): a run without such a `-logfile`
/// reads no header for them (line WQA D41). A file of a complete id-index pair
/// (`PendingRead::in_files`) is among the files already and leaves them only where the
/// `-logfile` names that file (the same path from the working directory, normalized) and the run
/// does not read it.
pub(crate) fn database_lookup_files(
    dbname: &[u8],
    seqtype: SeqType,
    blastdb: Option<&[u8]>,
    db_use: super::DbUse,
    log: Option<&[u8]>,
) -> Vec<Vec<u8>> {
    let DatabaseFiles {
        mut looked_up,
        found,
        pending,
    } = database_files(dbname, seqtype, blastdb, db_use);
    looked_up.extend(found);
    let last_component = |path: &[u8]| -> Vec<u8> {
        let path = fix_delimiters(path);
        match path.iter().rposition(|&byte| byte == SEPARATOR) {
            Some(at) => path[at + 1..].to_vec(),
            None => path,
        }
    };
    if let Some(log) = log {
        let cwd = fix_delimiters(SearchPath::from_environment(blastdb).cwd_bytes());
        let full = |path: &[u8]| normalize_path(&combine_path(&cwd, &fix_delimiters(path)));
        let (log_name, log_full) = (last_component(log), full(log));
        let mut added = Vec::new();
        let mut dropped = std::collections::HashSet::new();
        for read in pending
            .iter()
            .filter(|read| last_component(read.file()) == log_name)
        {
            if read.in_files() {
                if full(read.file()) == log_full && !read.read(|| true, |_| true) {
                    dropped.insert(read.file());
                }
            } else if read.read(|| true, |_| true) {
                added.push(read.file().to_vec());
            }
        }
        looked_up.retain(|file| !dropped.contains(file.as_slice()));
        looked_up.extend(added);
    }
    looked_up
}

fn collect_volumes(node: &AliasNode, out: &mut Vec<Vec<u8>>) {
    out.extend(node.vol_names.iter().cloned());
    for subnode in &node.subnodes {
        collect_volumes(subnode, out);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:190-197
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:932-958
// The volumes are opened, and ordinal ids are given, in the sorted order of
// the volume names, not in `DBLIST` order.
//
// A volume reached from several nodes (an alias file and a name of `-db`, or
// two alias files) is one entry of the set, so it is opened once and its OIDs
// are numbered once; NCBI's walks still count it once per node that names it
// (`walk_totals`), and its OIDs are those of every path to it (`alias_oids`).
// A node lists a volume once however often its `DBLIST` names it
// (`push_unique`, seqdbalias.cpp:789-798, 864-873, 905-914). Volumes of the
// same base name in different directories (two databases of one name, `-db
// "d1/g d2/g"`) are opened in the order above, each with the LMDB file of its
// own directory (`lmdb_entries`), as NCBI does.
/// The volumes of the alias tree `root` in NCBI's order.
fn volumes_in_order(root: AliasNode) -> AliasTree {
    let mut volumes = Vec::new();
    collect_volumes(&root, &mut volumes);
    volumes.sort_by(|a, b| volume_order(a, b));
    volumes.dedup();
    AliasTree {
        root,
        volumes,
        gi_masks: None,
        names: NameTrees::default(),
    }
}

/// The order of the volumes `a` and `b` (paths without extension) in a database
/// (`volumes_in_order`).
pub(super) fn volume_order(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    path_base_name(a)
        .cmp(path_base_name(b))
        .then_with(|| a.cmp(b))
}

/// The tree of the top node `root` of a database given as `names` names (`resolve_in`).
fn tree_of_names(root: AliasNode, names: usize) -> AliasTree {
    let gi_masks = gi_mask_list(&root, names);
    AliasTree {
        gi_masks,
        ..volumes_in_order(root)
    }
}

/// The length of the directory of the top node of the resolved names `names`: their common
/// prefix cut back to a whole directory (a separator included).
fn common_dir(names: &[Vec<u8>]) -> usize {
    let first = names[0].as_slice();
    let mut common = names.iter().map(Vec::len).min().unwrap_or(0);
    common = common.saturating_sub(1);
    for other in &names[1..] {
        while common > 0 && first[..common] != other[..common] {
            common -= 1;
        }
    }
    while common > 0 && first[common - 1] != SEPARATOR {
        common -= 1;
    }
    common
}

/// The directory of the top node and the entry of its `DBLIST` for the resolved name `name`,
/// where the names' directory is its first `common` bytes (`common_dir`).
fn top_entry(name: &[u8], common: usize) -> (&[u8], &[u8]) {
    if common > 1 {
        name.split_at(common)
    } else {
        (b".", name)
    }
}

/// Whether the resolved name `name`, whose entry in the top node of its list is `entry` of
/// `db_dir`, starts from the same path where it is the only name: its expansion then gives the
/// same node. An entry `-` alone names the top node itself (`Resolver::expand`).
fn expands_as_alone(name: &[u8], db_dir: &[u8], entry: &[u8]) -> bool {
    let (own_dir, own_entry) = top_entry(name, common_dir(&[name.to_vec()]));
    own_entry != b"-" && combine_path(own_dir, own_entry) == combine_path(db_dir, entry)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:155-165
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:249-337
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:343-383
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:112-127
// The name is a list (`x_Tokenize`, cited at `resolve_one_name`): spaces
// separate databases and double quotes keep a name with spaces together.
// Several names are the databases of one search, the entries of the top
// alias node "-" as the names of a `DBLIST` are; a volume that two names give
// is listed once by the top node (`push_unique`), one that a name and an
// alias file give is opened once and counted by both (`volumes_in_order`). A
// name carries no extension: `db.pin` is looked for as `db.pin.pal` and
// `db.pin.pin`. A name with a path separator is joined to every
// directory of the search path like any other (an absolute name stays as it
// is, `combine_path`); it only turns off the look for a volume of the same
// base name in the current directory (`m_SkipLocal`).
/// Resolves `dbname`, the value of a search program's `-db`, as NCBI BLAST+
/// resolves it: the name is looked for in the directories of `search`, an
/// alias file before an index file inside each directory.
pub(super) fn resolve_in(
    dbname: &[u8],
    seqtype: SeqType,
    search: &SearchPath,
) -> Result<AliasTree, SeqDbError> {
    resolve_in_recording(dbname, seqtype, search, None, None)
}

/// [`resolve_in`], optionally recording every file path checked or opened (`record`) for
/// [`super::SeqDb::read_paths`], on `Ok` and on `Err` (the files checked up to the error), with
/// the alias file `written` there as its bytes ([`WrittenAlias`]). When `record` and `written`
/// are `None`, behavior and cost are unchanged.
pub(super) fn resolve_in_recording(
    dbname: &[u8],
    seqtype: SeqType,
    search: &SearchPath,
    record: Option<&mut Vec<Vec<u8>>>,
    written: Option<&WrittenAlias<'_>>,
) -> Result<AliasTree, SeqDbError> {
    if dbname.is_empty() {
        return Err(SeqDbError::NotFound(
            "Database name is required.".to_string().into(),
        ));
    }
    let names = split_quoted(dbname, false);
    // `x_ExpandAliases` on an empty list (cited at `Resolver::expand`).
    if names.is_empty() {
        return Err(SeqDbError::NotFound(
            "No database names were passed to CSeqDB::CSeqDB()."
                .to_string()
                .into(),
        ));
    }
    let mut resolver = Resolver {
        seqtype,
        recurse: Vec::new(),
        local_dir: search.cwd.clone(),
        search: Some(search),
        record,
        display_dir: None,
        written,
        absent: &search.absent,
        noted: None,
        settled_dir: None,
        last_dir: None,
    };

    // Every name is resolved before any is expanded; the first one not found
    // is the error.
    let mut resolved_names = Vec::with_capacity(names.len());
    // The length of the directory of each resolved name, where it is settled
    // (`Resolver::settled_dir`).
    let mut settled_dirs = Vec::with_capacity(names.len());
    let names: Vec<Vec<u8>> = names.into_iter().map(fix_delimiters).collect();
    for name in &names {
        // `db_path` is the name with the extension of an alias file, and
        // `db_path.FindBasePath()` takes that extension off again.
        let db_path = resolver.alias_path(name);
        let db_path = path_bytes(&db_path);
        resolver.reject_group_alias(&db_path)?;
        let Some(resolved) = search.find_recording(
            remove_extn(&db_path),
            Some(seqtype),
            resolver.record.as_deref_mut(),
            written,
        ) else {
            return Err(not_found(seqtype, name, search));
        };
        // `resolved_path` is the resolved name with the extension of an alias
        // file; its directory is normalised and its base name loses the extension.
        let resolved_path = resolver.alias_path(&resolved);
        let resolved_path = path_bytes(&resolved_path);
        let (dir, settled) = resolver.normal_dir(dir_name(&resolved_path));
        settled_dirs.push(settled.then_some(dir.len()));
        resolved_names.push(joined_name(dir, remove_extn(base_name(&resolved_path))));
    }

    // The common prefix of the resolved names, cut back to a whole directory
    // (a separator included), is the directory of the top node.
    let common = common_dir(&resolved_names);

    // The names that the reports open alone (`SeqDb::read_name_records`): all but a value that is
    // one name as it stands, whose reports read the database itself.
    let opened_alone = !matches!(report_names(dbname).as_slice(), [one] if one == dbname);
    let mut alone = NameTrees::default();
    if opened_alone {
        alone.names.reserve_exact(names.len());
        alone.volumes.reserve(names.len());
    }
    let mut root = AliasNode::default();
    // The top node is named "-" (seqdbalias.cpp:106, 127). One `expand` per
    // name: each has its own `m_SkipLocal`, and `expand` keeps no state from
    // one entry to the next but the node's volume list, which `push_unique` joins.
    for ((name, resolved), settled) in names.into_iter().zip(&resolved_names).zip(settled_dirs) {
        let (db_dir, entry) = top_entry(resolved, common);
        let skip_local = name.contains(&SEPARATOR);
        let mut own = AliasNode::default();
        resolver.settled_dir = settled.map(|len| resolved[..len].to_vec());
        resolver.expand(&mut own, db_dir, b"-", &[entry.to_vec()], skip_local)?;
        let kept = opened_alone && expands_as_alone(resolved, db_dir, entry);
        let subnodes = if kept {
            own.subnodes.clone()
        } else {
            Vec::new()
        };
        root.subnodes.append(&mut own.subnodes);
        let first = alone.volumes.len();
        for volume in own.vol_names {
            let place = push_unique(&mut root.vol_names, volume);
            if kept {
                alone.volumes.push(place);
            }
        }
        if kept {
            alone.push(name, subnodes, first);
        }
    }
    let tree = tree_of_names(root, resolved_names.len());
    alone.place_volumes(&tree.root.vol_names, &tree.volumes);
    Ok(AliasTree {
        names: alone,
        ..tree
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:311-320
/// The exception of a database name `name` of the molecule `seqtype` that `search` does not hold:
/// the name and the search path are the bytes of NCBI's strings.
fn not_found(seqtype: SeqType, name: &[u8], search: &SearchPath) -> SeqDbError {
    SeqDbError::NotFound(
        [
            b"No alias or index file found for ".as_slice(),
            seqtype.name().as_bytes(),
            b" database [",
            name,
            b"] in search path [",
            search.as_bytes(),
            b"]. Please verify the spelling of the BLAST database and its molecule type.",
        ]
        .concat(),
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:85-97
// This entry point is for a caller that holds the path of one database, not
// a list in the syntax above (`losat makeblastdb`, whose output name is one name
// by makeblastdb's own check): the name is not split, so a space or a double
// quote in it is a character of the path. NCBI has no such entry point: its
// reader splits every name it is given.
/// Resolves the one database `db_base` (a path without extension, taken as
/// it is): an alias file when `db_base.{p|n}al` exists, else the single
/// volume `db_base.{p|n}in`. `local_copy` says where the volumes named in an
/// alias file are looked for; `search` makes the search path whose directories `db_base` is looked
/// for in ([`SearchPath::find_db`], which makes it only where the answer depends on it) and that a
/// database which is not there names in NCBI's message. The callers read no masks: `MASKLIST` is
/// passed over (`AliasTree::gi_masks` is `None`).
#[cfg(test)]
pub(super) fn resolve_one_name(
    db_base: &[u8],
    seqtype: SeqType,
    local_copy: LocalCopy<'_>,
    search: &dyn Fn() -> SearchPath,
) -> Result<AliasTree, SeqDbError> {
    resolve_one_name_as(db_base, db_base, seqtype, local_copy, &NO_FILES, search)
}

/// When a database's files are placed in a host folder (`host_base`) different from NCBI's
/// `m_OutputDbName` (`report_base`), returns the host directory prefix and NCBI's directory prefix
/// (both including their trailing path separator, so root `/` is preserved) for rewriting paths in
/// diagnostics.
pub(super) fn host_display_dir(host_base: &[u8], report_base: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let host = fix_delimiters(host_base);
    let shown = fix_delimiters(report_base);
    if host == shown {
        return None;
    }
    let dir_prefix = |path: &[u8]| {
        path.iter()
            .rposition(|&byte| byte == SEPARATOR)
            .map(|at| path[..=at].to_vec())
    };
    Some((dir_prefix(&host)?, dir_prefix(&shown)?))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:85-97
/// Same as `resolve_one_name` (the tests' entry), but reports `report_name` (and rewrites the host folder prefix to
/// `report_name`'s folder in every diagnostic emitted while walking the alias tree) when files are
/// located at a host-placed path (`db_base`) different from NCBI's database name, and takes the
/// files `absent` for absent ([`SearchPath::without_files`]: those that the removal before
/// makeblastdb's build kept).
pub(super) fn resolve_one_name_as(
    db_base: &[u8],
    report_name: &[u8],
    seqtype: SeqType,
    local_copy: LocalCopy<'_>,
    absent: &AbsentFiles,
    search: &dyn Fn() -> SearchPath,
) -> Result<AliasTree, SeqDbError> {
    match resolve_one_found(
        db_base,
        report_name,
        seqtype,
        local_copy,
        absent,
        search,
        |_| (),
    ) {
        Ok(((), tree, _)) => tree,
        Err(made) => Err(not_found(
            seqtype,
            &fix_delimiters(report_name),
            &made.unwrap_or_else(search),
        )),
    }
}

/// [`resolve_one_name_as`] without NCBI's message of a database that is not there:
/// `Err(made)`, `made` the search path if the lookup made it ([`SearchPath::find_db`]). Where it
/// is there, what `take` takes from where the name was found (`find_db`'s answer: nothing for a
/// look-up, the output's folder for the removal before a build) with the tree, or with the
/// error of the files that the tree reads, and what the listing noted besides the tree
/// ([`LocalCopy::Noted`], [`Noted::into_listed`]; for the other rules only where the name was
/// found). The search path that
/// the look-up made is dropped before the tree is read, where dev drops it
/// ([`SearchPath::find_db`]); a restart of the removal's listing makes its own ([`Noted::restart`]).
fn resolve_one_found<T>(
    db_base: &[u8],
    report_name: &[u8],
    seqtype: SeqType,
    local_copy: LocalCopy<'_>,
    absent: &AbsentFiles,
    search: &dyn Fn() -> SearchPath,
    take: impl FnOnce(&Found) -> T,
) -> Result<(T, Result<AliasTree, SeqDbError>, OldDbFiles), Option<SearchPath>> {
    // The working directory is read at most once by the removal (`LocalCopy::Noted`), as by dev's
    // (twice, as by dev's, for a rooted name in a working directory that `GetCwd` does not read):
    // where `find_db` asks whether `GetCwd` reads it (a rooted name that is there), else by the
    // search path that `find_db` makes (a relative name), and that read is the local copy's
    // directory of the volumes that an alias file names; a listing that restarts a name reads it
    // once more, with the search path it makes (`Noted::restart`). A look-up
    // (`LocalCopy::CurrentDir`) reads it at once for the local copy, as dev's does (then its
    // search path reads it again for a relative name, as on dev).
    let cwd = std::cell::OnceCell::new();
    if matches!(local_copy, LocalCopy::CurrentDir) {
        let _ = cwd.set(ncbi_cwd_bytes());
    }
    let display_dir = host_display_dir(db_base, report_name);
    let name = fix_delimiters(db_base);
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:255-259
    // `m_SkipLocal`: the working directory's volume of the name is taken before the one that the
    // search path finds unless the name holds a path separator. makeblastdb's name is from the
    // root, but where `GetCwd` does not read the working directory; makeprofiledb's is as typed.
    let skip_local = name.contains(&SEPARATOR);
    let (found, taken) = SearchPath::find_db(search, &cwd, name, seqtype, take)?;
    let mut resolver = Resolver {
        seqtype,
        recurse: Vec::new(),
        local_dir: match local_copy {
            // `find_db` has read it wherever it finds the name (the read here is not reached).
            LocalCopy::CurrentDir | LocalCopy::Noted => {
                cwd.into_inner().unwrap_or_else(ncbi_cwd_bytes)
            }
            LocalCopy::Dir(dir) | LocalCopy::NotedIn(dir) => dir.to_vec(),
        },
        search: None,
        record: None,
        display_dir,
        written: None,
        absent,
        noted: matches!(local_copy, LocalCopy::Noted | LocalCopy::NotedIn(_))
            .then(|| Noted::new(search)),
        settled_dir: None,
        last_dir: None,
    };
    let mut root = AliasNode::default();
    // The top node is named "-" (seqdbalias.cpp:106, 127).
    let tree = resolver
        .expand(
            &mut root,
            b"",
            b"-",
            std::slice::from_ref(&found),
            skip_local,
        )
        .map(|()| volumes_in_order(root));
    let listed = resolver.noted.map(Noted::into_listed).unwrap_or_default();
    Ok((taken, tree, listed))
}

/// Calls `visit` with the kind of each id list of the alias files of the tree `node`
/// (`AliasNode::lists`, as `ComputeMasks` read them).
pub(super) fn for_each_list_kind(node: &AliasNode, visit: &mut dyn FnMut(IdListKind)) {
    for list in &node.lists {
        visit(list.kind);
    }
    for subnode in &node.subnodes {
        for_each_list_kind(subnode, visit);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:970-984
pub(super) fn collect_alias_files(node: &AliasNode, out: &mut std::collections::BTreeSet<Vec<u8>>) {
    if let Some(name) = &node.this_name {
        out.insert(name.clone());
    }
    for subnode in &node.subnodes {
        collect_alias_files(subnode, out);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1517-1532
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbatlas.cpp:101-104
// `CSeqDBImpl::FindVolumePaths` resolves the name along the search path of the atlas it makes
// (`GenerateSearchPath`: the working directory as `CDir::GetCwd` reads it, `BLASTDB`, the
// registry's `[BLAST] BLASTDB`), as `output_db_read_paths` does: `search` makes that path
// (`SearchPath::from_environment`). In a working directory that `GetCwd` does not read (4095
// bytes or more) a relative name is found in a directory of `BLASTDB` or the registry's entry,
// and that database is the one removed. The removal keeps the files of a database found outside
// the output's folder that lie outside that folder (`OutputFolder::removal`,
// PD-LOSAT-NCBI-DEFECTS exception #2082), so it is told where the name was found, also with the
// error of a database whose files cannot be listed. A database that is not there is NCBI's
// exception, which the caller (`DeleteBlastDb`) ignores: no message is made for it
// (`resolve_one_found`).
//
// The only caller is the removal of an existing database before a build
// (`DeleteBlastDb`), and for that use LOSAT departs from NCBI on purpose in
// three points (PD-LOSAT-NCBI-DEFECTS exceptions #2199 and #2199-2, at
// `writedb::build_db::delete_blast_db`, and #2342):
//
// * `db_base` is one name (`resolve_one_name`). NCBI splits it at spaces and
//   double quotes, fails to resolve the pieces of a path that has one, and
//   so removes only the LMDB files of the name, which it removes by the name
//   before this look-up; the volume and alias files of the existing database
//   stay.
// * A volume named in an alias file is looked for in the alias file's own
//   directory (an absolute name as it is). NCBI looks in the current
//   directory first ("local copy", seqdbalias.cpp:831-840, cited at
//   `Resolver::expand`), so `makeblastdb -out sub/db` over an existing
//   `sub/db.pal` removes the files `./db.00.*` of the current directory when
//   they exist, although they are not the files of `sub/db`. The volumes to
//   remove are those the alias file sits beside (PD-LOSAT-NCBI-DEFECTS
//   exception #2199-2). The volumes of the current directory that NCBI takes
//   are noted (`LocalCopy::Noted`, `OldDbFiles::local_copies`): the removal
//   keeps them, and the run's later look-ups take them for absent
//   (`OutputFolder::removal`), as NCBI's run finds them gone; a volume that is
//   there only is found, as NCBI finds it, so an alias file that names it is
//   removed with the volumes beside it. That is the rule for the volumes of
//   the output's folder. A volume outside it that NCBI passes over for the
//   current directory's (`OldDbFiles::passed_over`: one that an alias file
//   names, or the database itself for a name without a path separator) is
//   left as NCBI leaves it, wherever the database was found, and is there for
//   the run's later look-ups; the current directory's is removed, as NCBI
//   removes it, where it is the output's own (`db`, `db.00` in the output's
//   folder).
// * A volume named in an alias file that is neither in the current directory
//   nor beside the alias file NCBI restarts along the search path (the
//   working directory, `BLASTDB`, the registry's `[BLAST] BLASTDB`;
//   seqdbalias.cpp:877-917, cited at `Resolver::expand`), and its removal
//   unlinks what that finds, which may be another database's files in a
//   folder of `BLASTDB`, with the old alias file: makeblastdb's build then
//   ends with exit status 0 (probe P-D41OA-TOTr1 P1, 2026-12-23). LOSAT
//   restarts the name as NCBI does (`Noted::restart`), and what the restart
//   finds by the name's spelling (along the working directory) joins the
//   tree, as NCBI's; what it finds along `BLASTDB` or the registry's entry is
//   set apart (`OldDbFiles::restarted`): the removal takes of it the files in
//   the output's folder and keeps the others, which the run's later look-ups
//   take for absent (`OutputFolder::removal`, PD-LOSAT-NCBI-DEFECTS exception
//   #2342). The old alias file and the volumes beside it are removed, and
//   the build ends with exit status 0 with a new database that opens. Where
//   the restart finds nothing (no `BLASTDB`: probe P1ctl) the listing fails,
//   as NCBI's does, and each program ends as NCBI's does then: makeblastdb
//   removes only the LMDB files, so a build of one volume leaves the old
//   alias file beside the new volume and its final open ends with exit
//   status 2 ("Could not find volume or alias file ..."), and one of several
//   volumes, or one with `-gi_mask`, writes its own alias file over the old
//   one (`WriteDb::close_inner`, `make_alias`) and ends with exit status 0
//   (one volume with `-gi_mask`: NCBI's build ends with exit status 2 in any
//   case, PD-LOSAT-NCBI-DEFECTS exception 25); makeprofiledb removes its RPS
//   files up to the first missing volume number (as NCBI's loop,
//   makeprofiledb.cpp:689-710) and its LMDB files and ends with exit status
//   0: a build of one volume leaves the old alias file, which hides the new
//   volume; one of several writes the new alias file over the old one.
/// The files of the one database `db_base` for its removal: what `take` takes from where the name
/// was found (the directory of the search path joined with it, without the extension of its alias
/// or index file, and whether by the name's spelling: [`Found`]), before the files are read and
/// the search path dropped, its volumes (paths without extension, in NCBI's order), the paths of
/// the alias files that name them (`CSeqDB::FindVolumePaths` with `dbname`, `seqtype`, `paths`
/// and `alias_paths`, with the three differences above), the volumes of the current directory
/// that NCBI's rule takes first and the files that the restart of a name along that search path
/// sets apart ([`OldDbFiles`]), `db_base` found in the directories of the search path that
/// `search` makes; `None` where the search path does not hold it.
pub(crate) fn find_volume_paths<T>(
    db_base: &[u8],
    seqtype: SeqType,
    search: &dyn Fn() -> SearchPath,
    take: impl FnOnce(&Found) -> T,
) -> Option<VolumePaths<T>> {
    list_volume_paths(db_base, seqtype, LocalCopy::Noted, search, take)
}

/// [`find_volume_paths`] with the volumes of the local copy's directory of `local_copy` noted
/// (the tests give a directory for the current one, [`LocalCopy::NotedIn`]).
pub(super) fn list_volume_paths<T>(
    db_base: &[u8],
    seqtype: SeqType,
    local_copy: LocalCopy<'_>,
    search: &dyn Fn() -> SearchPath,
    take: impl FnOnce(&Found) -> T,
) -> Option<VolumePaths<T>> {
    let (taken, tree, noted) = resolve_one_found(
        db_base, db_base, seqtype, local_copy, &NO_FILES, search, take,
    )
    .ok()?;
    let listed = tree.map(|tree| {
        let mut alias_files = std::collections::BTreeSet::new();
        collect_alias_files(&tree.root, &mut alias_files);
        OldDbFiles {
            files: (tree.volumes, alias_files.into_iter().collect()),
            ..noted
        }
    });
    Some((taken, listed))
}

/// What [`find_volume_paths`] finds of a database: what its caller takes from where the name was
/// found, and the files of the database, or the error of a database whose files cannot be
/// listed.
pub(crate) type VolumePaths<T> = (T, Result<OldDbFiles, SeqDbError>);

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
// PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
/// The files of a database that its removal lists ([`find_volume_paths`]): its volumes beside
/// the alias files that name them and those alias files (`files`), the volumes of the
/// current directory (paths without extension) that NCBI's removal takes first for volumes that
/// the alias files name, or for the name itself where it holds no path separator
/// (`local_copies`), which [`OutputFolder::removal`] keeps (but the output's own, `db` or `db.00`
/// in the output's folder), those of `files` that NCBI passes over for them (`passed_over`), which
/// it leaves outside the output's folder, and the volumes and alias files that NCBI's restart of a
/// name along the search path finds other than by the name's spelling (`restarted`: in a directory
/// of `BLASTDB` or of the registry's `[BLAST] BLASTDB`), which it keeps outside the output's
/// folder.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct OldDbFiles {
    pub(crate) files: DbFiles,
    pub(crate) local_copies: Vec<Vec<u8>>,
    pub(crate) passed_over: Vec<Vec<u8>>,
    pub(crate) restarted: DbFiles,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1594
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1517-1532
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:203-222
/// The paths that `DeleteBlastDb` (`makeblastdb`, `makeprofiledb`) checks or reads for the output
/// database name `db_base`: `CSeqDB::FindVolumePaths` resolves it as any database name is
/// resolved (`resolve_in_recording`: the name split at spaces and double quotes, the group alias
/// file `index.alx` of its directory looked for first, then its alias file and index file in the
/// directories of `search`, the alias files and volumes it names, the volume of the same base
/// name in the current directory), and ignores the error of a name that does not resolve. The
/// files are recorded up to that error, as NCBI looks for them.
pub(crate) fn output_db_read_paths(
    db_base: &[u8],
    seqtype: SeqType,
    search: &SearchPath,
) -> Vec<Vec<u8>> {
    let mut recorded = Vec::new();
    let _ = resolve_in_recording(db_base, seqtype, search, Some(&mut recorded), None);
    recorded
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1578-1592
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:480-506
// `CSeqDB_TitleWalker` (seqdbalias.cpp:1011-1026) passes a volume's title and
// an alias file's `TITLE` to `SeqDB_JoinDelim`, which joins `m_Value` and `value` with `"; "`.
/// Appends the title of `node` to `title`: its `TITLE` when it has one, else
/// the titles below it joined with "; ".
pub(super) fn walk_title(
    node: &AliasNode,
    volume_title: &dyn Fn(&[u8]) -> Option<Vec<u8>>,
    title: &mut Vec<u8>,
) {
    if let Some(value) = node.value(AliasKey::Title) {
        join_delim(title, value);
        return;
    }
    for subnode in &node.subnodes {
        walk_title(subnode, volume_title, title);
    }
    for volume in &node.vol_names {
        if let Some(value) = volume_title(volume) {
            join_delim(title, &value);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1575-1596
// Every volume a node names is in the volume set (`volumes_in_order` takes them all), so
// `GetVol` finds it; a volume that several nodes name is accumulated once per node.
/// What NCBI's `WalkNodes` hands its walker: the value of a node that has the walker's key
/// (`AddString`; the walk does not go below that node) or a volume of a node without it
/// (`Accumulate`).
enum Reached<'a> {
    Value(&'a [u8]),
    Volume(&'a [u8]),
}

/// NCBI's `WalkNodes` with a walker whose key is `key`: `visit` takes what the walk reaches in
/// NCBI's order. The first exception of `visit` ends the walk, as the exception of `AddString`
/// leaves NCBI's.
fn walk_nodes<'a>(
    node: &'a AliasNode,
    key: AliasKey,
    visit: &mut dyn FnMut(Reached<'a>) -> Result<(), NcbiException>,
) -> Result<(), NcbiException> {
    if let Some(value) = node.value(key) {
        return visit(Reached::Value(value));
    }
    for subnode in &node.subnodes {
        walk_nodes(subnode, key, visit)?;
    }
    for volume in &node.vol_names {
        visit(Reached::Volume(volume))?;
    }
    Ok(())
}

/// The keys of NCBI's count walks (`walk_totals`). A value that does not convert fails the
/// walk of its key, where NCBI's reader runs that walk (`SeqDb::open_tree`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum WalkKey {
    Nseq,
    Length,
    MinSeqLength,
    StatsNseq,
    StatsTotlen,
}

/// What NCBI's walks of the alias tree give (`walk_totals`), each with the exception of the
/// first value of its key that does not convert.
#[derive(Debug)]
pub(super) struct AliasTotals {
    /// `CSeqDBAliasNode::GetNumSeqs`: `NSEQ`, else the volumes' OIDs (`int` of it is
    /// `GetNumSeqs`).
    pub nseq: Result<i64, NcbiException>,
    /// `CSeqDBAliasNode::GetTotalLength`: `LENGTH`, else the volumes' lengths.
    pub length: Result<u64, NcbiException>,
    /// `CSeqDBAliasNode::GetMinLength`: the smallest `MIN_SEQ_LENGTH`, 0 for a branch of
    /// volumes alone.
    pub min_seq_length: Result<i32, NcbiException>,
    /// `CSeqDBAliasNode::GetNumSeqsStats`: `STATS_NSEQ`, 0 for a branch of volumes alone.
    pub stats_nseq: Result<i64, NcbiException>,
    /// `CSeqDBAliasNode::GetTotalLengthStats`: `STATS_TOTLEN`, 0 for a branch of volumes
    /// alone.
    pub stats_totlen: Result<u64, NcbiException>,
}

impl Default for AliasTotals {
    /// The walks of a tree without the keys and without volumes (a placeholder until
    /// `walk_totals` runs).
    fn default() -> Self {
        Self {
            nseq: Ok(0),
            length: Ok(0),
            min_seq_length: Ok(0),
            stats_nseq: Ok(0),
            stats_totlen: Ok(0),
        }
    }
}

impl AliasTotals {
    /// The exception of the walk of `key`, if its walk failed.
    pub fn error(&self, key: WalkKey) -> Option<&NcbiException> {
        match key {
            WalkKey::Nseq => self.nseq.as_ref().err(),
            WalkKey::Length => self.length.as_ref().err(),
            WalkKey::MinSeqLength => self.min_seq_length.as_ref().err(),
            WalkKey::StatsNseq => self.stats_nseq.as_ref().err(),
            WalkKey::StatsTotlen => self.stats_totlen.as_ref().err(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1189-1204
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1257-1260
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1290-1305
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1107-1147
// `CSeqDB_NSeqsStatsWalker` and `CSeqDB_TotalLengthStatsWalker` are the `NSEQ` and `LENGTH`
// walkers with the keys `STATS_NSEQ` and `STATS_TOTLEN` and the empty `Accumulate` quoted
// above (seqdbalias.cpp:1241-1262, 1342-1363). A volume's `GetMinLength` is its index file's
// `m_MinLen`, which no index file sets (seqdbfile.cpp:142 starts it at 0; the formats store
// none), so a branch of volumes alone makes the minimum 0. NCBI adds to an `Int8` with
// signed overflow undefined; only the `int` of the sum is ever read (`x_GetNumSeqs`,
// `GetNumSeqsStats`), whose 32 bits a wrapping sum gives as any wider sum would. The
// unsigned sums of the lengths wrap as NCBI's `Uint8` does.
/// NCBI's walks of the counts of the alias tree `root`; `volume` gives the number of OIDs and
/// the total length of a volume path (`GetNumOIDs`, an `int`, negative for a stored count of
/// 2^31 or more; `GetVolumeLength`). The values parse
/// with NCBI's `NStr` functions and flags (`NSEQ`, `STATS_NSEQ`: `StringToInt8`; `LENGTH`,
/// `STATS_TOTLEN`: `StringToUInt8`; `MIN_SEQ_LENGTH`: `StringToUInt`, read as an `int`).
pub(super) fn walk_totals(root: &AliasNode, volume: &dyn Fn(&[u8]) -> (i32, u64)) -> AliasTotals {
    let mut nseq: i64 = 0;
    let nseq = walk_nodes(root, AliasKey::NSeq, &mut |reached| {
        let add = match reached {
            Reached::Value(value) => string_to_int8(value, 0)?,
            Reached::Volume(path) => i64::from(volume(path).0),
        };
        nseq = nseq.wrapping_add(add);
        Ok(())
    })
    .map(|()| nseq);
    let mut length: u64 = 0;
    let length = walk_nodes(root, AliasKey::Length, &mut |reached| {
        let add = match reached {
            Reached::Value(value) => string_to_uint8(value)?,
            Reached::Volume(path) => volume(path).1,
        };
        length = length.wrapping_add(add);
        Ok(())
    })
    .map(|()| length);
    let mut min = i32::MAX;
    let min_seq_length = walk_nodes(root, AliasKey::MinSeqLength, &mut |reached| {
        // `new_min` (an `int`) is set from `NStr::StringToUInt` of `value`: a value of 2^31 or more
        // is a negative `int`.
        let new_min = match reached {
            Reached::Value(value) => string_to_uint(value)? as i32,
            Reached::Volume(_) => 0,
        };
        min = min.min(new_min);
        Ok(())
    })
    .map(|()| min);
    let mut stats_nseq: i64 = 0;
    let stats_nseq = walk_nodes(root, AliasKey::StatsNSeq, &mut |reached| {
        if let Reached::Value(value) = reached {
            stats_nseq = stats_nseq.wrapping_add(string_to_int8(value, 0)?);
        }
        Ok(())
    })
    .map(|()| stats_nseq);
    let mut stats_totlen: u64 = 0;
    let stats_totlen = walk_nodes(root, AliasKey::StatsTotLen, &mut |reached| {
        if let Reached::Value(value) = reached {
            stats_totlen = stats_totlen.wrapping_add(string_to_uint8(value)?);
        }
        Ok(())
    })
    .map(|()| stats_totlen);
    AliasTotals {
        nseq,
        length,
        min_seq_length,
        stats_nseq,
        stats_totlen,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1963-2014
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:2094-2097
// The rest of the range is cited at `OidRange::bounds`. NCBI's constructor runs this first
// (`m_Aliases.HasFilters()`, seqdbimpl.cpp:96), before any count walk. The path of `OIDLIST` is
// its value joined to the directory of the alias file (`combine_path`: an absolute value stays as
// it is, an empty one is the directory); when that is not a regular file (`exists`) and the node
// names volumes itself, it is the value joined to the directory of the first of them (probes I5,
// I7, I8 and I1b of line RG D1b: a volume found through `BLASTDB` or in the current directory
// moves it there). The file is read where NCBI builds its OID list (`alias_oids`). `OID_MASK_TYPE`
// is converted only beside `OIDLIST` (probe E_abc_no_oidlist of line RG D1b: `OID_MASK_TYPE abc`
// without it is never read), after its path; its errors are those of `FIRST_OID` (probes E_t_abc,
// E_t_4294967296, E_t_empty; a conversion error of `FIRST_OID` comes first, E_order_first).
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:2016-2090
// After `OIDLIST` come `GILIST`, `TILIST`, `SEQIDLIST`, then `MEMB_BIT` (`NStr::StringToUInt`),
// then `TAXIDLIST`, in that exact order. A list value with a space names several lists, which
// NCBI refuses with a `CSeqDBException` naming the alias file's directory (probes b11 f4 and g2 of
// line RG D1c: before any file is read, also under `NSEQ` and `LENGTH`). The path is the value
// joined to that directory, with no other place tried (probes b10 of D1c).
/// `ComputeMasks` of the top node: `FIRST_OID`, then `LAST_OID` (`NStr::StringToUInt`), then the
/// path of `OIDLIST` and its `OID_MASK_TYPE` (`NStr::StringToUInt`), then `GILIST`, `TILIST` and
/// `SEQIDLIST`, then `MEMB_BIT` (`NStr::StringToUInt`), then `TAXIDLIST`, of every node from the
/// top down, a node before its sub-nodes; the first value that does not convert is the error
/// (`SeqDbError::Ncbi`), as is a value naming several lists (`SeqDbError::NotFound`).
pub(super) fn compute_masks(node: &mut AliasNode) -> Result<(), SeqDbError> {
    compute_masks_recording(node, None)
}

/// [`compute_masks`], optionally recording every `OIDLIST` (primary and first-volume fallback when
/// primary is missing) and id-list path checked or resolved (`record`, for
/// [`super::SeqDb::read_paths`]). When `record` is `None` (the default engine path), nothing is
/// recorded or allocated.
pub(super) fn compute_masks_recording(
    node: &mut AliasNode,
    mut record: Option<&mut Vec<Vec<u8>>>,
) -> Result<(), SeqDbError> {
    let convert = |value: &[u8]| string_to_uint(value).map_err(SeqDbError::Ncbi);
    let first_oid = node.value(AliasKey::FirstOid).map(convert).transpose()?;
    let last_oid = node.value(AliasKey::LastOid).map(convert).transpose()?;
    if first_oid.is_some() || last_oid.is_some() {
        node.range = Some(OidRange {
            first_oid,
            last_oid,
        });
    }
    if let Some(value) = node.value(AliasKey::OidList) {
        let mut path = combine_path(&node.db_path, value);
        if let Some(log) = record.as_deref_mut() {
            push_unique(log, path.clone());
        }
        if !exists(&path_of_bytes(&path)) {
            if let Some(first) = node.vol_names.first() {
                path = combine_path(dir_name(first), value);
                if let Some(log) = record.as_deref_mut() {
                    push_unique(log, path.clone());
                }
            }
        }
        node.oid_list = Some(path);
        node.oid_mask_type = node
            .value(AliasKey::OidMaskType)
            .map(convert)
            .transpose()?
            .unwrap_or(0);
    }
    node.lists.clear();
    for kind in IdListKind::ALL {
        if kind == IdListKind::TaxId {
            node.memb_bit = node.value(AliasKey::MembBit).map(convert).transpose()?;
        }
        let Some(value) = node.value(AliasKey::of_list(kind)) else {
            continue;
        };
        if value.contains(&b' ') {
            return Err(SeqDbError::NotFound(
                [
                    b"Alias file (".as_slice(),
                    &node.db_path,
                    b") has multiple ",
                    kind.multiple_words().as_bytes(),
                    b" (",
                    value,
                    b").",
                ]
                .concat(),
            ));
        }
        let path = combine_path(&node.db_path, value);
        if let Some(log) = record.as_deref_mut() {
            push_unique(log, path.clone());
        }
        node.lists.push(AliasList { kind, path });
    }
    for subnode in &mut node.subnodes {
        compute_masks_recording(subnode, record.as_deref_mut())?;
    }
    Ok(())
}

/// Whether some node of the tree has a filter, an OID range, an OID list, an id list or a
/// membership bit (`CSeqDB_FilterTree::HasFilter`).
pub(super) fn has_filters(node: &AliasNode) -> bool {
    node.range.is_some()
        || node.oid_list.is_some()
        || !node.lists.is_empty()
        || node.memb_bit.is_some()
        || node.subnodes.iter().any(has_filters)
}

/// Whether the alias tree under `node` names an id list that NCBI's OID list translates
/// (`GILIST`, `TILIST`, `SEQIDLIST`, and on a version 5 database `TAXIDLIST`): its translation
/// then depends on the search's list ([`super::filter::DeflineRule`]).
pub(super) fn reads_id_lists(node: &AliasNode, version5: bool) -> bool {
    node.lists
        .iter()
        .any(|list| version5 || !matches!(list.kind, IdListKind::TaxId))
        || node
            .subnodes
            .iter()
            .any(|sub| reads_id_lists(sub, version5))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1510-1556
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1598-1611
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-112
// The explorer looks at the keys, not at their values (probe K1: `NSEQ abc` beside `OIDLIST`
// is never converted), and the walk does not go below a node whose `Explore` ends it. A
// `TAXIDLIST` asks for the scan on a version 4 database too, where no pass reads it (probe
// b2_v4_tx_info of line RG D1c).
/// Whether NCBI's constructor scans the totals of the included OIDs for the alias tree under
/// `node` (`NeedTotalsScan`): a node with `GILIST`, `TILIST`, `SEQIDLIST`, `TAXIDLIST` or
/// `OIDLIST` is reached without passing a node that has both `NSEQ` and `LENGTH`.
pub(super) fn needs_totals_scan(node: &AliasNode) -> bool {
    if node.value(AliasKey::NSeq).is_some() && node.value(AliasKey::Length).is_some() {
        return false;
    }
    if PATH_KEYS.iter().any(|&key| node.value(key).is_some()) {
        return true;
    }
    node.subnodes.iter().any(needs_totals_scan)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:80-99
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:338-348
// `x_Setup` ORs the bit set of each volume (`volume_set`) into `m_AllBits`, a bit array over
// every OID, all clear. That set becomes the special all-set only by the copy of a volume's
// special all-set that covers every OID: the `-db` names reach one volume (that holds OIDs), and
// at least one path of the alias tree to it crosses no `FIRST_OID`-`LAST_OID` range that cuts
// the volume and no OID list (a union of special sets stays special only when one covers the
// others; two ranges whose union is the volume make a bit array; an OID list is a bit array).
// Its `m_Bits` then takes the empty vector of the copy, and keeps the array of the volume set as
// its capacity (`vector::operator=` reuses the storage).
/// What the filters of an alias tree make of NCBI's OID list (`CSeqDBOIDList::x_Setup`,
/// [`alias_oids`]).
#[derive(Debug)]
pub(super) struct AliasOids {
    /// The OIDs the tree includes, one bit per OID of the bit set (bit `oid % 64` of word
    /// `oid / 64`). `None` when no node has a filter: NCBI builds no OID list then, and every
    /// OID is included.
    pub words: Option<Vec<u64>>,
    /// The shape of NCBI's `m_AllBits` after the alias tree's volume loop and version 5 Pass 2.
    pub all_bits_shape: BitSetShape,
    /// The `OID_MASK_TYPE` that each volume of `volumes` (in their order) is left with
    /// (`CSeqDBVol::SetOidMaskType`, [`volume_set`]): 0 for a volume that no OID list reaches.
    pub mask_types: Vec<u32>,
    /// The `MEMB_BIT` that each volume of `volumes` (in their order) is left with
    /// (`CSeqDBVol::SetMemBit`, [`volume_set`]): 0 for a volume that no membership bit reaches.
    pub memb_bits: Vec<u32>,
    /// The id lists attached to each volume of `volumes` (in their order) for NCBI's filtered
    /// header read (`CSeqDBVol::AttachVolumeGiList`, [`ListSet`]): none for a volume that no
    /// list reaches.
    pub lists: Vec<Vec<std::sync::Arc<AliasIdList>>>,
}

/// A volume of the alias tree as [`alias_oids`] reads it: its path without extension and its
/// OIDs ([`super::VolumeRange`]) and its count as NCBI's `int` (`GetNumOIDs`), with which NCBI
/// opens its ISAM files when it is not 0.
#[derive(Debug, Clone, Copy)]
pub(super) struct TreeVolume<'a> {
    pub name: &'a [u8],
    pub range: super::VolumeRange,
    pub count: i32,
}

impl TreeVolume<'_> {
    /// NCBI's signed `OIDStart` for this volume.
    fn raw_start(self) -> i32 {
        self.range.start()
    }

    /// NCBI's signed `OIDEnd` (sum of `OIDStart` and `GetNumOIDs`) for this volume.
    fn raw_end(self) -> i32 {
        self.range.start() + self.count
    }

    /// NCBI's `size_t` `[OIDStart, OIDEnd)` range for `CSeqDB_BitSet` (`x_ComputeFilters`).
    fn frame(self) -> Frame {
        Frame {
            start: bound(self.raw_start()),
            end: bound(self.raw_end()),
        }
    }
}

/// The OIDs that the alias tree `root` includes and the shape of NCBI's bit set of them:
/// `volumes` are the volumes in NCBI's order, of the sequence type `seqtype`, `version5` whether
/// NCBI reads the database as version 5 (`IsBlastDBVersion5`), `user` the search's positive list
/// as Pass 1 (`CSeqDBGiListSet`) holds it ([`UserList`]), `user_rule` the search's list rule as
/// Pass 2 reads its Seq-ids and taxids ([`super::filter::DeflineRule`]), and `lmdb` the database's
/// LMDB entries (opened only when version 5 Pass 2 reads a `SEQIDLIST` or `TAXIDLIST`). The OID
/// list files and the id lists are read once each (`files`, [`ListSet`]), in NCBI's order
/// ([`volume_set`], then Pass 2 [`v5_list_filters`]): the first that fails is the error. The lines
/// that NCBI's reader of a `SEQIDLIST` writes to its standard error stream while it reads one (a token it drops,
/// `seqidlist::read_memory_si_list`) go to `cerr` in NCBI's order, each with its line feed, before
/// an error too.
#[allow(clippy::too_many_arguments)]
pub(super) fn alias_oids(
    root: &AliasNode,
    volumes: &[TreeVolume<'_>],
    num_oids: u32,
    signed_num_oids: i32,
    seqtype: SeqType,
    version5: bool,
    user: UserList<'_>,
    user_rule: Option<&super::filter::DeflineRule>,
    lmdb: &dyn Fn() -> Result<Vec<super::filter::LmdbEntry>, SeqDbError>,
    cerr: &mut Vec<Vec<u8>>,
) -> Result<AliasOids, OidListError> {
    if !has_filters(root) {
        return Ok(AliasOids {
            words: None,
            all_bits_shape: BitSetShape::new(0, u64::from(num_oids), BitSetSpecial::None),
            mask_types: vec![0u32; volumes.len()],
            memb_bits: vec![0u32; volumes.len()],
            lists: vec![Vec::new(); volumes.len()],
        });
    }
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:80-82
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.hpp:104-114,248-251
    // When the alias tree holds any filter, `CSeqDBOIDList` allocates `CSeqDB_BitSet` over
    // `0..m_NumOIDs`; a negative signed total throws `std::bad_alloc` or wraps to 0 bytes and
    // crashes (SIGSEGV).
    if signed_num_oids < 0 {
        return Err(OidListError::reader(SeqDbError::Unsupported {
            path: volumes
                .first()
                .map_or_else(PathBuf::new, |volume| path_from_bytes(volume.name)),
            message: super::NEGATIVE_OID_LIST_REFUSAL.to_string(),
        }));
    }
    let mut words = vec![0u64; (num_oids as usize).div_ceil(64)];
    let mut all = BitSetShape::new(0, u64::from(num_oids), BitSetSpecial::None);
    let mut files = std::collections::HashMap::new();
    let mut lists = ListSet {
        seqtype,
        version5,
        user,
        loaded: Vec::new(),
    };
    let mut mask_types = vec![0u32; volumes.len()];
    let mut memb_bits = vec![0u32; volumes.len()];
    let mut attached = vec![Vec::new(); volumes.len()];
    let mut v5_root_lists: Vec<&[AliasList]> = vec![&[]; volumes.len()];
    for (vol_idx, (((volume, mask_type), memb_bit), attached)) in volumes
        .iter()
        .zip(&mut mask_types)
        .zip(&mut memb_bits)
        .zip(&mut attached)
        .enumerate()
    {
        let Some(node) = specialize(root, volume.name) else {
            continue;
        };
        if version5 {
            v5_root_lists[vol_idx] = node.lists;
        }
        let frame = volume.frame();
        let mut reach = VolumeReach {
            volume,
            files: &mut files,
            lists: &mut lists,
            mask_type,
            memb_bit,
            attached,
            cerr: &mut *cerr,
        };
        let set = volume_set(&node, frame, &mut reach)?;
        union_all_bits(&mut all, &mut words, set, frame, volume.name)?;
    }
    if all.special == BitSetSpecial::AllSet {
        let limit = u64::from(all.bitset_end(num_oids));
        words.clear();
        words.resize((limit as usize).div_ceil(64), 0);
        if all.start < limit {
            set_bits(&mut words, all.start, limit);
        }
    }
    let made: Vec<std::sync::Arc<AliasIdList>> = lists
        .loaded
        .into_iter()
        .map(|list| std::sync::Arc::new(list.attached()))
        .collect();
    let mut vol_lists: Vec<Vec<std::sync::Arc<AliasIdList>>> = attached
        .into_iter()
        .map(|mut at: Vec<usize>| {
            at.sort_unstable();
            at.dedup();
            at.into_iter().map(|at| made[at].clone()).collect()
        })
        .collect();
    if version5
        && v5_list_filters(
            volumes,
            &v5_root_lists,
            num_oids,
            user_rule,
            lmdb,
            &mut words,
            &mut vol_lists,
            cerr,
        )?
    {
        all.special = BitSetSpecial::None;
    }
    Ok(AliasOids {
        words: Some(words),
        all_bits_shape: all,
        mask_types,
        memb_bits,
        lists: vol_lists,
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:92-99
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:142-191
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:309-336
/// Applies `UnionWith` on `m_AllBits` in `CSeqDBOIDList::x_Setup`, expanding `words`
/// when `x_Normalize` widens `m_AllBits` (e.g. when an earlier volume's end exceeds
/// `m_NumOIDs`) and refusing when `x_Alloc` throws `std::bad_alloc` or wraps to 0 bytes with
/// `start < end`.
fn union_all_bits(
    all: &mut BitSetShape,
    words: &mut Vec<u64>,
    set: OidSet,
    frame: Frame,
    vol_name: &[u8],
) -> Result<(), OidListError> {
    match all.union_with(set.shape) {
        BitSetUnion::Left => {}
        BitSetUnion::Right => *all = set.shape,
        BitSetUnion::Array(new_shape) => {
            if bitset_alloc_bytes(new_shape.start, new_shape.end).is_none() {
                return Err(OidListError::reader(SeqDbError::Unsupported {
                    path: path_from_bytes(vol_name),
                    message: super::NEGATIVE_OID_LIST_REFUSAL.to_string(),
                }));
            }
            let word_len = (new_shape.end as usize).div_ceil(64);
            if all.special == BitSetSpecial::AllSet {
                words.clear();
                words.resize(word_len, 0);
                if all.start < all.end {
                    set_bits(words, all.start, all.end);
                }
            } else if words.len() < word_len {
                words.resize(word_len, 0);
            }
            set.or_into(words, frame);
            *all = new_shape;
        }
    }
    Ok(())
}

/// What the walk of one volume ([`volume_set`]) reads and leaves: the OID list files read so far,
/// the id lists, the volume's `OID_MASK_TYPE`, its `MEMB_BIT` and the id lists it attaches
/// (indexes of `ListSet::loaded`), and the lines that the reads of its id lists write
/// (`alias_oids`).
struct VolumeReach<'a, 'u, 'r> {
    volume: &'r TreeVolume<'a>,
    files: &'r mut std::collections::HashMap<&'a [u8], OidListFile>,
    lists: &'r mut ListSet<'a, 'u>,
    mask_type: &'r mut u32,
    memb_bit: &'r mut u32,
    attached: &'r mut Vec<usize>,
    cerr: &'r mut Vec<Vec<u8>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:394-466
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2501-2551
// `GetNodeIdList` reads a list's file at its first use, one list per kind and path, and at
// each use translates the list through the volume (`IdsToOids`) and attaches it to the volume.
// A list of ids needs the volume's ISAM of their kind (the volume's string ISAM for Seq-ids; the
// volume opens an ISAM only where it has OIDs): without one NCBI throws `<GI|TI|SI> list
// specified but no ISAM file found for <GI|TI|SI> in <volume>`. Whether the volumes translate
// the list depends on the search's positive list (`UserList`).
/// The id lists of the alias files as NCBI's `CSeqDBGiListSet` holds them for the OID list
/// ([`volume_set`]).
struct ListSet<'a, 'u> {
    seqtype: SeqType,
    version5: bool,
    user: UserList<'u>,
    loaded: Vec<LoadedList<'a>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:417-423
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:447-461
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:472-526
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:588-592
// With any positive user list, `GetNodeIdList` runs `x_TranslateFromUserList` at the list's first
// use, which starts by putting the list in order (`InsureOrder`, `ListIds::insure_order`): a list
// of Seq-ids is then sorted by its ids as the file gives them, before any simplification. For a
// positive GI list, matching GIs of an alias `GILIST` take their OIDs directly from the user
// list (`x_TranslateGisFromUserList`). The volumes then translate the list (`mixed_ids`) only
// when the user list holds Seq-ids or taxids, or when one holds GIs and the other TIs: a positive
// GI list does not translate an alias `GILIST` or v4 `SEQIDLIST` through the volumes' ISAMs, a
// positive IPG list translates none, and a version 5 database's `-seqidlist` whose every id is a
// gi (`s_ProcessSeqIDsForV5` drops them, seqdbgilistset.cpp:148-180) leaves every list's OIDs
// unset and its ISAMs unread.
/// What NCBI's `CSeqDBGiListSet` holds of the search's positive list (`m_UserList`) when it reads
/// the alias files' id lists ([`alias_oids`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum UserList<'a> {
    /// No positive list: the database opened without a list, or with a negative one.
    None,
    /// A positive list (`-seqidlist`, `-taxids`, `-taxidlist`) of `ids` Seq-ids and taxids, as
    /// NCBI counts them after its processing of the list.
    Positive { ids: usize },
    /// A positive GI list (`-gilist`): its sorted GIs with their resolved OIDs.
    PositiveGis(&'a [super::isam_num::NumOid]),
    /// A positive IPG list (`-ipglist`): holds PIGs alone (`GetNumGis`, `GetNumTis`, `GetNumSis`
    /// and `GetNumTaxIds` are all 0).
    PositivePigs,
}

impl UserList<'_> {
    /// Whether the volumes translate an alias file's list (`m_UserList` empty or `mixed_ids` set).
    fn translates(self, list: &ListIds) -> bool {
        match self {
            UserList::None => true,
            UserList::Positive { ids } => ids > 0,
            UserList::PositiveGis(gis) => !gis.is_empty() && matches!(list, ListIds::Ti(_)),
            UserList::PositivePigs => false,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:474-526
/// `x_TranslateGisFromUserList`: copies resolved OIDs from the sorted positive user GI list
/// `source` into matching unset entries of the sorted alias GI list `target`.
fn translate_gis_from_user_list(
    source: &[super::isam_num::NumOid],
    target: &mut [super::isam_num::NumOid],
) {
    let source_num = source.len();
    let target_num = target.len();
    let (mut source_index, mut target_index) = (0usize, 0usize);
    while source_index < source_num && target_index < target_num {
        let source_gi = source[source_index].key;
        let target_gi = target[target_index].key;
        if source_gi == target_gi {
            if target[target_index].oid.is_none() {
                target[target_index].oid = source[source_index].oid;
            }
            target_index += 1;
            source_index += 1;
        } else if source_gi > target_gi {
            target_index += 1;
            let mut jump = 2;
            let mut test = target_index + jump;
            while test < target_num && target[test].key < source_gi {
                target_index = test;
                jump *= 2;
                test = target_index + jump;
            }
        } else {
            source_index += 1;
            let mut jump = 2;
            let mut test = source_index + jump;
            while test < source_num && source[test].key < target_gi {
                source_index = test;
                jump *= 2;
                test = source_index + jump;
            }
        }
    }
}

/// An id list read from its file, with the translation of its ids so far.
struct LoadedList<'a> {
    kind: IdListKind,
    path: &'a [u8],
    ids: ListIds,
    /// The ids the list counts (`GetNumGis`, `GetNumTis`, `GetNumSis`), which decides whether a
    /// volume is asked for its ISAM.
    count: usize,
}

/// The ids of a [`LoadedList`].
enum ListIds {
    /// The GIs, sorted (NCBI puts them in order at their first translation, `InsureOrder`, and
    /// nothing changes them after it), with the OIDs found so far.
    Gi(Vec<super::isam_num::NumOid>),
    /// The TIs, as NCBI's unsigned `TTi`, sorted (as `FindTi` sorts them); a number past `Int8`
    /// is none.
    Ti(Vec<u64>),
    /// The Seq-ids in NCBI's order, as the file gives them until the first translation
    /// simplifies them (`PreprocessIdsForISAMSiLookup`), with the OIDs found so far, and NCBI's
    /// order flag (`m_CurrentOrder` at `eGi`, `isam::insure_order`).
    Si {
        ids: Vec<super::isam::SiOid>,
        sorted: bool,
    },
}

impl ListIds {
    /// `InsureOrder` with `eGi` of the list (`x_TranslateFromUserList`): the GIs and TIs are kept
    /// sorted already.
    fn insure_order(&mut self) {
        if let ListIds::Si { ids, sorted } = self {
            super::isam::insure_order(ids, sorted);
        }
    }
}

impl LoadedList<'_> {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:745-767
    // The filtered header read looks the Seq-ids up in the list as the last translation left it
    // (`FindSi`), whose first lookup puts it in order where its flag is not set yet (no volume
    // translated it): every lookup comes after the last translation.
    /// The list as the volumes it reached hold it for the filtered header read.
    fn attached(self) -> AliasIdList {
        let mut list = AliasIdList::default();
        match self.ids {
            ListIds::Gi(ids) => list.gis = ids.into_iter().map(|id| id.key).collect(),
            ListIds::Ti(tis) => list.tis = tis,
            ListIds::Si {
                mut ids,
                mut sorted,
            } => {
                super::isam::insure_order(&mut ids, &mut sorted);
                list.sis = PackedStrings::from_vecs(ids.into_iter().map(|id| id.si));
            }
        }
        list
    }
}

impl<'a> ListSet<'a, '_> {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:86-131
    // The file is mapped as an OID list file is (`not_a_file`), then read as its kind's list
    // (`id_list`; a seqid list as text, `seqidlist::read_memory_si_list`, its ids as the file
    // gives them, not in order). A token that NCBI's text reader drops is written at this read
    // (`cerr`, `seqidlist::cerr_lines`), once per list file, and the other ids are read.
    /// The index in `loaded` of the list of `kind` at `path`, read at its first use; the lines
    /// of the read go to `cerr` ([`alias_oids`]).
    fn load(
        &mut self,
        kind: IdListKind,
        path: &'a [u8],
        cerr: &mut Vec<Vec<u8>>,
    ) -> Result<usize, OidListError> {
        if let Some(at) = self
            .loaded
            .iter()
            .position(|list| list.kind == kind && list.path == path)
        {
            return Ok(at);
        }
        let at = &*path_of_bytes(path);
        if !exists(at) {
            return Err(OidListError::NotAFile(path.to_vec()));
        }
        let keep = OidListError::reader;
        let file = DbFile::open(at).map_err(keep)?;
        let bytes = if file.is_empty() {
            Vec::new()
        } else {
            file.read_all().map_err(keep)?
        };
        let list_error =
            |text: String| OidListError::reader(SeqDbError::NotFound(text.into_bytes()));
        let (mut ids, count) = match kind {
            IdListKind::Gi => {
                let mut gis: Vec<super::isam_num::NumOid> = super::id_list::read_gi_list(&bytes)
                    .map_err(list_error)?
                    .into_iter()
                    .map(|gi| super::isam_num::NumOid {
                        key: i64::from(gi),
                        oid: None,
                    })
                    .collect();
                gis.sort_by_key(|id| id.key);
                let count = gis.len();
                (ListIds::Gi(gis), count)
            }
            IdListKind::Ti => {
                let read = super::id_list::read_ti_list(&bytes).map_err(list_error)?;
                let count = read.len();
                let mut tis: Vec<u64> = read
                    .into_iter()
                    .filter_map(|ti| match ti {
                        super::id_list::ListNumber::Value(ti) => Some(ti as u64),
                        super::id_list::ListNumber::Past => None,
                    })
                    .collect();
                tis.sort_unstable();
                (ListIds::Ti(tis), count)
            }
            IdListKind::Si => {
                let mut warnings = Vec::new();
                let read = super::seqidlist::read_memory_si_list(&bytes, &mut warnings);
                super::seqidlist::cerr_lines(warnings, cerr);
                let ids: Vec<super::isam::SiOid> =
                    read.into_iter().map(super::isam::SiOid::new).collect();
                let count = ids.len();
                (ListIds::Si { ids, sorted: false }, count)
            }
            IdListKind::TaxId => unreachable!("no pass of a version 4 database reads TAXIDLIST"),
        };
        if !matches!(self.user, UserList::None) {
            ids.insure_order();
            if let (UserList::PositiveGis(source), ListIds::Gi(target)) = (self.user, &mut ids) {
                translate_gis_from_user_list(source, target);
            }
        }
        self.loaded.push(LoadedList {
            kind,
            path,
            ids,
            count,
        });
        Ok(self.loaded.len() - 1)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:407-460
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbisam.cpp:1388-1419
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbisam.hpp:155
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdbcommon.hpp:128
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdbcommon.hpp:447-451
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdbcommon.hpp:620-630
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbisam.hpp:548-562
    // A TI list is translated by the TI ISAM's `x_TranslateGiList` of the ISAM's own `TTi`, a
    // signed `Int8`, while the list's specialisations of its size and keys are of the global
    // `TTi`, an unsigned `Uint8`: the translation takes the generic size, the count of the list's
    // GIs, which a TI list has none of, and returns before it looks at the ISAM. So no TI of any
    // list finds an OID on any TI ISAM (an uninitialised one included: no batch-mode error), and
    // only the ISAM's opening can fail (`NumericIsam::open_for_list`; probes b4b, b4c and tiself
    // of line RG D1c agree). A seqid list is simplified again before each translation
    // (`PreprocessIdsForISAMSiLookup`): LOSAT refuses an id that NCBI's simplification throws on.
    /// The OIDs of `volume` that the list `at` holds (`IdsToOids`, then `x_IdsToBitSet`), as bits
    /// over the volume's OIDs.
    fn volume_bits(
        &mut self,
        at: usize,
        volume: &TreeVolume<'_>,
    ) -> Result<Vec<u64>, OidListError> {
        let keep = OidListError::reader;
        let no_isam = |what: &str| {
            OidListError::reader(SeqDbError::NotFound(
                [
                    format!("{what} list specified but no ISAM file found for {what} in ")
                        .as_bytes(),
                    volume.name,
                ]
                .concat(),
            ))
        };
        let num_oids = volume.count;
        let frame = volume.frame();
        let vol_start = volume.raw_start();
        let vol_end = volume.raw_end();
        let list = &mut self.loaded[at];
        if list.count == 0 {
            return Ok(frame.clear_words());
        }
        let bits_of = |oids: &mut dyn Iterator<Item = Option<u32>>| {
            let mut bits = frame.clear_words();
            if let (Ok(start), Ok(end)) = (u32::try_from(vol_start), u32::try_from(vol_end)) {
                if end > start {
                    for oid in oids.flatten() {
                        if oid >= start && oid < end {
                            let at = oid - start;
                            bits[(at / 64) as usize] |= 1u64 << (at % 64);
                        }
                    }
                }
            }
            bits
        };
        if !self.user.translates(&list.ids) {
            return Ok(match &list.ids {
                ListIds::Gi(gis) => bits_of(&mut gis.iter().map(|gi| gi.oid)),
                ListIds::Ti(_) | ListIds::Si { .. } => frame.clear_words(),
            });
        }
        let base = &*path_of_bytes(volume.name);
        match &mut list.ids {
            ListIds::Gi(_) | ListIds::Ti(_) => {
                let (kind, what) = match list.ids {
                    ListIds::Gi(_) => (super::isam_num::ListIsam::Gi, "GI"),
                    _ => (super::isam_num::ListIsam::Ti, "TI"),
                };
                let isam =
                    super::isam_num::NumericIsam::open_for_list(base, self.seqtype, kind, num_oids)
                        .map_err(keep)?
                        .ok_or_else(|| no_isam(what))?;
                match (&mut list.ids, isam) {
                    (ListIds::Gi(gis), super::isam_num::Opened::Ready(isam)) => {
                        isam.ids_to_oids(volume.range.start(), gis).map_err(keep)?;
                        Ok(bits_of(&mut gis.iter().map(|gi| gi.oid)))
                    }
                    (ListIds::Gi(_), super::isam_num::Opened::Uninitialized) => {
                        Err(keep(super::isam::batch_mode_error()))
                    }
                    _ => Ok(frame.clear_words()),
                }
            }
            ListIds::Si { ids, sorted } => {
                for id in ids.iter_mut() {
                    id.si = super::isam::simplify_accession_for_isam(&id.si).map_err(|error| {
                        OidListError::reader(SeqDbError::NcbiThrows {
                            path: path_from_bytes(list.path),
                            message: format!(
                                "the id {} of the seqid list of an alias file's SEQIDLIST throws \
                                 in NCBI's simplification of the id: {}",
                                String::from_utf8_lossy(&id.si),
                                error.to_string().trim_end()
                            ),
                        })
                    })?;
                }
                let protein = matches!(self.seqtype, SeqType::Protein);
                let isam = if num_oids == 0 {
                    None
                } else {
                    super::isam::StringIsam::open_existing(base, protein).map_err(keep)?
                };
                let Some(isam) = isam else {
                    return Err(no_isam("SI"));
                };
                isam.ids_to_oids(volume.range.start(), ids, sorted)
                    .map_err(keep)?;
                Ok(bits_of(&mut ids.iter().map(|id| id.oid)))
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:130-177
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:191-207
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:219-234
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:290-291
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:464-505
// For each volume in order, the tree specialised to it (`specialize`): a node that names the
// volume starts from all of its OIDs and does not look at its sub-nodes, any other node from the
// union of its sub-nodes; the node's filter, every OID of the volume ANDed with its range and
// then with its OID list, is then ANDed in. So the OID lists are read in that order, a
// sub-node's before its parent's, and only on the branches that reach the volume without passing
// a node that names it: the first file that fails is NCBI's error (`oid_list::OidListError`).
// An OID list is read relative to each volume (bit `i` is the volume's OID `i`, probe F1 of line
// RG D1b), a bit array over the volume's OIDs (`x_GetOidMask`); the ranges count the OIDs of the
// whole volume set. Each OID list sets the volume's `OID_MASK_TYPE` to its node's
// (`SetOidMaskType`, which overwrites): the last one read wins, a parent's over its sub-nodes', a
// later sub-node's over an earlier one's, and a node that names the volume reads none below it
// (probes J2, J4a, J4b, J3 of line RG D1b). The `int` bounds of a range become `size_t`: a
// negative one is sign-extended past every OID (line RG D1a-2, survey A M2), so a negative
// `FIRST_OID` keeps no OID and a negative `LAST_OID` is no upper bound, as `bound` reads them.
// After the OID list come the node's id lists, `GILIST`, `TILIST` and `SEQIDLIST` in that order
// (seqdboidlist.cpp:211-269): each a bit array of the OIDs its ids are found in (`ListSet`), the
// list attached to the volume. On a version 5 database, `SEQIDLIST` and `TAXIDLIST` are read in
// Pass 2 ([`v5_list_filters`]); on a version 4 database, NCBI reads `TAXIDLIST` nowhere (probe
// b2_v4_tx_info of line RG D1c).
/// NCBI's bit set of the OIDs of one volume (`frame`) that the specialised tree `node` keeps
/// (`CSeqDBOIDList::x_ComputeFilters`); `reach` holds the files read so far and takes the
/// volume's `OID_MASK_TYPE`, set by each OID list read, and the id lists the volume attaches.
fn volume_set<'a>(
    node: &VolumeNode<'a>,
    frame: Frame,
    reach: &mut VolumeReach<'a, '_, '_>,
) -> Result<OidSet, OidListError> {
    let map = if node.volumes > 0 {
        OidSet::special(frame.start, frame.end, BitSetSpecial::AllSet)
    } else {
        let mut map = OidSet::special(frame.start, frame.end, BitSetSpecial::AllClear);
        for sub in &node.nodes {
            let sub = volume_set(sub, frame, reach)?;
            map = map.union_with(sub, frame);
        }
        map
    };
    let mut filter = OidSet::special(frame.start, frame.end, BitSetSpecial::AllSet);
    if let Some(range) = node.range {
        let (first, last) = range.bounds();
        let range = OidSet::special(bound(first), bound(last), BitSetSpecial::AllSet);
        filter = filter.intersect_with(range, frame);
    }
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:208-215
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp:879-885
    // `SetMemBit` runs in the first filter loop with `eOidRange`, before any OID list or id list
    // is read: a non-zero bit already stored on the volume conflicts with any different bit
    // (including 0 from a parent), while 0 allows any later bit to replace it.
    if let Some(bit) = node.memb_bit {
        if *reach.memb_bit != 0 && bit != *reach.memb_bit {
            return Err(OidListError::reader(SeqDbError::NotFound(
                b"MEMB_BIT error: conflicting bit found.".to_vec(),
            )));
        }
        *reach.memb_bit = bit;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:231-268
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:406-413,498
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.hpp:104-114,248-251
    // An alias `OIDLIST` or id list allocates a normal `CSeqDB_BitSet` over the volume's
    // signed start and end: refuse only when NCBI's `x_Alloc` throws `std::bad_alloc` or wraps
    // to 0 bytes with start below end (`bitset_alloc_bytes`).
    let vol_name = reach.volume.name;
    let check_bitset_alloc = || -> Result<(), OidListError> {
        if bitset_alloc_bytes(frame.start, frame.end).is_none() {
            return Err(OidListError::reader(SeqDbError::Unsupported {
                path: path_from_bytes(vol_name),
                message: super::NEGATIVE_OID_LIST_REFUSAL.to_string(),
            }));
        }
        Ok(())
    };
    if let Some(path) = node.oid_list {
        let file = match reach.files.entry(path) {
            std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
            std::collections::hash_map::Entry::Vacant(entry) => entry.insert(oid_list::read(path)?),
        };
        check_bitset_alloc()?;
        let bits = if let Some(len) = frame.nonnegative_len() {
            file.volume_words(len)?
        } else {
            Vec::new()
        };
        filter = filter.intersect_with(OidSet::array(frame, bits), frame);
        *reach.mask_type = node.oid_mask_type;
    }
    for list in node.lists {
        let read = match list.kind {
            IdListKind::Gi | IdListKind::Ti => true,
            IdListKind::Si => !reach.lists.version5,
            IdListKind::TaxId => false,
        };
        if !read {
            continue;
        }
        let at = reach.lists.load(list.kind, &list.path, reach.cerr)?;
        let bits = reach.lists.volume_bits(at, reach.volume)?;
        check_bitset_alloc()?;
        reach.attached.push(at);
        filter = filter.intersect_with(OidSet::array(frame, bits), frame);
    }
    if map.clears_outside(&filter) {
        return Err(OidListError::RangeOutsideBits(path_from_bytes(
            node.name.unwrap_or(b"-"),
        )));
    }
    Ok(map.intersect_with(filter, frame))
}

/// The global OIDs `[start, end)` of the volume whose bit sets are computed ([`volume_set`]).
#[derive(Debug, Clone, Copy)]
struct Frame {
    start: u64,
    end: u64,
}

impl Frame {
    /// The OID count `end - start` when `start <= end <= i32::MAX` (normal or cut-off volume).
    fn nonnegative_len(self) -> Option<u32> {
        if self.start <= self.end && i32::try_from(self.end).is_ok() {
            u32::try_from(self.end - self.start).ok()
        } else {
            None
        }
    }

    /// An empty array of bits over the volume's OIDs (bit `oid - start`).
    fn clear_words(self) -> Vec<u64> {
        match self.nonnegative_len() {
            Some(len) => vec![0u64; (len as usize).div_ceil(64)],
            None => Vec::new(),
        }
    }

    /// The bits over the volume's OIDs of the global OIDs `[from, to)`.
    fn range_words(self, from: u64, to: u64) -> Vec<u64> {
        let mut words = self.clear_words();
        if self.nonnegative_len().is_none() || to <= from {
            return words;
        }
        let from = from.max(self.start) - self.start;
        let to = to.min(self.end).saturating_sub(self.start);
        set_bits(&mut words, from, to);
        words
    }
}

/// ORs the volume-relative bits `bits` into the global bits `words` from OID `start`.
fn or_at(words: &mut [u64], bits: &[u64], start: u32) {
    let shift = start % 64;
    let first = (start / 64) as usize;
    for (at, &word) in bits.iter().enumerate() {
        if word == 0 {
            continue;
        }
        words[first + at] |= word << shift;
        if shift > 0 && first + at + 1 < words.len() {
            words[first + at + 1] |= word >> (64 - shift);
        }
    }
}

/// NCBI's `size_t` of an `int` bound of an OID range (the `CSeqDB_BitSet` constructor, given
/// `mask.GetBegin()`).
pub(super) fn bound(value: i32) -> u64 {
    i64::from(value) as u64
}

/// Sets the bits `[from, to)` of `words` (nothing when `to <= from`).
pub(super) fn set_bits(words: &mut [u64], from: u64, to: u64) {
    if to <= from {
        return;
    }
    let mut at = from;
    while at < to {
        let word = (at / 64) as usize;
        let bit = at % 64;
        let span = (64 - bit).min(to - at);
        let ones = if span == 64 {
            u64::MAX
        } else {
            ((1u64 << span) - 1) << bit
        };
        words[word] |= ones;
        at += span;
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:746
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:376-408
/// Clears the bits `[from, to)` of `words` (nothing when `to <= from`), matching
/// `CSeqDB_BitSet::AssignBitRange` with `false`.
pub(super) fn clear_bits(words: &mut [u64], from: u64, to: u64) {
    if to <= from {
        return;
    }
    let mut at = from;
    while at < to {
        let word = (at / 64) as usize;
        let bit = at % 64;
        let span = (64 - bit).min(to - at);
        let ones = if span == 64 {
            u64::MAX
        } else {
            ((1u64 << span) - 1) << bit
        };
        words[word] &= !ones;
        at += span;
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:544-563
/// `s_AddFilterFile`: records that `vol` uses the filter file `name`, preserving first-seen file
/// order.
fn add_filter_file<'a>(
    name: &'a [u8],
    vol: &'a [u8],
    fnames: &mut Vec<&'a [u8]>,
    fnames_vols: &mut Vec<Vec<&'a [u8]>>,
) {
    if let Some(pos) = fnames.iter().position(|&existing| existing == name) {
        fnames_vols[pos].push(vol);
    } else {
        fnames.push(name);
        fnames_vols.push(vec![vol]);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:520-542
/// `s_GetFilteredOidRange`: attaches `list` to every volume named in `vols`, and returns the
/// `[start, end)` OID ranges of all other volumes (`excluded_vols`).
fn attach_and_excluded(
    volumes: &[TreeVolume<'_>],
    vols: &[&[u8]],
    list: std::sync::Arc<AliasIdList>,
    vol_lists: &mut [Vec<std::sync::Arc<AliasIdList>>],
) -> Vec<(u32, u32)> {
    let mut excluded = Vec::new();
    for (idx, volume) in volumes.iter().enumerate() {
        if vols.contains(&volume.name) {
            vol_lists[idx].push(std::sync::Arc::clone(&list));
        } else {
            excluded.push((volume.range.first(), volume.range.end()));
        }
    }
    excluded
}

const ALIAS_SEQIDLIST_KIND: &str = "an alias file's SEQIDLIST";
const USER_SEQIDLIST_KIND: &str = "the search's -seqidlist";
const USER_NEG_SEQIDLIST_KIND: &str = "the search's -negative_seqidlist";

fn optional_path(list_path: Option<&[u8]>) -> PathBuf {
    list_path.map(path_from_bytes).unwrap_or_default()
}

fn display_seqid_token(bytes: &[u8]) -> String {
    if bytes.iter().all(|&b| (0x20..0x7f).contains(&b)) {
        String::from_utf8_lossy(bytes).into_owned()
    } else {
        bytes.escape_ascii().to_string()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:565-576
/// Parses one Seq-id string as `s_CompareSeqId` parses it (`fParse_AnyRaw` and
/// `fParse_ValidLocal`), returning NCBI's `CSeqIdException` on parse failure and refusing tokens
/// that post a Seq-id warning.
fn parse_compare_seq_id(
    id: &[u8],
    list_path: Option<&[u8]>,
    list_kind: &str,
) -> Result<crate::seqid::ParsedSeqId, OidListError> {
    let flags = crate::seqid::accguide::parse_flags::ANY_RAW
        | crate::seqid::accguide::parse_flags::VALID_LOCAL;
    let mut warnings = Vec::new();
    let parsed = crate::seqid::parse::seq_id_from_text(id, flags, &mut |w| warnings.push(w))
        .map_err(|error| OidListError::reader(SeqDbError::Ncbi(error.exception())))?;
    if let Some(warning) = warnings.first() {
        return Err(OidListError::reader(SeqDbError::Unsupported {
            path: optional_path(list_path),
            message: format!(
                "comparing seqids of {list_kind} with a search list posts a Seq-id warning (`{}`)",
                String::from_utf8_lossy(&warning.message)
            ),
        }));
    }
    Ok(parsed)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:565-576
/// `s_CompareSeqId`: compares two Seq-id strings using `CSeq_id` with flags `fParse_AnyRaw` and
/// `fParse_ValidLocal`; identical strings or matching `CSeq_id`s compare equivalent (`false`),
/// otherwise bytewise lexicographical order.
fn compare_seq_id(
    id1: &[u8],
    path1: Option<&[u8]>,
    kind1: &str,
    id2: &[u8],
    path2: Option<&[u8]>,
    kind2: &str,
) -> Result<bool, OidListError> {
    if id1 == id2 {
        return Ok(false);
    }
    let seq1 = parse_compare_seq_id(id1, path1, kind1)?;
    let seq2 = parse_compare_seq_id(id2, path2, kind2)?;
    if crate::seqid::defline_set::compare(&seq1, &seq2) == crate::seqid::defline_set::Sic::Yes {
        return Ok(false);
    }
    Ok(id1 < id2)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:565-576,592,611
/// Scans all unique entries of a bytewise-sorted list `items` (with at least two distinct entries)
/// as `s_CompareSeqId` parses them, collecting compact `(match_key, index)` pairs while checking
/// in order: (1) any Seq-id warning (refused), (2) two or more distinct exception texts (refused),
/// (3) one common exception text (raised as NCBI's `CSeqIdException`).
fn scan_compare_seqids<S: SeqIdSlice + ?Sized>(
    items: &S,
    list_path: Option<&[u8]>,
    list_kind: &str,
) -> Result<Vec<(u64, u32)>, OidListError> {
    let flags = crate::seqid::accguide::parse_flags::ANY_RAW
        | crate::seqid::accguide::parse_flags::VALID_LOCAL;
    let mut first_warning: Option<Vec<u8>> = None;
    let mut first_exc: Option<(usize, crate::ncbi_exception::NcbiException, Vec<u8>)> = None;
    let mut second_exc_idx: Option<usize> = None;
    let mut key_entries: Vec<(u64, u32)> = Vec::new();
    let mut tmp_keys: Vec<u64> = Vec::new();
    for idx in 0..items.len() {
        let bytes = items.get(idx);
        if idx > 0 && bytes == items.get(idx - 1) {
            continue;
        }
        let mut item_warning: Option<Vec<u8>> = None;
        let parsed = crate::seqid::parse::seq_id_from_text(bytes, flags, &mut |w| {
            if item_warning.is_none() {
                item_warning = Some(w.message);
            }
        });
        if first_warning.is_none() {
            if let Some(warn_msg) = item_warning {
                first_warning = Some(warn_msg);
                key_entries = Vec::new();
            }
        }
        match parsed {
            Ok(seq) if first_warning.is_none() && first_exc.is_none() => {
                tmp_keys.clear();
                crate::seqid::defline_set::match_keys(&seq, &mut tmp_keys);
                let idx_u32 = u32::try_from(idx).map_err(|_| {
                    OidListError::reader(SeqDbError::Unsupported {
                        path: optional_path(list_path),
                        message: format!("{list_kind} has more than u32::MAX entries"),
                    })
                })?;
                for &k in &tmp_keys {
                    key_entries.push((k, idx_u32));
                }
            }
            Ok(_) => {}
            Err(error) => {
                let exc = error.exception();
                let c_what = crate::cli::c_string(&exc.ncbi_what()).to_vec();
                match &first_exc {
                    None => {
                        key_entries = Vec::new();
                        first_exc = Some((idx, exc, c_what));
                    }
                    Some((_, _, prev_what)) => {
                        if second_exc_idx.is_none() && *prev_what != c_what {
                            second_exc_idx = Some(idx);
                        }
                    }
                }
            }
        }
    }
    if let Some(warn_msg) = first_warning {
        return Err(OidListError::reader(SeqDbError::Unsupported {
            path: optional_path(list_path),
            message: format!(
                "comparing seqids of {list_kind} with a search list posts a Seq-id warning (`{}`)",
                String::from_utf8_lossy(&warn_msg)
            ),
        }));
    }
    if let (Some((first_idx, _, _)), Some(second_idx)) = (&first_exc, second_exc_idx) {
        return Err(OidListError::reader(SeqDbError::Unsupported {
            path: optional_path(list_path),
            message: format!(
                "{list_kind} holds Seq-ids (`{}` and `{}`) that fail NCBI's Seq-id comparison with \
                 different exceptions; combining a version 5 alias SEQIDLIST with a search seqid \
                 list then depends on the C++ library's sort order",
                display_seqid_token(items.get(*first_idx)),
                display_seqid_token(items.get(second_idx)),
            ),
        }));
    }
    if let Some((_, exc, _)) = first_exc {
        return Err(OidListError::reader(SeqDbError::Ncbi(exc)));
    }
    Ok(key_entries)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:565-576,592,611
/// Rejects a bytewise-sorted list `items` when it contains warnings, multiple distinct
/// `s_CompareSeqId` exceptions, or two differently spelled Seq-ids that `s_CompareSeqId` treats
/// as equivalent (`CSeq_id::Match`). Only key-colliding runs are re-parsed, keeping peak memory
/// linear in the number of `(u64, u32)` keys rather than holding all parsed Seq-ids at once.
fn validate_compare_seqids<S: SeqIdSlice + ?Sized>(
    items: &S,
    list_path: Option<&[u8]>,
    list_kind: &str,
) -> Result<(), OidListError> {
    if items.len() <= 1 || items.get(0) == items.get(items.len() - 1) {
        return Ok(());
    }
    let mut key_entries = scan_compare_seqids(items, list_path, list_kind)?;
    key_entries.sort_unstable();
    let mut run_start = 0;
    while run_start < key_entries.len() {
        let key = key_entries[run_start].0;
        let mut run_end = run_start + 1;
        while run_end < key_entries.len() && key_entries[run_end].0 == key {
            run_end += 1;
        }
        if run_end - run_start >= 2 {
            let mut parsed_run: Vec<(usize, crate::seqid::ParsedSeqId)> =
                Vec::with_capacity(run_end - run_start);
            for &(_, idx_u32) in &key_entries[run_start..run_end] {
                let idx = idx_u32 as usize;
                if parsed_run
                    .last()
                    .is_some_and(|&(prev_idx, _)| prev_idx == idx)
                {
                    continue;
                }
                let seq = parse_compare_seq_id(items.get(idx), list_path, list_kind)?;
                for &(prev_idx, ref prev_seq) in &parsed_run {
                    if crate::seqid::defline_set::compare(prev_seq, &seq)
                        == crate::seqid::defline_set::Sic::Yes
                    {
                        return Err(OidListError::reader(SeqDbError::Unsupported {
                            path: optional_path(list_path),
                            message: format!(
                                "{list_kind} holds two differently spelled Seq-ids (`{}` and \
                                 `{}`) that NCBI's Seq-id comparison treats as equivalent; \
                                 combining a version 5 alias SEQIDLIST with a search seqid list \
                                 then depends on the C++ library's sort order",
                                display_seqid_token(items.get(prev_idx)),
                                display_seqid_token(items.get(idx)),
                            ),
                        }));
                    }
                }
                parsed_run.push((idx, seq));
            }
        }
        run_start = run_end;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:612-622
/// Sorted set intersection of `lhs` and `rhs` under fallible directional comparators `less_lr`
/// and `less_rl` (keeps matching elements from `lhs`, matching `std::set_intersection` in
/// `s_ProcessSeqIdFilters`).
fn set_intersection_by<'a, L, R, F, G>(
    lhs: &'a L,
    rhs: &R,
    less_lr: &mut F,
    less_rl: &mut G,
) -> Result<Vec<&'a [u8]>, OidListError>
where
    L: SeqIdSlice + ?Sized,
    R: SeqIdSlice + ?Sized,
    F: FnMut(&[u8], &[u8]) -> Result<bool, OidListError>,
    G: FnMut(&[u8], &[u8]) -> Result<bool, OidListError>,
{
    let mut out = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < lhs.len() && j < rhs.len() {
        let a = lhs.get(i);
        let b = rhs.get(j);
        if less_lr(a, b)? {
            i += 1;
        } else if less_rl(b, a)? {
            j += 1;
        } else {
            out.push(a);
            i += 1;
            j += 1;
        }
    }
    Ok(out)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:623-633
/// Sorted set difference of `lhs` and `rhs` under fallible directional comparators `less_lr` and
/// `less_rl` (matching `std::set_difference` in `s_ProcessSeqIdFilters`).
fn set_difference_by<'a, L, R, F, G>(
    lhs: &'a L,
    rhs: &R,
    less_lr: &mut F,
    less_rl: &mut G,
) -> Result<Vec<&'a [u8]>, OidListError>
where
    L: SeqIdSlice + ?Sized,
    R: SeqIdSlice + ?Sized,
    F: FnMut(&[u8], &[u8]) -> Result<bool, OidListError>,
    G: FnMut(&[u8], &[u8]) -> Result<bool, OidListError>,
{
    set_difference_by_get(lhs.len(), |idx| lhs.get(idx), rhs, less_lr, less_rl)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:623-633
fn set_difference_by_get<'a, R, LGet, F, G>(
    lhs_len: usize,
    lhs_get: LGet,
    rhs: &R,
    less_lr: &mut F,
    less_rl: &mut G,
) -> Result<Vec<&'a [u8]>, OidListError>
where
    R: SeqIdSlice + ?Sized,
    LGet: Fn(usize) -> &'a [u8],
    F: FnMut(&[u8], &[u8]) -> Result<bool, OidListError>,
    G: FnMut(&[u8], &[u8]) -> Result<bool, OidListError>,
{
    let mut out = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < lhs_len {
        if j >= rhs.len() {
            out.extend((i..lhs_len).map(&lhs_get));
            break;
        }
        let a = lhs_get(i);
        let b = rhs.get(j);
        if less_lr(a, b)? {
            out.push(a);
            i += 1;
        } else if less_rl(b, a)? {
            j += 1;
        } else {
            i += 1;
            j += 1;
        }
    }
    Ok(out)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:636,707
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:288-333
/// Returns a reference to cached LMDB entries, opening them lazily on first Pass 2 lookup
/// (`AccessionsToOids` or `TaxIdsToOids`).
fn ensure_lmdb_entries<'e>(
    slot: &'e mut Option<Vec<super::filter::LmdbEntry>>,
    lmdb: &dyn Fn() -> Result<Vec<super::filter::LmdbEntry>, SeqDbError>,
) -> Result<&'e [super::filter::LmdbEntry], OidListError> {
    if slot.is_none() {
        *slot = Some(lmdb().map_err(OidListError::reader)?);
    }
    Ok(slot.as_deref().expect("lmdb entries loaded"))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:610-635
/// Validates a sorted alias `SEQIDLIST` against `s_CompareSeqId` and applies the search's
/// `-seqidlist` intersection and/or `-negative_seqidlist` difference, borrowing slices from
/// `sorted_accs`.
fn filter_alias_seqids<'a>(
    sorted_accs: &'a PackedStrings,
    fname: &[u8],
    user_accs: &[Vec<u8>],
    neg_user_accs: &[Vec<u8>],
) -> Result<Vec<&'a [u8]>, OidListError> {
    validate_compare_seqids(sorted_accs, Some(fname), ALIAS_SEQIDLIST_KIND)?;
    let mut matched: Option<Vec<&'a [u8]>> = None;
    if !user_accs.is_empty() {
        let common = set_intersection_by(
            sorted_accs,
            user_accs,
            &mut |a, b| {
                compare_seq_id(
                    a,
                    Some(fname),
                    ALIAS_SEQIDLIST_KIND,
                    b,
                    None,
                    USER_SEQIDLIST_KIND,
                )
            },
            &mut |b, a| {
                compare_seq_id(
                    b,
                    None,
                    USER_SEQIDLIST_KIND,
                    a,
                    Some(fname),
                    ALIAS_SEQIDLIST_KIND,
                )
            },
        )?;
        if common.is_empty() {
            return Ok(common);
        }
        matched = Some(common);
    }
    if !neg_user_accs.is_empty() {
        let mut less_lr = |a: &[u8], b: &[u8]| {
            compare_seq_id(
                a,
                Some(fname),
                ALIAS_SEQIDLIST_KIND,
                b,
                None,
                USER_NEG_SEQIDLIST_KIND,
            )
        };
        let mut less_rl = |b: &[u8], a: &[u8]| {
            compare_seq_id(
                b,
                None,
                USER_NEG_SEQIDLIST_KIND,
                a,
                Some(fname),
                ALIAS_SEQIDLIST_KIND,
            )
        };
        let diff = match &matched {
            Some(prev) => set_difference_by_get(
                prev.len(),
                |idx| prev[idx],
                neg_user_accs,
                &mut less_lr,
                &mut less_rl,
            )?,
            None => set_difference_by(sorted_accs, neg_user_accs, &mut less_lr, &mut less_rl)?,
        };
        return Ok(diff);
    }
    Ok(matched.unwrap_or_default())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:578-654
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1476-1491
/// `s_ProcessSeqIdFilters`: reads each version 5 alias `SEQIDLIST` file, attaches it to its
/// volumes before any intersection/difference with the search's seqid list, resolves remaining
/// accessions through LMDB `AccessionsToOids`, and sets matching OIDs of included volumes in
/// `f_bits`.
#[allow(clippy::too_many_arguments)]
fn process_seqid_filters(
    fnames: &[&[u8]],
    fnames_vols: &[Vec<&[u8]>],
    volumes: &[TreeVolume<'_>],
    num_oids: u32,
    user: Option<&super::filter::DeflineRule>,
    lmdb: &dyn Fn() -> Result<Vec<super::filter::LmdbEntry>, SeqDbError>,
    entries_slot: &mut Option<Vec<super::filter::LmdbEntry>>,
    f_bits: &mut [u64],
    vol_lists: &mut [Vec<std::sync::Arc<AliasIdList>>],
    cerr: &mut Vec<Vec<u8>>,
) -> Result<(), OidListError> {
    if fnames.is_empty() {
        return Ok(());
    }
    let mut user_accs = match user {
        Some(super::filter::DeflineRule::Seqids(ids)) if !ids.is_empty() => ids.clone(),
        Some(
            super::filter::DeflineRule::Seqids(_)
            | super::filter::DeflineRule::NegativeSeqids(_)
            | super::filter::DeflineRule::Taxids(_)
            | super::filter::DeflineRule::NegativeTaxids(_)
            | super::filter::DeflineRule::Gis(_)
            | super::filter::DeflineRule::NegativeGis(_)
            | super::filter::DeflineRule::Pigs
            | super::filter::DeflineRule::NegativePigs,
        )
        | None => Vec::new(),
    };
    if !user_accs.is_empty() {
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:592
        // Sort bytewise first so validation runs order-independently without extra hash sets;
        // once `validate_compare_seqids` passes, `s_CompareSeqId` reduces to bytewise `<`.
        user_accs.sort_unstable();
        validate_compare_seqids(user_accs.as_slice(), None, USER_SEQIDLIST_KIND)?;
    }
    let neg_user_accs: &[Vec<u8>] = match user {
        Some(super::filter::DeflineRule::NegativeSeqids(ids)) if !ids.is_empty() => ids.as_slice(),
        Some(
            super::filter::DeflineRule::NegativeSeqids(_)
            | super::filter::DeflineRule::Seqids(_)
            | super::filter::DeflineRule::Taxids(_)
            | super::filter::DeflineRule::NegativeTaxids(_)
            | super::filter::DeflineRule::Gis(_)
            | super::filter::DeflineRule::NegativeGis(_)
            | super::filter::DeflineRule::Pigs
            | super::filter::DeflineRule::NegativePigs,
        )
        | None => &[],
    };
    for (fname, vols) in fnames.iter().zip(fnames_vols) {
        let file = {
            let bytes = super::seqidlist::read_memory_file(fname).map_err(OidListError::reader)?;
            let mut warnings = Vec::new();
            let file = super::seqidlist::read_si_list_packed(&bytes, &mut warnings);
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1314-1318
            // The text reader writes a dropped token's line as it reads, before a binary list's
            // error too.
            super::seqidlist::cerr_lines(warnings, cerr);
            file.map_err(|text| OidListError::reader(SeqDbError::NotFound(text.into_bytes())))?
        };
        let is_v4 = file.info.is_v4;
        let mut ids = file.ids;
        // Binary `.bsl` keeps `in_order = true` (stored order); text lists sort on first `FindSi`.
        if is_v4 {
            ids.sort_unstable();
        }
        let has_user_filter = !user_accs.is_empty() || !neg_user_accs.is_empty();
        // When a binary `.bsl` is intersected/differenced with a search list, `attached` keeps
        // stored file order while the sorted view clones only the span index (sharing the bytes).
        let mut sorted_binary = if !is_v4 && has_user_filter && !ids.is_empty() {
            let mut sorted = ids.clone();
            sorted.sort_unstable();
            Some(sorted)
        } else {
            None
        };
        let attached = std::sync::Arc::new(AliasIdList {
            sis: ids,
            ..Default::default()
        });
        let excluded =
            attach_and_excluded(volumes, vols, std::sync::Arc::clone(&attached), vol_lists);
        if attached.sis.is_empty() {
            continue;
        }
        if has_user_filter {
            let sorted_ref = sorted_binary.as_ref().unwrap_or(&attached.sis);
            let matched = filter_alias_seqids(sorted_ref, fname, &user_accs, neg_user_accs)?;
            if matched.is_empty() {
                continue;
            }
            let entries = ensure_lmdb_entries(entries_slot, lmdb)?;
            super::filter::entries_accessions_to_bits(
                entries,
                matched.as_slice(),
                num_oids,
                &excluded,
                f_bits,
            )
            .map_err(OidListError::reader)?;
            drop(matched);
            sorted_binary.take();
        } else {
            let entries = ensure_lmdb_entries(entries_slot, lmdb)?;
            super::filter::entries_accessions_to_bits(
                entries,
                &attached.sis,
                num_oids,
                &excluded,
                f_bits,
            )
            .map_err(OidListError::reader)?;
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:656-716
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1080-1121
/// `s_ProcessTaxIdFilters`: reads each version 5 alias `TAXIDLIST` file, attaches it to its
/// volumes before any intersection/difference with the search's taxid list, resolves remaining
/// taxids through LMDB `TaxIdsToOids` (failing with `Taxonomy ID(s) not found...` when no OID
/// matches), and sets matching OIDs of included volumes in `f_bits`.
#[allow(clippy::too_many_arguments)]
fn process_taxid_filters(
    fnames: &[&[u8]],
    fnames_vols: &[Vec<&[u8]>],
    volumes: &[TreeVolume<'_>],
    num_oids: u32,
    user: Option<&super::filter::DeflineRule>,
    lmdb: &dyn Fn() -> Result<Vec<super::filter::LmdbEntry>, SeqDbError>,
    entries_slot: &mut Option<Vec<super::filter::LmdbEntry>>,
    f_bits: &mut [u64],
    vol_lists: &mut [Vec<std::sync::Arc<AliasIdList>>],
) -> Result<(), OidListError> {
    if fnames.is_empty() {
        return Ok(());
    }
    let user_taxids = match user {
        Some(super::filter::DeflineRule::Taxids(found)) if !found.is_empty() => Some(found),
        Some(
            super::filter::DeflineRule::Taxids(_)
            | super::filter::DeflineRule::NegativeTaxids(_)
            | super::filter::DeflineRule::Seqids(_)
            | super::filter::DeflineRule::NegativeSeqids(_)
            | super::filter::DeflineRule::Gis(_)
            | super::filter::DeflineRule::NegativeGis(_)
            | super::filter::DeflineRule::Pigs
            | super::filter::DeflineRule::NegativePigs,
        )
        | None => None,
    };
    let neg_user_taxids = match user {
        Some(super::filter::DeflineRule::NegativeTaxids(found)) if !found.is_empty() => Some(found),
        Some(
            super::filter::DeflineRule::NegativeTaxids(_)
            | super::filter::DeflineRule::Taxids(_)
            | super::filter::DeflineRule::Seqids(_)
            | super::filter::DeflineRule::NegativeSeqids(_)
            | super::filter::DeflineRule::Gis(_)
            | super::filter::DeflineRule::NegativeGis(_)
            | super::filter::DeflineRule::Pigs
            | super::filter::DeflineRule::NegativePigs,
        )
        | None => None,
    };
    for (fname, vols) in fnames.iter().zip(fnames_vols) {
        let bytes = super::seqidlist::read_memory_file(fname).map_err(OidListError::reader)?;
        let raw = super::id_list::read_tax_id_list(&bytes)
            .map_err(|text| OidListError::reader(SeqDbError::NotFound(text.into_bytes())))?;
        let raw_non_empty = !raw.is_empty();
        let mut has_past = false;
        let mut taxids = std::collections::BTreeSet::new();
        for number in raw {
            match number {
                super::id_list::ListNumber::Value(value) => {
                    taxids.insert(value as i32);
                }
                super::id_list::ListNumber::Past => has_past = true,
            }
        }
        let attached = std::sync::Arc::new(AliasIdList {
            taxids: taxids.clone(),
            ..Default::default()
        });
        let excluded = attach_and_excluded(volumes, vols, attached, vol_lists);
        if !raw_non_empty {
            continue;
        }
        if let Some(user_set) = user_taxids {
            taxids.retain(|taxid| user_set.contains(taxid));
            has_past = false;
            if taxids.is_empty() {
                continue;
            }
        }
        if let Some(neg_set) = neg_user_taxids {
            taxids.retain(|taxid| !neg_set.contains(taxid));
            if taxids.is_empty() && !has_past {
                continue;
            }
        }
        let entries = ensure_lmdb_entries(entries_slot, lmdb)?;
        let (oids, _) = super::filter::entries_tax_oids(entries, false, &taxids)
            .map_err(OidListError::reader)?;
        if oids.is_empty() {
            return Err(OidListError::reader(SeqDbError::NotFound(
                super::filter::tax_ids_not_found(entries),
            )));
        }
        for oid in oids {
            if oid >= num_oids || excluded.iter().any(|&(s, e)| oid >= s && oid < e) {
                continue;
            }
            f_bits[(oid / 64) as usize] |= 1u64 << (oid % 64);
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:101-107
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:718-761
/// Version 5 Pass 2 (`CSeqDBOIDList::x_ComputeFilters` overload for `CSeqDBLMDBSet`): scans only
/// the root filters (`v5_root_lists`) of each volume's specialized tree for `SEQIDLIST` and
/// `TAXIDLIST`, clears `f_bits` for those volumes, unions the OIDs resolved by
/// `process_seqid_filters` and `process_taxid_filters`, and intersects `words` with `f_bits`.
/// Returns `true` when at least one v5 `SEQIDLIST` or `TAXIDLIST` was applied (making NCBI's
/// `m_AllBits` a bit array, not `Special::AllSet`).
fn v5_list_filters<'a>(
    volumes: &[TreeVolume<'a>],
    v5_root_lists: &[&'a [AliasList]],
    num_oids: u32,
    user: Option<&super::filter::DeflineRule>,
    lmdb: &dyn Fn() -> Result<Vec<super::filter::LmdbEntry>, SeqDbError>,
    words: &mut [u64],
    vol_lists: &mut [Vec<std::sync::Arc<AliasIdList>>],
    cerr: &mut Vec<Vec<u8>>,
) -> Result<bool, OidListError> {
    let mut seqid_fnames: Vec<&'a [u8]> = Vec::new();
    let mut seqid_vols: Vec<Vec<&'a [u8]>> = Vec::new();
    let mut taxid_fnames: Vec<&'a [u8]> = Vec::new();
    let mut taxid_vols: Vec<Vec<&'a [u8]>> = Vec::new();
    let mut cleared: Vec<(u64, u64)> = Vec::new();
    for (volume, root_lists) in volumes.iter().zip(v5_root_lists) {
        let mut vol_cleared = false;
        for list in *root_lists {
            match list.kind {
                IdListKind::Si => {
                    add_filter_file(&list.path, volume.name, &mut seqid_fnames, &mut seqid_vols);
                    vol_cleared = true;
                }
                IdListKind::TaxId => {
                    add_filter_file(&list.path, volume.name, &mut taxid_fnames, &mut taxid_vols);
                    vol_cleared = true;
                }
                IdListKind::Gi | IdListKind::Ti => {}
            }
        }
        if vol_cleared {
            cleared.push((
                u64::from(volume.range.first()),
                u64::from(volume.range.end()),
            ));
        }
    }
    if seqid_fnames.is_empty() && taxid_fnames.is_empty() {
        return Ok(false);
    }
    let mut f_bits = vec![0u64; (num_oids as usize).div_ceil(64)];
    set_bits(&mut f_bits, 0, u64::from(num_oids));
    for (start, end) in cleared {
        clear_bits(&mut f_bits, start, end);
    }
    let mut entries_slot = None;
    process_seqid_filters(
        &seqid_fnames,
        &seqid_vols,
        volumes,
        num_oids,
        user,
        lmdb,
        &mut entries_slot,
        &mut f_bits,
        vol_lists,
        cerr,
    )?;
    process_taxid_filters(
        &taxid_fnames,
        &taxid_vols,
        volumes,
        num_oids,
        user,
        lmdb,
        &mut entries_slot,
        &mut f_bits,
        vol_lists,
    )?;
    for (word, kept) in words.iter_mut().zip(&f_bits) {
        *word &= kept;
    }
    Ok(true)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.hpp:104-114,248-251
// `x_Alloc` resizes `m_Bits` to the byte count covering the bit span rounded up to whole bytes.
// When the span fits in a signed 32-bit count, it allocates that many bytes. When it wraps across
// 64 bits: for -7 through -1 it allocates 0 bytes — safe for a reversed volume range where start
// exceeds end (where `CheckOrFindBit` and `x_IdsToBitSet` never index `m_Bits`), but out-of-bounds
// when start is below end (such as 0 through -1). For -8 and below, `x_Alloc` requests ~2^61 bytes
// and throws `std::bad_alloc`.
/// The allocated byte count of a normal `CSeqDB_BitSet` from `start` to `end`, or `None` when
/// NCBI's `x_Alloc` throws `std::bad_alloc` or wraps to 0 bytes with `start` below `end`.
pub(super) fn bitset_alloc_bytes(start: u64, end: u64) -> Option<u64> {
    let bits = end.wrapping_sub(start);
    if bits <= i32::MAX as u64 {
        Some(bits.div_ceil(8))
    } else if start > end && bits >= u64::MAX - 6 {
        Some(0)
    } else {
        None
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.hpp:104-114
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.hpp:248-251
/// The shape of an NCBI `CSeqDB_BitSet`, which its operations decide by: the OIDs
/// `[start, end)` and whether it is a special set (all of them set, `eAllSet`, or none,
/// `eAllClear`) or a bit array (`eNone`) of one bit per OID, rounded up to whole bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct BitSetShape {
    pub start: u64,
    pub end: u64,
    pub special: BitSetSpecial,
}

/// `CSeqDB_BitSet::ESpecialCase`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum BitSetSpecial {
    /// `eNone`: a bit array.
    None,
    /// `eAllSet`.
    AllSet,
    /// `eAllClear`.
    AllClear,
}

/// The result of `UnionWith` ([`BitSetShape::union_with`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum BitSetUnion {
    /// The set itself.
    Left,
    /// A copy of the other set.
    Right,
    /// A bit array of this shape (`x_Normalize` widens the range to both).
    Array(BitSetShape),
}

impl BitSetShape {
    pub(super) fn new(start: u64, end: u64, special: BitSetSpecial) -> Self {
        Self {
            start,
            end,
            special,
        }
    }

    /// The bytes of the bit array (`x_Alloc`: `(bits + 7) >> 3`, wrapping on reversed ranges).
    pub(super) fn bytes(self) -> u64 {
        self.end.wrapping_sub(self.start).wrapping_add(7) >> 3
    }

    /// The upper bound of representable OIDs in this shape for `OidFilter` (at least `num_oids`;
    /// clamped to `num_oids` when `end` is a sign-extended negative `int` in an `AllSet` shape).
    pub(super) fn bitset_end(self, num_oids: u32) -> u32 {
        i32::try_from(self.end)
            .ok()
            .and_then(|end| u32::try_from(end).ok())
            .map_or(num_oids, |end| end.max(num_oids))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:142-189
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:309-334
    /// `UnionWith`: which set the union is, by the shapes.
    pub(super) fn union_with(self, other: Self) -> BitSetUnion {
        if other.special == BitSetSpecial::AllClear {
            return BitSetUnion::Left;
        }
        if self.special == BitSetSpecial::AllClear {
            return BitSetUnion::Right;
        }
        if other.start >= self.start
            && other.end <= self.end
            && self.special == BitSetSpecial::AllSet
        {
            return BitSetUnion::Left;
        }
        if other.start <= self.start
            && other.end >= self.end
            && other.special == BitSetSpecial::AllSet
        {
            return BitSetUnion::Right;
        }
        BitSetUnion::Array(Self::new(
            self.start.min(other.start),
            self.end.max(other.end),
            BitSetSpecial::None,
        ))
    }
}

/// An NCBI `CSeqDB_BitSet` of OIDs of one volume ([`volume_set`]): its shape and, for a bit
/// array, its OIDs.
#[derive(Debug, Clone)]
struct OidSet {
    shape: BitSetShape,
    /// The OIDs of a bit array (`BitSetSpecial::None`), bit `oid - frame.start` of the volume's
    /// [`Frame`]; empty for a special set, whose OIDs its shape gives.
    bits: Vec<u64>,
}

impl OidSet {
    fn special(start: u64, end: u64, special: BitSetSpecial) -> Self {
        Self {
            shape: BitSetShape::new(start, end, special),
            bits: Vec::new(),
        }
    }

    /// A bit array over the OIDs of the volume (`x_GetOidMask`).
    fn array(frame: Frame, bits: Vec<u64>) -> Self {
        Self {
            shape: BitSetShape::new(frame.start, frame.end, BitSetSpecial::None),
            bits,
        }
    }

    /// The OIDs of the set, as bits over the volume's OIDs.
    fn into_words(self, frame: Frame) -> Vec<u64> {
        match self.shape.special {
            BitSetSpecial::None => self.bits,
            BitSetSpecial::AllClear => frame.clear_words(),
            BitSetSpecial::AllSet => frame.range_words(self.shape.start, self.shape.end),
        }
    }

    /// ORs the OIDs of the set into the global bits `words`.
    fn or_into(self, words: &mut [u64], frame: Frame) {
        match self.shape.special {
            BitSetSpecial::AllClear => {}
            BitSetSpecial::AllSet => {
                if self.shape.start < self.shape.end && self.shape.end <= i32::MAX as u64 {
                    set_bits(words, self.shape.start, self.shape.end);
                }
            }
            BitSetSpecial::None => {
                if !self.bits.is_empty() && frame.nonnegative_len().is_some() {
                    or_at(words, &self.bits, frame.start as u32);
                }
            }
        }
    }

    /// `UnionWith`: the union of the OIDs, in the shape [`BitSetShape::union_with`] gives.
    fn union_with(self, other: Self, frame: Frame) -> Self {
        match self.shape.union_with(other.shape) {
            BitSetUnion::Left => self,
            BitSetUnion::Right => other,
            BitSetUnion::Array(shape) => {
                let mut bits = self.into_words(frame);
                for (word, other) in bits.iter_mut().zip(other.into_words(frame)) {
                    *word |= other;
                }
                Self { shape, bits }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:222-243
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:376-405
    // Of a bit array and a special all-set, NCBI clears the array's bits from its first OID up
    // to the range's start (`a.start < b.start`) and from the range's end up to its last OID
    // (`a.end > b.end`), one bit or one byte at a time at the OID less the array's first. A range
    // that ends before the array's first OID (when `a.end > b.end`) makes the first index wrap
    // below 0: NCBI writes far outside the array and crashes (probes D1a_P, D1a_R of line RG
    // D1b-1, SIGSEGV); one that starts past the array's bytes writes past them, over NCBI's heap:
    // NCBI aborts or crashes (probes RB9_T200 to RB9_T19990 of review B of D1b-1), or, where the
    // cleared bytes stay in the unused end of the array's allocation, keeps no OID (RB_S,
    // RB9_T21), as where it reads past an OID list file's page (`OidListError::PastPage`). Inside
    // the array's last byte the clearing is harmless (probe D1a_Q: no OID). When `a.start >= b.start`
    // and `a.end <= b.end` (including reversed ranges `a == b`), neither clear runs.
    /// Whether NCBI's `IntersectWith` of this set with `other` clears bits outside this bit
    /// array (`OidListError::RangeOutsideBits`).
    fn clears_outside(&self, other: &Self) -> bool {
        let (a, b) = (self.shape, other.shape);
        if a.special != BitSetSpecial::None || b.special != BitSetSpecial::AllSet {
            return false;
        }
        let low_oob = a.start < b.start && (b.start - 1 - a.start) / 8 >= a.bytes();
        let high_oob = a.end > b.end && (b.end < a.start || (a.end - 1 - a.start) / 8 >= a.bytes());
        low_oob || high_oob
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:191-294
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:90-140
    // Of a special all-set and a bit array, the bit array keeps its shape and loses its bits
    // outside the all-set's range (where NCBI's clearing stays inside the array:
    // `clears_outside`). Two bit arrays with the same first OID and the same bytes
    // are ANDed byte by byte. Any other two bit arrays take NCBI's last loop, which walks the set
    // bits of this set and passes its index by reference to the other set's search for its next
    // set bit: where the other set has one, the index jumps there and no bit is cleared, so the
    // only bits cleared are those past the other set's last set bit (probes B1 of review A of line
    // RG D1b-1: OIDs 2-4 and 8-10 under an OID list of OID 2 keep OIDs 1 and 2, under one of OID 8
    // the OIDs 1-3, 7, 8). The result keeps this set's shape. That loop is modeled for an `other`
    // that starts at or before this set (the filter over the volume's OIDs of `volume_set`): of an
    // `other` without set bits that starts later, NCBI keeps this set's bits before it.
    /// `IntersectWith`: this set ANDed with `other` as NCBI computes it.
    fn intersect_with(self, other: Self, frame: Frame) -> Self {
        let (a, b) = (self.shape, other.shape);
        if a.special == BitSetSpecial::AllClear {
            return self;
        }
        if b.special == BitSetSpecial::AllClear {
            return other;
        }
        match (a.special, b.special) {
            (BitSetSpecial::AllSet, BitSetSpecial::AllSet) => {
                let start = a.start.max(b.start);
                let end = a.end.min(b.end);
                if start >= end {
                    Self::special(a.start, a.end, BitSetSpecial::AllClear)
                } else {
                    Self::special(start, end, BitSetSpecial::AllSet)
                }
            }
            (BitSetSpecial::AllSet, _) => other.and_words(frame.range_words(a.start, a.end)),
            (_, BitSetSpecial::AllSet) => self.and_words(frame.range_words(b.start, b.end)),
            _ if a.start == b.start && a.bytes() == b.bytes() => self.and_words(other.bits),
            _ => {
                debug_assert!(b.start <= a.start, "the other set starts after this one");
                let last = other
                    .bits
                    .iter()
                    .rposition(|&word| word != 0)
                    .map(|at| at as u64 * 64 + 63 - u64::from(other.bits[at].leading_zeros()));
                let kept = match last {
                    Some(last) => frame.range_words(frame.start, frame.start + last + 1),
                    None => frame.clear_words(),
                };
                self.and_words(kept)
            }
        }
    }

    /// The bit array with only its OIDs that `kept` (bits over the volume's OIDs) holds.
    fn and_words(mut self, kept: Vec<u64>) -> Self {
        for (word, kept) in self.bits.iter_mut().zip(kept) {
            *word &= kept;
        }
        self
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfilter.cpp:57-78
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfilter.cpp:38-55
// The filters of a node are its OID range, its OID list, its id lists and its membership bit.
/// A node of NCBI's filter tree specialised to one volume (`CSeqDB_FilterTree::Specialize`):
/// its OID range, OID list, id lists and membership bit, its sub-nodes, and how many times it
/// names the volume.
struct VolumeNode<'a> {
    /// The alias file of the node (`m_ThisName`), `None` for the top node.
    name: Option<&'a [u8]>,
    range: Option<OidRange>,
    oid_list: Option<&'a [u8]>,
    /// The `OID_MASK_TYPE` of `oid_list`.
    oid_mask_type: u32,
    lists: &'a [AliasList],
    memb_bit: Option<u32>,
    nodes: Vec<VolumeNode<'a>>,
    volumes: usize,
}

impl VolumeNode<'_> {
    /// Whether the node has a filter of its own (`GetFilters()` not empty).
    fn has_filters(&self) -> bool {
        self.range.is_some()
            || self.oid_list.is_some()
            || !self.lists.is_empty()
            || self.memb_bit.is_some()
    }
}

/// `Specialize` for `volume`, of the tree under `node`; `None` when no branch reaches the volume.
fn specialize<'a>(node: &'a AliasNode, volume: &[u8]) -> Option<VolumeNode<'a>> {
    let mut clone = VolumeNode {
        name: node.this_name.as_deref(),
        range: node.range,
        oid_list: node.oid_list.as_deref(),
        oid_mask_type: node.oid_mask_type,
        lists: &node.lists,
        memb_bit: node.memb_bit,
        nodes: Vec::new(),
        volumes: 0,
    };
    for sub in node
        .subnodes
        .iter()
        .filter_map(|sub| specialize(sub, volume))
    {
        if sub.has_filters() {
            clone.nodes.push(sub);
        } else {
            clone.nodes.extend(sub.nodes);
            clone.volumes += sub.volumes;
        }
    }
    clone.volumes += node.vol_names.iter().filter(|name| *name == volume).count();
    while !clone.has_filters() && clone.volumes == 0 && clone.nodes.len() == 1 {
        clone = clone.nodes.pop().expect("one sub-node");
    }
    (!clone.nodes.is_empty() || clone.volumes > 0).then_some(clone)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:247-258
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:183-201
// The filter tree's top node has one sub-node per alias file of the top node
// (`BuildFilterTree`, seqdbalias.cpp:1880-1894); a node with an OID list or an id list besides
// its range has two filters or more. The bounds are NCBI's `int`s
// (`OidRange::bounds`), negative
// for a value of 2^31 or more: a negative `oid_begin` starts at 0, a negative `oid_end` ends at
// 0, and `LAST_OID 0` (`oid_end` 0) ends at the last OID.
/// The iteration range NCBI sets on its first OID-list build when the top node has exactly one
/// alias file and that file's only filter is an OID range: `[begin, end)` as `SetIterationRange` clamps it
/// to the `num_oids` OIDs of the volume set. `None` in every other case.
pub(super) fn top_iteration_range(root: &AliasNode, num_oids: u32) -> Option<(u32, u32)> {
    let [only] = root.subnodes.as_slice() else {
        return None;
    };
    if only.oid_list.is_some() || !only.lists.is_empty() || only.memb_bit.is_some() {
        return None;
    }
    let (oid_begin, oid_end) = only.range?.bounds();
    let num_oids = i64::from(num_oids);
    let mut restrict_begin = i64::from(oid_begin.max(0));
    let mut restrict_end = i64::from(oid_end.max(0));
    if oid_begin == 0 && oid_end == 0 {
        restrict_end = num_oids;
    } else {
        if oid_end == 0 || restrict_end > num_oids {
            restrict_end = num_oids;
        }
        if restrict_begin > restrict_end {
            restrict_begin = restrict_end;
        }
    }
    Some((restrict_begin as u32, restrict_end as u32))
}

fn join_delim(a: &mut Vec<u8>, b: &[u8]) {
    if b.is_empty() {
        return;
    }
    if !a.is_empty() {
        a.extend_from_slice(b"; ");
    }
    a.extend_from_slice(b);
}

/// The key / value pairs of `bytes` read as NCBI reads an alias file (`m_Values`: each key once
/// with its last value, in the order of the keys' bytes). For each `AliasKey`, `read_values` keeps
/// the same value, and no other.
#[cfg(test)]
pub(super) fn test_read_values(bytes: &[u8]) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut pairs = std::collections::BTreeMap::new();
    alias_lines(&mut bytes.to_vec(), |text, [key, key_end, start, end]| {
        pairs.insert(text[key..key_end].to_vec(), text[start..end].to_vec());
    });
    let values = read_values(bytes.to_vec());
    let mut found = 0;
    for (name, value) in &pairs {
        if let Some(key) = AliasKey::of(name) {
            assert_eq!(values.get(key), Some(value.as_slice()));
            found += 1;
        }
    }
    let kept = values
        .values
        .as_ref()
        .map_or(0, |slots| slots.iter().flatten().count());
    assert_eq!(kept, found);
    pairs.into_iter().collect()
}

/// The value of the key named `name` that `read_values` keeps of `bytes`.
#[cfg(test)]
pub(super) fn test_read_value(bytes: &[u8], name: &[u8]) -> Option<Vec<u8>> {
    read_values(bytes.to_vec())
        .get(AliasKey::of(name)?)
        .map(<[u8]>::to_vec)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:929-958
// blastdbcmd prints this list under "Volumes:" (`FindVolumePaths` with `volumes` and
// false, blastdbcmd.cpp:568): the volumes of the first two levels of the
// alias tree and the alias files of the third. The tests compare it with what
// NCBI printed.
/// What `blastdbcmd -info` lists under "Volumes:" for the database `dbname`.
pub(super) fn info_volumes(
    dbname: &[u8],
    seqtype: SeqType,
    search: &SearchPath,
) -> Result<Vec<Vec<u8>>, SeqDbError> {
    let tree = resolve_in(dbname, seqtype, search)?;
    let mut vols: Vec<Vec<u8>> = tree.root.vol_names.clone();
    for node in &tree.root.subnodes {
        vols.extend(node.vol_names.iter().cloned());
        vols.extend(node.subnodes.iter().filter_map(|sub| sub.this_name.clone()));
    }
    vols.sort_by(|a, b| {
        path_base_name(a)
            .cmp(path_base_name(b))
            .then_with(|| a.cmp(b))
    });
    vols.dedup();
    Ok(vols)
}

#[cfg(test)]
pub(super) fn test_split_quoted(dbname: &[u8], keep_quote: bool) -> Vec<&[u8]> {
    split_quoted(dbname, keep_quote)
}

#[cfg(test)]
#[path = "alias_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "alias_settled_tests.rs"]
mod settled_tests;
