//! NCBI's walk of a directory for the databases in it (`FindBlastDBs`, `CBlastDbFinder`): the
//! names that end in `.pin`, `.pal`, `.nin` or `.nal`, in double quotes, sorted. The one owner of
//! the walk: `losat blastdbcmd -list` and `losat blastdbcheck -dir` read it, and so does the check
//! of their `-logfile` (`report::log_inputs`), with the files that the run creates before the
//! walk; the run then takes the check's walk ([`Found`]).

use crate::blastinput::ncbi_environment::PathRules;
use crate::utils::os_bytes::path_from_bytes;
use crate::utils::same_file::{created_file_name, same_file_target};

use std::collections::BTreeSet;
use std::io::Read;
use std::path::PathBuf;

use super::SeqType;

/// A database the walk found (`SSeqDBInitInfo`): its name in double quotes, as NCBI keeps
/// it, and its molecule type.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FoundDb {
    pub(crate) quoted: Vec<u8>,
    pub(crate) seqtype: SeqType,
}

impl FoundDb {
    /// `CBlastDbFinder` of the file `path` (`<name>.pin` ...): its name without the extension in
    /// double quotes, a nucleotide database for `.n??`.
    fn of_file(path: &[u8]) -> Self {
        let base = &path[..path.len() - 4];
        let mut quoted = Vec::with_capacity(base.len() + 2);
        quoted.push(b'"');
        quoted.extend_from_slice(base);
        quoted.push(b'"');
        FoundDb {
            quoted,
            seqtype: if path[path.len() - 3] == b'n' {
                SeqType::Nucleotide
            } else {
                SeqType::Protein
            },
        }
    }

    /// `NStr::Replace` of the double quote by `kEmptyStr` in `m_BlastDbName`: the name without the
    /// double quotes.
    pub(crate) fn file_name(&self) -> Vec<u8> {
        self.quoted.iter().copied().filter(|&b| b != b'"').collect()
    }
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbifile.hpp:3019-3076
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1350-1364
// The masks are `*.pin`, `*.pal`, `*.nin`, `*.nal` (with case); a file is not opened, so an
// empty or stray `x.pin` is a database, and so is a link that leads nowhere (`IsDir` is
// false for it). The sub-directories (`*`) are entered with `-recursive`, links to
// directories too. The order of the directory does not matter: the list is sorted.
// No NCBI counterpart for `created`: NCBI 2.17.0 creates the file of `-logfile` before the walk,
// which then finds it (a new `-logfile T/new.pal` is listed as `T/new`).
/// `FindFilesInDir` of `dir` (a `CDir`) with `masks`, the sub-directory mask `"*"`, `finder` and
/// the flags `fFF_File` and `recursive`: the databases of the files of `dir` whose names end with
/// one of `extensions` (`.pin` ...) to `found`'s `disk`, and those of the files `created` that the
/// walk would find there to its `made`.
fn find_files(
    dir: &[u8],
    extensions: &[&str],
    recursive: bool,
    created: &[PathBuf],
    found: &mut Found,
) {
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:298-313
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3956-3961
    // The `CDir` of `dir` drops its trailing separators (`//` becomes empty). An empty directory
    // is the current one, its names without a prefix (probes K36, K37).
    let dir = PathRules::HOST.reset(dir);
    let read = if dir.is_empty() {
        std::fs::read_dir(".")
    } else {
        std::fs::read_dir(path_from_bytes(dir))
    };
    let Ok(entries) = read else {
        return;
    };
    let prefix = PathRules::HOST.add_trailing_separator(dir);
    let matches = |name: &[u8]| extensions.iter().any(|ext| name.ends_with(ext.as_bytes()));
    for entry in entries.flatten() {
        let name = entry.file_name();
        let name = name.as_encoded_bytes();
        let mut full = prefix.clone();
        full.extend_from_slice(name);
        let is_dir =
            || std::fs::metadata(path_from_bytes(full.as_slice())).is_ok_and(|meta| meta.is_dir());
        let mut known_dir = None;
        if matches(name) {
            let dir = is_dir();
            known_dir = Some(dir);
            if !dir {
                found.disk.push(FoundDb::of_file(&full));
            }
        }
        if recursive && known_dir.unwrap_or_else(is_dir) {
            find_files(&full, extensions, recursive, created, found);
        }
    }
    // A created file is a new entry of the directory that holds its target.
    for (index, log) in created.iter().enumerate() {
        let Some(name) = created_file_name(log) else {
            continue;
        };
        let name = name.as_encoded_bytes();
        let mut full = prefix.clone();
        full.extend_from_slice(name);
        let path = path_from_bytes(full.as_slice());
        if matches(name)
            && std::fs::symlink_metadata(&path).is_err()
            && same_file_target(log, &path)
        {
            let db = FoundDb::of_file(&full);
            found.made.push(Made {
                created: index,
                path: full,
                db,
            });
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1366-1427
// A database goes when its quoted name holds a name of a `DBLIST` line of an alias file of
// the list anywhere: `"db/p5"` of blastdb_aliastool takes `"db/p5"` and not `db/p5n` (the
// quotes anchor it), `n5` of a hand-written list takes `n5`, `n55` and `n5x` (probes L03,
// J162, J167 of line BDC). Only spaces part the names; a `\r` stays on the last. The file is
// NCBI's `CNcbiIfstream` in text mode (`files::open_text_file`): on Windows a `\r\n` is read as
// `\n` (an alias file that LOSAT or NCBI writes there ends its lines so).
/// `-remove_redundant_dbs`: drops from `dbs` every database an alias file of `dbs` names; the
/// alias files that it opens to read go to `reads`. A file `created` is an empty file.
fn remove_alias_components(dbs: &mut Vec<FoundDb>, created: &[PathBuf], reads: &mut Vec<Vec<u8>>) {
    let mut remove = BTreeSet::new();
    for db in dbs.iter() {
        let name = db.file_name();
        let (alias, index) = match db.seqtype {
            SeqType::Nucleotide => (".nal", ".nin"),
            SeqType::Protein => (".pal", ".pin"),
        };
        let mut path = name.clone();
        path.extend_from_slice(alias.as_bytes());
        let alias_path = path_from_bytes(path.as_slice());
        // A file `created` is there when the walk reads the alias files, a dangling link's
        // target among them (NCBI's `CFile::Exists` follows the link).
        let made = || created.iter().any(|log| same_file_target(log, &alias_path));
        let is_file = std::fs::metadata(&alias_path).is_ok_and(|meta| meta.is_file());
        if !is_file && !made() {
            path = name;
            path.extend_from_slice(index.as_bytes());
        }
        if path.last() != Some(&b'l') {
            continue;
        }
        reads.push(path.clone());
        if !is_file {
            continue;
        }
        let mut text = Vec::new();
        let read =
            crate::ncbi_app::files::open_text_file(path_from_bytes(path.as_slice()).as_os_str())
                .and_then(|mut file| file.read_to_end(&mut text));
        if read.is_err() {
            continue;
        }
        for line in text.split(|&b| b == b'\n') {
            if !line.starts_with(b"DBLIST") {
                continue;
            }
            let tokens: Vec<&[u8]> = line
                .split(|&b| b == b' ')
                .filter(|token| !token.is_empty())
                .collect();
            remove.extend(tokens.iter().skip(1).map(|token| token.to_vec()));
        }
    }
    for token in &remove {
        dbs.retain(|db| !contains(&db.quoted, token));
    }
}

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    needle.is_empty()
        || haystack
            .windows(needle.len())
            .any(|window| window == needle)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1428-1462
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdb.hpp:1550-1561
// The names compare as their bytes with the quotes: `"db/a b"` before `"db/a!"` before
// `"db/x"` before `"db/x.00"`; for one name the protein database first (`eProtein` is 0).
/// The order of `FindBlastDBs`'s list.
fn sort(dbs: &mut [FoundDb]) {
    let rank = |seqtype: SeqType| match seqtype {
        SeqType::Protein => 0,
        SeqType::Nucleotide => 1,
    };
    dbs.sort_by(|a, b| {
        a.quoted
            .cmp(&b.quoted)
            .then(rank(a.seqtype).cmp(&rank(b.seqtype)))
    });
}

/// `FindBlastDBs` with `dir`, `dbtype`, `recursive`, true and `remove_redundant`: blastdbcmd's
/// `-list` and blastdbcheck's `-dir` (without `remove_redundant`). The run takes the files of the
/// directory from `walked`, the walk that the `-logfile` check of the run made (`Args::walked`),
/// where that is a walk of `dir`, `dbtype` and `recursive` ([`Found::run_walk`]); else it walks
/// the directory now.
pub(crate) fn find_blast_dbs(
    dir: &[u8],
    dbtype: &str,
    recursive: bool,
    remove_redundant: bool,
    walked: Option<&Found>,
) -> Vec<FoundDb> {
    match walked.filter(|found| found.is_walk_of(dir, dbtype, recursive)) {
        Some(found) => found.run_walk(remove_redundant),
        None => run_dbs(
            find(dir, dbtype, recursive, &[]).disk,
            &[],
            remove_redundant,
        ),
    }
}

/// What a walk of a directory reads ([`Found::walk`]).
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct Walk {
    /// The databases found, as [`find_blast_dbs`] gives them.
    pub(crate) dbs: Vec<FoundDb>,
    /// The alias files that `-remove_redundant_dbs` opens to read their `DBLIST` lines.
    pub(crate) alias_reads: Vec<Vec<u8>>,
}

/// A database of a file that the run creates before its walk ([`find`]'s `created`).
#[derive(Debug)]
struct Made {
    /// The index of the file in `created`.
    created: usize,
    /// The path of the new entry of the directory (the walk's `prefix` and the file's name).
    path: Vec<u8>,
    db: FoundDb,
}

// No NCBI counterpart: NCBI's run walks the directory once, after it has created the file of
// `-logfile` (and blastdbcmd's `-out`, blastdbcheck's report); LOSAT's `-logfile` check walks it
// before the run creates them (`report::log_inputs`), and the run takes that walk with the files
// that it has created since ([`Found::run_walk`]) in place of a walk of its own.
/// The files of a directory that one walk found ([`find`]): those on disk, and those that the run
/// would create there before its walk.
#[derive(Debug)]
pub(crate) struct Found {
    dir: Vec<u8>,
    dbtype: String,
    recursive: bool,
    /// The databases of the files of the directory at the walk, in the directory's order.
    disk: Vec<FoundDb>,
    /// The databases of the files `created` that were not there and that the walk would find.
    made: Vec<Made>,
}

/// The walk of `dir` for the databases of `dbtype` (`guess`: both types), `recursive`, of a run
/// that creates the files `created` before its walk (the files of its `-logfile`, and the other
/// files that it creates first).
pub(crate) fn find(dir: &[u8], dbtype: &str, recursive: bool, created: &[PathBuf]) -> Found {
    let mut extensions = Vec::new();
    if dbtype != "nucl" {
        extensions.extend([".pin", ".pal"]);
    }
    if dbtype != "prot" {
        extensions.extend([".nin", ".nal"]);
    }
    let mut found = Found {
        dir: dir.to_vec(),
        dbtype: dbtype.to_owned(),
        recursive,
        disk: Vec::new(),
        made: Vec::new(),
    };
    find_files(dir, &extensions, recursive, created, &mut found);
    found
}

impl Found {
    /// Whether this is the walk of `dir` for `dbtype`, `recursive`.
    fn is_walk_of(&self, dir: &[u8], dbtype: &str, recursive: bool) -> bool {
        self.dir == dir && self.dbtype == dbtype && self.recursive == recursive
    }

    /// What the walk of a run that creates the files `counted` before its walk reads
    /// ([`find_blast_dbs`] with `remove_redundant`): `counted` are the first of the walk's
    /// `created` ([`find`]), the others are left out. Each file of `counted` that the walk finds
    /// is a database of an empty file, and an empty alias file of `-remove_redundant_dbs`.
    pub(crate) fn walk(&self, remove_redundant: bool, counted: &[PathBuf]) -> Walk {
        let mut dbs = self.disk.clone();
        dbs.extend(
            self.made
                .iter()
                .filter(|made| made.created < counted.len())
                .map(|made| made.db.clone()),
        );
        let mut alias_reads = Vec::new();
        if remove_redundant {
            remove_alias_components(&mut dbs, counted, &mut alias_reads);
        }
        sort(&mut dbs);
        Walk { dbs, alias_reads }
    }

    /// The run's list ([`find_blast_dbs`] with `remove_redundant`): the databases of the files of
    /// the directory at the walk, and of each file that the run would create that is now an entry
    /// of the directory that is not a directory (one database for each path), as the run's own
    /// walk would find them now.
    pub(crate) fn run_walk(&self, remove_redundant: bool) -> Vec<FoundDb> {
        run_dbs(self.disk.clone(), &self.made, remove_redundant)
    }
}

/// The list of `disk` and of the files `made` that are there now, without `remove_redundant`'s
/// components, sorted.
fn run_dbs(mut dbs: Vec<FoundDb>, made: &[Made], remove_redundant: bool) -> Vec<FoundDb> {
    for (index, file) in made.iter().enumerate() {
        if made[..index]
            .iter()
            .any(|earlier| earlier.path == file.path)
        {
            continue;
        }
        let path = path_from_bytes(file.path.as_slice());
        if std::fs::symlink_metadata(&path).is_ok()
            && !std::fs::metadata(&path).is_ok_and(|meta| meta.is_dir())
        {
            dbs.push(file.db.clone());
        }
    }
    if remove_redundant {
        remove_alias_components(&mut dbs, &[], &mut Vec::new());
    }
    sort(&mut dbs);
    dbs
}

#[cfg(test)]
#[path = "find_tests.rs"]
mod tests;
