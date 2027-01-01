//! The list options of a database search: `-taxids`, `-taxidlist`, `-negative_taxids`,
//! `-negative_taxidlist` and `-no_taxid_expansion` (DI-8a), `-seqidlist` and `-negative_seqidlist`
//! (DI-8b), `-gilist` and `-negative_gilist` across all six database search programs, and
//! `-ipglist` and `-negative_ipglist` on protein-database search programs (`blastp`, `blastx`,
//! `psiblast`). The list is read as NCBI's handler of the database arguments reads it
//! (`s_GetTaxIDList`, `CSeqDBFileGiList`), and the search's database is restricted to it
//! (`seqdb::SeqDb::restrict`).

use crate::report::archive::RunDiagnostics;
use crate::report::diag_log::{ERROR, WARNING};
use crate::wording::DATABASE_ERROR;
use std::collections::BTreeSet;
use std::ffi::{OsStr, OsString};

use anyhow::Result;

use crate::blastinput::app::{options_error, options_error_bytes};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::NativeError;
use crate::ncbi_str::{string_to_int, ALLOW_LEADING_SPACES, ALLOW_TRAILING_SPACES};
use crate::seqdb::file::DbFile;
use crate::seqdb::lmdb_read::ReadError;
use crate::seqdb::tax_sqlite::{QueryReadFailure, TaxonomySqlite, VIEW_REFUSAL};
use crate::seqdb::{id_list, seqidlist, DbList, GiList, PigList, SearchPath, SeqidList, TaxidList};
use crate::utils::os_bytes::os_str_bytes;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2257-2326
// The exclusions among the list options, with `-subject` and (on the programs' `-subject_loc`)
// with `-subject_loc` are NCBI's argument reader's (`cli::reader`: its usage,
// `Incompatible with argument`, exit status 1). Note that `-ipglist` and `-negative_ipglist` are
// not in NCBI's `kBlastDBFilteringOptions`, so they can be passed alongside another list option
// and `ExtractAlgorithmOptions`'s branch order decides which one takes effect.
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2211-2259
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2282-2289
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2302-2326
/// The list options of a search program's command line.
#[derive(Debug, Clone, Default)]
pub struct DbFilterArgs {
    /// `-gilist`: a file of GIs (text or binary).
    pub gilist: Option<OsString>,
    /// `-negative_gilist`: a file of GIs to leave out.
    pub negative_gilist: Option<OsString>,
    /// `-seqidlist`: a file of Seq-ids (text, or binary from `blastdb_aliastool`).
    pub seqidlist: Option<OsString>,
    /// `-negative_seqidlist`: a file of Seq-ids to leave out.
    pub negative_seqidlist: Option<OsString>,
    /// `-taxids`: taxids separated by commas.
    pub taxids: Option<OsString>,
    /// `-taxidlist`: a file of taxids, one per line.
    pub taxidlist: Option<OsString>,
    /// `-negative_taxids`: taxids separated by commas.
    pub negative_taxids: Option<OsString>,
    /// `-negative_taxidlist`: a file of taxids, one per line.
    pub negative_taxidlist: Option<OsString>,
    /// `-ipglist`: a file of IPGs/PIGs (text or binary; protein databases only).
    pub ipglist: Option<OsString>,
    /// `-negative_ipglist`: a file of IPGs/PIGs to leave out (protein databases only).
    pub negative_ipglist: Option<OsString>,
    /// `-no_taxid_expansion`: the taxids alone, without their descendants.
    pub no_taxid_expansion: bool,
    /// Whether a given argument excludes `-no_taxid_expansion` (`blastn -window_masker_taxid`):
    /// a taxid list, which reads the flag, is then NCBI's argument error (`resolve`).
    pub no_taxid_expansion_excluded: bool,
}

impl DbFilterArgs {
    // No NCBI counterpart: NCBI's programs read `CArgs` where their option handles take each value
    // (line RG DECISIONS K4i-3-1).
    /// The options of `args` for a nucleotide-database search program (`blastn`, `tblastn`,
    /// `tblastx`), which has no `-ipglist` or `-negative_ipglist`.
    pub(crate) fn from_args(
        args: &crate::ncbi_app::args::Args,
    ) -> Result<Self, crate::ncbi_app::args::NotConverted> {
        Self::from_args_inner(args, false)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastp_args.cpp:63
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:64
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/psiblast_args.cpp:59
    /// The options of `args` for a protein-database search program (`blastp`, `blastx`,
    /// `psiblast`), which enables `-ipglist` and `-negative_ipglist` via
    /// `SetIPGFilteringSupport`.
    pub(crate) fn from_args_with_ipg(
        args: &crate::ncbi_app::args::Args,
    ) -> Result<Self, crate::ncbi_app::args::NotConverted> {
        Self::from_args_inner(args, true)
    }

    fn from_args_inner(
        args: &crate::ncbi_app::args::Args,
        with_ipg: bool,
    ) -> Result<Self, crate::ncbi_app::args::NotConverted> {
        Ok(DbFilterArgs {
            gilist: args.given_option("gilist")?,
            negative_gilist: args.given_option("negative_gilist")?,
            seqidlist: args.given_option("seqidlist")?,
            negative_seqidlist: args.given_option("negative_seqidlist")?,
            taxids: args.given_option("taxids")?,
            taxidlist: args.given_option("taxidlist")?,
            negative_taxids: args.given_option("negative_taxids")?,
            negative_taxidlist: args.given_option("negative_taxidlist")?,
            ipglist: if with_ipg {
                args.given_option("ipglist")?
            } else {
                None
            },
            negative_ipglist: if with_ipg {
                args.given_option("negative_ipglist")?
            } else {
                None
            },
            no_taxid_expansion: args.flag("no_taxid_expansion"),
            no_taxid_expansion_excluded: args.is_excluded("no_taxid_expansion"),
        })
    }
}

/// The frozen set of `DbFilterArgs` options from LOSAT Web's ABI v1 (which keeps its own parser
/// `web_v1_argv` and does not accept `-gilist`, `-negative_gilist`, `-ipglist`, or
/// `-negative_ipglist`), used for v1 `-subject_loc` exclusions.
#[cfg(any(losat_web_abi_v1, test))]
pub const DB_FILTER_OPTIONS: [&str; 7] = [
    "seqidlist",
    "negative_seqidlist",
    "taxids",
    "taxidlist",
    "negative_taxids",
    "negative_taxidlist",
    "no_taxid_expansion",
];

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2426-2431
pub(crate) const NO_TAXONOMY_WARNING: &str =
    "The -taxids command line option requires additional data \
     files. Please see the section 'Taxonomic filtering for BLAST databases' in \
     https://www.ncbi.nlm.nih.gov/books/NBK569839/ for details.\n";

/// NCBI's default name of the taxonomy file (`kDefaultName`, c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp).
pub(crate) const TAXONOMY_FILE: &str = "taxonomy4blast.sqlite3";

/// The reads of a run's list in this process (`DbFilterArgs::resolve`), which a test counts in a
/// child process of its own.
#[cfg(test)]
pub(crate) static LIST_READS: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// Which list option of `DbFilterArgs` wins NCBI's `ExtractAlgorithmOptions` branch chain.
#[derive(Clone, Copy)]
enum SelectedList<'a> {
    Gi {
        value: &'a OsStr,
        negative: bool,
    },
    Seqid {
        value: &'a OsStr,
        negative: bool,
    },
    Taxid {
        value: &'a OsStr,
        is_file: bool,
        negative: bool,
    },
    Pig {
        value: &'a OsStr,
        negative: bool,
    },
}

impl DbFilterArgs {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2478-2511
    /// The first given list option in NCBI's `ExtractAlgorithmOptions` order.
    fn selected(&self) -> Option<SelectedList<'_>> {
        if let Some(value) = &self.gilist {
            Some(SelectedList::Gi {
                value,
                negative: false,
            })
        } else if let Some(value) = &self.negative_gilist {
            Some(SelectedList::Gi {
                value,
                negative: true,
            })
        } else if let Some(value) = &self.seqidlist {
            Some(SelectedList::Seqid {
                value,
                negative: false,
            })
        } else if let Some(value) = &self.negative_seqidlist {
            Some(SelectedList::Seqid {
                value,
                negative: true,
            })
        } else if let Some(value) = &self.taxids {
            Some(SelectedList::Taxid {
                value,
                is_file: false,
                negative: false,
            })
        } else if let Some(value) = &self.taxidlist {
            Some(SelectedList::Taxid {
                value,
                is_file: true,
                negative: false,
            })
        } else if let Some(value) = &self.negative_taxids {
            Some(SelectedList::Taxid {
                value,
                is_file: false,
                negative: true,
            })
        } else if let Some(value) = &self.negative_taxidlist {
            Some(SelectedList::Taxid {
                value,
                is_file: true,
                negative: true,
            })
        } else if let Some(value) = &self.ipglist {
            Some(SelectedList::Pig {
                value,
                negative: false,
            })
        } else {
            self.negative_ipglist
                .as_deref()
                .map(|value| SelectedList::Pig {
                    value,
                    negative: true,
                })
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2478-2511
    /// Whether the command line gives one of the database list options.
    pub fn given(&self) -> bool {
        self.selected().is_some()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2403-2459
    // Without the taxonomy file NCBI reads every id and keeps none: the set is empty and the
    // search runs on the whole database (DI-8 DECISIONS 2 and 11, the Owner's decision of
    // 2026-10-29). A taxid whose descendants loop back to it (taxid 1, whose parent is 1)
    // never ends NCBI's recursive query; LOSAT visits each taxid once and ends with every
    // taxid below it (DECISIONS 10, `TaxonomySqlite::descendants`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:444-498
    /// The `program-options` parameters of the BLAST archive and search strategy for the list
    /// option of the command line: for a GI list with at least one GI, `GiList` or
    /// `NegativeGiList` (`BigIntegerList`) followed by an empty `TaxidList` or
    /// `NegativeTaxidList`; for every other list (including a 0-GI file, seqid, taxid, or IPG
    /// list), `TaxidList` or `NegativeTaxidList` alone. `gis` are the GIs of NCBI's list object
    /// after the database opened (`SeqDb::list_gis`), `taxids` are its taxids
    /// (`SeqDb::list_taxids`).
    pub fn archive_parameters(
        &self,
        gis: &[i64],
        taxids: &[i32],
    ) -> Vec<crate::report::archive::options::Param> {
        use crate::report::archive::fields;
        use crate::report::archive::options::{Param, ParamValue};
        let Some(selected) = self.selected() else {
            return Vec::new();
        };
        let (is_gi, negative) = match selected {
            SelectedList::Gi { negative, .. } => (true, negative),
            SelectedList::Seqid { negative, .. }
            | SelectedList::Taxid { negative, .. }
            | SelectedList::Pig { negative, .. } => (false, negative),
        };
        let mut params = Vec::with_capacity(2);
        if is_gi && !gis.is_empty() {
            params.push(Param::new(
                if negative {
                    fields::NEGATIVE_GI_LIST_INT8
                } else {
                    fields::GI_LIST_INT8
                },
                ParamValue::BigIntegerList(gis.to_vec()),
            ));
        }
        params.push(Param::new(
            if negative {
                fields::NEGATIVE_TAXID_LIST
            } else {
                fields::TAXID_LIST
            },
            ParamValue::IntegerList(taxids.to_vec()),
        ));
        params
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2285
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2493-2504
    /// Whether the list that the run reads is a taxid list while a given argument excludes
    /// `-no_taxid_expansion` (`blastn -window_masker_taxid`): NCBI reads the flag
    /// (`args[kArgNoTaxIdExpansion].AsBoolean()`) for the call that reads the list, so its
    /// argument error ([`DbFilterArgs::resolve`]) comes before any error of the list and before
    /// the run reads the list, its database or its query (the `-logfile` check's
    /// `report::log_inputs::options_stop`).
    pub(crate) fn excluded_flag_read(&self) -> bool {
        self.no_taxid_expansion_excluded
            && matches!(self.selected(), Some(SelectedList::Taxid { .. }))
    }

    /// The list of the command line, read (and a taxid list expanded) as NCBI reads it, with
    /// the warnings NCBI writes while reading written to `warnings` as the application `program`
    /// (its diagnostic prefix) writes them: the posts of a missing taxonomy file and of the
    /// taxonomy file's read error (`RunDiagnostics::post`), and the line of a dropped token of a
    /// seqid list, which NCBI writes to its standard error stream itself, outside its diagnostics
    /// handler (seqdbcommon.cpp:1316-1317; `RunDiagnostics::cerr`: not in the BLAST archive).
    /// `Ok(None)`: no list, or one without an id (NCBI then searches the whole database).
    pub fn resolve(
        &self,
        settings: &ApplicationSettings,
        program: &str,
        warnings: &mut RunDiagnostics<'_>,
    ) -> Result<Option<DbList>> {
        let Some(selected) = self.selected() else {
            return Ok(None);
        };
        if self.excluded_flag_read() {
            return Err(crate::cli::command_line_argument_error(
                crate::ncbi_app::args::excluded_value("no_taxid_expansion").message(),
            ));
        }
        #[cfg(test)]
        LIST_READS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let path = SearchPath::from_environment(settings.blastdb.as_deref());
        let (value, is_file, negative) = match selected {
            SelectedList::Gi { value, negative } => {
                return self.resolve_gi_list(value, negative, &path);
            }
            SelectedList::Seqid { value, negative } => {
                return self.resolve_seqid_list(value, negative, &path, warnings);
            }
            SelectedList::Pig { value, negative } => {
                return self.resolve_pig_list(value, negative, &path);
            }
            SelectedList::Taxid {
                value,
                is_file,
                negative,
            } => (value, is_file, negative),
        };
        let value = os_str_bytes(value);
        let ids: Vec<Vec<u8>> = if is_file {
            let not_accessible = || {
                options_error_bytes(
                    &[b"File is not acessible: ".as_slice(), value.as_ref()].concat(),
                )
            };
            let Some(file) = path.resolve_file(&value) else {
                return Err(not_accessible());
            };
            let bytes = std::fs::read(crate::utils::os_bytes::path_of_bytes(&file))
                .map_err(|_| not_accessible())?;
            stream_lines(&bytes)
        } else {
            value
                .split(|&byte| byte == b',')
                .filter(|token| !token.is_empty())
                .map(<[u8]>::to_vec)
                .collect()
        };
        let source = if self.no_taxid_expansion {
            None
        } else {
            match path
                .resolve_file(TAXONOMY_FILE.as_bytes())
                .map(|file| DbFile::open(&crate::utils::os_bytes::path_of_bytes(&file)))
            {
                Some(Ok(file)) => Some(file),
                _ => {
                    warnings.post(WARNING, NO_TAXONOMY_WARNING.as_bytes())?;
                    None
                }
            }
        };
        let taxonomy = match &source {
            Some(file) => match TaxonomySqlite::open(file) {
                Ok(taxonomy) => Some(taxonomy),
                // Every exception of NCBI's constructor, a read that SQLite fails included
                // (`tax_sqlite::QueryReadFailure`; review 1 of line WQA D18b, L3).
                Err(ReadError::Unreadable(_) | ReadError::Format(_)) => {
                    warnings.post(WARNING, NO_TAXONOMY_WARNING.as_bytes())?;
                    None
                }
            },
            None => None,
        };
        let invalid = || options_error("Invalid taxidlist file ");
        let mut tax_ids = BTreeSet::new();
        for id in &ids {
            if crate::ncbi_str::is_blank(id) {
                continue;
            }
            // `TTaxId` is an `int`: `StringToNumeric<TTaxId>` is `NStr::StringToInt`.
            let taxid = string_to_int(id, ALLOW_LEADING_SPACES | ALLOW_TRAILING_SPACES)
                .map_err(|_| invalid())?;
            if self.no_taxid_expansion {
                tax_ids.insert(taxid);
            } else if let Some(taxonomy) = &taxonomy {
                tax_ids.insert(taxid);
                match taxonomy.descendants(taxid) {
                    Ok(descendants) => tax_ids.extend(descendants),
                    // A view `TaxidInfo`, which NCBI reads and LOSAT does not
                    // (`PD-LOSAT-NCBI-DEFECTS #2346`), refused in the words of `blastdbcmd`.
                    Err(ReadError::Format(reason)) if reason == VIEW_REFUSAL => {
                        return Err(crate::algorithm::common::database::refusal(
                            &format!(
                                "{TAXONOMY_FILE}: the descendants of taxid {taxid} are not \
                                 readable ({reason})"
                            ),
                            &program.to_ascii_uppercase(),
                        ));
                    }
                    // An error of SQLite's step (a read that fails, a damaged file): the
                    // statement's destructor posts it before the per-id `catch`; a failed
                    // prepare (no table `TaxidInfo`) posts nothing (`tax_sqlite::QueryReadFailure`;
                    // review 1 of line WQA D18b, L3; line RL4 probes idxtext and tine1_idxempty).
                    Err(error) => {
                        if let Some(post) =
                            QueryReadFailure::of(&error).and_then(|f| f.finalize_post(program))
                        {
                            warnings.post(ERROR, &post)?;
                        }
                        return Err(invalid());
                    }
                }
            }
        }
        if tax_ids.is_empty() {
            return Ok(None);
        }
        Ok(Some(DbList::Taxids(if negative {
            TaxidList::Negative(tax_ids)
        } else {
            TaxidList::Positive(tax_ids)
        })))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1667-1692
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:254-257,265-276,290-291
    // The file is looked for on the database search path (`SeqDB_ResolveDbPath`). A file
    // that is not there resolves to the empty name, whose memory map throws a
    // `CFileException` (not a database error): the search program reports it as
    // `Error: <what>` with exit status 255 (`BLAST_UNKNOWN_ERROR`), as is `CMemoryFile`'s exception
    // of a file there that does not open. The reader's own errors (an empty file, a damaged binary
    // list) are `BLAST Database error: ...`, exit status 2.
    /// Reads a resolved list file (`SeqDB_ResolveDbPath`) with NCBI's `CFileException` mapping.
    fn read_list_file(value: &OsStr, path: &SearchPath) -> Result<Vec<u8>> {
        let value = os_str_bytes(value);
        seqidlist::read_resolved(&value, path).map_err(|error| match error.ncbi_exception() {
            Some(exception) => anyhow::Error::from(NativeError::exception(exception)),
            None => anyhow::Error::msg(error.to_string()),
        })
    }

    /// `CSeqDBFileGiList(fn, eGiList)` of the `-gilist` / `-negative_gilist` file.
    fn resolve_gi_list(
        &self,
        value: &OsStr,
        negative: bool,
        path: &SearchPath,
    ) -> Result<Option<DbList>> {
        let bytes = Self::read_list_file(value, path)?;
        let gis = id_list::read_gi_list(&bytes).map_err(|text| NativeError {
            exit: 2,
            message: format!("{DATABASE_ERROR} {text}\n").into(),
        })?;
        if gis.is_empty() {
            return Ok(None);
        }
        Ok(Some(DbList::Gis(GiList { negative, gis })))
    }

    /// `CSeqDBFileGiList(fn, ePigList)` of the `-ipglist` / `-negative_ipglist` file.
    fn resolve_pig_list(
        &self,
        value: &OsStr,
        negative: bool,
        path: &SearchPath,
    ) -> Result<Option<DbList>> {
        let bytes = Self::read_list_file(value, path)?;
        let pigs = id_list::read_pig_list(&bytes).map_err(|text| NativeError {
            exit: 2,
            message: format!("{DATABASE_ERROR} {text}\n").into(),
        })?;
        if pigs.is_empty() {
            return Ok(None);
        }
        Ok(Some(DbList::Pigs(PigList { negative, pigs })))
    }

    /// `CSeqDBFileGiList(fn, eSiList)` of the `-seqidlist` / `-negative_seqidlist` file.
    fn resolve_seqid_list(
        &self,
        value: &OsStr,
        negative: bool,
        path: &SearchPath,
        warnings: &mut RunDiagnostics<'_>,
    ) -> Result<Option<DbList>> {
        let bytes = Self::read_list_file(value, path)?;
        let mut cerr = Vec::new();
        let file = seqidlist::read_si_list(&bytes, &mut cerr).map_err(|text| NativeError {
            exit: 2,
            message: format!("{DATABASE_ERROR} {text}\n").into(),
        })?;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1316-1317
        let mut lines = Vec::new();
        seqidlist::cerr_lines(cerr, &mut lines);
        for line in lines {
            warnings.cerr(&line)?;
        }
        if file.ids.is_empty() {
            return Ok(None);
        }
        Ok(Some(DbList::Seqids(SeqidList { negative, file })))
    }
}

// NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:152-172
// NCBI's reader takes the end-of-line style of the file from its first line (LF, CRLF or a
// lone CR, and both when they mix); LOSAT ends a line at each of them. A carriage return that
// NCBI leaves at an end of a line is white space, which `StringToNumeric` allows around the
// number and `IsBlank` skips, so the taxids are the same. The bytes after the last end are a
// last line when there are any.
/// The lines of a taxid list file.
fn stream_lines(bytes: &[u8]) -> Vec<Vec<u8>> {
    let mut lines = Vec::new();
    let mut start = 0;
    let mut at = 0;
    while at < bytes.len() {
        match bytes[at] {
            b'\n' => {
                lines.push(bytes[start..at].to_vec());
                at += 1;
                start = at;
            }
            b'\r' => {
                lines.push(bytes[start..at].to_vec());
                at += if bytes.get(at + 1) == Some(&b'\n') {
                    2
                } else {
                    1
                };
                start = at;
            }
            _ => at += 1,
        }
    }
    if start < bytes.len() {
        lines.push(bytes[start..].to_vec());
    }
    lines
}

#[cfg(test)]
#[path = "db_filter_tests.rs"]
mod tests;
