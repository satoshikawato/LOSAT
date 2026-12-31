//! The names of the database that a search opens, without a search (`api::resolve_database`): the
//! search's own opening ([`open_restricted`]) and formatter ([`FormatterReads`]), and no other
//! reader of the database.

use std::io::Write;

use super::database::{
    open_names_at_formatter, open_restricted, open_search_database_naming, FormatterReads,
    SearchOpening,
};
use crate::blastinput::db_filter::DbFilterArgs;
use crate::blastinput::db_mask::DbMaskOption;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::report::archive::RunDiagnostics;
use crate::seqdb::{SearchProfiles, SeqDb, SeqType, VolumePaths};
use crate::writedb::metadata::db_files_metadata;

/// The options of a search that its opening of `-db` reads, as its program's search takes them.
pub(crate) struct DatabaseOptions {
    /// The `-db` value as NCBI keeps it.
    pub(crate) name: Option<Vec<u8>>,
    pub(crate) seqtype: SeqType,
    pub(crate) filter: DbFilterArgs,
    pub(crate) mask: Option<DbMaskOption>,
    /// The program that LOSAT's refusals name.
    pub(crate) program: &'static str,
    /// The running application, the prefix of the warnings.
    pub(crate) app: &'static str,
}

/// What an opened database is made of (`api::ResolvedDatabase`, whose fields say what each value
/// is and which of them `blastdbcmd` prints).
pub(crate) struct DatabaseNames {
    pub(crate) search_path: Vec<u8>,
    pub(crate) name: Vec<u8>,
    pub(crate) protein: bool,
    pub(crate) volumes: Vec<Vec<u8>>,
    pub(crate) alias_files: Vec<Vec<u8>>,
    pub(crate) files: Vec<Vec<u8>>,
}

impl DatabaseOptions {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:173-220
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153
    /// Opens the database by the search's own functions, in the search's order: the list, the
    /// opening with its list and mask, then what NCBI's formatter opens and reads of it. Its names
    /// go to `names` before the formatter's reads.
    pub(crate) fn open(
        &self,
        settings: &ApplicationSettings,
        names: &mut Option<DatabaseNames>,
        diagnostics: &mut dyn Write,
    ) -> anyhow::Result<()> {
        let name = self
            .name
            .as_deref()
            .ok_or_else(crate::blastinput::app::missing_subject_error)?;
        let (program, app, mask) = (self.program, self.app, self.mask.as_ref());
        let mut posts = RunDiagnostics::new(&mut *diagnostics, None);
        let list = self.filter.resolve(settings, app, &mut posts)?;
        let mut paths = VolumePaths::default();
        let opened = open_search_database_naming(name, self.seqtype, settings, Some(&mut paths));
        let opening = SearchOpening {
            name,
            seqtype: self.seqtype,
            settings,
            list: list.as_ref(),
            mask,
            // It decides only the room made for the files that a search opens later, and no search
            // follows: `None` for every program.
            profiles: SearchProfiles::None,
            program,
            app,
        };
        let db = open_restricted(&opening, Some(opened), &mut posts)?;
        *names = Some(DatabaseNames::of(&db, name, paths));
        open_names_at_formatter(&db, name, mask, program, app, None, None, diagnostics)?;
        FormatterReads::of(settings).read(&db, program)
    }
}

impl DatabaseNames {
    /// The names of the database `db`, opened as `name`, whose opening found `paths`.
    fn of(db: &SeqDb, name: &[u8], paths: VolumePaths) -> Self {
        let VolumePaths {
            volumes,
            alias_files,
        } = paths;
        let protein = db.seqtype() == SeqType::Protein;
        let lmdbs = db.lmdb_file_names();
        let (_, _, files) = db_files_metadata(&volumes, &alias_files, &lmdbs, protein, b"");
        Self {
            search_path: db
                .search_path()
                .map(|path| path.as_bytes().to_vec())
                .unwrap_or_default(),
            name: name.to_vec(),
            protein,
            volumes,
            alias_files,
            files,
        }
    }
}
