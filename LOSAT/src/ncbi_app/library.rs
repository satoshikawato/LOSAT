//! The tools that the library API runs through this module. `api::tools` names the tool here and
//! not the tool's module: the references between the crate's top-level modules do not grow
//! (`tests/check_module_edges.py`), and this module names every tool already (`super::TOOLS`).
//! The `App`s and not a column of that table, whose function pointers would keep the runs in
//! every build that reads the table (LOSAT Web's).

pub(crate) use crate::blastdb_aliastool::APP as BLASTDB_ALIASTOOL;
pub(crate) use crate::blastdbcheck::APP as BLASTDBCHECK;
pub(crate) use crate::makeprofiledb::APP as MAKEPROFILEDB;
