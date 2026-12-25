//! The search programs of the library API.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:47-49
//! Each NCBI application names its program once, in lower case; the API takes the same names.
#![warn(missing_docs, unused)]

use std::fmt;

use super::error::Error;

/// A search program of the library API. `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`,
/// `windowmasker`, `convert2blastmask`, `makembindex` and `blast_formatter` are not searches: they
/// have functions of their own (`run_makeblastdb`, `run_blastdbcmd`, `run_dustmasker`,
/// `run_segmasker`, `run_windowmasker`, `run_convert2blastmask`, `run_makembindex`,
/// `run_blast_formatter`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Program {
    /// Nucleotide query against nucleotide subjects (`megablast`, `dc-megablast`, `blastn`,
    /// `blastn-short`).
    Blastn,
    /// Protein query against protein subjects.
    Blastp,
    /// Translated nucleotide query against protein subjects.
    Blastx,
    /// Protein query against translated nucleotide subjects.
    Tblastn,
    /// Translated nucleotide query against translated nucleotide subjects.
    Tblastx,
    /// Protein query against protein subjects: psiblast's rounds (`-num_iterations`), round 1
    /// the search of each query with blastp's engine before any PSSM exists, each later round
    /// the search of the PSSM made from the round before.
    Psiblast,
    /// Protein query against a reverse position-specific profile database.
    #[cfg(feature = "experimental-session")]
    Rpsblast,
    /// Translated nucleotide query against a reverse position-specific profile database.
    #[cfg(feature = "experimental-session")]
    Rpstblastn,
    /// Protein query against a protein database, using the domain database in `-rpsdb`.
    #[cfg(feature = "experimental-session")]
    Deltablast,
}

impl Program {
    /// Stable programs, in the order of the command line's help.
    pub const ALL: [Program; 6] = [
        Program::Blastx,
        Program::Blastn,
        Program::Blastp,
        Program::Tblastx,
        Program::Tblastn,
        Program::Psiblast,
    ];

    /// Programs available for experimental database sessions, including profile searches.
    #[cfg(feature = "experimental-session")]
    pub const SESSION: [Program; 9] = [
        Program::Blastx,
        Program::Blastn,
        Program::Blastp,
        Program::Tblastx,
        Program::Tblastn,
        Program::Psiblast,
        Program::Rpsblast,
        Program::Rpstblastn,
        Program::Deltablast,
    ];

    /// The command-line name of the program (`blastn`, ...): the first argv word of the
    /// command line and of LOSAT Web ABI v2.
    pub fn name(self) -> &'static str {
        match self {
            Program::Blastn => "blastn",
            Program::Blastp => "blastp",
            Program::Blastx => "blastx",
            Program::Tblastn => "tblastn",
            Program::Tblastx => "tblastx",
            Program::Psiblast => "psiblast",
            #[cfg(feature = "experimental-session")]
            Program::Rpsblast => "rpsblast",
            #[cfg(feature = "experimental-session")]
            Program::Rpstblastn => "rpstblastn",
            #[cfg(feature = "experimental-session")]
            Program::Deltablast => "deltablast",
        }
    }

    /// The program of a command-line name. A program that the command line runs and the API
    /// does not search with (`makeblastdb`, `makedb`, `blastdbcmd`, `dustmasker`, `segmasker`,
    /// `windowmasker`, `convert2blastmask`, `makembindex`, `blast_formatter`) is named in the error.
    pub fn parse(name: &str) -> Result<Self, Error> {
        match name {
            "blastn" => Ok(Program::Blastn),
            "blastp" => Ok(Program::Blastp),
            "blastx" => Ok(Program::Blastx),
            "tblastn" => Ok(Program::Tblastn),
            "tblastx" => Ok(Program::Tblastx),
            "psiblast" => Ok(Program::Psiblast),
            #[cfg(feature = "experimental-session")]
            "rpsblast" => Ok(Program::Rpsblast),
            #[cfg(feature = "experimental-session")]
            "rpstblastn" => Ok(Program::Rpstblastn),
            #[cfg(feature = "experimental-session")]
            "deltablast" => Ok(Program::Deltablast),
            "makeblastdb" | "makedb" => Err(Error::Argv(
                format!("{name} is not a search program: run_makeblastdb runs it").into(),
            )),
            "blastdbcmd" => Err(Error::Argv(
                "blastdbcmd is not a search program: run_blastdbcmd runs it".into(),
            )),
            "dustmasker" => Err(Error::Argv(
                "dustmasker is not a search program: run_dustmasker runs it".into(),
            )),
            "segmasker" => Err(Error::Argv(
                "segmasker is not a search program: run_segmasker runs it".into(),
            )),
            "windowmasker" => Err(Error::Argv(
                "windowmasker is not a search program: run_windowmasker runs it".into(),
            )),
            "convert2blastmask" => Err(Error::Argv(
                "convert2blastmask is not a search program: run_convert2blastmask runs it".into(),
            )),
            "makembindex" => Err(Error::Argv(
                "makembindex is not a search program: run_makembindex runs it".into(),
            )),
            "blast_formatter" => Err(Error::Argv(
                "blast_formatter is not a search program: run_blast_formatter runs it".into(),
            )),
            #[cfg(not(feature = "experimental-session"))]
            "rpsblast" => Err(Error::Argv(
                "rpsblast is not available through the library API".into(),
            )),
            #[cfg(not(feature = "experimental-session"))]
            "rpstblastn" => Err(Error::Argv(
                "rpstblastn is not available through the library API".into(),
            )),
            #[cfg(not(feature = "experimental-session"))]
            "deltablast" => Err(Error::Argv(
                "deltablast is not available through the library API".into(),
            )),
            other => Err(Error::Argv(format!("unknown program '{other}'").into())),
        }
    }

    /// The engine's program, for what depends on the program in the reading of `-outfmt`.
    pub(crate) fn engine(self) -> crate::blastinput::app::Program {
        use crate::blastinput::app::Program as Engine;
        match self {
            Program::Blastn => Engine::Blastn,
            // psiblast's rounds run on blastp's engine (`algorithm::psiblast`).
            Program::Blastp | Program::Psiblast => Engine::Blastp,
            #[cfg(feature = "experimental-session")]
            Program::Rpsblast | Program::Deltablast => Engine::Blastp,
            #[cfg(feature = "experimental-session")]
            Program::Rpstblastn => Engine::Blastx,
            Program::Blastx => Engine::Blastx,
            Program::Tblastn => Engine::Tblastn,
            Program::Tblastx => Engine::Tblastx,
        }
    }

    /// The upper-case name that the engine's messages and readers use (`BLASTN`, ...).
    pub(crate) fn reader_name(self) -> &'static str {
        match self {
            Program::Psiblast => "PSIBLAST",
            #[cfg(feature = "experimental-session")]
            Program::Rpsblast => "RPSBLAST",
            #[cfg(feature = "experimental-session")]
            Program::Rpstblastn => "RPSTBLASTN",
            #[cfg(feature = "experimental-session")]
            Program::Deltablast => "DELTABLAST",
            program => program.engine().name(),
        }
    }
}

impl fmt::Display for Program {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

impl std::str::FromStr for Program {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self, Error> {
        Program::parse(name)
    }
}

#[cfg(test)]
#[path = "program_tests.rs"]
mod tests;
