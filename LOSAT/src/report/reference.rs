//! NCBI's BLAST publications and the start of the pairwise report that cites them: the table of
//! `CReference` (api/version.cpp), the version line (`CBlastFormatUtil::BlastPrintVersionInfo`),
//! one reference (`CBlastFormatUtil::BlastPrintReference`, blastfmtutil.cpp) and the references of
//! `CBlastFormat::PrintProlog` (blast_format.cpp), in their plain and their `-html` forms.
//!
//! The pairwise prolog of every program (`pairwise::write_prolog`) and the XML reports
//! (`blast_xml::REFERENCE_GAPPED_BLAST`) read the table here.

use std::io::{self, Write};

/// NCBI's BLAST publications (`CReference::EPublication`), in its order; `MaxPublications` is the
/// sentinel, whose text and URL are empty.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/api/version.hpp:69-79
/// (The whole table is ported: PHI-BLAST and DELTA-BLAST, which LOSAT does not run, are read
/// only by the tests of NCBI's unit cases.)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(dead_code)]
pub(crate) enum Publication {
    GappedBlast = 0,
    PhiBlast,
    MegaBlast,
    CompBasedStats,
    CompAdjustedMatrices,
    IndexedMegablast,
    DeltaBlast,
    MaxPublications,
}

/// The number of entries of the tables (one more than `eMaxPublications`).
const TABLE_LEN: usize = Publication::MaxPublications as usize + 1;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/version.cpp:46-83
// (A backslash at a line's end continues the C++ string literal without a newline. The space
// before the newline after `7(1-2):203-14.",` is outside the literal.)
const REFERENCES: [&str; TABLE_LEN] = [
    "Stephen F. Altschul, Thomas L. Madden, Alejandro A. Sch&auml;ffer, Jinghui Zhang, Zheng Zhang, Webb Miller, and David J. Lipman (1997), \"Gapped BLAST and PSI-BLAST: a new generation of protein database search programs\", Nucleic Acids Res. 25:3389-3402.",
    "Zheng Zhang, Alejandro A. Sch&auml;ffer, Webb Miller, Thomas L. Madden, David J. Lipman, Eugene V. Koonin, and Stephen F. Altschul (1998), \"Protein sequence similarity searches using patterns as seeds\", Nucleic Acids Res. 26:3986-3990.",
    "Zheng Zhang, Scott Schwartz, Lukas Wagner, and Webb Miller (2000), \"A greedy algorithm for aligning DNA sequences\", J Comput Biol 2000; 7(1-2):203-14.",
    "Alejandro A. Sch&auml;ffer, L. Aravind, Thomas L. Madden, Sergei Shavirin, John L. Spouge, Yuri I. Wolf, Eugene V. Koonin, and Stephen F. Altschul (2001), \"Improving the accuracy of PSI-BLAST protein database searches with composition-based statistics and other refinements\", Nucleic Acids Res. 29:2994-3005.",
    "Stephen F. Altschul, John C. Wootton, E. Michael Gertz, Richa Agarwala, Aleksandr Morgulis, Alejandro A. Sch&auml;ffer, and Yi-Kuo Yu (2005) \"Protein database searches using compositionally adjusted substitution matrices\", FEBS J. 272:5101-5109.",
    "Aleksandr Morgulis, George Coulouris, Yan Raytselis, Thomas L. Madden, Richa Agarwala, Alejandro A. Sch&auml;ffer (2008), \"Database Indexing for Production MegaBLAST Searches\", Bioinformatics 24:1757-1764.",
    "Grzegorz M. Boratyn, Alejandro A. Schaffer, Richa Agarwala, Stephen F. Altschul, David J. Lipman and Thomas L. Madden (2012) \"Domain enhanced lookup time accelerated BLAST\", Biology Direct 7:12.",
    "",
];

// NCBI reference (598d8ae6): c++/src/algo/blast/api/version.cpp:84-108
const PUBMED_URLS: [&str; TABLE_LEN] = [
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=9254694&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=9705509&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=10890397&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=11452024&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=16218944&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/pubmed/18567917",
    "//www.ncbi.nlm.nih.gov/pubmed/22510480",
    "",
];

/// `GetHTMLFreeString`'s parts of each text (`Publication::html_free_parts`).
const HTML_FREE: [[&str; 3]; TABLE_LEN] = {
    let mut parts = [[""; 3]; TABLE_LEN];
    let mut index = 0;
    while index < TABLE_LEN {
        parts[index] = html_free(REFERENCES[index]);
        index += 1;
    }
    parts
};

/// `text` before its first `&auml;`, `a` and `text` after it; `text`, `""` and `""` without one.
const fn html_free(text: &'static str) -> [&'static str; 3] {
    const ENTITY: &[u8] = b"&auml;";
    let bytes = text.as_bytes();
    let mut at = 0;
    while at + ENTITY.len() <= bytes.len() {
        let mut matched = 0;
        while matched < ENTITY.len() && bytes[at + matched] == ENTITY[matched] {
            matched += 1;
        }
        if matched == ENTITY.len() {
            let (before, rest) = text.split_at(at);
            let (_, after) = rest.split_at(ENTITY.len());
            return [before, "a", after];
        }
        at += 1;
    }
    [text, "", ""]
}

/// Whether `text` holds the byte `byte`.
const fn holds(text: &str, byte: u8) -> bool {
    let bytes = text.as_bytes();
    let mut at = 0;
    while at < bytes.len() {
        if bytes[at] == byte {
            return true;
        }
        at += 1;
    }
    false
}

// No text holds a newline or a backspace (the plain references' `TextFacts`, `write_reference`).
const _: () = {
    let mut index = 0;
    while index < TABLE_LEN {
        assert!(!holds(REFERENCES[index], b'\n') && !holds(REFERENCES[index], 8));
        index += 1;
    }
};

impl Publication {
    /// `CReference::GetString`: the publication's text, with NCBI's HTML entity (`&auml;`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/version.cpp:108-114
    pub(crate) const fn string(self) -> &'static str {
        REFERENCES[self as usize]
    }

    /// `CReference::GetHTMLFreeString`: the text with its first `&auml;` written `a` (no text
    /// has two).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/version.cpp:114-125
    /// (The writer reads the parts, `html_free_parts`.)
    #[cfg(test)]
    pub(crate) fn html_free_string(self) -> String {
        self.html_free_parts().concat()
    }

    /// `GetHTMLFreeString`'s text in three parts: before the first `&auml;`, the `a` that replaces
    /// it, and after it (the text and two empty parts where it has none), found when compiled
    /// (`HTML_FREE`).
    pub(crate) const fn html_free_parts(self) -> [&'static str; 3] {
        HTML_FREE[self as usize]
    }

    /// `CReference::GetPubmedUrl`: the publication's PubMed URL without its scheme.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/version.cpp:125-131
    pub(crate) const fn pubmed_url(self) -> &'static str {
        PUBMED_URLS[self as usize]
    }
}

/// The scheme of NCBI's URLs where `[BLASTFMTUTIL] PROTOCOL` of `./.ncbirc` does not set one
/// (`httpProt`, blastfmtutil.cpp:100; `report::formatter_registry::protocol`).
pub(crate) const DEFAULT_PROTOCOL: &[u8] = b"https:";

/// The line length of NCBI's prolog (`kFormatLineLength`), at which the references are wrapped.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/format/blast_format.hpp:86
const FORMAT_LINE_LENGTH: usize = 68;

/// `CBlastFormatUtil::BlastPrintVersionInfo`: `program` in upper case and `version`
/// (`BlastGetVersion`), in bold under `-html`, and a newline.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:60-73
pub(crate) fn write_version_line<W: crate::report::ostream::ReportWrite + ?Sized>(
    out: &mut W,
    html: bool,
    program: &str,
    version: &str,
) -> io::Result<()> {
    // `BlastGetVersion` of `program`, one insertion, built on the stack where it fits.
    let len = program.len() + 1 + version.len();
    let mut stack = [0u8; 64];
    let mut heap = Vec::new();
    let line: &mut [u8] = if len <= stack.len() {
        &mut stack[..len]
    } else {
        heap.resize(len, 0);
        &mut heap[..]
    };
    let (name, rest) = line.split_at_mut(program.len());
    name.copy_from_slice(program.as_bytes());
    name.make_ascii_uppercase();
    rest[0] = b' ';
    rest[1..].copy_from_slice(version.as_bytes());
    if html {
        crate::cli::insert(out, b"<b>")?;
    }
    crate::cli::insert(out, line)?;
    if html {
        crate::cli::insert(out, b"</b>")?;
    }
    crate::cli::insert(out, b"\n")
}

/// `CBlastFormatUtil::BlastPrintReference`: the reference's label and the publication's text,
/// wrapped as one FlatFile string at 68 columns (`x_WrapOutputLine` without `html`), and a blank
/// line. Under `html` the label is a bold link to the publication's PubMed URL with the scheme
/// `protocol` (`[BLASTFMTUTIL] PROTOCOL`, `DEFAULT_PROTOCOL`) and ends the first part of the
/// string with a newline, before the text with its entity; the wrap counts the tags, so it can
/// break the URL. Otherwise the label and `: ` lead the text without its entity.
/// `is_psiblast` names the composition-based statistics reference psiblast's (`starting in round
/// 2`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:75-121
/// (The read of `./.ncbirc` is the caller's: `protocol`.)
pub(crate) fn write_reference<W: crate::report::ostream::ReportWrite + ?Sized>(
    out: &mut W,
    html: bool,
    protocol: &[u8],
    publication: Publication,
    is_psiblast: bool,
) -> io::Result<()> {
    // `reference`: "Reference" and these.
    let (label, round_2) = match publication {
        Publication::CompAdjustedMatrices => (" for compositional score matrix adjustment", ""),
        Publication::CompBasedStats if is_psiblast => {
            (" for composition-based statistics", " starting in round 2")
        }
        Publication::CompBasedStats => (" for composition-based statistics", ""),
        Publication::IndexedMegablast => (" for database indexing", ""),
        Publication::DeltaBlast => (" for DELTA-BLAST", ""),
        _ => ("", ""),
    };
    let pieces: [&[u8]; 9] = if html {
        [
            b"<b><a href=\"",
            protocol,
            publication.pubmed_url().as_bytes(),
            b"\">",
            b"Reference",
            label.as_bytes(),
            round_2.as_bytes(),
            b"</a>:</b>\n",
            publication.string().as_bytes(),
        ]
    } else {
        let [before, a, after] = publication.html_free_parts();
        [
            b"Reference",
            label.as_bytes(),
            round_2.as_bytes(),
            b": ",
            before.as_bytes(),
            a.as_bytes(),
            after.as_bytes(),
            b"",
            b"",
        ]
    };
    // The string, built on the stack where it fits.
    let len = pieces.iter().map(|piece| piece.len()).sum();
    let mut stack = [0u8; 512];
    let mut heap = Vec::new();
    let text: &mut [u8] = if len <= stack.len() {
        &mut stack[..len]
    } else {
        heap.resize(len, 0);
        &mut heap[..]
    };
    let mut at = 0;
    for piece in pieces {
        text[at..at + piece.len()].copy_from_slice(piece);
        at += piece.len();
    }
    // The plain string is the labels and the table's text, which hold no newline and no
    // backspace (checked when compiled, above `impl Publication`); the `-html` one holds `protocol`.
    let facts = if html {
        super::pairwise::TextFacts::of(text)
    } else {
        super::pairwise::TextFacts {
            newlines: false,
            backspaces: false,
        }
    };
    super::pairwise::write_flatfile_wrapped_with(out, text, FORMAT_LINE_LENGTH, facts)?;
    crate::cli::insert(out, b"\n")
}

/// The references of `CBlastFormat::PrintProlog` after the version line and its two newlines, and
/// the two newlines before the database report: the megablast reference for a megablast search
/// (`megablast`), else the Gapped BLAST reference; after a newline, the database indexing
/// reference of a megablast search with a MegaBLAST database index (`indexed_megablast`,
/// `m_IndexedMegablast`); then psiblast's compositionally adjusted
/// matrices, and the composition-based statistics of psiblast (`starting in round 2`) and blastp,
/// each after a newline; deltablast's (DELTA-BLAST) first, then its compositionally adjusted
/// matrices. `program` is NCBI's `m_Program` (`blastp`, `psiblast`, `rpsblast`,
/// `blastn`, ...; compared without case, so the callers may pass the version line's name).
/// `html`: the `-html` form, each reference with the scheme of its own read of `./.ncbirc`
/// (`formatter_registry::FormatterNcbirc::protocol`), whose posts go to the run's diagnostics
/// (the second item) after the report written so far where they flush it, as NCBI's `cerr` does
/// (`query_warnings::write_html_post`); a file whose read throws ends the references before the
/// first one; `None`: the plain form.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:395-437
/// (The `NcbiEndl` pair is `pairwise::write_prolog`'s, with its flushes. deltablast writes its
/// own reference first and psiblast's compositionally adjusted matrices, and none for the
/// composition-based statistics; the lines of the domain database of `-show_domain_hits` come
/// after, with the database's, `pairwise::write_blast_database_header`.)
pub(crate) fn write_prolog_references<W: crate::report::ostream::ReportWrite + ?Sized>(
    out: &mut W,
    mut html: Option<(&super::formatter_registry::FormatterNcbirc, &mut dyn Write)>,
    program: &str,
    megablast: bool,
    indexed_megablast: bool,
) -> io::Result<()> {
    let psiblast = program.eq_ignore_ascii_case("psiblast");
    let deltablast = program.eq_ignore_ascii_case("deltablast");
    let primary = if megablast {
        Publication::MegaBlast
    } else {
        Publication::GappedBlast
    };
    let mut write = |out: &mut W, publication: Publication, is_psiblast: bool| -> io::Result<()> {
        match html.as_mut() {
            Some((ncbirc, diagnostics)) => {
                super::query_warnings::write_html_post(
                    &mut *out,
                    &mut **diagnostics,
                    ncbirc.posts(),
                )?;
                write_reference(out, true, ncbirc.protocol()?, publication, is_psiblast)
            }
            None => write_reference(out, false, DEFAULT_PROTOCOL, publication, is_psiblast),
        }
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:396-400
    // deltablast's own reference and a line feed first.
    if deltablast {
        write(&mut *out, Publication::DeltaBlast, false)?;
        crate::cli::insert(out, b"\n")?;
    }
    write(&mut *out, primary, false)?;
    if megablast && indexed_megablast {
        crate::cli::insert(out, b"\n")?;
        write(&mut *out, Publication::IndexedMegablast, false)?;
    }
    if psiblast || deltablast {
        crate::cli::insert(out, b"\n")?;
        write(&mut *out, Publication::CompAdjustedMatrices, false)?;
    }
    if psiblast || program.eq_ignore_ascii_case("blastp") {
        crate::cli::insert(out, b"\n")?;
        write(&mut *out, Publication::CompBasedStats, psiblast)?;
    }
    crate::cli::insert(out, b"\n\n")
}

#[cfg(test)]
#[path = "reference_tests.rs"]
mod tests;
