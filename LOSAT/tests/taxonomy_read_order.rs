//! Where the reports that read their subjects one by one write the taxonomy database's texts
//! (line DBID taxrow; review 3 H2 of line DBID pssmread). Where `PRE_FETCH_SEQS_LIMIT` turns a
//! batch's prefetch off, NCBI's formatter loads each subject when it formats it: at a tabular row
//! that reads it, at its description line (or, for one the table does not show, at its
//! alignment's heading), at its BLAST XML `Hit` and, in the organism report (outfmt 18), at each
//! Seq-align that the report does not skip, before the lookups of its taxids (after the `Query=`
//! block, before `Organism Report`). The first load of a blob looks its taxids up, and NCBI's
//! diagnostics go to `cerr`, which flushes `cout` first: the texts land between the report's
//! lines where both streams go to one file (a terminal, `2>&1`). Each case's expectation is
//! NCBI 2.17.0's merged stream of the same run (`tests/fixtures/taxonomy_read_order/<case>.txt`):
//! `ids/txr_p` and `ids/txr_n` (`make_ids.py --taxrow-only`) hold a decoy without hits (so a
//! subject's rank among the reported ones is not its ordinal id), A (taxid 9606, the best hit) and
//! B (taxid 99990, whose lookup in `tests/seqdb/taxdb/offset_last_past_end` writes the offset
//! error), so the text comes between A's and B's lines, in the default tables (outfmt 6 and 7
//! without fields) too; `txr_q2.*` end with a query without hits; in `ids/prd_txself` B (taxid 0,
//! the best hit) comes before A (99990), and the plural name of B's row opens the damaged
//! `tests/seqdb/taxdb/bad_magic` first. The pairwise report reads its subjects in the order of
//! `-sorthits` (line DBID taxrow2; NCBI sorts the Seq-aligns before the description table and the
//! alignments, blast_format.cpp:1523-1530): in `ids/txr_s` and `ids/txr_sn` F (taxid 99990, a
//! fragment of the query with every letter identical) comes before A with `-sorthits 3`, so the
//! damaged `bad_magic`'s open, which the first read writes, comes before F's description line.
//! The XML2 and JSON documents of outfmt 16 and 15 (`*.j15`, `*.j16`; line DBID json) load every
//! subject of a query's report before they write any of it, after the document's start
//! (`PrintProlog`, before the search) and outfmt 15's separator `,` (blast_format.cpp:2337-2342):
//! the texts of a query's `Hit`s come between the separator and the report, with two queries
//! with hits (`txr_q3.faa`, `txr_q2.fna`).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-838
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:997

use crate::support::reports::short_btd::{expected_short_btd, short_btd_warnings, SHORT_BTD};
use crate::support::reports::{in_losat_words, merged_in_file};
use crate::support::rps::{inflate_database, inflated};
use crate::support::temp::empty_home;
use crate::support::{crate_dir, fixture, losat, scratch, test_file, unique_dir};

/// The cases: name, taxonomy database (under `tests/seqdb/taxdb`), program, database and query
/// (under `tests/db_search/ids`), options and `-outfmt`.
const CASES: &[(&str, &str, &str, &str, &str, &[&str], &str)] = &[
    (
        "blastp.f7",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q.faa",
        &[],
        "7 qseqid sseqid evalue",
    ),
    (
        "blastp.f0",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q.faa",
        &[],
        "0",
    ),
    (
        "blastp.f5",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q.faa",
        &[],
        "5",
    ),
    (
        "blastp.f0d1",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q.faa",
        &["-num_descriptions", "1"],
        "0",
    ),
    (
        "blastp.sci",
        "bad_magic",
        "blastp",
        "prd_txself",
        "prd_q.faa",
        &[],
        "7 qseqid sseqid sscinames",
    ),
    (
        "psiblast.f7",
        "offset_last_past_end",
        "psiblast",
        "txr_p",
        "txr_q.faa",
        &["-num_iterations", "1"],
        "7 qseqid sseqid evalue",
    ),
    (
        "psiblast.f0",
        "offset_last_past_end",
        "psiblast",
        "txr_p",
        "txr_q.faa",
        &["-num_iterations", "1"],
        "0",
    ),
    (
        "blastx.f7",
        "offset_last_past_end",
        "blastx",
        "txr_p",
        "txr_q.fna",
        &[],
        "7 qseqid sseqid evalue",
    ),
    (
        "blastx.f0",
        "offset_last_past_end",
        "blastx",
        "txr_p",
        "txr_q.fna",
        &[],
        "0",
    ),
    (
        "blastx.f5",
        "offset_last_past_end",
        "blastx",
        "txr_p",
        "txr_q.fna",
        &[],
        "5",
    ),
    (
        "tblastn.f7",
        "offset_last_past_end",
        "tblastn",
        "txr_n",
        "txr_q.faa",
        &[],
        "7 qseqid sseqid evalue",
    ),
    (
        "tblastn.f0",
        "offset_last_past_end",
        "tblastn",
        "txr_n",
        "txr_q.faa",
        &[],
        "0",
    ),
    (
        "tblastn.f5",
        "offset_last_past_end",
        "tblastn",
        "txr_n",
        "txr_q.faa",
        &[],
        "5",
    ),
    (
        "blastn.f7",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q.fna",
        &["-task", "blastn"],
        "7 qseqid sseqid evalue",
    ),
    (
        "blastn.f0",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q.fna",
        &["-task", "blastn"],
        "0",
    ),
    (
        "blastn.f5",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q.fna",
        &["-task", "blastn"],
        "5",
    ),
    (
        "tblastx.f7",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q.fna",
        &[],
        "7 qseqid sseqid evalue",
    ),
    (
        "tblastx.f0",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q.fna",
        &[],
        "0",
    ),
    (
        "tblastx.f5",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q.fna",
        &[],
        "5",
    ),
    (
        "blastp.f6",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q.faa",
        &[],
        "6",
    ),
    (
        "blastp.f7d",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q.faa",
        &[],
        "7",
    ),
    (
        "blastp.lnh",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q2.faa",
        &[],
        "0",
    ),
    (
        "psiblast.f6",
        "offset_last_past_end",
        "psiblast",
        "txr_p",
        "txr_q.faa",
        &["-num_iterations", "1"],
        "6",
    ),
    (
        "psiblast.f7d",
        "offset_last_past_end",
        "psiblast",
        "txr_p",
        "txr_q.faa",
        &["-num_iterations", "1"],
        "7",
    ),
    (
        "blastx.f6",
        "offset_last_past_end",
        "blastx",
        "txr_p",
        "txr_q.fna",
        &[],
        "6",
    ),
    (
        "blastx.f7d",
        "offset_last_past_end",
        "blastx",
        "txr_p",
        "txr_q.fna",
        &[],
        "7",
    ),
    (
        "tblastn.f6",
        "offset_last_past_end",
        "tblastn",
        "txr_n",
        "txr_q.faa",
        &[],
        "6",
    ),
    (
        "tblastn.f7d",
        "offset_last_past_end",
        "tblastn",
        "txr_n",
        "txr_q.faa",
        &[],
        "7",
    ),
    (
        "blastn.f6",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q.fna",
        &["-task", "blastn"],
        "6",
    ),
    (
        "blastn.f7d",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q.fna",
        &["-task", "blastn"],
        "7",
    ),
    (
        "blastn.sci",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q.fna",
        &["-task", "blastn"],
        "6 qseqid sscinames",
    ),
    (
        "tblastx.f6",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q.fna",
        &[],
        "6",
    ),
    (
        "tblastx.f7d",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q.fna",
        &[],
        "7",
    ),
    (
        "tblastx.lnh",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q2.fna",
        &["-evalue", "1e-50"],
        "7 qseqid sseqid evalue",
    ),
    // The organism report (outfmt 18) reads the subject of each Seq-align it does not skip after
    // the query's `Query=` block, then looks up the taxids of its definition lines (review 2 of
    // line RG T2, D1; NCBI's runs of `T/t2/review2/probe7.sh`).
    (
        "blastp.f18",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q.faa",
        &[],
        "18",
    ),
    (
        "blastp.f18q2",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q2.faa",
        &[],
        "18",
    ),
    (
        "blastp.f18sci",
        "bad_magic",
        "blastp",
        "prd_txself",
        "prd_q.faa",
        &[],
        "18",
    ),
    (
        "blastx.f18",
        "offset_last_past_end",
        "blastx",
        "txr_p",
        "txr_q.fna",
        &[],
        "18",
    ),
    (
        "tblastn.f18",
        "offset_last_past_end",
        "tblastn",
        "txr_n",
        "txr_q.faa",
        &[],
        "18",
    ),
    (
        "blastn.f18",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q.fna",
        &["-task", "blastn"],
        "18",
    ),
    (
        "tblastx.f18",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q.fna",
        &[],
        "18",
    ),
    (
        "tblastx.f18q2",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q2.fna",
        &["-evalue", "1e-50"],
        "18",
    ),
    (
        "blastp.s3",
        "bad_magic",
        "blastp",
        "txr_s",
        "txr_q.faa",
        &["-sorthits", "3"],
        "0",
    ),
    (
        "blastx.s3",
        "bad_magic",
        "blastx",
        "txr_s",
        "txr_q.fna",
        &["-sorthits", "3"],
        "0",
    ),
    (
        "tblastn.s3",
        "bad_magic",
        "tblastn",
        "txr_sn",
        "txr_q.faa",
        &["-sorthits", "3"],
        "0",
    ),
    (
        "tblastx.s3",
        "bad_magic",
        "tblastx",
        "txr_sn",
        "txr_q.fna",
        &["-sorthits", "3"],
        "0",
    ),
    (
        "blastn.s3",
        "bad_magic",
        "blastn",
        "txr_sn",
        "txr_q.fna",
        &["-task", "blastn", "-sorthits", "3"],
        "0",
    ),
    (
        "megablast.s3",
        "bad_magic",
        "blastn",
        "txr_sn",
        "txr_q.fna",
        &["-task", "megablast", "-sorthits", "3"],
        "0",
    ),
    (
        "blastp.j15",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q3.faa",
        &[],
        "15",
    ),
    (
        "blastp.j16",
        "offset_last_past_end",
        "blastp",
        "txr_p",
        "txr_q3.faa",
        &[],
        "16",
    ),
    (
        "blastp.j16b",
        "bad_magic",
        "blastp",
        "txr_p",
        "txr_q3.faa",
        &[],
        "16",
    ),
    (
        "blastx.j15",
        "offset_last_past_end",
        "blastx",
        "txr_p",
        "txr_q2.fna",
        &[],
        "15",
    ),
    (
        "tblastn.j15",
        "offset_last_past_end",
        "tblastn",
        "txr_n",
        "txr_q3.faa",
        &[],
        "15",
    ),
    (
        "tblastx.j15",
        "offset_last_past_end",
        "tblastx",
        "txr_n",
        "txr_q2.fna",
        &["-evalue", "1e-50", "-max_hsps", "1"],
        "15",
    ),
    (
        "blastn.j15",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q2.fna",
        &["-task", "blastn"],
        "15",
    ),
    (
        "megablast.j16",
        "offset_last_past_end",
        "blastn",
        "txr_n",
        "txr_q2.fna",
        &["-task", "megablast"],
        "16",
    ),
    // Two copies of one record in two databases (`cp`): NCBI loads the first database's alone, at
    // the hit's first read, and writes its texts there. The copies are of taxid 9606; in `u` only
    // the first database's has a taxid, and in `n` only the second's, which nothing loads. The
    // second copy comes first in the hit list.
    (
        "tblastx.cp5",
        "bad_magic",
        "tblastx",
        "txr_n ids/txr_sn",
        "txr_q.fna",
        &["-max_hsps", "1"],
        "5",
    ),
    (
        "tblastx.cp5n",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "5",
    ),
    (
        "tblastx.cp0",
        "bad_magic",
        "tblastx",
        "txr_n ids/txr_sn",
        "txr_q.fna",
        &["-num_alignments", "0"],
        "0",
    ),
    (
        "tblastn.cp5",
        "bad_magic",
        "tblastn",
        "txr_n ids/txr_sn",
        "txr_q.faa",
        &[],
        "5",
    ),
    (
        "tblastn.cp5n",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "5",
    ),
    (
        "tblastn.cp0",
        "bad_magic",
        "tblastn",
        "txr_n ids/txr_sn",
        "txr_q.faa",
        &["-num_alignments", "0"],
        "0",
    ),
    (
        "tblastn.cp0a",
        "bad_magic",
        "tblastn",
        "txr_n ids/txr_sn",
        "txr_q.faa",
        &["-num_descriptions", "0"],
        "0",
    ),
    (
        "blastn.cp5n",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "5",
    ),
    (
        "blastn.cp5",
        "bad_magic",
        "blastn",
        "txr_n ids/txr_sn",
        "txr_q.fna",
        &["-task", "blastn"],
        "5",
    ),
    (
        "blastn.cp0",
        "bad_magic",
        "blastn",
        "txr_n ids/txr_sn",
        "txr_q.fna",
        &["-task", "blastn", "-num_alignments", "0"],
        "0",
    ),
    (
        "blastn.cp0a",
        "bad_magic",
        "blastn",
        "txr_n ids/txr_sn",
        "txr_q.fna",
        &["-task", "blastn", "-num_descriptions", "0"],
        "0",
    ),
    // A table without a field of the taxonomy entry reads the copies once too, at the first of
    // their rows (the second copy's).
    (
        "tblastx.cp6n",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "6",
    ),
    (
        "tblastx.cp20n",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "20 qseqid sseqid",
    ),
    (
        "tblastn.cp6n",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "6",
    ),
    (
        "tblastn.cp20n",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "20 qseqid sseqid",
    ),
    (
        "blastn.cp6n",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "6",
    ),
    (
        "blastn.cp20n",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "20 qseqid sseqid",
    ),
    (
        "blastx.cp5",
        "bad_magic",
        "blastx",
        "txr_p ids/txr_s",
        "txr_q.fna",
        &[],
        "5",
    ),
    (
        "blastx.cp5u",
        "bad_magic",
        "blastx",
        "pdup_tu",
        "ndup_q.fna",
        &[],
        "5",
    ),
    (
        "blastx.cp5n",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "5",
    ),
    (
        "blastx.cp0",
        "bad_magic",
        "blastx",
        "txr_p ids/txr_s",
        "txr_q.fna",
        &["-num_alignments", "0"],
        "0",
    ),
    (
        "blastx.cp0a",
        "bad_magic",
        "blastx",
        "pdup_tu",
        "ndup_q.fna",
        &["-num_descriptions", "0"],
        "0",
    ),
    (
        "blastx.cp6u",
        "bad_magic",
        "blastx",
        "pdup_tu",
        "ndup_q.fna",
        &[],
        "6",
    ),
    (
        "blastx.cp6n",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "6",
    ),
    (
        "blastx.cp7u",
        "bad_magic",
        "blastx",
        "pdup_tu",
        "ndup_q.fna",
        &[],
        "7 sseqid stitle",
    ),
    (
        "blastx.cp10u",
        "bad_magic",
        "blastx",
        "pdup_tu",
        "ndup_q.fna",
        &[],
        "10 nident",
    ),
];

/// Cases with the prefetch on, in the form of [`CASES`]: of the two copies of one record that one
/// hit joins only the second has a taxid, which NCBI, whose prefetch loads the first alone, never
/// looks up. The damaged `bad_magic` writes no text (outfmt 0, 5 and 16); the organism report opens
/// it itself at the hit, after the `Query=` block.
const PREFETCHED: &[(&str, &str, &str, &str, &str, &[&str], &str)] = &[
    (
        "tblastx.pf0",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "0",
    ),
    (
        "tblastx.pf5",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "5",
    ),
    (
        "tblastx.pf16",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "16",
    ),
    (
        "tblastx.pf18",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "18",
    ),
    (
        "tblastn.pf0",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "0",
    ),
    (
        "tblastn.pf5",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "5",
    ),
    (
        "tblastn.pf16",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "16",
    ),
    (
        "tblastn.pf18",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "18",
    ),
    (
        "blastn.pf0",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "0",
    ),
    (
        "blastn.pf5",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "5",
    ),
    (
        "blastn.pf16",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "16",
    ),
    (
        "blastn.pf18",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "18",
    ),
    // The tables that show nothing of a copy's taxonomy entry.
    (
        "tblastx.pf6",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "6",
    ),
    (
        "tblastx.pf20",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "20 sseqid stitle",
    ),
    (
        "tblastn.pf6",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "6",
    ),
    (
        "tblastn.pf20",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "20 sseqid stitle",
    ),
    (
        "blastn.pf6",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "6",
    ),
    (
        "blastn.pf20",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "20 sseqid stitle",
    ),
    (
        "blastx.pf0",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "0",
    ),
    (
        "blastx.pf5",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "5",
    ),
    (
        "blastx.pf16",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "16",
    ),
    (
        "blastx.pf18",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "18",
    ),
    (
        "blastx.pf6",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "6",
    ),
    (
        "blastx.pf7",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "7",
    ),
    (
        "blastx.pf10",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "10 qseqid evalue",
    ),
];

/// Cases of the Seq-annots in the form of [`PREFETCHED`]: the prefetch reads for them where
/// `PRE_FETCH_SEQS_LIMIT` is 2147483647.
const SEQ_ANNOTS: &[(&str, &str, &str, &str, &str, &[&str], &str)] = &[
    (
        "tblastx.pf8",
        "bad_magic",
        "tblastx",
        "ndup_at",
        "ndup_q.fna",
        &["-max_hsps", "1"],
        "8",
    ),
    (
        "tblastn.pf8",
        "bad_magic",
        "tblastn",
        "ndup_at",
        "pdup_q.faa",
        &[],
        "8",
    ),
    (
        "blastn.pf8",
        "bad_magic",
        "blastn",
        "ndup_at",
        "ndup_q.fna",
        &[],
        "8",
    ),
    (
        "blastx.pf8",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "8",
    ),
    (
        "blastx.pf12",
        "bad_magic",
        "blastx",
        "pdupe_at",
        "ndup_q.fna",
        &[],
        "12",
    ),
];

/// Runs a case at `threads` threads, with `PRE_FETCH_SEQS_LIMIT` set to `limit`, with standard
/// output and standard error into one file (in a fresh directory of the target's temporary space)
/// and returns that file's bytes.
fn merged(
    case: &(&str, &str, &str, &str, &str, &[&str], &str),
    threads: &str,
    limit: Option<&str>,
) -> Vec<u8> {
    let (name, taxdb, program, db, query, options, outfmt) = *case;
    let dir = scratch(&format!("losat-taxonomy-read-order-{name}-{threads}"));
    let mut command = losat();
    command
        .current_dir(test_file("db_search"))
        .arg(program)
        .args(["-db", &format!("ids/{db}")])
        .args(["-query", &format!("ids/{query}")])
        .args(options)
        .args(["-outfmt", outfmt, "-num_threads", threads])
        .env("BLASTDB", format!("../seqdb/taxdb/{taxdb}"));
    if let Some(limit) = limit {
        command.env("PRE_FETCH_SEQS_LIMIT", limit);
    }
    empty_home(&mut command, &dir);
    let (status, bytes) = merged_in_file(&mut command, &dir.join("merged"));
    assert!(
        status == Some(0),
        "{name}: {}",
        String::from_utf8_lossy(&bytes)
    );
    bytes
}

#[test]
fn the_texts_of_the_reports_reads_come_where_ncbi_reads_the_subjects() {
    let off = CASES.iter().map(|case| (case, Some("0")));
    let on = PREFETCHED.iter().map(|case| (case, None));
    let annots = SEQ_ANNOTS.iter().map(|case| (case, Some("2147483647")));
    for (case, limit) in off.chain(on).chain(annots) {
        // NCBI's frozen bytes in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
        let expected = expected_taxonomy_fixture(&format!("{}.txt", case.0));
        for threads in ["1", "4"] {
            let merged = merged(case, threads, limit);
            assert!(
                merged == expected_short_btd(&expected, &merged),
                "{} at {threads} threads:\n{}",
                case.0,
                String::from_utf8_lossy(&merged)
            );
        }
    }
}

// RPSTBLASTN's cases: two volumes, `a` and `b`, each with the same profile; in `u` only the first
// volume's has a taxid (9606), in `n` only the second's, which NCBI loads nowhere.
#[test]
fn rpstblastn_reads_a_joined_profile_as_its_first_copy() {
    for (name, first_has_taxid, limit, outfmt) in [
        ("rpstblastn.pf6", false, None, "6"),
        ("rpstblastn.pf5", false, None, "5"),
        ("rpstblastn.cp6n", false, Some("0"), "6"),
        ("rpstblastn.cp6u", true, Some("0"), "6"),
    ] {
        let dir = scratch(&format!("losat-taxonomy-read-order-{name}"));
        for (volume, has_taxid) in [("a", first_has_taxid), ("b", !first_has_taxid)] {
            let volume = dir.join(volume);
            std::fs::create_dir_all(&volume).unwrap();
            inflate_database("rps_mini3v", &volume);
            if has_taxid {
                for extension in ["phr", "pin", "pot", "ptf"] {
                    let file = volume.join(format!("rps_mini3v.02.{extension}"));
                    std::fs::write(file, inflated(&format!("tx3v02.{extension}"))).unwrap();
                }
            }
        }
        let expected = expected_taxonomy_fixture(&format!("{name}.txt"));
        for threads in ["1", "4"] {
            let mut command = losat();
            command
                .current_dir(&dir)
                .args(["rpstblastn", "-db", "a/rps_mini3v.02 b/rps_mini3v.02"])
                .arg("-query")
                .arg(test_file("fasta/rps/n103.fna"))
                .args(["-evalue", "1e-5", "-outfmt", outfmt])
                .args(["-num_threads", threads])
                .env("BLASTDB", test_file("seqdb/taxdb/bad_magic"));
            if let Some(limit) = limit {
                command.env("PRE_FETCH_SEQS_LIMIT", limit);
            }
            empty_home(&mut command, &dir);
            let (status, merged) = merged_in_file(&mut command, &dir.join("merged"));
            assert_eq!(status, Some(0), "{name}");
            assert!(
                merged == expected,
                "{name} at {threads} threads:\n{}",
                String::from_utf8_lossy(&merged)
            );
        }
    }
}

// A table with a tax id or a name shows each copy's own, so each copy is read: LOSAT writes the
// damaged file's text for the second copy's tax id, which its row shows (NCBI's rows show the first
// copy's record twice and write none, `PD-LOSAT-NCBI-DEFECTS #2707`, `#2736`).
#[test]
fn a_table_with_the_copies_own_tax_ids_reads_each_copy() {
    for (program, db, query) in [
        ("blastn", "ndup_at", "ndup_q.fna"),
        ("blastx", "pdupe_at", "ndup_q.fna"),
        ("tblastn", "ndup_at", "pdup_q.faa"),
        ("tblastx", "ndup_at", "ndup_q.fna"),
    ] {
        for limit in [None, Some("0")] {
            for (outfmt, rows, texts) in [
                ("6 sseqid", 2, 0),
                ("6 staxid", 2, 1),
                ("6 staxids", 2, 1),
                ("6 ssciname", 2, 1),
            ] {
                let name = format!("{program}.own{}", limit.unwrap_or_default());
                let options: &[&str] = &["-max_hsps", "1"];
                let case = (
                    name.as_str(),
                    "bad_magic",
                    program,
                    db,
                    query,
                    options,
                    outfmt,
                );
                let merged = merged(&case, "1", limit);
                let merged = String::from_utf8(merged).unwrap();
                let posted = (merged.lines())
                    .filter(|line| line.contains("Tax database file has wrong magic number."))
                    .count();
                assert_eq!(
                    (merged.lines().count() - posted, posted),
                    (rows, texts),
                    "{program} {outfmt} {limit:?}: {merged}"
                );
                if outfmt == "6 staxid" {
                    assert!(merged.lines().any(|line| line == "9606"), "{merged}");
                }
            }
        }
    }
}

fn expected_taxonomy_fixture(name: &str) -> Vec<u8> {
    // NCBI's frozen bytes in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
    in_losat_words(&fixture("taxonomy_read_order").join(name))
}
// NCBI 2.17.0 (probe 2 of x71r, cells `*.o.one.bad.*`; probe_A_2 `n_ci.*`): a database sequence
// with a taxid that NCBI's scope finds as the batch's query by its generated id (`x7r/r4ptaxo1`
// and `x7r/r4ntaxo1`: lcl|Query_1, the query's copy, has taxid 9606, the other two sequences
// none). NCBI loads nothing of it, so with the damaged
// `bad_magic` it writes no text of the taxonomy database: exit status 0, its rows
// (`found.<program>.txt`), an empty standard error. BLASTN, BLASTP, BLASTX, TBLASTN and TBLASTX load
// each hit's own record, taxid 9606 too: the same rows (TBLASTN's `found.tblastn.txt`: NCBI's run
// where the sequence's id is another), and the text of the damaged file that NCBI writes, once, where
// the sequence's id is not the query's: lcl|Quera_1 or lcl|Queru_1 (BLASTX and the nucleotide
// cells), and for BLASTP the database's lcl|Query_1 written as itself (NCBI 2.17.0 blastp, `-db` of the
// same three sequences with lcl|Quexx_1 for lcl|Query_1: the same rows but for that id, the same
// text once; review 2 of PR 2709, N1, 2027-01-01).
#[test]
fn a_sequence_with_a_query_s_id_and_a_taxid_is_looked_up_as_itself() {
    for (program, db, query) in [
        ("blastp", "r4ptaxo1", "r4qa.fa"),
        ("blastx", "r4ptaxo1", "r4nq.fa"),
        ("tblastn", "r4ntaxo1", "r4qa.fa"),
        ("tblastx", "r4ntaxo1", "r4nq.fa"),
        ("blastn", "r4ntaxo1", "r4nq.fa"),
    ] {
        let home = scratch(&format!("losat-taxonomy-read-order-found-{program}"));
        let mut command = losat();
        command
            .current_dir(test_file("db_search"))
            .arg(program)
            .args(["-db", &format!("x7r/{db}")])
            .args(["-query", &format!("x7r/{query}")])
            .args(["-outfmt", "6 qseqid sseqid evalue", "-num_threads", "1"]);
        empty_home(&mut command, &home);
        let output = command
            .env("BLASTDB", "../seqdb/taxdb/bad_magic")
            .env("BATCH_SIZE", "1")
            .output()
            .expect("run LOSAT CLI");
        let stderr = String::from_utf8_lossy(&output.stderr);
        let expected = expected_taxonomy_fixture(&format!("found.{program}.txt"));
        assert_eq!(output.status.code(), Some(0), "{program}: {stderr}");
        let posted =
            format!("Error: [{program}] Error: Tax database file has wrong magic number.\n");
        assert_eq!(stderr, posted, "{program}");
        assert!(
            output.stdout == expected,
            "{program}:\n{}",
            String::from_utf8_lossy(&output.stdout)
        );
    }
}

// Line RG item X7-1r (NCBI 2.17.0, probe x71r cells `{bp,tn}.nsecond.b1.bad.f6t`; rows
// `db.x7.bp.tax.n2.f5.reject` and `db.x7.tn.tax.n2.f6`): with `BATCH_SIZE=1` the found
// query is the second batch's (`x7r/r4qna.fa`: qn without hits, then qa, whose database copy
// lcl|Query_2 NCBI's scope finds as that query), whose prefetch loads lcl|other3 (taxid 9606).
// NCBI writes batch 1's texts, then that load's text of the damaged `bad_magic`, before it formats
// the batch. BLASTP writes the record that was hit (`lcl|Query_2`'s own title), so its table
// (`-outfmt "6 qseqid sseqid stitle"`) writes NCBI's bytes of a database whose `lcl|Query_2` is
// `lcl|Quexx_2` (`second.blastp.txt`: that run's rows with the id put back; NCBI 2.17.0, review 2
// of PR 2709, N3, 2027-01-01), exit 0, with that prefetch text on stderr once, and under X7-2c
// `-outfmt 5` too (its bytes are row `db.x7.bp.tax.n2.f5`'s). TBLASTN writes the text once, then the
// rows of each hit's own record (`second.tblastn.txt`: NCBI's run where the copy's id is another).
#[test]
fn a_second_batchs_rows_follow_the_text_of_its_prefetch() {
    for (program, db, outfmt) in [
        ("blastp", "r4ptax", "6 qseqid sseqid stitle"),
        ("blastp", "r4ptax", "5"),
        ("tblastn", "r4ntax", "6 qseqid sseqid stitle"),
    ] {
        let home = scratch(&format!(
            "losat-taxonomy-read-order-second-{program}-{}",
            outfmt.len()
        ));
        let mut command = losat();
        command
            .current_dir(test_file("db_search"))
            .arg(program)
            .args(["-db", &format!("x7r/{db}")])
            .args(["-query", "x7r/r4qna.fa"])
            .args(["-outfmt", outfmt, "-num_threads", "1"]);
        empty_home(&mut command, &home);
        let output = command
            .env("BLASTDB", "../seqdb/taxdb/bad_magic")
            .env("BATCH_SIZE", "1")
            .output()
            .expect("run LOSAT CLI");
        let stderr = String::from_utf8_lossy(&output.stderr);
        let text = format!("Error: [{program}] Error: Tax database file has wrong magic number.");
        assert_eq!(
            output.status.code(),
            Some(0),
            "{program} ({outfmt}): {stderr}"
        );
        // TBLASTN's warning of the query without hits comes before it.
        let lines: Vec<&str> = (stderr.lines())
            .filter(|line| !line.starts_with("Warning: [tblastn] Query_1 qn "))
            .collect();
        assert_eq!(lines, [text.as_str()], "{program} ({outfmt}): {stderr}");
        if outfmt == "5" {
            assert!(
                output.stdout.ends_with(b"</BlastOutput>\n\n"),
                "{program} ({outfmt}):\n{}",
                String::from_utf8_lossy(&output.stdout)
            );
            continue;
        }
        let expected = expected_taxonomy_fixture(&format!("second.{program}.txt"));
        assert!(
            output.stdout == expected,
            "{program}:\n{}",
            String::from_utf8_lossy(&output.stdout)
        );
    }
}

/// The letters of `lcl|Query_1`, the one sequence of `tests/db_search/x7r/ptax`.
const PTAX_LETTERS: &str =
    "HMFCNFFFWYNCCPHPWHFYWCPNHNFYHFQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQAQQQQQ\
                            QQQQQQQQQQQQQQQQQQQQQQQQQQQQQQKEEIIQGTSGASRKKQKSSKRAGRKVSREKRSQIQVRR";

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-597
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:262-273
// The database `x7r/ptax` holds one sequence, `lcl|Query_1` (taxid 9606), which is also the
// generated id of the query. NCBI BLAST+ 2.17.0 loads it for the title of a query without a hit in
// the XML2 and JSON report of psiblast and deltablast, made after NCBI dropped the query from its
// scope, and posts its offset error there where that taxid is the last of a `taxdb.bti` past the
// end of `taxdb.btd`. LOSAT takes the query's title from the query, so it loads nothing and writes
// no warning. Where the sequence is a hit, its own load meets the damaged file: LOSAT writes its one
// warning.
#[test]
fn a_dropped_query_loads_no_sequence_of_its_id_with_a_short_btd() {
    let tests = crate_dir().join("tests");
    let taxdb = unique_dir("dropped-short-btd");
    let source = tests.join("seqdb/taxdb/index_one_entry");
    let mut index = std::fs::read(source.join("taxdb.bti")).unwrap();
    let data = std::fs::read(source.join("taxdb.btd")).unwrap();
    // The offset of the one entry (9606).
    let offset = index.len() - 4;
    index[offset..].copy_from_slice(&(data.len() as u32 + 10).to_be_bytes());
    std::fs::write(taxdb.path().join("taxdb.bti"), index).unwrap();
    std::fs::write(taxdb.path().join("taxdb.btd"), data).unwrap();
    let hit = taxdb.path().join("hit.fa");
    std::fs::write(&hit, format!(">q1 the letters of ptax\n{PTAX_LETTERS}\n")).unwrap();
    for (program, options) in [
        ("psiblast", &[][..]),
        ("deltablast", &["-rpsdb", "x7r/domqid"][..]),
    ] {
        let queries = [("x7r/dom_q1.fa", 0), (hit.to_str().unwrap(), 1)];
        let cells = queries.iter().flat_map(|&(query, warnings)| {
            ["15", "16", "0"].map(|outfmt| (query, outfmt, warnings))
        });
        for (query, outfmt, warnings) in cells {
            let mut command = losat();
            command
                .current_dir(tests.join("db_search"))
                .args([program, "-db", "x7r/ptax", "-query", query])
                .args(["-outfmt", outfmt])
                .args(options);
            empty_home(&mut command, taxdb.path());
            let output = command
                .env("BLASTDB", taxdb.path())
                .output()
                .expect("run LOSAT CLI");
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(output.status.success(), "{program} {outfmt}: {stderr}");
            assert_eq!(
                (stderr.lines().count(), short_btd_warnings(&output.stderr)),
                (warnings, warnings),
                "{program} {query} {outfmt}: {stderr}"
            );
            let prefix = format!("Warning: [{program}] ");
            assert!(stderr.lines().all(|line| line.starts_with(&prefix)));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-276
// psiblast's archive (`-outfmt 11`) over a `taxdb.btd` shorter than its `taxdb.bti` says, where the
// search looks the last taxid up before the archive is written: NCBI saves a post of each lookup
// in the archive. LOSAT writes the archive with its one warning a run, in the archive of the round
// whose load met it first (the first with a prefetch, else the second, whose PSSM reads the
// sequence), and once on standard error (AGENTS.md rule 3, damaged files; it ended with an error at
// first). blast_formatter reads the archives as those of a sound taxonomy database, and writes
// psiblast's own table where the run has one archive.
#[test]
fn a_psiblast_archive_holds_the_one_warning_of_a_short_btd() {
    let tests = crate_dir().join("tests");
    let dir = unique_dir("archive-short-btd");
    let run = |taxdb: &str, limit: Option<&str>, arguments: &[&str]| {
        let mut command = losat();
        command
            .current_dir(tests.join("db_search"))
            .args(arguments)
            .env("BLASTDB", tests.join("seqdb/taxdb").join(taxdb));
        if let Some(limit) = limit {
            command.env("PRE_FETCH_SEQS_LIMIT", limit);
        }
        empty_home(&mut command, dir.path());
        let output = command.output().expect("run LOSAT CLI");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{arguments:?}: {stderr}");
        output
    };
    let short = "offset_last_past_end";
    for (query, rounds, limit, warned) in [
        ("ids/txr_q.faa", "1", Some("2147483647"), 0),
        ("ids/txr_q.faa", "2", None, 1),
        ("ids/txr_q3.faa", "2", None, 1),
    ] {
        let case = format!("{query} {rounds} {limit:?}");
        let search = |taxdb, outfmt| {
            let options = ["-num_iterations", rounds, "-outfmt", outfmt];
            let input = ["psiblast", "-db", "ids/txr_p", "-query", query];
            run(taxdb, limit, &[&input[..], &options[..]].concat())
        };
        let output = search(short, "11");
        assert_eq!(short_btd_warnings(&output.stderr), 1, "{case}");
        // The archives' texts, which the writer breaks over lines.
        let text = String::from_utf8(output.stdout.clone()).unwrap();
        let archives: Vec<usize> = text
            .split("Blast4-archive ::=")
            .skip(1)
            .map(|archive| short_btd_warnings(archive.replace('\n', "").as_bytes()))
            .collect();
        let mut expected = vec![0; archives.len()];
        expected[warned] = 1;
        assert_eq!(archives, expected, "{case}");
        let coded = format!("code 1,      message \"Warning: [psiblast] {SHORT_BTD}");
        assert_eq!(text.replace('\n', "").matches(&coded).count(), 1, "{case}");

        let sound = search("good", "11");
        let report = |name: &str, archive: &[u8], outfmt: &str| {
            let path = dir.path().join(name);
            std::fs::write(&path, archive).unwrap();
            let path = path.to_str().unwrap();
            run(
                short,
                None,
                &["blast_formatter", "-archive", path, "-outfmt", outfmt],
            )
            .stdout
        };
        for outfmt in ["0", "6 std staxids sscinames"] {
            let formatted = report("short", &output.stdout, outfmt);
            assert!(!formatted.is_empty(), "{case} {outfmt}");
            assert!(
                formatted == report("sound", &sound.stdout, outfmt),
                "{case} {outfmt}"
            );
            // The reports for reading differ, NCBI's too: psiblast's has the columns a, alpha and
            // sigma, which the archive's report lacks.
            if archives.len() == 1 && outfmt != "0" {
                assert!(formatted == search(short, outfmt).stdout, "{case} {outfmt}");
            }
        }
    }
}
