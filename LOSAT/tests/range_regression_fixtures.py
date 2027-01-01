#!/usr/bin/env python3
"""Frozen NCBI BLAST+ 2.17.0 outputs of `-query_loc` / `-subject_loc` searches that end with an
error or need an environment variable (Session S11, E2d; BLASTX: line SX, SXd1 and SXd2), for all five
programs.

The successful range searches are outfmt 0/6/7 fixtures of LOSAT/tests/outfmt0_manifest.tsv
(`e2d.*`, BLASTX `sxd.blastx.*`). These cases cover what that manifest cannot hold: NCBI's range errors and their
order (exit 3 for a range NCBI cannot read, exit 1 for a subject record shorter than the
range start), query records that the range skips until a query batch is empty (`Empty
CBlastQueryVector`, exit 3, after the reports of the batches before), and a split ranged
BLASTN query (CHUNK_SIZE), whose chunk masks NCBI restricts in the searched coordinates.

The format and the commands are those of regression_harness.py (shared with blastn_regression_fixtures.py),
with the program as the first word of `argv`.

- freeze --bin-dir DIR: runs NCBI BLAST+ (comparison oracle only, BLAST_USAGE_REPORT=false) from LOSAT/ and writes
  <case>.out, <case>.err and the hash columns of manifest.tsv.
- check --losat LOSAT: runs `losat <argv> <losat_extra>` from LOSAT/ and compares stdout,
  stderr and the exit status with the frozen files.

Usage:
  range_regression_fixtures.py freeze --bin-dir /path/to/ncbi/bin [--only PREFIX]
  range_regression_fixtures.py check --losat BIN [--jobs N] [--out TSV] [--threads N] [--only PREFIX]
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import regression_harness as harness  # noqa: E402  (freeze and check)

ENGINE = Path(__file__).resolve().parents[1]
FIXTURES = ENGINE / "tests/fixtures/range_regression"
MANIFEST = FIXTURES / "manifest.tsv"

O = "tests/fasta/outfmt0"
N = f"-query {O}/e2d_n_q.fa -subject {O}/e2d_n_s_plus.fa"
P = f"-query {O}/e2d_p_q.faa -subject {O}/e2d_p_s3.faa"
T = f"-query {O}/e2d_p_q.faa -subject {O}/e2d_n_sub8k.fa"
X = f"-query {O}/e2d_x_q.fa -subject {O}/e2d_t_ts.fa"
BX = "-query tests/db_search/bslice_q.fna -subject tests/db_search/bslice.faa"
# (case_id, NCBI argv (program first), extra LOSAT-only arguments[, environment])
_CASES = [
    # ParseSequenceRange (blast_input_aux.cpp:145-179): CBlastException, exit 3.
    ("blastn.parse_empty_range", f"blastn {N} -query_loc 5-5 -outfmt 6", ""),
    ("blastn.parse_format", f"blastn {N} -query_loc 10-20-30 -outfmt 6", ""),
    ("blastn.parse_blank", f"blastn {N} -query_loc '' -outfmt 6", ""),
    ("blastn.parse_subject_first", f"blastn {N} -query_loc 10-20-30 -subject_loc 2-1 -outfmt 6", ""),
    ("blastn.parse_subject_before_dust", f"blastn {N} -subject_loc 2-1 -dust foo -outfmt 6", ""),
    ("blastn.parse_query_after_dust", f"blastn {N} -query_loc 2-1 -dust foo -outfmt 6", ""),
    ("blastn.parse_query_before_validate", f"blastn {N} -query_loc 2-1 -evalue 0 -outfmt 6", ""),
    ("blastp.parse_zero", f"blastp {P} -subject_loc 0-10 -outfmt 6", ""),
    ("blastp.parse_hyphen_value", f"blastp {P} -query_loc=-5 -outfmt 6", ""),
    ("blastp.parse_open_end", f"blastp {P} -query_loc 10- -outfmt 0", ""),
    ("tblastn.parse_reversed", f"tblastn {T} -query_loc 20-10 -outfmt 6", ""),
    ("tblastn.parse_subject", f"tblastn {T} -subject_loc 10 -outfmt 7", ""),
    ("tblastx.parse_open_start", f"tblastx {X} -subject_loc -10 -outfmt 6", ""),
    ("tblastx.parse_query", f"tblastx {X} -query_loc 1-1 -outfmt 0", ""),
    # x_FastaToSeqLoc (blast_fasta_input.cpp:446-453): a subject record shorter than the
    # range start stops the subject reader, exit 1, before any output.
    ("blastn.subject_past_end", f"blastn -query {O}/e2d_n_qn.fa -subject {O}/e2d_n_sub_multi.fa -subject_loc 1001-2500 -outfmt 0", ""),
    ("blastp.subject_past_end", f"blastp -query {O}/e2d_p_qp75.faa -subject {O}/e2d_p_sp75m.faa -subject_loc 900-1000 -outfmt 7", ""),
    ("tblastn.subject_past_end", f"tblastn {T} -subject_loc 8003-9000 -outfmt 0", ""),
    ("tblastx.subject_past_end", f"tblastx -query {O}/e2d_n_qn.fa -subject {O}/e2d_n_sub_multi.fa -subject_loc 1001-2500 -outfmt 6", ""),
    # Every query record skipped (blast_input.cpp:144-155): the first batch is empty, NCBI
    # stops with Empty CBlastQueryVector after the outfmt 0 prolog.
    ("blastn.all_skipped", f"blastn {N} -query_loc 9000-9100 -outfmt 0", ""),
    ("blastn.all_skipped.7", f"blastn {N} -query_loc 9000-9100 -outfmt 7", ""),
    ("blastp.all_skipped", f"blastp {P} -query_loc 676-800 -outfmt 0", ""),
    ("tblastn.all_skipped", f"tblastn {T} -query_loc 676-800 -outfmt 0", ""),
    ("tblastx.all_skipped", f"tblastx {X} -query_loc 2000-3000 -outfmt 7", ""),
    ("tblastx.all_skipped.0", f"tblastx {X} -query_loc 2000-3000 -outfmt 0", ""),
    # A last batch of skipped records (whole-record batch lengths, blast_input.cpp:157-168):
    # the reports of the batches before, without the epilog, then the error.
    ("blastn.last_batch_skipped", f"blastn -query {O}/e2d_n_ab.fa -subject {O}/e2d_n_s_plus.fa -query_loc 502-1000 -outfmt 0", ""),
    ("blastn.last_batch_skipped.7", f"blastn -query {O}/e2d_n_ab.fa -subject {O}/e2d_n_s_plus.fa -query_loc 502-1000 -outfmt 7", ""),
    ("blastp.last_batch_skipped", f"blastp -query {O}/e2d_p_qabshort.faa -subject {O}/e2d_p_s3.faa -query_loc 100-300 -outfmt 0", ""),
    ("blastp.last_batch_skipped.7", f"blastp -query {O}/e2d_p_qabshort.faa -subject {O}/e2d_p_s3.faa -query_loc 100-300 -outfmt 7", ""),
    ("tblastn.last_batch_skipped", f"tblastn -query {O}/e2d_t_qabshort.faa -subject {O}/e2d_n_sub8k.fa -query_loc 100-300 -outfmt 0", ""),
    ("tblastn.last_batch_skipped.7", f"tblastn -query {O}/e2d_t_qabshort.faa -subject {O}/e2d_n_sub8k.fa -query_loc 100-300 -outfmt 7", ""),
    ("tblastx.last_batch_skipped", f"tblastx -query {O}/e2d_x_ab15.fa -subject {O}/e2d_n_s_plus.fa -query_loc 502-1000 -outfmt 0", ""),
    ("tblastx.last_batch_skipped.7", f"tblastx -query {O}/e2d_x_ab15.fa -subject {O}/e2d_n_s_plus.fa -query_loc 502-1000 -outfmt 7", ""),
    # A split ranged BLASTN query (split_query_cxx.cpp:256-281): the chunk masks are
    # restricted in the searched coordinates (NCBI's result, reproduced).
    ("blastn.split_masks", f"blastn -task blastn -query {O}/e2d_n_split_q.fa -subject {O}/e2d_n_split_s.fa -query_loc 10001-60000 -lcase_masking -outfmt 6", "", "CHUNK_SIZE=20000"),
    ("blastn.split_masks.0", f"blastn -task blastn -query {O}/e2d_n_split_q.fa -subject {O}/e2d_n_split_s.fa -query_loc 10001-60000 -lcase_masking -outfmt 0", "", "CHUNK_SIZE=20000"),
    ("blastn.split_nomask_range", f"blastn -task blastn -query {O}/e2d_n_split_q.fa -subject {O}/e2d_n_split_s.fa -query_loc 1-60000 -lcase_masking -outfmt 6", "", "CHUNK_SIZE=20000"),
    # BLASTX (line SX, SXd1): the parse, its order (the subjects are read before the query range,
    # whose error comes before the validation of the options), the reading of the subjects stopped
    # at a record shorter than the range start (no warning of a later record), skipped queries, a
    # lone query without letters in the range, and BATCH_SIZE (whole-record batch lengths).
    ("blastx.parse_format", f"blastx {BX} -query_loc 10-20-30 -outfmt 6", ""),
    ("blastx.parse_blank", f"blastx {BX} -query_loc '' -outfmt 6", ""),
    ("blastx.parse_open_end", f"blastx {BX} -query_loc 10- -outfmt 0", ""),
    ("blastx.parse_hyphen_value", f"blastx {BX} -query_loc=-5 -outfmt 6", ""),
    ("blastx.parse_empty_range", f"blastx {BX} -query_loc 5-5 -outfmt 7", ""),
    ("blastx.parse_reversed", f"blastx {BX} -query_loc 10-5 -outfmt 6", ""),
    ("blastx.parse_zero", f"blastx {BX} -subject_loc 0-10 -outfmt 6", ""),
    ("blastx.parse_subject", f"blastx {BX} -subject_loc 10 -outfmt 7", ""),
    ("blastx.parse_subject_first", f"blastx {BX} -query_loc 10-20-30 -subject_loc 2-1 -outfmt 6", ""),
    ("blastx.parse_query_after_subjects", f"blastx {BX} -query_loc 2-1 -subject_loc 100-300 -outfmt 6", ""),
    ("blastx.parse_query_before_validate", f"blastx {BX} -query_loc 2-1 -evalue 0 -outfmt 6", ""),
    ("blastx.parse_subject_before_validate", f"blastx {BX} -subject_loc 2-1 -threshold 0 -outfmt 6", ""),
    ("blastx.parse_query_before_sam", f"blastx {BX} -query_loc 2-1 -outfmt 17", ""),
    ("blastx.sam_after_ranges", f"blastx {BX} -query_loc 1-100 -outfmt 17", ""),
    ("blastx.parse_query_before_airr", f"blastx {BX} -query_loc 2-1 -outfmt 19", ""),
    ("blastx.fasta_after_ranges", f"blastx {BX} -subject_loc 1-50 -outfmt 21", ""),
    ("blastx.subject_past_end", f"blastx {BX} -subject_loc 100-300 -outfmt 0", ""),
    ("blastx.subject_past_end_warnings", f"blastx -query tests/db_search/bslice_q.fna -subject {O}/sxd_bx_sloc_warn.faa -subject_loc 100-300 -outfmt 6", ""),
    ("blastx.query_without_letters", f"blastx -query {O}/bx_best_hsp_query.fna -subject {O}/bx_best_hsp_subject.faa -query_loc 2506-3000 -outfmt 0", ""),
    ("blastx.all_skipped", f"blastx {BX} -query_loc 9000-9100 -outfmt 0", ""),
    ("blastx.all_skipped.7", f"blastx {BX} -query_loc 9000-9100 -outfmt 7", ""),
    ("blastx.last_batch_skipped", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 0", ""),
    ("blastx.last_batch_skipped.7", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 7", ""),
    ("blastx.last_batch_skipped.batch_size", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 7", "", "BATCH_SIZE=500"),
    ("blastx.batch_size.7", f"blastx {BX} -query_loc 1001-3000 -outfmt 7", "", "BATCH_SIZE=3000"),
    ("blastx.many.batch_size.7", f"blastx -query {O}/sxd_bx_many_q.fna -subject tests/fasta/MjeNMV.faa -query_loc 2001-6000 -outfmt 7", "", "BATCH_SIZE=4000"),
    # SXd2: the other formats of the runs that stop: the error archive (outfmt 11) and the outfmt 16
    # prolog of a range error, and the documents before `Empty CBlastQueryVector`.
    ("blastx.parse_reversed.11", f"blastx {BX} -query_loc 2-1 -outfmt 11", ""),
    ("blastx.parse_reversed.16", f"blastx {BX} -query_loc 2-1 -outfmt 16", ""),
    ("blastx.subject_past_end.5", f"blastx {BX} -subject_loc 100-300 -outfmt 5", ""),
    ("blastx.subject_past_end.11", f"blastx {BX} -subject_loc 100-300 -outfmt 11", ""),
    ("blastx.subject_past_end.16", f"blastx {BX} -subject_loc 100-300 -outfmt 16", ""),
    ("blastx.subject_lc_past_end", f"blastx -query {O}/sml_bx_subj_q.fna -subject {O}/sml_bx_subj_s.faa -lcase_masking -subject_loc 111-300 -outfmt 0", ""),
    ("blastx.all_skipped.5", f"blastx {BX} -query_loc 9000-9100 -outfmt 5", ""),
    ("blastx.all_skipped.11", f"blastx {BX} -query_loc 9000-9100 -outfmt 11", ""),
    ("blastx.all_skipped.16", f"blastx {BX} -query_loc 9000-9100 -outfmt 16", ""),
    ("blastx.last_batch_skipped.5", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 5", ""),
    ("blastx.last_batch_skipped.8", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 8", ""),
    ("blastx.last_batch_skipped.11", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 11", ""),
    ("blastx.last_batch_skipped.16", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 16", ""),
    ("blastx.last_batch_skipped.batch_size.11", f"blastx -query {O}/x16_bx_q_unsearched.fna -subject tests/db_search/bslice.faa -query_loc 400-1000 -outfmt 11", "", "BATCH_SIZE=500"),
]
CASES = [(case[0], case[1], case[2], case[3] if len(case) > 3 else "", "") for case in _CASES]


def read_manifest() -> list[dict[str, str]]:
    return harness.read_manifest(MANIFEST)


def description() -> harness.FixtureSet:
    return harness.FixtureSet(title="-query_loc/-subject_loc outputs", script="range_regression_fixtures.py",
                              fixtures=FIXTURES, cases=CASES)


def main() -> int:
    return harness.main(description(), __doc__)


if __name__ == "__main__":
    sys.exit(main())
