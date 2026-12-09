#!/usr/bin/env python3
"""Synthetic tests for the BLASTN v0.1.0 certification contract."""

from __future__ import annotations

import csv
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("certify_blastn_v010.py")
SPEC = importlib.util.spec_from_file_location("certify_blastn_v010", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
certification = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = certification
SPEC.loader.exec_module(certification)
sys.path.insert(0, str(SCRIPT.parent))
import losat_wording  # noqa: E402  (LOSAT's words in NCBI's output, AGENTS.md rule 8)

EXCEPTION_CASE = "Sakai.MG1655.megablast"
# NCBI BLAST+ `-outfmt 7` names the program and version in its first comment line (the pinned NCBI release,
# `losat_wording.NCBI_VERSION`); LOSAT writes its own name and version there (Owner 2026-11-21 Q1=B Q2=B,
# `losat_wording.REPORT_VERSION`).
NCBI_PROGRAM_LINE = b"# BLASTN " + losat_wording.NCBI_VERSION + b"\n"
LOSAT_PROGRAM_LINE = b"# BLASTN " + losat_wording.REPORT_VERSION + b"\n"


# NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
def tabular_row(
    qstart: int,
    *,
    query: str = "query",
    pident: str = "90.000",
    length: int = 11,
    mismatch: int = 1,
    gapopen: int = 1,
    evalue: str = "1e-05",
    bitscore: str = "20.0",
) -> bytes:
    qend = qstart + 10
    return (
        f"{query}\tsubject\t{pident}\t{length}\t{mismatch}\t{gapopen}\t"
        f"{qstart}\t{qend}\t{qstart}\t{qend}\t{evalue}\t{bitscore}\n"
    ).encode()


def allowed_residual() -> tuple[bytes, bytes]:
    ncbi = [b"# exact header\n"]
    losat = [b"# exact header\n"]
    for index in range(5):
        qstart = 1 + index * 20
        ncbi.append(tabular_row(qstart))
        losat.append(
            tabular_row(
                qstart,
                pident="89.000" if index < 2 else "90.000",
                length=12 if index < 2 else 11,
                mismatch=2 if index < 2 else 1,
                gapopen=2,
            )
        )
    return b"".join(ncbi), b"".join(losat)


# NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1275-1283,1322-1325
def outfmt7(program_line: bytes, rows: list[bytes]) -> bytes:
    return (
        program_line
        + b"# Query: query\n# Subject: subject\n"
        + b"# Fields: query acc.ver, subject acc.ver, % identity, alignment length, mismatches, gap opens, "
        + b"q. start, q. end, s. start, s. end, evalue, bit score\n"
        + f"# {len(rows)} hits found\n".encode()
        + b"".join(rows)
        + b"# BLAST processed 1 queries\n"
    )


def outfmt7_residual() -> tuple[bytes, bytes]:
    """`allowed_residual` in `-outfmt 7`: NCBI's program line on NCBI's side, LOSAT's on LOSAT's."""
    ncbi, losat = allowed_residual()
    header = b"# exact header\n"
    ncbi_rows = ncbi.removeprefix(header).splitlines(keepends=True)
    losat_rows = losat.removeprefix(header).splitlines(keepends=True)
    return outfmt7(NCBI_PROGRAM_LINE, ncbi_rows), outfmt7(LOSAT_PROGRAM_LINE, losat_rows)


class CertificationFixture:
    def __init__(self, root: Path, case_ids: list[str], exception: bool = False) -> None:
        self.root = root
        self.manifest = root / "manifest.tsv"
        self.outputs = root / "paired"
        self.outputs.mkdir()
        self.exceptions = root / "exceptions.tsv"
        with self.manifest.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["case_id"])
            for case_id in case_ids:
                writer.writerow([case_id])
        with self.exceptions.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(certification.EXCEPTION_COLUMNS)
            if exception:
                writer.writerow(
                    [
                        EXCEPTION_CASE,
                        "pident,length,mismatch,gapopen",
                        "5",
                        "2",
                        "2",
                        "2",
                        "5",
                    ]
                )

    def write_pair(self, case_id: str, ncbi: bytes, losat: bytes) -> None:
        ncbi_path, losat_path = certification.paired_paths(self.outputs, case_id)
        ncbi_path.write_bytes(ncbi)
        losat_path.write_bytes(losat)

    def certify(self, *, exception: bool = False):
        expected_cases = (
            certification.EXPECTED_SOURCE_EXCEPTION_CASES
            if exception
            else frozenset()
        )
        return certification.certify_suite(
            self.manifest,
            self.outputs,
            self.exceptions,
            expected_manifest_case_count=len(certification.read_manifest_case_ids(self.manifest)),
            expected_exception_cases=expected_cases,
        )


class CertifyBlastnV010Tests(unittest.TestCase):
    def test_all_exact_suite_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), ["exact.one", "exact.two"])
            fixture.write_pair("exact.one", tabular_row(1), tabular_row(1))
            fixture.write_pair("exact.two", b"# exact\n", b"# exact\n")
            results = fixture.certify()
        self.assertEqual([result.classification for result in results], ["EXACT_TEXT"] * 2)

    def test_declared_source_underdetermined_residual_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            fixture.write_pair(EXCEPTION_CASE, *allowed_residual())
            result = fixture.certify(exception=True)[0]
        self.assertEqual(result.classification, "SOURCE_UNDETERMINED_ACCEPTED")
        self.assertEqual(result.differing_coord_keys, 5)
        self.assertEqual(
            result.field_diffs,
            {"gapopen": 5, "length": 2, "mismatch": 2, "pident": 2},
        )

    def test_declared_exception_case_with_equal_bytes_is_exact(self) -> None:
        # The exception is consulted only when the bytes differ: a declared case
        # that LOSAT now reproduces byte for byte is EXACT_TEXT, not accepted
        # through the exception (and its footprint is not required).
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, _ = allowed_residual()
            fixture.write_pair(EXCEPTION_CASE, ncbi, ncbi)
            result = fixture.certify(exception=True)[0]
        self.assertEqual(result.classification, "EXACT_TEXT")
        self.assertIsNone(result.field_diffs)

    def test_undeclared_value_diff_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), ["exact"])
            fixture.write_pair("exact", tabular_row(1), tabular_row(1, pident="89.000"))
            with self.assertRaisesRegex(certification.CertificationError, "not byte-exact"):
                fixture.certify()

    def test_coordinate_key_difference_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, losat = allowed_residual()
            losat = losat.replace(tabular_row(1, pident="89.000", length=12, mismatch=2, gapopen=2), tabular_row(2, pident="89.000", length=12, mismatch=2, gapopen=2), 1)
            fixture.write_pair(EXCEPTION_CASE, ncbi, losat)
            with self.assertRaisesRegex(certification.CertificationError, "unexpected qstart difference"):
                fixture.certify(exception=True)

    def test_row_count_difference_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, losat = allowed_residual()
            fixture.write_pair(EXCEPTION_CASE, ncbi + tabular_row(201), losat)
            with self.assertRaisesRegex(certification.CertificationError, "physical line count differs"):
                fixture.certify(exception=True)

    def test_evalue_difference_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, losat = allowed_residual()
            losat = losat.replace(b"1e-05", b"2e-05", 1)
            fixture.write_pair(EXCEPTION_CASE, ncbi, losat)
            with self.assertRaisesRegex(certification.CertificationError, "unexpected evalue difference"):
                fixture.certify(exception=True)

    def test_bitscore_difference_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, losat = allowed_residual()
            losat = losat.replace(b"20.0\n", b"21.0\n", 1)
            fixture.write_pair(EXCEPTION_CASE, ncbi, losat)
            with self.assertRaisesRegex(certification.CertificationError, "unexpected bitscore difference"):
                fixture.certify(exception=True)

    def test_unexpected_field_difference_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, losat = allowed_residual()
            losat = losat.replace(b"20.0\n", b"20.0\textra\n", 1)
            fixture.write_pair(EXCEPTION_CASE, ncbi, losat)
            with self.assertRaisesRegex(certification.CertificationError, "expected exactly 12 fields"):
                fixture.certify(exception=True)

    def test_expanded_differing_row_footprint_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, losat = allowed_residual()
            fixture.write_pair(
                EXCEPTION_CASE,
                ncbi + tabular_row(201),
                losat + tabular_row(201, gapopen=2),
            )
            with self.assertRaisesRegex(certification.CertificationError, "footprint changed"):
                fixture.certify(exception=True)

    def test_outfmt7_ncbi_program_line_certifies_against_losat_text(self) -> None:
        # AGENTS.md rule 8: LOSAT's output is compared with LOSAT's text of NCBI's
        # (`losat_wording.losat_output_bytes`); NCBI's file is not rewritten.
        rows = [tabular_row(1), tabular_row(21)]
        ncbi = outfmt7(NCBI_PROGRAM_LINE, rows)
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), ["outfmt7"])
            fixture.write_pair("outfmt7", ncbi, outfmt7(LOSAT_PROGRAM_LINE, rows))
            results = fixture.certify()
            ncbi_path, _ = certification.paired_paths(fixture.outputs, "outfmt7")
            on_disk = ncbi_path.read_bytes()
        self.assertEqual([result.classification for result in results], ["EXACT_TEXT"])
        self.assertEqual(on_disk, ncbi)
        self.assertTrue(on_disk.startswith(NCBI_PROGRAM_LINE))

    def test_outfmt7_losat_writing_ncbi_program_line_fails(self) -> None:
        # The mapping is LOSAT's text, not a tolerance: LOSAT writing NCBI's
        # name and version is a difference.
        rows = [tabular_row(1)]
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), ["outfmt7"])
            fixture.write_pair("outfmt7", outfmt7(NCBI_PROGRAM_LINE, rows), outfmt7(NCBI_PROGRAM_LINE, rows))
            with self.assertRaisesRegex(certification.CertificationError, "not byte-exact"):
                fixture.certify()

    def test_outfmt7_row_difference_still_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), ["outfmt7"])
            fixture.write_pair(
                "outfmt7",
                outfmt7(NCBI_PROGRAM_LINE, [tabular_row(1)]),
                outfmt7(LOSAT_PROGRAM_LINE, [tabular_row(1, bitscore="20.1")]),
            )
            with self.assertRaisesRegex(certification.CertificationError, "not byte-exact"):
                fixture.certify()

    def test_outfmt7_declared_exception_case_with_equal_text_is_exact(self) -> None:
        # Equal once NCBI's output is in LOSAT's words: the exception is not consulted.
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, _ = allowed_residual()
            rows = ncbi.removeprefix(b"# exact header\n").splitlines(keepends=True)
            fixture.write_pair(
                EXCEPTION_CASE, outfmt7(NCBI_PROGRAM_LINE, rows), outfmt7(LOSAT_PROGRAM_LINE, rows)
            )
            result = fixture.certify(exception=True)[0]
        self.assertEqual(result.classification, "EXACT_TEXT")
        self.assertIsNone(result.field_diffs)

    def test_outfmt7_declared_residual_passes_with_program_lines(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            fixture.write_pair(EXCEPTION_CASE, *outfmt7_residual())
            result = fixture.certify(exception=True)[0]
        self.assertEqual(result.classification, "SOURCE_UNDETERMINED_ACCEPTED")
        self.assertEqual(
            result.field_diffs,
            {"gapopen": 5, "length": 2, "mismatch": 2, "pident": 2},
        )

    def test_outfmt7_declared_residual_with_other_header_difference_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), [EXCEPTION_CASE], exception=True)
            ncbi, losat = outfmt7_residual()
            losat = losat.replace(b"# Subject: subject\n", b"# Subject: other\n", 1)
            fixture.write_pair(EXCEPTION_CASE, ncbi, losat)
            with self.assertRaisesRegex(certification.CertificationError, "header/formatter difference at line 3"):
                fixture.certify(exception=True)

    def test_missing_case_output_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = CertificationFixture(Path(tmp), ["missing"])
            with self.assertRaisesRegex(certification.CertificationError, "missing paired output"):
                fixture.certify()


if __name__ == "__main__":
    unittest.main()
