#!/usr/bin/env python3
"""Focused tests for the pure-Rust runtime boundary checker.

NCBI references (598d8ae6):
- c++/src/algo/blast/core/blast_hits.c:1379-1381
  Sorts the HSP array with `qsort` using `ScoreCompareHSPs`.
- c++/src/algo/blast/core/link_hsps.c:483-486
  Sorts the TBLASTX HSP list with `qsort` using `s_RevCompareHSPsTbx`.

The tests freeze LOSAT's ownership boundary around those external calls; they
do not reproduce or alter NCBI sorting behavior.
"""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).with_name("check_pure_rust_runtime_boundary.py")
SPEC = importlib.util.spec_from_file_location("pure_rust_boundary", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
boundary = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = boundary
SPEC.loader.exec_module(boundary)


def empty_metadata() -> dict[str, object]:
    return {
        "packages": [{"id": "losat", "name": "losat", "version": "0.1.0", "links": None}],
        "resolve": {"root": "losat", "nodes": [{"id": "losat", "deps": []}]},
    }


def write_fixture(root: Path, production: str, oracle: str = "") -> None:
    source_dir = root / "LOSAT" / "src"
    tests_dir = root / "LOSAT" / "tests"
    source_dir.mkdir(parents=True)
    tests_dir.mkdir(parents=True)
    (source_dir / "lib.rs").write_text(production, encoding="utf-8")
    (tests_dir / "oracle.rs").write_text(oracle, encoding="utf-8")
    (root / "LOSAT" / "Cargo.toml").write_text(
        '[package]\nname = "losat"\nversion = "0.1.0"\nedition = "2021"\n',
        encoding="utf-8",
    )


class PureRustBoundaryCheckerTests(unittest.TestCase):
    def test_imported_abi_and_call_are_detected_but_rust_export_is_classified(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_fixture(
                root,
                """
use std::process::{Command as ProcessRunner};

pub extern "C" fn losat_export() -> i32 { 7 }
unsafe extern "C" {
    fn host_sort();
}
fn invoke_host() {
    unsafe { host_sort(); }
}
fn launch_oracle_in_production() {
    let _ = ProcessRunner::new("blastn");
}
""",
            )
            report = boundary.audit_repository(root, metadata=empty_metadata())

        keys = {finding.key for finding in report.findings}
        self.assertIn(("rust.imported_abi", "LOSAT/src/lib.rs", "host_sort"), keys)
        self.assertIn(
            ("rust.imported_abi_call", "LOSAT/src/lib.rs", "host_sort@invoke_host"), keys
        )
        self.assertIn(
            (
                "rust.production_subprocess",
                "LOSAT/src/lib.rs",
                "Command::new@launch_oracle_in_production",
            ),
            keys,
        )
        self.assertIn(
            "losat_export", {observation.symbol for observation in report.observations}
        )
        self.assertNotIn(
            ("rust.imported_abi", "LOSAT/src/lib.rs", "losat_export"), keys
        )

    def test_comments_and_explicit_test_oracle_code_are_outside_production_findings(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_fixture(
                root,
                """
// NCBI snippet only: unsafe extern "C" { fn qsort(); }
/* std::process::Command::new("blastn"); */
pub fn program_name() -> &'static str { "blastn" }
""",
                'std::process::Command::new("tblastx");\n',
            )
            report = boundary.audit_repository(root, metadata=empty_metadata())

        self.assertEqual(report.findings, [])

    def test_clap_command_builder_is_not_a_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_fixture(
                root,
                """
fn parser() -> clap::Command {
    let _ = clap::builder::Command::new("alone");
    clap::Command::new("losat")
}
fn launch() {
    let _ = std::process::Command::new("blastn");
}
""",
            )
            report = boundary.audit_repository(root, metadata=empty_metadata())

        keys = {finding.key for finding in report.findings}
        self.assertEqual(
            keys, {("rust.production_subprocess", "LOSAT/src/lib.rs", "Command::new@launch")}
        )

    def test_removed_qsort_adapter_names_and_paths_are_zero_state_findings(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_fixture(root, "fn native_qsort_blastn_hsps_by() {}\n")
            obsolete_path = (
                root
                / "LOSAT"
                / "src"
                / "algorithm"
                / "tblastx"
                / "ncbi_qsort.rs"
            )
            obsolete_path.parent.mkdir(parents=True)
            obsolete_path.write_text(
                "pub fn pure_rust_placeholder() {}\n", encoding="utf-8"
            )
            report = boundary.audit_repository(root, metadata=empty_metadata())

        keys = {finding.key for finding in report.findings}
        self.assertIn(
            (
                "rust.obsolete_qsort_adapter",
                "LOSAT/src/lib.rs",
                "native_qsort_blastn_hsps_by",
            ),
            keys,
        )
        self.assertIn(
            (
                "path.obsolete_qsort_adapter",
                "LOSAT/src/algorithm/tblastx/ncbi_qsort.rs",
                "ncbi_qsort.rs",
            ),
            keys,
        )

    def test_project_build_script_is_a_review_signal(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_fixture(root, "pub fn pure_rust() {}\n")
            (root / "LOSAT" / "build.rs").write_text(
                'fn main() { println!("cargo:rerun-if-changed=build.rs"); }\n',
                encoding="utf-8",
            )
            report = boundary.audit_repository(root, metadata=empty_metadata())

        self.assertIn(
            ("build.project_script", "LOSAT/build.rs", "build.rs"),
            {finding.key for finding in report.findings},
        )

    # Only the reviewed script is accepted; an added native route fails.
    def test_reviewed_engine_script_is_exact_and_cannot_hide_added_code(self) -> None:
        source = (Path(__file__).resolve().parents[1] / "build.rs").read_text()
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_fixture(root, "pub fn pure_rust() {}\n")
            script = root / "LOSAT/build.rs"
            script.write_text(source)
            self.assertFalse(boundary._scan_build_scripts(root))
            other = root / "other/build.rs"
            other.parent.mkdir()
            other.write_text(source)
            self.assertTrue(boundary._scan_build_scripts(root))
            other.unlink()
            script.write_text(source + '\nextern "C" { fn blastn(); }\n')
            self.assertTrue(boundary._scan_build_scripts(root))
            script.write_text(source + '\nfn extra() { std::process::Command::new("blastn"); }\n')
            self.assertTrue(boundary._scan_build_scripts(root))
            script.write_text(source + '\nfn extra() { cc::Build::new(); }\n')
            self.assertIn("build.native_code", {f.rule for f in boundary._scan_build_scripts(root)})

    def test_the_reviewed_script_of_the_fuzz_targets_is_exact(self) -> None:
        source = (Path(__file__).resolve().parents[1] / "fuzz/build.rs").read_text()
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            script = root / "LOSAT/fuzz/build.rs"
            script.parent.mkdir(parents=True)
            script.write_text(source)
            self.assertFalse(boundary._scan_build_scripts(root))
            script.write_text(source + "\n")
            self.assertTrue(boundary._scan_build_scripts(root))
            script.unlink()
            (root / "LOSAT/build.rs").write_text(source)  # the pin holds at its own path only
            self.assertTrue(boundary._scan_build_scripts(root))

    def test_renamed_native_dependency_is_detected_with_renamed_direct_call(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_fixture(
                root,
                "fn invoke_host_qsort() { unsafe { host_c::qsort(); } }\n",
            )
            (root / "LOSAT" / "Cargo.toml").write_text(
                """[package]
name = "losat"
version = "0.1.0"
edition = "2021"

[dependencies]
host_c = { package = "libc", version = "0.2" }
""",
                encoding="utf-8",
            )
            report = boundary.audit_repository(root, metadata=empty_metadata())

        self.assertIn(
            (
                "cargo.native_dependency",
                "LOSAT/Cargo.toml",
                "host_c->package=libc@dependencies",
            ),
            {finding.key for finding in report.findings},
        )

    def test_reviewed_libc_call_admits_only_its_call_file_and_dependency(self) -> None:
        path, function, call, dependency = boundary.REVIEWED_LIBC_CALL
        manifest = """[package]
name = "losat"
version = "0.1.0"
edition = "2021"

[target.'cfg(unix)'.dependencies]
libc = { version = "0.2", default-features = false }
"""
        native = ("cargo.native_dependency", "LOSAT/Cargo.toml", dependency)

        def audit(sources: dict[str, str]) -> boundary.AuditReport:
            with tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                write_fixture(root, "")
                (root / "LOSAT" / "Cargo.toml").write_text(manifest, encoding="utf-8")
                for rel, source in sources.items():
                    (root / rel).parent.mkdir(parents=True, exist_ok=True)
                    (root / rel).write_text(source, encoding="utf-8")
                return boundary.audit_repository(root, metadata=empty_metadata())

        reviewed = f"fn {function}() {{\n    unsafe {{\n        {call};\n    }}\n}}\n"
        report = audit({path: reviewed})
        self.assertEqual([], report.findings)
        self.assertIn(
            ("rust.reviewed_libc_call", path, call),
            {(o.kind, o.path, o.symbol) for o in report.observations},
        )
        # Another libc call in the reviewed file, the call twice, the call in another file, or
        # the dependency without the call stays a finding.
        extra = audit({path: reviewed + "fn more() { unsafe { libc::raise(libc::SIGXFSZ); } }\n"})
        self.assertEqual(
            {("rust.libc_call", path, "raise"), ("rust.libc_call", path, "SIGXFSZ")},
            {finding.key for finding in extra.findings},
        )
        with self.assertRaisesRegex(RuntimeError, "not exact"):
            audit({path: reviewed + reviewed.replace(function, "again")})
        moved = audit({"LOSAT/src/other.rs": reviewed})
        self.assertIn(native, {finding.key for finding in moved.findings})
        self.assertIn(("rust.libc_call", "LOSAT/src/other.rs", "signal"), {f.key for f in moved.findings})
        self.assertEqual([native], [finding.key for finding in audit({}).findings])

        def keys(report: boundary.AuditReport) -> set[tuple[str, str, str]]:
            return {finding.key for finding in report.findings}

        # Every other form of libc use stays a finding while the reviewed call is present: an
        # import (braced, glob or renamed), `extern crate`, a spaced path, in another file or in
        # the reviewed file itself.
        other = "LOSAT/src/other.rs"
        bypasses = {
            "use libc::{getpid};\nfn f() { unsafe { getpid(); } }\n": "libc",
            "use libc::*;\nfn f() { unsafe { kill(0, 9); } }\n": "libc",
            "use libc as c;\nfn f() { unsafe { c::getpid(); } }\n": "libc",
            "extern crate libc as c;\nfn f() { unsafe { c::getpid(); } }\n": "libc",
            "fn f() { unsafe { libc :: getpid(); } }\n": "getpid",
            "fn f() { unsafe { ::libc::getpid(); } }\n": "getpid",
        }
        for source, symbol in bypasses.items():
            with self.subTest(source=source):
                self.assertEqual({("rust.libc_call", other, symbol)}, keys(audit({path: reviewed, other: source})))
                self.assertEqual({("rust.libc_call", path, symbol)}, keys(audit({path: reviewed + source})))
        # The call outside its function's body (in another function, after it at module scope,
        # or in the function after a bodiless declaration of its name) or only inside a string
        # literal is not the reviewed call.
        elsewhere = f"fn {function}() {{}}\nfn later() {{\n    for _ in 0..2 {{\n        unsafe {{ {call}; }}\n    }}\n}}\n"
        in_string = f'fn {function}() {{\n    let _ = "{call}";\n}}\n'
        declared = f"trait T {{ fn {function}(); }}\nfn other() {{ unsafe {{ {call}; }} }}\n"
        for source in (reviewed.replace(function, "other"), elsewhere, in_string, declared):
            with self.subTest(source=source):
                report = audit({path: source})
                self.assertIn(native, keys(report))
                self.assertNotIn("rust.reviewed_libc_call", {o.kind for o in report.observations})
                self.assertIn(("rust.libc_call", path, "signal"), keys(report))

    def test_unknown_and_stale_entries_fail_exact_production_inventory(self) -> None:
        finding = boundary.Finding(
            "rust.imported_abi",
            "LOSAT/src/lib.rs",
            "host_sort",
            3,
            "production_native_boundary_candidate",
            "fixture",
        )
        exact = boundary.AllowlistEntry(
            finding.rule,
            finding.path,
            finding.symbol,
            boundary.TEMPORARY_DELEGATION,
        )
        self.assertTrue(boundary.evaluate_findings([finding], [exact]).passed)

        unknown = boundary.evaluate_findings([finding], [])
        self.assertFalse(unknown.passed)
        self.assertEqual(unknown.unexpected, [finding])

        stale_entry = boundary.AllowlistEntry(
            "rust.imported_abi",
            "LOSAT/src/removed.rs",
            "old_sort",
            boundary.TEMPORARY_DELEGATION,
        )
        stale = boundary.evaluate_findings(
            [finding], [exact, stale_entry]
        )
        self.assertFalse(stale.passed)
        self.assertEqual(stale.stale, [stale_entry])
        self.assertEqual(stale.invalid_allowlist, [])

        expanded_finding = boundary.Finding(
            "rust.imported_abi",
            "LOSAT/src/new_adapter.rs",
            "host_sort_2",
            7,
            "production_native_boundary_candidate",
            "fixture",
        )
        expanded_entry = boundary.AllowlistEntry(
            expanded_finding.rule,
            expanded_finding.path,
            expanded_finding.symbol,
            boundary.TEMPORARY_DELEGATION,
        )
        expanded = boundary.evaluate_findings(
            [finding, expanded_finding], [exact, expanded_entry]
        )
        self.assertTrue(expanded.passed)

        finalized = boundary.evaluate_findings(
            [finding], [exact], require_empty_allowlist=True
        )
        self.assertFalse(finalized.passed)
        self.assertEqual(finalized.unexpected, [finding])
        self.assertEqual(len(finalized.invalid_allowlist), 1)

    def test_cargo_links_metadata_uses_separate_exact_review_inventory(self) -> None:
        metadata = {
            "packages": [
                {"id": "losat", "name": "losat", "version": "0.1.0", "links": None},
                {
                    "id": "native-sys",
                    "name": "native-sys",
                    "version": "1.2.3",
                    "links": "native",
                },
            ],
            "resolve": {
                "root": "losat",
                "nodes": [
                    {
                        "id": "losat",
                        "deps": [
                            {
                                "pkg": "native-sys",
                                "dep_kinds": [{"kind": None, "target": None}],
                            }
                        ],
                    },
                    {"id": "native-sys", "deps": []},
                ],
            },
        }
        findings = boundary._scan_cargo_links(metadata)
        self.assertEqual(len(findings), 1)
        finding = findings[0]
        self.assertEqual(finding.rule, "cargo.links_metadata")
        self.assertEqual(finding.classification, "review_required_metadata_not_delegation")
        self.assertFalse(
            boundary.evaluate_findings(
                findings,
                [],
                expected_classification=boundary.REVIEWED_NON_ALGORITHM,
            ).passed
        )

        reviewed = boundary.AllowlistEntry(
            finding.rule,
            finding.path,
            finding.symbol,
            boundary.REVIEWED_NON_ALGORITHM,
        )
        self.assertTrue(
            boundary.evaluate_findings(
                findings,
                [reviewed],
                expected_classification=boundary.REVIEWED_NON_ALGORITHM,
            ).passed
        )

        delegation = boundary.AllowlistEntry(
            finding.rule,
            finding.path,
            finding.symbol,
            boundary.TEMPORARY_DELEGATION,
        )
        self.assertFalse(
            boundary.evaluate_findings(
                findings,
                [delegation],
                expected_classification=boundary.REVIEWED_NON_ALGORITHM,
            ).passed
        )
        self.assertFalse(boundary.evaluate_findings(findings, [reviewed]).passed)

        changed = boundary.Finding(
            finding.rule,
            finding.path,
            "native-sys@1.2.4|links=native|kinds=normal",
            finding.line,
            finding.classification,
            finding.detail,
        )
        changed_evaluation = boundary.evaluate_findings(
            [changed],
            [reviewed],
            expected_classification=boundary.REVIEWED_NON_ALGORITHM,
        )
        self.assertFalse(changed_evaluation.passed)
        self.assertEqual(changed_evaluation.unexpected, [changed])
        self.assertEqual(changed_evaluation.stale, [reviewed])


class RustLiteralBlankingTests(unittest.TestCase):
    def test_lifetimes_are_not_character_literals(self) -> None:
        text = "fn f<'a, 'b>(x: &'a str, y: &'b [&'a u8]) { \"s\" } // c"
        want = "fn f<'a, 'b>(x: &'a str, y: &'b [&'a u8]) { \" \" }     "
        self.assertEqual(boundary._strip_rust_comments(text, blank_strings=True), want)

    def test_a_long_unicode_escape_is_blanked_like_any_character(self) -> None:
        text = "matches!(ch, '\\u{001c}'..='\\u{001f}')"
        want = "matches!(ch, '        '..='        ')"
        self.assertEqual(boundary._strip_rust_comments(text, blank_strings=True), want)
        self.assertEqual(boundary._strip_rust_comments(text), text)


if __name__ == "__main__":
    unittest.main()
