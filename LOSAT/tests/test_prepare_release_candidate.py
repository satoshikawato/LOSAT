#!/usr/bin/env python3
"""Focused tests for the exact-SHA release-candidate handoff (v0.3.0 on)."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import io
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import unittest
from copy import deepcopy
from pathlib import Path
from unittest import mock


MODULE_PATH = Path(__file__).with_name("prepare_release_candidate.py")
SPEC = importlib.util.spec_from_file_location("prepare_release_candidate", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
release = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(release)
sys.path.insert(0, str(MODULE_PATH.parent))
import ci_fast_regressions as fast_regressions  # noqa: E402
import ci_scope  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
WORKFLOW_PATH = REPO_ROOT / ".github/workflows/release-candidate.yml"
VERSION = release.package_version(REPO_ROOT)
CONTRACT_REL = release.contract_path(VERSION)

TARGETS = {
    ("native", "x86_64-unknown-linux-gnu", f"LOSAT-{VERSION}-x86_64-unknown-linux-gnu.tar.gz"),
    ("native", "aarch64-unknown-linux-gnu", f"LOSAT-{VERSION}-aarch64-unknown-linux-gnu.tar.gz"),
    ("native", "x86_64-pc-windows-msvc", f"LOSAT-{VERSION}-x86_64-pc-windows-msvc.zip"),
    ("native", "aarch64-apple-darwin", f"LOSAT-{VERSION}-aarch64-apple-darwin.tar.gz"),
    ("native", "x86_64-apple-darwin", f"LOSAT-{VERSION}-x86_64-apple-darwin.tar.gz"),
    ("wasm", "wasm32-wasip1", f"LOSAT-{VERSION}-wasm32-wasip1.tar.gz"),
    ("wasm", "wasm32-wasip1-threads", f"LOSAT-{VERSION}-wasm32-wasip1-threads.tar.gz"),
    ("source", "source", f"losat-{VERSION}.crate"),
}


def raw_contract() -> dict:
    return json.loads((REPO_ROOT / CONTRACT_REL).read_text(encoding="utf-8"))


def unfilled_contract() -> dict:
    """The repository contract with every lineage field empty, as on dev before a cut. In the
    release documents merged into `main`, and on dev after the `main` -> `dev` sync, the repository
    contract is filled (plan section 7, steps 5 and 6), so a test of the unfilled state empties it here
    instead of reading it as it is."""
    contract = raw_contract()
    lineage = contract["certification_lineage"]
    lineage["candidate_sha"] = ""
    for run in lineage["runs"].values():
        run.update(commit=None, run_id=None, conclusion=None)
    for item in lineage["local_evidence"].values():
        item.update(commit=None, evidence_sha256=None)
    evidence = lineage["ws_evidence"]["J"]
    evidence.update(commit=None, records=dict.fromkeys(evidence["records"]))
    return contract


def filled_contract(candidate_sha: str, *also: str) -> dict:
    """The repository contract with every lineage field filled, as on the cut day, with the evidence of
    `evidence_files(candidate_sha, *also)`."""
    contract = raw_contract()
    lineage = contract["certification_lineage"]
    lineage["candidate_sha"] = candidate_sha
    for label in release.TESTED_RUN_KEYS:
        lineage["runs"][label].update(commit=candidate_sha, run_id=1000 + ord(label), conclusion="success")
    for label, item in lineage["local_evidence"].items():
        manifest = evidence_files(candidate_sha, *also)[item["evidence_manifest"]]
        item.update(commit=candidate_sha, evidence_sha256=hashlib.sha256(manifest.encode()).hexdigest())
    evidence = lineage["ws_evidence"]["J"]
    evidence.update(commit=candidate_sha, records=dict.fromkeys(evidence["records"], J_RECORD))
    return contract


J_RECORD = "docs/evidence/release_v030/J/record.md"


def evidence_files(*commits: str) -> dict[str, str]:
    """The evidence of A, D, E and J, which names the commits that they ran on: path and text."""
    files = {J_RECORD: f"set J at {commits}\n"}
    for label, item in raw_contract()["certification_lineage"]["local_evidence"].items():
        text = f"set {label} at {commits}\n"
        files[item["commit_file"]] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        files[item["evidence_manifest"]] = f"path\tbytes\tsha256\n{item['commit_file']}\t{len(text)}\t{digest}\n"
    return files


def imported(scripts) -> set[Path]:
    """The scripts and every script of LOSAT/tests, scripts/ or their own folder that they import or load by name."""
    found: set[Path] = set()
    pending = [path.resolve() for path in scripts]
    while pending:
        path = pending.pop()
        if path in found:
            continue
        found.add(path)
        names = set(re.findall(r"^\s*(?:import|from)\s+(\w+)", path.read_text(encoding="utf-8"), re.M))
        names |= set(re.findall(r"[\"'/](\w+)\.py[\"']", path.read_text(encoding="utf-8")))
        for folder in (path.parent, REPO_ROOT / "LOSAT/tests", REPO_ROOT / "scripts"):
            pending += [folder / f"{name}.py" for name in names if (folder / f"{name}.py").is_file()]
    return found


def write_version(root: Path, version: str) -> None:
    (root / "LOSAT").mkdir(exist_ok=True)
    (root / "LOSAT/Cargo.toml").write_text(f'[package]\nname = "losat"\nversion = "{version}"\n', encoding="utf-8")


def write_contract(root: Path, contract: dict) -> None:
    write_version(root, VERSION)
    path = root / CONTRACT_REL
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(contract), encoding="utf-8")


def git(root: Path, *args: str) -> str:
    environment = {
        **os.environ,
        "GIT_AUTHOR_NAME": "t",
        "GIT_AUTHOR_EMAIL": "t@example.invalid",
        "GIT_COMMITTER_NAME": "t",
        "GIT_COMMITTER_EMAIL": "t@example.invalid",
    }
    result = subprocess.run(
        ["git", *args], cwd=root, env=environment, capture_output=True, text=True, check=True
    )
    return result.stdout.strip()


def commit_files(root: Path, files: dict[str, str]) -> str:
    for relative, text in files.items():
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    git(root, "add", *files)
    git(root, "commit", "-q", "-m", f"edit {', '.join(files)}")
    return git(root, "rev-parse", "HEAD")


def commit_file(root: Path, relative: str, text: str) -> str:
    return commit_files(root, {relative: text})


class TempRepo:
    """A throw-away git repository with the runtime-input layout of the contract; its branch is `main`."""

    def __init__(self) -> None:
        self._temp = tempfile.TemporaryDirectory()
        self.root = Path(self._temp.name)
        git(self.root, "init", "-q", "-b", "main")
        commit_file(
            self.root,
            "LOSAT/Cargo.toml",
            f'[package]\nname = "losat"\nversion = "{VERSION}"\n',
        )
        commit_file(self.root, "LOSAT/src/lib.rs", "// a comment\nfn runtime() {}\n")
        for script in ("release_source.py", "strip_release_binary.py"):
            commit_file(self.root, f"scripts/{script}", (REPO_ROOT / "scripts" / script).read_text(encoding="utf-8"))
        commit_file(self.root, "LOSAT/tests/fixture.txt", "fixture\n")
        commit_file(self.root, "README.md", "readme\n")
        commit_file(self.root, CONTRACT_REL.as_posix(), json.dumps(unfilled_contract()))
        self.base = git(self.root, "rev-parse", "HEAD")

    def close(self) -> None:
        self._temp.cleanup()

    def release_source(self) -> str:
        """The release source of `main`'s head, checked out as the workflow does."""
        result = subprocess.run(
            [sys.executable, "-I", "scripts/release_source.py", "commit", "main"],
            cwd=self.root, capture_output=True, text=True, check=True,
        )
        git(self.root, "checkout", "-q", "--detach", result.stdout.strip())
        return result.stdout.strip()

    def head(self) -> str:
        return git(self.root, "rev-parse", "HEAD")


class ContractTests(unittest.TestCase):
    def test_contract_has_one_exact_artifact_per_supported_target(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        observed = {
            (item["kind"], item["target"], item["filename"]) for item in contract["artifacts"]
        }
        self.assertEqual(observed, TARGETS)
        self.assertEqual(len(contract["artifacts"]), 8)
        filenames = [item["filename"] for item in contract["artifacts"]]
        self.assertEqual(len(filenames), len(set(filenames)))
        self.assertFalse(any(contract["publication"].values()))
        self.assertFalse(
            contract["binary_hash_policy"]["cross_runner_binary_equality_required"]
        )
        binary_names = {
            item["target"]: item["binary_name"]
            for item in contract["artifacts"]
            if item["kind"] != "source"
        }
        self.assertEqual(binary_names["x86_64-pc-windows-msvc"], "losat.exe")
        self.assertEqual(binary_names["wasm32-wasip1"], "losat.wasm")
        self.assertEqual(binary_names["wasm32-wasip1-threads"], "losat.wasm")
        self.assertEqual(binary_names["aarch64-apple-darwin"], "losat")
        for item in contract["artifacts"]:
            if item["kind"] == "wasm":
                self.assertTrue((REPO_ROOT / item["runner_script"]).is_file())

    def test_wasm_runners_are_serial_and_threaded(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        runners = {
            item["target"]: item["runner_script"]
            for item in contract["artifacts"]
            if item["kind"] == "wasm"
        }
        self.assertEqual(
            runners,
            {
                "wasm32-wasip1": "LOSAT/tests/run_losat_wasi.js",
                "wasm32-wasip1-threads": "LOSAT/tests/run_losat_wasi_threads.js",
            },
        )
        self.assertEqual(
            release.WASM_KIND_BY_TARGET,
            {
                "wasm32-wasip1": "serial-command",
                "wasm32-wasip1-threads": "threaded-command",
            },
        )

    def test_smoke_has_one_case_per_program_with_placeholders(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        smoke = contract["smoke"]
        self.assertEqual(len(smoke), 5)
        self.assertEqual(
            {case["program"] for case in smoke},
            {"blastn", "blastp", "blastx", "tblastn", "tblastx"},
        )
        for case in smoke:
            arguments = case["arguments"]
            self.assertEqual(arguments[0], case["program"])
            for placeholder in ("{query}", "{subject}", "{output}"):
                self.assertEqual(arguments.count(placeholder), 1)
            self.assertEqual(arguments[arguments.index("-num_threads") + 1], "1")
            self.assertRegex(case["expected_output_sha256"], r"^[0-9a-f]{64}$")
            self.assertTrue((REPO_ROOT / case["query"]).is_file(), case["query"])
            self.assertTrue((REPO_ROOT / case["subject"]).is_file(), case["subject"])
            # outfmt 6 or 8 only: outfmt 0 and 7 print the -subject path.
            self.assertIn(arguments[arguments.index("-outfmt") + 1], {"6", "8"})

    def test_contract_toolchain(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        toolchain = contract["cert_toolchain"]
        self.assertEqual(toolchain["rust"], "1.92.0")
        self.assertEqual(toolchain["cargo"], "1.92.0")
        self.assertEqual(toolchain["node"], "24.21.0")
        self.assertEqual(toolchain["profile"], "release")
        self.assertTrue(toolchain["locked"])
        self.assertEqual(set(toolchain["output_affecting_environment"]), set(release.OUTPUT_ENV_KEYS))
        self.assertTrue(all(v == "" for v in toolchain["output_affecting_environment"].values()))
        # RUSTUP_TOOLCHAIN hides a difference between this file and the contract from the assembler.
        channel = tomllib.loads((REPO_ROOT / "rust-toolchain.toml").read_text(encoding="utf-8"))["toolchain"]["channel"]
        self.assertEqual(channel, toolchain["rust"])
        # rustup must not add the components of rust-toolchain.toml in the middle of a build.
        self.assertIn(f"\n  RUSTUP_TOOLCHAIN: {toolchain['rust']}\n", WORKFLOW_PATH.read_text(encoding="utf-8"))

    def test_linux_archives_are_built_for_glibc_2_17(self) -> None:
        workflow = WORKFLOW_PATH.read_text(encoding="utf-8")
        requirements = (REPO_ROOT / ".github/requirements-zig.txt").read_text(encoding="utf-8")
        self.assertIn("--require-hashes --only-binary=:all: -r .github/requirements-zig.txt", workflow)
        for item in release.load_contract(REPO_ROOT)["artifacts"]:
            if not item["target"].endswith("-linux-gnu"):
                self.assertNotIn("zigbuild", item["build_command"])
                continue
            self.assertEqual(
                item["build_command"],
                "CARGO_PROFILE_RELEASE_STRIP=none cargo zigbuild --release --bin losat --locked "
                f"--target {item['target']}.{item['glibc']}",
            )
            self.assertIn(f'cargo zigbuild --release --bin losat --locked --target "$TARGET_TRIPLE.{item["glibc"]}"', workflow)
            for tool, version in item["build_tools"].items():
                self.assertIn(f"{tool}=={version} \\\n    --hash=sha256:", requirements)

    def test_lineage_in_the_repository(self) -> None:
        # Unfilled on dev before a cut; filled on main and on dev after the sync (plan, "Order").
        lineage = release.load_contract(REPO_ROOT)["certification_lineage"]
        self.assertRegex(lineage["candidate_sha"], r"^(|[0-9a-f]{40})$")
        # The whole repository, so that a file that nobody thought of counts; what is left out is named.
        self.assertEqual(lineage["runtime_input_paths"], ["."])
        # The evidence of the release comes after the tests.
        evidence = f"docs/evidence/release_v{VERSION.replace('.', '')}"
        self.assertIn(evidence, lineage["runtime_input_excludes"])
        for item in lineage["local_evidence"].values():
            for key in ("evidence_manifest", "commit_file"):
                self.assertTrue(item[key].startswith(f"{evidence}/"), item[key])
        for path in (*lineage["runtime_input_excludes"], *lineage["runtime_input_documents"]):
            if path != evidence:
                self.assertTrue((REPO_ROOT / path).exists(), path)
        for item in lineage["unread"]:
            for path in item["paths"]:
                self.assertTrue(next(REPO_ROOT.glob(path), None), path)

    def test_what_ci_calls_an_input_is_a_runtime_input(self) -> None:
        """The paths for which ci.yml runs the output regressions of every program or the Rust tests are not left out."""
        lineage = release.load_contract(REPO_ROOT)["certification_lineage"]
        names = subprocess.run(
            ["git", "ls-files", "rust-toolchain.toml", "docs/evidence", "LOSAT/src", "LOSAT/examples", "LOSAT/build.rs",
             "LOSAT/build", "LOSAT/.cargo", "LOSAT/Cargo.toml", "LOSAT/Cargo.lock", "LOSAT/tests/*.py"],
            cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout.splitlines()
        dependents = fast_regressions.program_dependents()  # once, not for each of the names
        with mock.patch.object(fast_regressions, "program_dependents", return_value=dependents):
            regressions = [name for name in names
                           if fast_regressions.select_programs([name]) == set(fast_regressions.PROGRAMS)]
        self.assertIn("docs/evidence/losat_web_e1a/baseline/hashes.tsv", regressions)
        inputs = [*regressions, *ci_scope.READ_MARKDOWN, *(f"{path}x.ts" for path in ci_scope.UNIT_TEST_INPUTS),
                  *(f"{path}x/x.tsv" for path in ci_scope.TEST_DATA)]
        tools = {name for name in lineage["runtime_input_excludes"] if name.endswith("release_candidate.py")
                 or name.endswith("release_archive.py")}
        for name in inputs:
            left_out = [path for path in lineage["runtime_input_excludes"] if name == path or name.startswith(f"{path}/")]
            self.assertTrue(not left_out or name in tools or name in lineage["runtime_input_documents"], (name, left_out))

    def test_no_set_reads_what_the_contract_calls_unread(self) -> None:
        """The scripts of a set and what they import are none of its unread files. (Which data files a script opens is not
        seen here: the v0.3.0 plan's review traced D, E and F.)"""
        tools = {
            "A": ["LOSAT/tests/certify_integrated_runtime_v010.py"],
            "B": ["LOSAT/tests/certify_platform_native_v010.py"],
            "D": ["docs/evidence/losat_web_e2a/run_oracle.py", "docs/evidence/losat_web_e2a/check_losat.py"],
            "E": ["LOSAT/tests/db_search_fixtures.py"],
            "F": ["LOSAT/tests/ci_fast_regressions.py"],
            "G": [
                "LOSAT/tests/build_wasi_artifacts.py", "LOSAT/tests/check_wasm_threading.py",
                "LOSAT/tests/check_wasm_threading_regressions.py", "LOSAT/tests/check_tblastx_thread_thresholds.py",
            ],
        }
        unread = release.load_contract(REPO_ROOT)["certification_lineage"]["unread"]
        # J measures the program on inputs outside the repository, and C and H run the Rust tests: no script here.
        self.assertEqual({label for item in unread for label in item["sets"]}, {*tools, "C", "H", "J"})
        self.assertEqual([item["paths"] for item in unread if {"C", "H"} & set(item["sets"])], [["LOSAT/fuzz/**"]])
        for label, roots in tools.items():
            read = imported(REPO_ROOT / root for root in roots)
            for item in unread:
                if label not in item["sets"]:
                    continue
                for pattern in item["paths"]:
                    files = {path.resolve() for path in REPO_ROOT.glob(pattern)}
                    self.assertFalse(files & read, f"set {label}: {pattern}")

    def test_platform_claims_reference_contract_artifacts(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        claims = contract["platform_claims"]
        for claim in claims:
            index = claim["artifact_index"]
            if index is not None:
                self.assertTrue(1 <= index <= 7)
            self.assertTrue(claim["wording"])
        self.assertEqual(
            {claim["claim"] for claim in claims}, {"certified", "supported"}
        )

    def test_public_wording_has_no_certification_words(self) -> None:
        # The wording strings are copied into the handoff's public "Platform claims" table.
        # Internal keys (`claim`: "certified") stay; the public words follow README.md.
        claims = release.load_contract(REPO_ROOT)["platform_claims"]
        for claim in claims:
            for word in ("certified", "certification", "verified"):
                self.assertNotIn(word, claim["wording"].lower(), claim["platform"])
            if claim["claim"] == "certified":
                self.assertTrue(
                    claim["wording"].startswith(
                        "Supported: matches NCBI BLAST+ 2.17.0 on the release test set"
                    ),
                    claim["platform"],
                )
            if claim["claim"] == "supported":
                self.assertEqual(
                    claim["wording"],
                    "Supported: tested in CI, "
                    + ("the same output as the losat command" if claim["platform"].startswith("Web GUI")
                       else "outside the release's NCBI parity claim"),
                )

    def test_load_contract_rejects_changed_contracts(self) -> None:
        def mutate_release(c: dict) -> None:
            c["release"] = "v0.1.0"

        def mutate_version(c: dict) -> None:
            c["package_version"] = "0.1.0"

        def mutate_schema(c: dict) -> None:
            c["schema_version"] = 1

        def drop_artifact(c: dict) -> None:
            c["artifacts"].pop()

        def duplicate_filename(c: dict) -> None:
            c["artifacts"][1]["filename"] = c["artifacts"][0]["filename"]

        def swap_target(c: dict) -> None:
            c["artifacts"][1]["target"] = "x86_64-unknown-linux-gnu"

        def missing_runner(c: dict) -> None:
            del c["artifacts"][5]["runner_script"]

        def equality_required(c: dict) -> None:
            c["binary_hash_policy"]["cross_runner_binary_equality_required"] = True

        def drop_smoke(c: dict) -> None:
            c["smoke"].pop()

        def duplicate_program(c: dict) -> None:
            c["smoke"][1]["program"] = "blastn"
            c["smoke"][1]["arguments"][0] = "blastn"

        def missing_placeholder(c: dict) -> None:
            c["smoke"][2]["arguments"].remove("{output}")

        def many_threads(c: dict) -> None:
            arguments = c["smoke"][0]["arguments"]
            arguments[arguments.index("-num_threads") + 1] = "4"

        def published(c: dict) -> None:
            c["publication"]["tag_created"] = True

        def no_g_run(c: dict) -> None:
            c["certification_lineage"]["runs"].pop("G")

        def unknown_set(c: dict) -> None:
            c["certification_lineage"]["unread"][0]["sets"].append("K")

        cases = {
            "release": (mutate_release, "is not of version"),
            "version": (mutate_version, "is not of version"),
            "schema": (mutate_schema, "unsupported RC contract schema"),
            "count": (drop_artifact, "exactly 8 artifacts"),
            "filename": (duplicate_filename, "unique and non-empty"),
            "target": (swap_target, "one per release target"),
            "runner": (missing_runner, "runner_script"),
            "equality": (equality_required, "cross-runner equality"),
            "smoke-count": (drop_smoke, "five smoke cases"),
            "smoke-program": (duplicate_program, "each of the five programs"),
            "placeholder": (missing_placeholder, r"\{output\}"),
            "threads": (many_threads, "-num_threads 1"),
            "publication": (published, "publication flags"),
            "g-run": (no_g_run, "runs must be B, C, F, G, H, I"),
            "unread": (unknown_set, "unread paths"),
        }
        for name, (mutate, message) in cases.items():
            with self.subTest(name), tempfile.TemporaryDirectory() as temp_dir:
                contract = raw_contract()
                mutate(contract)
                write_contract(Path(temp_dir), contract)
                with self.assertRaisesRegex(release.ReleaseFailure, message):
                    release.load_contract(Path(temp_dir))

    def test_a_filename_of_another_version_is_refused(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            contract = raw_contract()
            contract["artifacts"][0]["filename"] = "LOSAT-0.2.0-x86_64-unknown-linux-gnu.tar.gz"
            write_contract(Path(temp_dir), contract)
            with self.assertRaisesRegex(release.ReleaseFailure, "must name version"):
                release.load_contract(Path(temp_dir))


class LineageTests(unittest.TestCase):
    """C, then documents (R), then the release source of R (S), which is what `validate` checks."""

    def setUp(self) -> None:
        self.repo = TempRepo()
        self.addCleanup(self.repo.close)
        self.tested = self.repo.head()
        self.recorded = commit_files(self.repo.root, evidence_files(self.tested))

    def commit(self, relative: str, text: str) -> str:
        git(self.repo.root, "checkout", "-q", "main")
        return commit_file(self.repo.root, relative, text)

    def validate(self, contract: dict, **kwargs: object) -> bool:
        return release.validate_candidate(self.repo.root, self.repo.release_source(), contract, **kwargs)

    def refuses(self, message: str, contract: dict) -> None:
        with self.assertRaisesRegex(release.ReleaseFailure, message):
            self.validate(contract)

    def test_accepts_the_release_source_of_the_tested_commit(self) -> None:
        self.assertTrue(self.validate(filled_contract(self.tested)))

    def test_accepts_document_and_tool_changes_after_the_tested_commit(self) -> None:
        self.commit("README.md", "new readme\n")
        self.commit("docs/release/v0.3.0.md", "record\n")
        for name in raw_contract()["certification_lineage"]["runtime_input_excludes"]:
            if name.endswith(".py") or name.endswith(".md"):
                self.commit(name, "# tooling only\n")
        self.assertTrue(self.validate(filled_contract(self.tested)))

    def test_accepts_an_advisory_fix_outside_losats_own_dependencies(self) -> None:
        for name in ("python/Cargo.lock", "web/adapter/Cargo.lock", "THIRD_PARTY_LICENSES", "python/THIRD_PARTY_LICENSES",
                     "web/package-lock.json", "web/deploy/package-lock.json", "python/tests/requirements.txt"):
            self.commit(name, "fixed\n")
        self.assertTrue(self.validate(filled_contract(self.tested)))
        self.commit("LOSAT/Cargo.lock", "fixed\n")
        self.refuses("changes runtime inputs after the tested commit: LOSAT/Cargo.lock", filled_contract(self.tested))

    def test_refuses_a_commit_that_is_no_release_source(self) -> None:
        head = self.commit("README.md", "new readme\n")
        with self.assertRaisesRegex(release.ReleaseFailure, "not a release source"):
            release.validate_candidate(self.repo.root, head, filled_contract(self.tested))

    def test_refuses_a_runtime_input_changed_after_the_tested_commit(self) -> None:
        for relative in ("LOSAT/src/lib.rs", "LOSAT/tests/fixture.txt", "LOSAT/tests/notes.md"):
            with self.subTest(relative):
                self.commit(relative, "// changed\n")
                self.refuses(f"changes runtime inputs after the tested commit: {relative}", filled_contract(self.tested))
                git(self.repo.root, "checkout", "-q", "main")
                git(self.repo.root, "reset", "-q", "--hard", self.recorded)

    def test_refuses_an_unfilled_tested_commit(self) -> None:
        for value in ("", "abc", "A" * 40, None):
            with self.subTest(value=value):
                contract = filled_contract(self.tested)
                contract["certification_lineage"]["candidate_sha"] = value
                self.refuses("contract not filled", contract)

    def test_refuses_a_tested_commit_that_is_no_ancestor(self) -> None:
        git(self.repo.root, "checkout", "-q", "-b", "other")
        other = commit_file(self.repo.root, "README.md", "other branch\n")
        self.commit("README.md", "main branch\n")
        self.refuses("does not descend", filled_contract(other))

    def test_refuses_another_head_or_version(self) -> None:
        contract = filled_contract(self.tested)
        with self.assertRaisesRegex(release.ReleaseFailure, "candidate SHA mismatch"):
            release.validate_candidate(self.repo.root, "a" * 40, contract)
        self.commit("LOSAT/Cargo.toml", '[package]\nname = "losat"\nversion = "0.1.0"\n')
        self.refuses("package version", contract)

    def test_a_set_stays_valid_while_what_it_reads_is_unchanged(self) -> None:
        """A fix makes a new tested commit: only the sets that read the changed files run again (the rest keep theirs)."""
        def kept(relative: str) -> set[str]:
            after = self.commit(relative, "changed\n")
            commit_files(self.repo.root, evidence_files(after, self.tested))
            source = self.repo.release_source()
            valid = set()
            for label in release.SET_KEYS:
                contract = filled_contract(after, self.tested)
                lineage = contract["certification_lineage"]
                sets = {**lineage["runs"], **lineage["local_evidence"], **lineage["ws_evidence"]}
                sets[label]["commit"] = self.tested
                try:
                    with mock.patch.object(release, "released_commit", return_value=after):
                        release.validate_candidate(self.repo.root, source, contract)
                    valid.add(label)
                except release.ReleaseFailure as error:
                    self.assertRegex(str(error), f"set {label} must run again.*{re.escape(relative)}")
            git(self.repo.root, "checkout", "-q", "main")
            git(self.repo.root, "reset", "-q", "--hard", self.recorded)
            return valid

        for relative, expected in (
            ("LOSAT/src/lib.rs", ""),
            ("LOSAT/Cargo.lock", ""),
            ("LOSAT/tests/fasta/q.fa", "J"),
            ("LOSAT/tests/new_suite.rs", "ABDEFGJ"),
            ("LOSAT/tests/suites/cases.rs", "ABDEFGJ"),
            ("LOSAT/tests/test_tool.py", "ABDEFJ"),
            ("LOSAT/tests/db_search_manifest/psiblast.tsv", "ABDJ"),
            ("LOSAT/tests/db_search_fixtures.py", "J"),
            ("docs/release/v0.3.0.md", "ABCDEFGHJ"),
            ("docs/manual/src/platforms.md", "ABCDEFGHJ"),
            ("docs/manual/src/refusals.md", "ABDEFJ"),
            ("docs/evidence/losat_web_e1a/baseline/hashes.tsv", "J"),
            ("docs/evidence/losat_web_e2a/check_losat.py", "J"),
            ("rust-toolchain.toml", ""),
            ("LOSAT/examples/library_command_line.rs", "ABDEFJ"),
            ("web/app/src/main.ts", "ABDEFJ"),
            (".gitattributes", ""),
            ("LOSAT/fuzz/build.rs", "BCDEFGHJ"),
            ("LOSAT/fuzz/Cargo.lock", "ABCDEFGHJ"),
            ("THIRD_PARTY_NOTICES", ""),
            ("packaging/bioconda/meta.yaml.template", "ABDEFGJ"),
            ("packaging/pypi/README.md", "ABCDEFGHJ"),
            ("web/package-lock.json", "ABCDEFGHJ"),
            ("a_new_folder/file.txt", ""),
            (".github/workflows/nightly.yml", "ABCDEGHJ"),
            (".github/workflows/auto-merge.yml", "ABCDEFGHJ"),
        ):
            with self.subTest(relative):
                self.assertEqual("".join(sorted(kept(relative))), expected)

    def test_refuses_a_set_without_a_commit_of_the_lineage(self) -> None:
        git(self.repo.root, "checkout", "-q", "-b", "other")
        other = commit_file(self.repo.root, "README.md", "other branch\n")
        git(self.repo.root, "checkout", "-q", "main")
        for commit, message in ((None, "set F names no commit"), (other, "which is no ancestor of")):
            contract = filled_contract(self.tested)
            contract["certification_lineage"]["runs"]["F"]["commit"] = commit
            self.refuses(message, contract)

    def test_accepts_a_set_on_another_commit_with_the_same_files(self) -> None:
        """A run of the promotion's pull request may stand on a merge commit that holds C's files."""
        git(self.repo.root, "checkout", "-q", "--detach", self.tested)
        git(self.repo.root, "commit", "-q", "--allow-empty", "-m", "the same files")
        same = self.repo.head()
        git(self.repo.root, "checkout", "-q", "main")
        git(self.repo.root, "reset", "-q", "--hard", self.recorded)
        contract = filled_contract(self.tested)
        contract["certification_lineage"]["runs"]["H"]["commit"] = same
        self.assertTrue(self.validate(contract))

    def test_refuses_rules_changed_after_the_tested_commit(self) -> None:
        def exclude(c: dict) -> None:
            c["certification_lineage"]["runtime_input_excludes"].append("LOSAT/src/lib.rs")

        def unread(c: dict) -> None:
            c["certification_lineage"]["unread"][0]["sets"].append("H")

        def smoke(c: dict) -> None:
            c["smoke"][0]["expected_output_sha256"] = "1" * 64

        for change, name in ((exclude, "runtime_input_excludes"), (unread, "unread"), (smoke, "smoke")):
            with self.subTest(name):
                contract = filled_contract(self.tested)
                change(contract)
                self.refuses(f"rules changed after the tested commit .*: {name}$", contract)

    def test_refuses_evidence_that_is_not_what_the_contract_says(self) -> None:
        def contract() -> dict:
            return filled_contract(self.tested)

        wrong = contract()
        wrong["certification_lineage"]["local_evidence"]["A"]["evidence_sha256"] = "0" * 64
        self.refuses("local evidence A: .* is not the file of evidence_sha256", wrong)
        wrong = contract()
        wrong["certification_lineage"]["ws_evidence"]["J"]["records"]["memory_against_ncbi"] = "TODO"
        self.refuses("ws evidence J memory_against_ncbi: the record is no file", wrong)
        local = contract()["certification_lineage"]["local_evidence"]
        self.commit(local["D"]["commit_file"], "another log")
        self.refuses("local evidence D: .* differs from its manifest", contract())
        self.commit(local["D"]["commit_file"], evidence_files(self.tested)[local["D"]["commit_file"]])
        for manifest, message in (
            ("TODO\n", "lists no file"),
            (evidence_files(self.tested)[local["D"]["evidence_manifest"]], "does not list docs/.*/E/README.md"),
        ):
            with self.subTest(message):
                self.commit(local["E"]["evidence_manifest"], manifest)
                wrong = contract()
                wrong["certification_lineage"]["local_evidence"]["E"]["evidence_sha256"] = hashlib.sha256(
                    manifest.encode()).hexdigest()
                self.refuses(f"local evidence E: .* {message}", wrong)

    def test_refuses_the_evidence_of_another_commit(self) -> None:
        """After a fix, the new commit in the contract with the evidence of the run before it."""
        after = self.commit("LOSAT/src/lib.rs", "// a fix\nfn runtime() {}\n")
        new = evidence_files(after)
        local = raw_contract()["certification_lineage"]["local_evidence"]
        paths = {label: (item["commit_file"], item["evidence_manifest"]) for label, item in local.items()}
        for label, names in {**paths, "J": (J_RECORD,)}.items():
            with self.subTest(label):
                old = evidence_files(self.tested)
                git(self.repo.root, "checkout", "-q", "main")
                git(self.repo.root, "reset", "-q", "--hard", after)
                commit_files(self.repo.root, {**new, **{name: old[name] for name in names}})
                contract = filled_contract(after)
                if label in local:
                    digest = hashlib.sha256(old[local[label]["evidence_manifest"]].encode()).hexdigest()
                    contract["certification_lineage"]["local_evidence"][label]["evidence_sha256"] = digest
                self.refuses(f"evidence {label}.* does not name the set's commit {after}", contract)

    def test_runs_are_compared_with_github(self) -> None:
        contract = filled_contract(self.tested)
        runs = contract["certification_lineage"]["runs"]

        def github(label: str | None = None, *, jobs: dict | None = None, steps: dict | None = None, **change: object):
            """GitHub's answers: every run as wanted, but for the changes of the run `label`."""
            def fetch(path: str) -> dict:
                found = next(key for key in release.TESTED_RUN_KEYS if f"/{runs[key]['run_id']}" in path)
                if path.endswith("/jobs?per_page=100"):
                    ends = dict.fromkeys(runs[found]["jobs"], "success") | {"another job": "skipped"}
                    done = dict.fromkeys(runs[found].get("steps", []), "success") | {"another step": "skipped"}
                    if found == label:
                        ends, done = ends | (jobs or {}), done | (steps or {})
                    return {"jobs": [
                        {"name": name, "conclusion": end, "steps": [{"name": s, "conclusion": e} for s, e in done.items()]}
                        for name, end in ends.items() if end
                    ]}
                # The nightly run failed in another job than the one that is set F.
                answer = {"path": f".github/workflows/{runs[found]['workflow']}", "head_sha": self.tested,
                          "conclusion": "failure" if found == "F" else "success"}
                return {**answer, **change} if found == label else answer
            return fetch

        self.assertEqual(len(release.check_runs(contract, "o/n", github())), len(release.TESTED_RUN_KEYS))
        refused = [
            ("run B .* is a run of .github/workflows/ci.yml", github("B", path=".github/workflows/ci.yml")),
            ("run C .* ran on a{40}, not on", github("C", head_sha="a" * 40)),
            ("run H .* the run ended with cancelled", github("H", conclusion="cancelled")),
            ("run G .* step Install .* ended with skipped",
             github("G", steps={"Install optional serial compatibility target": "skipped"})),
        ]
        # A run that skipped the deciding job, or that does not have it, ends with success too.
        for label in release.TESTED_RUN_KEYS:
            for job in runs[label]["jobs"]:
                for end, words in (("skipped", "skipped"), ("failure", "failure"), (None, "nothing")):
                    refused.append((f"run {label} .* job {re.escape(job)} ended with {words}", github(label, jobs={job: end})))
        for message, fetch in refused:
            with self.subTest(message), self.assertRaisesRegex(release.ReleaseFailure, message):
                release.check_runs(contract, "o/n", fetch)

    def test_the_deciding_jobs_are_those_of_the_workflows(self) -> None:
        """Each name stands in its workflow; the names that a matrix makes are made here again."""
        runs = raw_contract()["certification_lineage"]["runs"]
        shards = {f"cargo test ({part} 1/{shards})" for part, shards in ci_scope.SHARDS.items()}
        self.assertEqual(set(runs["H"]["jobs"]), shards)
        for label in release.TESTED_RUN_KEYS:
            text = (REPO_ROOT / ".github/workflows" / runs[label]["workflow"]).read_text(encoding="utf-8")
            for name in [*runs[label]["jobs"], *runs[label].get("steps", [])]:
                with self.subTest(f"{label}: {name}"):
                    platform = re.fullmatch(r"(outputs|cargo test) \((macos-x64)( rest)?\)", name)
                    if label == "H":
                        self.assertIn("name: cargo test (${{ matrix.part }} ${{ matrix.shard }}/${{ matrix.shards }})\n", text)
                    elif platform:
                        part = " ${{ matrix.part }}" if platform[3] else ""
                        self.assertIn(f"name: {platform[1]} (${{{{ matrix.id }}}}{part})\n", text)
                        self.assertIn(platform[2], text)
                    else:
                        self.assertRegex(text, rf"(?m)^ *(- )?name: {re.escape(name)}$|^  {re.escape(name)}:$")

    def test_refuses_missing_or_failed_runs(self) -> None:
        cases = [(label, {"run_id": None}) for label in release.TESTED_RUN_KEYS]
        cases += [("F", {"conclusion": "failure"}), ("G", {"conclusion": "cancelled"}), ("B", {"run_id": 0}), ("C", {"run_id": True})]
        for label, change in cases:
            with self.subTest(label=label, change=change):
                contract = filled_contract(self.tested)
                contract["certification_lineage"]["runs"][label].update(change)
                self.refuses("run ", contract)

    def test_run_i_may_be_unrecorded(self) -> None:
        contract = filled_contract(self.tested)
        contract["certification_lineage"]["runs"]["I"].update(commit=None, run_id=None, conclusion=None)
        self.assertTrue(self.validate(contract))

    def test_refuses_missing_evidence(self) -> None:
        contract = filled_contract(self.tested)
        contract["certification_lineage"]["local_evidence"]["D"]["evidence_sha256"] = None
        self.refuses("local evidence D", contract)
        contract = filled_contract(self.tested)
        contract["certification_lineage"]["ws_evidence"]["J"]["records"]["memory_against_ncbi"] = None
        self.refuses("ws evidence J memory_against_ncbi", contract)

    def test_unfilled_lineage_flag_skips_lineage_and_warns(self) -> None:
        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("GITHUB_ACTIONS", None)
            with mock.patch("sys.stderr", new_callable=io.StringIO) as stderr:
                checked = release.validate_candidate(
                    self.repo.root, self.recorded, unfilled_contract(), allow_unfilled_lineage=True
                )
            self.assertFalse(checked)
            self.assertIn("NOT checked", stderr.getvalue())
            with self.assertRaisesRegex(release.ReleaseFailure, "candidate SHA mismatch"):
                release.validate_candidate(self.repo.root, "c" * 40, unfilled_contract(), allow_unfilled_lineage=True)

    def test_unfilled_lineage_flag_is_refused_under_github_actions(self) -> None:
        with mock.patch.dict(os.environ, {"GITHUB_ACTIONS": "true"}):
            with self.assertRaisesRegex(release.ReleaseFailure, "GITHUB_ACTIONS"):
                self.validate(unfilled_contract(), allow_unfilled_lineage=True)

    def test_unfilled_contract_fails_without_the_flag(self) -> None:
        self.refuses("contract not filled", unfilled_contract())


class ArchiveTests(unittest.TestCase):
    def test_tar_and_zip_assembly_are_deterministic(self) -> None:
        entries = [
            (f"LOSAT-{VERSION}-test/losat", b"binary\0bytes", 0o755),
            (f"LOSAT-{VERSION}-test/README.md", b"readme\n", 0o644),
        ]
        self.assertEqual(
            hashlib.sha256(release.tar_bytes(entries)).digest(),
            hashlib.sha256(release.tar_bytes(reversed(entries))).digest(),
        )
        self.assertEqual(
            hashlib.sha256(release.zip_bytes(entries)).digest(),
            hashlib.sha256(release.zip_bytes(reversed(entries))).digest(),
        )

    def test_archive_extraction_rejects_path_escape(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            archive = root / "unsafe.tar.gz"
            with tarfile.open(archive, "w:gz") as handle:
                info = tarfile.TarInfo(f"LOSAT-{VERSION}-test/../outside")
                data = b"unsafe"
                info.size = len(data)
                handle.addfile(info, io.BytesIO(data))
            with self.assertRaisesRegex(release.ReleaseFailure, "unsafe archive member"):
                release.extract_archive(archive, root / "extract", f"LOSAT-{VERSION}-test")

    def test_binary_architecture_recognizes_supported_headers(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            for machine, expected in ((62, "x86_64"), (183, "arm64")):
                elf = bytearray(64)
                elf[:6] = b"\x7fELF\x02\x01"
                elf[18:20] = machine.to_bytes(2, "little")
                path = root / f"elf-{machine}"
                path.write_bytes(elf)
                self.assertEqual(release.binary_architecture(path), expected)

            pe = bytearray(128)
            pe[:2] = b"MZ"
            pe[60:64] = (80).to_bytes(4, "little")
            pe[80:84] = b"PE\0\0"
            pe[84:86] = (0x8664).to_bytes(2, "little")
            pe_path = root / "pe.exe"
            pe_path.write_bytes(pe)
            self.assertEqual(release.binary_architecture(pe_path), "x86_64")

            macho = bytearray(32)
            macho[:4] = b"\xcf\xfa\xed\xfe"
            macho[4:8] = (0x0100000C).to_bytes(4, "little")
            macho_path = root / "macho"
            macho_path.write_bytes(macho)
            self.assertEqual(release.binary_architecture(macho_path), "arm64")

            macho[4:8] = (0x01000007).to_bytes(4, "little")
            macho_path.write_bytes(macho)
            self.assertEqual(release.binary_architecture(macho_path), "x86_64")

            macho[:4] = b"\xfe\xed\xfa\xcf"
            macho[4:8] = (0x01000007).to_bytes(4, "big")
            macho_path.write_bytes(macho)
            self.assertEqual(release.binary_architecture(macho_path), "x86_64")

    def test_expected_architecture_covers_all_native_targets(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        observed = {
            item["target"]: release.expected_architecture(item["target"])
            for item in contract["artifacts"]
            if item["kind"] == "native"
        }
        self.assertEqual(observed["aarch64-unknown-linux-gnu"], "arm64")
        self.assertEqual(observed["aarch64-apple-darwin"], "arm64")
        self.assertEqual(observed["x86_64-pc-windows-msvc"], "x86_64")
        self.assertEqual(observed["x86_64-apple-darwin"], "x86_64")

    def test_source_crate_rejects_generated_content(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            crate = Path(temp_dir) / f"losat-{VERSION}.crate"
            with tarfile.open(crate, "w:gz") as handle:
                for name in (
                    f"losat-{VERSION}/Cargo.toml",
                    f"losat-{VERSION}/Cargo.lock",
                    f"losat-{VERSION}/README.md",
                    f"losat-{VERSION}/target/debug/losat",
                ):
                    data = (
                        b'[package]\nname = "losat"\nversion = "0.2.0"\nlicense = "MIT"\n'
                        if name.endswith("Cargo.toml")
                        else b"fixture"
                    )
                    info = tarfile.TarInfo(name)
                    info.size = len(data)
                    info.mode = 0o644
                    handle.addfile(info, io.BytesIO(data))
            with self.assertRaisesRegex(release.ReleaseFailure, "generated/scratch"):
                release.crate_members(crate, f"losat-{VERSION}")

    def test_source_crate_requires_license_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            crate = Path(temp_dir) / "LOSAT-0.1.0.crate"
            with tarfile.open(crate, "w:gz") as handle:
                contents = {
                    "LOSAT-0.1.0/Cargo.toml": (
                        b'[package]\nname = "LOSAT"\nversion = "0.1.0"\n'
                    ),
                    "LOSAT-0.1.0/Cargo.lock": b"fixture",
                    "LOSAT-0.1.0/README.md": b"fixture",
                }
                for name, data in contents.items():
                    info = tarfile.TarInfo(name)
                    info.size = len(data)
                    info.mode = 0o644
                    handle.addfile(info, io.BytesIO(data))
            with self.assertRaisesRegex(release.ReleaseFailure, "license metadata"):
                release.crate_members(crate, "LOSAT-0.1.0")


class SmokeTests(unittest.TestCase):
    def fake_runner(self, contract: dict, commands: list[list[str]]):
        by_program = {case["program"]: case for case in contract["smoke"]}

        def fake_run_capture(command, cwd, *, clean_losat_environment=False):
            del cwd
            assert clean_losat_environment
            commands.append(list(command))
            program = next(item for item in command if item in by_program)
            Path(command[command.index("-out") + 1]).write_bytes(
                f"output-of-{program}\n".encode()
            )
            return subprocess.CompletedProcess(command, 0, "", "")

        return fake_run_capture

    def contract_for_fake_outputs(self) -> dict:
        contract = deepcopy(release.load_contract(REPO_ROOT))
        for case in contract["smoke"]:
            case["expected_output_sha256"] = hashlib.sha256(
                f"output-of-{case['program']}\n".encode()
            ).hexdigest()
        return contract

    def test_smoke_runs_all_five_programs_with_absolute_inputs(self) -> None:
        contract = self.contract_for_fake_outputs()
        commands: list[list[str]] = []
        with mock.patch.object(
            release, "run_capture", side_effect=self.fake_runner(contract, commands)
        ):
            result = release.run_smoke(["node", "runner.js", "losat.wasm"], REPO_ROOT, contract)
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(
            [item["program"] for item in result["cases"]],
            [case["program"] for case in contract["smoke"]],
        )
        self.assertEqual(
            [item["case_id"] for item in result["cases"]],
            [case["case_id"] for case in contract["smoke"]],
        )
        self.assertEqual(len(commands), 5)
        for command, case in zip(commands, contract["smoke"]):
            self.assertEqual(command[:4], ["node", "runner.js", "losat.wasm", case["program"]])
            query = Path(command[command.index("-query") + 1])
            subject = Path(command[command.index("-subject") + 1])
            self.assertTrue(query.is_absolute() and subject.is_absolute())
            self.assertEqual(query, (REPO_ROOT / case["query"]).resolve())
            self.assertEqual(subject, (REPO_ROOT / case["subject"]).resolve())
            self.assertEqual(command[command.index("-num_threads") + 1], "1")
            self.assertNotIn("{output}", command)

    def test_wasm_command_prefix_uses_the_contract_runner(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        wasm = Path("/x/losat.wasm")
        for item in contract["artifacts"]:
            if item["kind"] != "wasm":
                continue
            runner = (REPO_ROOT / item["runner_script"]).resolve()
            prefix = release.wasm_command_prefix("node", runner, wasm)
            self.assertEqual(prefix, ["node", "--no-warnings", str(runner), str(wasm)])
            command = release.smoke_command(prefix, REPO_ROOT, contract["smoke"][0], Path("/o"))
            self.assertEqual(command[:5], [*prefix, "blastn"])
            self.assertEqual(command[-2:], ["-out", "/o"])
        self.assertTrue(
            release.wasm_command_prefix("node", Path("run_losat_wasi_threads.js"), wasm)[2]
            .endswith("run_losat_wasi_threads.js")
        )

    def test_native_smoke_command_has_no_wrapper(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        command = release.smoke_command(["/bin/losat"], REPO_ROOT, contract["smoke"][4], Path("/o"))
        self.assertEqual(command[:2], ["/bin/losat", "tblastx"])
        self.assertEqual(command[-2:], ["-out", "/o"])

    def test_smoke_rejects_hash_mismatch_and_console_output(self) -> None:
        contract = self.contract_for_fake_outputs()
        contract["smoke"][3]["expected_output_sha256"] = "0" * 64
        with mock.patch.object(
            release, "run_capture", side_effect=self.fake_runner(contract, [])
        ):
            with self.assertRaisesRegex(release.ReleaseFailure, "tblastn smoke hash mismatch"):
                release.run_smoke(["losat"], REPO_ROOT, contract)

        contract = self.contract_for_fake_outputs()

        def noisy(command, cwd, *, clean_losat_environment=False):
            del cwd, clean_losat_environment
            Path(command[command.index("-out") + 1]).write_bytes(b"x")
            return subprocess.CompletedProcess(command, 0, "", "warning\n")

        with mock.patch.object(release, "run_capture", side_effect=noisy):
            with self.assertRaisesRegex(release.ReleaseFailure, "unexpected console output"):
                release.run_smoke(["losat"], REPO_ROOT, contract)

    def test_smoke_requires_an_output_file_and_fixtures(self) -> None:
        contract = self.contract_for_fake_outputs()

        def silent(command, cwd, *, clean_losat_environment=False):
            del cwd, clean_losat_environment
            return subprocess.CompletedProcess(command, 0, "", "")

        with mock.patch.object(release, "run_capture", side_effect=silent):
            with self.assertRaisesRegex(release.ReleaseFailure, "did not create output"):
                release.run_smoke(["losat"], REPO_ROOT, contract)
        contract["smoke"][0]["query"] = "LOSAT/tests/fasta/does_not_exist.fa"
        with self.assertRaisesRegex(release.ReleaseFailure, "fixture is missing"):
            release.run_smoke(["losat"], REPO_ROOT, contract)

    def test_version_output_must_be_exactly_the_release(self) -> None:
        contract = release.load_contract(REPO_ROOT)
        for stdout, stderr, ok in (
            (f"losat {VERSION}\n", "", True),
            (f"losat {VERSION}\r\n", "", True),
            ("losat 0.1.0\n", "", False),
            (f"LOSAT {VERSION}\n", "", False),
            (f"losat {VERSION} extra\n", "", False),
            (f"losat {VERSION}\n", "warn\n", False),
        ):
            with self.subTest(stdout=stdout, stderr=stderr):
                result = subprocess.CompletedProcess([], 0, stdout, stderr)
                with mock.patch.object(release, "run_capture", return_value=result):
                    if ok:
                        self.assertEqual(
                            release.version_output(["losat"], REPO_ROOT, contract), f"losat {VERSION}"
                        )
                    else:
                        with self.assertRaises(release.ReleaseFailure):
                            release.version_output(["losat"], REPO_ROOT, contract)


def elf_with_names() -> bytes:
    """An x86-64 ELF file of one loaded segment, a compilers' note and a symbol table."""
    strings, symbols = b"\0losat::a_function\0", bytes(24) + struct.pack("<IBBHQQ", 1, 2, 0, 1, 0x1000, 4)
    names = b"\0.text\0.comment\0.symtab\0.strtab\0.shstrtab\0"
    code = b"\x90\x90\x90\xc3"
    # name, type, flags, address, content, link, info, alignment, entry size
    sections = [
        (b".text", 1, 6, 0x1000, code, 0, 0, 16, 0),
        (b".comment", 1, 0, 0, b"rustc version 1.92.0\0", 0, 0, 1, 0),
        (b".symtab", 2, 0, 0, symbols, 4, 1, 8, 24),
        (b".strtab", 3, 0, 0, strings, 0, 0, 1, 0),
        (b".shstrtab", 3, 0, 0, names, 0, 0, 1, 0),
    ]
    body, headers = bytearray(0x1000), [bytes(64)]
    for name, kind, flags, address, content, link, info, align, entry in sections:
        body += bytes(-len(body) % align)
        headers.append(struct.pack("<IIQQQQIIQQ", names.index(name), kind, flags, address, len(body),
                                   len(content), link, info, align, entry))
        body += content
    body += bytes(-len(body) % 8)
    body[:64] = b"\x7fELF\x02\x01\x01" + bytes(9) + struct.pack(
        "<HHIQQQIHHHHHH", 3, 62, 1, 0x1000, 64, len(body), 0, 64, 56, 1, 64, len(headers), len(headers) - 1
    )
    body[64:120] = struct.pack("<IIQQQQQQ", 1, 5, 0, 0, 0, 0x1000 + len(code), 0x1000 + len(code), 0x1000)
    return bytes(body) + b"".join(headers)


def macho_file(code: bytes = b"code", names: int = 1, system: int = 10 << 16, bind: bytes = b"bind") -> bytes:
    """A signed arm64 Mach-O file with one text segment, `names` local symbols and one that dyld binds."""
    text = 4096
    symbols = struct.pack("<IBBHQ", 1, 0x0E, 1, 0, text) * names + struct.pack("<IBBHQ", 1, 0x01, 0, 0, 0)
    strings = b"\0_name\0\0"
    symbols_at = text + 4096 + len(bind)
    signature = symbols_at + len(symbols) + len(strings)
    pages = -(-signature // 4096)
    directory = struct.pack(">IIIIIIIIIBBBB", 0xFADE0C02, 40 + 32 * pages, 0x20001, 2, 40, 0, 0, pages,
                            signature, 32, 2, 0, 12)
    size = 20 + len(directory) + 32 * pages
    commands = [
        struct.pack("<II16sQQQQIIII", 0x19, 72, b"__TEXT", 0, 8192, 0, 8192, 5, 5, 0, 0),
        struct.pack("<II16sQQQQIIII", 0x19, 72, b"__LINKEDIT", 8192, 4096, 8192, signature + size - 8192, 1, 1, 0, 0),
        struct.pack("<IIIIIIIIIIII", 0x80000022, 48, 0, 0, 8192, len(bind), 0, 0, 0, 0, 0, 0),
        struct.pack("<IIIIII", 0x2, 24, symbols_at, names + 1, symbols_at + len(symbols), len(strings)),
        struct.pack("<IIII", 0x24, 16, system, system),
        struct.pack("<IIII", 0x1D, 16, signature, size),
    ]
    head = struct.pack("<IIIIIIII", 0xFEEDFACF, 0x0100000C, 0, 2, len(commands), sum(map(len, commands)), 0, 0)
    image = (head + b"".join(commands)).ljust(text, b"\0") + code.ljust(4096, b"\0") + bind + symbols + strings
    hashes = b"".join(hashlib.sha256(image[at : at + 4096]).digest() for at in range(0, signature, 4096))
    return image + struct.pack(">IIIII", 0xFADE0CC0, size, 1, 0, 20) + directory + hashes


class StripTests(unittest.TestCase):
    """scripts/strip_release_binary.py"""

    def strip(self, data: bytes) -> tuple[bytes, dict]:
        with tempfile.TemporaryDirectory() as folder:
            built, output = Path(folder) / "built", Path(folder) / "losat"
            built.write_bytes(data)
            record = release._strip.strip(built, output)
            self.assertEqual(built.read_bytes(), data)
            return output.read_bytes(), record

    def test_the_names_go_and_the_loaded_bytes_stay(self) -> None:
        note = b"\x09producers\x00"
        wasm = _FILL_MODULE + _section(0, b"\x04name\x01\x05\x01\x00\x02fn") + _section(0, note)
        for data, name, kept in (
            (elf_with_names(), b"a_function", b"rustc version 1.92.0"),
            (wasm, b"\x02fn", note),
        ):
            with self.subTest(data[:4]):
                output, record = self.strip(data)
                self.assertIn(name, data)
                self.assertNotIn(name, output)
                self.assertIn(kept, output)
                self.assertEqual(record["input_sha256"], hashlib.sha256(data).hexdigest())
                self.assertEqual(record["sha256"], hashlib.sha256(output).hexdigest())
                self.assertEqual((record["input_size"], record["size"]), (len(data), len(output)))
                self.assertTrue(record["command"].startswith("rust-objcopy --strip-all"))

    def test_an_exe_is_copied(self) -> None:
        data = b"MZ" + bytes(62)
        output, record = self.strip(data)
        self.assertEqual(output, data)
        self.assertIsNone(record["command"])
        with_symbols = data[:16] + struct.pack("<I", 1) + data[20:]
        with self.assertRaisesRegex(release._strip.StripFailure, "an .exe with a symbol table"):
            self.strip(with_symbols)

    def test_another_change_or_a_name_left_is_refused(self) -> None:
        check, failure = release._strip.check, release._strip.StripFailure
        elf = elf_with_names()
        stripped, _ = self.strip(elf)
        changed = bytearray(stripped)
        changed[0x1000] ^= 1
        with self.assertRaisesRegex(failure, "more than the names changed: segment 0"):
            check(elf, bytes(changed))
        with self.assertRaisesRegex(failure, "still there"):
            check(elf, elf)

        check(macho_file(), macho_file(names=0))
        with self.assertRaisesRegex(failure, "still there"):
            check(macho_file(), macho_file())
        with self.assertRaisesRegex(failure, "more than the names changed: __TEXT"):
            check(macho_file(), macho_file(b"cods", names=0))
        with self.assertRaisesRegex(failure, r"more than the names changed: load command \d \(0x24\)$"):
            check(macho_file(), macho_file(names=0, system=26 << 16))
        with self.assertRaisesRegex(failure, r"more than the names changed: load command \d \(0x80000022\) data 1$"):
            check(macho_file(), macho_file(names=0, bind=b"bond"))
        unsigned = bytearray(macho_file(names=0))
        unsigned[4096] ^= 1
        with self.assertRaisesRegex(failure, "signature does not fit page 1"):
            check(macho_file(), bytes(unsigned))
        with self.assertRaisesRegex(failure, "not an ELF, Mach-O, PE or Wasm file"):
            self.strip(b"#!/bin/sh\n")


class AssemblyTests(unittest.TestCase):
    def assemble(self, lineage_checked: bool, *, kind: str = "native") -> tuple[dict, Path]:
        contract = deepcopy(release.load_contract(REPO_ROOT))
        target = "x86_64-unknown-linux-gnu"
        spec = release.artifact_spec(contract, "native", target)
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        binary = root / "losat"
        binary.write_bytes(elf_with_names())
        output_dir = root / "output"
        args = argparse.Namespace(
            repo_root=REPO_ROOT,
            candidate_sha="a" * 40,
            target=target,
            binary=binary,
            output_dir=output_dir,
            allow_unfilled_lineage=not lineage_checked,
            build_tools_python="python",
        )
        smoke = {"status": "PASS", "cases": []}
        with (
            mock.patch.object(release, "load_contract", return_value=contract),
            mock.patch.object(release, "validate_candidate", return_value=lineage_checked),
            mock.patch.object(release, "installed_build_tools", return_value=spec["build_tools"]),
            mock.patch.object(release, "capture_toolchain", return_value={}),
            mock.patch.object(release, "version_output", return_value=f"losat {VERSION}"),
            mock.patch.object(release, "run_smoke", return_value=smoke),
        ):
            release.assemble_binary(args, kind)
        sidecar = json.loads(
            (output_dir / f"{spec['filename']}.metadata.json").read_text(encoding="utf-8")
        )
        return sidecar, output_dir / spec["filename"]

    def test_native_assembly_records_hashes_and_lineage_flag(self) -> None:
        sidecar, archive = self.assemble(True)
        self.assertTrue(sidecar["lineage_checked"])
        self.assertEqual(sidecar["candidate_sha"], "a" * 40)
        self.assertEqual(sidecar["release"], f"v{VERSION}")
        self.assertEqual(sidecar["binary"]["architecture"], "x86_64")
        self.assertEqual(sidecar["artifact_sha256"], release.sha256_path(archive))
        with tarfile.open(archive) as handle:
            names = sorted(handle.getnames())
        root = archive.name.removesuffix(".tar.gz")
        self.assertEqual(
            names,
            [
                f"{root}/LICENSE",
                f"{root}/README.md",
                f"{root}/RELEASE-METADATA.json",
                f"{root}/THIRD_PARTY_LICENSES",
                f"{root}/THIRD_PARTY_NOTICES",
                f"{root}/losat",
            ],
        )
        with tarfile.open(archive) as handle:
            for name in release.LICENSE_DOCUMENTS:
                self.assertEqual(handle.extractfile(f"{root}/{name}").read(), (REPO_ROOT / name).read_bytes())
            shipped = handle.extractfile(f"{root}/losat").read()
        self.assertNotIn(b"a_function", shipped)
        self.assertEqual(sidecar["binary"]["sha256"], hashlib.sha256(shipped).hexdigest())
        self.assertEqual(
            sidecar["binary"]["names_removed"]["input_sha256"], hashlib.sha256(elf_with_names()).hexdigest()
        )

    def test_build_tools_must_be_the_contracts(self) -> None:
        self.assertEqual(release.installed_build_tools({"target": "t"}, None), {})
        spec = {"target": "t", "build_tools": {"ziglang": "0.17.1", "cargo-zigbuild": "0.25.1"}}
        with self.assertRaisesRegex(release.ReleaseFailure, "needs --build-tools-python"):
            release.installed_build_tools(spec, None)
        for shown, message in (("0.17.1\n0.25.1\n", None), ("0.17.1\n0.25.2\n", "differ from the contract")):
            done = subprocess.CompletedProcess([], 0, shown, "")
            with mock.patch.object(release.subprocess, "run", return_value=done):
                if message is None:
                    self.assertEqual(release.installed_build_tools(spec, "python"), spec["build_tools"])
                else:
                    with self.assertRaisesRegex(release.ReleaseFailure, message):
                        release.installed_build_tools(spec, "python")

    def test_dry_run_assembly_is_marked_unchecked(self) -> None:
        sidecar, _ = self.assemble(False)
        self.assertIs(sidecar["lineage_checked"], False)

    def test_assembly_is_byte_deterministic(self) -> None:
        _, first = self.assemble(True)
        _, second = self.assemble(True)
        self.assertEqual(release.sha256_path(first), release.sha256_path(second))

    def test_main_refuses_the_dry_run_flag_for_aggregate(self) -> None:
        with self.assertRaises(SystemExit), mock.patch("sys.stderr", new_callable=io.StringIO):
            release.build_parser().parse_args(
                [
                    "aggregate",
                    "--repo-root", ".",
                    "--candidate-sha", "a" * 40,
                    "--output-dir", "o",
                    "--input-root", "i",
                    "--workflow-run-id", "1",
                    "--allow-unfilled-lineage",
                ]
            )
        for command in ("native", "wasm", "source"):
            extra = {
                "native": ["--target", "x86_64-unknown-linux-gnu", "--binary", "b"],
                "wasm": ["--binary", "b"],
                "source": ["--crate", "c"],
            }[command]
            parsed = release.build_parser().parse_args(
                [command, "--repo-root", ".", "--candidate-sha", "a" * 40,
                 "--output-dir", "o", *extra, "--allow-unfilled-lineage"]
            )
            self.assertTrue(parsed.allow_unfilled_lineage)

    def test_main_reports_failures_with_exit_code_one(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir, mock.patch(
            "sys.stderr", new_callable=io.StringIO
        ):
            code = release.main(
                [
                    "native",
                    "--repo-root", temp_dir,
                    "--candidate-sha", "a" * 40,
                    "--output-dir", str(Path(temp_dir) / "o"),
                    "--target", "x86_64-unknown-linux-gnu",
                    "--binary", str(Path(temp_dir) / "missing"),
                ]
            )
        self.assertEqual(code, 1)


class AggregateTests(unittest.TestCase):
    candidate_sha = "a" * 40

    def populate(self, inputs: Path, contract: dict, *, lineage_checked: bool = True) -> None:
        inputs.mkdir()
        for index, spec in enumerate(contract["artifacts"]):
            artifact = inputs / spec["filename"]
            artifact.write_bytes(f"artifact-{index}\n".encode())
            digest = release.sha256_path(artifact)
            (inputs / f"{artifact.name}.sha256").write_text(
                f"{digest}  {artifact.name}\n", encoding="utf-8"
            )
            smoke = {
                "status": "PASS",
                "cases": [
                    {
                        "program": case["program"],
                        "case_id": case["case_id"],
                        "output_sha256": case["expected_output_sha256"],
                        "status": "PASS",
                    }
                    for case in contract["smoke"]
                ],
            }
            sidecar = {
                "candidate_sha": self.candidate_sha,
                "release": contract["release"],
                "lineage_checked": lineage_checked,
                "artifact": {
                    "kind": spec["kind"],
                    "target": spec["target"],
                    "filename": spec["filename"],
                    **({"sha256": digest} if spec["kind"] == "source" else {}),
                },
                "certification_lineage": contract["certification_lineage"],
                "binary_hash_policy": contract["binary_hash_policy"],
                "publication": contract["publication"],
                "status": "PASS",
            }
            if spec["kind"] == "source":
                sidecar["clean_install"] = {"smoke": smoke}
            else:
                sidecar["artifact_sha256"] = digest
                sidecar["extracted_artifact"] = {"smoke": smoke}
            if spec["target"] == "wasm32-wasip1-threads":
                sidecar["binary"] = {"sha256": "b" * 64, "shared_memory_guard": {"sha256": "b" * 64}}
            release.write_json(inputs / f"{artifact.name}.metadata.json", sidecar)

    def run_aggregate(self, contract: dict, inputs: Path, outputs: Path) -> None:
        args = argparse.Namespace(
            repo_root=REPO_ROOT,
            candidate_sha=self.candidate_sha,
            input_root=inputs,
            output_dir=outputs,
            workflow_run_id="123456",
        )
        with (
            mock.patch.object(release, "load_contract", return_value=contract),
            mock.patch.object(release, "validate_candidate", return_value=True),
        ):
            release.aggregate(args)

    def test_aggregate_requires_and_hashes_the_exact_eight_files(self) -> None:
        contract = filled_contract("d" * 40)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            self.run_aggregate(contract, root / "inputs", root / "outputs")
            outputs = root / "outputs"
            handoff = json.loads((outputs / "RC-HANDOFF.json").read_text(encoding="utf-8"))
            self.assertEqual(handoff["decision"], "RC_HANDOFF_READY")
            self.assertEqual(handoff["candidate_sha"], self.candidate_sha)
            self.assertEqual(handoff["certified_candidate_sha"], "d" * 40)
            self.assertEqual(len(handoff["artifacts"]), 8)
            self.assertEqual(len((outputs / "SHA256SUMS").read_text().splitlines()), 8)
            text = (outputs / "RC-HANDOFF.md").read_text(encoding="utf-8")
            self.assertTrue(text.startswith(f"# LOSAT v{VERSION} release-candidate handoff"))
            self.assertIn(self.candidate_sha, text)
            self.assertIn("d" * 40, text)
            self.assertIn("123456", text)
            self.assertIn("Rust `1.92.0`", text)
            self.assertIn("Node `24.21.0`", text)
            self.assertIn(f"G `wasm-threading.yml` on `{'d' * 40}`: `{1000 + ord('G')}`", text)
            self.assertIn("No tag / release / upload performed", text)
            for claim in contract["platform_claims"]:
                self.assertIn(claim["platform"], text)
                self.assertIn(claim["wording"], text)
            # RC-HANDOFF.md is published with the release: the internal `claim` key
            # ("certified") stays out of it, as README.md's words do.
            self.assertNotIn("certified", text.lower())

    def test_aggregate_refuses_a_dry_run_sidecar(self) -> None:
        contract = filled_contract("d" * 40)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            first = contract["artifacts"][3]["filename"]
            path = root / "inputs" / f"{first}.metadata.json"
            sidecar = json.loads(path.read_text(encoding="utf-8"))
            sidecar["lineage_checked"] = False
            release.write_json(path, sidecar)
            with self.assertRaisesRegex(release.ReleaseFailure, "lineage_checked"):
                self.run_aggregate(contract, root / "inputs", root / "outputs")
            self.assertFalse((root / "outputs" / "RC-HANDOFF.md").exists())
            self.assertFalse((root / "outputs" / "RC-HANDOFF.json").exists())

    def test_aggregate_refuses_a_missing_lineage_flag(self) -> None:
        contract = filled_contract("d" * 40)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            path = root / "inputs" / f"{contract['artifacts'][0]['filename']}.metadata.json"
            sidecar = json.loads(path.read_text(encoding="utf-8"))
            del sidecar["lineage_checked"]
            release.write_json(path, sidecar)
            with self.assertRaisesRegex(release.ReleaseFailure, "lineage_checked"):
                self.run_aggregate(contract, root / "inputs", root / "outputs")

    def test_aggregate_requires_the_exact_filename_set(self) -> None:
        contract = filled_contract("d" * 40)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            (root / "inputs" / f"LOSAT-{VERSION}-extra.tar.gz").write_bytes(b"extra")
            with self.assertRaisesRegex(release.ReleaseFailure, "differs from the contract"):
                self.run_aggregate(contract, root / "inputs", root / "outputs")
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            (root / "inputs" / contract["artifacts"][6]["filename"]).unlink()
            with self.assertRaisesRegex(release.ReleaseFailure, "differs from the contract"):
                self.run_aggregate(contract, root / "inputs", root / "outputs")

    def test_aggregate_rejects_a_threaded_sidecar_without_the_guard(self) -> None:
        contract = filled_contract("d" * 40)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            spec = next(item for item in contract["artifacts"] if item["target"] == "wasm32-wasip1-threads")
            path = root / "inputs" / f"{spec['filename']}.metadata.json"
            sidecar = json.loads(path.read_text(encoding="utf-8"))
            del sidecar["binary"]["shared_memory_guard"]
            release.write_json(path, sidecar)
            with self.assertRaisesRegex(release.ReleaseFailure, "does not record the shared-memory guard"):
                self.run_aggregate(contract, root / "inputs", root / "outputs")

    def test_aggregate_rejects_checksum_and_smoke_drift(self) -> None:
        contract = filled_contract("d" * 40)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            name = contract["artifacts"][1]["filename"]
            (root / "inputs" / name).write_bytes(b"tampered")
            with self.assertRaisesRegex(release.ReleaseFailure, "checksum sidecar mismatch"):
                self.run_aggregate(contract, root / "inputs", root / "outputs")
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.populate(root / "inputs", contract)
            path = root / "inputs" / f"{contract['artifacts'][2]['filename']}.metadata.json"
            sidecar = json.loads(path.read_text(encoding="utf-8"))
            sidecar["extracted_artifact"]["smoke"]["cases"][0]["output_sha256"] = "0" * 64
            release.write_json(path, sidecar)
            with self.assertRaisesRegex(release.ReleaseFailure, "smoke record"):
                self.run_aggregate(contract, root / "inputs", root / "outputs")


def load_artifact_builder():
    spec = importlib.util.spec_from_file_location("build_wasi_artifacts", REPO_ROOT / "LOSAT/tests/build_wasi_artifacts.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# A module with an imported shared memory and one memory.fill (WebAssembly Core binary format).
def _section(section_id: int, payload: bytes) -> bytes:
    return bytes([section_id, len(payload)]) + payload


_FILL_MODULE = (
    b"\x00asm\x01\x00\x00\x00"
    + _section(1, bytes([1, 0x60, 3, 0x7F, 0x7F, 0x7F, 0]))
    + _section(2, bytes([1, 3]) + b"env" + bytes([6]) + b"memory" + bytes([2, 3, 1, 4]))
    + _section(3, bytes([1, 0]))
    + _section(10, bytes([1, 11, 0, 0x20, 0, 0x20, 1, 0x20, 2, 0xFC, 11, 0, 0x0B]))
)


@unittest.skipUnless(shutil.which("node"), "needs Node.js")
class ThreadedGuardTests(unittest.TestCase):
    def setUp(self) -> None:
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.raw, self.guarded = self.root / "raw.wasm", self.root / "guarded.wasm"
        self.raw.write_bytes(_FILL_MODULE + _section(0, b"\x04name\x01\x05\x01\x00\x02fn"))
        subprocess.run(
            ["node", str(REPO_ROOT / "LOSAT/tests/wasi_shared_memory.js"), "guard", str(self.raw), str(self.guarded)],
            check=True,
            capture_output=True,
        )

    def assemble(self, binary: Path, unguarded: Path | None, target: str = "wasm32-wasip1-threads") -> dict:
        contract = release.load_contract(REPO_ROOT)
        spec = release.artifact_spec(contract, "wasm", target)
        args = argparse.Namespace(
            repo_root=REPO_ROOT,
            candidate_sha="a" * 40,
            target=target,
            binary=binary,
            unguarded_binary=unguarded,
            node="node",
            output_dir=self.root / "output",
            allow_unfilled_lineage=True,
        )
        real_run = subprocess.run

        # The fixture is not a whole command: wasi_artifact.js would reject it.
        def run(argv, **kwargs):
            if str(argv[1]).endswith("wasi_artifact.js"):
                return subprocess.CompletedProcess(argv, 0, stdout="{}", stderr="")
            return real_run(argv, **kwargs)

        with (
            mock.patch.object(release, "validate_candidate", return_value=False),
            mock.patch.object(release, "capture_toolchain", return_value={}),
            mock.patch.object(release, "version_output", return_value=f"losat {VERSION}"),
            mock.patch.object(release, "run_smoke", return_value={"status": "PASS", "cases": []}),
            mock.patch.object(release.subprocess, "run", side_effect=run),
        ):
            release.assemble_binary(args, "wasm")
        return json.loads(
            (self.root / "output" / f"{spec['filename']}.metadata.json").read_text(encoding="utf-8")
        )

    def test_threaded_artifact_must_carry_a_verified_shared_memory_guard(self) -> None:
        with self.assertRaisesRegex(release.ReleaseFailure, "no verified shared-memory guard"):
            release.threaded_guard_record("node", REPO_ROOT, self.raw)
        record = release.threaded_guard_record("node", REPO_ROOT, self.guarded)
        self.assertEqual((record["version"], record["fill"], record["copy"]), (4, 1, 0))
        self.assertEqual(record["sha256"], hashlib.sha256(self.guarded.read_bytes()).hexdigest())

    def test_assembly_refuses_an_unguarded_threaded_artifact(self) -> None:
        with self.assertRaisesRegex(release.ReleaseFailure, "no verified shared-memory guard"):
            self.assemble(self.raw, self.raw)

    def test_assembly_needs_the_module_that_the_artifact_guards(self) -> None:
        with self.assertRaisesRegex(release.ReleaseFailure, "needs --unguarded-binary"):
            self.assemble(self.guarded, None)
        other = self.root / "other.wasm"
        other.write_bytes(_FILL_MODULE.replace(b"memory", b"memorz"))
        with self.assertRaisesRegex(release.ReleaseFailure, "not the guard's output"):
            self.assemble(self.guarded, other)
        with self.assertRaisesRegex(release.ReleaseFailure, "not the guard's output"):
            self.assemble(self.guarded, self.guarded)

    def test_assembly_records_the_guard_and_the_unguarded_module(self) -> None:
        binary = self.assemble(self.guarded, self.raw)["binary"]
        guard, guarded = binary["shared_memory_guard"], hashlib.sha256(self.guarded.read_bytes()).hexdigest()
        self.assertEqual(binary["names_removed"]["input_sha256"], guarded)
        self.assertNotEqual(binary["sha256"], guarded)
        self.assertEqual(guard["sha256"], binary["sha256"])
        self.assertEqual(guard["unguarded_sha256"], hashlib.sha256(self.raw.read_bytes()).hexdigest())
        self.assertEqual(
            guard["guard_sha256"],
            hashlib.sha256((REPO_ROOT / "LOSAT/tests/wasi_shared_memory.js").read_bytes()).hexdigest(),
        )

    def test_serial_assembly_has_no_guard(self) -> None:
        binary = self.assemble(self.raw, None, "wasm32-wasip1")["binary"]
        self.assertNotIn("shared_memory_guard", binary)

    def test_artifact_build_guards_threaded_modules_and_copies_serial_ones(self) -> None:
        build = load_artifact_builder()
        for kind in ("threaded-command", "threaded-reactor"):
            written = self.root / f"{kind}.wasm"
            record = build.write_artifact("node", kind, self.raw, written)
            self.assertEqual((record["fill"], record["output_sha256"]), (1, hashlib.sha256(written.read_bytes()).hexdigest()))
            self.assertEqual(written.read_bytes(), self.guarded.read_bytes())
        serial = self.root / "command.wasm"
        self.assertIsNone(build.write_artifact("node", "command", self.raw, serial))
        self.assertEqual(serial.read_bytes(), self.raw.read_bytes())
        # Nothing to guard: the build fails and writes nothing.
        empty = self.root / "empty.wasm"
        empty.write_bytes(b"\x00asm\x01\x00\x00\x00")
        unwritten = self.root / "unwritten.wasm"
        with self.assertRaises(subprocess.CalledProcessError):
            build.write_artifact("node", "threaded-command", empty, unwritten)
        self.assertFalse(unwritten.exists())

    def test_artifact_builds_name_their_target_and_only_reactors_link_the_reactor_start(self) -> None:
        build = load_artifact_builder()
        for kind, (triple, options, _) in build.SPECS.items():
            argv = build.cargo_argv(kind, Path("/target"), Path("/sysroot"))
            build_argv = ["--release", "--locked", "--target", triple, *options, "--target-dir", "/target"]
            if kind.endswith("-command"):
                self.assertEqual(argv, ["cargo", "build", *build_argv])
                self.assertEqual(options[:2], ["--bin", "losat"])
            else:
                crt = f"/sysroot/lib/rustlib/{triple}/lib/self-contained/crt1-reactor.o"
                self.assertEqual(argv, ["cargo", "rustc", *build_argv, "--", "-C", f"link-arg={crt}", "-C", "link-arg=--entry=_initialize"])
                self.assertEqual(options[:3], ["--lib", "--crate-type", "rlib,cdylib"])
        # The library itself is an rlib alone: a cdylib there would cost every native build.
        manifest = tomllib.loads((REPO_ROOT / "LOSAT/Cargo.toml").read_text(encoding="utf-8"))
        self.assertEqual(manifest["lib"]["crate-type"], ["rlib"])

    def test_artifact_builds_select_kinds_and_refuse_files_of_the_others(self) -> None:
        build = load_artifact_builder()
        threaded = ["threaded-command", "threaded-reactor"]
        self.assertEqual(build.selected_kinds(None, False), threaded)
        self.assertEqual(build.selected_kinds(None, True), list(build.SPECS))
        self.assertEqual(build.selected_kinds(["serial-reactor"], False), ["serial-reactor"])
        self.assertEqual(build.selected_kinds(threaded[::-1], False), threaded)
        out = self.root / "modules"
        out.mkdir()
        for name in ("losat-serial-reactor.wasm", "run_losat_wasi.js"):
            (out / name).write_bytes(b"")
        self.assertEqual(build.stale_outputs(out, ["serial-reactor"]), [])
        self.assertEqual(build.stale_outputs(out, threaded), ["losat-serial-reactor.wasm", "run_losat_wasi.js"])
        self.assertEqual(build.stale_outputs(out, list(build.SPECS)), [])


class WorkflowTests(unittest.TestCase):
    def test_release_workflow_is_manual_non_publishing_and_only_handoff_attests(self) -> None:
        workflow = WORKFLOW_PATH.read_text(encoding="utf-8")
        self.assertIn("workflow_dispatch:", workflow)
        self.assertIn("contents: read", workflow)
        # Only job `handoff` (the last job) may write: the OIDC token and the attestations.
        before_handoff, handoff = workflow.split("\n  handoff:\n", 1)
        for grant in ("id-token: write", "attestations: write"):
            self.assertNotIn(grant, before_handoff)
            self.assertEqual(handoff.count(grant), 1)
        self.assertNotIn("contents: write", workflow)
        # The candidate is the release source of main's head, and the contract's runs are compared with GitHub.
        for text in ('"refs/heads/release-source/v$version"', "$(git rev-parse origin/main)",
                     "prepare_release_candidate.py runs --repo-root . --repository"):
            self.assertIn(text, before_handoff)
        self.assertIn("actions/attest-build-provenance@", handoff)
        # The SBOM attestation takes the SBOM as a CycloneDX predicate: `sbom-path` refuses a CycloneDX
        # file without `serialNumber`, and SOURCE_DATE_EPOCH leaves the SBOM without one (run 50636758252).
        sbom_step = handoff.split("- name: SBOM attestation of every file in SHA256SUMS\n", 1)[1].split("\n      - ", 1)[0]
        self.assertIn("actions/attest@", sbom_step)
        self.assertIn("subject-checksums: .tmp/release-candidate/handoff/SHA256SUMS", sbom_step)
        self.assertIn("predicate-type: https://cyclonedx.org/bom", sbom_step)
        self.assertIn("predicate-path: .tmp/release-candidate/sbom.cdx.json", sbom_step)
        self.assertNotIn("sbom-path:", handoff)
        self.assertIn('SOURCE_DATE_EPOCH="$(git log -1 --format=%ct "$CANDIDATE_SHA")"', handoff)
        # The provenance names GITHUB_SHA as the source, so a run whose head is not S must stop.
        self.assertIn('if [[ "$GITHUB_SHA" != "$CANDIDATE_SHA" ]]; then', before_handoff)
        self.assertNotIn("actions/create-release", workflow)
        self.assertNotIn("softprops/action-gh-release", workflow)
        self.assertNotIn("cargo publish\n", workflow)
        self.assertNotIn("git tag", workflow)
        self.assertNotIn("--allow-unfilled-lineage", workflow)
        for target in (
            "x86_64-unknown-linux-gnu",
            "aarch64-unknown-linux-gnu",
            "x86_64-pc-windows-msvc",
            "aarch64-apple-darwin",
            "x86_64-apple-darwin",
            "wasm32-wasip1",
            "wasm32-wasip1-threads",
        ):
            self.assertIn(target, workflow)
        self.assertIn("prepare_release_candidate.py", workflow)
        # The threaded artifact is assembled from the guarded module.
        self.assertIn("node LOSAT/tests/wasi_shared_memory.js guard", workflow)
        self.assertIn("--binary .tmp/release-candidate/threaded-guarded/losat.wasm", workflow)
        self.assertIn("--unguarded-binary LOSAT/target/wasm32-wasip1-threads/release/losat.wasm", workflow)


    def test_dispatch_workflows_check_out_the_dispatched_commit(self) -> None:
        """candidate_sha is an assertion, never a checkout ref (CodeQL actions/cache-poisoning)."""
        workflows = REPO_ROOT / ".github" / "workflows"
        for path in sorted(workflows.glob("*.yml")):
            self.assertNotRegex(
                path.read_text(encoding="utf-8"),
                r"(?m)^\s*ref:\s*\$\{\{\s*inputs\.",
                f"{path.name} checks out an input ref",
            )
        message = "::error::candidate_sha is checked, not checked out: dispatch on the branch whose head is the candidate"
        for name in (
            "release-candidate.yml",
            "platform-native-certification.yml",
            "wasm-threading.yml",
        ):
            workflow = (workflows / name).read_text(encoding="utf-8")
            checkouts = len(re.findall(r"uses: actions/checkout@", workflow))
            self.assertGreater(checkouts, 0, name)
            self.assertEqual(workflow.count(message), checkouts, f"{name}: one check per checkout")
        # The publishing workflows check the release's tag in the same way: one script, never a checkout ref.
        for name in ("publish-crate.yml", "python-wheels.yml"):
            workflow = (workflows / name).read_text(encoding="utf-8")
            self.assertIn(".github/scripts/release_tag_source.sh", workflow, name)


if __name__ == "__main__":
    unittest.main()
